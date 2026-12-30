"""原始 GTEx 入口。保留计数文件、基因 BED、索引、Parquet、分组和正式 PCA。"""
import argparse
import csv
import json
import importlib.util
import os
import subprocess
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from heapq import heappop, heappush
from pathlib import Path
from types import SimpleNamespace
from time import monotonic

import numpy as np

import _leaf
from filter_counts import keep_rows, open_counts, output_file
from matrix import finish_scaled, scale_rows


def linked_introns(cluster):
    """按冻结版反复从左到右扫描的发现顺序返回共享端点的连通分量。"""
    edges = defaultdict(list)
    for i, ((a, b), _) in enumerate(cluster):
        edges[a].append(i)
        edges[b].append(i)
    marked = bytearray(len(cluster))
    remaining = len(cluster)
    groups = []
    for first in range(len(cluster)):
        if marked[first]:
            continue
        # 冻结版 while unassigned 的最后一个孤立种子不会进入循环。
        if remaining == 1:
            break
        todo = [(0, first)]
        marked[first] = 1
        group = []
        while todo:
            turn, i = heappop(todo)
            group.append(cluster[i])
            remaining -= 1
            for endpoint in cluster[i][0]:
                for j in edges.pop(endpoint, ()):
                    if not marked[j]:
                        # 尚未扫到的位置在本轮访问，已经扫过的位置留到下一轮。
                        heappush(todo, (turn + (j < i), j))
                        marked[j] = 1
        groups.append(group)
    return groups


def cluster(paths, args, work, cache):
    """只解码一次接头。合并总数以后仍使用该队列的冻结细化函数。"""
    spec = importlib.util.spec_from_file_location(
        'mg_leaf', args.leafcutter_dir/'clustering/leafcutter_cluster_regtools.py')
    leaf = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(leaf)
    leaf.refine_linked = linked_introns
    pooled, refined = work/'in_pooled', work/'in_refined'
    start = monotonic()
    index = _leaf.pool(paths, str(pooled), args.max_intron_len, cache, args.workers)
    print('pooled', round(monotonic()-start, 3), flush=True)
    leaf.refine_clusters(SimpleNamespace(
        outprefix='in', rundir=str(work), mincluratio=args.min_clu_ratio,
        minclureads=args.min_clu_reads, const=False))
    for path in (pooled, refined):
        dst = args.output_dir / (args.prefix + path.name[2:] + '.gz')
        with path.open('rb') as src, output_file(dst) as out:
            while data := src.read(1 << 20):
                out.write(data)

    starts, labels = [], []
    keys = work/'rows.tsv'
    with refined.open() as src, keys.open('w') as out:
        for i, line in enumerate(src, 1):
            locus, *items = line.split()
            chrom, strand = locus.split(':')
            starts.append(len(labels))
            # 冻结脚本对 (chrom, A, B) 按字符串排序，写出时才转为整数。
            for a, b, _ in sorted(v.split(':') for v in items):
                print(chrom, strand, a, b, sep='\t', file=out)
                labels.append(f'{chrom}:{int(a)}:{int(b)}:clu_{i}_{strand}')
    _leaf.select_rows(index, str(keys))
    print('refined', len(starts), len(labels), round(monotonic()-start,3), flush=True)
    return index, starts, labels


def count_blocks(index, n, starts, rows):
    """按样本写紧凑分子矩阵，再按大块连续读取、按小块完整簇计算分母。"""
    width = min(n, max(1, 4000000//rows))
    with tempfile.TemporaryFile(buffering=0) as counts:
        for j in range(0, n, width):
            values = np.zeros((rows, min(width, n-j)), dtype=np.uint64)
            _leaf.replay(index, j, values)
            values.tofile(counts)
            del values
        group = 0
        while group < len(starts):
            first = starts[group]
            stop = group+1
            while stop < len(starts) and (starts[stop]-first)*n < 16000000:
                stop += 1
            end = starts[stop] if stop < len(starts) else rows
            slab = np.empty((end-first, n), dtype=np.uint64)
            for j in range(0, n, width):
                w = min(n-j, width)
                raw = os.pread(counts.fileno(), 8*(end-first)*w, 8*(j*rows+first*w))
                slab[:, j:j+w] = np.frombuffer(raw, np.uint64).reshape(end-first, w)
            while group < stop:
                a = starts[group]
                last = group+1
                while last < stop and (starts[last]-a)*n < 200000:
                    last += 1
                b = starts[last] if last < len(starts) else rows
                num = slab[a-first:b-first]
                ix = np.asarray(starts[group:last])-a
                sums = np.add.reduceat(num, ix, axis=0, dtype=np.uint64)
                den = np.repeat(sums, np.diff(np.r_[ix, b-a]), axis=0)
                yield a, b, num, den
                group = last


def make_counts(prefix, work, paths, args):
    headers = [Path(path).name.split('.junc')[0] for path in dict.fromkeys(paths)]
    samples = [v.split('.')[0] for v in headers]
    pieces, retained = [], []
    with ExitStack() as stack:
        cache = stack.enter_context(tempfile.TemporaryFile(buffering=0))
        index, starts, labels = cluster(paths, args, work, cache)
        pool = None
        if args.workers > 1:
            pool = stack.enter_context(ThreadPoolExecutor(min(args.workers-1, 3)))

        def table(suffix, header):
            stream = stack.enter_context(output_file(Path(str(prefix)+suffix), pool))
            stream.write((' '.join(header)+'\n').encode())
            return stream
        full = table('_perind.counts.gz', ['chrom']+headers)
        numers = table('_perind_numers.counts.gz', headers)
        filtered = table('_perind.counts.filtered.gz', ['chrom']+samples)
        scaled = stack.enter_context(tempfile.TemporaryFile())
        for a, b, num, den in count_blocks(index, len(samples), starts, len(labels)):
            ids = labels[a:b]
            use = keep_rows(num, den, ids, single_row=len(labels)==1)
            for dest, data in zip((full, numers, filtered), _leaf.count_rows(ids, num, den, use)):
                dest.write(data)
            if use.any():
                ok, block = scale_rows(num[use], den[use])
                if len(ok):
                    pieces.append((scaled.tell(), len(block)))
                    np.ascontiguousarray(block.T).tofile(scaled)
                    retained.extend(ids[i] for i in np.flatnonzero(use)[ok])
        if not retained:
            raise ValueError('没有可供原始表型标准化的内含子')
        finish_scaled(scaled, pieces, work/'scaled.npy', len(retained), len(samples), 48)
    return samples, labels, retained


def strict_mapping(labels, exon_path):
    # 匹配按整个簇取交集，两端证据可来自同簇不同的内含子。
    by_chr = defaultdict(list)
    left, right = {}, {}
    for label in labels:
        chrom, start, end, clu = label.split(':')
        strand = clu.rsplit('_', 1)[-1]
        a, b = (chrom, strand, int(start)), (chrom, strand, int(end))
        by_chr[chrom].append((clu, a, b))
        left[a] = []
        right[b] = []
    with open_counts(exon_path, 'rt') as src:
        for row in csv.DictReader(src, delimiter='\t'):
            key = row['chr'], row['strand']
            a = (*key, int(row['end']))
            b = (*key, int(row['start']))
            if a in left:
                left[a].append(row['gene_id'])
            if b in right:
                right[b].append(row['gene_id'])
    mapping = defaultdict(list)
    for chrom, introns in by_chr.items():
        # 保留同一哈希种子下原版集合交集中的多基因次序。
        five = set((c, g) for c, a, _ in introns for g in left[a])
        three = set((c, g) for c, _, b in introns for g in right[b])
        for c, gene in five & three:
            mapping[chrom+':'+c].append(gene)
    return mapping


def normalized(work, retained, n):
    from scipy.stats import norm
    # 先按内含子 BED 排序，保留所有未映射行参与取秩和正式 PCA。
    def key(i):
        chrom, a, b, _ = retained[i].split(':')
        c = chrom.replace('chr', '').replace('X', '23')
        return int(c), int(a), int(b), retained[i]
    order = np.asarray(sorted(range(len(retained)), key=key))
    length = len(order)
    x = np.empty((length, n), order='F')
    a = 3./8 if length <= 10 else .5
    table = norm.ppf((np.arange(2*length-1)*.5+1-a)/(length+1.-2*a))
    with (work/'scaled.npy').open('rb') as src:
        np.lib.format.read_magic(src)
        np.lib.format.read_array_header_1_0(src)
        for j in range(n):
            col = np.fromfile(src, dtype=np.float64, count=length)
            _leaf.rank_normal(col, table)
            x[:,j] = col[order]
    return [retained[i] for i in order], x


def gene_rows(ids, mapping, gtf):
    from qtl.io import gtf_to_tss_bed
    tss = gtf_to_tss_bed(str(gtf))
    positions = dict(zip(tss.index, tss[['chr','start','end']].itertuples(index=False, name=None)))
    groups = {}
    chroms = defaultdict(list)
    for i, label in enumerate(ids):
        chrom, _, _, clu = label.split(':')
        for gene in mapping.get(chrom+':'+clu, ()):
            c, a, b = positions[gene]
            feature = label+':'+gene
            groups[feature] = gene
            chroms[c].append((c, a, b, feature, i))
    rows = [row for group in chroms.values() for row in sorted(group, key=lambda r: (r[1],r[2]))]
    return rows, groups


def write_bed(prefix, rows, x, participants, workers, level, bgzip_tabix=None):
    import pandas as pd
    import pyarrow as pa
    import pyarrow.parquet as pq
    path = prefix + '.bed.gz'
    cache = _leaf.text_cache()
    with ExitStack() as stack:
        if bgzip_tabix is None:
            output = stack.enter_context(open(path,'wb'))
            cmd = ['bgzip', '-l', str(level), '-@', str(max(1, workers-1)), '-c']
        else:
            # 联合入口自行创建 BGZF 和 TBI。Python 不预先打开或截断目标。
            output = None
            cmd = [str(bgzip_tabix), '--tabix', 'bed', '-l', str(level), '-o', path]
        p = stack.enter_context(subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=output))
        stream = stack.enter_context(p.stdin)
        stream.write(('\t'.join(['#chr', 'start', 'end', 'ID']+participants)+'\n').encode())
        writer = None
        step = min(8192, max(1, 4000000//len(participants)))
        for first in range(0, len(rows), step):
            block = rows[first:first+step]
            m = x[[r[4] for r in block]]
            for i in range(0, len(block), 32):
                heads = [f'{c}\t{a}\t{b}\t{label}'.encode() for c,a,b,label,_ in block[i:i+32]]
                stream.write(_leaf.text_rows(cache, np.float64, m[i:i+32], heads))
            bed = pd.DataFrame([r[:4] for r in block], columns=['chr','start','end','ID'])
            bed[['start','end']] = bed[['start','end']].astype(np.int32)
            values = pd.DataFrame(m.astype(np.float32), columns=participants)
            table = pa.Table.from_pandas(pd.concat([bed,values],axis=1), nthreads=1)
            if writer is None:
                # 分块写出时 RangeIndex 的 stop 仍是全表长度。
                metadata = table.schema.metadata
                info = json.loads(metadata[b'pandas'])
                info['index_columns'][0]['stop'] = len(rows)
                metadata[b'pandas'] = json.dumps(info).encode()
                schema = table.schema.with_metadata(metadata)
                writer = stack.enter_context(pq.ParquetWriter(prefix+'.bed.parquet', schema))
            writer.write_table(table)
        stream.close()
        if p.wait():
            raise subprocess.CalledProcessError(p.returncode, p.args)
    if bgzip_tabix is None:
        subprocess.run(['tabix','-f',path], check=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('junc_files_list', type=Path)
    p.add_argument('exons', type=Path)
    p.add_argument('genes_gtf', type=Path)
    p.add_argument('prefix')
    p.add_argument('sample_participant_lookup', type=Path)
    p.add_argument('--min_clu_reads', type=int, default=30)
    p.add_argument('--min_clu_ratio', type=float, default=.001)
    p.add_argument('--max_intron_len', type=int, default=500000)
    p.add_argument('--num_pcs', type=int, default=10)
    p.add_argument('--leafcutter_dir', type=Path, default=Path('/opt/leafcutter'))
    p.add_argument('-o','--output_dir', type=Path, default=Path('.'))
    p.add_argument('--workers', type=int, default=1, help='接头读取和 BED 压缩的核数预算')
    p.add_argument('--bgzip-tabix', type=Path,
                   help='指定支持 --tabix bed 的单线程 bgzip，压缩时同步建索引，须使用新输出目录')
    p.add_argument('--bgzip-level', type=int, default=-1, help='BED 默认沿用 bgzip 的级别')
    args = p.parse_args()
    if args.workers < 1:
        p.error('--workers 需要正整数')
    paths = [line.strip() for line in args.junc_files_list.read_text().splitlines()]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix='leafcutter-'))
    prefix = args.output_dir / args.prefix
    print('scratch', work, flush=True)
    start = monotonic()
    samples, labels, retained = make_counts(prefix, work, paths, args)
    print('counts', len(labels), len(retained), round(monotonic()-start,3), flush=True)
    mapping = strict_mapping(labels, args.exons)
    del labels
    ids, x = normalized(work, retained, len(samples))
    rows, groups = gene_rows(ids, mapping, args.genes_gtf)
    print('normalized and mapped', len(rows), round(monotonic()-start,3), flush=True)
    import pandas as pd
    from sklearn.decomposition import PCA
    lookup = pd.read_csv(args.sample_participant_lookup, sep='\t', header=None, index_col=0, dtype=str).squeeze('columns')
    participants = [lookup[name] for name in samples]
    dest = str(prefix)+'.leafcutter'
    write_bed(dest, rows, x, participants, args.workers, args.bgzip_level, args.bgzip_tabix)
    pd.Series(groups).sort_values().to_csv(dest+'.phenotype_groups.txt', sep='\t',header=False)
    print('BED and Parquet', round(monotonic()-start,3), flush=True)
    pca = PCA(n_components=args.num_pcs, copy=False).fit(x)
    print('PCA solver', pca._fit_svd_solver, flush=True)
    pcs = pca.components_
    pc = pd.DataFrame(pcs, index=[f'PC{i+1}' for i in range(args.num_pcs)],
                      columns=['-'.join(s.split('-')[:2]) for s in samples])
    pc.index.name = 'ID'
    pc.to_csv(dest+'.PCs.txt', sep='\t')
    print('samples', len(samples), 'retained', len(retained), 'intron_gene_rows', len(rows))


if __name__ == '__main__':
    main()

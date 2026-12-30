"""按完整簇过滤，按完整样本列取秩，按输出行分块写出。"""
import gzip
import os
import subprocess
import tempfile
from contextlib import ExitStack

import numpy as np
import _leaf


class RowBlocks(ExitStack):
    """分片均为原版 C 顺序 NPY。按行号范围从各片读取连续区间。"""

    def __init__(self, files):
        super().__init__()
        self.parts = []
        self.columns = 0
        for path in files:
            m = np.load(path, mmap_mode='r')
            if not m.flags.c_contiguous:
                raise ValueError(f'{path} 需要 C 顺序的样本分片')
            # 仅使用 pread。GPFS 默认每个 BufferedReader 预留 8 MiB，82 个分片会叠加。
            f = self.enter_context(path.open("rb", buffering=0))
            self.parts.append((f.fileno(), m.dtype, m.offset, m.shape))
            self.columns += m.shape[1]

    def gather(self, rows):
        out = np.empty((len(rows), self.columns), dtype=self.parts[0][1])
        rows = np.asarray(rows)
        # 两条链上的行号有时相距很远。按已排序行号分段读取，输出仍保持输入次序和重复项。
        order = rows.argsort()
        runs = np.split(order, np.flatnonzero(np.diff(rows[order]) > 256) + 1)
        for where in runs:
            first, last = int(rows[where[0]]), int(rows[where[-1]])
            relative = rows[where] - first
            a = 0
            for fd, dtype, offset, shape in self.parts:
                b = a + shape[1]
                stride = dtype.itemsize * shape[1]
                data = os.pread(fd, (last-first+1)*stride, offset+first*stride)
                src = np.frombuffer(data, dtype).reshape(last-first+1, shape[1])
                out[where, a:b] = src[relative]
                a = b
        return out


def clusters(path, chrom, block_rows):
    # 保留 groupby(sort=False) 的首次出现顺序及组内行序。一个簇绝不拆开。
    groups = {}
    with path.open() as src:
        fields = src.readline().rstrip('\n').split('\t')
        ix = [fields.index(k) for k in ('cluster', 'row', 'count', 'intron', 'genes')]
        first = chrom + '\t'
        for line in src:
            if not line.startswith(first):
                continue
            v = line.rstrip('\n').split('\t')
            group, row, total, intron, genes = (v[j] for j in ix)
            groups.setdefault(group, []).append((int(row), int(total), intron, genes))
    block, starts = [], []
    for group in groups.values():
        if len(block) >= block_rows:
            yield block, np.asarray(starts, dtype=np.uint64)
            block, starts = [], []
        starts.append(len(block))
        block.extend(group)
    if block:
        yield block, np.asarray(starts, dtype=np.uint64)


def varied(frac):
    """保持原样本标准差、严格不等号和零方差时的 NaN 行为。"""
    n = frac.shape[1]
    mean = frac.mean(axis=1, keepdims=True)
    sd = frac.std(axis=1, ddof=1, keepdims=True, mean=mean)
    with np.errstate(invalid='ignore'):
        z = np.abs((frac - mean) / sd)
    return ~(((z < .25).sum(axis=1) >= n-3) & ((z > 6).sum(axis=1) <= 3))


def distinct(frac, minimum):
    return np.frombuffer(_leaf.distinct(frac, minimum), dtype=np.bool_)


def scale_rows(num, den):
    """返回通过缺失和 SD 条件的行号及行内标准化的 FP64 数组。"""
    good = den > 0
    idx = np.flatnonzero(np.count_nonzero(~good, axis=1) <= num.shape[1]*.4)
    y = (num[idx] + .5) / (den[idx] + .5)
    observed = good[idx]
    for i in np.flatnonzero(~observed.all(axis=1)):
        use = observed[i]
        y[i, ~use] = y[i, use].mean()
    # y 在 [0,1] 内且已通过原 SD 限制。无 NaN，中心化和总体 SD
    # 与逐行 preprocessing.scale 的两次归约一致，直接复用 SD。
    mean = y.mean(axis=1, keepdims=True)
    sd = y.std(axis=1, keepdims=True, mean=mean)
    keep = sd[:, 0] >= .005
    y = y[keep]
    y -= mean[keep]
    y /= sd[keep]
    return idx[keep], y


def finish_scaled(f, pieces, path, kept, n, batch):
    """按列存储的 NPY 可以只读当前样本块，无需为 82 个作业反复调入整行。"""
    f.flush()
    with path.open('wb', buffering=0) as dst:
        np.lib.format.write_array_header_1_0(dst, dict(
            descr=np.dtype(np.float64).str, fortran_order=True, shape=(kept, n)))
        for a in range(0, n, batch):
            width = min(n-a, batch)
            slab = np.empty((width, kept))
            first = 0
            for offset, size in pieces:
                raw = os.pread(f.fileno(), width*size*8, offset+a*size*8)
                slab[:, first:first+size] = np.frombuffer(raw, np.float64).reshape(width, size)
                first += size
            slab.tofile(dst)


def filter_chrom(tmp, chrom, n, batch):
    src = RowBlocks(tmp / f'batch{i}.npy' for i in range((n+batch-1)//batch))
    assert src.columns == n
    total = coverage = old_pre = new_pre = old_kept = kept = 0
    pieces = []
    with src, tempfile.TemporaryFile(buffering=0) as scaled, (tmp/f'{chrom}.retained.tsv').open('w') as meta:
        meta.write('chr\tintron\tgenes\told\n')
        for rows, starts in clusters(tmp/'mapped.tsv', chrom, max(1, 1000000//n)):
            total += len(rows)
            counts = src.gather([r[0] for r in rows])
            # 非负整数的非零分子与非零比例一一对应，分母仍含全簇。
            sums = np.empty(len(rows), np.uint64)
            nz = np.empty_like(sums)
            den = np.empty((len(starts), n))
            _leaf.summary(counts, starts, sums, nz, den)
            assert np.array_equal(sums, [r[1] for r in rows])
            ix = np.flatnonzero(nz*100 >= 40*n)
            coverage += len(ix)
            if not len(ix):
                continue
            d = den[np.searchsorted(starts, ix, side='right')-1]
            frac = np.divide(counts[ix], d, where=d>0, out=np.zeros_like(d))
            use = varied(frac)
            ix, d = ix[use], d[use]
            new_pre += len(ix)
            old = nz[ix]*2 >= n
            old[old] = distinct(frac[np.flatnonzero(use)[old]], max(10, n//10))
            old_pre += int(old.sum())
            if chrom == 'chrY' or not len(ix):
                continue
            passed, block = scale_rows(counts[ix], d)
            if not len(passed):
                continue
            pieces.append((scaled.tell(), len(block)))
            np.ascontiguousarray(block.T).tofile(scaled)
            for i in passed:
                _, _, intron, genes = rows[ix[i]]
                meta.write(f'{chrom}\t{intron}\t{genes}\t{old[i]}\n')
            old_kept += int(old[passed].sum())
            kept += len(passed)
        if kept:
            finish_scaled(scaled, pieces, tmp/f'{chrom}.scaled.npy', kept, n, batch)
    with (tmp / f'{chrom}.mask.tsv').open('w') as out:
        out.write('chrom\tinput_introns\tpass_coverage\told_mask\tnew_mask\told_after_sd_missing\tnew_after_sd_missing\n')
        print(chrom, total, coverage, old_pre, new_pre, old_kept, kept, sep='\t', file=out)


def normalize(tmp, chroms, a, b, block):
    from scipy.special import ndtri
    # 只建一次映射。先记总行数，随后按染色体依次读完并释放旧的行主序映射。
    parts = [np.load(tmp/f'{c}.scaled.npy', mmap_mode='r') for c in reversed(chroms)]
    length = sum(map(len, parts))
    x = np.empty((length, b-a))
    offset = 0
    while parts:
        src = parts.pop()
        x[offset:offset+len(src)] = src[:, a:b]
        offset += len(src)
        del src
    # 平均并列秩只有整数或半整数，查表保留原 ndtri 的 FP64 输入。
    table = ndtri((np.arange(2*length-1)*.5+.5)/length)
    column = np.empty(length)
    for j in range(x.shape[1]):
        column[:] = x[:,j]
        _leaf.rank_normal(column, table)
        x[:,j] = column
    np.save(tmp/f'normal{block}.npy', x)


def export_chrom(tmp, out, cohort, chrom, ids, batch, bgzip, level=-1, cache=None, offset=None):
    rows, heads = [], []
    key = chrom.encode()
    with (out/'features.tsv.gz').open('rb') as raw:
        # 仅连续建表有各染色体的 gzip 成员偏移。独立导出仍扫完整张表。
        if offset is not None:
            raw.seek(offset)
        with gzip.GzipFile(fileobj=raw, mode='rb') as stream:
            if offset is None:
                header = stream.readline().split()
                assert header[:4] == [b'matrix_row', b'chr', b'end', b'feature']
            for line in stream:
                ix, c, end, feature, _ = line.split(b'\t', 4)
                if c == key:
                    rows.append(int(ix))
                    heads.append(b'\t'.join((c, end, end, feature)))
                elif offset is not None:
                    break
    src = RowBlocks(tmp/f'normal{i}.npy' for i in range((len(ids)+batch-1)//batch))
    assert src.columns == len(ids)
    path = out/'prepared'/cohort/'splicing'/f'{chrom}.tsv.gz'
    if cache is None:
        cache = _leaf.text_cache()
    step = max(1, 500000//len(ids))
    with src, path.open('wb') as output, (tmp/f'{chrom}.mapped.bin').open('wb', buffering=0) as binary:
        with subprocess.Popen([str(bgzip), '-l', str(level), '-c'], stdin=subprocess.PIPE, stdout=output) as proc:
            with proc.stdin as stream:
                stream.write(('#Chr\tstart\tend\tphenotype_id\t'+'\t'.join(ids)+'\n').encode())
                for a in range(0, len(rows), step):
                    m = src.gather(rows[a:a+step])
                    m.tofile(binary)
                    for j in range(0, len(m), 16):
                        stream.write(_leaf.text_rows(cache, np.float64, m[j:j+16],
                                                     heads[a+j:a+min(j+16, len(m))]))
            if proc.wait():
                raise subprocess.CalledProcessError(proc.returncode, proc.args)
    print('exported', chrom, len(rows), flush=True)

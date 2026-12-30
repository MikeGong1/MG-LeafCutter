"""按原始 GTEx 规则流式过滤已有 LeafCutter perind.counts 文件。"""
import argparse
import gzip
from contextlib import contextmanager
from itertools import islice
from pathlib import Path

import numpy as np

import _leaf
from matrix import distinct


def keep_rows(num, den, labels, *, single_row):
    """原版 pandas 2.3.3 的 mean 和 std 采用不同的归约顺序。"""
    n = num.shape[1]
    covered = np.count_nonzero((num != 0) & (den > 0), axis=1)*2 >= n
    ix = np.flatnonzero(covered)
    keep = np.zeros(len(labels), dtype=bool)
    if not len(ix):
        return keep
    d = den[ix]
    frac = np.divide(num[ix], d, out=np.zeros(d.shape), where=d>0)
    use = distinct(frac, max(10, int(np.floor(n*.1))))
    frac, ix = frac[use], ix[use]
    if not len(ix):
        return keep
    # 多行表的原版 mean 沿非连续轴按列相加，std 先生成行连续副本。
    # 即便本批只有一条候选行，也必须按原整表布局选择求和顺序。
    if single_row:
        mean = frac.mean(axis=1)
    else:
        mean = np.cumsum(frac, axis=1)[:, -1] / n
    z = np.abs((frac - mean[:, None]) / frac.std(axis=1, ddof=1, keepdims=True))
    low = ((z < .25).sum(axis=1) >= n-3) & ((z > 6).sum(axis=1) <= 3)
    for i in ix[~low]:
        keep[i] = not labels[i].startswith(('chrY:', 'Y:'))
    return keep


def open_counts(path, mode):
    return gzip.open(path, mode) if path.suffix == '.gz' else path.open(mode)


class GzipBlocks:
    def __init__(self, out, pool):
        self.out = out
        self.pool = pool
        self.pending = None
        self.buf = bytearray()

    def write(self, data):
        self.buf.extend(data)
        if len(self.buf) >= 1 << 20:
            self.flush()

    def member_offset(self):
        """下一段从独立的 gzip 成员开始，可从压缩文件的该偏移直接读取。"""
        self.flush()
        self.drain()
        return self.out.tell()

    def drain(self):
        if self.pending is not None:
            self.out.write(self.pending.result())
            self.pending = None

    def flush(self):
        if not self.buf:
            return
        # 每个输出最多挂起一个 member。写入顺序固定，异常会在主线程重新抛出。
        if self.pool is None:
            self.out.write(_leaf.gzip_member(self.buf, 3))
        else:
            self.drain()
            self.pending = self.pool.submit(_leaf.gzip_member, bytes(self.buf), 3)
        self.buf.clear()


@contextmanager
def output_file(path, pool=None):
    with path.open('wb') as f:
        if path.suffix == '.gz':
            stream = GzipBlocks(f, pool)
            yield stream
            stream.flush()
            stream.drain()
        else:
            yield f


def filter_file(source, dest):
    with open_counts(source, 'rb') as src, output_file(dest) as out:
        header = src.readline().split()
        n = len(header)-1
        samples = [s.split(b'.', 1)[0] for s in header[1:]]
        out.write(b' '.join(header[:1]+samples)+b'\n')
        total = kept = 0
        while lines := list(islice(src, max(2, 200000//n))):
            num = np.empty((len(lines), n), dtype=np.uint64)
            den = np.empty_like(num)
            _leaf.parse_counts(lines, num, den)
            labels = [line.split(None, 1)[0].decode() for line in lines]
            total += len(lines)
            use = keep_rows(num, den, labels, single_row=total==1)
            for i in np.flatnonzero(use):
                out.write(b' '.join(lines[i].split())+b'\n')
            kept += int(use.sum())
    return kept, total


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('counts', type=Path)
    parser.add_argument('filtered', type=Path)
    args = parser.parse_args()
    kept, total = filter_file(args.counts, args.filtered)
    print(f'{kept}/{total} introns')

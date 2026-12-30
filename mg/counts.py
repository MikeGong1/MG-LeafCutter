"""多个原始接头分片共用一份只读索引，输出沿用原版 C 顺序 uint32 数组。"""
from pathlib import Path

import numpy as np

import _leaf


def write_batch(lookup, paths, out, workers=1):
    index, size = lookup
    np.lib.format.write_array_header_1_0(out, dict(
        descr=np.dtype(np.uint32).str, fortran_order=False, shape=(size, len(paths))))
    _leaf.count(index, paths, out, workers)


def batches(tmp, indices, workers=1):
    lookup = _leaf.index(str(tmp/'possible.tsv'))
    for i in indices:
        paths = (tmp/f'junc{i}.txt').read_text().splitlines()
        with (tmp/f'batch{i}.npy').open('wb') as out:
            write_batch(lookup, paths, out, workers)
        print(i, len(paths), lookup[1], flush=True)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tmp', type=Path, help='含 possible.tsv 和 juncN.txt 的独立工作目录')
    parser.add_argument('batch', type=int, nargs='+', help='原始样本块编号，从 0 开始')
    parser.add_argument('--workers', type=int, default=1, help='块内并行解码的样本数')
    args = parser.parse_args()
    batches(args.tmp, args.batch, args.workers)

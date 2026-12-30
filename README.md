# MGLeafCutter

Splice junction clustering and phenotype preparation based on LeafCutter. Adds native counting, blockwise normalization and indexed BED output.

This repository builds on [davidaknowles/leafcutter](https://github.com/davidaknowles/leafcutter). See the [baseline documentation](https://github.com/MikeGong1/MGLeafCutter/blob/2c9907ef66adf0bfb3092f0ceb6886ee5c046fbb/README.md) and the [MG source revision](https://github.com/MikeGong1/MGLeafCutter/tree/7fc8548193ece1e13977b97844e07fe35a5387fd) for the two code snapshots.

## What changed

- [mg/native.cpp](mg/native.cpp) — Builds a reusable junction index for counting and writing numeric blocks. The Python batch driver reads count shards against the same index.
- [mg/matrix.py](mg/matrix.py) — Scales rows in cluster-aligned blocks and stages the transposed matrix on disk to limit resident memory.
- [mg/gtex.py](mg/gtex.py) — Combines clustering, counting, strand-aware mapping, BED and Parquet export and PCA. The optional one-pass bgzip path builds the index while writing.

## Performance and memory

Four single-core runs on Xeon Gold 6330 from process startup to completed tables. The upstream comparison combines LeafCutter 2c9907e and the GTEx pipeline 728ea22. Both used the same 12 public chromosome 10 libraries, BED12 junctions, reference tables and ten PCs. The optimized workflow used one-pass indexing. Build with Python 3.10 or newer, development headers, zlib and libdeflate. Pass --leafcutter_dir pointing to this checkout. The workflow also needs NumPy, SciPy, pandas, scikit-learn, pyarrow, qtl and tabix.

These measurements come from development builds. Unless specified otherwise, elapsed time and peak RSS are medians across runs. A fresh build can differ with the compiler, linked libraries and input. Times are wall-clock seconds. Speedup is baseline time divided by MG time. Peak RSS is in MiB. Negative RSS changes indicate savings.

| Workload | Baseline (s) | MG (s) | Speedup | Baseline RSS | MG RSS | RSS change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Clustering through phenotype export | 5.11362 | 1.86344 | 2.74× | 170.18 | 164.53 | -3.3% |

## Result agreement and limits

Clusters, counts, filtered records, 968 BED rows, decoded Parquet data, groups, PCs and indexed queries matched. Compressed outputs were compared after decompression. This example did not exercise the differences in strand matching or chromosome X retention. Results apply to the mg workflow, not the upstream differential-splicing model.

## Quick start

Run these commands in an environment with the [upstream prerequisites](https://github.com/MikeGong1/MGLeafCutter/blob/2c9907ef66adf0bfb3092f0ceb6886ee5c046fbb/README.md). Replace example paths with your own.

```bash
git clone --branch mg-optimized https://github.com/MikeGong1/MGLeafCutter.git
cd MGLeafCutter
make -C mg PYTHON=python3
python3 mg/gtex.py --help
```

[Build and usage notes](MG.md) · [Source changes](https://github.com/MikeGong1/MGLeafCutter/compare/2c9907ef66adf0bfb3092f0ceb6886ee5c046fbb...7fc8548193ece1e13977b97844e07fe35a5387fd)

## License

See the [upstream license](LICENSE). MITNC applies only to separately licensable original MG contributions, including the new documentation and benchmark commentary. Upstream materials, third-party components, and rights already granted remain governed by their existing terms. See [MIT + NO CLAUDE (MITNC-1.0)](LICENSE-MG.txt) for the exclusion and its scope.

## Citation

Please cite the original method and identify the software revision used in your analysis. For this MG source snapshot, cite [MikeGong1, MGLeafCutter (2026), 7fc8548193ec](https://github.com/MikeGong1/MGLeafCutter/tree/7fc8548193ece1e13977b97844e07fe35a5387fd). [CITATION.cff](CITATION.cff) contains the software citation.

- [Li et al. Annotation-free quantification of RNA splicing using LeafCutter. Nature Genetics, 2018](https://doi.org/10.1038/s41588-017-0004-9)

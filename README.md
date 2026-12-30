# MG-LeafCutter

Single-core comparison with LeafCutter 2c9907e and GTEx 728ea22 on 12 public libraries.

| Workload | Speedup | Peak RSS vs. baseline |
| --- | ---: | ---: |
| Clustering through phenotype export | 2.74× | 3.3% lower |

Decoded outputs matched. Strand-aware mapping and retention of chromosome X can change the included rows on other inputs.

## Quick start

Download the Linux x86-64 archive and its SHA-256 file from [v1.0.0](https://github.com/MikeGong1/MG-LeafCutter/releases/tag/v1.0.0). Run these commands in the download directory, replacing the example inputs with your own.

```bash
sha256sum -c MG-LeafCutter-v1.0.0-linux-x86_64.tar.gz.sha256
tar -xzf MG-LeafCutter-v1.0.0-linux-x86_64.tar.gz
export PATH="$PWD/MG-LeafCutter-v1.0.0-linux-x86_64/bin:$PATH"
mg-leafcutter junctions.txt exons.tsv genes.gtf run sample-map.tsv --output_dir results
```

This is the accelerated phenotype workflow. Supply one junction file path per line. The optional Julia PCA driver is separate. [Upstream documentation](https://github.com/davidaknowles/leafcutter).

## Citation and license

Cite [MikeGong1, MG-LeafCutter v1.0.0](https://github.com/MikeGong1/MG-LeafCutter/releases/tag/v1.0.0) and the original research listed in [CITATION.cff](CITATION.cff).

[MIT + NO CLAUDE (MITNC-1.0)](LICENSE-MG.txt) covers separately licensable original MG contributions. Upstream and third-party licenses remain in effect.

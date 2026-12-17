# Count latent factorization

Latent gene expression methods for count normalization

**Generated with [OmniBenchmark](https://omnibenchmark.org) v0.4.0**

## Quick Start

### Prerequisites



### Installation

Clone this repository:
```bash
git clone https://github.com/CHANGE_ME/count-factor.git
cd count-factor
```



### Usage

Arguments are parsed with [obkit](https://github.com/omnibenchmark/obkit)
(`r-obkit`), omnibenchmark api 0.8.0. Run from the module root; inputs come from
the CNTFCT stage schema (`src/common/schema/CNTFCT.json`), output paths from
`--output id=PATH`, and every param is required.

```bash
Rscript run.R \
  --rawdata_h5ad path/to/be1.h5ad \
  --filtered_cellids path/to/fi_scrapper_cellids.txt.gz \
  --normalized_selected_h5 path/to/fe_scrapper_normalized_selected.h5 \
  --factorization_type newwave \
  --n_dim 4 \
  --random_seed 42 \
  --output embedding_tsv=out/cntfct_embedding.tsv \
  --output loadings_tsv=out/cntfct_loadings.tsv
```

`--factorization_type` is one of `newwave`, `scgbm` or `glmpca`.

## Citation

If you use this module in your research, please cite it using the information in `CITATION.cff`.

## License

This project is licensed under the BSD-3-Clause License - see the `CITATION.cff` file for details.

---

**Note**: Remember to update the GitHub URL (`CHANGE_ME`) to point to your actual repository!

# Measuring locked-proxy transfer of a frozen accessibility and motif construct

Analysis code and tables of the article *Measuring locked-proxy transfer of a frozen accessibility and motif construct*.

## Description

The study scores a fixed transcription factor by gene matrix, built from chromatin accessibility and motifs, on fifteen tumour single-cell ATAC-seq peak maps. It compares each map with three fixed adult reference graphs (Mantel test), fits an additive model of transcription factors and genes, reports the share of the panel that each map covers, and checks two further data sets.

## Dataset information

**Results.** The JSON files behind the figures and tables are at Zenodo: [doi:10.5281/zenodo.22068177](https://doi.org/10.5281/zenodo.22068177). The folder `receipts/` holds twelve CSV tables; [its README](receipts/README.md) and `Data_Dictionary.csv` describe the columns.

**Peak matrices.** The fifteen matrices are at GEO:

| Overlay | GEO series | Display label |
|---|---|---|
| GSM6449878 | GSE211155 | NSCLC TIL |
| GSM5402772 | GSE178988 | MPNST |
| GSM5124061 | GSE168026 | PDX 390 |
| GSM6044075 | GSE200813 | CRC LM |
| GSM6044073 | GSE200813 | CRC primary |
| GSM7734712 | GSE241745 | IDH-mutant glioma MGH230 |
| GSM7734713 | GSE241745 | IDH-mutant glioma MGH231 |
| GSM8852347 | GSE292194 (SuperSeries GSE292195) | mPCa |
| GSM8462143 | GSE274934 | LUAD ALK |
| GSM6638254 | GSE215758 | osteosarcoma (hg19) |
| GSM5952324 | GSE198565 | medulloblastoma |
| GSE210745_MMlines | GSE210745 | melanoma MM lines |
| GSM8800250 | GSE289851 | pAML xenograft |
| GSM6659807 | GSE216175 | NB MYCN-amp M1 |
| GSE129785_TME-All | GSE129785 | BCC/SCC TME |

The two further checks use GSE284197 (neural Perturb-seq) and other colorectal cancer matrices of GSE200813.

## Code information

| Path | Content |
|---|---|
| `scripts/analysis/mtx_to_h5ad.py`, `convert_melanoma_h5ad.py`, `extract_multiome_peaks.py`, `prepare_tme_h5ad.py`, `subset_nb_h5ad.py` | Convert the GEO files to H5AD |
| `scripts/analysis/run_preflight.py` | Checks the inputs |
| `scripts/analysis/run_tumor_construct.py` | Builds and scores the tumour matrices |
| `scripts/analysis/run_tumor_probe.py`, `job_probe_perm_inline.py` | Ridge probe on held-out transcription factors, and its permutations |
| `scripts/analysis/job_tumor_peer_mantel.py` | Tumour against tumour Mantel tests |
| `scripts/analysis/run_stats_array.py` | Collects the statistics of each map |
| `src/v2/extension/configs/tumor_tissues.json` | List of the fifteen maps |
| `ENVIRONMENT.example` | Environment variables |

## Usage instructions

The tables in `receipts/` can be read directly.

To convert the GEO files, put the 10x peak folders under a folder that contains `datasets/`:

```bash
export SCREG_DATA_ROOT=/path/to/data
python3 scripts/analysis/mtx_to_h5ad.py --help
```

To score the maps again, the scripts also need the adult reference graphs, the modules that build the matrix, and the genome, motif and gene-panel files:

```bash
export SCREG_LOCKED_GRAPHS=/path/to/reference/graphs
python3 scripts/analysis/run_preflight.py --smoke
```

## Requirements

Python 3 and `pip install -r requirements.txt`. The tables were made with Python 3.13.7, anndata 0.12.3, h5py 3.15.1, numpy 2.2.6, pandas 2.3.3, pyfaidx 0.9.0.4, scikit-learn 1.6.1 and scipy 1.16.2. No GPU is needed.

## Methodology

- 446 transcription factors by 1,200 genes
- window from 2 kb upstream of the transcription start site to the end of the gene
- three adult reference graphs, 45 comparisons (Mantel test, Spearman)
- additive fit of transcription factor rows and gene columns
- maps that cover less than 0.90 of the panel are marked
- ridge probe with 311 training and 135 held-out transcription factors, 999 permutations

## Citation

- Fu, Z. and Fu, J. *Measuring locked-proxy transfer of a frozen accessibility and motif construct*.
- Results: https://doi.org/10.5281/zenodo.22068177

Please also cite the studies that deposited the GEO matrices.

## License

The code is under the MIT License (`LICENSE`); the tables and the list of maps are under CC BY 4.0 (`LICENSE-CONTENT.md`).

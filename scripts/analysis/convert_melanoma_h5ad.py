#!/usr/bin/env python3
"""GSE210745 melanoma region-accessibility TSV -> peak x cell h5ad.

Rows are genomic windows (not invented peaks). Columns are MM-line cell ids
(not 10x DNA barcodes). Combined 11-line overlay, not a single GSM library.
"""
from __future__ import annotations

import gzip
import json
import os
from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

_data = os.environ.get("SCREG_DATA_ROOT")
if not _data:
    raise RuntimeError(
        "Set SCREG_DATA_ROOT to a local directory that contains datasets/. "
        "Download the peak-by-cell matrices from GEO."
    )
PILOTS = Path(_data) / "datasets" / "extension_pilots" / (os.environ.get("SCREG_PILOT_PREFIX", "") + "melanoma_gse210745")
TSV = PILOTS / "GSE210745_mm_lines_region_accessibility_matrix.tsv.gz"
META = PILOTS / "GSE210745_mm_lines_cell_metadata.tsv.gz"
OUT = PILOTS / "gse210745_mm_lines_peaks.h5ad"


def main() -> None:
    df = pd.read_csv(TSV, sep="\t", index_col=0, compression="gzip")
    peaks = [str(i) for i in df.index]
    bcs = [str(c) for c in df.columns]
    # TSV is peak x cell; AnnData is cell x peak.
    x = sparse.csr_matrix(df.to_numpy(dtype=np.float32)).T.tocsr()
    adata = ad.AnnData(x)
    adata.obs_names = bcs
    adata.var_names = peaks
    if META.exists():
        meta = pd.read_csv(META, sep="\t", index_col=0, compression="gzip")
        meta.index = meta.index.astype(str)
        adata.obs = meta.reindex(adata.obs_names)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(OUT, compression="gzip")
    rec = {
        "overlay": "GSE210745_MMlines",
        "series": "GSE210745",
        "disease": "melanoma",
        "h5ad": str(OUT),
        "bytes": OUT.stat().st_size,
        "n_cells": int(adata.n_obs),
        "n_peaks": int(adata.n_vars),
        "peak0": peaks[0],
        "bc0": bcs[0],
        "n_mm_lines": int(adata.obs["MMline"].nunique()) if "MMline" in adata.obs else None,
        "utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%MZ"),
    }
    (OUT.parent / "CONVERT.json").write_text(json.dumps(rec, indent=2) + "\n")
    print(json.dumps(rec, indent=2))


if __name__ == "__main__":
    main()

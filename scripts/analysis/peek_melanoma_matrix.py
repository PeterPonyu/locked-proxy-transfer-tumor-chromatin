#!/usr/bin/env python3
"""Peek melanoma region accessibility matrix (no scoring)."""
from __future__ import annotations

import gzip
import os
from pathlib import Path

_data = os.environ.get("SCREG_DATA_ROOT")
if not _data:
    raise SystemExit(
        "Set SCREG_DATA_ROOT to a local directory that contains datasets/. "
        "Download the peak-by-cell matrices from GEO."
    )
_pilot = Path(_data) / "datasets" / "extension_pilots" / (os.environ.get("SCREG_PILOT_PREFIX", "") + "melanoma_gse210745")
p = _pilot / "GSE210745_mm_lines_region_accessibility_matrix.tsv.gz"
meta = _pilot / "GSE210745_mm_lines_cell_metadata.tsv.gz"
print("matrix_bytes", p.stat().st_size)
with gzip.open(p, "rt") as f:
    header = f.readline().rstrip("\n")
    cols = header.split("\t")
    print("n_cols", len(cols), "col0", cols[0], "col1", cols[1] if len(cols) > 1 else None, "col_last", cols[-1])
    rows = []
    for i, ln in enumerate(f):
        rows.append(ln.split("\t", 1)[0])
        if i >= 7:
            break
    print("row_ids", rows)
with gzip.open(meta, "rt") as f:
    for i, ln in enumerate(f):
        print("meta", ln.rstrip()[:200])
        if i >= 6:
            break

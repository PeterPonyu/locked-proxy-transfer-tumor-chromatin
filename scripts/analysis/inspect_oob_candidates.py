#!/usr/bin/env python3
"""hg38 in-bounds + barcode DNA check for local tumor candidates."""
from __future__ import annotations

import json
import os
import re
from pathlib import Path

import anndata as ad

ROOT = Path(__file__).resolve().parents[2]
FAI = Path(os.environ.get("SCREG_HG38_FAI", ROOT / "data" / "genome" / "hg38.fa.fai"))
_data = os.environ.get("SCREG_DATA_ROOT")
if os.environ.get("SCREG_ATAC_DATA"):
    ATAC = Path(os.environ["SCREG_ATAC_DATA"])
elif _data:
    ATAC = Path(_data) / "datasets" / "ATAC_data"
else:
    raise SystemExit(
        "Set SCREG_DATA_ROOT or SCREG_ATAC_DATA. Download the matrices from GEO."
    )
PEAK_RE = re.compile(r"^(chr[^:]+):(\d+)-(\d+)$")
BC_RE = re.compile(r"^[ACGTN]{8,}([._-]\d+)?$", re.I)
FILES = [
    "GSM8462143_AL05_ATAC_filtered_peak_bc_matrix.h5ad",
    "GSM6638254_filtered_peak_bc_matrix.h5ad",
]


def main() -> None:
    sizes = {}
    for ln in FAI.read_text().splitlines():
        chrom, n, *_ = ln.split("\t")
        sizes[chrom] = int(n)
    out = []
    for name in FILES:
        path = ATAC / name
        A = ad.read_h5ad(path, backed="r")
        peaks = [str(p) for p in A.var_names]
        bcs = [str(b) for b in A.obs_names]
        parsed = inb = 0
        chroms = {}
        for pk in peaks:
            m = PEAK_RE.match(pk)
            if not m:
                continue
            parsed += 1
            chrom, a, b = m.group(1), int(m.group(2)), int(m.group(3))
            chroms[chrom] = chroms.get(chrom, 0) + 1
            if chrom in sizes and 0 <= a < b <= sizes[chrom] + 1:
                inb += 1
        n_dna = sum(1 for b in bcs[: min(200, len(bcs))] if BC_RE.match(b))
        rec = {
            "file": name,
            "n_cells": int(A.n_obs),
            "n_peaks": int(A.n_vars),
            "frac_parsed": round(parsed / max(len(peaks), 1), 6),
            "frac_hg38_in_bounds": round(inb / max(len(peaks), 1), 6),
            "n_peaks_beyond_hg38": parsed - inb,
            "barcode_dna_in_first_200": n_dna,
            "bc0": bcs[0],
            "n_chroms": len(chroms),
            "has_chr1_2_X": {"chr1", "chr2", "chrX"}.issubset(chroms),
            "verify_ok": (
                A.n_obs >= 300
                and A.n_vars >= 1000
                and parsed / max(len(peaks), 1) >= 0.99
                and inb / max(len(peaks), 1) >= 0.95
                and n_dna >= 180
                and {"chr1", "chr2", "chrX"}.issubset(chroms)
            ),
        }
        A.file.close()
        out.append(rec)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()

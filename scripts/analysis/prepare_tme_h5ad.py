#!/usr/bin/env python3
"""GSE129785 TME-All mtx + peaks -> hg38 liftOver h5ad (TME column).

Skip RAW.tar and Hematopoiesis-All. Peak universe is TME-shared, not DESCARTES File_S1.
NCBI names the matrix ``*.mtx.gz`` but serves uncompressed Matrix Market text
(Content-Type application/x-gzip, payload starts with ``%%MatrixMarket``).
Integrity is CL bytes + NNZ match, not ``gzip -t``.
ONE overlay: do not split Satpathy groups into extra Mantel rows.
"""
from __future__ import annotations

import gzip
import json
import os
import re
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, TextIO

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "analysis"))
from analysis_common import FAI, assert_no_http  # noqa: E402
from prepare_organ_h5ad import (  # noqa: E402
    CHAIN,
    load_chrom_sizes,
    load_or_build_map,
    to_colon,
    uniquify,
)

_data = os.environ.get("SCREG_DATA_ROOT")
if not _data:
    raise RuntimeError(
        "Set SCREG_DATA_ROOT to a local directory that contains datasets/. "
        "Download the peak-by-cell matrices from GEO."
    )
PILOTS = Path(_data) / "datasets" / "extension_pilots"
TME_DIR = PILOTS / "tme_gse129785"
MTX = TME_DIR / "GSE129785_scATAC-TME-All.mtx.gz"
PEAKS = TME_DIR / "GSE129785_scATAC-TME-All.peaks.txt.gz"
BCS = TME_DIR / "GSE129785_scATAC-TME-All.cell_barcodes.txt.gz"
# Separate map: TME peaks ≠ DESCARTES File_S1
MAP_CACHE = PILOTS / "liftover" / "tme_gse129785_hg19_to_hg38.tsv.gz"
H5AD = TME_DIR / "gse129785_tme_all_peaks.h5ad"
UNDERSCORE = re.compile(r"^(chr[^_]+)_(\d+)_(\d+)$")
PEAK_HEADERS = {"feature", "peaks", "peak", "name"}
MTX_CL = 4850667910


def _is_gzip(path: Path) -> bool:
    with path.open("rb") as f:
        return f.read(2) == b"\x1f\x8b"


def _open_text(path: Path) -> TextIO:
    if _is_gzip(path):
        return gzip.open(path, "rt")  # type: ignore[return-value]
    return path.open("rt")


def _tme_to_colon(name: str) -> str:
    name = name.split("\t")[0].strip()
    m = UNDERSCORE.match(name)
    if m:
        return f"{m.group(1)}:{m.group(2)}-{m.group(3)}"
    return to_colon(name)


def _tme_group(bc: str) -> str:
    """Annotate Satpathy prefixes; scoring still keeps one overlay."""
    if "#" in bc:
        return bc.split("#", 1)[0]
    raw = bc.replace("#", "_").replace(".", "_")
    parts = [p for p in raw.replace("-", "_").split("_") if p]
    if parts and (parts[0].upper().startswith("SU") or parts[0].upper().startswith("BCC")
                  or parts[0].upper().startswith("SCC")):
        return "_".join(parts[:3]) if len(parts) >= 3 else "_".join(parts[:2])
    return "TME_All"


def _read_peaks(path: Path) -> list[str]:
    with _open_text(path) as f:
        lines = [ln.rstrip("\n") for ln in f if ln.strip()]
    if lines and lines[0].split("\t")[0].strip().lower() in PEAK_HEADERS:
        lines = lines[1:]
    return [_tme_to_colon(x) for x in lines]


def _read_barcodes(path: Path) -> tuple[list[str], list[str]]:
    with _open_text(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        if "Group_Barcode" in header or "Barcodes" in header:
            gi = header.index("Group") if "Group" in header else None
            bi = header.index("Group_Barcode") if "Group_Barcode" in header else header.index("Barcodes")
            bcs: list[str] = []
            groups: list[str] = []
            for ln in f:
                if not ln.strip():
                    continue
                parts = ln.rstrip("\n").split("\t")
                bc = parts[bi]
                bcs.append(bc)
                groups.append(parts[gi] if gi is not None else _tme_group(bc))
            return bcs, groups
        rest = [header[0]]
        rest.extend(ln.rstrip("\n").split("\t")[0] for ln in f if ln.strip())
        if rest and rest[0].lower() in {"barcode", "barcodes", "cell"}:
            rest = rest[1:]
        return rest, [_tme_group(b) for b in rest]


def _read_mtx_cells_by_peaks(path: Path, n_peaks: int, n_cells: int) -> sparse.csr_matrix:
    """Stream Matrix Market (peaks × cells, 1-indexed) to cells × peaks CSR float32."""
    with _open_text(path) as f:
        header = ""
        for ln in f:
            if ln.startswith("%"):
                continue
            header = ln
            break
        nrows, ncols, nnz = (int(x) for x in header.split())
        if nrows != n_peaks or ncols != n_cells:
            raise ValueError(
                f"mtx header {nrows}x{ncols} nnz={nnz} vs peaks={n_peaks} barcodes={n_cells}"
            )
        rows = np.empty(nnz, dtype=np.int32)
        cols = np.empty(nnz, dtype=np.int32)
        data = np.empty(nnz, dtype=np.float32)
        i = 0
        for ln in f:
            if not ln.strip():
                continue
            a, b, v = ln.split()
            rows[i] = int(a) - 1
            cols[i] = int(b) - 1
            data[i] = float(v)
            i += 1
            if i % 20_000_000 == 0:
                print(f"  mtx triplets {i}/{nnz}", flush=True)
        if i != nnz:
            raise ValueError(f"mtx nnz short: read {i} want {nnz}")
    # MTX is peaks × cells; construct wants cells × peaks.
    X = sparse.csr_matrix((data, (cols, rows)), shape=(n_cells, n_peaks), dtype=np.float32)
    return X


def build() -> dict[str, Any]:
    assert_no_http()
    for p in (MTX, PEAKS, BCS, CHAIN, FAI):
        if not Path(p).exists():
            raise FileNotFoundError(p)
    if MTX.stat().st_size != MTX_CL:
        raise ValueError(f"TME mtx size {MTX.stat().st_size} != CL {MTX_CL}")
    t0 = time.time()
    peaks_raw = _read_peaks(PEAKS)
    barcodes, groups = _read_barcodes(BCS)
    print(
        json.dumps({"peaks": len(peaks_raw), "barcodes": len(barcodes), "mtx_gzip": _is_gzip(MTX)}),
        flush=True,
    )
    X = _read_mtx_cells_by_peaks(MTX, len(peaks_raw), len(barcodes))
    print(f"mtx csr {X.shape} nnz={X.nnz}", flush=True)
    fai = load_chrom_sizes(FAI)
    import prepare_organ_h5ad as poh  # noqa: WPS433

    old = poh.MAP_CACHE
    poh.MAP_CACHE = MAP_CACHE
    try:
        mp = load_or_build_map(peaks_raw, fai)
    finally:
        poh.MAP_CACHE = old
    keep_idx = [j for j, p in enumerate(peaks_raw) if p in mp]
    Xk = X[:, np.asarray(keep_idx, dtype=np.int64)]
    del X
    hg19_kept = [peaks_raw[j] for j in keep_idx]
    hg38 = uniquify([mp[p] for p in hg19_kept])
    var = pd.DataFrame(index=hg38)
    var["hg19_peak"] = hg19_kept
    var["genome"] = "hg38_liftover"
    se = np.array([[int(x) for x in p.split(":")[1].split("-")] for p in hg38])
    var["chr"] = [p.split(":")[0] for p in hg38]
    var["start"] = se[:, 0]
    var["end"] = se[:, 1]
    obs = pd.DataFrame(index=pd.Index(barcodes, name="barcode"))
    obs["tme_group"] = groups
    obs["disease"] = "BCC_SCC_TME"
    A = ad.AnnData(X=Xk, obs=obs, var=var)
    A.uns["genome"] = "hg38_liftover"
    A.uns["source_genome"] = "hg19"
    A.uns["track"] = "tumor"
    A.uns["role"] = "tme_column"
    A.uns["shared_peak_map"] = True
    A.uns["one_overlay"] = True
    A.uns["series"] = "GSE129785"
    A.uns["accession"] = "GSE129785_TME-All"
    TME_DIR.mkdir(parents=True, exist_ok=True)
    A.write_h5ad(H5AD, compression="gzip")
    vc = obs["tme_group"].value_counts().to_dict()
    rec = {
        "track": "tumor",
        "role": "tme_atlas",
        "shared_peak_map": True,
        "one_overlay": True,
        "h5ad": str(H5AD),
        "bytes": H5AD.stat().st_size,
        "n_cells": int(A.n_obs),
        "n_peaks_hg19": len(peaks_raw),
        "n_peaks_hg38_liftover": int(A.n_vars),
        "frac_lifted": round(A.n_vars / max(len(peaks_raw), 1), 6),
        "n_tme_groups": int(obs["tme_group"].nunique()),
        "tme_group_counts": {str(k): int(v) for k, v in list(vc.items())[:40]},
        "mtx_is_gzip": _is_gzip(MTX),
        "mtx_bytes": MTX.stat().st_size,
        "mtx_cl": MTX_CL,
        "genome": "hg38_liftover",
        "source_genome": "hg19",
        "wall_s": round(time.time() - t0, 1),
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%MZ"),
    }
    (TME_DIR / "gse129785_tme_all_peaks.qc.json").write_text(json.dumps(rec, indent=2) + "\n")
    fetch = {
        "name": MTX.name,
        "bytes": MTX.stat().st_size,
        "want": MTX_CL,
        "match": True,
        "payload": "uncompressed_mtx_misnamed_gz",
        "nnz": int(Xk.nnz),
        "header_dims": [len(peaks_raw), len(barcodes)],
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE129nnn/GSE129785/suppl/GSE129785_scATAC-TME-All.mtx.gz",
        "utc": rec["generated_utc"],
    }
    (TME_DIR / "GSE129785_scATAC-TME-All.mtx.gz.FETCH.json").write_text(
        json.dumps(fetch, indent=2) + "\n"
    )
    print(json.dumps({k: rec[k] for k in (
        "n_cells", "n_peaks_hg38_liftover", "frac_lifted", "n_tme_groups", "bytes", "wall_s"
    )}, indent=2), flush=True)
    return rec


if __name__ == "__main__":
    raise SystemExit(0 if build() else 1)

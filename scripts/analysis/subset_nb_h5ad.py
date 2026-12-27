#!/usr/bin/env python3
"""Subset GSE216175 series peak matrix to one GEO-verified infiltrated sample.

Series h5 mixes 5 non-infiltrated controls with 11 neuroblastoma BM samples.
Barcode suffix map is GSE216175_barcodes_samples.csv.gz. Do not invent peaks.
"""
from __future__ import annotations

import argparse
import gzip
import json
from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse


def _decode(x) -> str:
    if isinstance(x, bytes):
        return x.decode("utf-8")
    return str(x)


def load_suffix_map(path: Path) -> dict[str, str]:
    with gzip.open(path, "rt") as f:
        df = pd.read_csv(f)
    return {str(r.sample): str(r.barcode_suffix) for r in df.itertuples(index=False)}


def extract(h5_path: Path, map_path: Path, sample_id: str, out: Path, *, gsm: str) -> dict:
    smap = load_suffix_map(map_path)
    if sample_id not in smap:
        raise KeyError(f"{sample_id} not in {sorted(smap)}")
    want = smap[sample_id]
    with h5py.File(h5_path, "r") as f:
        grp = f["matrix"]
        data = grp["data"][:]
        indices = grp["indices"][:]
        indptr = grp["indptr"][:]
        shape = tuple(int(x) for x in grp["shape"][:])
        peaks = [_decode(x) for x in grp["features"]["id"][:]] if "id" in grp["features"] else None
        names = [_decode(x) for x in grp["features"]["name"][:]]
        barcodes = [_decode(x) for x in grp["barcodes"][:]]
        intervals = None
        if "interval" in grp["features"]:
            intervals = [_decode(x) for x in grp["features"]["interval"][:]]
    mat = sparse.csc_matrix((data, indices, indptr), shape=shape)
    keep_bc = []
    for i, bc in enumerate(barcodes):
        suffix = bc.split("-")[-1] if "-" in bc else ""
        if suffix == want:
            keep_bc.append(i)
    if len(keep_bc) < 300:
        raise RuntimeError(f"{sample_id} suffix={want} n_cells={len(keep_bc)}<300")
    mat = mat[:, keep_bc].T.tocsr().astype(np.float32)
    peak_names = intervals if intervals else (peaks or names)
    adata = ad.AnnData(mat)
    adata.obs_names = [barcodes[i] for i in keep_bc]
    adata.var_names = [str(p) for p in peak_names]
    out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out, compression="gzip")
    rec = {
        "gsm": gsm,
        "sample_id": sample_id,
        "barcode_suffix": want,
        "h5ad": str(out),
        "bytes": out.stat().st_size,
        "n_cells": int(adata.n_obs),
        "n_peaks": int(adata.n_vars),
        "peak0": str(peak_names[0]) if peak_names else None,
        "bc0": adata.obs_names[0],
        "utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%MZ"),
    }
    (out.parent / f"{out.stem}.CONVERT.json").write_text(json.dumps(rec, indent=2) + "\n")
    return rec


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--h5", type=Path, required=True)
    p.add_argument("--map", type=Path, required=True)
    p.add_argument("--sample-id", required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--gsm", required=True)
    args = p.parse_args()
    print(json.dumps(extract(args.h5, args.map, args.sample_id, args.out, gsm=args.gsm), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

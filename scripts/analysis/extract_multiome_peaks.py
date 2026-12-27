#!/usr/bin/env python3
"""Extract Peak rows from a 10x multiome filtered_feature_bc_matrix.h5.

Does not invent peaks: keeps only features already typed as Peaks / interval.
"""
from __future__ import annotations

import argparse
import json
from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
from scipy import sparse


def _decode(x) -> str:
    if isinstance(x, bytes):
        return x.decode("utf-8")
    return str(x)


def extract(h5_path: Path, out: Path, *, gsm: str) -> dict:
    with h5py.File(h5_path, "r") as f:
        grp = f["matrix"]
        data = grp["data"][:]
        indices = grp["indices"][:]
        indptr = grp["indptr"][:]
        shape = tuple(int(x) for x in grp["shape"][:])
        features = grp["features"]
        names = [_decode(x) for x in features["name"][:]]
        ftype = [_decode(x) for x in features["feature_type"][:]]
        barcodes = [_decode(x) for x in grp["barcodes"][:]]
        intervals = None
        if "interval" in features:
            intervals = [_decode(x) for x in features["interval"][:]]
    # 10x CSC: shape = (n_features, n_cells)
    mat = sparse.csc_matrix((data, indices, indptr), shape=shape)
    keep = np.array(
        [("peak" in t.lower()) or ("interval" in t.lower()) or t == "Peaks" for t in ftype]
    )
    if keep.sum() == 0:
        raise RuntimeError(f"no Peak features in {h5_path}; types={sorted(set(ftype))}")
    mat = mat[keep, :].T.tocsr().astype(np.float32)
    peak_names = []
    for i, flag in enumerate(keep):
        if not flag:
            continue
        if intervals is not None and intervals[i] and intervals[i] != "NA":
            peak_names.append(intervals[i])
        else:
            peak_names.append(names[i])
    adata = ad.AnnData(mat)
    adata.obs_names = barcodes
    adata.var_names = peak_names
    out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out, compression="gzip")
    rec = {
        "gsm": gsm,
        "src": str(h5_path),
        "h5ad": str(out),
        "bytes": out.stat().st_size,
        "n_cells": int(adata.n_obs),
        "n_peaks": int(adata.n_vars),
        "n_features_total": int(shape[0]),
        "feature_types": sorted(set(ftype)),
        "peak0": peak_names[0] if peak_names else None,
        "bc0": barcodes[0] if barcodes else None,
        "utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%MZ"),
    }
    (out.parent / f"{out.stem}.CONVERT.json").write_text(json.dumps(rec, indent=2) + "\n")
    return rec


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--h5", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--gsm", required=True)
    args = p.parse_args()
    print(json.dumps(extract(args.h5, args.out, gsm=args.gsm), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Convert a GEO peak x cell mtx (+ peaks + barcodes) to h5ad without calling peaks.

Keeps all parsed peak names. Does not invent peaks from fragments.
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse
from scipy.io import mmread

HYPHEN = re.compile(r"^(chr[^:\s]+)-(\d+)-(\d+)$")
COLON = re.compile(r"^(chr[^:\s]+):(\d+)-(\d+)$")
UNDERSCORE = re.compile(r"^(chr[^_\s]+)_(\d+)_(\d+)$")
BED = re.compile(r"^(chr\S+)\s+(\d+)\s+(\d+)")


def to_colon(name: str) -> str:
    name = name.strip().split("\t")[0].strip()
    m = COLON.match(name)
    if m:
        return f"{m.group(1)}:{m.group(2)}-{m.group(3)}"
    m = HYPHEN.match(name) or UNDERSCORE.match(name)
    if m:
        return f"{m.group(1)}:{m.group(2)}-{m.group(3)}"
    m = BED.match(name)
    if m:
        return f"{m.group(1)}:{m.group(2)}-{m.group(3)}"
    return name


def uniquify(names: list[str]) -> list[str]:
    seen: dict[str, int] = {}
    out = []
    for n in names:
        k = seen.get(n, 0)
        seen[n] = k + 1
        out.append(n if k == 0 else f"{n}__{k}")
    return out


def _open(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open("rt")


def read_names(path: Path) -> list[str]:
    out = []
    with _open(path) as f:
        for ln in f:
            ln = ln.rstrip("\n")
            if not ln:
                continue
            out.append(to_colon(ln))
    return out


def read_bed_peaks(path: Path) -> list[str]:
    out = []
    with _open(path) as f:
        for ln in f:
            ln = ln.rstrip("\n")
            if not ln or ln.startswith("#") or ln.startswith("track"):
                continue
            parts = ln.split("\t")
            if len(parts) >= 3 and parts[1].isdigit() and parts[2].isdigit():
                chrom = parts[0]
                if not chrom.startswith("chr"):
                    chrom = f"chr{chrom}"
                out.append(f"{chrom}:{parts[1]}-{parts[2]}")
            else:
                out.append(to_colon(ln))
    return out


def convert(mtx: Path, peaks: Path, barcodes: Path, out: Path, *, gsm: str) -> dict:
    peak_names = read_bed_peaks(peaks) if "bed" in peaks.name.lower() else read_names(peaks)
    bcs = read_names(barcodes)
    mat = mmread(str(mtx))
    if not sparse.issparse(mat):
        mat = sparse.csr_matrix(mat)
    if mat.shape[0] == len(peak_names) and mat.shape[1] == len(bcs):
        x = mat.T.tocsr()
    elif mat.shape[1] == len(peak_names) and mat.shape[0] == len(bcs):
        x = mat.tocsr()
    else:
        raise ValueError(
            f"mtx {mat.shape} vs n_peaks={len(peak_names)} n_barcodes={len(bcs)}"
        )
    peak_names = uniquify(peak_names)
    adata = ad.AnnData(x.astype(np.float32))
    adata.obs_names = bcs
    adata.var_names = peak_names
    out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out, compression="gzip")
    rec = {
        "gsm": gsm,
        "h5ad": str(out),
        "bytes": out.stat().st_size,
        "n_cells": int(adata.n_obs),
        "n_peaks": int(adata.n_vars),
        "mtx_shape": list(mat.shape),
        "peak0": peak_names[0] if peak_names else None,
        "utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%MZ"),
    }
    (out.parent / f"{out.stem}.CONVERT.json").write_text(json.dumps(rec, indent=2) + "\n")
    return rec


def main() -> int:
    p = argparse.ArgumentParser(description="peak mtx -> h5ad")
    p.add_argument("--mtx", type=Path, required=True)
    p.add_argument("--peaks", type=Path, required=True)
    p.add_argument("--barcodes", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--gsm", required=True)
    args = p.parse_args()
    rec = convert(args.mtx, args.peaks, args.barcodes, args.out, gsm=args.gsm)
    print(json.dumps(rec, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

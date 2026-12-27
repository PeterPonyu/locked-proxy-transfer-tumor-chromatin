#!/usr/bin/env python3
"""Peer Mantel among tumor G_ATAC graphs (existing NPZ).

Minutes-class. Different job from the cross-organ peer Mantel job.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "analysis"))
sys.path.insert(0, str(ROOT / "scripts" / "rtx"))
sys.path.insert(0, str(ROOT / "src" / "v2" / "extension"))

from construct_hooks import _load_consensus, _pair_mantel_decomp  # noqa: E402
from analysis_common import assert_no_http, write_json  # noqa: E402
from stats_io import load_stats, save_stats, utc_now  # noqa: E402

# stats_io addresses each frozen stats document by track name.
TRACK = "tumor"


def _display_label(row: dict[str, Any]) -> str:
    if row.get("display_label"):
        return str(row["display_label"])
    disease = str(row.get("disease") or "").strip()
    cell = str(row.get("cell") or "").strip()
    blob = f"{disease} {cell}".upper()
    if "TIL" in blob or "ETREG" in blob:
        return f"{disease} TIL" if disease else (cell or str(row.get("gsm")))
    if disease:
        return disease.replace("_", " ")
    return cell.replace("_", " ") or str(row.get("gsm"))


def run(*, force: bool = False) -> dict[str, Any]:
    assert_no_http()
    t0 = time.time()
    doc = load_stats(TRACK)
    if doc.get("peer_mantel") and not force:
        report = {
            "job": "job_tumor_peer_mantel",
            "skipped": True,
            "reason": "peer_mantel already present",
            "wall_s": round(time.time() - t0, 3),
        }
        print(json.dumps(report, indent=2))
        return report

    rows = list(doc.get("rows") or [])
    if len(rows) < 2:
        raise RuntimeError("job_tumor_peer_mantel needs >=2 tumor G_ATAC rows")

    graphs: list[tuple[str, str, Any, Any]] = []
    for row in rows:
        row["display_label"] = _display_label(row)
        rel = row.get("g_atac_path")
        if not rel:
            raise FileNotFoundError(f"missing g_atac_path for {row.get('gsm')}")
        npz = ROOT / rel
        if not npz.exists():
            raise FileNotFoundError(npz)
        ga, tf = _load_consensus(npz)
        graphs.append((str(row["gsm"]), str(row["display_label"]), ga, tf))

    n = len(graphs)
    mat = [[1.0 if i == j else None for j in range(n)] for i in range(n)]
    pairs: list[dict[str, Any]] = []
    for i in range(n):
        peers: dict[str, Any] = {}
        for j in range(n):
            if i == j:
                continue
            if mat[i][j] is None:
                rec = _pair_mantel_decomp(
                    graphs[i][0], graphs[i][2], graphs[i][3],
                    graphs[j][0], graphs[j][2], graphs[j][3],
                )
                rec["status"] = "ok"
                rho = rec["observed_spearman"]
                mat[i][j] = rho
                mat[j][i] = rho
                pairs.append(rec)
            peers[graphs[j][0]] = {"observed_spearman": mat[i][j], "status": "ok"}
        rows[i]["mantel_vs_peers"] = peers

    doc["peer_mantel"] = {
        "job": "job_tumor_peer_mantel",
        "n": n,
        "gsms": [g[0] for g in graphs],
        "labels": [g[1] for g in graphs],
        "observed_spearman": mat,
        "pairs": pairs,
        "generated_utc": utc_now(),
    }
    written = save_stats(TRACK, doc, write_json)
    report = {
        "job": "job_tumor_peer_mantel",
        "n": n,
        "n_pairs": len(pairs),
        "written": written,
        "wall_s": round(time.time() - t0, 3),
        "generated_utc": utc_now(),
    }
    print(json.dumps(report, indent=2))
    return report


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Tumor-tumor peer Mantel")
    p.add_argument("--force", action="store_true")
    args = p.parse_args(argv)
    run(force=args.force)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

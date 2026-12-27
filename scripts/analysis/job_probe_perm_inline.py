#!/usr/bin/env python3
"""Inline probe perm fields from existing tf_probe_eval.json / gate_disclosure.json.

Seconds-class assembler. Does not re-run RidgeCV or permutations. Not FM.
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

from analysis_common import assert_no_http, write_json  # noqa: E402
from stats_io import load_stats, save_stats, utc_now  # noqa: E402

# stats_io addresses each frozen stats document by track name.
TRACK = "tumor"


def _load(path: Path) -> dict[str, Any] | None:
    if not path.exists():
        return None
    return json.loads(path.read_text())


def _perm_from_eval(eval_doc: dict[str, Any] | None) -> dict[str, Any]:
    if not eval_doc:
        return {}
    arm = eval_doc.get("primary_arm") or "edge_only"
    fams = (eval_doc.get("results") or {}).get(arm) or {}
    out: dict[str, Any] = {}
    for fam, rec in fams.items():
        perm = rec.get("perm_null") or {}
        out[str(fam)] = {
            "adjusted_rho_mean": rec.get("adjusted_rho_mean"),
            "marginal_rho_mean": rec.get("marginal_rho_mean"),
            "perm_p": perm.get("perm_p"),
            "n_perm": perm.get("n_perm") or eval_doc.get("n_perm"),
            "n_test": rec.get("adjusted_rho_n_ok") or eval_doc.get("n_test_tfs"),
        }
    return out


def _perm_from_gate(gate: dict[str, Any] | None) -> dict[str, Any]:
    if not gate:
        return {}
    fams = ((gate.get("probe") or {}).get("proxy_families")) or {}
    out: dict[str, Any] = {}
    for fam, rec in fams.items():
        out[str(fam)] = {
            "adjusted_rho_mean": rec.get("adjusted_rho_mean"),
            "marginal_rho_mean": rec.get("marginal_rho_mean"),
            "perm_p": rec.get("perm_p"),
            "n_perm": rec.get("n_perm"),
        }
    return out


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


def _complete(perm: dict[str, Any]) -> bool:
    if not perm:
        return False
    return all(isinstance(v, dict) and v.get("perm_p") is not None for v in perm.values())


def run(*, force: bool = False, track: str = TRACK) -> dict[str, Any]:
    assert_no_http()
    t0 = time.time()
    if track != TRACK:
        raise ValueError(f"this wall publishes the {TRACK} track only, got {track}")
    doc = load_stats(track)
    n_filled = 0
    skipped = 0
    for row in doc.get("rows") or []:
        if not row.get("display_label"):
            row["display_label"] = _display_label(row)
        existing = row.get("probe_edge_only_perm") or {}
        if _complete(existing) and not force:
            skipped += 1
            continue
        probe_path = row.get("probe_path")
        gate_path = row.get("gate_path")
        eval_doc = _load(ROOT / probe_path) if probe_path else None
        gate = _load(ROOT / gate_path) if gate_path else None
        perm = _perm_from_eval(eval_doc) or _perm_from_gate(gate)
        if not perm:
            raise FileNotFoundError(
                f"job_probe_perm_inline: no perm sidecar for {row.get('gsm')}"
            )
        if not _complete(perm):
            raise ValueError(
                f"job_probe_perm_inline: perm_p missing for {row.get('gsm')}"
            )
        row["probe_edge_only_perm"] = perm
        n_filled += 1
    written = save_stats(track, doc, write_json)
    wall = time.time() - t0
    report = {
        "job": "job_probe_perm_inline",
        "track_id": track,
        "n_filled": n_filled,
        "n_skipped": skipped,
        "n_rows": len(doc.get("rows") or []),
        "written": written,
        "wall_s": round(wall, 3),
        "generated_utc": utc_now(),
    }
    print(json.dumps(report, indent=2))
    return report


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Inline probe perm fields into stats_array")
    p.add_argument("--force", action="store_true")
    args = p.parse_args(argv)
    run(force=args.force)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

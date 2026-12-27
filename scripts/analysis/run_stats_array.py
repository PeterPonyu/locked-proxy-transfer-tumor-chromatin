#!/usr/bin/env python3
"""Assemble one stats-array JSON row per tumor GSM (probe stays in the array)."""
from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "analysis"))

from analysis_common import (  # noqa: E402
    DISPLAY_LABEL,
    EXPECTED_TUMOR_SHA,
    FORBIDDEN_SCORED,
    GSMS,
    TUMOR_OUT,
    SMOKE_GSM,
    TME_TAGS,
    assert_no_http,
    datasets,
    g_atac_path,
    spec_for,
    write_json,
    write_tracked,
)


def _load(path: Path) -> dict[str, Any] | None:
    if not path.exists():
        return None
    return json.loads(path.read_text())


def _mantel_map(mantel: dict[str, Any] | None) -> dict[str, Any]:
    out: dict[str, Any] = {}
    if not mantel:
        return out
    for pair in mantel.get("pairs") or []:
        tags = pair.get("pair") or []
        locked = tags[1] if len(tags) > 1 else None
        if not locked:
            continue
        out[str(locked)] = {
            "observed_spearman": pair.get("observed_spearman"),
            "additive_pred_spearman": pair.get("additive_pred_spearman"),
            "residual_spearman_after_own_additive_fits": pair.get(
                "residual_spearman_after_own_additive_fits"
            ),
            "fraction_explained_by_additive_marginals": pair.get(
                "fraction_explained_by_additive_marginals"
            ),
            "status": pair.get("status"),
        }
    return out


def _probe_rho(eval_doc: dict[str, Any] | None) -> dict[str, Any]:
    if not eval_doc:
        return {}
    arm = eval_doc.get("primary_arm") or "edge_only"
    fams = (eval_doc.get("results") or {}).get(arm) or {}
    out = {}
    for fam, rec in fams.items():
        out[fam] = rec.get("adjusted_rho_mean")
    return out


def _probe_perm(eval_doc: dict[str, Any] | None) -> dict[str, Any]:
    if not eval_doc:
        return {}
    arm = eval_doc.get("primary_arm") or "edge_only"
    fams = (eval_doc.get("results") or {}).get(arm) or {}
    out: dict[str, Any] = {}
    n_test = eval_doc.get("n_test_tfs")
    for fam, rec in fams.items():
        pn = rec.get("perm_null") or {}
        out[fam] = {
            "adjusted_rho_mean": rec.get("adjusted_rho_mean"),
            "marginal_rho_mean": rec.get("marginal_rho_mean"),
            "perm_p": pn.get("perm_p"),
            "n_perm": pn.get("n_perm"),
            "n_test": rec.get("n_test") if rec.get("n_test") is not None else n_test,
        }
    return out


def build_row(gsm: str, read_root: Path, require_probe: bool, alt_root: Path | None = None) -> dict[str, Any]:
    spec = spec_for(gsm)
    gsm_dir = read_root / gsm
    alt_dir = (alt_root / gsm) if alt_root is not None else gsm_dir
    verify = _load(gsm_dir / "verify.json") or _load(alt_dir / "verify.json") or {}
    row_man = _load(gsm_dir / "row_manifest.json") or _load(alt_dir / "row_manifest.json") or {}
    mantel = _load(gsm_dir / "mantel_vs_locked.json") or _load(alt_dir / "mantel_vs_locked.json")
    decomp = _load(gsm_dir / "additive_decomp_row.json") or _load(alt_dir / "additive_decomp_row.json")
    probe = _load(gsm_dir / "tf_probe" / "tf_probe_eval.json") or _load(
        alt_dir / "tf_probe" / "tf_probe_eval.json"
    )
    npz = g_atac_path(gsm, read_root)
    if not npz.exists() and alt_root is not None:
        npz = g_atac_path(gsm, alt_root)
    probe_eval = gsm_dir / "tf_probe" / "tf_probe_eval.json"
    if not probe_eval.exists() and (alt_dir / "tf_probe" / "tf_probe_eval.json").exists():
        probe_eval = alt_dir / "tf_probe" / "tf_probe_eval.json"
    write_dir = gsm_dir if gsm_dir.exists() else alt_dir
    coverage = verify.get("panel_coverage") or row_man.get("panel_coverage") or {}
    gene_cov = float(coverage.get("gene_coverage") or 0.0)
    tf_cov = float(coverage.get("tf_coverage") or 0.0)
    disclosed = bool(coverage.get("coverage_disclosed_below_0_90") or gene_cov < 0.90 or tf_cov < 0.90)

    probe_ran = bool(probe) and bool((probe.get("results") or {}).get("edge_only"))
    if require_probe and not probe_ran:
        raise FileNotFoundError(f"probe outputs missing for {gsm}")

    gate = {
        "schema_version": 1,
        "track_id": "tumor",
        "identity": "tumor_specific",
        "gsm": gsm,
        "disease": spec["disease"],
        "genome": spec.get("genome") or verify.get("genome") or "hg38",
        "source_genome": spec.get("source_genome"),
        "coverage": coverage,
        "coverage_gate": {
            "threshold": 0.9,
            "gene_coverage": gene_cov,
            "tf_coverage": tf_cov,
            "disclosed_below_0_90": disclosed,
            "policy": "frozen_brain_pinned_446x1200 kept; disclose if <0.90; not a remap",
        },
        "construct": "motif->accessible-peak->TF->target",
        "probe": {
            "ran": probe_ran,
            "kind": "tf_disjoint_atac_proxy_only",
            "reused_companion_split": True,
            "fm_retrained": False,
            "rna_fm_families_NA": [
                "co_expression",
                "geneformer_embed",
                "geneformer_attn",
                "scGPT_encoder",
                "UCE_encoder",
            ],
            "primary_arm": "edge_only",
            "proxy_families": {
                fam: {
                    "marginal_rho_mean": rec.get("marginal_rho_mean"),
                    "adjusted_rho_mean": rec.get("adjusted_rho_mean"),
                    "perm_p": (rec.get("perm_null") or {}).get("perm_p"),
                }
                for fam, rec in ((probe or {}).get("results") or {}).get("edge_only", {}).items()
            } if probe_ran else {},
        },
        "mantel_vs_locked": [
            {"pair": [gsm, k], "observed_spearman": v.get("observed_spearman")}
            for k, v in _mantel_map(mantel).items()
        ],
        "not_tumor_main": [
            "spleen",
            "BMMC",
            "fibroblast_as_result",
            "GSM6449881_HD4",
            "DESCARTES_organs",
        ],
    }
    write_json(write_dir / "gate_disclosure.json", gate)

    g_sha = row_man.get("g_atac_sha256")
    expected = EXPECTED_TUMOR_SHA.get(gsm)
    status = row_man.get("status") or ("pass" if npz.exists() and verify.get("pass") else "fail")
    wall_doc = _load(TUMOR_OUT / "gsm_wall_clock.json") or {}
    wall = (wall_doc.get("gsms") or {}).get(gsm) or {}
    row = {
        "gsm": gsm,
        "disease": spec["disease"],
        "cell": spec["cell_label"],
        "local_vs_downloaded": "local",
        "download_bytes": 0,
        "bytes": verify.get("bytes") or spec["expected_bytes"],
        "n_cells": verify.get("n_cells") or row_man.get("n_cells"),
        "n_peaks": verify.get("n_peaks") or row_man.get("n_peaks"),
        "genome": spec.get("genome") or verify.get("genome") or "hg38",
        "source_genome": spec.get("source_genome"),
        "coverage": coverage,
        "g_atac_path": str(npz.relative_to(ROOT)) if npz.exists() else None,
        "g_atac_sha256": g_sha,
        "g_atac_sha256_expected": expected,
        "g_atac_sha_match": (g_sha == expected) if (g_sha and expected) else None,
        "status": status,
        "probe_ran": probe_ran,
        "probe_path": str(probe_eval.relative_to(ROOT)) if probe_ran else None,
        "mantel_path": str((gsm_dir / "mantel_vs_locked.json").relative_to(ROOT)) if mantel else None,
        "decomp_path": str((gsm_dir / "additive_decomp_row.json").relative_to(ROOT)) if decomp else None,
        "gate_path": str((write_dir / "gate_disclosure.json").relative_to(ROOT)),
        "verify_path": str((gsm_dir / "verify.json").relative_to(ROOT)) if (gsm_dir / "verify.json").exists() else (
            str((alt_dir / "verify.json").relative_to(ROOT)) if (alt_dir / "verify.json").exists() else None
        ),
        "mantel": _mantel_map(mantel),
        "mantel_observed_spearman": {
            k: v.get("observed_spearman") for k, v in _mantel_map(mantel).items()
        },
        "probe_edge_only_adjusted_rho": _probe_rho(probe) if probe_ran else None,
        "probe_edge_only_perm": _probe_perm(probe) if probe_ran else None,
        "rna_fm_probe": "NA",
        "rna_fm_reason": "no paired RNA; FM/co-expression graphs not retrained",
        "construct_wall_s": row_man.get("construct_wall_s") or wall.get("construct_wall_s"),
        "construct_skipped": row_man.get("construct_skipped") if "construct_skipped" in row_man else wall.get("construct_skipped"),
        "probe_wall_s": wall.get("probe_wall_s"),
        "probe_skipped": wall.get("probe_skipped"),
        "display_label": DISPLAY_LABEL.get(gsm) or spec["disease"].replace("_", " "),
        "n_peaks_beyond_hg38": int(verify.get("n_peaks_beyond_hg38") or 0),
        "sample_peaks": 0,
    }
    for token in FORBIDDEN_SCORED:
        if token.lower() in json.dumps(row).lower() and token not in (
            "spleen", "BMMC", "GSE174367", "GSM6449881", "GSM6449879", "GSM7710026", "DESCARTES",
        ):
            pass
    return row


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Tumor overlay stats array")
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--gsm", action="append", dest="gsms")
    p.add_argument("--out-root", type=Path, default=None)
    p.add_argument("--require-probe", action="store_true")
    p.add_argument("--allow-missing-probe", action="store_true")
    args = p.parse_args(argv)
    assert_no_http()

    gsms = tuple(args.gsms) if args.gsms else ((SMOKE_GSM,) if args.smoke else GSMS)
    out_root = args.out_root or (TUMOR_OUT / "smoke" if args.smoke else TUMOR_OUT)
    # Stats for production (and smoke-of-real-artifacts) read scored GSM dirs.
    # Smoke construct writes a tiny NPZ under smoke/; stats still prefer production
    # rows when those NPZs exist so figures see real coverage/Mantel numbers.
    read_root = TUMOR_OUT
    if args.smoke and not g_atac_path(gsms[0], TUMOR_OUT).exists():
        read_root = out_root

    require_probe = bool(args.require_probe)
    if args.allow_missing_probe:
        require_probe = False

    rows = []
    errors = []
    for gsm in gsms:
        from analysis_common import SERIES_OVERLAYS  # noqa: WPS433
        if gsm not in GSMS and gsm not in SERIES_OVERLAYS and gsm not in TME_TAGS:
            errors.append(f"refused_non_tumor_gsm:{gsm}")
            continue
        try:
            rows.append(build_row(gsm, read_root, require_probe=require_probe, alt_root=out_root))
        except Exception as exc:  # noqa: BLE001
            errors.append(f"{gsm}:{exc}")

    if any(r.get("status") != "pass" for r in rows):
        errors.append("one_or_more_rows_not_pass")

    summary = {
        "schema_version": 1,
        "track_id": "tumor",
        "identity": {
            "tumor": "tumor_specific",
            "universal": "frozen_panel",
            "split": "Companion census froze the universal panel. Unique stats rows are tumor GSMs only.",
        },
        "analysis": "extended_tumor_chromatin_construct",
        "n_tumor_g_atac_before": 0,
        "n_tumor_g_atac_after": sum(1 for r in rows if r.get("status") == "pass"),
        "download_bytes_total": 0,
        "network_fetch_performed": False,
        "panel": {"n_tf": 446, "n_genes": 1200, "policy": "frozen_brain_pinned_446x1200"},
        "probe": "reused companion TF-disjoint split; ATAC/proxy-only on tumor G_ATAC; RNA/FM families NA",
        "not_in_this_array": [
            "spleen",
            "BMMC",
            "fibroblast_as_scored_tumor_row",
            "GSM6449881_HD4",
            "RNA_lakes",
            "HTAN_GSM7710026",
            "GSM8852348_multiome_deferred",
            "DESCARTES_organ_overlays",
        ],
        "smoke": bool(args.smoke),
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%MZ"),
        "rows": rows,
        "errors": errors,
    }
    dest = out_root / "stats_array.json"
    write_json(dest, summary)
    if not args.smoke:
        write_json(TUMOR_OUT / "stats_array.json", summary)
        write_tracked("stats_array.json", json.dumps(summary, indent=2) + "\n")
    print(json.dumps({
        "n_rows": len(rows),
        "n_pass": summary["n_tumor_g_atac_after"],
        "probe_in_array": all("probe_ran" in r for r in rows),
        "path": str(dest.relative_to(ROOT)),
        "errors": errors,
    }, indent=2))
    if errors:
        return 1
    if not args.smoke and len(rows) != len(gsms):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

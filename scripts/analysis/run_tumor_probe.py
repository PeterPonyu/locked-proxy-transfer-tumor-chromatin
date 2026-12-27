#!/usr/bin/env python3
"""Reuse the frozen TF-disjoint probe on each tumor G_ATAC (ATAC/proxy only).

Does not retrain FMs. RNA/co-expression/FM families are recorded NA with reason.
Locked companion G_ATAC NPZs are feature graphs (proxy-alone transfer); tumor
main tissues.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import rankdata
from sklearn.linear_model import RidgeCV

ROOT = Path(__file__).resolve().parents[2]
V2 = ROOT / "src" / "v2"
sys.path.insert(0, str(V2))

import build_pair_features as bpf  # noqa: E402
import run_pair_probe as rpp  # noqa: E402

TUMOR_OUT = ROOT / "results" / "v2" / "extension" / "tumor"
MANIFEST = ROOT / "data" / "manifest" / "shared_genes.v2.json"
_ANALYSIS = ROOT / "scripts" / "analysis"
if str(_ANALYSIS) not in sys.path:
    sys.path.insert(0, str(_ANALYSIS))
from analysis_common import (  # noqa: E402
    GSMS,
    LOCKED_DIR,
    PROD_N_PERM,
    SMOKE_GSM,
    SMOKE_N_PERM,
    assert_no_http,
    merge_wall_clock,
    write_tracked,
)

LOCKED = {
    "locked_brain": ROOT / "results" / "v2" / "G_ATAC_v2_GSE174367.npz",
    "locked_pbmc": ROOT / "results" / "v2" / "G_ATAC_v2_PBMC10k.npz",
    "locked_fibroblast": ROOT / "results" / "v2" / "G_ATAC_v2_GSE206767.npz",
}
FLOOR = LOCKED_DIR / "brain_floor_graph_v2.npz"
SPLIT_SRC = LOCKED_DIR / "tf_disjoint_split_v2.json"
SPLIT_FALLBACK = Path(
    os.environ.get("SCREG_LOCKED_GRAPHS") or os.environ.get("SCREG_UNIVERSAL_RESULTS") or str(ROOT / "results" / "v2")
) / "tf_disjoint_split_v2.json"
CONFOUNDS_SRC = LOCKED_DIR / "pbmc_confounds_v2.npz"
RNA_FAMILIES = (
    "co_expression",
    "geneformer_embed",
    "geneformer_attn",
    "scGPT_encoder",
    "UCE_encoder",
)
RNA_NA_REASON = (
    "no paired RNA for this tumor GSM; companion encoder graphs unused"
)
SEED_ROOT = 20260730


def load_pooled_g(path: Path, genes: list[str]) -> tuple[np.ndarray, np.ndarray]:
    with np.load(path, allow_pickle=False) as d:
        if [str(g) for g in d["genes"]] != genes:
            raise ValueError(f"gene order mismatch in {path}")
        types = [str(t) for t in d["types"]]
        g = np.mean([np.asarray(d[f"G_{t}"], dtype=np.float64) for t in types], axis=0)
        tf_rows = d["tf_rows"].astype(int)
    return g, tf_rows


def _spearman(a: np.ndarray, b: np.ndarray) -> float:
    """Spearman of residualized profiles; nan if either side is degenerate.

    Pearson-of-ranks via ``rankdata`` matches ``scipy.stats.spearmanr`` and
    ``run_pair_probe.per_tf_rho``. Not Pearson of the residuals themselves.
    """
    if np.std(a) == 0.0 or np.std(b) == 0.0:
        return float("nan")
    ra = rankdata(a)
    rb = rankdata(b)
    ra = ra - ra.mean()
    rb = rb - rb.mean()
    denom = float(np.sqrt((ra @ ra) * (rb @ rb)))
    if denom == 0.0:
        return float("nan")
    return float((ra @ rb) / denom)


def perm_mean_p(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    resid,
    n_perm: int,
    seed: int,
    obs_rhos: np.ndarray | None = None,
) -> dict[str, Any]:
    """Plus-one permutation of mean Spearman after residualisation.

    ``T_obs`` and every replicate ``T_b`` are the mean per-TF Spearman of
    residualized predicted vs observed profiles (gene-length/GC residualiser
    supplied as ``resid``). This matches ``run_pair_probe.per_tf_rho``. The
    null still shuffles predicted gene labels within each test TF.
    """
    n_tf, _n_g = y_true.shape
    a_res = [resid(y_true[i]) for i in range(n_tf)]
    if obs_rhos is None:
        obs = np.empty(n_tf, dtype=float)
        for i in range(n_tf):
            obs[i] = _spearman(a_res[i], resid(y_pred[i]))
    else:
        obs = np.asarray(obs_rhos, dtype=float)
        if obs.shape != (n_tf,):
            raise ValueError(f"obs_rhos shape {obs.shape} != ({n_tf},)")
    obs_mean = float(np.nanmean(obs))
    rng = np.random.RandomState(seed)
    null = np.empty(n_perm, dtype=float)
    for p in range(n_perm):
        acc = []
        for i in range(n_tf):
            b = resid(rng.permutation(y_pred[i]))
            if np.std(a_res[i]) == 0.0 or np.std(b) == 0.0:
                continue
            acc.append(_spearman(a_res[i], b))
        null[p] = float(np.mean(acc)) if acc else np.nan
    more = int(np.sum(np.abs(null) >= abs(obs_mean)))
    p_mc = (1 + more) / (1 + n_perm)
    return {
        "adjusted_rho_mean": obs_mean,
        "perm_p": p_mc,
        "n_perm": n_perm,
        "null_mean": float(np.nanmean(null)),
        "null_sd": float(np.nanstd(null)),
        "statistic": "spearman",
    }


def run_one(
    gsm: str,
    g_path: Path,
    split: dict[str, Any],
    genes: list[str],
    out_root: Path,
    n_perm: int,
) -> dict[str, Any]:
    out_dir = out_root / gsm / "tf_probe"
    out_dir.mkdir(parents=True, exist_ok=True)

    g_tumor, tf_rows_all = load_pooled_g(g_path, genes)
    train_idx = np.asarray(split["train_idx"], dtype=int)
    test_idx = np.asarray(split["test_idx"], dtype=int)
    tf_tr = tf_rows_all[train_idx]
    tf_te = tf_rows_all[test_idx]
    y_train = g_tumor[tf_tr, :].reshape(-1)
    y_test = g_tumor[tf_te, :].reshape(-1)
    n_genes = len(genes)
    n_test_tf = len(test_idx)

    graphs: dict[str, np.ndarray] = {}
    for fam, path in LOCKED.items():
        graphs[fam], _ = load_pooled_g(path, genes)
    if FLOOR.exists():
        with np.load(FLOOR, allow_pickle=False) as d:
            graphs["random_floor"] = np.asarray(d["G"], dtype=np.float64)

    conf_used = ["genelen", "gc"]
    if CONFOUNDS_SRC.exists():
        with np.load(CONFOUNDS_SRC, allow_pickle=False) as d:
            if [str(g) for g in d["genes"]] != genes:
                raise ValueError("confound gene order mismatch")
            conf_gene = np.column_stack(
                [np.asarray(d[k], dtype=np.float64) for k in ("genelen", "gc")]
            )
    else:
        conf_gene = np.ones((n_genes, 2), dtype=np.float64)
        conf_used = ["intercept_placeholder"]

    cz = (conf_gene - conf_gene.mean(0)) / np.where(conf_gene.std(0) == 0, 1.0, conf_gene.std(0))
    design_conf = np.column_stack([np.ones(n_genes), cz])

    results = {arm: {} for arm in rpp.ARMS}
    yt = y_test.reshape(n_test_tf, n_genes)
    for arm, cols in rpp.ARMS.items():
        for fam, mat in graphs.items():
            xtr = bpf.pair_block(mat, tf_tr)[:, cols]
            xte = bpf.pair_block(mat, tf_te)[:, cols]
            mu, sd = xtr.mean(0), xtr.std(0)
            sd = np.where(sd == 0, 1.0, sd)
            model = RidgeCV(alphas=rpp.ALPHAS, scoring="neg_mean_squared_error")
            model.fit((xtr - mu) / sd, y_train)
            pred = model.predict((xte - mu) / sd)
            names = ["w", "w_rev", "tf_deg", "g_deg", "rank_g"]
            marg = rpp.per_tf_rho(y_test, pred, n_test_tf, n_genes)
            adj = rpp.per_tf_rho(y_test, pred, n_test_tf, n_genes, design=design_conf)
            rec = {
                "alpha": float(model.alpha_),
                "coef": {names[c]: float(v) for c, v in zip(cols, model.coef_)},
                "train_r2": float(model.score((xtr - mu) / sd, y_train)),
                **rpp.summarise("marginal_rho", marg),
                **rpp.summarise("adjusted_rho", adj),
                "feature_source": "locked_universal_G_ATAC_or_floor",
            }
            if arm == rpp.PRIMARY_ARM:
                yp = pred.reshape(n_test_tf, n_genes)
                resid = rpp.residualise
                # Use lstsq residualiser matching run_pair_probe (design_conf per TF via per_tf_rho)
                seed = SEED_ROOT + (sum(ord(c) for c in fam) % 1000)
                rec["perm_null"] = perm_mean_p(
                    yt,
                    yp,
                    lambda v: resid(v, design_conf),
                    n_perm,
                    seed,
                    obs_rhos=adj,
                )
            results[arm][fam] = rec

    rna_na = {
        fam: {"status": "NA", "reason": RNA_NA_REASON} for fam in RNA_FAMILIES
    }
    doc = {
        "schema_version": 1,
        "track_id": "tumor",
        "identity": "tumor_specific",
        "gsm": gsm,
        "analysis": "tf_disjoint_probe_atac_proxy_only",
        "reused_companion_split": True,
        "split_seed": split["split_seed"],
        "n_train_tfs": int(len(train_idx)),
        "n_test_tfs": int(len(test_idx)),
        "n_genes": n_genes,
        "primary_arm": rpp.PRIMARY_ARM,
        "fm_retrained": False,
        "paired_rna": False,
        "confounds_used": conf_used,
        "confounds_NA": {
            "detv": RNA_NA_REASON,
            "peakcount": "PBMC peakcount confound not used as tumor peakcount",
        },
        "g_atac_source": str(g_path.relative_to(ROOT)),
        "split_source": "frozen tf_disjoint_split_v2.json (read-only)",
        "rna_fm_families": rna_na,
        "results": results,
        "n_perm": n_perm,
        "device": "cpu",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%MZ"),
    }
    path = out_dir / "tf_probe_eval.json"
    path.write_text(json.dumps(doc, indent=2) + "\n")
    return doc


def _probe_complete(path: Path, n_perm: int) -> bool:
    if not path.exists():
        return False
    try:
        doc = json.loads(path.read_text())
    except json.JSONDecodeError:
        return False
    arm = (doc.get("results") or {}).get("edge_only") or {}
    if not arm:
        return False
    for rec in arm.values():
        pn = rec.get("perm_null") or {}
        if pn.get("n_perm") != n_perm:
            return False
        if pn.get("statistic") != "spearman":
            return False
    return True


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Tumor TF-disjoint probe (CPU; sklearn RidgeCV)")
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--gsm", action="append", dest="gsms")
    p.add_argument("--n-perm", type=int, default=None)
    p.add_argument("--out-root", type=Path, default=None)
    p.add_argument("--g-root", type=Path, default=None,
                   help="Directory holding <GSM>/G_ATAC_v2_<GSM>.npz (production NPZ by default)")
    p.add_argument("--force", action="store_true")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    assert_no_http()
    # Probe is sklearn RidgeCV on CPU.
    if os.environ.get("SCREG_TUMOR_GPU", "0") != "1":
        os.environ["CUDA_VISIBLE_DEVICES"] = ""

    split_path = SPLIT_SRC if SPLIT_SRC.exists() else SPLIT_FALLBACK
    if not split_path.exists():
        raise FileNotFoundError(f"frozen TF split missing: {SPLIT_SRC} (and fallback {SPLIT_FALLBACK})")
    split = json.loads(split_path.read_text())
    genes = json.loads(MANIFEST.read_text())["genes"]
    if not args.smoke:
        dest_split = TUMOR_OUT / "tf_disjoint_split.frozen.json"
        dest_split.parent.mkdir(parents=True, exist_ok=True)
        if not dest_split.exists():
            dest_split.write_text(split_path.read_text())
        write_tracked("tf_disjoint_split.frozen.json", split_path.read_text(), overwrite=False)

    gsms = tuple(args.gsms) if args.gsms else ((SMOKE_GSM,) if args.smoke else GSMS)
    out_root = args.out_root or (TUMOR_OUT / "smoke" if args.smoke else TUMOR_OUT)
    g_root = args.g_root or TUMOR_OUT
    n_perm = args.n_perm if args.n_perm is not None else (SMOKE_N_PERM if args.smoke else PROD_N_PERM)

    for fam, path in LOCKED.items():
        if not path.exists():
            raise FileNotFoundError(f"locked probe graph missing ({fam}): {path}")

    reports = []
    wall_updates: dict[str, dict[str, Any]] = {}
    for gsm in gsms:
        t0 = time.time()
        g_path = g_root / gsm / f"G_ATAC_v2_{gsm}.npz"
        eval_path = out_root / gsm / "tf_probe" / "tf_probe_eval.json"
        if not g_path.exists():
            reports.append({"gsm": gsm, "probe_ran": False, "reason": "G_ATAC missing"})
            wall_updates[gsm] = {
                "probe_wall_s": round(time.time() - t0, 3),
                "probe_skipped": False,
                "probe_ran": False,
            }
            continue
        if _probe_complete(eval_path, n_perm) and not args.force:
            doc = json.loads(eval_path.read_text())
            wall_s = round(time.time() - t0, 3)
            reports.append({
                "gsm": gsm,
                "probe_ran": True,
                "skipped": True,
                "n_proxy_families": len(doc["results"][rpp.PRIMARY_ARM]),
                "rna_fm_NA": list(RNA_FAMILIES),
                "eval_path": str(eval_path.relative_to(ROOT)),
                "probe_wall_s": wall_s,
            })
            wall_updates[gsm] = {
                "probe_wall_s": wall_s,
                "probe_skipped": True,
                "probe_ran": True,
                "n_perm": n_perm,
            }
            continue
        try:
            doc = run_one(gsm, g_path, split, genes, out_root=out_root, n_perm=n_perm)
        except MemoryError as exc:
            wall_s = round(time.time() - t0, 3)
            reports.append({"gsm": gsm, "probe_ran": False, "reason": f"cpu_oom:{exc}", "probe_wall_s": wall_s})
            wall_updates[gsm] = {
                "probe_wall_s": wall_s,
                "probe_skipped": False,
                "probe_ran": False,
            }
            continue
        n_ok = len(doc["results"][rpp.PRIMARY_ARM])
        wall_s = round(time.time() - t0, 3)
        reports.append({
            "gsm": gsm,
            "probe_ran": True,
            "n_proxy_families": n_ok,
            "rna_fm_NA": list(RNA_FAMILIES),
            "eval_path": str((out_root / gsm / "tf_probe" / "tf_probe_eval.json").relative_to(ROOT)),
            "n_perm": n_perm,
            "device": "cpu",
            "probe_wall_s": wall_s,
        })
        wall_updates[gsm] = {
            "probe_wall_s": wall_s,
            "probe_skipped": False,
            "probe_ran": True,
            "n_perm": n_perm,
        }
    if wall_updates:
        merge_wall_clock(wall_updates)
    summary = {
        "schema_version": 1,
        "track_id": "tumor",
        "identity": "tumor_specific",
        "probe": "reused_companion_tf_disjoint_split",
        "n_perm": n_perm,
        "device": "cpu",
        "smoke": bool(args.smoke),
        "rows": reports,
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%MZ"),
    }
    out = out_root / "tf_probe_summary.json"
    out.write_text(json.dumps(summary, indent=2) + "\n")
    # Other organ overlays may reuse this CLI with --out-root; they stay
    # outside the scored tumor index.
    write_tumor_index = (not args.smoke) and all(g in GSMS for g in gsms)
    if write_tumor_index:
        write_tracked("tf_probe_summary.json", json.dumps(summary, indent=2) + "\n")
        (TUMOR_OUT / "tf_probe_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    missing = [r for r in reports if not r.get("probe_ran")]
    if missing:
        print("PROBE_FAIL missing outputs: " + json.dumps(missing), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

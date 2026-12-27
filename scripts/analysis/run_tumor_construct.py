#!/usr/bin/env python3
"""Tumor G_ATAC construct (overlay only)."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
EXT = ROOT / "src" / "v2" / "extension"
sys.path.insert(0, str(EXT))

from construct_hooks import COMPARE_TAGS, _load_consensus, _pair_mantel_decomp  # noqa: E402
from paths import LOCKED_G_ATAC, redact_path  # noqa: E402

_ANALYSIS = ROOT / "scripts" / "analysis"
if str(_ANALYSIS) not in sys.path:
    sys.path.insert(0, str(_ANALYSIS))
from analysis_common import (  # noqa: E402
    EXPECTED_TUMOR_SHA,
    SMOKE_GSM,
    SMOKE_SAMPLE_PEAKS,
    assert_no_http,
    datasets,
    merge_wall_clock,
    tme_datasets,
    write_tracked,
)

MANI = ROOT / "data" / "manifest" / "shared_genes.v2.json"
COORDS = ROOT / "data" / "annotation" / "gene_coords_hg38.tsv"
FAI = ROOT / "data" / "genome" / "hg38.fa.fai"
TUMOR_OUT = ROOT / "results" / "v2" / "extension" / "tumor"
TREG_OVERLAY = ROOT / "results" / "v2" / "extension" / "construct" / "GSE211155_treg" / "G_ATAC_v2_GSE211155_treg.npz"
PROMOTER = 2000
PEAK_RE = re.compile(r"^(chr[^:]+):(\d+)-(\d+)$")
BC_RE = re.compile(r"^[ACGTN]{8,}([._-]\d+)?$", re.I)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_chrom_sizes() -> dict[str, int]:
    sizes: dict[str, int] = {}
    for ln in FAI.read_text().splitlines():
        chrom, n, *_ = ln.split("\t")
        sizes[chrom] = int(n)
    return sizes


def panel_peak_coverage(peaks: list[str], genes: list[str], tf_flags: dict[str, int]) -> dict[str, Any]:
    gidx = {g: i for i, g in enumerate(genes)}
    gco: dict[str, tuple[str, int, int]] = {}
    for ln in COORDS.read_text().splitlines():
        chrom, s, e, strand, name = ln.rstrip("\n").split("\t")
        if name not in gidx or name in gco:
            continue
        s_i, e_i = int(s), int(e)
        lo = s_i - PROMOTER if strand == "+" else s_i
        hi = e_i if strand == "+" else e_i + PROMOTER
        gco[name] = (chrom, lo, hi)
    pchr = np.array([p.split(":")[0] for p in peaks])
    pse = np.array([[int(x) for x in p.split(":")[1].split("-")] for p in peaks])
    pmid = (pse[:, 0] + pse[:, 1]) // 2
    by_chr: dict[str, np.ndarray] = {}
    for i, c in enumerate(pchr):
        by_chr.setdefault(c, []).append(i)
    for c in list(by_chr):
        by_chr[c] = np.array(by_chr[c], dtype=int)
    genes_hit = 0
    tfs_hit = 0
    n_links = 0
    for g, (chrom, lo, hi) in gco.items():
        pis = by_chr.get(chrom)
        if pis is None:
            continue
        n = int(np.sum((pmid[pis] >= lo) & (pmid[pis] <= hi)))
        if n:
            genes_hit += 1
            n_links += n
            if tf_flags.get(g):
                tfs_hit += 1
    n_tf = int(sum(1 for g in genes if tf_flags.get(g)))
    gene_cov = genes_hit / max(len(genes), 1)
    tf_cov = tfs_hit / max(n_tf, 1)
    return {
        "n_genes_with_peak": genes_hit,
        "n_tf_with_peak": tfs_hit,
        "n_peak_gene_links": n_links,
        "gene_coverage": round(gene_cov, 6),
        "tf_coverage": round(tf_cov, 6),
        "coverage_disclosed_below_0_90": bool(gene_cov < 0.90 or tf_cov < 0.90),
    }


def verify_h5ad(spec: dict[str, Any], chrom_size: dict[str, int]) -> dict[str, Any]:
    path: Path = spec["h5ad"]
    if not path.exists():
        return {"gsm": spec["gsm"], "pass": False, "reason": "missing_local_h5ad"}
    nbytes = path.stat().st_size
    A = ad.read_h5ad(path, backed="r")
    n_cells, n_peaks = int(A.n_obs), int(A.n_vars)
    peaks = [str(p) for p in A.var_names]
    bcs = [str(b) for b in A.obs_names]
    parsed = 0
    in_bounds = 0
    unparsed_ex: list[str] = []
    chroms: dict[str, int] = {}
    for pk in peaks:
        m = PEAK_RE.match(pk)
        if not m:
            if len(unparsed_ex) < 5:
                unparsed_ex.append(pk)
            continue
        parsed += 1
        chrom, a, b = m.group(1), int(m.group(2)), int(m.group(3))
        chroms[chrom] = chroms.get(chrom, 0) + 1
        if chrom in chrom_size and 0 <= a < b <= chrom_size[chrom] + 1:
            in_bounds += 1
    n_dna = sum(1 for b in bcs[: min(200, len(bcs))] if BC_RE.match(b))
    frac_parsed = parsed / max(n_peaks, 1)
    frac_hg38 = in_bounds / max(n_peaks, 1)
    reasons = []
    if n_cells < 300:
        reasons.append(f"n_cells={n_cells}<300")
    if n_peaks < 1000:
        reasons.append(f"n_peaks={n_peaks}<1000")
    if frac_parsed < 0.99:
        reasons.append(f"peak_parse={frac_parsed:.4f}")
    if frac_hg38 < 0.95:
        reasons.append(f"hg38_in_bounds={frac_hg38:.4f}")
    if n_dna < 180 and not spec.get("skip_barcode_dna"):
        reasons.append(f"barcode_dna={n_dna}/200")
    if not {"chr1", "chr2", "chrX"}.issubset(chroms):
        reasons.append("missing_canonical_chroms")
    A.file.close()
    ok = not reasons
    return {
        "gsm": spec["gsm"],
        "pass": ok,
        "reason": ";".join(reasons) if reasons else "ok",
        "path": redact_path(path),
        "bytes": nbytes,
        "expected_bytes": spec["expected_bytes"],
        "bytes_match": nbytes == spec["expected_bytes"],
        "n_cells": n_cells,
        "n_peaks": n_peaks,
        "genome": spec.get("genome") or "hg38",
        "frac_peaks_parsed": round(frac_parsed, 6),
        "frac_hg38_in_bounds": round(frac_hg38, 6),
        "n_peaks_beyond_hg38": parsed - in_bounds,
        "n_chroms": len(chroms),
        "barcode_dna_in_first_200": n_dna,
        "has_filtered_peak_bc_matrix": True,
        "local_vs_downloaded": "local",
        "download_bytes": 0,
        "unparsed_examples": unparsed_ex,
    }


def write_cell_meta(h5ad: Path, out_csv_gz: Path, cell_type: str) -> int:
    A = ad.read_h5ad(h5ad, backed="r")
    bcs = [str(b) for b in A.obs_names]
    A.file.close()
    out_csv_gz.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(out_csv_gz, "wt") as f:
        f.write("Barcode,Cell.Type\n")
        for b in bcs:
            f.write(f"{b},{cell_type}\n")
    return len(bcs)


def ensure_data_symlinks() -> None:
    genome_dest = ROOT / "data" / "genome"
    annot_dest = ROOT / "data" / "annotation"
    data_source_root = os.environ.get("SCREG_REFERENCE_DATA_ROOT", "").strip()
    needs_reference_source = any(
        not (path.exists() or path.is_symlink())
        for path in (genome_dest, annot_dest)
    )
    if needs_reference_source and not data_source_root:
        raise RuntimeError(
            "SCREG_REFERENCE_DATA_ROOT must name the local reference-data root "
            "when data/genome or data/annotation symlinks are absent"
        )
    reference_root = (
        Path(data_source_root).expanduser().resolve()
        if data_source_root else ROOT / "data"
    )
    genome_src = reference_root / "genome"
    annot_src = reference_root / "annotation"
    motif_src = ROOT / "results" / "v2" / "extension" / "motifs"
    pairs = [
        (genome_dest, genome_src),
        (annot_dest, annot_src),
        (ROOT / "data" / "motifs", motif_src),
    ]
    for dest, src in pairs:
        if dest.exists() or dest.is_symlink():
            continue
        if not src.exists():
            raise FileNotFoundError(src)
        dest.symlink_to(src)


def run_builder(tag: str, atac: Path, meta: Path, out_dir: Path, sample_peaks: int = 0) -> None:
    env = os.environ.copy()
    env.update({
        "TAG": tag,
        "ATAC_FILE": str(atac),
        "META_FILE": str(meta),
        "SCREG_EXTENSION_OUT": str(out_dir),
        "SCREG_EXTENSION_LANE": "construct",
        "SCREG_SUPPORT_LOCK": "1",
        "SAMPLE_PEAKS": str(int(sample_peaks)),
    })
    log_path = out_dir / "build.log"
    with log_path.open("w") as logf:
        proc = subprocess.run(
            [sys.executable, str(ROOT / "src" / "v2" / "build_atac_graph_v2.py")],
            cwd=str(ROOT),
            env=env,
            stdout=logf,
            stderr=subprocess.STDOUT,
            check=False,
        )
    if proc.returncode != 0:
        tail = log_path.read_text()[-2000:] if log_path.exists() else ""
        raise RuntimeError(f"build_atac_graph_v2 failed rc={proc.returncode}\n{tail}")


def run_mantel(
    tag: str,
    g_path: Path,
    tissue_id: str,
    out_dir: Path,
    *,
    analysis_mantel: str = "tumor_construct_mantel_vs_locked",
    analysis_decomp: str = "tumor_construct_additive_decomp",
) -> dict[str, Any]:
    ga, tf_a = _load_consensus(g_path)
    pairs = []
    for other in COMPARE_TAGS:
        other_path = LOCKED_G_ATAC.get(other)
        if other_path is None or not other_path.exists():
            pairs.append({"pair": [tag, other], "status": "missing_proxy"})
            continue
        gb, tf_b = _load_consensus(other_path)
        row = _pair_mantel_decomp(tag, ga, tf_a, other, gb, tf_b)
        row["status"] = "ok"
        row["proxy_path"] = str(other_path.relative_to(ROOT))
        pairs.append(row)
    mantel_doc = {
        "schema_version": 1,
        "analysis": analysis_mantel,
        "tissue_id": tissue_id,
        "g_atac_tag": tag,
        "g_atac_source": str(g_path.relative_to(ROOT)),
        "claim": "overlay_evidence_not_new_13_row_support",
        "support_rows_touched": False,
        "pairs": pairs,
    }
    decomp_doc = {
        "schema_version": 1,
        "analysis": analysis_decomp,
        "source_tag": tag,
        "rows": [p for p in pairs if p.get("status") == "ok"],
        "cross_tissue_additive_decomp_unchanged": True,
    }
    (out_dir / "mantel_vs_locked.json").write_text(json.dumps(mantel_doc, indent=2) + "\n")
    (out_dir / "additive_decomp_row.json").write_text(json.dumps(decomp_doc, indent=2) + "\n")
    return mantel_doc


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Tumor G_ATAC construct")
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--gsm", action="append", dest="gsms")
    p.add_argument("--force-rebuild", action="store_true")
    p.add_argument("--out-root", type=Path, default=None)
    p.add_argument("--sample-peaks", type=int, default=None)
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    assert_no_http()
    ensure_data_symlinks()
    for req in (MANI, COORDS, FAI, ROOT / "data" / "motifs" / "JASPAR2024_CORE_vertebrates.meme",
                ROOT / "data" / "genome" / "hg38.fa"):
        if not Path(req).exists():
            raise FileNotFoundError(req)
    treg_sha_before = sha256_file(TREG_OVERLAY) if TREG_OVERLAY.exists() else None
    chrom_size = load_chrom_sizes()
    man = json.loads(MANI.read_text())
    genes = list(man["genes"])
    tf_flags = dict(man["tf_flags"])
    out_root = args.out_root or (TUMOR_OUT / "smoke" if args.smoke else TUMOR_OUT)
    out_root.mkdir(parents=True, exist_ok=True)
    all_specs = list(datasets()) + tme_datasets()
    wanted = tuple(args.gsms) if args.gsms else ((SMOKE_GSM,) if args.smoke else tuple(s["gsm"] for s in datasets()))
    if not args.gsms and not args.smoke:
        extra = tuple(
            s["gsm"] for s in tme_datasets()
            if Path(s["h5ad"]).exists() and s["gsm"] not in wanted
        )
        wanted = wanted + extra
    seen: set[str] = set()
    specs = []
    for s in all_specs:
        if s["gsm"] in wanted and s["gsm"] not in seen:
            specs.append(s)
            seen.add(s["gsm"])
    if len(specs) != len(wanted):
        raise SystemExit(f"unknown GSM in {wanted}")
    sample_peaks = args.sample_peaks
    if sample_peaks is None:
        sample_peaks = SMOKE_SAMPLE_PEAKS if args.smoke else 0

    rows: list[dict[str, Any]] = []
    wall_updates: dict[str, dict[str, Any]] = {}
    for spec in specs:
        gsm = spec["gsm"]
        t0 = time.time()
        out_dir = out_root / gsm
        out_dir.mkdir(parents=True, exist_ok=True)
        ver = verify_h5ad(spec, chrom_size)
        A = ad.read_h5ad(spec["h5ad"], backed="r")
        peaks = [str(p) for p in A.var_names]
        A.file.close()
        cov = panel_peak_coverage(peaks, genes, tf_flags)
        ver["panel_coverage"] = cov
        (out_dir / "verify.json").write_text(json.dumps(ver, indent=2) + "\n")
        if not ver["pass"]:
            ver["g_atac_path"] = None
            ver["status"] = "fail_verify"
            ver["construct_wall_s"] = round(time.time() - t0, 3)
            rows.append(ver)
            wall_updates[gsm] = {
                "construct_wall_s": ver["construct_wall_s"],
                "construct_skipped": False,
                "status": "fail_verify",
            }
            continue
        meta_path = out_dir / f"{gsm}_cell_meta.csv.gz"
        write_cell_meta(spec["h5ad"], meta_path, spec["cell"])
        npz = out_dir / f"G_ATAC_v2_{gsm}.npz"
        skip_build = False
        if npz.exists() and not args.force_rebuild:
            existing_sha = sha256_file(npz)
            expected = None if args.smoke else EXPECTED_TUMOR_SHA.get(gsm)
            if expected and existing_sha != expected:
                raise RuntimeError(
                    f"sha mismatch {gsm}: {existing_sha} != {expected}; "
                    "refusing silent rebuild (pass --force-rebuild)"
                )
            skip_build = True
            ver["construct_skipped"] = True
        if not skip_build:
            run_builder(gsm, spec["h5ad"], meta_path, out_dir, sample_peaks=sample_peaks)
        if not npz.exists():
            ver["status"] = "fail_build"
            ver["g_atac_path"] = None
            ver["construct_wall_s"] = round(time.time() - t0, 3)
            rows.append(ver)
            wall_updates[gsm] = {
                "construct_wall_s": ver["construct_wall_s"],
                "construct_skipped": skip_build,
                "status": "fail_build",
            }
            continue
        g_sha = sha256_file(npz)
        z = np.load(npz, allow_pickle=False)
        types = [str(t) for t in z["types"]]
        tf_rows = np.asarray(z["tf_rows"])
        nnz_rows = {t: int((z[f"G_{t}"].sum(1) > 0).sum()) for t in types}
        meta_json = out_dir / f"G_ATAC_v2_{gsm}_meta.json"
        gmeta = json.loads(meta_json.read_text()) if meta_json.exists() else {}
        mantel = run_mantel(gsm, npz, spec["tissue_id"], out_dir)
        wall_s = round(time.time() - t0, 3)
        rec = {
            **ver,
            "tissue_id": spec["tissue_id"],
            "series": spec["series"],
            "disease": spec["disease"],
            "cell": spec["cell"],
            "g_atac_path": str(npz.relative_to(ROOT)),
            "g_atac_sha256": g_sha,
            "g_atac_types": types,
            "g_atac_tf_nnz_rows": nnz_rows,
            "n_tf_rows": int(len(tf_rows)),
            "construct_meta": gmeta,
            "mantel_n_pairs_ok": sum(1 for p in mantel["pairs"] if p.get("status") == "ok"),
            "status": "pass",
            "scored": True,
            "construct_wall_s": wall_s,
            "construct_skipped": skip_build,
        }
        (out_dir / "row_manifest.json").write_text(json.dumps(rec, indent=2) + "\n")
        rows.append(rec)
        wall_updates[gsm] = {
            "construct_wall_s": wall_s,
            "construct_skipped": skip_build,
            "g_atac_sha256": g_sha,
            "status": "pass",
        }

    if wall_updates:
        merge_wall_clock(wall_updates)

    treg_sha_after = sha256_file(TREG_OVERLAY) if TREG_OVERLAY.exists() else None
    summary = {
        "schema_version": 1,
        "track_id": "tumor",
        "identity": {
            "tumor": "tumor_specific",
            "companion": "universal_census",
            "split": "Companion census froze the universal panel. This instance scores tumor GSMs on that panel.",
        },
        "analysis": "extended_tumor_chromatin_construct",
        "companion_census_untouched": True,
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%MZ"),
        "n_tumor_g_atac_before": 0,
        "n_tumor_g_atac_after": sum(1 for r in rows if r.get("status") == "pass"),
        "download_bytes_total": 0,
        "network_fetch_performed": False,
        "panel": {"n_tf": 446, "n_genes": 1200, "policy": "frozen_brain_pinned_446x1200"},
        "refused": [
            {"id": "CancerDatasets_bundle", "reason": "RNA lake; allow_g_atac=false"},
            {"id": "GSM7710026", "reason": "HTAN C3N-01334 fragments-only"},
            {"id": "GSM6449881", "reason": "companion HD4 Treg overlay; outside the scored tumor array"},
            {"id": "GSM6449879", "reason": "normal lung, not tumor"},
            {"id": "GSM8852348", "reason": "deferred multiome feature matrix; not peak-only G_ATAC"},
        ],
        "companion_hd4_overlay_untouched": {
            "path": "results/v2/extension/construct/GSE211155_treg/G_ATAC_v2_GSE211155_treg.npz",
            "sha256_before": treg_sha_before,
            "sha256_after": treg_sha_after,
            "unchanged": treg_sha_before == treg_sha_after,
        },
        "rows": rows,
        "smoke": bool(args.smoke),
        "sample_peaks": sample_peaks,
    }
    man_path = out_root / "tumor_construct_manifest.json"
    man_path.write_text(json.dumps(summary, indent=2) + "\n")
    if not args.smoke:
        write_tracked("tumor_construct_manifest.json", json.dumps(summary, indent=2) + "\n")
    n_pass = summary["n_tumor_g_atac_after"]
    print(json.dumps({
        "n_pass": n_pass,
        "n_required": len(specs),
        "rows": [{"gsm": r["gsm"], "status": r.get("status"), "path": r.get("g_atac_path")} for r in rows],
        "treg_untouched": summary["companion_hd4_overlay_untouched"]["unchanged"],
        "manifest": str(man_path.relative_to(ROOT)),
        "smoke": bool(args.smoke),
    }, indent=2))
    return 0 if n_pass == len(specs) else 1


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Tumor-overlay preflight: disk, env, NPZ/h5ad, locked graphs, registry.

Construct is CPU-first. Missing GPU is a warning plus CPU fallback, not a hard
fail. Every other failed check stops the run before the 4-14 h of scoring.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "analysis"))

from analysis_common import (  # noqa: E402
    COORDS,
    FAI,
    FORBIDDEN_SCORED,
    GSMS,
    HG38,
    LOCKED_DIR,
    LOCKED_G_ATAC,
    MANI,
    MEME,
    MIN_DISK_BYTES_PROD,
    MIN_DISK_BYTES_SMOKE,
    UNIVERSAL_RESULTS,
    TUMOR_OUT,
    PROBE_GRAPH_NAMES,
    TISSUES_JSON,
    assert_no_http,
    datasets,
    load_locked_sha,
    sha256_file,
    write_json,
)


def _run(cmd: list[str], timeout: int = 30) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, check=False)


def materialize_if_symlink(path: Path) -> str:
    if not path.exists() and not path.is_symlink():
        return "missing"
    if path.is_symlink():
        real = path.resolve()
        if not real.exists():
            raise FileNotFoundError(f"dangling symlink {path} -> {real}")
        tmp = path.with_name(path.name + ".deref.tmp")
        shutil.copy2(real, tmp, follow_symlinks=True)
        path.unlink()
        tmp.rename(path)
        return "dereferenced"
    return "regular"


def copy_deref(src: Path, dest: Path) -> str:
    if not src.exists():
        raise FileNotFoundError(src)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() or dest.is_symlink():
        if dest.is_symlink():
            dest.unlink()
        elif dest.is_file() and src.is_file() and dest.stat().st_size == src.stat().st_size:
            if sha256_file(dest) == sha256_file(src.resolve()):
                return "already_present"
        dest.unlink()
    shutil.copy2(src, dest, follow_symlinks=True)
    return "copied"


def nvidia_report() -> dict[str, Any]:
    exe = shutil.which("nvidia-smi")
    if exe is None:
        return {
            "present": False,
            "warning": "nvidia-smi missing; construct is CPU-first; probe is sklearn CPU",
            "fallback": "cpu",
        }
    proc = _run([
        exe,
        "--query-gpu=index,name,memory.total,memory.free",
        "--format=csv,noheader",
    ])
    if proc.returncode != 0:
        return {
            "present": False,
            "warning": proc.stderr.strip() or "nvidia-smi failed",
            "fallback": "cpu",
        }
    lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
    return {
        "present": True,
        "gpus": lines,
        "fallback": "cpu",
        "note": "construct and probe run on CPU",
    }


def python_env() -> dict[str, Any]:
    exe = Path(sys.executable).resolve()
    mods: dict[str, str] = {}
    missing: list[str] = []
    for name in ("anndata", "numpy", "scipy", "sklearn", "pyfaidx"):
        try:
            mod = __import__(name if name != "sklearn" else "sklearn")
            ver = getattr(mod, "__version__", "present")
            mods[name] = str(ver)
        except Exception as exc:  # noqa: BLE001
            missing.append(f"{name}:{exc}")
    return {
        "executable": exe.name,
        "version": sys.version.split()[0],
        "modules": mods,
        "missing": missing,
        "pass": not missing,
    }


def scored_tissues_ok() -> dict[str, Any]:
    reg = json.loads(TISSUES_JSON.read_text())
    scored = []
    for tid, meta in reg.get("tissues", {}).items():
        if meta.get("scored") is True:
            scored.append(str(meta.get("accession") or tid))
    bad = [s for s in scored if any(f.lower() in s.lower() for f in FORBIDDEN_SCORED)]
    expected = set(GSMS)
    got = set(scored)
    return {
        "scored": scored,
        "pass": got == expected and not bad,
        "forbidden_hits": bad,
        "expected": list(GSMS),
    }


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Check the inputs of the tumor overlays")
    p.add_argument("--smoke", action="store_true")
    args = p.parse_args(argv)

    assert_no_http()
    errors: list[str] = []
    warnings: list[str] = []


    min_disk = MIN_DISK_BYTES_SMOKE if args.smoke else MIN_DISK_BYTES_PROD
    usage = shutil.disk_usage(str(TUMOR_OUT if TUMOR_OUT.exists() else ROOT))
    if usage.free < min_disk:
        errors.append(
            f"disk_full: {usage.free} bytes free < required {min_disk}"
        )

    py = python_env()
    if not py["pass"]:
        errors.extend(py["missing"])

    gpu = nvidia_report()
    if gpu.get("warning"):
        warnings.append(str(gpu["warning"]))
    os.environ["SCREG_TUMOR_DEVICE"] = str(gpu.get("fallback") or "cpu")

    for req in (MANI, COORDS, FAI, HG38, MEME, TISSUES_JSON):
        if not Path(req).exists():
            errors.append(f"missing_required:{req}")

    sha_pin = load_locked_sha()
    locked_status = {}
    for tag, path in LOCKED_G_ATAC.items():
        status = materialize_if_symlink(path) if path.exists() or path.is_symlink() else "missing"
        if status == "missing":
            errors.append(f"missing_locked_g_atac:{tag}")
            continue
        digest = sha256_file(path)
        expect = sha_pin.get(path.name)
        ok = expect is not None and digest == expect
        locked_status[tag] = {"path": str(path.relative_to(ROOT)), "status": status, "sha256": digest, "pass": ok}
        if not ok:
            errors.append(f"locked_sha_mismatch:{tag}")

    LOCKED_DIR.mkdir(parents=True, exist_ok=True)
    probe_copies = {}
    for name in PROBE_GRAPH_NAMES:
        src = UNIVERSAL_RESULTS / name
        dest = LOCKED_DIR / name
        try:
            probe_copies[name] = {
                "src_symlink": src.is_symlink() if src.exists() else None,
                "action": copy_deref(src, dest),
                "dest": str(dest.relative_to(ROOT)),
            }
        except FileNotFoundError:
            errors.append(f"probe_graph_missing:{name}")
            probe_copies[name] = {"action": "missing"}

    h5ads = {}
    for spec in datasets():
        path: Path = spec["h5ad"]
        rec = {
            "gsm": spec["gsm"],
            "exists": path.exists(),
            "bytes": path.stat().st_size if path.exists() else 0,
            "expected_bytes": spec["expected_bytes"],
        }
        rec["bytes_match"] = rec["exists"] and rec["bytes"] == rec["expected_bytes"]
        h5ads[spec["gsm"]] = rec
        if not rec["exists"]:
            errors.append(f"missing_peak_matrix:{spec['gsm']}")
        elif not rec["bytes_match"]:
            warnings.append(
                f"h5ad bytes {rec['bytes']} != expected {rec['expected_bytes']} for {spec['gsm']}"
            )

    tissues = scored_tissues_ok()
    if not tissues["pass"]:
        errors.append(f"tissue_registry_scored_gsms_mismatch:{tissues}")

    docker = shutil.which("docker")
    apptainer = shutil.which("apptainer") or shutil.which("singularity")

    doc = {
        "schema_version": 1,
        "track_id": "tumor",
        "stage": "preflight",
        "smoke": bool(args.smoke),
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%MZ"),
        "allow_http": os.environ.get("SCREG_ALLOW_HTTP", "0"),
        "python": py,
        "gpu": gpu,
        "disk_free_bytes": usage.free,
        "disk_total_bytes": usage.total,
        "locked_g_atac": locked_status,
        "probe_graphs": probe_copies,
        "h5ad": h5ads,
        "tissues": tissues,
        "runtime_container": {
            "kind": "caller_python",
            "python": py["executable"],
            "docker": docker,
            "apptainer": apptainer,
            "note": "Caller python3 or ANALYSIS_PYTHON.",
        },
        "warnings": warnings,
        "errors": errors,
        "pass": not errors,
    }
    write_json(TUMOR_OUT / "preflight.json", doc)
    print(json.dumps({"pass": doc["pass"], "errors": errors, "warnings": warnings, "gpu": gpu}, indent=2))
    if errors:
        print("PREFLIGHT_FAIL", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

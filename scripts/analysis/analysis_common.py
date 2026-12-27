#!/usr/bin/env python3
"""Shared tumor-overlay pipeline constants."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
TUMOR_OUT = ROOT / "results" / "v2" / "extension" / "tumor"
_TRACKED = os.environ.get("SCREG_TRACKED_DIR")
# Optional second home for the frozen JSON. If it is unset, no copy is written.
TRACKED_DIR = Path(_TRACKED) if _TRACKED else None
CHECKPOINT_DIR = TUMOR_OUT / "checkpoints"
LOCKED_DIR = TUMOR_OUT / "locked"
TISSUES_JSON = ROOT / "src" / "v2" / "extension" / "configs" / "tumor_tissues.json"
LOCKED_SHA_FILE = ROOT / "docs" / "tumor" / "locked_npz.sha256"
MANI = ROOT / "data" / "manifest" / "shared_genes.v2.json"
COORDS = ROOT / "data" / "annotation" / "gene_coords_hg38.tsv"
FAI = ROOT / "data" / "genome" / "hg38.fa.fai"
HG38 = ROOT / "data" / "genome" / "hg38.fa"
MEME = ROOT / "data" / "motifs" / "JASPAR2024_CORE_vertebrates.meme"
DL_PYTHON = Path(os.environ.get("ANALYSIS_PYTHON") or "python3")
UNIVERSAL_RESULTS = Path(
    os.environ.get("SCREG_LOCKED_GRAPHS") or os.environ.get("SCREG_UNIVERSAL_RESULTS") or str(ROOT / "results" / "v2")
)

GSMS = (
    "GSM6449878",
    "GSM5402772",
    "GSM5124061",
    "GSM6044075",
    "GSM7734712",
    "GSM8852347",
    "GSM6044073",
    "GSM7734713",
    "GSM8462143",
    "GSM6638254",
    "GSM5952324",
    "GSE210745_MMlines",
    "GSM8800250",
    "GSM6659807",
    "GSE129785_TME-All",
)
TME_TAGS = ("GSE129785_TME-All",)
SERIES_OVERLAYS = (
    "GSE129785_TME-All",
    "GSE210745_MMlines",
    "GSE216175_NB",
)
SMOKE_GSM = "GSM6449878"
FORBIDDEN_SCORED = frozenset({
    "GSM6449881",
    "GSM6449879",
    "GSM7710026",
    "GSM8852348",
    "DESCARTES",
    "spleen",
    "BMMC",
    "GSE174367",
})

LOCKED_G_ATAC = {
    "GSE174367": ROOT / "results" / "v2" / "G_ATAC_v2_GSE174367.npz",
    "PBMC10k": ROOT / "results" / "v2" / "G_ATAC_v2_PBMC10k.npz",
    "GSE206767": ROOT / "results" / "v2" / "G_ATAC_v2_GSE206767.npz",
}

# Pinned after the scored tumor construct wave. Skip-rebuild only on exact match.
EXPECTED_TUMOR_SHA = {
    "GSM6449878": "e4dbbb0d82e3c562c97d91ec5ec75e5355a49f87cdd335480f6483a9236d14e3",
    "GSM5402772": "47de576d47a32373f79b27275d9ab640527de6c3488e3395a7cc6d5af0ee48d5",
    "GSM5124061": "db8da56c1bb7686f5ea825115495f0ede3955c9b60570d7faebedf82932c028c",
    "GSM6044075": "a11fe896b76403d0b44dbc9f38480354e6e3c9b2400fa7eb5fe55e4a924912e2",
    "GSM7734712": "d083d8a7d7cf04514c9dccab952d11a6d6261f982543213057644e26a26837c5",
    "GSM8852347": "127b9dc9734aee3cf42641f297ba6e4bb6765b575978853bb08b12b05d5d5c9a",
    "GSM6044073": "fd49c0023f5c9ad407d78b692f5499f1d5727c9e5cc7485e76f2a3483668e71f",
    "GSM7734713": "d6033f65f312218c5e25b5655e39612788c3d93e8c8597e5e5a1bee26a93fdf1",
    "GSM8462143": "17c44f001de55b59485f1a8c372cabf0d337ba03f910f1f1955d8383331cca3f",
    "GSM6638254": "4e3e3f4d5d7988d5f85b8bf4e95af2153519dd25b11c2f7057d29ebc75101de6",
    "GSM5952324": "4ca255525b9358670d0b2090dc797f592fe90163d648dd2b956e70c697dcb9b2",
    "GSE210745_MMlines": "18c6954afb3ace93907ab9346d7c04e58fe8921cc83446a7cebb05aac5766a64",
    "GSM8800250": "cb10b337245571f56f461bc990e39f65bd7254fc6d6266a489de53e1b54dc41a",
    "GSM6659807": "72de9fb2f062e7ffdfd45a0d7ff5fb20f2912d4dfdffd956cb3c4c1836557e01",
    "GSE129785_TME-All": "df3d69f2295dc3fb1109a1f0675e8d93a0382dd0a7917d1371a065eb8cd46e07",
}

PROBE_GRAPH_NAMES = (
    "brain_floor_graph_v2.npz",
    "tf_disjoint_split_v2.json",
    "pbmc_confounds_v2.npz",
)

MIN_DISK_BYTES_PROD = 15 * 1024 ** 3
MIN_DISK_BYTES_SMOKE = 2 * 1024 ** 3
SMOKE_SAMPLE_PEAKS = 64
SMOKE_N_PERM = 1
PROD_N_PERM = 999

DISPLAY_LABEL = {
    "GSM6449878": "NSCLC TIL",
    "GSM5402772": "MPNST",
    "GSM5124061": "PDX 390",
    "GSM6044075": "CRC LM",
    "GSM7734712": "IDHmut",
    "GSM7734713": "IDHmut",
    "GSM8852347": "mPCa",
    "GSM6044073": "CRC",
    "GSM8462143": "LUAD ALK",
    "GSM6638254": "osteosarcoma",
    "GSM5952324": "medulloblastoma",
    "GSE210745_MMlines": "melanoma",
    "GSM8800250": "pAML xeno",
    "GSM6659807": "NB MYCN M1",
    "GSE129785_TME-All": "BCC/SCC TME",
}


def data_root() -> Path:
    env = os.environ.get("SCREG_DATA_ROOT")
    if not env:
        raise RuntimeError(
            "Set SCREG_DATA_ROOT to a local directory that contains datasets/. "
            "Download the peak-by-cell matrices from GEO."
        )
    return Path(env)


def pilot_dir(slug: str) -> Path:
    """Directory holding a staged tumor pilot matrix.

    Set SCREG_PILOT_PREFIX if the local staging directories were created with a
    prefix in front of the slug; it is empty by default.
    """
    prefix = os.environ.get("SCREG_PILOT_PREFIX", "")
    return data_root() / "datasets" / "extension_pilots" / f"{prefix}{slug}"


def datasets() -> list[dict[str, Any]]:
    atac = data_root() / "datasets" / "ATAC_data"
    return [
        {
            "tissue_id": "gsm6449878_nsclc_til_etreg",
            "gsm": "GSM6449878",
            "series": "GSE211155",
            "disease": "NSCLC",
            "cell": "TIL_eTreg",
            "cell_label": "TIL eTreg",
            "h5ad": atac / "GSM6449878_NSCLC8_TIL_eTreg_scATAC_filtered_peak_bc_matrix.h5ad",
            "expected_bytes": 324930508,
        },
        {
            "tissue_id": "gsm5402772_mpnst",
            "gsm": "GSM5402772",
            "series": "GSE178988",
            "disease": "MPNST",
            "cell": "MPNST_2-084",
            "cell_label": "MPNST_2-084",
            "h5ad": atac / "GSM5402772_MPNST_2-084_filtered_peak_bc_matrix.h5ad",
            "expected_bytes": 205731970,
        },
        {
            "tissue_id": "gsm5124061_pdx390",
            "gsm": "GSM5124061",
            "series": "GSE168026",
            "disease": "PDX_390",
            "cell": "PDX_390_vehicle",
            "cell_label": "PDX_390_vehicle",
            "h5ad": atac / "GSM5124061_PDX_390_vehicle_peak_bc_matrix.h5ad",
            "expected_bytes": 183163864,
        },
        {
            "tissue_id": "gsm6044075_crc_liver_met",
            "gsm": "GSM6044075",
            "series": "GSE200813",
            "disease": "CRC_LM",
            "cell": "CRC_1LM",
            "cell_label": "CRC liver met",
            "h5ad": atac / "GSM6044075_1LM_human_filtered_peak_bc_matrix.h5ad",
            "expected_bytes": 301268789,
        },
        {
            "tissue_id": "gsm7734712_idhmut_mgh230",
            "gsm": "GSM7734712",
            "series": "GSE241745",
            "disease": "IDHmut_glioma",
            "cell": "MGH230",
            "cell_label": "IDH-mutant glioma MGH230",
            "h5ad": atac / "GSM7734712_MGH230_filtered_peak_bc_matrix.h5ad",
            "expected_bytes": 270578483,
        },
        {
            "tissue_id": "gsm8852347_mpca_mh07",
            "gsm": "GSM8852347",
            "series": "GSE292194",
            "super_series": "GSE292195",
            "disease": "mPCa",
            "cell": "MH_07-042-M2",
            "cell_label": "mPCa MH_07-042-M2",
            "h5ad": atac / "GSM8852347_MH_07_042_M2_filtered_peak_bc_matrix.h5ad",
            "expected_bytes": 102739010,
        },
        {
            "tissue_id": "gsm6044073_crc_primary",
            "gsm": "GSM6044073",
            "series": "GSE200813",
            "disease": "CRC",
            "cell": "CRC_2P",
            "cell_label": "CRC primary",
            "h5ad": atac / "GSM6044073_2P_human_filtered_peak_bc_matrix.h5ad",
            "expected_bytes": 177066792,
        },
        {
            "tissue_id": "gsm7734713_idhmut_mgh231",
            "gsm": "GSM7734713",
            "series": "GSE241745",
            "disease": "IDHmut_glioma",
            "cell": "MGH231",
            "cell_label": "IDH-mutant glioma MGH231",
            "h5ad": atac / "GSM7734713_MGH231_filtered_peak_bc_matrix.h5ad",
            "expected_bytes": 238935438,
        },
        {
            "tissue_id": "gsm8462143_luad_alk_al05",
            "gsm": "GSM8462143",
            "series": "GSE274934",
            "disease": "LUAD_ALK",
            "cell": "AL05",
            "cell_label": "ALK+ LUAD AL05",
            "h5ad": atac / "GSM8462143_AL05_ATAC_filtered_peak_bc_matrix.h5ad",
            "expected_bytes": 648928327,
            "genome": "GRCh38",
        },
        {
            "tissue_id": "gsm6638254_osteosarcoma_mg633",
            "gsm": "GSM6638254",
            "series": "GSE215758",
            "disease": "osteosarcoma",
            "cell": "MG63.3_invitro",
            "cell_label": "osteosarcoma MG63.3 in vitro",
            "h5ad": atac / "GSM6638254_filtered_peak_bc_matrix.h5ad",
            "expected_bytes": 470627998,
            "genome": "hg19",
            "source_genome": "hg19",
            "disclose_not_remap": True,
        },
        {
            "tissue_id": "gsm5952324_mb3076",
            "gsm": "GSM5952324",
            "series": "GSE198565",
            "disease": "medulloblastoma",
            "cell": "MB3076",
            "cell_label": "medulloblastoma MB3076",
            "h5ad": pilot_dir("mb_gse198565") / "gsm5952324_mb3076_peaks.h5ad",
            "expected_bytes": 67694618,
            "genome": "GRCh38",
        },
        {
            "tissue_id": "gse210745_mm_lines",
            "gsm": "GSE210745_MMlines",
            "series": "GSE210745",
            "disease": "melanoma",
            "cell": "MM_lines_mix",
            "cell_label": "melanoma MM lines mix",
            "h5ad": pilot_dir("melanoma_gse210745") / "gse210745_mm_lines_peaks.h5ad",
            "expected_bytes": 316512906,
            "genome": "GRCh38",
            "skip_barcode_dna": True,
        },
        {
            "tissue_id": "gsm8800250_paml_nup98",
            "gsm": "GSM8800250",
            "series": "GSE289851",
            "disease": "pAML_NUP98_NSD1",
            "cell": "FL_NUP98-NSD1_CD45_xenograft",
            "cell_label": "pAML NUP98-NSD1 FL xenograft",
            "h5ad": pilot_dir("paml_gse289851") / "gsm8800250_peaks.h5ad",
            "expected_bytes": 177049787,
            "genome": "GRCh38",
        },
        {
            "tissue_id": "gsm6659807_nb_mycn_m1",
            "gsm": "GSM6659807",
            "series": "GSE216175",
            "disease": "neuroblastoma",
            "cell": "MYCN_M1_BM",
            "cell_label": "NB MYCN-amp M1 BM",
            "h5ad": pilot_dir("nb_gse216175") / "gsm6659807_m1_peaks.h5ad",
            "expected_bytes": 102276213,
            "genome": "GRCh38",
        },
    ]


def tme_datasets() -> list[dict[str, Any]]:
    """TME-atlas columns (shared GSE129785 peak map)."""
    pilots = data_root() / "datasets" / "extension_pilots"
    return [
        {
            "tissue_id": "gse129785_tme_all",
            "gsm": "GSE129785_TME-All",
            "series": "GSE129785",
            "disease": "BCC_SCC_TME",
            "cell": "TME_All",
            "cell_label": "TME All",
            "h5ad": pilots / "tme_gse129785" / "gse129785_tme_all_peaks.h5ad",
            "expected_bytes": 822583102,
            "genome": "hg38_liftover",
            "source_genome": "hg19",
            "skip_barcode_dna": True,
            "tme_atlas": True,
            "shared_peak_map": True,
        },
    ]


def spec_for(gsm: str) -> dict[str, Any]:
    for spec in list(datasets()) + tme_datasets():
        if spec["gsm"] == gsm:
            return spec
    raise KeyError(f"not a scored tumor GSM: {gsm}")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def allow_http() -> bool:
    return os.environ.get("SCREG_ALLOW_HTTP", "0") == "1"


def assert_no_http() -> None:
    if allow_http():
        return
    os.environ.setdefault("HF_HUB_OFFLINE", "1")
    os.environ.setdefault("TRANSFORMERS_OFFLINE", "1")


def load_locked_sha() -> dict[str, str]:
    out: dict[str, str] = {}
    for ln in LOCKED_SHA_FILE.read_text().splitlines():
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        digest, name = ln.split()
        out[Path(name).name] = digest
    return out


def g_atac_path(gsm: str, out_root: Path | None = None) -> Path:
    root = out_root or TUMOR_OUT
    return root / gsm / f"G_ATAC_v2_{gsm}.npz"


def write_json(path: Path, doc: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(doc, indent=2) + "\n")


def write_tracked(name: str, text: str, overwrite: bool = True) -> Path | None:
    """Mirror frozen JSON into SCREG_TRACKED_DIR when the caller set one."""
    if TRACKED_DIR is None or not TRACKED_DIR.exists():
        return None
    dest = TRACKED_DIR / name
    if not overwrite and dest.exists():
        return None
    dest.write_text(text)
    return dest


def merge_wall_clock(updates: dict[str, dict[str, Any]]) -> dict[str, Any]:
    path = TUMOR_OUT / "gsm_wall_clock.json"
    doc: dict[str, Any] = {"schema_version": 1, "track_id": "tumor", "gsms": {}}
    if path.exists():
        try:
            existing = json.loads(path.read_text())
            if isinstance(existing, dict):
                doc["gsms"] = dict(existing.get("gsms") or {})
        except json.JSONDecodeError:
            pass
    rows = doc["gsms"]
    for gsm, rec in updates.items():
        rows[gsm] = {**(rows.get(gsm) or {}), **rec}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(doc, indent=2) + "\n")
    return doc


def checkpoint_root(smoke: bool) -> Path:
    return CHECKPOINT_DIR / "smoke" if smoke else CHECKPOINT_DIR

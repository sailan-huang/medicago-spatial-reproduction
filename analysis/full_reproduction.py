from __future__ import annotations

import gzip
import json
import logging
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.io import mmwrite

ROOT = Path(__file__).resolve().parents[1]
FULL_DATA_DIR = ROOT / "data" / "full_nodule"
WORK_DIR = ROOT / "author_pipeline" / "work"
R_INPUT_DIR = WORK_DIR / "r_inputs"
R_OUTPUT_DIR = WORK_DIR / "r_outputs"
LOGGER = logging.getLogger(__name__)


def load_sample_manifest() -> pd.DataFrame:
    manifest = pd.read_csv(ROOT / "config" / "full_samples.csv")
    missing = [
        name
        for name in manifest["sample"]
        if not (FULL_DATA_DIR / f"{name}.h5ad").exists()
    ]
    if missing:
        raise FileNotFoundError(
            "Missing full samples. Run scripts/download_full_data.py: "
            + ", ".join(missing)
        )
    return manifest


def export_sample_to_r(sample: str, phase: str) -> dict[str, object]:
    source = FULL_DATA_DIR / f"{sample}.h5ad"
    destination = R_INPUT_DIR / sample
    destination.mkdir(parents=True, exist_ok=True)
    adata = sc.read_h5ad(source)
    counts = adata.layers["counts"].copy()
    if not sparse.issparse(counts):
        counts = sparse.csr_matrix(counts)
    counts = counts.tocsr()
    if counts.data.size and counts.data.min() < 0:
        raise ValueError(f"Negative counts in {sample}")
    if counts.data.size and not np.allclose(counts.data, np.round(counts.data)):
        raise ValueError(f"Non-integer counts in {sample}")

    # Seurat expects features x cells.
    with gzip.open(destination / "matrix.mtx.gz", "wb") as handle:
        mmwrite(handle, counts.T.tocoo(), field="integer", symmetry="general")
    (destination / "features.tsv").write_text(
        "\n".join(map(str, adata.var_names)) + "\n",
        encoding="utf-8",
    )
    (destination / "barcodes.tsv").write_text(
        "\n".join(map(str, adata.obs_names)) + "\n",
        encoding="utf-8",
    )

    metadata = adata.obs.copy()
    metadata.insert(0, "barcode", metadata.index.astype(str))
    metadata["sample"] = sample
    metadata["phase"] = phase
    if "group" in metadata:
        metadata["source_group"] = metadata["group"].astype(str)
    metadata.to_csv(destination / "metadata.csv", index=False)

    spatial = pd.DataFrame(
        {
            "barcode": adata.obs_names.astype(str),
            "x": np.asarray(adata.obsm["spatial"])[:, 0],
            "y": np.asarray(adata.obsm["spatial"])[:, 1],
        }
    )
    spatial.to_csv(destination / "spatial.csv", index=False)

    summary = {
        "sample": sample,
        "phase": phase,
        "n_bins": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "n_nonzero": int(counts.nnz),
        "total_counts": float(counts.sum()),
        "plants": int(sum(g.startswith("MtrunA17") for g in adata.var_names)),
        "rhizobia": int(sum(g.startswith("SM-") for g in adata.var_names)),
        "organ_labels": sorted(adata.obs["organ"].astype(str).unique().tolist()),
    }
    (destination / "summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    return summary


def export_all_samples() -> pd.DataFrame:
    if R_INPUT_DIR.exists():
        shutil.rmtree(R_INPUT_DIR)
    R_INPUT_DIR.mkdir(parents=True)
    R_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    manifest = load_sample_manifest()
    summaries = []
    for row in manifest.itertuples(index=False):
        LOGGER.info("Exporting %s", row.sample)
        summaries.append(export_sample_to_r(row.sample, row.phase))
    result = pd.DataFrame(summaries)
    result.to_csv(R_INPUT_DIR / "samples.csv", index=False, encoding="utf-8-sig")
    return result


if __name__ == "__main__":
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
    )
    print(export_all_samples().to_string(index=False))


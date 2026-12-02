from __future__ import annotations

import gzip
import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.io import mmwrite

ROOT = Path(__file__).resolve().parents[1]
ROOT_DATA = ROOT / "data" / "root_tip"
OUTPUT = ROOT / "author_pipeline" / "work" / "r_inputs_root"
LOGGER = logging.getLogger(__name__)


def export_all() -> pd.DataFrame:
    manifest = pd.read_csv(ROOT / "config" / "root_samples.csv")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    summaries = []
    for row in manifest.itertuples(index=False):
        sample = row.sample
        source = ROOT_DATA / f"{sample}.h5ad"
        if not source.exists():
            raise FileNotFoundError(source)
        LOGGER.info("Exporting %s", sample)
        adata = sc.read_h5ad(source)
        counts = adata.layers["counts"].copy()
        counts = sparse.csr_matrix(counts)
        destination = OUTPUT / sample
        destination.mkdir(exist_ok=True)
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
        metadata["phase"] = row.phase
        metadata["tissue"] = row.tissue
        metadata.to_csv(destination / "metadata.csv", index=False)
        spatial = pd.DataFrame(
            {
                "barcode": adata.obs_names.astype(str),
                "x": np.asarray(adata.obsm["spatial"])[:, 0],
                "y": np.asarray(adata.obsm["spatial"])[:, 1],
            }
        )
        spatial.to_csv(destination / "spatial.csv", index=False)
        summaries.append(
            {
                "sample": sample,
                "n_bins": adata.n_obs,
                "n_genes": adata.n_vars,
                "n_nonzero": counts.nnz,
            }
        )
    result = pd.DataFrame(summaries)
    result.to_csv(OUTPUT / "samples.csv", index=False, encoding="utf-8-sig")
    (OUTPUT / "summary.json").write_text(
        json.dumps(summaries, indent=2),
        encoding="utf-8",
    )
    return result


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    print(export_all().to_string(index=False))


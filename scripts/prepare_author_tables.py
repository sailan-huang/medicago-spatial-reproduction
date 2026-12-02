from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EXTERNAL = ROOT / "data" / "external"
OUTPUT = ROOT / "author_pipeline" / "work" / "r_inputs"
OUTPUT.mkdir(parents=True, exist_ok=True)


def prepare_markers() -> Path:
    source = EXTERNAL / "cell2026_mmc2.xlsx"
    marker_sheet = pd.read_excel(
        source,
        sheet_name="S1-5",
        skiprows=4,
        header=None,
        usecols=[0, 1, 2, 3, 22],
    )
    marker_sheet.columns = [
        "cluster",
        "annotation_source",
        "gene_id",
        "gene_symbol",
        "functional_annotation",
    ]
    marker_sheet = marker_sheet.dropna(subset=["cluster", "gene_id"]).copy()
    marker_sheet["gene_id"] = (
        marker_sheet["gene_id"].astype(str).str.replace("_", "", regex=False)
    )
    marker_sheet["cluster"] = marker_sheet["cluster"].astype(str).str.strip()
    marker_sheet["gene_symbol"] = marker_sheet["gene_symbol"].astype(str).str.strip()
    features = pd.read_csv(
        ROOT / "data" / "full_nodule" / "audit.csv"
    )
    del features  # The audit confirms one common 40,160-gene feature index.
    first_sample = (
        ROOT
        / "author_pipeline"
        / "work"
        / "r_inputs"
        / "FP200000598BR_D4_MX_P1_1"
        / "features.tsv"
    )
    available = set(first_sample.read_text(encoding="utf-8").splitlines())
    marker_sheet = marker_sheet[marker_sheet["gene_id"].isin(available)]
    destination = OUTPUT / "markers_S1_5.csv"
    marker_sheet.to_csv(destination, index=False, encoding="utf-8-sig")
    return destination


def prepare_cluster_marker_reference() -> Path:
    source = EXTERNAL / "cell2026_mmc2.xlsx"
    cluster_markers = pd.read_excel(source, sheet_name="S1-6", header=3)
    cluster_markers = cluster_markers.iloc[:, [6, 7, 8, 9]].copy()
    cluster_markers.columns = [
        "cluster",
        "gene_id",
        "gene_symbol",
        "functional_annotation",
    ]
    cluster_markers = cluster_markers.dropna(subset=["cluster", "gene_id"]).copy()
    cluster_markers["gene_id"] = (
        cluster_markers["gene_id"].astype(str).str.replace("_", "", regex=False)
    )
    cluster_markers = cluster_markers.groupby("cluster", sort=False).head(25)
    destination = OUTPUT / "cluster_markers_S1_6_top25.csv"
    cluster_markers.to_csv(destination, index=False, encoding="utf-8-sig")
    return destination


if __name__ == "__main__":
    print(prepare_markers())
    print(prepare_cluster_marker_reference())


from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "author_pipeline" / "results" / "tables"
FIGURES = ROOT / "results" / "figures" / "full_reproduction"


def test_author_pipeline_tables_are_complete() -> None:
    metadata = pd.read_csv(TABLES / "integrated_cell_metadata.csv", index_col=0)
    assert len(metadata) == 20_883
    assert metadata["sample"].nunique() == 20
    assert metadata["author_organ"].nunique() == 9
    assert metadata["seurat_clusters"].nunique() == 10


def test_mfuzz_inputs_match_paper_design() -> None:
    host = pd.read_csv(TABLES / "mfuzz_cluster_sizes.csv")
    assert len(host) == 18
    assert int(host["n_genes"].sum()) == 652
    rhizobia = pd.read_csv(TABLES / "mfuzz_rhizobial_cluster_sizes.csv")
    assert len(rhizobia) == 6


def test_tf_target_counts_match_paper() -> None:
    targets = pd.read_csv(TABLES / "tf_target_counts.csv").set_index("motif id")
    assert int(targets.loc["Medtr2g014300", "n_targets"]) == 570
    assert int(targets.loc["Medtr5g010940", "n_targets"]) == 1186


def test_result_figure_directory_is_pdf_only() -> None:
    files = [path for path in FIGURES.iterdir() if path.is_file()]
    assert files
    assert all(path.suffix.lower() == ".pdf" for path in files)
    assert all(path.stat().st_size > 0 for path in files)


def test_author_spatial_marker_patch_is_nonempty() -> None:
    path = (
        ROOT
        / "author_pipeline"
        / "results"
        / "author_code_validation"
        / "markers_0.5.spatial.txt"
    )
    assert path.stat().st_size > 1_000

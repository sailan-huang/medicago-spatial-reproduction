from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "author_pipeline" / "results"
FIGURES = ROOT / "results" / "figures" / "full_reproduction"
TABLES = RESULTS / "tables"
VALIDATION = RESULTS / "author_code_validation"

EXPECTED_FIGURES = {
    "A1_global_umap_by_tissue.pdf",
    "A2_global_umap_by_phase.pdf",
    "A3_global_umap_clusters.pdf",
    "A4_stage_composition.pdf",
    "A5_sample_qc.pdf",
    "A6_rhizobia_spatial_main.pdf",
    "A7_rhizobia_spatial_all_samples.pdf",
    "A8_spatial_tissue_all_samples.pdf",
    "A9_marker_program_spatial.pdf",
    "B1_mfuzz_meristem.pdf",
    "B1b_meristem_heatmap.pdf",
    "B2_marker_dotplot.pdf",
    "B3_marker_heatmap.pdf",
    "B4_stage_alluvial.pdf",
    "B5_rhizobium_fraction_by_stage.pdf",
    "B6_rhizobial_mfuzz.pdf",
    "B7_candidate_tf_spatial.pdf",
    "C1_coexpression_module_sizes.pdf",
    "C2_coexpression_go.pdf",
    "C3_wgcna_gene_categories.pdf",
    "C4_wgcna_go.pdf",
    "C5_developmental_GO.pdf",
    "D1_root_tip_spatial.pdf",
    "D2_root_vs_nodule_umap.pdf",
    "D3_wgcna_network_heatmap.pdf",
    "D4_wgcna_module_trait.pdf",
    "D5_wgcna_circular_network.pdf",
    "E1_tf_target_counts.pdf",
    "E2_tf_srdx_deg.pdf",
    "E3_target_go.pdf",
    "E4_tf_target_spatial_programs.pdf",
}

EXPECTED_AUTHOR_VALIDATION = {
    "QCVlnplot.pdf",
    "ElbowPlot.pdf",
    "umap.pdf",
    "VariableFeatures.pdf",
    "cell_number.pdf",
    "hclust_integrated.pdf",
    "markergeneheatmap.pdf",
    "markers_0.5.txt",
    "markers_0.5.spatial.txt",
}


def validate_pdf_directory(directory: Path, expected: set[str], pdf_only: bool) -> None:
    files = {path.name for path in directory.iterdir() if path.is_file()}
    if files != expected:
        raise AssertionError(
            f"Unexpected files in {directory}: missing={sorted(expected - files)}, "
            f"extra={sorted(files - expected)}"
        )
    if pdf_only:
        non_pdf = [path.name for path in directory.iterdir() if path.suffix != ".pdf"]
        if non_pdf:
            raise AssertionError(f"Non-PDF figures found: {non_pdf}")
    for name in expected:
        path = directory / name
        if path.stat().st_size == 0:
            raise AssertionError(f"Empty output: {path}")
        if path.suffix == ".pdf" and len(PdfReader(path).pages) != 1:
            raise AssertionError(f"Figure must have one page: {path}")


def validate() -> None:
    validate_pdf_directory(FIGURES, EXPECTED_FIGURES, pdf_only=True)
    validate_pdf_directory(VALIDATION, EXPECTED_AUTHOR_VALIDATION, pdf_only=False)

    metadata = pd.read_csv(TABLES / "integrated_cell_metadata.csv", index_col=0)
    assert len(metadata) == 20_883
    assert metadata["sample"].nunique() == 20
    assert metadata["author_organ"].nunique() == 9
    assert metadata["seurat_clusters"].nunique() == 10

    summary = json.loads((TABLES / "run_summary.json").read_text(encoding="utf-8"))
    assert summary["author_code"]["commit"] == (
        "2bc183e224e9c981bcd6d0e90b002fc624155264"
    )
    assert summary["data"]["public_nodule_bins"] == 20_883
    assert summary["data"]["table_s1_cells"] == 20_841
    assert summary["data"]["public_bins_minus_table_s1"] == 42
    assert summary["integration"]["clusters"] == 10
    assert 0 <= summary["integration"]["ari_vs_author_tissue"] <= 1
    assert 0 <= summary["integration"]["nmi_vs_author_tissue"] <= 1
    assert len(summary["figures"]) == len(EXPECTED_FIGURES)
    assert all(item["pages"] == 1 for item in summary["figures"])

    targets = pd.read_csv(TABLES / "tf_target_counts.csv").set_index("motif id")
    assert int(targets.loc["Medtr2g014300", "n_targets"]) == 570
    assert int(targets.loc["Medtr5g010940", "n_targets"]) == 1186

    host_mfuzz = pd.read_csv(TABLES / "mfuzz_cluster_sizes.csv")
    assert len(host_mfuzz) == 18
    assert int(host_mfuzz["n_genes"].sum()) == 652
    rhizobia_mfuzz = pd.read_csv(TABLES / "mfuzz_rhizobial_cluster_sizes.csv")
    assert len(rhizobia_mfuzz) == 6
    assert int(rhizobia_mfuzz["n_genes"].sum()) > 5_000

    coverage = pd.read_csv(TABLES / "reproduction_coverage.csv")
    assert len(coverage) == 25
    assert set(coverage["reproduction_level"]).issubset(
        {
            "reproduced",
            "partial",
            "published-data replot",
            "not possible",
        }
    )
    assert (TABLES / "author_code_manifest.tsv").stat().st_size > 500
    assert (VALIDATION / "markers_0.5.txt").stat().st_size > 1_000
    assert (VALIDATION / "markers_0.5.spatial.txt").stat().st_size > 1_000
    assert (TABLES / "software_versions.csv").stat().st_size > 100

    print(
        "Author results validated:",
        {
            "pdf_figures": len(EXPECTED_FIGURES),
            "author_validation_files": len(EXPECTED_AUTHOR_VALIDATION),
            "bins": len(metadata),
            "clusters": metadata["seurat_clusters"].nunique(),
            "coverage_rows": len(coverage),
        },
    )


if __name__ == "__main__":
    validate()

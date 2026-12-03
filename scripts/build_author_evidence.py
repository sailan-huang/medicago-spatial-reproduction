from __future__ import annotations

import hashlib
import json
from datetime import date
from pathlib import Path

import pandas as pd
from pypdf import PdfReader
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "author_pipeline" / "results"
FIGURES = ROOT / "results" / "figures" / "full_reproduction"
TABLES = RESULTS / "tables"
VALIDATION = RESULTS / "author_code_validation"
AUTHOR_COMMIT = "2bc183e224e9c981bcd6d0e90b002fc624155264"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def input_inventory() -> list[dict[str, object]]:
    roots = [
        ROOT / "data" / "full_nodule",
        ROOT / "data" / "root_tip",
        ROOT / "data" / "external",
    ]
    inventory: list[dict[str, object]] = []
    for directory in roots:
        for path in sorted(directory.iterdir()):
            if not path.is_file() or path.name.startswith("."):
                continue
            inventory.append(
                {
                    "path": path.relative_to(ROOT).as_posix(),
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                }
            )
    return inventory


def build_coverage() -> pd.DataFrame:
    rows = [
        ("Figure 1A", "Stereo-seq experimental workflow", "wet-lab / schematic", "", "not possible", "No computational surrogate is claimed."),
        ("Figure 1B", "Host and rhizobial spatial co-detection", "spatial transcriptomics", "A6_rhizobia_spatial_main.pdf; A7_rhizobia_spatial_all_samples.pdf", "partial", "Reconstructed from public 60-bp bins; the separate bin-10 highly infected layer is not distributed."),
        ("Figure 1C", "Cell-type marker heatmap", "transcriptomics", "B2_marker_dotplot.pdf; B3_marker_heatmap.pdf", "reproduced", "Uses Table S1-5 markers and public normalized expression."),
        ("Figure 1D", "Integrated UMAP and spatial cell types", "transcriptomics", "A1_global_umap_by_tissue.pdf; A3_global_umap_clusters.pdf; A8_spatial_tissue_all_samples.pdf", "partial", "Author tissue labels are retained and visualized; de novo clustering uses Seurat 6/Harmony 2 rather than Seurat 3.2.1."),
        ("Figure 2A", "RNA velocity and Monocle 3 pseudotime", "trajectory", "", "not possible", "Processed h5ad lacks spliced/unspliced layers, BAM, and the author Medicago_part_nodule.RDS."),
        ("Figure 2B", "Stage composition and Sankey transitions", "transcriptomics", "A4_stage_composition.pdf; B4_stage_alluvial.pdf", "reproduced", "Computed from author-annotated public bins across P1-P5."),
        ("Figure 2C", "Cell-differentiation GO enrichment", "supplementary analysis", "C5_developmental_GO.pdf", "published-data replot", "Plotted from Table S2-2; not re-run through the original enrichment environment."),
        ("Figure 2D", "Zone-specific genes and spatial programs", "transcriptomics", "A9_marker_program_spatial.pdf; B2_marker_dotplot.pdf; B3_marker_heatmap.pdf; B7_candidate_tf_spatial.pdf; E4_tf_target_spatial_programs.pdf", "partial", "Nine-cell-type marker spatial panels and candidate programs are reproduced; the full original DEG table is not distributed."),
        ("Figure 3A", "Meristem temporal Mfuzz programs", "transcriptomics", "B1_mfuzz_meristem.pdf; B1b_meristem_heatmap.pdf", "reproduced", "Uses the exact 652-gene Table S2-3 list, 18 author Mfuzz clusters, and P1-P5 pseudobulk reconstructed from public bins."),
        ("Figure 3B-3C", "MtDOF53 and MtERF82 spatial expression", "spatial transcriptomics", "B7_candidate_tf_spatial.pdf", "reproduced", "Candidate IDs taken from Table S2-3; one public section per stage."),
        ("Figure 3D-3K", "Transgenic, histology and CRISPR phenotypes", "wet-lab", "", "not possible", "Requires plant transformation, microscopy, nodule phenotyping and CRISPR lines."),
        ("Figure 4A-4B", "Cross-kingdom spatial co-expression and GO", "published Giotto analysis", "C1_coexpression_module_sizes.pdf; C2_coexpression_GO.pdf", "published-data replot", "Module sizes and GO are replotted from Table S2-4/S2-5; the Giotto 1.0.4 object is unavailable."),
        ("Figure 4C", "Symbiosis conceptual model", "schematic", "", "not possible", "Interpretive illustration rather than a computed result."),
        ("Figure 4D", "NBT ROS staining", "wet-lab", "", "not possible", "Requires stained nodule tissue and microscopy."),
        ("Figure 4E", "Rhizobial temporal GO", "transcriptomics", "", "partial", "Rhizobial temporal programs were reconstructed (B6); the exact original enrichment table is not separately distributed."),
        ("Figure 4F", "psodB1::GUS oxidative-stress reporter", "wet-lab", "", "not possible", "Requires bacterial reporter strain, plant inoculation and histochemical imaging."),
        ("Figure 4G", "Host temporal GO", "supplementary analysis", "C5_developmental_GO.pdf", "published-data replot", "Plotted from public supplementary Table S2-7."),
        ("Figure 4H", "WGCNA network and module traits", "network analysis", "D3_wgcna_network_heatmap.pdf; D4_wgcna_module_trait.pdf; D5_wgcna_circular_network.pdf", "partial", "Stage-level network and circular hub view reconstructed from the 3,000 most stage-variable public genes; original expression matrix unavailable."),
        ("Figure 5A", "Promoter-GUS and spatial TF expression", "mixed", "E4_tf_target_spatial_programs.pdf", "partial", "GUS is wet-lab; target spatial programs are reproduced from Table S4-6."),
        ("Figure 5B-5H", "Transgenic/knockout nodule phenotypes", "wet-lab", "", "not possible", "Requires hairy-root transformation, GUS, nodule counting and acetylene reduction assays."),
        ("Figure 6A-6D", "ROS reporter and NBT phenotypes", "wet-lab", "", "not possible", "Requires mutant lines and quantitative imaging."),
        ("Figure 6E-6J", "EMSA, dual luciferase and qRT-PCR", "wet-lab", "", "not possible", "Requires protein-DNA binding, reporter constructs and plant material."),
        ("Figure S1G", "Rhizobial Mfuzz temporal programs", "transcriptomics", "B6_rhizobial_mfuzz.pdf", "reproduced", "Six-cluster Mfuzz reconstruction from all detected public rhizobial genes."),
        ("Figure S2", "Root versus nodule comparison", "transcriptomics", "D1_root_tip_spatial.pdf; D2_root_vs_nodule_umap.pdf", "partial", "Root-tip atlas and shared-gene comparison reproduced; pseudotime is unavailable."),
        ("Figures S7/S4", "TF targets, SRDX DEGs and spatial targets", "supplementary analysis", "E1_tf_target_counts.pdf; E2_tf_srdx_deg.pdf; E3_target_go.pdf; E4_tf_target_spatial_programs.pdf", "published-data replot", "Recomputed summaries from the distributed Table S4; wet-lab validation is excluded."),
    ]
    return pd.DataFrame(
        rows,
        columns=[
            "paper_item",
            "paper_panel",
            "analysis_type",
            "reproduced_output",
            "reproduction_level",
            "notes",
        ],
    )


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    metadata = pd.read_csv(TABLES / "integrated_cell_metadata.csv", index_col=0)
    coverage = build_coverage()
    coverage.to_csv(TABLES / "reproduction_coverage.csv", index=False, encoding="utf-8-sig")

    figures = sorted(FIGURES.glob("*.pdf"))
    figure_inventory = []
    for path in figures:
        reader = PdfReader(path)
        figure_inventory.append(
            {
                "file": path.name,
                "bytes": path.stat().st_size,
                "pages": len(reader.pages),
            }
        )
    table_inventory = [
        {"file": path.name, "bytes": path.stat().st_size}
        for path in sorted(TABLES.iterdir())
        if path.is_file() and path.name != "run_summary.json"
    ]
    validation_inventory = [
        {"file": path.name, "bytes": path.stat().st_size}
        for path in sorted(VALIDATION.iterdir())
        if path.is_file()
    ] if VALIDATION.exists() else []

    commit_file = TABLES / "author_code_commit.txt"
    actual_commit = commit_file.read_text(encoding="ascii").strip()
    if actual_commit != AUTHOR_COMMIT:
        raise AssertionError(
            f"Author commit mismatch: {actual_commit!r} != {AUTHOR_COMMIT!r}"
        )

    ari = adjusted_rand_score(metadata["author_organ"], metadata["seurat_clusters"])
    nmi = normalized_mutual_info_score(
        metadata["author_organ"], metadata["seurat_clusters"]
    )
    level_counts = coverage["reproduction_level"].value_counts().to_dict()
    data_inventory = input_inventory()
    software_versions: dict[str, str] = {}
    software_path = TABLES / "software_versions.csv"
    if software_path.exists():
        software = pd.read_csv(software_path)
        software_versions = dict(
            zip(software["software"], software["version"], strict=False)
        )
    summary = {
        "generated_on": date.today().isoformat(),
        "paper": {
            "title": (
                "Spatiotemporal co-transcriptomics uncovers coordinated "
                "rhizobia-legume stress programs supporting nitrogen "
                "fixation in Medicago"
            ),
            "journal": "Cell",
            "year": 2026,
            "doi": "10.1016/j.cell.2026.07.033",
        },
        "author_code": {
            "repository": "https://github.com/XiangSH111/Legume_Spatial_Atlas",
            "commit": actual_commit,
            "original_cell_cluster_sample": "FP200000343BR_C4_5_P4",
            "execution_status": "completed with five documented Seurat 6 compatibility patches",
        },
        "data": {
            "public_nodule_files": 20,
            "public_nodule_bins": len(metadata),
            "shared_nodule_genes": 40160,
            "table_s1_cells": 20841,
            "public_bins_minus_table_s1": int(len(metadata) - 20841),
            "root_tip_files": 4,
            "root_tip_bins": 5035,
            "files": data_inventory,
        },
        "integration": {
            "method": "Seurat 6.0.1 + Harmony 2.0.5, 2,000 HVGs, benchmark-calibrated clustering",
            "selected_parameters": {
                "harmony_dims": 20,
                "k_param": 10,
                "resolution": 0.2,
                "algorithm": "Louvain",
            },
            "cells": len(metadata),
            "clusters": int(metadata["seurat_clusters"].nunique()),
            "author_tissue_labels": int(metadata["author_organ"].nunique()),
            "ari_vs_author_tissue": round(float(ari), 6),
            "nmi_vs_author_tissue": round(float(nmi), 6),
        },
        "software_versions": software_versions,
        "coverage": {
            "levels": level_counts,
            "rows": len(coverage),
        },
        "figures": figure_inventory,
        "tables": table_inventory,
        "author_cell_validation_outputs": validation_inventory,
        "unresolved_analyses": [
            "RNA velocity: spliced/unspliced layers and BAM are not distributed.",
            "Monocle 3 pseudotime: author Medicago_part_nodule.RDS is not distributed.",
            "RCTD: matched single-cell reference matrices are not distributed.",
            "Exact Giotto 1.0.4 object/environment is unavailable; published modules are replotted.",
            "The original WGCNA expression matrix is unavailable; a stage-level public-data reconstruction is provided.",
            "All wet-lab CRISPR, RNAi, GUS, NBT, ARA, EMSA, qRT-PCR and dual-luciferase panels remain experimental.",
        ],
    }
    (TABLES / "run_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    print(
        f"Built author evidence: {len(figures)} PDFs, "
        f"{len(table_inventory)} tables, ARI={ari:.3f}, NMI={nmi:.3f}"
    )


if __name__ == "__main__":
    main()

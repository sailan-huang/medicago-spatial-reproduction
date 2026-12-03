from __future__ import annotations

import shutil
from pathlib import Path

import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[2]
SAMPLE = "FP200000343BR_C4_5_P4"
SOURCE = ROOT / "data" / "full_nodule" / f"{SAMPLE}.h5ad"
ORIGINAL_SCRIPT = ROOT / "external" / "Legume_Spatial_Atlas" / "code" / "Cell_cluster.R"
OUTPUT = ROOT / "author_pipeline" / "original_cell_cluster"


def apply_seurat6_compatibility_patches(source: str) -> str:
    replacements = [
        (
            'adata <- SCTransform(adata, assay = "Spatial", verbose = FALSE,min.cells = 1)',
            "# Compatibility patch: Seurat 6 removed the legacy `min.cells` argument.\n"
            "# The object already contains only the cells retained by the original QC step.\n"
            'adata <- SCTransform(adata, assay = "Spatial", verbose = FALSE)',
        ),
        (
            'SpatiallyVariableFeatures(adata, selection.method = "moransi")',
            'SpatiallyVariableFeatures(adata, method = "moransi")',
        ),
        (
            'FindSpatiallyVariableFeatures(adata, assay = "SCT", slot = "scale.data"',
            'FindSpatiallyVariableFeatures(adata, assay = "SCT", layer = "scale.data"',
        ),
        (
            'top10 <- adata.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_logFC)\n'
            "DoHeatmap(adata, features = top10$gene) + NoLegend()",
            "# Compatibility patch: current Seurat renamed avg_logFC to avg_log2FC.\n"
            "top10 <- adata.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)\n"
            "# Ensure the selected marker genes exist in the SCT scale-data layer.\n"
            'DefaultAssay(adata) <- "SCT"\n'
            "adata <- ScaleData(adata, features = unique(top10$gene), verbose = FALSE)\n"
            'DoHeatmap(adata, features = unique(top10$gene), slot = "scale.data") + NoLegend()',
        ),
        (
            'adata.markers.spatial <- FindAllMarkers(object = adata,\n'
            '                                 assay="Spatial",\n'
            "                                 only.pos = T,\n"
            "                                 min.pct = 0.5,\n"
            "                                 logfc.threshold = 0.5)",
            "# Compatibility patch: restore the normalized Spatial `data` layer\n"
            "# expected by the original marker-test code, then select it explicitly.\n"
            'DefaultAssay(adata) <- "Spatial"\n'
            'adata <- NormalizeData(adata, assay = "Spatial", verbose = FALSE)\n'
            "adata.markers.spatial <- FindAllMarkers(object = adata,\n"
            '                                 assay = "Spatial",\n'
            '                                 layer = "data",\n'
            "                                 only.pos = TRUE,\n"
            "                                 min.pct = 0.5,\n"
            "                                 logfc.threshold = 0.5)",
        ),
    ]
    patched = source
    for old, new in replacements:
        if old not in patched:
            raise ValueError(f"Expected author-code fragment was not found: {old[:80]}")
        patched = patched.replace(old, new, 1)
    return patched


def main() -> None:
    if OUTPUT.exists():
        shutil.rmtree(OUTPUT)
    (OUTPUT / "gem_2_rds.output").mkdir(parents=True)
    adata = sc.read_h5ad(SOURCE)
    matrix = pd.DataFrame.sparse.from_spmatrix(
        adata.X.T,
        index=adata.var_names,
        columns=[
            f"X{int(row)}_{int(col)}"
            for row, col in adata.obsm["spatial"].astype(int)
        ],
    )
    matrix.index.name = "gene"
    matrix.to_csv(
        OUTPUT / "gem_2_rds.output" / "BIN60FP200000343BR_C4_5_P4.csv",
        index=True,
    )
    source = ORIGINAL_SCRIPT.read_text(encoding="utf-8")
    (OUTPUT / "Cell_cluster.R").write_text(
        apply_seurat6_compatibility_patches(source),
        encoding="utf-8",
    )
    print(OUTPUT)


if __name__ == "__main__":
    main()


# Author-code-oriented reproduction

This directory contains the final multi-section reproduction using all 20
public Medicago nodule sections.

## Data used

- 20 P1-P5 nodule `.h5ad` files from the CNGB STAMRN download page.
- 4 root-tip `.h5ad` files from the same public project.
- Cell 2026 supplementary files mmc1-mmc6.
- `XiangSH111/Legume_Spatial_Atlas`, pinned at
  `2bc183e224e9c981bcd6d0e90b002fc624155264`.

The public nodule objects contain **20,883 bins**, slightly more than the
20,841 cells reported in Table S1-3. All 40,160 gene features are shared across
the 20 nodule objects. The analysis keeps the public objects as distributed and
records this upstream difference rather than deleting bins without a documented
criterion.

## Reproduction strategy

The public h5ad files are converted to sparse MatrixMarket files so that Seurat
can rebuild the single-sample objects expected by the author scripts. This
avoids writing large dense CSV matrices.

The main integrated workflow follows the author `Harmony.R` and
`Cell_cluster.R` logic:

1. construct one Seurat Spatial object per section;
2. LogNormalize and select 2,000 HVGs;
3. PCA and Harmony integration by section;
4. 30-dimensional UMAP;
5. nearest-neighbour graph and resolution-0.5 clustering;
6. compare clusters to the author's tissue annotation.

The author `Cell_cluster.R` is also executed on the exact sample it names,
`FP200000343BR_C4_5_P4`, with reconstructed compatible input. Five small
compatibility patches are required by current Seurat:

- the removed `min.cells` argument of `SCTransform`;
- the renamed `selection.method` argument of `SpatiallyVariableFeatures`;
- the deprecated `slot` argument renamed to `layer`;
- the renamed marker column `avg_logFC` -> `avg_log2FC`.
- reconstruction of the normalized Spatial `data` layer expected by the
  original second marker test, with an explicit `layer = "data"` selection.

No core analysis choice is replaced by a different algorithm in that run.

## Additional reproduced analyses

- multi-stage quality-control summary;
- host/rhizobium co-detection maps for representative and all sections;
- integrated tissue UMAP and all-section spatial atlas;
- Table S1-5 marker dot plot and heatmap;
- Mfuzz clustering of the exact 652-gene Table S2-3 meristem set across
  P1-P5, plus the six-cluster rhizobial temporal analysis;
- spatial maps for the meristem candidates MtDOF53 and MtERF82;
- stage composition and an alluvial composition view;
- public spatial co-expression module sizes and GO terms from Table S2;
- a stage-level WGCNA reconstruction using the 3,000 most stage-variable
  public genes and the author's signed-network / power-6 workflow;
- root-tip spatial atlas and a shared-gene root-versus-nodule comparison;
- TF target counts, SRDX DEG summaries, target GO and spatial target expression
  from Table S4.

The final inventory contains 31 single-page PDF figures, derived tables,
the author `Cell_cluster.R` validation outputs, and a Chinese Word report:

- `../docs/author_reproduction_report_final.docx`
- `../docs/author_reproduction_report.md`
- `../results/figures/full_reproduction/` (31 PDF files)
- `results/tables/reproduction_coverage.csv`
- `results/tables/run_summary.json`

`../results/figures/full_reproduction/` contains PDF files only. Outputs from the author's
`Cell_cluster.R` are kept separately under `results/author_code_validation/`.

## Analyses that cannot be strictly rerun from the available processed data

- **RNA velocity:** requires spliced and unspliced reads or a BAM/loom object.
  The downloadable processed h5ad files do not contain these layers.
- **RCTD:** requires the matched single-cell reference matrices used by the
  authors, which are not in the public script repository or processed download.
- **Full Giotto pipeline:** the published module membership and GO results are
  available and are replotted from Table S2. The original Giotto 1.0.4 object
  and exact environment are not provided.
- **Monocle3:** the original `Medicago_part_nodule.RDS` is not provided. Current
  Windows installation of `monocle3` also fails during its `BPCells`
  native-package build. Pseudotime is therefore not claimed.
- **Wet-lab validation:** CRISPR, RNAi, GUS, NBT, ARA, EMSA, qRT-PCR and
  dual-luciferase panels cannot be reproduced computationally.

## Run

From `D:\课堂\cds`:

```powershell
uv sync --frozen
npm install
.\author_pipeline\run_author_pipeline.ps1
```

The runner uses an ASCII temporary working directory because R packages on
Windows cannot reliably write through the Chinese project path. Final PDFs and
CSV tables are copied back into this repository, followed by evidence
validation, Word-report generation and DOCX validation.

R 4.5.3 on this Windows host can return `0xC0000005` while unloading a graphics
device after successfully writing its PDFs. The runner tolerates only that
known shutdown code, still checks command output for real R errors, and then
validates every expected artifact independently.


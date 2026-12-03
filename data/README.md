# Data provenance

Binary inputs are intentionally excluded from Git. They are downloaded locally
by the scripts in this repository and are not redistributed.

| Path | Source | Purpose |
|---|---|---|
| `data/full_nodule/*.h5ad` | [CNGB STOmics STAMRN](https://db.cngb.org/stomics/stamrn/download/) | 20 public P1-P5 nodule sections; 20,883 bins and 40,160 shared genes |
| `data/root_tip/*.h5ad` | CNGB STOmics STAMRN | Four root-tip sections for the root-versus-nodule comparison |
| `data/external/cell2026_mmc1-mmc6` | Cell supplementary material | Published marker, GO, WGCNA and TF tables |
| `data/external/Mt_gene_Acronyms_IDs_latest.xlsx` | [Medicago Mt5.0 portal](https://medicago.toulouse.inrae.fr/MtrunA17r5.0-ANR/) | Gene acronym to locus-ID mapping |

The full nodule objects contain 42 more bins than the 20,841 cells summarized
in Table S1-3. The reproduction keeps all public bins and records this upstream
difference instead of deleting bins without a documented criterion.

The source paper PDF is stored locally for classroom study but excluded from
the public Git repository. Upstream data and supplementary files remain under
their original terms and are not covered by this repository's MIT license.

# ASAP-CRN-resource-analysis

Analysis and figure-generation code for the ASAP CRN Cloud resource manuscript.

## Repository scope

This repository contains the integrated snRNA-seq atlas workflow and associated analyses performed by the Dong Lab.

Code availability for panels contributed by collaborating groups is being coordinated with the contributors. Relevant datasets and methods are described in the manuscript and Key Resource Table.

## Analysis overview

The ASAP CRN analysis team provided the merged, unfiltered AnnData object in H5AD format, containing 7,550,765 nuclei and the full 36,601-gene panel. Subsequent sample and nucleus QC retained 3,569,217 nuclei.

The workflow includes metadata harmonization, normalization, Seurat leverage-score sketching, scVI integration, clustering, projection to the full retained population, marker detection and curated annotation. Dopaminergic neuron and microglia subsets were subsequently reclustered and annotated.

Updates to cell-type annotations and further subclustering analyses will be documented in this repository as they become available.

## Repository contents

| File | Description |
|---|---|
| `scripts/Figure2.R` | Atlas analysis and Figure 2b–h generation |
| `scripts/Siletti_reference_mapping.R` | Siletti reference preprocessing settings and donor-wise label transfer |
| `annotations/atlas_cluster_annotations.csv` | Curated annotations for the original atlas clusters |
| `annotations/atlas_celltype_colors_counts.csv` | Atlas labels, colors and nucleus counts |
| `annotations/da_subtype_annotations.csv` | Barcode-level DA subtype annotations |

## Dependencies

**R packages:** Seurat, SeuratObject, SeuratWrappers, BPCells, anndata, reticulate, Matrix, future, ggplot2, dplyr, tidyr, tibble, stringr, patchwork, ape, RColorBrewer and dendextend.

**Python:** scvi-tools and anndata, with their dependencies.


## Inputs

Input data are not bundled with the repository. ASAP CRN datasets require access under the applicable data-use agreement.

### Figure 2

```text
input_data/
├── asap-cohort.merged_cleaned_unfiltered.h5ad
├── collections.prod_cohort_pmdbs_sc_rnaseq.cohort_pmdbs.csv
├── collections.prod_cohort_pmdbs_sc_rnaseq.cohort_subject.csv
├── asap_metadata_updated.rds
└── cellranger_metrics/
    ├── team_Hardy/
    ├── team_Hafler/
    ├── team_Scherzer/
    ├── team_Lee/
    ├── team_Jakobsson/
    └── team_Sulzer/
```

Each team directory contains individual Cell Ranger summaries named `<sample_identifier>.metrics_summary.csv`.

`asap_metadata_updated.rds` contains the curated post-QC atlas metadata used for the sample metadata heatmap.

The script creates aggregated expression, combined sequencing metrics and analysis checkpoints. An existing `asap_merged_unfilt_seurat.RDS` can be supplied as an optional checkpoint to skip initial object construction and normalization.

### Reference mapping

Reference mapping requires the filtered atlas, its metadata, and the prepared neuronal and non-neuronal Siletti reference objects.

Mapping is performed separately for neuronal and non-neuronal populations, grouped by donor. Donors with fewer than 50 eligible query nuclei are skipped.

## Data sources

The atlas uses the following ASAP CRN datasets:

| Team | Dataset DOI |
|---|---|
| Hardy | [10.5281/zenodo.16749080](https://doi.org/10.5281/zenodo.16749080) |
| Hafler | [10.5281/zenodo.15490150](https://doi.org/10.5281/zenodo.15490150) |
| Scherzer | [10.5281/zenodo.16751625](https://doi.org/10.5281/zenodo.16751625) |
| Lee | [10.5281/zenodo.16744323](https://doi.org/10.5281/zenodo.16744323) |
| Jakobsson | [10.5281/zenodo.15162834](https://doi.org/10.5281/zenodo.15162834) |
| Sulzer | [10.5281/zenodo.17612853](https://doi.org/10.5281/zenodo.17612853) |

Cell-type reference mapping uses data from Siletti et al. Additional resource identifiers are provided in the manuscript and Key Resource Table.

## Running the scripts

Clone the repository:

```bash
git clone https://github.com/TheDongLab/ASAP-CRN-resource-analysis.git
cd ASAP-CRN-resource-analysis
```

### Figure 2

Configure the scVI Python environment:

```bash
export ASAP_SCVI_ENV="/path/to/scvi_environment"
export RETICULATE_PYTHON="$ASAP_SCVI_ENV/bin/python"
```

Run:

```bash
Rscript scripts/Figure2.R \
  /path/to/input_data \
  /path/to/figure2_outputs
```

The script includes data preparation and atlas integration, not only plotting. Uncached steps can require substantial memory and runtime.

### Siletti reference mapping

Run both branches with four workers:

```bash
Rscript scripts/Siletti_reference_mapping.R \
  /path/to/mapping_inputs \
  /path/to/mapping_outputs \
  both \
  4
```

Replace `both` with `neurons` or `non_neurons` to run one branch.

## Outputs

`Figure2.R` writes panel PDFs, sequencing-metric plots, marker tables, sample metadata, UMAP coordinates and intermediate objects.

`Siletti_reference_mapping.R` writes per-donor and combined predictions, prediction scores and donor coverage summaries. Completed donor outputs can be reused when restarting mapping.

## Citation

The manuscript citation and frozen code-archive DOI will be added when available. Please also cite the original datasets and reference resources.

## License

Code is distributed under the MIT License; see `LICENSE`. Source datasets remain subject to their respective licenses and access conditions.

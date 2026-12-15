# ASAP-CRN-resource-analysis

## Repository scope

This repository contains code for the integrated snRNA-seq atlas and associated analyses performed by the Dong Lab for the ASAP CRN resource manuscript.

The manuscript also includes analyses contributed by collaborating groups. Code availability for these panels is being coordinated with the contributors. Relevant dataset identifiers and published methods are provided in the manuscript and Key Resource Table.

## Analysis overview

The analysis began with processed AnnData objects supplied by the ASAP CRN processing team. Upstream processing included ambient RNA correction with CellBender and doublet scoring with Scrublet. The initial processed object contained 3,000 highly variable genes, limiting analyses requiring genes outside this set.

To retain broader gene coverage, we obtained the merged, unfiltered expression object containing approximately 7.5 million nuclei and 36,000 genes and used it to restore the full gene expression matrix. Subsequent analyses used Seurat for object preparation and sketch-based analysis, scVI integration through Seurat’s IntegrateLayers workflow, and clustering. Cell-type annotation and downstream analyses were performed using the resulting atlas.

This repository contains the code for these analysis steps.

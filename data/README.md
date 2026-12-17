# Input data (not distributed)

All research data are intentionally excluded from the public code repository.
Authorized users must place the original preprocessed CSV files in a private local directory:

- Metadata.csv
- Femur_mRNA.csv
- Microbiome.csv
- jejunum_mRNA.csv
- miRNA.csv
- Blood_Biomarkers.csv
- Growth_Bone_Phenotypes.csv

Metadata needs SampleID, Strain and Timepoint columns. Molecular matrices are feature-by-animal, with identifiers in the first column and sample IDs in the remaining column headers. The phenotype file format is defined in scripts/10_figure5_phenotype_correlations.R. The input matrices must already have been transformed and standardized as described in the manuscript. miRNA.csv must contain the 90 biological features, excluding the two technical control rows. Kidney data are not used.

Set MOFA_INPUT_DIR to the private directory before running. Do not commit any research data, including metadata or phenotypes.

# Simplified haplotype allele-assignment pipeline

This folder is the simplified GitHub-upload version. It merges steps that were originally scattered across one Jupyter notebook, one Python script, and several R scripts.

Note: several historical file names use `15977`, but the current checked project files contain 15,976 unique SNP positions. The name was kept for compatibility with the original workflow.

## Main starting inputs

1. Filtered GWAS high-significance result table  
   Used to extract the 15,977 SNP positions.

2. Full-length global alignment (`.aln`)  
   Used to extract the nucleotide state of each strain at the 15,977 SNP positions.

Additional required support files:

3. Strain metadata table with `Ksamples`, `PresenceHP0543`, `Population`, `TypicalEU`, and `ROBTseq_no_dupli9164`.

4. The 5,707 crossed-SNP coordinate list.

## Simplified script order

### HA1

`HA1_build_15977_haplotype_matrix_from_GWAS_and_ALN.py`

Merged from the old HA1-HA3 steps. It:

- extracts 15,977 SNP positions from the GWAS highsig result;
- extracts those positions from the full-length global alignment;
- removes the 26695 reference row after coordinate extraction.

Outputs:

- `1.15977sites_pval10.txt`
- `2.sites_custom_15977.txt`
- `sites_custom_15977.9622.txt`

### HA2

`HA2_assign_TypicalEU_cagF_associated_allele_levels.py`

Assigns each SNP/base to `HP0543_plus`, `HP0543_minus`, `lack`, `equal`, or `others` based on the TypicalEU `cagF+` and `cagF-` groups.

Outputs:

- `1.15977_allele_summary_typicalEU.csv`
- `2.15977_ALLstrain_allele_level_assigned.csv`

### HA3

`HA3_convert_assigned_15977_table_and_subset_to_5707_RData.R`

Merged from the old HA5-HA6 steps. It:

- converts the 15,977 assigned table into RData;
- subsets the 15,977 SNPs to the 5,707 crossed-SNP set.

Outputs:

- `2.9164_global15977posdata_with_allele20260511.RData`
- `2.9164_global5707posdata_with_allele_20260519.RData`

### HA4

`HA4_redefine_cagF_alleles_V3_gapAsLack.R`

Current corrected allele definition. It treats `-` as lack rather than as a red/blue associated nucleotide, and classifies actual A/C/G/T bases by their relative frequency in `cagF+` and `cagF-` TypicalEU strains.

Outputs:

- corrected 5707 RData
- corrected 165 RData
- nucleotide-association definition tables
- QC files

### HA5

`HA5_extract_30TOP1_region_states_from_165RData.R`

Downstream helper for extracting the 30 TOP1 SNPs and region display states from the corrected 165-SNP RData.

## Why this version is simpler

The original complete version kept each historical step as a separate script (`HA1` to `HA8`). This simplified version reduces it to five scripts:

- `HA1`: GWAS + ALN -> 15,977 matrix
- `HA2`: 15,977 matrix + metadata -> allele-level assignment
- `HA3`: assigned 15,977 table -> 15977 RData + 5707 RData
- `HA4`: 5707 RData -> corrected 5707/165 RData
- `HA5`: corrected 165 RData -> 30TOP1 RData

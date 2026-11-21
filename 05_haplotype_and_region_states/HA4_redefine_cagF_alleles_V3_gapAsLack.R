#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

# Reclassify each valid nucleotide by its unconditional frequency in the two
# TypicalEU cagF groups. Gap '-' is always lack (white): it describes absence
# of aligned sequence at that coordinate and is never painted as an associated
# nucleotide. Each A/C/G/T allele is red when more frequent among all cagF+
# strains, blue when more frequent among all cagF- strains, and others on a tie.

source_rdata <- paste0(
  "/Users/fernandaordonez/Desktop/4.Project3_ALLANP/1.0CORE/",
  "3.hyplotype_208SNPtree/4.test_Global/",
  "2.9164_global5707posdata_with_allele_20260519.RData"
)

site165_file <- paste0(
  "/Users/fernandaordonez/Desktop/4.Project3_ALLANP/1.0CORE/",
  "2.RPS_Europe_Typical_AllSNP_cagF/3.V4PRS_5707_each_gene_3hits_2block/",
  "2.consider_all_block/1.top10_for_haplotype/2.final_TOP10_TOP3_summary/",
  "EU5707_Top10_eachGene_and_eachDetectedBlock_P_absBeta_POS_165SNP.txt"
)

out_dir <- paste0(
  "/Users/fernandaordonez/Desktop/4.Project3_ALLANP/1.0CORE/",
  "2.RPS_Europe_Typical_AllSNP_cagF/3.V4PRS_5707_each_gene_3hits_2block/",
  "2.consider_all_block/0.Define_cagF_plus_MINUSmajor_V3_gapAsLack"
)
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

summary5707_file <- file.path(out_dir, "cagF_nucleotide_association_definition_5707SNP_V3_gapAsLack.tsv")
summary165_file  <- file.path(out_dir, "cagF_nucleotide_association_definition_165SNP_V3_gapAsLack.tsv")
transition_file  <- file.path(out_dir, "old_vs_corrected_allele_transition_5707SNP_V3_gapAsLack.tsv")
qc_file          <- file.path(out_dir, "reclassification_QC_V3_gapAsLack.txt")
out5707_rdata    <- file.path(out_dir, "2.9164_global5707posdata_with_corrected_cagF_association_V3_gapAsLack.RData")
out165_rdata     <- file.path(out_dir, "2.9164_global165posdata_with_corrected_cagF_association_V3_gapAsLack.RData")
out165_long      <- file.path(out_dir, "9164x165_corrected_cagF_association_V3_gapAsLack_long.tsv.gz")

cat("Loading source 5,707-SNP RData...\n")
load(source_rdata)
needed <- c("data2_5707", "extra", "meta", "nnls", "wg_P9", "wg_P10", "gff")
missing_objects <- setdiff(needed, ls())
if (length(missing_objects)) stop("Missing objects: ", paste(missing_objects, collapse=", "))

setDT(data2_5707)
data2_5707[, pos := as.integer(pos)]
data2_5707[, nuc := toupper(trimws(as.character(nuc)))]

# The original Python code used every row where TypicalEU was non-missing/non-empty;
# both TypicalEU=0 and TypicalEU=1 therefore belong to the reference cohort.
typical_meta <- as.data.table(extra)[
  !is.na(TypicalEU) & trimws(as.character(TypicalEU)) != "" &
    PresenceHP0543 %chin% c("HP0543+", "HP0543-"),
  .(strain=trimws(as.character(Ksamples)), PresenceHP0543)
]
typical_meta <- unique(typical_meta, by="strain")

if (typical_meta[, uniqueN(strain)] != 1425L) {
  stop("TypicalEU cohort QC failed: expected 1,425 strains, found ",
       typical_meta[, uniqueN(strain)])
}

valid_bases <- c("A", "C", "G", "T")
train <- data2_5707[
  typical_meta,
  on=.(strain),
  nomatch=0L,
  .(pos, nuc, group=i.PresenceHP0543)
]
group_sizes <- typical_meta[, .(group_total=uniqueN(strain)), by=.(group=PresenceHP0543)]
allele_grid <- CJ(pos=sort(unique(data2_5707$pos)), group=c("HP0543+", "HP0543-"), nuc=valid_bases)
counts <- train[nuc %chin% valid_bases, .(N=.N), by=.(pos, group, nuc)]
allele_grid[counts, on=.(pos,group,nuc), N := i.N]
allele_grid[is.na(N), N := 0L]
allele_grid[group_sizes, on=.(group), group_total := i.group_total]
allele_grid[, frequency_all_group_strains := N / group_total]

plus <- allele_grid[group == "HP0543+", .(
  pos, nuc, cagF_plus_n=N, cagF_plus_total=group_total,
  cagF_plus_frequency=frequency_all_group_strains
)]
minus <- allele_grid[group == "HP0543-", .(
  pos, nuc, cagF_minus_n=N, cagF_minus_total=group_total,
  cagF_minus_frequency=frequency_all_group_strains
)]
allele_summary <- merge(plus, minus, by=c("pos","nuc"), all=TRUE)
allele_summary[, frequency_difference_plus_minus := cagF_plus_frequency - cagF_minus_frequency]
allele_summary[, assigned_class := fcase(
  frequency_difference_plus_minus > 0, "HP0543_plus",
  frequency_difference_plus_minus < 0, "HP0543_minus",
  default="others"
)]

# '-' and every non-ACGT character are always lack. Valid nucleotides are
# classified separately, avoiding the old pooling of all minor nucleotides.
data2_5707[allele_summary, on=.(pos,nuc), nucleotide_class := i.assigned_class]
data2_5707[, corrected_allele := fcase(
  !(nuc %chin% valid_bases), "lack",
  !is.na(nucleotide_class), nucleotide_class,
  default="others"
)]

transition <- data2_5707[, .N, by=.(old_allele=as.character(allele), corrected_allele)]
setorder(transition, old_allele, corrected_allele)

# Preserve the object schema expected by existing plotting scripts.
data2_5707[, `:=`(
  allele=corrected_allele,
  level=corrected_allele,
  corrected_allele=NULL,
  nucleotide_class=NULL
)]

sites165 <- fread(site165_file)
if (!"variant" %in% names(sites165)) stop("165-SNP table lacks the variant column")
pos165 <- unique(as.integer(sites165$variant))
pos165 <- pos165[!is.na(pos165)]
if (length(pos165) != 165L) stop("Expected 165 unique sites; found ", length(pos165))
if (length(setdiff(pos165, data2_5707$pos))) stop("Some 165 sites are absent from source data")

data2_165 <- data2_5707[pos %in% pos165]
if (nrow(data2_165) != 9164L * 165L) stop("9164 x 165 output integrity check failed")

fwrite(allele_summary, summary5707_file, sep="\t")
fwrite(allele_summary[pos %in% pos165], summary165_file, sep="\t")
fwrite(transition, transition_file, sep="\t")
fwrite(data2_165, out165_long, sep="\t", compress="gzip")

save(data2_5707, meta, extra, nnls, wg_P9, wg_P10, gff,
     file=out5707_rdata, compress=TRUE)
save(data2_165, meta, extra, nnls, wg_P9, wg_P10, gff,
     file=out165_rdata, compress=TRUE)

qc_lines <- c(
  paste0("Source RData: ", source_rdata),
  paste0("TypicalEU strains: ", typical_meta[, uniqueN(strain)]),
  paste0("TypicalEU cagF+ strains: ", typical_meta[PresenceHP0543 == "HP0543+", uniqueN(strain)]),
  paste0("TypicalEU cagF- strains: ", typical_meta[PresenceHP0543 == "HP0543-", uniqueN(strain)]),
  paste0("5707 positions: ", uniqueN(data2_5707$pos)),
  paste0("Global strains: ", uniqueN(data2_5707$strain)),
  paste0("Nucleotide definitions assigned cagF+: ", allele_summary[assigned_class == "HP0543_plus", .N]),
  paste0("Nucleotide definitions assigned cagF-: ", allele_summary[assigned_class == "HP0543_minus", .N]),
  paste0("Nucleotide definitions assigned others (tie): ", allele_summary[assigned_class == "others", .N]),
  paste0("165 output rows: ", nrow(data2_165)),
  "Classification: each A/C/G/T is cagF+ or cagF- associated according to which TypicalEU group has the higher unconditional frequency; a tie is others.",
  "Gap '-' and every missing/ambiguous state are always lack. Group-frequency denominators include every strain in that cagF group."
)
writeLines(qc_lines, qc_file)

cat(paste(qc_lines, collapse="\n"), "\n")
cat("Outputs written to: ", out_dir, "\n", sep="")

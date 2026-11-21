#!/usr/bin/env Rscript

# HA3: Convert the 15,977 assigned table to RData and subset it to 5,707 SNPs.
#
# This script merges the former HA5 and HA6 steps.
#
# Input:
#   2.15977_ALLstrain_allele_level_assigned.csv
#   1.5707sites_4crossed.txt
#
# Outputs:
#   2.9164_global15977posdata_with_allele20260511.RData
#   2.9164_global5707posdata_with_allele_20260519.RData

suppressPackageStartupMessages(library(data.table))

assigned_csv <- paste0(
  "/Users/fernandaordonez/Desktop/4.Project3_ALLANP/1.0CORE/",
  "3.hyplotype_208SNPtree/4.test_Global/",
  "2.15977_ALLstrain_allele_level_assigned.csv"
)

crossed5707_file <- paste0(
  "/Users/fernandaordonez/Desktop/4.Project3_ALLANP/1.0CORE/",
  "2.RPS_Europe_Typical_AllSNP_cagF/2.V2based_overlapsME_SW_N/",
  "4.haplotype5707/1.5707sites_4crossed.txt"
)

out15977_rdata <- paste0(
  "/Users/fernandaordonez/Desktop/4.Project3_ALLANP/1.0CORE/",
  "3.hyplotype_208SNPtree/4.test_Global/",
  "2.9164_global15977posdata_with_allele20260511.RData"
)

out5707_rdata <- paste0(
  "/Users/fernandaordonez/Desktop/4.Project3_ALLANP/1.0CORE/",
  "3.hyplotype_208SNPtree/4.test_Global/",
  "2.9164_global5707posdata_with_allele_20260519.RData"
)

cat("Reading assigned 15,977-SNP table:\n", assigned_csv, "\n")
data2 <- fread(assigned_csv, stringsAsFactors=FALSE, check.names=FALSE)

needed <- c("strain", "pos", "level")
missing_cols <- setdiff(needed, names(data2))
if (length(missing_cols)) stop("Missing required columns: ", paste(missing_cols, collapse=", "))

data2[, strain := sub("^>", "", strain)]
data2[, pos := as.integer(pos)]
data2[, allele := level]

cat("15,977 table rows:", nrow(data2), "\n")
cat("15,977 table strains:", uniqueN(data2$strain), "\n")
cat("15,977 table positions:", uniqueN(data2$pos), "\n")
save(data2, file=out15977_rdata)
cat("Saved 15,977 RData:\n", out15977_rdata, "\n")

site_list <- fread(crossed5707_file, header=FALSE)
target_pos <- unique(as.integer(site_list[[1]]))
target_pos <- target_pos[!is.na(target_pos)]
cat("Target 5,707 positions:", length(target_pos), "\n")

missing_pos <- setdiff(target_pos, unique(data2$pos))
cat("Missing target positions:", length(missing_pos), "\n")
if (length(missing_pos) > 0) print(head(missing_pos, 20))

setkey(data2, pos)
data2_5707 <- data2[J(target_pos), nomatch=0]
cat("5707 RData rows:", nrow(data2_5707), "\n")
cat("5707 RData positions:", uniqueN(data2_5707$pos), "\n")

objects_to_save <- intersect(
  c("data2_5707", "meta", "extra", "nnls", "wg_P9", "wg_P10", "gff"),
  ls()
)
save(list=objects_to_save, file=out5707_rdata)
cat("Saved 5,707 RData:\n", out5707_rdata, "\n")
cat("Objects saved:", paste(objects_to_save, collapse=", "), "\n")


#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

out_dir <- "/Users/fernandaordonez/Desktop/4.Project3_ALLANP/1.0CORE/2.RPS_Europe_Typical_AllSNP_cagF5707/1.Define_5707SNP_haplotype_allele/1.redefinedR"
input_rdata <- file.path(out_dir,"2.9164_global165posdata_with_corrected_cagF_association_V3_gapAsLack.RData")
pop_dir <- "/Users/fernandaordonez/Desktop/4.Project3_ALLANP/1.0CORE/2.RPS_Europe_Typical_AllSNP_cagF5707/1.Define_5707SNP_haplotype_allele/2.examples/7.eachPOPs"
order_file <- file.path(pop_dir,"TOP1_eachBlock_30SNP_ordered_by_minusLog10P.tsv")
coverage_file <- file.path(pop_dir,"9164_TOP1_region_coverage_and_state.tsv.gz")
output_rdata <- file.path(out_dir,"2.9164_global30TOP1posdata_with_corrected_cagF_association_V3_regionStates.RData")

load(input_rdata)
if(!exists("data2_165")) stop("Input does not contain data2_165")
setDT(data2_165); data2_165[,pos:=as.integer(pos)]
anno_30TOP1 <- fread(order_file); anno_30TOP1[,pos:=as.integer(pos)]
stopifnot(nrow(anno_30TOP1)==30L,uniqueN(anno_30TOP1$pos)==30L,
  all(anno_30TOP1$pos %in% unique(data2_165$pos)))

data2_30TOP1 <- data2_165[pos %in% anno_30TOP1$pos]
data2_30TOP1[,strain:=as.character(strain)]
data2_30TOP1[anno_30TOP1[,.(pos,region=gene,x_order=x,minus_log10P)],on="pos",
  `:=`(region=i.region,x_order=i.x_order,minus_log10P=i.minus_log10P)]
coverage <- fread(cmd=sprintf("gzip -dc %s",shQuote(coverage_file)))
coverage[,strain:=as.character(strain)]
data2_30TOP1[coverage[,.(strain,region,region_start=start,region_end=end,
  region_ACGT_fraction=ACGT_fraction,region_state)],on=.(strain,region),
  `:=`(region_start=i.region_start,region_end=i.region_end,
       region_ACGT_fraction=i.region_ACGT_fraction,region_state=i.region_state)]
if(anyNA(data2_30TOP1$region_state)) stop("Missing region state after coverage join")

data2_30TOP1[,display_state:=fcase(
  region_state=="gene_absent","gene_absent",
  region_state=="partial_truncated" & nuc=="-","partial_truncated",
  region_state=="gene_present" & nuc=="-","local_deletion",
  nuc %chin% c("A","C","G","T") & allele=="HP0543_plus","cagF_plus_associated",
  nuc %chin% c("A","C","G","T") & allele=="HP0543_minus","cagF_minus_associated",
  default="others")]
setorder(data2_30TOP1,strain,x_order)
save(data2_30TOP1,anno_30TOP1,file=output_rdata,compress="xz")
fwrite(data2_30TOP1[, .N,by=.(region_state,display_state)][order(region_state,display_state)],
  file.path(out_dir,"2.9164_global30TOP1_region_and_display_state_counts.tsv"),sep="\t")
cat("Saved:",output_rdata,"\nRows:",nrow(data2_30TOP1),"Strains:",uniqueN(data2_30TOP1$strain),"SNPs:",uniqueN(data2_30TOP1$pos),"\n")

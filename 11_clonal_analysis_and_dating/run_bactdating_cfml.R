# Usage: Rscript run_bactdating_cfml.R CFML_PREFIX DATES.tsv OUT_DIR RATE [USE_REC]
# DATES.tsv has two columns with headers id and year.
# RATE is the fixed clock rate in substitutions per genome per year.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4L || length(args) > 5L) {
  stop("Usage: Rscript run_bactdating_cfml.R CFML_PREFIX DATES.tsv OUT_DIR RATE [TRUE|FALSE]",
       call. = FALSE)
}

cfml_prefix <- args[1]
dates_file <- args[2]
output_dir <- args[3]
rate <- suppressWarnings(as.numeric(args[4]))
use_rec <- FALSE
if (length(args) == 5L) {
  if (!args[5] %in% c("TRUE", "FALSE")) {
    stop("USE_REC must be TRUE or FALSE.", call. = FALSE)
  }
  use_rec <- args[5] == "TRUE"
}
if (!is.finite(rate) || rate <= 0) {
  stop("RATE must be a positive number.", call. = FALSE)
}

library(BactDating)

tree <- loadCFML(cfml_prefix)
metadata <- read.delim(dates_file, colClasses = "character",
                       check.names = FALSE, quote = "", comment.char = "")
if (!all(c("id", "year") %in% names(metadata))) {
  stop("The date table must contain id and year columns.", call. = FALSE)
}
if (anyNA(metadata$id) || any(!nzchar(metadata$id)) || anyDuplicated(metadata$id)) {
  stop("Date table IDs must be non-empty and unique.", call. = FALSE)
}
if (anyDuplicated(tree$tip.label)) {
  stop("Tree tip labels must be unique.", call. = FALSE)
}

matched <- match(tree$tip.label, metadata$id)
if (anyNA(matched)) {
  stop("Missing dates for: ", paste(tree$tip.label[is.na(matched)], collapse = ", "),
       call. = FALSE)
}
dates <- suppressWarnings(as.numeric(metadata$year[matched]))
if (any(!is.finite(dates))) {
  stop("Invalid sampling years for: ",
       paste(tree$tip.label[!is.finite(dates)], collapse = ", "), call. = FALSE)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output_dir)) {
  stop("Cannot create output directory: ", output_dir, call. = FALSE)
}
write.table(data.frame(id = tree$tip.label, year = dates),
            file.path(output_dir, "tip_dates.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

res <- bactdate(tree, dates, initMu = rate, updateMu = FALSE,
                nbIts = 1e5, useRec = use_rec)

pdf(file.path(output_dir, "BactDating_traces.pdf"), width = 14, height = 10)
plot(res, "trace")
invisible(dev.off())

pdf(file.path(output_dir, "BactDating_tree_CI.pdf"), width = 12, height = 7)
par(mar = c(5, 4, 4, 15), cex = 1, xpd = TRUE)
plot(res, "treeCI")
invisible(dev.off())

png(file.path(output_dir, "BactDating_tree_CI.png"),
    width = 16, height = 8, units = "in", res = 300)
par(mar = c(5, 4, 4, 25), cex = 1, xpd = TRUE)
plot(res, "treeCI")
invisible(dev.off())

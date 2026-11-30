#!/usr/bin/env Rscript
# Assign manuscript patA types using the archived 1,197-site haplotype panel.
# Input is the per-isolate allele-state counts, including other and missing states.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript classify_patA_types.R <allele_state_counts.csv> <output.csv>",
       call. = FALSE)
}

data <- read.csv(args[1], colClasses = c(strain_key = "character"))
count_cols <- c("Alginate_red_count", "Alginate_blue_count",
                "Alginate_other_count", "Alginate_lack_count")
required <- c("strain_key", "Alginate_total_variant_count", count_cols)
if (!all(required %in% names(data))) {
  stop("Missing input columns: ", paste(setdiff(required, names(data)), collapse = ", "))
}
data <- data[required]
stopifnot(nrow(data) > 0L, !anyNA(data), all(nzchar(data$strain_key)),
          !anyDuplicated(data$strain_key))
counts <- as.matrix(data[count_cols])
total <- data$Alginate_total_variant_count
stopifnot(is.numeric(counts), all(is.finite(counts)), all(counts >= 0),
          all(counts == floor(counts)), all(total == 1197L),
          all(rowSums(counts) == total))

data$Alginate_red_fraction <- data$Alginate_red_count / total
data$Alginate_blue_fraction <- data$Alginate_blue_count / total
data$Alginate_type <- ifelse(
  data$Alginate_red_fraction > 0.90, "type_A",
  ifelse(data$Alginate_blue_fraction > 0.90, "type_B", "type_C")
)
write.csv(data, args[2], row.names = FALSE)
print(table(data$Alginate_type))

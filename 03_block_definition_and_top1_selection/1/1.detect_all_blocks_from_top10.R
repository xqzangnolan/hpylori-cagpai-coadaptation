library(dplyr)
library(stringr)

# ============================================================
# Detect candidate genomic blocks from the haplotype Top10 table.
#
# Connectivity rules:
#   1. A label such as A | B connects A and B.
#   2. Two genes that are adjacent in the GFF are connected when both genes
#      are represented by at least one retained Top10 annotation.
#   3. Connectivity is transitive. Thus A, A|B, B, and adjacent C form one
#      block even if B|C is absent from the Top10 table.
#
# POS order is never rearranged for block detection. Top3 ranking within each
# detected block uses: smaller lrt-pvalue, larger |beta|, smaller POS.
# ============================================================

project_dir <- "/Users/fernandaordonez/Desktop/4.Project3_ALLANP"

top10_file <- file.path(
  project_dir,
  paste0(
    "1.0CORE_3block/2.haplotype/1.top10_each/",
    "EU5707_Top10_eachGene_and_each3block_P_absBeta_POS_183SNP.txt"
  )
)

gff_file <- paste0(
  "/Users/fernandaordonez/Desktop/Project3_epistasis/",
  "01TypicalProfiles/03_cagF_HP0543/08.check_in_global_database/",
  "9.haplotype/2.test/1.global/26695.gff"
)

out_dir <- file.path(
  project_dir,
  paste0(
    "1.0CORE/2.RPS_Europe_Typical_AllSNP_cagF/",
    "3.V4PRS_5707_each_gene_3hits_2block/",
    "2.consider_all_block/1.top10_for_haplotype"
  )
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1. Read and validate Top10 data
# ============================================================
top10 <- read.delim(
  top10_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_cols <- c("variant", "gene", "lrt-pvalue", "beta")
missing_cols <- setdiff(required_cols, names(top10))
if (length(missing_cols) > 0) {
  stop("Top10 table is missing columns: ", paste(missing_cols, collapse = ", "))
}

top10 <- top10 %>%
  mutate(
    variant = as.integer(variant),
    gene = str_squish(as.character(gene)),
    `lrt-pvalue` = as.numeric(`lrt-pvalue`),
    beta = as.numeric(beta),
    abs_beta = abs(beta),
    source_row = row_number()
  ) %>%
  filter(!is.na(variant), !is.na(`lrt-pvalue`), gene != "") %>%
  arrange(variant, source_row)

if (!("special_block" %in% names(top10))) {
  top10$special_block <- ""
}
top10$special_block[is.na(top10$special_block)] <- ""

# Extract all HP locus IDs from every annotation. Intergenic labels naturally
# yield two IDs, for example HP0855 | HP0856 -> HP0855 and HP0856.
extract_hp_genes <- function(x) {
  # Preserve locus suffixes such as HP0129_1 and HP1417m_2. Truncating these
  # to four digits prevents an exact match to the corresponding GFF gene.
  unique(str_extract_all(x, "HP[0-9]{4}[A-Za-z0-9_]*")[[1]])
}

row_gene_lists <- lapply(top10$gene, extract_hp_genes)
touched_genes <- sort(unique(unlist(row_gene_lists)))

if (length(touched_genes) == 0) {
  stop("No HP locus IDs were found in the Top10 gene annotations.")
}

# ============================================================
# 2. Parse GFF and establish true gene adjacency
# ============================================================
gff <- read.delim(gff_file, header = FALSE, comment.char = "#", stringsAsFactors = FALSE)
gff <- gff[gff$V3 == "CDS", , drop = FALSE]
gff$gene <- str_remove(str_extract(gff$V9, "gene=[^;]+"), "^gene=")
gff <- gff %>%
  filter(!is.na(gene), gene != "") %>%
  transmute(
    gene,
    gff_start = as.integer(V4),
    gff_end = as.integer(V5),
    strand = V7
  ) %>%
  arrange(gff_start, gff_end) %>%
  distinct(gene, .keep_all = TRUE)

gff_index <- setNames(seq_len(nrow(gff)), gff$gene)

# Edge table: explicit intergenic links from Top10 annotations.
explicit_edges <- bind_rows(lapply(seq_along(row_gene_lists), function(i) {
  genes <- row_gene_lists[[i]]
  if (length(genes) < 2) return(NULL)
  pairs <- combn(genes, 2)
  data.frame(
    gene1 = pairs[1, ], gene2 = pairs[2, ],
    edge_type = "observed_intergenic_annotation",
    evidence = top10$gene[i],
    stringsAsFactors = FALSE
  )
}))

# Edge table: adjacent GFF genes that are both touched by retained Top10 SNPs.
adjacent_edges <- bind_rows(lapply(seq_len(max(0, nrow(gff) - 1)), function(i) {
  gene1 <- gff$gene[i]
  gene2 <- gff$gene[i + 1]
  if (!(gene1 %in% touched_genes && gene2 %in% touched_genes)) return(NULL)
  data.frame(
    gene1 = gene1,
    gene2 = gene2,
    edge_type = "adjacent_in_GFF_and_both_observed",
    evidence = paste(gene1, gene2, sep = " -> "),
    stringsAsFactors = FALSE
  )
}))

edges <- bind_rows(explicit_edges, adjacent_edges) %>%
  filter(gene1 != gene2) %>%
  distinct(gene1, gene2, edge_type, .keep_all = TRUE)

# ============================================================
# 3. Connected components without requiring an extra graph package
# ============================================================
neighbors <- setNames(vector("list", length(touched_genes)), touched_genes)
if (nrow(edges) > 0) {
  for (i in seq_len(nrow(edges))) {
    a <- edges$gene1[i]
    b <- edges$gene2[i]
    if (!(a %in% touched_genes)) touched_genes <- c(touched_genes, a)
    if (!(b %in% touched_genes)) touched_genes <- c(touched_genes, b)
    if (is.null(neighbors[[a]])) neighbors[[a]] <- character()
    if (is.null(neighbors[[b]])) neighbors[[b]] <- character()
    neighbors[[a]] <- unique(c(neighbors[[a]], b))
    neighbors[[b]] <- unique(c(neighbors[[b]], a))
  }
}

visited <- setNames(rep(FALSE, length(touched_genes)), touched_genes)
components <- list()

for (start_gene in touched_genes) {
  if (isTRUE(visited[[start_gene]])) next
  queue <- start_gene
  component <- character()
  visited[[start_gene]] <- TRUE

  while (length(queue) > 0) {
    current <- queue[1]
    queue <- queue[-1]
    component <- c(component, current)
    next_genes <- neighbors[[current]]
    if (is.null(next_genes)) next_genes <- character()
    unseen <- next_genes[!visited[next_genes]]
    if (length(unseen) > 0) {
      visited[unseen] <- TRUE
      queue <- c(queue, unseen)
    }
  }
  components[[length(components) + 1]] <- unique(component)
}

# Order components by GFF position, then assign stable block IDs.
component_min_pos <- vapply(components, function(genes) {
  positions <- gff$gff_start[match(genes, gff$gene)]
  if (all(is.na(positions))) Inf else min(positions, na.rm = TRUE)
}, numeric(1))
components <- components[order(component_min_pos)]

gene_to_component <- data.frame(
  gene = unlist(components),
  component_number = rep(seq_along(components), lengths(components)),
  stringsAsFactors = FALSE
)

# ============================================================
# 4. Assign each Top10 SNP row to its connected component
# ============================================================
row_component <- vapply(row_gene_lists, function(genes) {
  hits <- unique(gene_to_component$component_number[gene_to_component$gene %in% genes])
  if (length(hits) == 0) return(NA_integer_)
  if (length(hits) > 1) {
    stop("One annotation was assigned to multiple components: ", paste(genes, collapse = " | "))
  }
  hits
}, integer(1))

top10_blocked <- top10 %>%
  mutate(component_number = row_component)

# Rows without an HP locus ID are retained as annotation-specific singletons.
if (any(is.na(top10_blocked$component_number))) {
  unknown_annotations <- unique(top10_blocked$gene[is.na(top10_blocked$component_number)])
  next_component <- max(top10_blocked$component_number, na.rm = TRUE) + 1L
  unknown_map <- setNames(
    seq.int(next_component, length.out = length(unknown_annotations)),
    unknown_annotations
  )
  top10_blocked$component_number[is.na(top10_blocked$component_number)] <-
    unknown_map[top10_blocked$gene[is.na(top10_blocked$component_number)]]
}

# Reorder component IDs by the minimum observed SNP POS.
component_order <- top10_blocked %>%
  group_by(component_number) %>%
  summarise(min_variant = min(variant), .groups = "drop") %>%
  arrange(min_variant) %>%
  mutate(block_index = row_number())

top10_blocked <- top10_blocked %>%
  left_join(component_order, by = "component_number") %>%
  mutate(block_id = sprintf("block_%03d", block_index))

# Candidate block = multiple underlying genes or an observed intergenic label.
component_gene_counts <- gene_to_component %>%
  count(component_number, name = "underlying_gene_count")

top10_blocked <- top10_blocked %>%
  left_join(component_gene_counts, by = "component_number") %>%
  mutate(underlying_gene_count = coalesce(underlying_gene_count, 0L))

component_stats <- top10_blocked %>%
  group_by(block_id) %>%
  summarise(
    annotation_count_for_rule = n_distinct(gene),
    known_special_block = paste(
      sort(unique(special_block[special_block != ""])),
      collapse = ";"
    ),
    candidate_block = annotation_count_for_rule >= 2L | known_special_block != "",
    .groups = "drop"
  )

top10_blocked <- top10_blocked %>%
  left_join(component_stats, by = "block_id")

# ============================================================
# 5. Rank SNPs within each detected component and retain audit-ready Top3
# ============================================================
top10_blocked <- top10_blocked %>%
  group_by(block_id) %>%
  arrange(`lrt-pvalue`, desc(abs_beta), variant, .by_group = TRUE) %>%
  mutate(
    rank_in_detected_block = row_number(),
    selected_top3_in_detected_block = rank_in_detected_block <= 3
  ) %>%
  ungroup() %>%
  arrange(variant, source_row)

block_summary <- top10_blocked %>%
  group_by(block_id, component_number, candidate_block, known_special_block) %>%
  summarise(
    min_variant = min(variant),
    max_variant = max(variant),
    variant_count_in_top10_table = n(),
    annotation_count = n_distinct(gene),
    annotation_members = paste(unique(gene[order(variant)]), collapse = "; "),
    top3_variants = paste(
      variant[selected_top3_in_detected_block][
        order(rank_in_detected_block[selected_top3_in_detected_block])
      ],
      collapse = ";"
    ),
    top3_lrt_pvalues = paste(
      format(`lrt-pvalue`[selected_top3_in_detected_block][
        order(rank_in_detected_block[selected_top3_in_detected_block])
      ], scientific = TRUE),
      collapse = ";"
    ),
    .groups = "drop"
  ) %>%
  left_join(component_gene_counts, by = "component_number") %>%
  mutate(underlying_gene_count = coalesce(underlying_gene_count, 0L)) %>%
  rowwise() %>%
  mutate(
    underlying_genes = {
      genes <- gene_to_component$gene[
        gene_to_component$component_number == component_number
      ]
      genes <- genes[order(gff_index[genes], na.last = TRUE)]
      paste(genes, collapse = "; ")
    },
    gff_start = {
      genes <- gene_to_component$gene[
        gene_to_component$component_number == component_number
      ]
      values <- gff$gff_start[match(genes, gff$gene)]
      if (length(values) == 0 || all(is.na(values))) NA_integer_ else min(values, na.rm = TRUE)
    },
    gff_end = {
      genes <- gene_to_component$gene[
        gene_to_component$component_number == component_number
      ]
      values <- gff$gff_end[match(genes, gff$gene)]
      if (length(values) == 0 || all(is.na(values))) NA_integer_ else max(values, na.rm = TRUE)
    }
  ) %>%
  ungroup() %>%
  mutate(gff_span_bp = if_else(!is.na(gff_start) & !is.na(gff_end), gff_end - gff_start + 1L, NA_integer_)) %>%
  arrange(min_variant)

top3_table <- top10_blocked %>%
  filter(selected_top3_in_detected_block) %>%
  arrange(block_index, rank_in_detected_block)

# Update the haplotype Top10 table after merging all detected blocks:
#   candidate block -> at most Top10 across the complete block;
#   singleton component -> retain its existing per-gene/per-region Top10 rows.
updated_top10 <- top10_blocked %>%
  mutate(
    selected_for_updated_top10 = !candidate_block |
      rank_in_detected_block <= 10L,
    updated_selection_rule = if_else(
      candidate_block,
      paste0("Top10_within_detected_", block_id),
      "Top10_within_singleton_gene_or_region"
    )
  ) %>%
  filter(selected_for_updated_top10) %>%
  arrange(`lrt-pvalue`, desc(abs_beta), variant)

updated_top10_count <- nrow(updated_top10)

# One audit-ready master table for every variant in the original Top10 input.
# Final Top3 is selected within each final selection unit: a detected block or
# an unmerged singleton gene/region. Therefore every TOP3 row is also retained
# in the updated TOP10 table.
variant_selection_master <- top10_blocked %>%
  mutate(
    used_in_updated_TOP10 = !candidate_block | rank_in_detected_block <= 10L,
    used_in_final_TOP3 = used_in_updated_TOP10 & rank_in_detected_block <= 3L,
    final_selection_unit = if_else(
      candidate_block,
      "detected_block",
      "singleton_gene_or_region"
    ),
    selection_status = case_when(
      used_in_final_TOP3 ~ "TOP3",
      used_in_updated_TOP10 ~ "TOP10_not_TOP3",
      TRUE ~ "removed_after_block_merge"
    )
  ) %>%
  select(
    variant, gene, product, af, `filter-pvalue`, `lrt-pvalue`, `-LOG10(P)`,
    beta, abs_beta,
    special_block, block_id, candidate_block, known_special_block,
    annotation_count_for_rule, underlying_gene_count,
    rank_in_detected_block, final_selection_unit,
    used_in_updated_TOP10, used_in_final_TOP3, selection_status,
    selection_rule, source_row, component_number, min_variant, block_index
  ) %>%
  arrange(block_index, rank_in_detected_block, variant)

updated_filter_summary <- top10_blocked %>%
  group_by(block_id, candidate_block, known_special_block) %>%
  summarise(
    annotation_members = paste(unique(gene[order(variant)]), collapse = "; "),
    variants_before = n(),
    variants_after = if_else(
      first(candidate_block),
      min(10L, n()),
      n()
    ),
    variants_removed = variants_before - variants_after,
    retained_variants = paste(
      variant[order(`lrt-pvalue`, -abs_beta, variant)][
        seq_len(min(if_else(first(candidate_block), 10L, n()), n()))
      ],
      collapse = ";"
    ),
    .groups = "drop"
  ) %>%
  arrange(desc(candidate_block), block_id)

# ============================================================
# 6. Write results
# ============================================================
write.table(
  block_summary,
  file.path(out_dir, "detected_all_components_summary.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
write.table(
  block_summary %>% filter(candidate_block),
  file.path(out_dir, "detected_candidate_blocks_summary.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
write.table(
  top10_blocked,
  file.path(out_dir, "top10_SNPs_with_detected_block_assignment.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
write.table(
  top3_table,
  file.path(out_dir, "top3_variants_each_detected_component.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
write.table(
  top3_table %>% filter(candidate_block),
  file.path(out_dir, "top3_variants_each_candidate_block.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
write.table(
  edges,
  file.path(out_dir, "block_connectivity_edges.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
write.table(
  updated_top10,
  file.path(
    out_dir,
    paste0(
      "EU5707_Top10_eachGene_and_eachDetectedBlock_P_absBeta_POS_",
      updated_top10_count,
      "SNP.txt"
    )
  ),
  sep = "\t", row.names = FALSE, quote = FALSE
)
write.table(
  updated_top10$variant,
  file.path(
    out_dir,
    paste0(
      "EU5707_Top10_eachGene_and_eachDetectedBlock_P_absBeta_POS_",
      updated_top10_count,
      "SNP_list.txt"
    )
  ),
  sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE
)
write.table(
  updated_filter_summary,
  file.path(out_dir, "updated_top10_filter_summary.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
write.table(
  variant_selection_master,
  file.path(out_dir, "all_variants_TOP10_TOP3_selection_master.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
write.csv(
  variant_selection_master,
  file.path(out_dir, "all_variants_TOP10_TOP3_selection_master.csv"),
  row.names = FALSE, quote = TRUE
)

cat("Top10 SNP rows:", nrow(top10), "\n")
cat("Detected components:", nrow(block_summary), "\n")
cat("Candidate multi-gene/intergenic blocks:", sum(block_summary$candidate_block), "\n")
cat("Singleton components:", sum(!block_summary$candidate_block), "\n")
cat("Updated Top10 SNP rows:", updated_top10_count, "\n")
cat("Removed after all-block Top10 merging:", nrow(top10_blocked) - updated_top10_count, "\n")
cat("Final Top3 SNP rows:", sum(variant_selection_master$used_in_final_TOP3), "\n")
cat("Output directory:", out_dir, "\n")

print(
  block_summary %>%
    filter(candidate_block) %>%
    select(
      block_id, min_variant, max_variant,
      variant_count_in_top10_table, annotation_members,
      underlying_genes, top3_variants
    ),
  n = Inf, width = Inf
)

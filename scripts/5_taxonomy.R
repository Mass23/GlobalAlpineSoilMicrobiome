# =============================================================================
# Script 5 - Which taxa are alpine? Taxonomy and differential abundance, alpine vs lowland
#
# v2026-12-21: PERIALPINE samples (non-alpine, within 20 km of an alpine polygon; from the replicates rep_XX) are a third group of the same GAMs: every OTU gets a
#              log2 fold change alpine vs lowland (as before) AND perialpine vs lowland. Figure 5B overlays the perialpine distribution (teal outline, teal median) on the
#              alpine one; the tables have both. The tested OTUs are still chosen by their prevalence in the alpine or the lowland samples.
#
# v2026-12-03: (1) the units are the 90% OTUs (otuTable_soilCurated_OTU90_nextMAPrelease, the replacement of the family / genus aggregation: no read is lost
#              to an unassigned rank); the taxonomy of a 90% OTU is the most frequent lineage of its 97% OTUs (column OTU of the taxonomy file, weighted by
#              SeqCount); the tree goes from the domain to the family and its tips are the 90% OTUs, named by genus (or the lowest known rank) + id.
#              tax_rank = "family" (or another rank) still aggregates the OTUs of the BIOM to that rank, as before.
#              (2) the SEQUENCING STRATEGY (AMPLICON / WGS, column `strategy` of the sample table) is a fixed effect of every GAM, and panel C is a
#              PARTIAL Spearman correlation controlling for the strategy (majority strategy of every cluster).
#              (The text below says "family"; with the default settings read "90% OTU".)
#
# Samples : all alpine samples and the lowland samples of the lowland replicates (rep_XX of all_sampled_data.csv), at most max_per_cluster random samples of every cluster (so that big studies do
#           not dominate and the fit stays light); the prevalence is computed on ALL the alpine samples.
# Families: the OTUs aggregated to tax_rank = family with the taxonomy file (OTUs of chloroplasts, mitochondria and eukaryotes removed; an OTU whose lineage stops above family goes to an
#           'unclassified' taxon, which stays in the CLR but is not shown). Families present in at least min_prev of the alpine OR of the lowland samples are tested.
# Abundance: the centred log-ratio (CLR) of the family counts per sample, log2 scale: log2((count + clr_pseudocount) / geometric mean of the families of the sample); the pseudocount is clr_pseudocount (0.5; "half_min" =
#           half of the smallest non-zero value of the family table, printed in the log). A difference of CLR values is
#           a log2 fold change in the abundance relative to the rest of the community (compositional data: it is not an absolute change).
# Model   : one GAM per family (mgcv::bam, fREML, discrete): CLR ~ group + s(log10 reads) + s(share of unmapped reads) + s(latitude, longitude; spherical spline, k_space) + s(cluster; random effect).
#           The coefficient of group (Alpine - Lowland) is the log2 fold change accounting for sequencing depth, unmapped reads, geography (the contrast is made at the same place) and the study.
#           p-values from the t test of the coefficient, Benjamini-Hochberg FDR across the families.
# Figure  : A the taxonomic tree (domain > phylum > class > order > family) with the prevalence of every family in the alpine samples (bar; the grey point: in the lowland samples); B the log2 fold
#           change (95% interval) of every family, aligned with the tree; filled: FDR < fdr; C the link with the ENVFIT results of script 4: the Spearman correlation of the CLR abundance of every
#           family with the c_n_vars variables of the highest envfit r2 (tables/envfit_summary.csv of script 4, group c_group), across the alpine CLUSTERS (cluster means, so a study counts once);
#           dots: FDR < fdr (per variable, across the families); the numbers on top are the envfit r2 of the variables. Without that file panel C is left out.
#
# WITH THE 90% OTUs (default, tax_rank = NULL) the MAIN FIGURE summarises the OTUs by family (fig_rank; section 4c): the fig_n_groups families with the most tested OTUs (at least
#           fig_min_otus each) + "other families" + "no family assigned" (every tested OTU is in one row). A tree to family, share of the reads and number of tested OTUs; B ridgelines of the
#           log2 fold changes of the OTUs of every family (points: the OTUs), the share of OTUs enriched in the alpine / lowland soils and a Wilcoxon test of the family's OTUs against all
#           the other OTUs (CLR fold changes are relative); C the median (partial) Spearman correlation of the family's OTUs with the envfit variables. Tables: <rank>_summary_of_otus.csv,
#           <rank>_envfit_correlation_median.csv, otu_<rank>_groups.csv. Supplementary: figS5_volcano_otus.png (all the OTUs) and the OTU-level tree pages below.
#           (The description above, "every family", is the per-unit figure: with tax_rank = "family" it is the main figure, as before.)
#
# SUPPLEMENTARY FIGURE: figS5_family_tree_differential_abundance_all_pageNN_of_KK.png: ALL the tested families in taxonomic order, at most si_per_page per page (a phylum is kept on one page when
#           it fits), same palette and axes as the main figure; tables/family_figure_pages.csv says on which page every family is.
#
# FIGURE SIZE: with hundreds of families the figure shows fig_max_families of them, chosen by fig_select ("both": half the most prevalent in the alpine samples, half the largest fold changes, the
#           significant ones first); the tree stays taxonomic; the tables keep all families (column shown_in_figure).
#
# Input : sample_data_filtered.tsv (with the column `strategy`), results/all_sampled_data.csv (only its rep_XX columns), the filtered 90% OTU BIOM, the 97% OTU taxonomy file
# Usage : Rscript 5_taxonomy.R [sample_table] [all_sampled_data.csv] [filtered_biom] [out_folder] [envfit_summary.csv of script 4]
# Output: <out_folder>/fig5_family_tree_differential_abundance.png and tables/family_prevalence.csv, family_differential_abundance.csv, family_envfit_correlation.csv, da_samples.csv
# Needs : R packages mgcv, rbiom, Matrix, dplyr, tidyr, ggplot2 (parallel is part of R)
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(Matrix)
  library(rbiom)
  library(mgcv)
  library(grid)
})

TEST_MODE <- FALSE   # TRUE: a tiny run

args <- commandArgs(trailingOnly = TRUE)
data_folder     <- "/home/renku/work/epfl-altshuler/GlobalAlpineSoilMicrobiome/data"
results_default <- file.path(dirname(data_folder), "results")
sample_table  <- if (length(args) >= 1) as.character(args[1]) else file.path(data_folder, "sample_data_filtered.tsv")
env_table     <- if (length(args) >= 2) as.character(args[2]) else file.path(results_default, "all_sampled_data.csv")
filtered_biom <- if (length(args) >= 3) as.character(args[3]) else
  file.path(data_folder, "microbeatlas", "otuTable_soilCurated_OTU90_nextMAPrelease_filtered.biom")
out_folder    <- if (length(args) >= 4) as.character(args[4]) else file.path(results_default, "5_family_differential_abundance")
envfit_file   <- if (length(args) >= 5) as.character(args[5]) else file.path(results_default, "4_variance_partitioning", "tables", "envfit_summary.csv")

CFG <- list(
  sample_file = sample_table, env_file = env_table, biom_file = filtered_biom,
  id_table = "Sample_acc", id_env = "site", biom_id = "Accessions",
  group_col = "perialpine_alpine", alpine_value = "Alpine", lowland_value = "Lowland", cluster_col = "cluster_id",
  rare_depth = 1000,            # samples with fewer (mapped) reads are dropped
  lowland_reps = 5,             # the lowland replicates (rep_01 ...) whose samples form the lowland pool
  max_per_cluster = 10,         # at most this many random samples of every cluster in the models
  taxonomy_file = file.path(data_folder, "microbeatlas", "taxonomy_soilCurated_OTU97_nextMAPrelease.tsv"),
  tax_rank = NULL,              # NULL: the units are the OTUs of the BIOM (the 90% OTUs); "family", "genus", ...: the OTUs are aggregated to that rank
  tax_fill = TRUE, tax_exclude = "chloroplast|mitochond|Eukaryota|Eukarya", tax_id_col = NULL, tax_lineage_col = NULL, tax_skip = 0,
  min_prev = 0.10,              # a family is tested if it is present in at least this share of the alpine OR of the lowland samples
  clr_pseudocount = 0.5,        # added to the counts before the log; "half_min" = half of the smallest non-zero value of the family table that goes into the CLR (printed in the log; not the default)
  k_space = 30,                 # basis functions of the spherical spline of the coordinates
  n_cores = 4,                  # families fitted in parallel
  fdr = 0.05,
  envfit_file = envfit_file,    # tables/envfit_summary.csv of script 4 (panel C); a missing file: no panel C
  c_group = "Alpine", c_n_vars = 10,   # panel C: the variables with the highest envfit r2 in this group of script 4, at most this many
  fig_max_families = 60,        # the figure shows at most this many families (the tables have all of them); NULL / Inf: all
  si_all_families = TRUE,       # supplementary figure(s) with ALL the tested families (in pages of si_per_page), when the main figure shows fewer
  si_per_page = 70,
  fig_rank = "family",          # 90% OTUs: the main figure summarises the OTUs by this rank ("family", "order", "class" or "phylum")
  fig_n_groups = 30,            # ... the groups (families) with the most tested OTUs, at most this many, with at least fig_min_otus each; the other OTUs go to "other families" / "no family assigned"
  fig_min_otus = 10,
  fig_select = "both",          # which: "prevalence" (the most prevalent in the alpine samples), "effect" (the largest |fold change|, the significant first) or "both" (half of each)
  min_tips_label = 4,           # phyla with at least this many families in the figure get a name
  cols = c(Alpine = "#2C5F9E", Perialpine = "#4FA3A5", Lowland = "#7A9A7E", ns = "grey55")
)
if (TEST_MODE) { out_folder <- paste0(out_folder, "_TEST"); CFG$lowland_reps <- 2; CFG$n_cores <- 2; CFG$k_space <- 15 }
dir.create(file.path(out_folder, "tables"), recursive = TRUE, showWarnings = FALSE)
out_t <- function(...) file.path(out_folder, "tables", ...)
set.seed(1)

theme_fig <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), plot.tag = element_text(face = "bold", size = 16))
to_sparse <- function(m) {
  if (inherits(m, "simple_triplet_matrix")) Matrix::sparseMatrix(i = m$i, j = m$j, x = m$v, dims = c(m$nrow, m$ncol), dimnames = list(m$dimnames[[1]], m$dimnames[[2]]))
  else as(m, "dgCMatrix")
}
cluster_ids <- function(t_g) { cl <- as.character(t_g[[CFG$cluster_col]]); no <- is.na(cl) | !nzchar(cl); cl[no] <- paste0("none", which(no)); cl }
yes <- function(x) tolower(trimws(as.character(x))) %in% c("yes", "true", "1", "y")

# The taxonomy table of the OTUs (taxonomy_soilCurated_OTU97_nextMAPrelease.tsv): TAB-separated, a header (OID, OTU, Tax, ..., OrigTax, ..., RemapSeqs), long fields (lists of species /
# accessions) and the sequence. Read from a sample of its lines:
#   * the OTU ID is the column OID (or, without header, the column whose values match the OTUs of the BIOM, exactly or by the number at the end of the id: "97_123" ~ "123");
#   * the LINEAGE is the column Tax (or, without header, the short column with the most ";" separators); the ranks are its first six elements after tax_skip, with [organelle]
#     tags, (confidence) values and prefixes (d__) removed. The raw Tax and OrigTax strings are kept to recognise chloroplasts, mitochondria and eukaryotes.
# tax_id_col / tax_lineage_col (column numbers) override the detection. Only these columns are read from the whole file.
read_taxonomy <- function(file, otu_ids) {
  smp <- readLines(file, n = 400, warn = FALSE); fl <- strsplit(smp, "\t", fixed = TRUE); nc <- max(lengths(fl))
  if (nc < 2) { message("The taxonomy file has no tab-separated columns: ", file); return(NULL) }
  M <- t(vapply(fl, function(z) { length(z) <- nc; z[is.na(z)] <- ""; z }, character(nc)))
  hdr <- tolower(trimws(M[1, ])); has_hdr <- sum(hdr %in% c("oid", "otu", "tax", "taxonomy", "lineage", "origtax", "repsequenceid", "seqcount", "remapseqs")) >= 2
  message(sprintf("Taxonomy file %s: %d columns%s", basename(file), nc, if (has_hdr) paste0("; header: ", paste(substr(M[1, seq_len(min(nc, 21))], 1, 14), collapse = " ")) else paste0("; the last four fields of the first line: ", paste(substr(M[1, max(1, nc - 3):nc], 1, 40), collapse = " | "))))
  if (has_hdr) M <- M[-1, , drop = FALSE]
  nkey <- function(x) sub("^.*?([0-9]+)$", "\\1", x, perl = TRUE); okey <- nkey(otu_ids)
  uniq <- vapply(seq_len(nc), function(j) length(unique(M[, j])) / nrow(M), 1)                          # an id column has a different value in every row (a length column does not)
  exact <- vapply(seq_len(nc), function(j) mean(M[, j] %in% otu_ids), 1); numk <- vapply(seq_len(nc), function(j) mean(grepl("[0-9]+$", M[, j]) & nkey(M[, j]) %in% okey), 1)
  last_max <- function(v) { w <- which(v >= max(v) - 1e-9); w[length(w)] }
  h_id <- if (has_hdr) match(intersect(c("oid", "otu_id", "otuid", "id"), hdr)[1], hdr) else NA_integer_
  if (!is.null(CFG$tax_id_col)) { idc <- CFG$tax_id_col; use_exact <- exact[idc] >= 0.3
  } else if (!is.na(h_id) && max(exact[h_id], numk[h_id]) >= 0.3) { idc <- h_id; use_exact <- exact[h_id] >= 0.3
  } else { use_exact <- max(exact * uniq) >= 0.3; idc <- if (use_exact) last_max(exact * uniq) else last_max(numk * uniq)
    if (max(exact * uniq, numk * uniq) < 0.3) { message(sprintf("  no column of the taxonomy file matches the OTU ids of the BIOM (best: %.0f%%); examples of the BIOM ids: %s; set tax_id_col: no taxonomic analysis", 100 * max(exact * uniq, numk * uniq), paste(head(otu_ids, 3), collapse = ", "))); return(NULL) } }
  cand <- setdiff(seq_len(nc), idc)
  sc <- vapply(cand, function(j) mean(grepl(";", M[, j], fixed = TRUE)), 1); len <- vapply(cand, function(j) median(nchar(M[, j])), 1)
  nsep <- vapply(cand, function(j) mean(nchar(M[, j]) - nchar(gsub(";", "", M[, j], fixed = TRUE))), 1); okc <- sc > 0.5 & len < 600
  h_lin <- if (has_hdr) match(intersect(c("tax", "taxonomy", "lineage"), hdr)[1], hdr) else NA_integer_
  lc <- if (!is.null(CFG$tax_lineage_col)) CFG$tax_lineage_col else if (!is.na(h_lin)) h_lin else if (any(okc)) cand[okc][which.max(nsep[okc])] else NA_integer_
  if (is.na(lc)) { message("  no column of the taxonomy file looks like a lineage (short strings with ';'); set tax_lineage_col: no taxonomic analysis"); return(NULL) }
  oc <- if (has_hdr) match("origtax", hdr) else NA_integer_
  cc <- rep("NULL", nc); cc[na.omit(unique(c(idc, lc, oc)))] <- "character"
  tx <- read.delim(file, header = FALSE, quote = "", comment.char = "", stringsAsFactors = FALSE, colClasses = cc, fill = TRUE, na.strings = character(0), col.names = paste0("V", seq_len(nc)))
  id_f <- tx[[paste0("V", idc)]]; raw_f <- tx[[paste0("V", lc)]]; orig_f <- if (!is.na(oc)) tx[[paste0("V", oc)]] else rep("", nrow(tx))
  bi <- if (use_exact) match(id_f, otu_ids) else match(nkey(id_f), okey)
  ok <- !is.na(bi) & !duplicated(bi); id_b <- otu_ids[bi[ok]]; raw <- raw_f[ok]; excl <- paste(raw_f[ok], orig_f[ok])
  message(sprintf("  OTU id = column %d%s (%s), lineage = column %d%s%s; %d of the %d OTUs of the BIOM have a taxonomy", idc, if (has_hdr) paste0(" '", hdr[idc], "'") else "", if (use_exact) "same ids as the BIOM" else "matched by the number at the end of the id",
                  lc, if (has_hdr) paste0(" '", hdr[lc], "'") else "", if (!is.na(oc)) paste0(", original taxonomy = column ", oc) else "", length(id_b), length(otu_ids)))
  clean <- function(z) { z <- trimws(z); z <- gsub("\\[[^]]*\\]", "", z); z <- sub("\\s*\\([0-9.]+\\)$", "", z); z <- sub("^[A-Za-z]__", "", z)
    z[!nzchar(z) | grepl("^(uncultured|unidentified|unclassified|incertae sedis|unassigned|NA|environmental sample|metagenome)", z, ignore.case = TRUE)] <- NA_character_; z }
  parts <- strsplit(raw, ";", fixed = TRUE); if (CFG$tax_skip > 0) parts <- lapply(parts, function(z) if (length(z) > CFG$tax_skip) z[-seq_len(CFG$tax_skip)] else character(0))
  ranks <- matrix(t(vapply(parts, function(z) { z <- clean(z); length(z) <- 6; z }, character(6))), ncol = 6, dimnames = list(NULL, c("domain", "phylum", "class", "order", "family", "genus")))
  set.seed(2); ex <- sample(length(raw), min(3, length(raw)))
  for (i in ex) message(sprintf("  example: OTU %s | %s  ->  %s", id_b[i], substr(raw[i], 1, 80), paste(ifelse(is.na(ranks[i, ]), "-", ranks[i, ]), collapse = " > ")))
  message(sprintf("  OTUs with a phylum / family / genus: %.0f%% / %.0f%% / %.0f%%; domains: %s", 100 * mean(!is.na(ranks[, 2])), 100 * mean(!is.na(ranks[, 5])), 100 * mean(!is.na(ranks[, 6])),
                  paste(head(paste0(names(sort(table(ranks[, 1]), decreasing = TRUE)), " ", sort(table(ranks[, 1]), decreasing = TRUE)), 4), collapse = ", ")))
  list(ids = id_b, ranks = ranks, raw = raw, excl = excl)
}
# OTUs of another level than the taxonomy file (e.g. the 90% OTUs, ids "90_123"): the taxonomy file describes the 97% OTUs and its column OTU lists, for every
# 97% OTU, the OTUs that contain it at the other levels ("90_18586;96_71849;97_93398"). A 90% OTU gets the most frequent lineage of its 97% OTUs (weighted by SeqCount when
# the file has it), and it is EXCLUDED (chloroplast / mitochondria / eukaryote, tax_exclude) only if most of the weight of its 97% OTUs is. read_taxonomy_auto() decides from the
# ids of the BIOM which reader to use; both return the same structure (ids, ranks, raw, excl).
otu_level_of <- function(ids) { pre <- sub("_.*$", "", ids[grepl("^[0-9]+_", ids)]); if (!length(pre)) return(NA_character_); names(sort(table(pre), decreasing = TRUE))[1] }
read_taxonomy_level <- function(file, otu_ids, level) {
  hdr <- strsplit(readLines(file, n = 1, warn = FALSE), "\t", fixed = TRUE)[[1]]; hl <- tolower(trimws(hdr))
  need <- c(oid = "oid", otu = "otu", tax = "tax"); pos <- match(need, hl)
  if (anyNA(pos)) { message("  the taxonomy file lacks the column(s) ", paste(need[is.na(pos)], collapse = ", "), ": the ", level, "% OTUs get no taxonomy"); return(NULL) }
  po <- match("origtax", hl); pw <- match("seqcount", hl)
  cc <- rep("NULL", length(hdr)); cc[na.omit(c(pos, po, pw))] <- "character"
  tx <- read.delim(file, header = TRUE, quote = "", comment.char = "", stringsAsFactors = FALSE, colClasses = cc, fill = TRUE, na.strings = character(0), check.names = FALSE)
  names(tx) <- tolower(names(tx))
  tok <- regmatches(tx$otu, regexpr(paste0("(^|;)", level, "_[^;]+"), tx$otu)); has <- grepl(paste0("(^|;)", level, "_"), tx$otu)
  parent <- rep(NA_character_, nrow(tx)); parent[has] <- sub("^;", "", tok)
  if (!any(parent %in% otu_ids)) {                                                                 # the BIOM may write the ids differently: match by the number at the end
    nk <- function(x) sub("^.*?([0-9]+)$", "\\1", x, perl = TRUE); bi <- match(nk(parent), nk(otu_ids)); parent <- ifelse(is.na(bi), NA_character_, otu_ids[bi])
  }
  ok <- !is.na(parent) & parent %in% otu_ids
  message(sprintf("  %s%% OTUs: %d of the %d of the BIOM are the parent of at least one 97%% OTU of the taxonomy file (%d 97%% OTUs used)", level, length(unique(parent[ok])), length(otu_ids), sum(ok)))
  if (!any(ok)) { message("  no ", level, "% OTU of the BIOM is found in the column OTU of the taxonomy file: no taxonomy"); return(NULL) }
  w <- if (!is.na(pw)) suppressWarnings(as.numeric(tx$seqcount)) else rep(1, nrow(tx)); w[!is.finite(w) | w <= 0] <- 1
  orig <- if (!is.na(po)) tx$origtax else rep("", nrow(tx)); flag <- if (!is.null(CFG$tax_exclude) && nzchar(CFG$tax_exclude)) grepl(CFG$tax_exclude, paste(tx$tax, orig), ignore.case = TRUE) else rep(FALSE, nrow(tx))
  d <- data.frame(p = parent[ok], lin = tx$tax[ok], ex = paste(tx$tax[ok], orig[ok]), w = w[ok], flag = flag[ok], stringsAsFactors = FALSE)
  agg <- d %>% group_by(p) %>% summarise(lin_top = { s <- tapply(w, lin, sum); names(s)[which.max(s)] }, share_lin = { s <- tapply(w, lin, sum); max(s) / sum(s) },
                                         flag_share = sum(w[flag]) / sum(w), ex_major = ex[flag][which.max(c(w[flag], -Inf))[1]], ex_minor = ex[!flag][which.max(c(w[!flag], -Inf))[1]], n97 = n(), .groups = "drop") %>% rename(lin = lin_top)
  agg$excl <- ifelse(agg$flag_share > 0.5, agg$ex_major, ifelse(is.na(agg$ex_minor), agg$lin, agg$ex_minor))
  message(sprintf("  %s%% OTUs: median %d 97%% OTUs each; the chosen lineage holds %.0f%% of the weight of its 97%% OTUs (median); %d of them are mostly chloroplast / mitochondria / eukaryote",
                  level, as.integer(median(agg$n97)), 100 * median(agg$share_lin), sum(agg$flag_share > 0.5)))
  clean <- function(z) { z <- trimws(z); z <- gsub("\\[[^]]*\\]", "", z); z <- sub("\\s*\\([0-9.]+\\)$", "", z); z <- sub("^[A-Za-z]__", "", z)
    z[!nzchar(z) | grepl("^(uncultured|unidentified|unclassified|incertae sedis|unassigned|NA|environmental sample|metagenome)", z, ignore.case = TRUE)] <- NA_character_; z }
  parts <- strsplit(agg$lin, ";", fixed = TRUE); if (CFG$tax_skip > 0) parts <- lapply(parts, function(z) if (length(z) > CFG$tax_skip) z[-seq_len(CFG$tax_skip)] else character(0))
  ranks <- matrix(t(vapply(parts, function(z) { z <- clean(z); length(z) <- 6; z }, character(6))), ncol = 6, dimnames = list(NULL, c("domain", "phylum", "class", "order", "family", "genus")))
  set.seed(2); for (i in sample(nrow(agg), min(3, nrow(agg)))) message(sprintf("  example: %s (%d 97%% OTUs) -> %s", agg$p[i], agg$n97[i], paste(ifelse(is.na(ranks[i, ]), "-", ranks[i, ]), collapse = " > ")))
  message(sprintf("  %s%% OTUs with a phylum / family / genus: %.0f%% / %.0f%% / %.0f%%", level, 100 * mean(!is.na(ranks[, 2])), 100 * mean(!is.na(ranks[, 5])), 100 * mean(!is.na(ranks[, 6]))))
  list(ids = agg$p, ranks = ranks, raw = agg$lin, excl = agg$excl)
}
read_taxonomy_auto <- function(file, otu_ids) {
  lv <- otu_level_of(otu_ids)
  if (is.na(lv) || lv == "97") return(read_taxonomy(file, otu_ids))
  message(sprintf("Taxonomy file %s for the %s%% OTUs of the BIOM (through the 97%% OTUs it lists)", basename(file), lv))
  read_taxonomy_level(file, otu_ids, lv)
}
tax_agg <- function(tax, rank, ids, fill = CFG$tax_fill) {                                               # an indicator matrix taxa x OTUs for a rank
  rk <- if (is.numeric(rank)) rank else match(tolower(rank), c("domain", "phylum", "class", "order", "family", "genus")); if (is.na(rk)) stop("tax_rank must be domain, phylum, class, order, family or genus")
  R <- tax$ranks[match(ids, tax$ids), , drop = FALSE]; has <- !is.na(R[, rk]); lab <- rep(NA_character_, length(ids)); filled <- rep(FALSE, length(ids))
  lab[has] <- apply(R[has, seq_len(rk), drop = FALSE], 1, function(z) paste(z[!is.na(z)], collapse = ";"))
  if (isTRUE(fill)) {                                                                                  # lineage stops above the rank: an 'unclassified' taxon of the lowest known rank
    rest <- which(!has & !is.na(R[, 1]))
    if (length(rest)) { low <- vapply(rest, function(i) max(which(!is.na(R[i, seq_len(rk)]))), 1L)
      lab[rest] <- vapply(seq_along(rest), function(k) paste0(paste(R[rest[k], seq_len(low[k])][!is.na(R[rest[k], seq_len(low[k])])], collapse = ";"), ";(unclassified ", colnames(R)[rk], ")"), ""); filled[rest] <- TRUE }
  }
  assigned <- !is.na(lab); taxa <- sort(unique(lab[assigned]))
  list(Agg = Matrix::sparseMatrix(i = match(lab[assigned], taxa), j = which(assigned), x = 1, dims = c(length(taxa), length(ids)), dimnames = list(taxa, ids)), assigned = assigned, filled = filled, n_taxa = length(taxa), lab = lab, R = R)
}


# ---- Sequencing strategy: a FIXED EFFECT in every model ------------------------------------------------------------------------------------------
# The column `strategy` of the sample table (written by microbeatlas_filter_data.R from the MicrobeAtlas run table): AMPLICON (16S amplicon sequencing) or
# WGS (16S reads of shotgun metagenomes); samples without a run are UNKNOWN. The most frequent level is the reference: curves are drawn for it, and
# alpine is compared with lowland at the same strategy. A model whose data hold a single level leaves the term out. For pairs of samples, the
# pair of strategies (e.g. "AMPLICON x WGS") is the fixed effect.
# The run table holds the SRA library strategies (AMPLICON, WGS, RNA-SEQ, WGA, CLONE, EST, ...). They are grouped (STRATEGY_GROUPS; the column of the
# table keeps the raw value): AMPLICON; WGS = shotgun DNA (WGS, WGA, WCS); RNA-SEQ = metatranscriptomes; everything else and UNKNOWN = OTHER. A group with
# fewer than STRATEGY_MIN_N samples (of the table given) joins OTHER.
STRATEGY_GROUPS <- c(AMPLICON = "AMPLICON", WGS = "WGS", WGA = "WGS", WCS = "WGS", "RNA-SEQ" = "RNA-SEQ")
STRATEGY_MIN_N <- 30
strategy_of <- function(tab, quiet = FALSE) {
  if (!"strategy" %in% names(tab)) {
    message("WARNING: the sample table has no column 'strategy' (written by microbeatlas_filter_data.R): the models are NOT adjusted for the sequencing strategy")
    return(factor(rep("UNKNOWN", nrow(tab))))
  }
  raw <- toupper(trimws(as.character(tab$strategy))); raw[is.na(raw) | !nzchar(raw) | raw == "NA"] <- "UNKNOWN"
  s <- unname(STRATEGY_GROUPS[raw]); s[is.na(s)] <- "OTHER"
  small <- setdiff(names(which(table(s) < STRATEGY_MIN_N)), "OTHER"); s[s %in% small] <- "OTHER"
  if (!quiet && length(unique(raw)) > 1) {
    tb <- table(raw, s); grp <- sort(unique(s))
    message("Sequencing strategy groups (raw SRA strategy -> group, samples): ", paste(vapply(grp, function(g) sprintf("%s = %s", g, paste(sprintf("%s %d", rownames(tb)[tb[, g] > 0], tb[tb[, g] > 0, g]), collapse = ", ")), ""), collapse = " | "))
    if (length(small)) message("  groups with fewer than ", STRATEGY_MIN_N, " samples moved to OTHER: ", paste(small, collapse = ", "))
  }
  s <- factor(s, levels = names(sort(table(s), decreasing = TRUE)))
  if ("AMPLICON" %in% levels(s)) s <- relevel(s, "AMPLICON")                                    # amplicon is the reference (the most frequent in MicrobeAtlas)
  s
}
strategy_rhs <- function(f) if (nlevels(droplevels(factor(f))) > 1) "+ strategy" else ""
strategy_pair <- function(a, b) { a <- as.character(a); b <- as.character(b); ifelse(a <= b, paste(a, b, sep = " x "), paste(b, a, sep = " x ")) }
strategy_table <- function(group, strategy, what = "samples") {
  tb <- table(group, strategy); message(sprintf("Sequencing strategy (%s): %s", what, paste(vapply(rownames(tb), function(g) sprintf("%s %s", g, paste(sprintf("%s %d (%.0f%%)", colnames(tb), tb[g, ], 100 * tb[g, ] / max(sum(tb[g, ]), 1)), collapse = ", ")), ""), collapse = " | ")))
}

## ---- 1. Data ------------------------------------------------------------------------------------------------------------------------------
# ---- MAIN vs SI (v2026-12-22): by default the main figures compare alpine with lowland and leave the perialpine samples out;
# with the environment variable PERIALPINE=si (set by the Snakemake rules analysis_step_*_si) the three-group version is made for the SI.
THREE_GROUPS <- identical(toupper(Sys.getenv("PERIALPINE", "main")), "SI")
drop_perialpine <- function(tab) {
  if (THREE_GROUPS || !"perialpine_alpine" %in% names(tab)) return(tab)
  keep <- is.na(tab$perialpine_alpine) | tab$perialpine_alpine != "Perialpine"
  message(sprintf("Main figure: alpine vs lowland, %d perialpine samples left out (PERIALPINE=si for the three-group SI version)", sum(!keep)))
  tab[keep, , drop = FALSE]
}
raw <- read.delim(CFG$sample_file, quote = "", comment.char = "", stringsAsFactors = FALSE, check.names = FALSE, fill = FALSE)
raw <- drop_perialpine(raw)
need <- c(CFG$id_table, CFG$biom_id, CFG$group_col, CFG$cluster_col, "Latitude", "Longitude", "alpha_total_n_reads", "unmapped_raw_counts", "total_raw_counts")
miss <- setdiff(need, names(raw)); if (length(miss)) stop("Missing columns in ", CFG$sample_file, ": ", paste(miss, collapse = ", "))
tab <- raw[raw[[CFG$group_col]] %in% c(CFG$alpine_value, CFG$lowland_value, "Perialpine"), ]
tab <- tab[is.finite(tab$Latitude) & is.finite(tab$Longitude) & is.finite(tab$alpha_total_n_reads) & tab$alpha_total_n_reads >= CFG$rare_depth, ]
env <- read.csv(CFG$env_file, check.names = FALSE, stringsAsFactors = FALSE); env <- env[!duplicated(env[[CFG$id_env]]), ]
mm <- match(tab[[CFG$id_table]], env[[CFG$id_env]]); tab <- tab[!is.na(mm), ]; env <- env[mm[!is.na(mm)], , drop = FALSE]
is_alp <- tab[[CFG$group_col]] == CFG$alpine_value; is_peri <- tab[[CFG$group_col]] == "Perialpine"
rep_cols <- head(sort(grep("^rep_[0-9]+$", names(env), value = TRUE)), CFG$lowland_reps)
alp_ix <- which(is_alp); low_ix <- sort(unique(unlist(lapply(rep_cols, function(rc) which(!is_alp & !is_peri & yes(env[[rc]]))))))
peri_ix <- sort(unique(unlist(lapply(rep_cols, function(rc) which(is_peri & yes(env[[rc]]))))))
message(sprintf("%d alpine, %d lowland and %d perialpine samples (lowland and perialpine: the union of %d replicates)", length(alp_ix), length(low_ix), length(peri_ix), length(rep_cols)))
if (length(alp_ix) < 50 || length(low_ix) < 50) stop("fewer than 50 alpine or lowland samples: check the replicate columns rep_XX of ", basename(CFG$env_file))

message("Reading the BIOM: ", CFG$biom_file)
biom <- rbiom::read_biom(CFG$biom_file); ids <- intersect(tab[[CFG$biom_id]][c(alp_ix, low_ix, peri_ix)], biom$samples); biom <- biom[ids]
X <- to_sparse(biom$counts); X <- X[rownames(X) != "Unmapped", , drop = FALSE]; rm(biom); invisible(gc())
col_of <- match(tab[[CFG$biom_id]], colnames(X))
if (is.null(CFG$taxonomy_file) || !file.exists(CFG$taxonomy_file)) stop("this script needs the taxonomy file (taxonomy_file): ", CFG$taxonomy_file)
tax <- read_taxonomy_auto(CFG$taxonomy_file, rownames(X)); if (is.null(tax)) stop("the taxonomy file could not be matched to the BIOM (see the lines above)")
if (!is.null(CFG$tax_exclude) && nzchar(CFG$tax_exclude)) {
  ex <- rownames(X) %in% tax$ids[grepl(CFG$tax_exclude, tax$excl, ignore.case = TRUE)]
  for (gp in c("Alpine", "Lowland")) { cols <- unique(col_of[if (gp == "Alpine") alp_ix else low_ix]); cols <- cols[!is.na(cols)]
    v <- Matrix::colSums(X[ex, cols, drop = FALSE]) / pmax(Matrix::colSums(X[, cols, drop = FALSE]), 1)
    message(sprintf("  chloroplast / mitochondria / eukaryote OTUs (%d): %s samples: median %.1f%% of the reads", sum(ex), gp, 100 * median(v))) }
  X <- X[!ex, , drop = FALSE]
}
tot <- Matrix::colSums(X); good <- !is.na(col_of) & tot[pmax(col_of, 1)] >= CFG$rare_depth
alp_ix <- alp_ix[good[alp_ix]]; low_ix <- low_ix[good[low_ix]]; peri_ix <- peri_ix[good[peri_ix]]
has_peri <- length(peri_ix) >= 50; if (!has_peri) { if (length(peri_ix)) message("fewer than 50 perialpine samples: no perialpine group"); peri_ix <- integer(0) }
sel_ix <- c(alp_ix, low_ix, peri_ix); grp_sel <- rep(c("Alpine", "Lowland", "Perialpine"), c(length(alp_ix), length(low_ix), length(peri_ix)))
otu_mode <- is.null(CFG$tax_rank)
if (otu_mode) {                                                                                       # the units are the OTUs themselves (an OTU without taxonomy is kept, without lineage)
  oid <- rownames(X); Rm <- tax$ranks[match(oid, tax$ids), , drop = FALSE]
  ag <- list(Agg = as(Matrix::Diagonal(length(oid)), "CsparseMatrix"), assigned = rep(TRUE, length(oid)), filled = rep(FALSE, length(oid)), n_taxa = length(oid), lab = oid, R = Rm)
  dimnames(ag$Agg) <- list(oid, oid); mass <- Matrix::rowSums(X)
  lv <- otu_level_of(oid); UNIT_SG <- if (is.na(lv)) "OTU" else paste0(lv, "% OTU"); UNIT_PL <- paste0(UNIT_SG, "s")
  message(sprintf("Units: the %d %s of the BIOM; %.1f%% of the reads are in OTUs with a family, %.1f%% in OTUs without any taxonomy", length(oid), UNIT_PL, 100 * sum(mass[!is.na(Rm[, 5])]) / sum(mass), 100 * sum(mass[is.na(Rm[, 1])]) / sum(mass)))
} else { UNIT_SG <- CFG$tax_rank; UNIT_PL <- if (CFG$tax_rank == "family") "families" else if (CFG$tax_rank == "genus") "genera" else paste0(CFG$tax_rank, " taxa")
ag <- tax_agg(tax, CFG$tax_rank, rownames(X)); mass <- Matrix::rowSums(X)
message(sprintf("Aggregated to %s: %d taxa from %d OTUs; %.1f%% of the reads have a %s, %.1f%% are in 'unclassified' taxa", CFG$tax_rank, ag$n_taxa, sum(ag$assigned), 100 * sum(mass[ag$assigned & !ag$filled]) / sum(mass), CFG$tax_rank, 100 * sum(mass[ag$filled]) / sum(mass))) }
Cfam <- ag$Agg %*% X[, col_of[sel_ix], drop = FALSE]; rm(X)                                              # families x samples: counts
is_a <- grp_sel == "Alpine"
prev_alp <- Matrix::rowMeans(Cfam[, is_a, drop = FALSE] > 0); prev_low <- Matrix::rowMeans(Cfam[, grp_sel == "Lowland", drop = FALSE] > 0)
keep <- prev_alp >= CFG$min_prev | prev_low >= CFG$min_prev
message(sprintf("%d of %d %s are present in at least %.0f%% of the alpine or of the lowland samples (tested)", sum(keep), nrow(Cfam), UNIT_PL, 100 * CFG$min_prev))
if (sum(keep) < 5) stop("fewer than 5 taxa pass min_prev")

# the centred log-ratio (log2) of every sample over the kept taxa
Ck <- as.matrix(Cfam[keep, , drop = FALSE]); min_nz <- min(Ck[Ck > 0])
pc <- if (is.numeric(CFG$clr_pseudocount)) CFG$clr_pseudocount else 0.5 * min_nz
message(sprintf("CLR pseudocount: %g (%s; smallest non-zero value of the family table: %g; %s)", pc, if (is.numeric(CFG$clr_pseudocount)) "set by clr_pseudocount" else "half of it", min_nz, if (all(abs(Ck[Ck > 0] - round(Ck[Ck > 0])) < 1e-8)) "the counts are integers" else "the counts are NOT integers"))
L <- log(Ck + pc); clr <- sweep(L, 2, colMeans(L)) / log(2); rm(L, Ck)
disp <- !grepl("unclassified", rownames(clr), fixed = TRUE)                                              # the 'unclassified' taxa stay in the CLR but are not tested or shown

## ---- 2. The samples of the models and the GAM of every family ----------------------------------------------------------------------------------
strat_tab <- strategy_of(tab); cl_all <- cluster_ids(tab); cap_pick <- function(ix) unlist(lapply(split(ix, cl_all[ix]), function(i) if (length(i) > CFG$max_per_cluster) sample(i, CFG$max_per_cluster) else i), use.names = FALSE)
fit_ix <- c(cap_pick(alp_ix), cap_pick(low_ix), if (has_peri) cap_pick(peri_ix)); pos <- match(fit_ix, sel_ix)
us <- tab$unmapped_raw_counts[fit_ix] / tab$total_raw_counts[fit_ix]; us[!is.finite(us)] <- median(us[is.finite(us)]); us <- pmin(pmax(us, 0), 1)
dat <- data.frame(group = droplevels(factor(ifelse(is_alp[fit_ix], "Alpine", ifelse(is_peri[fit_ix], "Perialpine", "Lowland")), levels = c("Lowland", "Perialpine", "Alpine"))), log10_reads = log10(tab$alpha_total_n_reads[fit_ix]), unmapped_share = us,
                  lat = tab$Latitude[fit_ix], lon = tab$Longitude[fit_ix], cluster = factor(cl_all[fit_ix]), strategy = droplevels(strat_tab[fit_ix]))
strategy_table(dat$group, dat$strategy, "samples of the models")
da_samples <- data.frame(group = c("Alpine", "Lowland", "Perialpine"), samples = as.integer(table(dat$group)[c("Alpine", "Lowland", "Perialpine")]), clusters = as.integer(tapply(as.character(dat$cluster), dat$group, function(z) length(unique(z)))[c("Alpine", "Lowland", "Perialpine")]))
da_samples$samples[is.na(da_samples$samples)] <- 0
write.csv(da_samples, out_t("da_samples.csv"), row.names = FALSE)
message(sprintf("Models: %d alpine samples (%d clusters), %d lowland samples (%d clusters) and %d perialpine samples (%s clusters), at most %d per cluster", da_samples$samples[1], da_samples$clusters[1], da_samples$samples[2], da_samples$clusters[2], da_samples$samples[3], da_samples$clusters[3], CFG$max_per_cluster))
k_sp <- max(5, min(CFG$k_space, nrow(unique(dat[, c("lat", "lon")])) - 2))
terms <- c("group", if (nlevels(dat$strategy) > 1) "strategy", "s(log10_reads, k = 4)", if (sd(dat$unmapped_share) > 1e-6) "s(unmapped_share, k = 4)", sprintf("s(lat, lon, bs = \"sos\", k = %d)", k_sp), if (nlevels(dat$cluster) > 1) "s(cluster, bs = \"re\")")
form <- as.formula(paste("y ~", paste(terms, collapse = " + "))); message("Model: ", deparse(form, width.cutoff = 200))
fit_one <- function(f) {
  d <- dat; d$y <- clr[f, pos]
  m <- tryCatch(mgcv::bam(form, data = d, method = "fREML", discrete = TRUE, nthreads = 1), error = function(e) NULL)
  if (is.null(m)) return(NULL); pt <- summary(m)$p.table; if (!"groupAlpine" %in% rownames(pt)) return(NULL)
  hp <- "groupPerialpine" %in% rownames(pt)
  data.frame(family = f, lfc = pt["groupAlpine", 1], se = pt["groupAlpine", 2], p = pt["groupAlpine", 4],
             lfc_peri = if (hp) pt["groupPerialpine", 1] else NA_real_, se_peri = if (hp) pt["groupPerialpine", 2] else NA_real_, p_peri = if (hp) pt["groupPerialpine", 4] else NA_real_, stringsAsFactors = FALSE)
}
todo <- rownames(clr)[disp]; message(sprintf("Fitting %d GAMs (%d cores) ...", length(todo), CFG$n_cores)); t0 <- Sys.time()
res <- bind_rows(parallel::mclapply(todo, fit_one, mc.cores = CFG$n_cores))
message(sprintf("  done in %.1f min; %d of %d fits succeeded", as.numeric(difftime(Sys.time(), t0, units = "mins")), nrow(res), length(todo)))
res$lo <- res$lfc - 1.96 * res$se; res$hi <- res$lfc + 1.96 * res$se; res$fdr <- p.adjust(res$p, "BH"); res$fdr_peri <- p.adjust(res$p_peri, "BH")

## ---- 3. The taxonomy of the families and the tables ---------------------------------------------------------------------------------------------
rk_names <- c("domain", "phylum", "class", "order", "family"); rkc <- paste0("r_", rk_names)                       # (r_ columns: "family" is also the name of the label column)
fam <- data.frame(family = rownames(clr), prevalence_alpine = as.numeric(prev_alp[keep]), prevalence_lowland = as.numeric(prev_low[keep]), stringsAsFactors = FALSE)
R5 <- ag$R[match(fam$family, ag$lab), seq_len(5), drop = FALSE]; R5[is.na(R5)] <- ""
for (k in 1:5) fam[[rkc[k]]] <- R5[, k]
fam$name <- ifelse(nzchar(R5[, 5]), R5[, 5], sub(".*;", "", fam$family))
if (otu_mode) { R6 <- ag$R[match(fam$family, ag$lab), , drop = FALSE]; low <- apply(R6, 1, function(z) { z <- z[!is.na(z)]; if (length(z)) z[length(z)] else "(no taxonomy)" })
  fam$name <- paste(low, fam$family) }                                                                   # genus (or the lowest known rank) + the OTU id
fam <- inner_join(fam, res, by = "family"); fam <- fam[order(fam$r_domain, fam$r_phylum, fam$r_class, fam$r_order, fam$name), ]
fam$sig <- fam$fdr < CFG$fdr
X_fig <- if (is.null(CFG$fig_max_families) || !is.finite(CFG$fig_max_families)) nrow(fam) else CFG$fig_max_families
if (nrow(fam) > X_fig) {
  by_prev <- order(-fam$prevalence_alpine, -abs(fam$lfc)); by_eff <- order(-fam$sig, -abs(fam$lfc))                    # the significant families first, by |fold change|
  idx <- switch(CFG$fig_select, prevalence = by_prev[seq_len(X_fig)], effect = by_eff[seq_len(X_fig)], both = head(unique(c(rbind(by_prev[seq_len(ceiling(X_fig / 2))], by_eff[seq_len(ceiling(X_fig / 2))]), by_eff, by_prev)), X_fig), stop("fig_select must be prevalence, effect or both"))
  fam$shown_in_figure <- seq_len(nrow(fam)) %in% idx
} else fam$shown_in_figure <- TRUE
if (otu_mode) fam$shown_in_figure <- FALSE                                                               # OTUs: the main figure is the summary by family (section 4c); every OTU is in the supplementary pages
if (!otu_mode) message(sprintf("Figure: %d of the %d tested %s are shown (%s)", sum(fam$shown_in_figure), nrow(fam), UNIT_PL, if (all(fam$shown_in_figure)) "all" else switch(CFG$fig_select, prevalence = "the most prevalent in the alpine samples", effect = "the largest fold changes, the significant first", both = "half the most prevalent in the alpine samples, half the largest fold changes")))
write.csv(setNames(fam[, c("family", rkc[seq_len(4 + otu_mode)], "name", "prevalence_alpine", "prevalence_lowland", "lfc", "se", "lo", "hi", "p", "fdr", "lfc_peri", "se_peri", "p_peri", "fdr_peri", "shown_in_figure")], c(if (otu_mode) "otu" else "taxon", rk_names[seq_len(4 + otu_mode)], if (otu_mode) "name" else "family", "prevalence_alpine", "prevalence_lowland", "log2_fold_change_alpine_minus_lowland", "se", "ci_lo", "ci_hi", "p", "fdr", "shown_in_figure")), out_t("family_differential_abundance.csv"), row.names = FALSE)
write.csv(data.frame(family = rownames(Cfam), prevalence_alpine = as.numeric(prev_alp), prevalence_lowland = as.numeric(prev_low)), out_t("family_prevalence.csv"), row.names = FALSE)
up <- fam[fam$sig & fam$lfc > 0, ]; dn <- fam[fam$sig & fam$lfc < 0, ]
message(sprintf("%d %s tested; FDR < %.2f: %d enriched in the alpine soils, %d enriched in the lowland soils", nrow(fam), UNIT_PL, CFG$fdr, nrow(up), nrow(dn)))
if (has_peri) message(sprintf("  perialpine vs lowland: %d enriched in the perialpine soils, %d in the lowland soils; correlation of the two fold changes over the %s: %.2f", sum(fam$fdr_peri < CFG$fdr & fam$lfc_peri > 0, na.rm = TRUE),
                              sum(fam$fdr_peri < CFG$fdr & fam$lfc_peri < 0, na.rm = TRUE), UNIT_PL, cor(fam$lfc, fam$lfc_peri, use = "complete.obs")))
top5 <- function(d, dec) paste(sprintf("%s %+.2f", head(d$name[order(if (dec) -d$lfc else d$lfc)], 5), head(sort(d$lfc, decreasing = dec), 5)), collapse = ", ")
if (nrow(up)) message("  most alpine: ", top5(up, TRUE)); if (nrow(dn)) message("  most lowland: ", top5(dn, FALSE))

## ---- 3b. The link with the envfit results of script 4 -------------------------------------------------------------------------------------------
cor_long <- NULL; vars_c <- NULL
if (!is.null(CFG$envfit_file) && file.exists(CFG$envfit_file)) {
  efs <- read.csv(CFG$envfit_file, stringsAsFactors = FALSE); efs <- efs[efs$group == CFG$c_group, ]; efs <- head(efs[order(-efs$r2m), ], CFG$c_n_vars)
  get_var <- function(v) if (v %in% names(env)) suppressWarnings(as.numeric(env[[v]])) else if (v == "Latitude") tab$Latitude else if (v == "Longitude") tab$Longitude else if (v == "log10_reads") log10(tab$alpha_total_n_reads) else
    if (v == "unmapped_share") tab$unmapped_raw_counts / tab$total_raw_counts else NULL
  efs <- efs[vapply(efs$variable, function(v) !is.null(get_var(v)), TRUE), ]
  if (nrow(efs) >= 2) {
    cl_a <- cl_all[alp_ix]; ucl <- sort(unique(cl_a)); n_cl <- as.numeric(table(factor(cl_a, levels = ucl)))
    cm <- t(rowsum(t(clr[fam$family, is_a, drop = FALSE]), cl_a)) / rep(n_cl, each = nrow(fam))
    strat_cl <- factor(tapply(as.character(strat_tab[alp_ix]), factor(cl_a, levels = ucl), function(z) names(sort(table(z), decreasing = TRUE))[1]))   # the majority strategy of every cluster
    pcor_sp <- function(M, v, Z) { Rk <- t(apply(M, 1, rank)); rv <- rank(v)                                          # Spearman = Pearson of the ranks; partial: the ranks residualised on the strategy
      if (!is.null(Z)) { Q <- qr(Z); Rk <- t(qr.resid(Q, t(Rk))); rv <- qr.resid(Q, rv) }; suppressWarnings(as.numeric(cor(t(Rk), rv))) }                      # families x alpine clusters: the mean CLR of the cluster
    cor_long <- bind_rows(lapply(seq_len(nrow(efs)), function(i) {
      v <- efs$variable[i]; vm <- as.numeric(tapply(get_var(v)[alp_ix], factor(cl_a, levels = ucl), function(z) if (any(is.finite(z))) mean(z[is.finite(z)]) else NA_real_)); ok <- is.finite(vm)
      sc <- droplevels(strat_cl[ok]); Z <- if (nlevels(sc) > 1 && min(table(sc)) >= 3) model.matrix(~ sc) else NULL; q <- if (is.null(Z)) 0 else ncol(Z) - 1
      rho <- pcor_sp(cm[, ok, drop = FALSE], vm[ok], Z); nn <- sum(ok); dfp <- nn - 2 - q; tt <- rho * sqrt(dfp / pmax(1 - rho^2, 1e-12)); p <- 2 * pt(-abs(tt), dfp)
      data.frame(family = fam$family, variable = v, envfit_r2 = efs$r2m[i], rho = rho, p = p, fdr = p.adjust(p, "BH"), n_clusters = nn, strategy_partialled = !is.null(Z), stringsAsFactors = FALSE) }))
    vars_c <- efs$variable; write.csv(cor_long, out_t("family_envfit_correlation.csv"), row.names = FALSE)
    message(sprintf("Panel C: %scorrelation of the %s with the %d variables of the highest envfit r2 (%s): %s; %d correlations with FDR < %.2f", if (any(cor_long$strategy_partialled)) "partial (strategy partialled out) " else "", UNIT_PL, length(vars_c), CFG$c_group, paste(sprintf("%s (r2 %.2f)", efs$variable, efs$r2m), collapse = ", "), sum(cor_long$fdr < CFG$fdr, na.rm = TRUE), CFG$fdr))
  }
} else message("No envfit file (", CFG$envfit_file, "): panel C is left out")

## ---- 4. Figures: the tree, the prevalence, the fold change and the link with envfit -----------------------------------------------------------------
# draw_fig() draws the four panels for a set of families (taxonomic order): the main figure (at most fig_max_families) and the supplementary pages (all the families), with the same palette and
# the same axis ranges, so that the pages can be compared.
fam_all <- fam; n_tested <- nrow(fam_all)
phy_all <- unique(ifelse(nzchar(fam_all$r_phylum), fam_all$r_phylum, "(no phylum)")); pal <- setNames(grDevices::hcl.colors(max(3, length(phy_all)), "Dark 3")[seq_along(phy_all)], phy_all)
xlim_B <- range(c(fam_all$lo, fam_all$hi), na.rm = TRUE)                                                   # the same fold-change axis on every page
draw_fig <- function(fam, file, cap_head, cap_sel, rds = NULL) {
  n <- nrow(fam); fam$y <- n:1; NI <- 4 + otu_mode                                                     # internal levels of the tree: domain..order (family tips) or domain..family (OTU tips)
  for (k in 1:NI) { pk <- fam[[rkc[k]]]; fam[[paste0("p", k)]] <- ifelse(nzchar(pk), pk, paste0("(no ", rk_names[k], ")")) }
  for (k in 1:NI) fam[[paste0("k", k)]] <- do.call(paste, c(lapply(1:k, function(j) fam[[paste0("p", j)]]), sep = "|"))
  fam$phy <- fam$p2
  vseg <- list(); hseg <- list(); child <- data.frame(key = fam$family, y = fam$y, parent = fam[[paste0("k", NI)]], phy = fam$phy, stringsAsFactors = FALSE)
  for (d in NI:1) {
    nd <- child %>% group_by(parent) %>% summarise(ymin = min(y), ymax = max(y), yn = mean(y), phy = first(phy), .groups = "drop")
    vseg[[d]] <- data.frame(x = d, ymin = nd$ymin, ymax = nd$ymax, phy = nd$phy); hseg[[d]] <- data.frame(x = d, xend = d + 1, y = child$y, phy = child$phy)
    if (d > 1) { child <- data.frame(key = nd$parent, y = nd$yn, parent = fam[[paste0("k", d - 1)]][match(nd$parent, fam[[paste0("k", d)]])], phy = nd$phy, stringsAsFactors = FALSE) } else root <- nd
  }
  vseg <- bind_rows(vseg); hseg <- bind_rows(hseg); stub <- data.frame(x = 0.4, xend = 1, y = root$yn, phy = root$phy)
  blocks <- fam %>% group_by(phy) %>% summarise(ymin = min(y) - 0.5, ymax = max(y) + 0.5, tips = n(), .groups = "drop") %>% arrange(desc(ymax)); blocks$band <- rep(c(TRUE, FALSE), length.out = nrow(blocks))
  band_layer <- geom_rect(data = blocks[blocks$band, ], aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "grey94")
  top_pad <- if (!is.null(cor_long)) 8 else 0                                                              # rows of free space at the top of every panel (the headers of panel C)
  ylim_ <- scale_y_continuous(limits = c(0.5, n + top_pad + 0.5), expand = c(0, 0)); no_y <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank())
  pm <- theme(plot.margin = margin(6, 4, 6, 4), panel.grid.minor = element_blank())
  pT <- ggplot() + band_layer +
    geom_segment(data = vseg, aes(x = x, xend = x, y = ymin, yend = ymax, colour = phy), linewidth = 0.35) + geom_segment(data = hseg, aes(x = x, xend = xend, y = y, yend = y, colour = phy), linewidth = 0.35) +
    geom_segment(data = stub, aes(x = x, xend = xend, y = y, yend = y), colour = "grey40", linewidth = 0.35) +
    geom_point(data = fam, aes(NI + 1, y, colour = phy), size = 1.1) + geom_text(data = fam, aes(NI + 1.2, y, label = name), hjust = 0, size = 2.2) +
    geom_rect(data = blocks, aes(xmin = -0.95, xmax = -0.2, ymin = ymin + 0.1, ymax = ymax - 0.1, fill = phy), inherit.aes = FALSE) +
    geom_text(data = blocks[blocks$tips >= CFG$min_tips_label, ], aes(-0.575, (ymin + ymax) / 2, label = phy), angle = 90, size = 2.6, colour = "white", fontface = "bold") +
    scale_colour_manual(values = pal, guide = "none") + scale_fill_manual(values = pal, guide = "none") + scale_x_continuous(limits = c(-0.95, NI + 5), expand = c(0, 0), breaks = 0, labels = "0") + ylim_ +
    labs(x = " ", y = NULL) + theme_fig + pm + no_y + theme(plot.margin = margin(6, 4, 6, 24), axis.text.x = element_text(colour = "white"), axis.ticks.x = element_line(colour = "white"), axis.title.x = element_text(colour = "white"), panel.grid.major.x = element_blank(), panel.border = element_blank())
  pP <- ggplot(fam) + band_layer + geom_col(aes(prevalence_alpine, y), orientation = "y", width = 0.7, fill = CFG$cols[["Alpine"]]) + geom_point(aes(prevalence_lowland, y), colour = "grey35", size = 0.9, shape = 18) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0), labels = scales::percent, breaks = c(0, 0.5, 1)) + ylim_ + labs(x = "Prevalence in alpine samples (bars);\nlowland (diamonds)", y = NULL) + theme_fig + pm + no_y
  fam$dir <- ifelse(!fam$sig, "ns", ifelse(fam$lfc > 0, "Alpine", "Lowland"))
  pB <- ggplot(fam) + band_layer + geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed", linewidth = 0.4) +
    geom_linerange(aes(xmin = lo, xmax = hi, y = y, colour = dir), linewidth = 0.4) + geom_point(aes(lfc, y, colour = dir, shape = sig), size = 1.5, stroke = 0.7) +
    scale_colour_manual(values = c(CFG$cols[c("Alpine", "Lowland")], ns = CFG$cols[["ns"]]), guide = "none") + scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") + scale_x_continuous(limits = xlim_B, expand = expansion(mult = 0.04)) + ylim_ +
    labs(x = "log2 fold change in CLR abundance\n(alpine - lowland; > 0: more abundant in alpine soils)", y = NULL) + theme_fig + pm + no_y + theme(plot.margin = margin(6, 4, 6, 24))
  pC <- NULL
  if (!is.null(cor_long)) {
    cd <- inner_join(cor_long, fam[, c("family", "y")], by = "family"); cd$x <- match(cd$variable, vars_c); hd <- unique(cd[, c("variable", "envfit_r2", "x")])
    pC <- ggplot(cd) + geom_tile(aes(x, y, fill = rho), width = 0.94, height = 1) + geom_point(data = cd[cd$fdr < CFG$fdr, ], aes(x, y), size = 0.55, colour = "grey10") +
      geom_text(data = hd, aes(x, n + 1.1, label = sprintf("%.2f", envfit_r2)), size = 2.4, fontface = "bold") + geom_text(data = hd, aes(x, n + 2.3, label = variable), angle = 90, hjust = 0, size = 2.5) +
      scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-0.6, 0.6), oob = scales::squish, name = "rho", guide = guide_colourbar(barheight = 4, barwidth = 0.5)) +
      scale_x_continuous(limits = c(0.4, length(vars_c) + 0.6), expand = c(0, 0), breaks = NULL) + ylim_ + labs(x = if (any(cor_long$strategy_partialled)) "Partial Spearman correlation with the envfit variables\n(strategy partialled out; numbers on top: envfit r2; dots: FDR < 0.05)" else "Spearman correlation with the envfit variables\n(numbers on top: envfit r2; dots: FDR < 0.05)", y = NULL) + theme_fig + pm + no_y + theme(plot.margin = margin(6, 4, 6, 24), legend.position = "right", panel.grid.major.x = element_blank())
  }
  hdr <- function(txt) if (top_pad > 0) annotate("text", x = -Inf, y = n + top_pad - 0.3, label = txt, hjust = -0.04, vjust = 1, size = 3, fontface = "bold") else NULL
  pT <- pT + hdr(if (otu_mode) paste0("Taxonomy (domain to family; tips: ", UNIT_PL, ")") else "Taxonomy (domain to family)"); pP <- pP + hdr("Prevalence"); pB <- pB + hdr("Differential abundance"); if (!is.null(pC)) pC <- pC + hdr("Link with envfit")
  cap <- paste(cap_head, "Taxonomy and differential abundance of the", if (otu_mode) UNIT_PL else paste(CFG$tax_rank, "level"), "alpine vs lowland soils. A: taxonomic tree", paste0("(domain, phylum, class, order, family", if (otu_mode) paste0(", with the ", UNIT_PL, " as tips, named by genus, or the lowest known rank, and id; lineage = the most frequent lineage of their 97% OTUs") else "", "; branches and phylum blocks coloured by phylum)"), "of", cap_sel, "present in at least", sprintf("%.0f%%", 100 * CFG$min_prev),
               "of the alpine or of the lowland samples, with the prevalence of every family in all alpine samples (bars) and in the lowland samples (diamonds); chloroplast, mitochondria and eukaryote", if (otu_mode) UNIT_PL else "OTUs", "removed.",
               "B: log2 fold change of the centred log-ratio (CLR) abundance, alpine minus lowland, with its 95% interval, from one GAM per family (mgcv::bam) with the covariates sequencing strategy (amplicon, shotgun DNA, RNA-seq, other; fixed effect), log10 sequencing depth and the share of unmapped reads (smooths), latitude and longitude (spherical spline) and a random effect of the cluster (study / place), on at most", CFG$max_per_cluster,
               "samples per cluster; blue: enriched in the alpine soils, green: in the lowland soils (filled: FDR <", paste0(CFG$fdr, "; Benjamini-Hochberg across the families), grey: not significant. CLR values are relative to the geometric mean of the community: a fold change is relative, not absolute."),
               if (!is.null(pC)) paste("C: link with the envfit results of script 4:", if (any(cor_long$strategy_partialled)) "partial Spearman correlation (the majority sequencing strategy of every cluster partialled out)" else "Spearman correlation", " between the CLR abundance of every family and each of the", length(vars_c), "variables with the highest envfit r2 (", CFG$c_group, "; numbers on top: that r2), across alpine clusters (cluster means); red: the family is more abundant where the variable is high; dots: FDR <", paste0(CFG$fdr, " per variable across the families. The envfit r2 comes from the ordination of the whole composition; the correlations show which families carry it.")) else "")
  if (otu_mode) { cap <- gsub("(domain, phylum, class, order, family", "(domain, phylum, class, order, @F@", cap, fixed = TRUE); cap <- gsub("tables/family_", "tables/@F@_", cap, fixed = TRUE)   # the words that stay
                  cap <- gsub("@F@", "family", gsub("family", UNIT_SG, gsub("families", UNIT_PL, cap, fixed = TRUE), fixed = TRUE), fixed = TRUE) }
  cl_ <- strwrap(cap, 215); np <- if (is.null(pC)) 3 else 4; w_in <- if (is.null(pC)) 15 else 18; h_in <- max(7, 0.145 * (n + top_pad) + 2.2)
  png(file.path(out_folder, file), width = w_in, height = h_in + 0.17 * length(cl_), units = "in", res = 300)
  grid.newpage(); pushViewport(viewport(layout = grid.layout(2, np, widths = unit(c(5.3, 2.0, 3.6, if (!is.null(pC)) 4.0), "null"), heights = unit.c(unit(1, "null"), unit(0.17 * length(cl_) + 0.2, "in")))))
  plots <- list(pT, pP, pB, pC); plots <- plots[!vapply(plots, is.null, TRUE)]
  gs <- tryCatch({ g <- lapply(plots, ggplotGrob); if (length(unique(vapply(g, function(z) length(z$heights), 1L))) != 1) stop("the plots have different numbers of rows")
    mh <- do.call(grid::unit.pmax, lapply(g, function(z) z$heights)); lapply(g, function(z) { z$heights <- mh; z }) }, error = function(e) { message("  (the panels could not be aligned exactly: ", conditionMessage(e), ")"); NULL })   # the same row heights: the rows of the panels line up
  for (i in seq_along(plots)) { if (!is.null(gs)) { pushViewport(viewport(layout.pos.row = 1, layout.pos.col = i)); grid.draw(gs[[i]]); popViewport() } else print(plots[[i]], vp = viewport(layout.pos.row = 1, layout.pos.col = i)) }
  tag <- function(txt, col) grid.text(txt, x = unit(0.05, "in"), y = unit(1, "npc") - unit(0.15, "in"), just = c("left", "top"), gp = gpar(fontsize = 16, fontface = "bold"), vp = viewport(layout.pos.row = 1, layout.pos.col = col))
  tag("A", 1); tag("B", 3); if (!is.null(pC)) tag("C", 4)
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1:np)); grid.text(paste(cl_, collapse = "\n"), x = 0.01, just = "left", gp = gpar(fontsize = 9)); popViewport(2); dev.off()

  if (!is.null(rds)) saveRDS(list(tree = pT, prevalence = pP, lfc = pB, envfit = pC), rds)
  invisible(NULL)
}
cap_main <- if (sum(fam_all$shown_in_figure) < n_tested) sprintf("%d of the %d %s tested (%s; all of them in tables/family_differential_abundance.csv and in the supplementary figure), the tested %s being those", sum(fam_all$shown_in_figure), n_tested, UNIT_PL,
                      switch(CFG$fig_select, prevalence = "the most prevalent in the alpine samples", effect = "the largest fold changes, the significant first", both = "half the most prevalent in the alpine samples and half the largest fold changes, the significant first"), UNIT_PL) else paste("the", UNIT_PL)
if (!otu_mode) draw_fig(fam_all[fam_all$shown_in_figure, ], "fig5_family_tree_differential_abundance.png", "Figure 5.", cap_main, rds = file.path(out_folder, "fig5_panels.rds"))
## ---- 4c. Main figure with the 90% OTUs: a summary by family (fig_rank) ---------------------------------------------------------------------------
# With thousands of OTUs, the main figure shows the fig_n_groups families (fig_rank) with the most tested OTUs (at least fig_min_otus each), in
# taxonomic order, plus a row "other families" (all the other OTUs with a family) and a row "no family assigned": every tested OTU is in one row.
# A: tree (domain to family) with the share of the reads of the analysed samples and the number of tested OTUs of every family; B: ridgelines of the
# log2 fold changes of the OTUs of every family (points: the OTUs; blue / green: FDR < fdr), with the share of the OTUs enriched in the alpine / in the
# lowland soils, and a Wilcoxon test of the OTUs of the family against all the other tested OTUs (CLR values are relative: the comparison is with the other
# OTUs, not with 0); C: the median partial Spearman correlation of the OTUs of the family with the envfit variables (dot: at least half of the OTUs
# significant in the direction of the median). The OTU-level figure (tree with all the OTUs) moves to the supplementary pages.
grp_fig <- NULL
if (otu_mode) {
  rk_i <- match(CFG$fig_rank, rk_names); if (is.na(rk_i) || rk_i < 2) stop("fig_rank must be one of ", paste(rk_names[-1], collapse = ", "))
  RANK_PL <- c(phylum = "phyla", class = "classes", order = "orders", family = "families")[[CFG$fig_rank]]
  OTHER_LAB <- paste("other", RANK_PL); NONE_LAB <- paste("no", CFG$fig_rank, "assigned")
  mass_u <- Matrix::rowSums(Cfam); fam_all$read_share <- as.numeric(mass_u[fam_all$family]) / sum(mass_u)          # share of all the reads of the analysed samples
  has <- nzchar(fam_all[[rkc[rk_i]]]); lin <- do.call(paste, c(lapply(rkc[seq_len(rk_i)], function(k) fam_all[[k]]), sep = "|"))
  n_g <- table(lin[has]); top <- head(names(sort(n_g[n_g >= CFG$fig_min_otus], decreasing = TRUE)), CFG$fig_n_groups)
  fam_all$fig_group <- ifelse(lin %in% top, lin, ifelse(has, OTHER_LAB, NONE_LAB))
  message(sprintf("Main figure: %d %s with at least %d tested OTUs (of %d %s with a tested OTU) = %.0f%% of the tested OTUs and %.1f%% of the reads; %s: %d OTUs; %s: %d OTUs",
                  length(top), RANK_PL, CFG$fig_min_otus, length(n_g), RANK_PL, 100 * mean(lin %in% top), 100 * sum(fam_all$read_share[lin %in% top]), OTHER_LAB, sum(fam_all$fig_group == OTHER_LAB), NONE_LAB, sum(fam_all$fig_group == NONE_LAB)))
  gsum <- fam_all %>% group_by(fig_group) %>% summarise(n_otu = n(), read_share = sum(read_share), median_lfc = median(lfc), share_up = mean(sig & lfc > 0), share_down = mean(sig & lfc < 0),
                                                        median_lfc_peri = median(lfc_peri, na.rm = TRUE), share_up_peri = mean(fdr_peri < CFG$fdr & lfc_peri > 0, na.rm = TRUE), share_down_peri = mean(fdr_peri < CFG$fdr & lfc_peri < 0, na.rm = TRUE), .groups = "drop")
  gsum$p <- vapply(gsum$fig_group, function(g) { i <- fam_all$fig_group == g; if (sum(i) < 3 || sum(!i) < 3) NA_real_ else suppressWarnings(wilcox.test(fam_all$lfc[i], fam_all$lfc[!i])$p.value) }, 1)
  gsum$fdr <- p.adjust(gsum$p, "BH")
  first_row <- match(gsum$fig_group, fam_all$fig_group)
  for (k in seq_len(rk_i)) gsum[[rkc[k]]] <- ifelse(gsum$fig_group %in% c(OTHER_LAB, NONE_LAB), "", fam_all[[rkc[k]]][first_row])
  gsum$label <- ifelse(gsum$fig_group %in% c(OTHER_LAB, NONE_LAB), gsum$fig_group, gsum[[rkc[rk_i]]])
  gsum$extra <- match(gsum$fig_group, c(OTHER_LAB, NONE_LAB)); gsum$extra[is.na(gsum$extra)] <- 0
  gsum <- gsum[do.call(order, c(list(gsum$extra), lapply(rkc[seq_len(rk_i)], function(k) gsum[[k]]))), ]
  write.csv(data.frame(rank = CFG$fig_rank, group = gsum$label, lineage = ifelse(gsum$extra > 0, "", gsum$fig_group), n_otus_tested = gsum$n_otu, read_share = gsum$read_share, median_log2fc = gsum$median_lfc,
                       share_otus_alpine_enriched = gsum$share_up, share_otus_lowland_enriched = gsum$share_down,
                       median_log2fc_perialpine = gsum$median_lfc_peri, share_otus_perialpine_enriched = gsum$share_up_peri, share_otus_lowland_enriched_vs_perialpine = gsum$share_down_peri, wilcoxon_p_vs_other_otus = gsum$p, fdr = gsum$fdr),
            out_t(sprintf("%s_summary_of_otus.csv", CFG$fig_rank)), row.names = FALSE)
  write.csv(data.frame(otu = fam_all$family, figure_group = ifelse(fam_all$fig_group %in% c(OTHER_LAB, NONE_LAB), fam_all$fig_group, fam_all[[rkc[rk_i]]])), out_t(sprintf("otu_%s_groups.csv", CFG$fig_rank)), row.names = FALSE)
  gsum$y <- nrow(gsum):1; n <- nrow(gsum)
  fam_all$y <- gsum$y[match(fam_all$fig_group, gsum$fig_group)]
  fam_all$dir <- ifelse(!fam_all$sig, "ns", ifelse(fam_all$lfc > 0, "Alpine", "Lowland"))
  tg <- gsum[gsum$extra == 0, ]                                                                     # the families in the tree
  gsum$phy <- ifelse(gsum$extra > 0, "(other)", ifelse(nzchar(gsum$r_phylum), gsum$r_phylum, "(no phylum)"))
  pal_g <- c(pal[intersect(names(pal), unique(gsum$phy))], `(other)` = "grey60")

  top_pad <- if (!is.null(cor_long)) 7 else 2
  ylim_ <- scale_y_continuous(limits = c(0.5, n + top_pad + 0.5), expand = c(0, 0)); no_y <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank())
  pm <- theme(plot.margin = margin(6, 4, 6, 4), panel.grid.minor = element_blank())
  bands <- data.frame(ymin = gsum$y - 0.5, ymax = gsum$y + 0.5, band = gsum$phy)                  # a grey band on every second phylum
  ph_runs <- rle(gsum$phy); band_on <- rep(rep(c(TRUE, FALSE), length.out = length(ph_runs$lengths)), ph_runs$lengths)
  band_layer <- geom_rect(data = bands[band_on, ], aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "grey94")
  sep_y <- if (any(gsum$extra > 0)) max(gsum$y[gsum$extra > 0]) + 0.5 else NULL                     # line above "other families" / "no family assigned"
  sep_layer <- if (!is.null(sep_y)) geom_hline(yintercept = sep_y, colour = "grey40", linewidth = 0.3) else NULL

  # A: CIRCULAR tree of ALL the tested OTUs: domain > phylum > class > order > family > OTU (tips), branches coloured by phylum; two rings: the log2 fold change of
  # every OTU vs lowland (inner: alpine, outer: perialpine; faded when FDR >= fdr); an outer band per phylum; the families of panel B are named around the circle
  ct <- fam_all
  for (k in 1:5) { pk <- ct[[rkc[k]]]; ct[[paste0("p", k)]] <- ifelse(nzchar(pk), pk, paste0("(no ", rk_names[k], ")")) }
  for (k in 1:5) ct[[paste0("k", k)]] <- do.call(paste, c(lapply(seq_len(k), function(j) ct[[paste0("p", j)]]), sep = "|"))
  ct <- ct[order(ct$k5, ct$name), ]; NT <- nrow(ct); ct$ty <- seq_len(NT); ct$phy <- ct$p2
  child <- data.frame(y = ct$ty, parent = ct$k5, phy = ct$phy, stringsAsFactors = FALSE); vseg <- list(); hseg <- list()
  for (d in 5:1) {
    nd <- child %>% group_by(parent) %>% summarise(ymin = min(y), ymax = max(y), yn = mean(y), phy = first(phy), .groups = "drop")
    vseg[[d]] <- data.frame(x = d, ymin = nd$ymin, ymax = nd$ymax, phy = nd$phy); hseg[[d]] <- data.frame(x = d, xend = d + 1, y = child$y, phy = child$phy)
    if (d > 1) child <- data.frame(y = nd$yn, parent = ct[[paste0("k", d - 1)]][match(nd$parent, ct[[paste0("k", d)]])], phy = nd$phy, stringsAsFactors = FALSE) else root <- nd
  }
  vseg <- bind_rows(vseg); hseg <- bind_rows(hseg)
  hseg0 <- data.frame(x = 0.3, xend = 1, y = root$yn); vseg0 <- if (nrow(root) > 1) data.frame(x = 0.3, ymin = min(root$yn), ymax = max(root$yn)) else NULL
  ph_n <- sort(table(ct$phy), decreasing = TRUE); ph_show <- names(ph_n)[seq_len(min(10, length(ph_n)))]
  pal_ct <- setNames(rep("grey60", length(ph_n)), names(ph_n)); kk <- intersect(names(pal), names(pal_ct)); pal_ct[kk] <- pal[kk]
  ph_band <- ct %>% group_by(phy) %>% summarise(ymin = min(ty) - 0.5, ymax = max(ty) + 0.5, .groups = "drop")
  lim_fc <- max(1, unname(quantile(abs(c(ct$lfc, ct$lfc_peri)), 0.98, na.rm = TRUE)))
  ring <- data.frame(y = ct$ty, a = ct$lfc, sa = ct$sig, p = ct$lfc_peri, sp = is.finite(ct$fdr_peri) & ct$fdr_peri < CFG$fdr)
  YT <- NT * 1.04                                                                       # a small gap at the top of the circle for the ring names
  lab_f <- ct[ct$fig_group %in% top, ] %>% group_by(fig_group) %>% summarise(y = mean(ty), lab = first(.data[[rkc[rk_i]]]), .groups = "drop")
  lab_f$ang <- 90 - 360 * (lab_f$y - 0.5) / YT; lab_f$hj <- ifelse(lab_f$ang < -90, 1, 0); lab_f$ang <- ifelse(lab_f$ang < -90, lab_f$ang + 180, lab_f$ang)
  r_a <- 6.5; r_p <- 7.1; r_b <- 7.55; r_l <- 7.9; r_ph <- 10.6
  # the names of the larger phyla around the circle (outside the family names), tangential, in the phylum colour: no phylum legend
  ph_lab <- ph_band %>% mutate(y = (ymin + ymax) / 2, n = ymax - ymin) %>% filter(n >= NT / 40)
  ph_lab$ang <- -360 * (ph_lab$y - 0.5) / YT; ph_lab$ang <- ifelse(ph_lab$ang < -90 & ph_lab$ang > -270, ph_lab$ang + 180, ph_lab$ang)
  pT <- ggplot() +
    geom_segment(data = vseg, aes(x = x, xend = x, y = ymin, yend = ymax, colour = phy), linewidth = 0.25) +
    geom_segment(data = hseg, aes(x = x, xend = xend, y = y, yend = y, colour = phy), linewidth = ifelse(hseg$x == 5, 0.08, 0.25)) +
    geom_segment(data = hseg0, aes(x = x, xend = xend, y = y, yend = y), colour = "grey40", linewidth = 0.3) +
    (if (!is.null(vseg0)) geom_segment(data = vseg0, aes(x = x, xend = x, y = ymin, yend = ymax), colour = "grey40", linewidth = 0.3) else NULL) +
    geom_tile(data = ring, aes(x = r_a, y = y, fill = a, alpha = sa), width = 0.5, height = 1) +
    (if (has_peri) geom_tile(data = ring[is.finite(ring$p), ], aes(x = r_p, y = y, fill = p, alpha = sp), width = 0.5, height = 1) else NULL) +
    geom_rect(data = ph_band, aes(xmin = r_b - 0.12, xmax = r_b + 0.12, ymin = ymin, ymax = ymax), fill = unname(pal_ct[ph_band$phy]), colour = NA) +
    geom_text(data = lab_f, aes(x = r_l, y = y, label = lab, angle = ang, hjust = hj), size = 2.3) +
    geom_text(data = ph_lab, aes(x = r_ph, y = y, label = phy, angle = ang), size = 2.9, fontface = "bold", colour = unname(pal_ct[ph_lab$phy])) +
    annotate("text", x = r_a, y = NT + 0.02 * NT, label = "A", size = 2.6, fontface = "bold") +
    (if (has_peri) annotate("text", x = r_p, y = NT + 0.02 * NT, label = "P", size = 2.6, fontface = "bold") else NULL) +
    scale_colour_manual(values = pal_ct, guide = "none") +
    scale_fill_gradient2(low = CFG$cols[["Lowland"]], mid = "white", high = CFG$cols[["Alpine"]], midpoint = 0, limits = c(-lim_fc, lim_fc), oob = scales::squish,
                         name = "log2 fold change vs lowland", guide = guide_colourbar(barwidth = 9, barheight = 0.6, title.position = "top", direction = "horizontal")) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none") +
    scale_y_continuous(limits = c(0.5, YT + 0.5), expand = c(0, 0)) + scale_x_continuous(limits = c(-0.6, 11.2), expand = c(0, 0)) +
    coord_polar(theta = "y", clip = "off") + theme_void(base_size = 10) +
    theme(legend.position = "bottom", legend.box = "horizontal", legend.title = element_text(size = 9), legend.text = element_text(size = 8), plot.margin = margin(18, 6, 6, 6))
  message(sprintf("Figure 5A: circular tree of the %d tested OTUs; the %d families of panel B are named", NT, nrow(lab_f)))

  gsum$lab_full <- sprintf("%s (%d)", gsum$label, gsum$n_otu)                                        # the row names of B: the family and its number of tested OTUs
  # B: ridgelines of the log2 fold changes of the OTUs
  xr <- range(fam_all$lfc, na.rm = TRUE); xw <- diff(xr); bw <- stats::bw.nrd0(fam_all$lfc)
  ridge <- bind_rows(lapply(seq_len(n), function(i) { v <- fam_all$lfc[fam_all$fig_group == gsum$fig_group[i]]
    d <- stats::density(v, bw = bw, from = xr[1], to = xr[2], n = 256); h <- 0.88 * d$y / max(d$y)
    data.frame(y0 = gsum$y[i] - 0.42, x = d$x, top = gsum$y[i] - 0.42 + h, phy = gsum$phy[i]) }))
  ridge_p <- if (has_peri) bind_rows(lapply(seq_len(n), function(i) { v <- fam_all$lfc_peri[fam_all$fig_group == gsum$fig_group[i]]; v <- v[is.finite(v)]; if (length(v) < 2) return(NULL)
    d <- stats::density(v, bw = bw, from = xr[1], to = xr[2], n = 256); data.frame(y0 = gsum$y[i] - 0.42, x = d$x, top = gsum$y[i] - 0.42 + 0.88 * d$y / max(d$y)) })) else NULL   # perialpine vs lowland, outline only
  set.seed(5); fam_all$yj <- fam_all$y - 0.42 + runif(nrow(fam_all), 0.03, 0.22)
  lab_x <- xr[2] + 0.04 * xw
  gsum$txt_up <- sprintf("%.0f%%", 100 * gsum$share_up); gsum$txt_dn <- sprintf("%.0f%%", 100 * gsum$share_down)
  gsum$star <- ifelse(is.finite(gsum$fdr) & gsum$fdr < CFG$fdr, ifelse(gsum$median_lfc > median(fam_all$lfc), "+", "-"), "")
  pB <- ggplot() + band_layer + sep_layer +
    geom_ribbon(data = ridge, aes(x = x, ymin = y0, ymax = top, group = y0, fill = phy), alpha = 0.45, colour = "grey25", linewidth = 0.25) +
    geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed", linewidth = 0.4) +
    geom_vline(xintercept = median(fam_all$lfc), colour = "grey30", linetype = "dotted", linewidth = 0.4) +
    geom_point(data = fam_all[fam_all$dir == "ns", ], aes(lfc, yj), colour = CFG$cols[["ns"]], size = 0.35, alpha = 0.5) +
    geom_point(data = fam_all[fam_all$dir != "ns", ], aes(lfc, yj, colour = dir), size = 0.45, alpha = 0.8) +
    (if (!is.null(ridge_p) && nrow(ridge_p)) geom_line(data = ridge_p, aes(x = x, y = top, group = y0), colour = CFG$cols[["Perialpine"]], linewidth = 0.45, linetype = "22") else NULL) +
    (if (has_peri) geom_segment(data = gsum[is.finite(gsum$median_lfc_peri), ], aes(x = median_lfc_peri, xend = median_lfc_peri, y = y - 0.42, yend = y + 0.30), colour = CFG$cols[["Perialpine"]], linewidth = 0.6) else NULL) +
    geom_segment(data = gsum, aes(x = median_lfc, xend = median_lfc, y = y - 0.42, yend = y + 0.46), colour = "black", linewidth = 0.6) +
    geom_text(data = gsum, aes(lab_x, y, label = txt_up), colour = CFG$cols[["Alpine"]], hjust = 0, size = 2.7, fontface = "bold") +
    geom_text(data = gsum, aes(lab_x + 0.11 * xw, y, label = txt_dn), colour = CFG$cols[["Lowland"]], hjust = 0, size = 2.7, fontface = "bold") +
    geom_text(data = gsum, aes(lab_x + 0.22 * xw, y, label = star), hjust = 0, size = 3.4, fontface = "bold") +
    annotate("text", x = lab_x, y = n + 1.0, label = "alpine", colour = CFG$cols[["Alpine"]], hjust = 0, size = 2.6, fontface = "bold") +
    annotate("text", x = lab_x + 0.11 * xw, y = n + 1.0, label = "lowland", colour = CFG$cols[["Lowland"]], hjust = 0, size = 2.6, fontface = "bold") +
    scale_fill_manual(values = pal_g, guide = "none") + scale_colour_manual(values = CFG$cols[c("Alpine", "Lowland")], guide = "none") +
    scale_x_continuous(limits = c(xr[1], xr[2] + 0.3 * xw), expand = c(0.01, 0), breaks = scales::breaks_pretty(5)) +
    scale_y_continuous(limits = c(0.5, n + top_pad + 0.5), expand = c(0, 0), breaks = gsum$y, labels = gsum$lab_full) +
    labs(x = if (has_peri) "log2 fold change in CLR abundance of the OTUs\nalpine - lowland: filled, black bar = median; perialpine - lowland: teal\n(dashed: 0; dotted: median of all OTUs)" else "log2 fold change in CLR abundance of the OTUs\n(alpine - lowland; black bar: median; dashed: 0; dotted: median of all OTUs)", y = NULL) + theme_fig + pm + theme(plot.margin = margin(6, 4, 6, 8), axis.text.y = element_text(size = 8.5), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank())

  # C: median partial correlation of the OTUs of every family with the envfit variables
  pC <- NULL
  if (!is.null(cor_long)) {
    cg <- cor_long %>% mutate(fig_group = fam_all$fig_group[match(family, fam_all$family)]) %>% filter(!is.na(fig_group)) %>%
      group_by(fig_group, variable, envfit_r2) %>% summarise(med = median(rho, na.rm = TRUE), share_same = mean(fdr < CFG$fdr & sign(rho) == sign(median(rho, na.rm = TRUE)), na.rm = TRUE), .groups = "drop")
    cg$y <- gsum$y[match(cg$fig_group, gsum$fig_group)]; cg$x <- match(cg$variable, vars_c); hd <- unique(cg[, c("variable", "envfit_r2", "x")])
    write.csv(data.frame(group = gsum$label[match(cg$fig_group, gsum$fig_group)], variable = cg$variable, envfit_r2 = cg$envfit_r2, median_rho_of_otus = cg$med, share_otus_significant_same_sign = cg$share_same),
              out_t(sprintf("%s_envfit_correlation_median.csv", CFG$fig_rank)), row.names = FALSE)
    lim_c <- max(0.2, min(0.6, max(abs(cg$med), na.rm = TRUE)))
    pC <- ggplot(cg) + geom_tile(aes(x, y, fill = med), width = 0.94, height = 0.94) + geom_point(data = cg[cg$share_same >= 0.5, ], aes(x, y), size = 0.8, colour = "grey10") + sep_layer +
      geom_text(data = hd, aes(x, n + 1.0, label = sprintf("%.2f", envfit_r2)), size = 2.4, fontface = "bold") + geom_text(data = hd, aes(x, n + 1.9, label = variable), angle = 90, hjust = 0, size = 2.5) +
      scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-lim_c, lim_c), oob = scales::squish, name = "median\nrho", guide = guide_colourbar(barheight = 4, barwidth = 0.5)) +
      scale_x_continuous(limits = c(0.4, length(vars_c) + 0.6), expand = c(0, 0), breaks = NULL) + ylim_ +
      labs(x = paste0("Median ", if (any(cor_long$strategy_partialled)) "partial " else "", "Spearman correlation of the OTUs\nwith the envfit variables (top: envfit r2;\ndot: at least half of the OTUs significant, same sign)"), y = NULL) +
      theme_fig + pm + no_y + theme(plot.margin = margin(6, 4, 6, 24), legend.position = "right", panel.grid.major.x = element_blank())
  }
  hdr <- function(txt) annotate("text", x = -Inf, y = n + top_pad - 0.2, label = txt, hjust = -0.04, vjust = 1, size = 3.1, fontface = "bold")
  pT <- pT + labs(title = sprintf("Taxonomy of the %d tested OTUs (domain to OTU)", NT)) + theme(plot.title = element_text(face = "bold", size = 10.5, hjust = 0.5)); pB <- pB + hdr("Differential abundance of the OTUs"); if (!is.null(pC)) pC <- pC + hdr("Link with envfit")
  cap <- paste("Figure 5. Taxonomy and differential abundance of the", UNIT_PL, "alpine vs lowland soils, summarised by", paste0(CFG$fig_rank, "."),
    sprintf("%d %s were tested (present in at least %.0f%% of the alpine or of the lowland samples; chloroplast, mitochondria and eukaryote OTUs removed); the figure shows the %d %s with the most tested OTUs (at least %d each; %.0f%% of the tested OTUs), the other OTUs with a %s and the OTUs without one (all the OTUs: supplementary figure and tables/family_differential_abundance.csv).",
            nrow(fam_all), UNIT_PL, 100 * CFG$min_prev, length(top), RANK_PL, CFG$fig_min_otus, 100 * mean(fam_all$fig_group %in% top), CFG$fig_rank),
    sprintf("The lineage of a %s is the most frequent lineage of its 97%% OTUs.", UNIT_SG),
    sprintf("A: circular taxonomic tree of all the %d tested OTUs (domain, phylum, class, order, %s, OTU; branches and outer band coloured by phylum, the larger phyla named around the circle, the %d largest in colour, the others grey); rings: the log2 fold change of every OTU vs lowland from the GAMs of B (A = alpine, inner ring%s; faded: FDR >= %s); around the circle: the %s of B.", NT, CFG$fig_rank, length(ph_show), if (has_peri) "; P = perialpine, outer ring" else "", CFG$fdr, RANK_PL),
    sprintf("B, C: rows = the %s with the most tested OTUs (their number in brackets), other %s and OTUs without one.", RANK_PL, RANK_PL),
    "B: distribution (ridgeline) of the log2 fold changes of the centred log-ratio (CLR) abundance of the OTUs, alpine minus lowland, each from one GAM per OTU (mgcv::bam) with the sequencing strategy (fixed effect), log10 sequencing depth and the share of unmapped reads (smooths), latitude and longitude (spherical spline) and a random effect of the cluster (study / place), on at most",
    CFG$max_per_cluster, sprintf("samples per cluster; points: the OTUs (blue: enriched in the alpine soils, green: in the lowland soils, FDR < %s, Benjamini-Hochberg across the OTUs; grey: not significant); numbers: the share of the OTUs of the %s enriched in the alpine / in the lowland soils; + / -: the fold changes of the %s are higher / lower than those of all the other tested OTUs (Wilcoxon test, FDR < %s across the rows). CLR values are relative to the geometric mean of the community: a fold change is relative, not absolute, hence the comparison with the other OTUs.", CFG$fdr, CFG$fig_rank, CFG$fig_rank, CFG$fdr),
    if (has_peri) "Teal: the distribution (dashed outline) and the median (bar) of the fold changes perialpine (non-alpine samples within 20 km of an alpine area) vs lowland, from the same GAMs (perialpine as a third group)." else "",
    if (!is.null(pC)) paste("C: link with the envfit results of script 4: median over the OTUs of the", CFG$fig_rank, "of their", if (any(cor_long$strategy_partialled)) "partial Spearman correlation (the majority sequencing strategy of every cluster partialled out)" else "Spearman correlation",
                            "with each of the", length(vars_c), "variables with the highest envfit r2 (", CFG$c_group, "; numbers on top: that r2), across alpine clusters (cluster means); red: the OTUs are more abundant where the variable is high; dot: at least half of the OTUs are significant (FDR <", paste0(CFG$fdr, ") with the sign of the median.")) else "")
  cl_ <- strwrap(cap, 250); nr <- if (is.null(pC)) 1 else 2; h_in <- max(10, 0.3 * (n + top_pad) + 1.6)        # nr: the panels right of the circle (B, C)
  w_right <- c(7.2, 4.6)[seq_len(nr)]; W <- (h_in - 0.6) + sum(w_right)
  png(file.path(out_folder, "fig5_family_tree_differential_abundance.png"), width = W, height = h_in + 0.17 * length(cl_), units = "in", res = 300)
  grid.newpage(); pushViewport(viewport(layout = grid.layout(2, 1 + nr, widths = unit(c(h_in - 0.6, w_right), "in"), heights = unit.c(unit(1, "null"), unit(0.17 * length(cl_) + 0.2, "in")))))
  print(pT, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))                                   # A: the circle, square
  plots <- list(pB, pC); plots <- plots[!vapply(plots, is.null, TRUE)]
  gs <- tryCatch({ g <- lapply(plots, ggplotGrob); if (length(unique(vapply(g, function(z) length(z$heights), 1L))) != 1) stop("the plots have different numbers of rows")
    mh <- do.call(grid::unit.pmax, lapply(g, function(z) z$heights)); lapply(g, function(z) { z$heights <- mh; z }) }, error = function(e) { message("  (the panels could not be aligned exactly: ", conditionMessage(e), ")"); NULL })
  for (i in seq_along(plots)) { if (!is.null(gs)) { pushViewport(viewport(layout.pos.row = 1, layout.pos.col = i + 1)); grid.draw(gs[[i]]); popViewport() } else print(plots[[i]], vp = viewport(layout.pos.row = 1, layout.pos.col = i + 1)) }
  tag <- function(txt, col) grid.text(txt, x = unit(0.05, "in"), y = unit(1, "npc") - unit(0.15, "in"), just = c("left", "top"), gp = gpar(fontsize = 16, fontface = "bold"), vp = viewport(layout.pos.row = 1, layout.pos.col = col))
  tag("A", 1); tag("B", 2); if (!is.null(pC)) tag("C", 3)
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1:(1 + nr))); grid.text(paste(cl_, collapse = "\n"), x = 0.01, just = "left", gp = gpar(fontsize = 9)); popViewport(2); dev.off()
  saveRDS(list(tree = pT, ridges = pB, envfit = pC), file.path(out_folder, "fig5_panels.rds"))
  sig_rows <- gsum[is.finite(gsum$fdr) & gsum$fdr < CFG$fdr, ]
  message(sprintf("Figure 5: %d rows; %d with OTU fold changes different from the other OTUs (FDR < %.2f): %s", n, nrow(sig_rows), CFG$fdr,
                  paste(sprintf("%s (median %+.2f, %.0f%% alpine / %.0f%% lowland)", sig_rows$label, sig_rows$median_lfc, 100 * sig_rows$share_up, 100 * sig_rows$share_down), collapse = ", ")))

  # SUPPLEMENTARY: volcano plot of all the tested OTUs, coloured by phylum (the 8 phyla with the most OTUs)
  ph_v <- ifelse(nzchar(fam_all$r_phylum), fam_all$r_phylum, "(no phylum)"); top_ph <- names(sort(table(ph_v), decreasing = TRUE))[seq_len(min(8, length(unique(ph_v))))]
  fam_all$ph_v <- factor(ifelse(ph_v %in% top_ph, ph_v, "other phyla"), levels = c(top_ph, "other phyla"))
  pal_v <- c(setNames(grDevices::hcl.colors(max(3, length(top_ph)), "Dark 3")[seq_along(top_ph)], top_ph), `other phyla` = "grey70")
  pV <- ggplot(fam_all, aes(lfc, -log10(pmax(fdr, 1e-300)))) + geom_hline(yintercept = -log10(CFG$fdr), linetype = "dashed", colour = "grey40") + geom_vline(xintercept = 0, colour = "grey40") +
    geom_point(aes(colour = ph_v, size = read_share), alpha = 0.7) + scale_colour_manual(values = pal_v, name = "Phylum") + scale_size_area(max_size = 4, name = "Share of\nthe reads", labels = scales::percent) +
    labs(x = "log2 fold change in CLR abundance (alpine - lowland)", y = "-log10 FDR", title = sprintf("Supplementary Figure 5: all the %d tested %s", nrow(fam_all), UNIT_PL),
         subtitle = sprintf("GAM per OTU (as Figure 5B); dashed: FDR = %s; size: share of the reads of the analysed samples", CFG$fdr)) + theme_fig
  ggsave(file.path(out_folder, "figS5_volcano_otus.png"), pV, width = 9, height = 6.5, dpi = 300)
  grp_fig <- gsum
}


# SUPPLEMENTARY: all the tested families, in taxonomic order, a page of at most si_per_page families (a phylum is kept on one page when it fits)
pages <- NULL
if (isTRUE(CFG$si_all_families) && sum(fam_all$shown_in_figure) < n_tested) {
  ph <- ifelse(nzchar(fam_all$r_phylum), fam_all$r_phylum, "(no phylum)"); runs <- split(seq_len(n_tested), factor(ph, levels = unique(ph))); per <- CFG$si_per_page; pages <- list(); cur <- integer(0)
  flush <- function() { if (length(cur)) pages[[length(pages) + 1]] <<- cur; cur <<- integer(0) }
  for (idx in runs) { if (length(idx) > per) { flush(); for (ch in split(idx, ceiling(seq_along(idx) / per))) pages[[length(pages) + 1]] <- ch }
                      else if (length(cur) + length(idx) > per) { flush(); cur <- idx } else cur <- c(cur, idx) }
  flush(); K <- length(pages)
  for (k in seq_len(K)) draw_fig(fam_all[pages[[k]], ], sprintf("figS5_family_tree_differential_abundance_all_page%02d_of_%02d.png", k, K), sprintf("Supplementary Figure 5%s (page %d of %d).", if (otu_mode) " (all the OTUs)" else "", k, K),
                                 sprintf("the %s %d to %d of the %d tested (all of them, in taxonomic order; the tested %s being those", UNIT_PL, min(pages[[k]]), max(pages[[k]]), n_tested, UNIT_PL))
  fam_all$si_page <- NA_integer_; for (k in seq_len(K)) fam_all$si_page[pages[[k]]] <- k
  message(sprintf("Supplementary figure: all %d tested units on %d page(s) of at most %d", n_tested, K, per))
}
write.csv(data.frame(family = fam_all$family, name = fam_all$name, shown_in_main_figure = fam_all$shown_in_figure, supplementary_page = if (!is.null(pages)) fam_all$si_page else NA_integer_), out_t("family_figure_pages.csv"), row.names = FALSE)
message("Done. Outputs in ", out_folder)
writeLines(capture.output(sessionInfo()), file.path(out_folder, "sessionInfo.txt"))
file.create(file.path(out_folder, ".done"))   # flag file for Snakemake
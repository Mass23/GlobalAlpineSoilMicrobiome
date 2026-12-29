# =============================================================================
# Script 6 - Alpine specialist OTUs. Who are they (taxonomy), where are they (space), and how do they vary with the season and the soil depth (CLR abundance)?
#
# ALPINE SPECIALIST OTU = an OTU that occurs consistently and almost only in alpine soils, judged by OCCURRENCE across independent units (not by abundance, so that one study with many reads
#   cannot make an OTU alpine). In every random draw (one sample per unit, as many lowland as alpine units), the indicator value (Dufrene & Legendre 1997) of the alpine group is
#   IndVal = specificity x fidelity, with specificity = occ_alpine / (occ_alpine + occ_lowland) (the share of its occurrences that fall in alpine units; the groups have the same number of units) and
#   fidelity = occ_alpine (the share of the alpine units where it occurs). An OTU is an alpine indicator in a draw when specificity >= spec_min and IndVal is above chance (permutation of the group labels
#   within sequencing strategies, p <= p_cut). An ALPINE SPECIALIST is an alpine indicator in at least min_draw_frac of the draws, present in at least min_occ_alpine of the alpine units, and SPREAD over
#   at least spread_clusters alpine clusters, spread_bioprojects BioProjects and spread_ranges mountain ranges (so that a single study or place cannot make a specialist). The mirror image is
#   counted as "Lowland specialist" for contrast. NICHE BREADTH (the abundance-weighted variance of the environment of the units where the OTU lives, against a null that permutes the environment within
#   the groups) and marginality are DESCRIPTORS of the specialists (tables), not criteria: alpine conditions are a narrow corner of the global environment, so a breadth criterion is partly circular.
# FIGURE: A the taxonomic tree (domain > phylum > class > order > family) of the families with the most alpine specialist OTUs, with the number of specialist OTUs (and their share of the OTUs of the family;
#   * : the family is enriched in specialists, Fisher test, FDR); B the spatial repartition: ONE DOT PER MOUNTAIN RANGE (GMBA ranges as in script 3; continents without the GMBA file) coloured by the
#   estimated number of alpine specialist OTUs per sample, and how widespread the specialists are (the number of continents where they occur, against the other alpine OTUs); C the seasonal and the depth
#   variation of their CLR abundance (GAMs on the alpine samples: cyclic day of the year, and log soil depth), by phylum of the specialists and for all of them, and the estimated number of specialist OTUs
#   per sample of every mountain range.
# DEFINITION vs DISPLAY: the specialists are DEFINED on the draws (one sample per unit: a multi-region study contributes one sample per region); the shares of reads and the estimates of panel B / C are
#   SHOWN with all the samples (at most max_per_cluster per cluster and range in the models).
# GEOGRAPHY: every sample is placed (and assigned to its mountain range and continent) by its OWN coordinates. A cluster is a set of samples of one BioProject or within 100 m of each other and can span
#   several regions, so the mean position of a cluster is not a place and is never used. tables/alpine_cluster_spread.csv gives the spread of every cluster and
#   tables/alpine_samples_outside_ranges.csv lists the alpine samples that lie in no mountain range (to check their coordinates).
# ESTIMATE PER MOUNTAIN RANGE: the number of specialist OTUs DETECTED in a sample depends on how deeply it was sequenced and on how many reads did not map. A negative binomial GAM of the number of specialist
#   OTUs per sample (alpine samples of the ranges with at least min_range_clusters clusters, at most max_per_cluster per cluster, and lowland samples as a reference) on the mountain range, log10 sequencing
#   depth, the share of unmapped reads and a random cluster effect gives, for every range, the expected number of specialist OTUs of a typical sample at the SAME depth (the median of the alpine samples) and
#   the same share of unmapped reads (95% interval), next to the raw mean. It is a per-sample number: the total of a range grows with the number of samples.
# SOIL DEPTH: Depth_m is read as text: plain numbers, ranges ("0-10" = 5), values with units (cm, mm, m); values without a unit are metres or centimetres (depth_unit = "auto" decides from the values:
#   up to 3 = m). The axis is log10(depth in cm + 1), so that a depth of 0 is kept. The log says how many values were read and shows those that were not understood.
# CLR: the parts are the specialists of each of the n_parts richest phyla, the other specialists and all non-specialist reads; CLR = log2((count + pseudocount) / geometric mean of the parts). "All specialists" is
#   the 2-part version (specialists vs the rest, CLR = half the log2 ratio): its scale differs from the phylum parts, compare the shapes. Partial effects are centred.
# Output: fig6_alpine_specialist_otus.png and tables/range_specialist_estimates.csv, otu_niche_breadth.csv, alpine_specialist_otus.csv, family_enrichment.csv, cluster_specialist_share.csv, continent_occupancy.csv, specialist_clr_models.csv
# Input : sample_data_filtered.tsv (with the column `strategy`; Date_collected, Depth_m for panel C), results/all_sampled_data.csv, the filtered BIOM, the OTU taxonomy file (needed)
# Usage : Rscript 6_alpine_specialist_otus.R [sample_table] [all_sampled_data.csv] [filtered_biom] [out_folder]
# Needs : R packages mgcv, rbiom, Matrix, dplyr, tidyr, ggplot2, maps
# SEQUENCING STRATEGY (v2026-12-03; AMPLICON / WGS, column `strategy` of the sample table): the permutations of the niche null model (environment and alpine
#   labels) are made WITHIN strategies, so an OTU seen mostly in WGS samples is compared with the environments of WGS samples; the strategy is a fixed effect of the
#   negative binomial GAM of panel B (estimates for the most frequent strategy) and of the CLR GAMs of panel C.
# NICHE NULL (v2026-12-21): the environment is permuted WITHIN the alpine units and within the lowland units (and within sequencing strategies), so the breadth of an OTU
#   is compared with the environments of its own group: an OTU that lives only in alpine units is "narrow" only if it is narrower than random alpine units, not merely because
#   alpine environments are a narrow part of the pooled alpine + lowland space. The alpine share is still tested against permuted group labels (within strategies).
# PERIALPINE (v2026-12-21): the specialists are defined on alpine vs lowland units; perialpine samples (non-alpine, within 20 km of an alpine polygon; from the replicates)
#   are a reference in panel B (estimated specialist OTUs per sample, next to the lowland reference).
# NOT YET TESTED ON REAL DATA. Caveats: compositional data; niche breadth relative to the sampled environment; an OTU that is found in few clusters (one study) can look specialised: see the continents
# and the number of clusters; the CLR of the phylum parts depends on the parts chosen.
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
REUSE_FITS <- TRUE   # reuse the saved GMBA ranges if they match

args <- commandArgs(trailingOnly = TRUE)
data_folder     <- "/home/renku/work/epfl-altshuler/GlobalAlpineSoilMicrobiome/data"
results_default <- file.path(dirname(data_folder), "results")
sample_table  <- if (length(args) >= 1) as.character(args[1]) else file.path(data_folder, "sample_data_filtered.tsv")
env_table     <- if (length(args) >= 2) as.character(args[2]) else file.path(results_default, "all_sampled_data.csv")
filtered_biom <- if (length(args) >= 3) as.character(args[3]) else
  file.path(data_folder, "microbeatlas", "otuTable_soilCurated_OTU90_nextMAPrelease_filtered.biom")
out_folder    <- if (length(args) >= 4) as.character(args[4]) else file.path(results_default, "6_alpine_specialist_otus")
future_csv    <- if (length(args) >= 5) as.character(args[5]) else file.path(data_folder, "chelsa_future.csv")     # CHELSA 2041-2070 / 2071-2100 climatologies (download_chelsa.py)

CFG <- list(
  sample_file = sample_table, env_file = env_table, biom_file = filtered_biom,
  id_table = "Sample_acc", id_env = "site", biom_id = "Accessions",
  group_col = "perialpine_alpine", alpine_value = "Alpine", lowland_value = "Lowland", cluster_col = "cluster_id",
  rare_depth = 1000, lowland_reps = 20, n_draws = 10, nperm = 99,
  env_sets = list(
    Climate = c("^bio[0-9]{2}$", "^(fcf|fgd|scd)$", "^(clt|cmi|hurs|pet|pr|rsds|sfcWind|spei12|spi12|tas|tasmax|tasmin|vpd)$"),
    Soil    = c("_30cm_avg$"),
    Terrain = c("^elevation_m$", "^slope_deg$", "^aspect_northness$", "^aspect_eastness$", "^tpi_m$", "^roughness_m$")),
  use_technical = FALSE, max_na = 0.2, skew_log = 2, pca_var = 0.9, pcs_max = 6, k_space = 30,
  breadth_vars = character(0),
  taxonomy_file = file.path(data_folder, "microbeatlas", "taxonomy_soilCurated_OTU97_nextMAPrelease.tsv"),
  tax_rank = NULL, tax_fill = TRUE, tax_exclude = "chloroplast|mitochond|Eukaryota|Eukarya", tax_id_col = NULL, tax_lineage_col = NULL, tax_skip = 0,   # tax_rank = NULL: the OTUs themselves
  min_samples = 5, min_clusters = 5,       # an OTU must be present in at least this many samples and clusters (of the analysed ones) to be tested
  spec_min = 0.80, p_cut = 0.05,           # alpine indicator in a draw: at least this share of its occurrences in alpine units and IndVal above chance (permutation p)
  min_occ_alpine = 0.05, min_draw_frac = 0.5,   # present in this share of the alpine units; indicator in this share of the draws
  spread_clusters = 10, spread_bioprojects = 3, spread_ranges = 2,   # a specialist occurs in at least this many alpine clusters, BioProjects and mountain ranges
  z_cut = 1.64, min_effect = 0.10,         # niche breadth (descriptor only): narrow = z <= -z_cut and a breadth at least min_effect below the null mean
  min_otus_family = 3, max_families = 60, n_parts = 6, pseudocount = 0.5,
  depth_unit = "auto",                      # the unit of Depth_m values that carry none: "m", "cm" or "auto" (up to 3 = m)
  gmba_path = file.path(data_folder, "GMBA"), range_level = NA, range_max_km = 50, min_range_clusters = 3,   # the mountain ranges (as in script 3); a range needs at least this many alpine clusters
  split_units = TRUE,                      # the units of the draws: an alpine cluster is split by mountain range and a lowland cluster by 5-degree cell (FALSE: one unit per cluster)
  max_per_cluster = 10, min_n = 150, min_depth_n = 100, max_lowland_ref = 2000, n_range_labels = 6,
  cols = c(Alpine = "#2C5F9E", Lowland = "#7A9A7E"),
  # species distribution models of the specialists (panels C-E; see section 6)
  sdm = TRUE, sdm_learners = c("glm", "lasso", "gam", "rf", "gbm", "nnet"),   # stacked by a ridge regression on their out-of-fold predictions
  sdm_folds = 5, sdm_max_per_cluster = 10, sdm_min_presences = 20, sdm_min_clusters = 5, sdm_min_bioprojects = 3, sdm_max_otus = 300,   # an OTU needs this many presences in this many clusters; at most sdm_max_otus (the most frequent)
  sdm_climate = c("^bio[0-9]{2}$", "^(fcf|fgd|scd)$"),                      # the climate predictors: the annual CHELSA variables, which have future layers (not the sampling-month variables)
  sdm_var_order = c("bio01", "bio12", "scd", "fgd", "bio04", "bio15", "bio05", "bio06", "bio10", "bio11", "bio17", "bio18", "bio19", "bio14", "bio13", "bio16", "bio02", "bio03", "bio07", "bio08", "bio09", "fcf"),
  sdm_max_cor = 0.8, sdm_exclude = "^elevation",                              # left out of the SDMs: elevation stands in for climate and cannot change in the projections
                                                          # of two variables with |r| above this, the earlier in sdm_var_order (then soil, terrain) is kept
  sdm_trees = 500, sdm_perm = 2, sdm_pd_n = 300, sdm_pd_grid = 25, sdm_min_auc = 0.7, sdm_top_vars = 10, sdm_curve_vars = 4,
  sdm_show_scen = c("ssp126 2071-2100", "ssp585 2071-2100"), sdm_heat_phyla = 5, sdm_eps = 0.01, sdm_proj_show = "ssp585 2071-2100", sdm_soc = "^soc", sdm_soc_change = c(-0.2, 0.2), nthreads = 4
)
if (TEST_MODE) { out_folder <- paste0(out_folder, "_TEST"); CFG$n_draws <- 2; CFG$nperm <- 29; CFG$lowland_reps <- 2; CFG$k_space <- 15; CFG$sdm_max_otus <- 10; CFG$sdm_trees <- 150; CFG$sdm_perm <- 1 }
dir.create(file.path(out_folder, "tables"), recursive = TRUE, showWarnings = FALSE)
out_t <- function(...) file.path(out_folder, "tables", ...)
set.seed(1)

theme_s <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.tag = element_text(face = "bold", size = 14), plot.title = element_text(size = 9.5, face = "bold"))

theme_fig <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), plot.tag = element_text(face = "bold", size = 16), strip.background = element_rect(fill = "grey95"), strip.text = element_text(face = "bold"))
to_sparse <- function(m) {
  if (inherits(m, "simple_triplet_matrix")) Matrix::sparseMatrix(i = m$i, j = m$j, x = m$v, dims = c(m$nrow, m$ncol), dimnames = list(m$dimnames[[1]], m$dimnames[[2]]))
  else as(m, "dgCMatrix")
}
cluster_ids <- function(t_g) { cl <- as.character(t_g[[CFG$cluster_col]]); no <- is.na(cl) | !nzchar(cl); cl[no] <- paste0("none", which(no)); cl }
yes <- function(x) tolower(trimws(as.character(x))) %in% c("yes", "true", "1", "y")
skew <- function(x) mean(((x - mean(x)) / sd(x))^3)
clean_env <- function(M) {
  M <- as.matrix(M); M <- M[, colMeans(is.na(M)) <= CFG$max_na, drop = FALSE]
  for (j in seq_len(ncol(M))) { x <- M[, j]; x[is.na(x)] <- median(x, na.rm = TRUE); if (sd(x) > 0 && min(x) >= 0 && skew(x) > CFG$skew_log) x <- log1p(x); M[, j] <- x }
  M <- M[, apply(M, 2, sd) > 1e-8, drop = FALSE]; if (ncol(M)) scale(M) else M
}
env_pcs <- function(M, cap) {                                                                           # a set reduced to its first principal components (no use of the response)
  M <- M[, apply(M, 2, sd) > 1e-8, drop = FALSE]; if (ncol(M) == 0 || nrow(M) < 4) return(NULL)
  pc <- prcomp(M, scale. = TRUE); cum <- cumsum(pc$sdev^2) / sum(pc$sdev^2)
  k <- min(cap, max(2, which(cum >= CFG$pca_var)[1], na.rm = TRUE), ncol(pc$x)); scale(pc$x[, seq_len(k), drop = FALSE], scale = FALSE)
}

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


# Continents by boxes of latitude / longitude, evaluated in this order (a rule of thumb: check tables/umap_samples.csv and edit the boxes if
# an alpine sample is on the wrong continent; samples that fit nowhere are "Other")
continent_of <- function(lat, lon) {
  out <- rep("Other", length(lat))
  set <- function(cond, name) out[cond & out == "Other"] <<- name
  set(lat < -60, "Antarctica")
  set(lon >= -161 & lon <= -154 & lat >= 18 & lat <= 23, "Oceania")                                  # Hawaii
  set(lon >= -170 & lon <= -50 & lat >= 12, "North America")                                         # incl. Mexico, Central America north of 12 N, Greenland west of 50 W
  set(lon >= -85 & lon <= -30 & lat < 12, "South America")
  set((lon >= 110 & lat < -9) | (lon >= 140 & lat < 0), "Oceania")
  set((lon >= -20 & lon <= 34 & lat >= -36 & lat <= 37) | (lon > 34 & lon <= 52 & lat >= -36 & lat <= 12), "Africa")
  set(lat >= 35 & lon >= -25 & lon <= 45 & !(lon >= 26 & lat < 43), "Europe")                        # the Caucasus is counted to Europe, Anatolia to Asia
  set(lat > -10 & lon > 26, "Asia")                                                                  # incl. the Middle East, the Himalaya, Siberia, Japan
  out
}
# The regions of the grid: the ranges of the GMBA Mountain Inventory v2 (polygons of one hierarchical selection, in an equal-area projection) or, without the
# file, the continents
load_gmba <- function() {
  p <- CFG$gmba_path
  if (is.null(p) || !nzchar(p) || !(file.exists(p) || dir.exists(p))) { message("GMBA Mountain Inventory not found (", p, "): the ranges are the continents"); return(NULL) }
  if (!requireNamespace("sf", quietly = TRUE)) { message("the package sf is not available (conda: r-sf): the ranges are the continents"); return(NULL) }
  shp <- p
  if (dir.exists(p)) {
    f <- list.files(p, pattern = "\\.shp$", recursive = TRUE, full.names = TRUE)
    f_std <- f[grepl("standard", basename(f), ignore.case = TRUE) & !grepl("basic|broad", basename(f), ignore.case = TRUE)]
    shp <- if (length(f_std)) f_std[1] else if (length(f)) f[1] else NA_character_
  }
  if (is.na(shp)) { message("no .shp file in ", p, ": the ranges are the continents"); return(NULL) }
  cache <- file.path(out_folder, "gmba_ranges.rds"); key <- list(shp = shp, size = file.size(shp), level = CFG$range_level)
  if (REUSE_FITS && file.exists(cache)) { cc <- readRDS(cache); if (identical(cc$key, key)) { message("Reusing the saved GMBA ranges: ", cache); return(cc$polys) } }
  message("Reading the GMBA Mountain Inventory (slow, once): ", shp)
  g <- sf::st_read(shp, quiet = TRUE)
  if (!"DBaseName" %in% names(g)) { message("the GMBA file lacks the column DBaseName: the ranges are the continents"); return(NULL) }
  sel <- if (is.na(CFG$range_level)) {
    if ("Select_300" %in% names(g)) { sc <- trimws(as.character(g$Select_300)); !is.na(sc) & nzchar(sc) & !(toupper(sc) %in% c("0", "FALSE", "F", "N", "NO", "NA")) }
    else if (grepl("300", basename(shp))) rep(TRUE, nrow(g))                                        # the layer of the 292 selected ranges: all of its polygons
    else { message("the GMBA file lacks the column Select_300: set range_level to a hierarchical level (1-10)"); return(NULL) }
  } else { if (!"Hier_Lvl" %in% names(g)) { message("the GMBA file lacks the column Hier_Lvl"); return(NULL) }; !is.na(g$Hier_Lvl) & g$Hier_Lvl == CFG$range_level }
  g <- g[sel, ]
  if (!nrow(g)) { message("no GMBA polygon selected (range_level = ", CFG$range_level, "): the ranges are the continents"); return(NULL) }
  old <- suppressMessages(sf::sf_use_s2(FALSE)); on.exit(suppressMessages(sf::sf_use_s2(old)), add = TRUE)
  g <- sf::st_make_valid(g)
  g <- sf::st_transform(g, "+proj=moll +lon_0=0 +datum=WGS84 +units=m +no_defs")                     # equal-area and planar: containment, nearest polygon, area
  polys <- sf::st_sf(name = as.character(g$DBaseName), area = as.numeric(sf::st_area(g)), geometry = sf::st_geometry(g))
  message(sprintf("GMBA: %d polygons selected (%s)", nrow(polys), if (is.na(CFG$range_level)) "Select_300" else paste("hierarchical level", CFG$range_level)))
  saveRDS(list(key = key, polys = polys), cache)
  polys
}
gmba_polys <- load_gmba()
region_kind <- if (!is.null(gmba_polys)) "mountain ranges (GMBA Mountain Inventory v2; Snethlage et al. 2022)" else "continents"
region_of <- if (!is.null(gmba_polys)) function(lon, lat) {                                          # the range of every point
  pts <- sf::st_transform(sf::st_as_sf(data.frame(lon = lon, lat = lat), coords = c("lon", "lat"), crs = 4326), sf::st_crs(gmba_polys))
  hit <- sf::st_intersects(pts, gmba_polys)
  out <- vapply(hit, function(h) if (length(h)) gmba_polys$name[h[which.min(gmba_polys$area[h])]] else NA_character_, "")   # the smallest polygon that contains the point
  miss <- which(is.na(out))
  if (length(miss) && is.finite(CFG$range_max_km)) {
    nn <- sf::st_nearest_feature(pts[miss, ], gmba_polys)
    d <- as.numeric(sf::st_distance(pts[miss, ], gmba_polys[nn, ], by_element = TRUE)) / 1000
    out[miss[d <= CFG$range_max_km]] <- gmba_polys$name[nn[d <= CFG$range_max_km]]
  }
  out[is.na(out)] <- "Other"; out
} else function(lon, lat) continent_of(lat, lon)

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
raw <- read.delim(CFG$sample_file, quote = "", comment.char = "", stringsAsFactors = FALSE, check.names = FALSE, fill = FALSE)
need <- c(CFG$id_table, CFG$biom_id, CFG$group_col, CFG$cluster_col, "Latitude", "Longitude", "alpha_total_n_reads")
miss <- setdiff(need, names(raw)); if (length(miss)) stop("Missing columns in ", CFG$sample_file, ": ", paste(miss, collapse = ", "))
tab <- raw[raw[[CFG$group_col]] %in% c(CFG$alpine_value, CFG$lowland_value, "Perialpine"), ]
tab <- tab[is.finite(tab$Latitude) & is.finite(tab$Longitude) & is.finite(tab$alpha_total_n_reads) & tab$alpha_total_n_reads >= CFG$rare_depth, ]
env <- read.csv(CFG$env_file, check.names = FALSE, stringsAsFactors = FALSE); env <- env[!duplicated(env[[CFG$id_env]]), ]
mm <- match(tab[[CFG$id_table]], env[[CFG$id_env]]); tab <- tab[!is.na(mm), ]; env <- env[mm[!is.na(mm)], , drop = FALSE]
is_alp <- tab[[CFG$group_col]] == CFG$alpine_value; is_peri <- tab[[CFG$group_col]] == "Perialpine"; strat_tab <- strategy_of(tab)
rep_cols <- head(sort(grep("^rep_[0-9]+$", names(env), value = TRUE)), CFG$lowland_reps)
alp_ix <- which(is_alp); low_ix <- sort(unique(unlist(lapply(rep_cols, function(rc) which(!is_alp & !is_peri & yes(env[[rc]]))))))
peri_ix <- sort(unique(unlist(lapply(rep_cols, function(rc) which(is_peri & yes(env[[rc]]))))))          # perialpine: a reference in panel B only
message(sprintf("%d alpine samples and %d lowland samples (the union of %d replicates) have environmental data", length(alp_ix), length(low_ix), length(rep_cols)))
if (length(alp_ix) < 50) stop("fewer than 50 alpine samples with environmental data: check CFG$id_table / CFG$id_env")
has_low <- length(low_ix) >= 50; if (!has_low) { low_ix <- integer(0); message("No lowland replicate with environmental data (columns rep_XX): alpine only") }

message("Reading the BIOM: ", CFG$biom_file)
use <- c(alp_ix, low_ix, peri_ix); biom <- rbiom::read_biom(CFG$biom_file); ids <- intersect(tab[[CFG$biom_id]][use], biom$samples); biom <- biom[ids]
X <- to_sparse(biom$counts); X <- X[rownames(X) != "Unmapped", , drop = FALSE]; rm(biom); invisible(gc())
col_of <- match(tab[[CFG$biom_id]], colnames(X))
tax <- NULL
if (!is.null(CFG$taxonomy_file)) { if (file.exists(CFG$taxonomy_file)) tax <- read_taxonomy_auto(CFG$taxonomy_file, rownames(X)) else message("Taxonomy file not found (", CFG$taxonomy_file, "): the OTUs are used") }
if (!is.null(tax) && !is.null(CFG$tax_exclude) && nzchar(CFG$tax_exclude)) {                              # plant / organelle DNA is not part of the soil bacterial community
  ex <- rownames(X) %in% tax$ids[grepl(CFG$tax_exclude, tax$excl, ignore.case = TRUE)]
  for (gp in c("Alpine", "Lowland")) { cols <- unique(col_of[if (gp == "Alpine") alp_ix else low_ix]); cols <- cols[!is.na(cols)]; if (!length(cols)) next
    v <- Matrix::colSums(X[ex, cols, drop = FALSE]) / pmax(Matrix::colSums(X[, cols, drop = FALSE]), 1)
    message(sprintf("  chloroplast / mitochondria / eukaryote OTUs (%d): %s samples: median %.1f%% of the reads; %.0f%% of the samples have more than 20%%, %.0f%% more than 50%%", sum(ex), gp, 100 * median(v), 100 * mean(v > 0.2), 100 * mean(v > 0.5))) }
  X <- X[!ex, , drop = FALSE]; message(sprintf("  these OTUs are removed: %d OTUs remain", nrow(X)))
}
tot <- Matrix::colSums(X); good <- !is.na(col_of) & tot[pmax(col_of, 1)] >= CFG$rare_depth
alp_ix <- alp_ix[good[alp_ix]]; low_ix <- low_ix[good[low_ix]]; if (length(low_ix) < 50) { has_low <- FALSE; low_ix <- integer(0) }
peri_ix <- peri_ix[good[peri_ix]]; if (length(peri_ix) < 30) peri_ix <- integer(0); message(sprintf("%d perialpine samples (reference in panel B)", length(peri_ix)))
if (length(alp_ix) < 50) stop("fewer than 50 alpine samples with reads in the BIOM")
strategy_table(ifelse(seq_len(nrow(tab)) %in% alp_ix, "Alpine", "Lowland")[c(alp_ix, low_ix)], strat_tab[c(alp_ix, low_ix)], "analysed samples")
Prel <- X %*% Matrix::Diagonal(x = 1 / tot); Xcnt <- X; rm(X)                                                    # (the counts are kept for the CLR of panel C)
if (!is.null(tax) && !is.null(CFG$tax_rank)) {                                                           # the OTUs aggregated to a taxonomic rank
  ag <- tax_agg(tax, CFG$tax_rank, rownames(Prel)); mass <- Matrix::rowSums(Prel)
  message(sprintf("Aggregated to %s: %d taxa from %d OTUs; %.1f%% of the reads have a %s, %.1f%% %s; %.1f%% have no lineage and are left out", CFG$tax_rank, ag$n_taxa, sum(ag$assigned), 100 * sum(mass[ag$assigned & !ag$filled]) / sum(mass), CFG$tax_rank,
                  100 * sum(mass[ag$filled]) / sum(mass), if (isTRUE(CFG$tax_fill)) "are in 'unclassified' taxa of a higher rank" else "are left out", 100 * sum(mass[!ag$assigned]) / sum(mass)))
  Prel <- ag$Agg %*% Prel; ag_lab <- ag$lab; ag_R <- ag$R; rm(ag)
}
unit_lab <- if (!is.null(tax) && !is.null(CFG$tax_rank)) paste0(CFG$tax_rank, " taxa") else "OTUs"
an_ix <- sort(unique(c(alp_ix, low_ix))); cl_all <- cluster_ids(tab)
Wind <- Matrix::sparseMatrix(i = seq_along(an_ix), j = match(cl_all[an_ix], sort(unique(cl_all[an_ix]))), x = 1, dims = c(length(an_ix), length(unique(cl_all[an_ix]))))
Pan <- Prel[, col_of[an_ix], drop = FALSE] > 0; n_s <- Matrix::rowSums(Pan); n_c <- Matrix::rowSums((Pan %*% Wind) > 0)
taxa <- which(n_s >= CFG$min_samples & n_c >= CFG$min_clusters)
message(sprintf("Prevalence filter: %d of %d %s are present in at least %d samples and %d clusters (of %d analysed samples)", length(taxa), nrow(Prel), unit_lab, CFG$min_samples, CFG$min_clusters, length(an_ix)))
if (length(taxa) < 20) stop("fewer than 20 taxa pass the prevalence filter")

# the variables (all analysed samples; cleaned once)
Zs <- list()
for (nm in names(CFG$env_sets)) { cols <- unique(unlist(lapply(CFG$env_sets[[nm]], function(p) grep(p, names(env), value = TRUE)))); cols <- cols[vapply(env[cols], is.numeric, TRUE)]
  M <- clean_env(env[an_ix, cols, drop = FALSE]); if (ncol(M)) { Zs[[nm]] <- M; message(sprintf("  %s: %d of %d variables kept", nm, ncol(M), length(cols))) } }
if (!length(Zs)) stop("no environmental variables found: check CFG$env_sets and the columns of ", CFG$env_file)
tech <- NULL
if (isTRUE(CFG$use_technical) && all(c("unmapped_raw_counts", "total_raw_counts") %in% names(tab))) {
  tv <- cbind(log10_reads = log10(tab$alpha_total_n_reads[an_ix]), unmapped_share = tab$unmapped_raw_counts[an_ix] / tab$total_raw_counts[an_ix])
  for (j in 1:2) tv[!is.finite(tv[, j]), j] <- median(tv[is.finite(tv[, j]), j]); tech <- scale(tv)
}
Zv <- list(); for (v in intersect(CFG$breadth_vars, names(env))) { M <- clean_env(env[an_ix, v, drop = FALSE]); if (ncol(M)) Zv[[v]] <- as.numeric(M[, 1]) }          # single variables for the niche breadth
set_of <- c(unlist(lapply(names(Zs), function(nm) setNames(rep(nm, ncol(Zs[[nm]])), colnames(Zs[[nm]])))), if (!is.null(tech)) setNames(rep("Technical", 2), colnames(tech)), Latitude = "Geography", Longitude = "Geography")

## ---- 2. The random draws: one sample per cluster ------------------------------------------------------------------------------------------
# UNITS of the draws. A cluster (samples of one BioProject or within 100 m of each other) can span several regions: with split_units = TRUE an alpine cluster is split by MOUNTAIN RANGE (a sample is given to the
# range it lies in, as in panel B) and a lowland cluster by 5-degree cell, so that a multi-region study contributes one sample PER REGION to every draw, each at its own place. split_units = FALSE: one unit per cluster.
gmba_polys <- load_gmba(); region_kind <- if (!is.null(gmba_polys)) "mountain ranges (GMBA)" else "continents"
rng_tab <- rep(NA_character_, nrow(tab)); rng_tab[alp_ix] <- region_of(tab$Longitude[alp_ix], tab$Latitude[alp_ix])
cell_of <- function(ix) paste(floor(tab$Latitude[ix] / 5), floor(tab$Longitude[ix] / 5))
alp_cl <- split(alp_ix, if (CFG$split_units) paste(cl_all[alp_ix], rng_tab[alp_ix], sep = " | ") else cl_all[alp_ix]); n_u <- length(alp_cl); pick1 <- function(i) i[sample.int(length(i), 1)]
draw_alpine <- function() unname(vapply(alp_cl, pick1, 1L))
if (has_low) { low_cl <- split(low_ix, if (CFG$split_units) paste(cl_all[low_ix], cell_of(low_ix), sep = " | ") else cl_all[low_ix])
  cen <- data.frame(lat = vapply(low_cl, function(i) mean(tab$Latitude[i]), 1), lon = vapply(low_cl, function(i) mean(tab$Longitude[i]), 1)); cell <- paste(floor(cen$lat / 5), floor(cen$lon / 5))
  draw_lowland <- function() { o <- sample(nrow(cen)); rk <- ave(seq_along(o), cell[o], FUN = seq_along); ord <- o[order(rk, match(cell[o], sample(unique(cell[o]))))][seq_len(min(n_u, nrow(cen)))]; unname(vapply(low_cl[ord], pick1, 1L)) } }
message(sprintf("Draws: %d; every draw: %d alpine units (%d clusters%s)%s", CFG$n_draws, n_u, length(unique(cl_all[alp_ix])), if (CFG$split_units) ", split by mountain range" else "", if (has_low) sprintf(" + %d lowland units (of %d from %d clusters%s), one random sample each", min(n_u, length(low_cl)), length(low_cl), length(unique(cl_all[low_ix])), if (CFG$split_units) ", split by 5-degree cell" else "") else ""))
unit_data <- function(idx) {
  r <- match(idx, an_ix); P <- Prel[taxa, col_of[idx], drop = FALSE]; s <- Matrix::colSums(P); ok <- s > 0; idx <- idx[ok]; r <- r[ok]
  P <- as.matrix(Matrix::t(P[, ok, drop = FALSE] %*% Matrix::Diagonal(x = 1 / s[ok])))                  # units x taxa: relative abundances among the kept taxa
  list(idx = idx, r = r, P = P, Z = lapply(Zs, function(M) M[r, , drop = FALSE]), tech = if (!is.null(tech)) tech[r, , drop = FALSE], ll = cbind(tab$Longitude[idx], tab$Latitude[idx]))
}




## ---- 3. Niche breadth and alpine affinity of every OTU in every draw ---------------------------------------------------------------------------------------
niche_otu <- function(P, X, isA, nperm, strata = NULL) {          # P: units x OTUs (relative abundances), X: units x axes (z-scored), isA: alpine units; strata: permute within (sequencing strategy)
  W <- t(P); W <- W / pmax(rowSums(W), 1e-300); n <- ncol(W); X2 <- X^2; a <- as.numeric(isA)
  st <- if (!is.null(strata) && length(unique(strata)) > 1) as.character(strata) else rep("all", n)
  perm_in <- function(key) { sl <- split(seq_len(n), key); function() { o <- seq_len(n); for (g in sl) o[g] <- g[sample.int(length(g))]; o } }
  perm_env <- perm_in(paste(ifelse(isA, "A", "L"), st))         # the environment: within the alpine and within the lowland units (and strategies)
  perm_lab <- perm_in(st)                                       # the group labels: across the groups, within strategies
  obs <- rowMeans(W %*% X2 - (W %*% X)^2); sh <- as.numeric(W %*% a)
  s1 <- s2 <- h1 <- h2 <- numeric(nrow(W))
  B <- t(P > 0) * 1; nA <- sum(isA); nL <- n - nA                                      # OTUs x units: presence
  iv_of <- function(lab) { oa <- as.numeric(B %*% lab) / nA; ol <- as.numeric(B %*% (1 - lab)) / nL; sp <- oa / pmax(oa + ol, 1e-12); list(iv = sp * oa, sp = sp, ivl = (1 - sp) * ol) }
  io <- iv_of(a); ge <- gl <- numeric(nrow(W))
  for (b in seq_len(nperm)) { idx <- perm_env(); v <- rowMeans(W %*% X2[idx, , drop = FALSE] - (W %*% X[idx, , drop = FALSE])^2); s1 <- s1 + v; s2 <- s2 + v^2; jdx <- perm_lab(); h <- as.numeric(W %*% a[jdx]); h1 <- h1 + h; h2 <- h2 + h^2; ivp <- iv_of(a[jdx]); ge <- ge + (ivp$iv >= io$iv); gl <- gl + (ivp$ivl >= io$ivl) }
  mu <- s1 / nperm; hm <- h1 / nperm
  list(z = (obs - mu) / sqrt(pmax(s2 / nperm - mu^2, 1e-12)), ratio = obs / pmax(mu, 1e-12), share = sh, z_share = (sh - hm) / sqrt(pmax(h2 / nperm - hm^2, 1e-12)),
       marginality = sqrt(rowSums((W %*% X)^2) / ncol(X)), indval = io$iv, spec = io$sp, p_iv = (ge + 1) / (nperm + 1), p_ivl = (gl + 1) / (nperm + 1), occ_alp = colMeans(P[isA, , drop = FALSE] > 0), occ_low = colMeans(P[!isA, , drop = FALSE] > 0))
}
res <- list(); t0 <- Sys.time(); message(sprintf("Niche breadth of %d OTUs in %d draws (%d permutations) ...", length(taxa), CFG$n_draws, CFG$nperm))
for (r in seq_len(CFG$n_draws)) {
  a <- draw_alpine(); l <- draw_lowland(); u <- unit_data(c(a, l)); sets <- lapply(u$Z, env_pcs, cap = CFG$pcs_max); sets <- sets[!vapply(sets, is.null, TRUE)]; X <- do.call(cbind, lapply(sets, scale))
  nz <- niche_otu(u$P, X, u$idx %in% a, CFG$nperm, strat_tab[u$idx])
  res[[r]] <- data.frame(draw = r, otu = colnames(u$P), z = nz$z, ratio = nz$ratio, share = nz$share, z_share = nz$z_share, marg = nz$marginality, indval = nz$indval, spec = nz$spec, p_iv = nz$p_iv, p_ivl = nz$p_ivl, occ_alp = nz$occ_alp, occ_low = nz$occ_low, stringsAsFactors = FALSE)
  if (r == 1 || r %% 5 == 0 || r == CFG$n_draws) message(sprintf("  draw %d of %d (%.1f min)", r, CFG$n_draws, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
res <- bind_rows(res); res <- res[is.finite(res$z) & is.finite(res$share), ]
res$narrow <- res$z <= -CFG$z_cut & res$ratio <= 1 - CFG$min_effect
res$alp_spec <- res$spec >= CFG$spec_min & res$p_iv <= CFG$p_cut & res$occ_alp > 0
res$low_spec <- res$spec <= 1 - CFG$spec_min & res$p_ivl <= CFG$p_cut & res$occ_low > 0   # lowland mirror (lowland IndVal, same test)
otu <- res %>% group_by(otu) %>% summarise(draws = n(), z_breadth = mean(z), breadth_ratio = mean(ratio), share_alpine = mean(share), z_share = mean(z_share), marginality = mean(marg), indval = mean(indval), specificity = mean(spec), p_indval = median(p_iv), occ_alpine = mean(occ_alp), occ_lowland = mean(occ_low),
                                           frac_alpine_specialist = mean(alp_spec), frac_lowland_specialist = mean(low_spec), frac_narrow = mean(narrow), .groups = "drop") %>% as.data.frame()
enough <- otu$draws >= CFG$n_draws / 2
# SPREAD of every OTU over the alpine samples (all of them, not the draws): distinct clusters, BioProjects and mountain ranges where it occurs
bp_all <- if ("bioproject" %in% names(tab)) as.character(tab$bioproject) else rep(NA_character_, nrow(tab)); nob <- is.na(bp_all) | !nzchar(bp_all); bp_all[nob] <- paste0("cl_", cl_all[nob])
ind_mat <- function(f) { f <- factor(f); Matrix::sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dims = c(length(f), nlevels(f))) }
Pa <- (Prel[match(otu$otu, rownames(Prel)), col_of[alp_ix], drop = FALSE] > 0) * 1
rg_a <- rng_tab[alp_ix]; in_rg <- !is.na(rg_a) & rg_a != "Other"
otu$alpine_clusters_n <- Matrix::rowSums((Pa %*% ind_mat(cl_all[alp_ix])) > 0); otu$alpine_bioprojects_n <- Matrix::rowSums((Pa %*% ind_mat(bp_all[alp_ix])) > 0)
otu$alpine_ranges_n <- if (any(in_rg)) Matrix::rowSums((Pa[, in_rg, drop = FALSE] %*% ind_mat(rg_a[in_rg])) > 0) else 0L; rm(Pa)
spread_ok <- function(cl = CFG$spread_clusters, bp = CFG$spread_bioprojects, rg = CFG$spread_ranges) otu$alpine_clusters_n >= cl & otu$alpine_bioprojects_n >= bp & otu$alpine_ranges_n >= rg
otu$category <- ifelse(enough & otu$frac_alpine_specialist >= CFG$min_draw_frac & otu$occ_alpine >= CFG$min_occ_alpine & spread_ok(), "Alpine specialist",
                ifelse(enough & otu$frac_lowland_specialist >= CFG$min_draw_frac & otu$occ_lowland >= CFG$min_occ_alpine, "Lowland specialist", "Not specialist"))
eligible <- enough & otu$occ_alpine >= CFG$min_occ_alpine & spread_ok()
message(sprintf("Alpine specialists: %d of %d OTUs eligible (present in >= %.0f%% of the alpine units and in >= %d alpine clusters, %d BioProjects, %d mountain ranges); of %d OTUs tested",
                sum(otu$category == "Alpine specialist"), sum(eligible), 100 * CFG$min_occ_alpine, CFG$spread_clusters, CFG$spread_bioprojects, CFG$spread_ranges, nrow(otu)))
R6 <- tax$ranks[match(otu$otu, tax$ids), seq_len(6), drop = FALSE]; R6[is.na(R6)] <- ""; rk_names <- c("domain", "phylum", "class", "order", "family", "genus"); for (k in 1:6) otu[[rk_names[k]]] <- R6[, k]
write.csv(otu, out_t("otu_niche_breadth.csv"), row.names = FALSE)
# sensitivity of the number of alpine specialists to the thresholds (the definition itself is fixed before looking: spec_min, p_cut, min_draw_frac, spread_clusters)
sens <- expand.grid(spec_min = c(0.7, 0.8, 0.9), p_cut = c(0.01, 0.05), min_draw_frac = c(0.3, 0.5, 0.7), spread_clusters = c(5, 10, 20))
sens$n_alpine_specialists <- apply(sens, 1, function(g) { as_ <- res$spec >= g[["spec_min"]] & res$p_iv <= g[["p_cut"]] & res$occ_alp > 0
  fr <- tapply(as_, res$otu, mean); ok <- names(fr)[fr >= g[["min_draw_frac"]]]; sum(otu$otu %in% ok & enough & otu$occ_alpine >= CFG$min_occ_alpine & spread_ok(cl = g[["spread_clusters"]])) })
sens$used <- sens$spec_min == CFG$spec_min & sens$p_cut == CFG$p_cut & sens$min_draw_frac == CFG$min_draw_frac & sens$spread_clusters == CFG$spread_clusters
write.csv(sens, out_t("specialist_threshold_sensitivity.csv"), row.names = FALSE)
message(sprintf("  threshold sensitivity (tables/specialist_threshold_sensitivity.csv): %d to %d alpine specialists over %d settings; used: %s", min(sens$n_alpine_specialists), max(sens$n_alpine_specialists), nrow(sens), if (any(sens$used)) sens$n_alpine_specialists[sens$used] else "not in the grid"))
message(sprintf("  eligible pool (the denominator to report): %d OTUs", sum(eligible))); ct <- table(otu$category); message(sprintf("%d OTUs tested: %s", nrow(otu), paste(sprintf("%s %d (%.1f%%)", names(ct), as.integer(ct), 100 * as.integer(ct) / nrow(otu)), collapse = ", ")))
spec <- otu[otu$category == "Alpine specialist", ]; if (nrow(spec) < 5) stop("fewer than 5 alpine specialist OTUs: the figure needs more (check the criteria and the numbers above)")
message(sprintf("  alpine specialists: median share of the abundance in alpine units %.2f, present in a median of %.0f%% of the alpine units; phyla: %s", median(spec$share_alpine), 100 * median(spec$occ_alpine),
                paste(head(sprintf("%s %d", names(sort(table(ifelse(nzchar(spec$phylum), spec$phylum, "(no phylum)")), decreasing = TRUE)), as.integer(sort(table(ifelse(nzchar(spec$phylum), spec$phylum, "(no phylum)")), decreasing = TRUE))), 6), collapse = ", ")))

## ---- 4. Panel A: the taxonomy of the specialists ----------------------------------------------------------------------------------------------------------
tested <- otu[eligible, ]; tested$is_spec <- tested$category == "Alpine specialist"   # enrichment relative to the eligible pool (OTUs that could have qualified)
fam_lab <- ifelse(nzchar(tested$family), paste(tested$domain, tested$phylum, tested$class, tested$order, tested$family, sep = ";"), NA_character_)
fe <- tested[!is.na(fam_lab), ] %>% mutate(fam = fam_lab[!is.na(fam_lab)]) %>% group_by(fam, domain, phylum, class, order, family) %>% summarise(n_spec = sum(is_spec), n_otus = n(), .groups = "drop") %>% as.data.frame()
tot_s <- sum(fe$n_spec); tot_o <- sum(fe$n_otus); fe$share <- fe$n_spec / fe$n_otus
fe$p_enrich <- mapply(function(a, n) fisher.test(matrix(c(a, n - a, tot_s - a, (tot_o - n) - (tot_s - a)), 2), alternative = "greater")$p.value, fe$n_spec, fe$n_otus); fe$fdr <- p.adjust(fe$p_enrich, "BH")
fe <- fe[order(-fe$n_spec, fe$p_enrich), ]; write.csv(fe, out_t("family_enrichment.csv"), row.names = FALSE)
fs <- fe[fe$n_spec >= CFG$min_otus_family, ]; fs <- head(fs, CFG$max_families)
message(sprintf("Panel A: %d families have at least %d alpine specialist OTUs (%d shown); enriched in specialists (FDR < 0.05): %d", sum(fe$n_spec >= CFG$min_otus_family), CFG$min_otus_family, nrow(fs), sum(fs$fdr < 0.05)))
if (nrow(fs) < 3) { message("  too few families for the tree: the tree is drawn from the families with at least 1 specialist OTU"); fs <- head(fe[fe$n_spec >= 1, ], CFG$max_families) }
fs <- fs[order(fs$domain, fs$phylum, fs$class, fs$order, fs$family), ]; fs$phy <- ifelse(nzchar(fs$phylum), fs$phylum, "(no phylum)")
phy_all <- unique(ifelse(nzchar(spec$phylum), spec$phylum, "(no phylum)")); pal <- setNames(grDevices::hcl.colors(max(3, length(phy_all)), "Dark 3")[seq_along(phy_all)], phy_all)
tree_plots <- function(fm) {
  n <- nrow(fm); fm$y <- n:1; rn <- c("domain", "phylum", "class", "order")
  for (k in 1:4) { pk <- fm[[rn[k]]]; fm[[paste0("p", k)]] <- ifelse(nzchar(pk), pk, paste0("(no ", rn[k], ")")) }; for (k in 1:4) fm[[paste0("k", k)]] <- do.call(paste, c(lapply(1:k, function(j) fm[[paste0("p", j)]]), sep = "|"))
  vseg <- list(); hseg <- list(); child <- data.frame(key = fm$fam, y = fm$y, parent = fm$k4, phy = fm$phy, stringsAsFactors = FALSE)
  for (d in 4:1) { nd <- child %>% group_by(parent) %>% summarise(ymin = min(y), ymax = max(y), yn = mean(y), phy = first(phy), .groups = "drop")
    vseg[[d]] <- data.frame(x = d, ymin = nd$ymin, ymax = nd$ymax, phy = nd$phy); hseg[[d]] <- data.frame(x = d, xend = d + 1, y = child$y, phy = child$phy)
    if (d > 1) child <- data.frame(key = nd$parent, y = nd$yn, parent = fm[[paste0("k", d - 1)]][match(nd$parent, fm[[paste0("k", d)]])], phy = nd$phy, stringsAsFactors = FALSE) else root <- nd }
  vseg <- bind_rows(vseg); hseg <- bind_rows(hseg); stub <- data.frame(x = 0.4, xend = 1, y = root$yn)
  blocks <- fm %>% group_by(phy) %>% summarise(ymin = min(y) - 0.5, ymax = max(y) + 0.5, tips = n(), .groups = "drop") %>% arrange(desc(ymax)); blocks$band <- rep(c(TRUE, FALSE), length.out = nrow(blocks))
  band <- geom_rect(data = blocks[blocks$band, ], aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "grey94")
  ylim_ <- scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)); no_y <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank())
  pm <- theme(plot.margin = margin(6, 4, 6, 4), panel.grid.minor = element_blank())
  pT <- ggplot() + band + geom_segment(data = vseg, aes(x = x, xend = x, y = ymin, yend = ymax, colour = phy), linewidth = 0.35) + geom_segment(data = hseg, aes(x = x, xend = xend, y = y, yend = y, colour = phy), linewidth = 0.35) +
    geom_segment(data = stub, aes(x = x, xend = xend, y = y, yend = y), colour = "grey40", linewidth = 0.35) + geom_point(data = fm, aes(5, y, colour = phy), size = 1.1) + geom_text(data = fm, aes(5.2, y, label = family), hjust = 0, size = 2.3) +
    geom_rect(data = blocks, aes(xmin = -0.95, xmax = -0.2, ymin = ymin + 0.1, ymax = ymax - 0.1, fill = phy), inherit.aes = FALSE) + geom_text(data = blocks[blocks$tips >= nchar(as.character(blocks$phy)) / 4.4, ], aes(-0.575, (ymin + ymax) / 2, label = phy), angle = 90, size = 2.6, colour = "white", fontface = "bold") +
    scale_colour_manual(values = pal, guide = "none") + scale_fill_manual(values = pal, guide = "none") + scale_x_continuous(limits = c(-0.95, 9), expand = c(0, 0), breaks = 0, labels = "0") + ylim_ +
    labs(x = " ", y = NULL, title = "Taxonomy of the alpine specialist OTUs") + theme_s + pm + no_y + theme(plot.margin = margin(6, 4, 6, 24), axis.text.x = element_text(colour = "white"), axis.ticks.x = element_line(colour = "white"), axis.title.x = element_text(colour = "white"), panel.grid.major.x = element_blank(), panel.border = element_blank())
  pBar <- ggplot(fm) + band + geom_col(aes(n_spec, y, fill = phy), orientation = "y", width = 0.7) + geom_text(aes(n_spec, y, label = sprintf("%d (%.0f%%)%s", n_spec, 100 * share, ifelse(fdr < 0.05, " *", ""))), hjust = -0.1, size = 2.3) +
    scale_fill_manual(values = pal, guide = "none") + scale_x_continuous(expand = expansion(mult = c(0, 0.45))) + ylim_ + labs(x = "Specialist OTUs (% of the family; * enriched)", y = NULL, title = "Alpine specialist OTUs") + theme_s + pm + no_y
  list(tree = pT, bars = pBar, n = n)
}
tp <- tree_plots(fs)

## ---- 5. Panel B: space ----------------------------------------------------------------------------------------------------------------------------------
sp_rows <- match(spec$otu, rownames(Prel)); cols_all <- col_of[an_ix]
Psp <- Prel[sp_rows, cols_all, drop = FALSE]
dat_s <- data.frame(cluster = cl_all[an_ix], group = ifelse(is_alp[an_ix], "Alpine", "Lowland"), lat = tab$Latitude[an_ix], lon = tab$Longitude[an_ix], share = as.numeric(Matrix::colSums(Psp)), n_spec = as.numeric(Matrix::colSums(Psp > 0)), strategy = strat_tab[an_ix], stringsAsFactors = FALSE)
# every sample is placed and assigned to its mountain range by ITS OWN coordinates: a cluster (samples of one BioProject or within 100 m of each other) can span several regions, so the mean position
# of a cluster is not a place (it can fall in the sea or in the lowlands) and is never used for geography.
hav <- function(lat1, lon1, lat2, lon2) { r <- pi / 180; a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2; 2 * 6371 * asin(pmin(1, sqrt(a))) }
dat_s$bioproject <- if ("bioproject" %in% names(tab)) as.character(tab$bioproject[an_ix]) else NA_character_; dat_s$sample <- as.character(tab[[CFG$id_table]][an_ix])
ia <- dat_s$group == "Alpine"; dat_s$range <- "Lowland"; dat_s$range[ia] <- rng_tab[an_ix][ia]; dat_s$continent <- NA_character_; dat_s$continent[ia] <- continent_of(dat_s$lat[ia], dat_s$lon[ia])
spread <- dat_s[ia, ] %>% group_by(cluster) %>% summarise(samples = n(), bioproject = first(bioproject), spread_km = if (n() > 1) max(hav(median(lat), median(lon), lat, lon)) else 0, ranges = n_distinct(range[range != "Other"]), .groups = "drop") %>% arrange(desc(spread_km)) %>% as.data.frame()
write.csv(spread, out_t("alpine_cluster_spread.csv"), row.names = FALSE); wide <- spread[spread$spread_km > 100, ]
message(sprintf("Alpine clusters: %d, of which %d have samples more than 100 km from the median position of the cluster (largest: %s); a cluster = samples of one BioProject or within 100 m of each other, so its mean position is not a place: every sample is placed by its own coordinates",
                nrow(spread), nrow(wide), if (nrow(wide)) paste(sprintf("%s spans %.0f km, %d samples, %d ranges, BioProject %s", head(wide$cluster, 2), head(wide$spread_km, 2), head(wide$samples, 2), head(wide$ranges, 2), head(wide$bioproject, 2)), collapse = "; ") else "none"))
out_s <- dat_s[ia & dat_s$range == "Other", c("sample", "cluster", "bioproject", "lat", "lon")]
if ("GPT_Geotext" %in% names(tab)) out_s$geotext <- as.character(tab$GPT_Geotext[an_ix][ia & dat_s$range == "Other"])
write.csv(out_s, out_t("alpine_samples_outside_ranges.csv"), row.names = FALSE)
message(sprintf("  alpine samples that lie in no %s (none within %g km): %d of %d (%.1f%%), %d clusters; listed in tables/alpine_samples_outside_ranges.csv (coordinates, BioProject%s) to check their coordinates", if (!is.null(gmba_polys)) "mountain range" else "region", CFG$range_max_km, nrow(out_s), sum(ia), 100 * nrow(out_s) / sum(ia), length(unique(out_s$cluster)), if ("geotext" %in% names(out_s)) ", the GPT geographic text" else ""))
cl_share <- dat_s %>% group_by(cluster, group) %>% summarise(share = mean(share), n_spec = mean(n_spec), samples = n(), .groups = "drop") %>% as.data.frame()
rc_share <- dat_s[ia & dat_s$range != "Other", ] %>% group_by(range, cluster) %>% summarise(samples = n(), share = mean(share), n_spec = mean(n_spec), .groups = "drop") %>% as.data.frame(); write.csv(rc_share, out_t("range_cluster_specialist_share.csv"), row.names = FALSE)
message(sprintf("Panel B: mean share of the reads from alpine specialists: alpine clusters %.2f%% (median %.2f%%), lowland clusters %.3f%%", 100 * mean(cl_share$share[cl_share$group == "Alpine"]), 100 * median(cl_share$share[cl_share$group == "Alpine"]), 100 * mean(cl_share$share[cl_share$group == "Lowland"])))
alp_c <- sort(unique(cl_all[alp_ix])); isa_s <- which(is_alp[an_ix]); Wa <- Matrix::sparseMatrix(i = isa_s, j = match(cl_all[an_ix][isa_s], alp_c), x = 1, dims = c(length(an_ix), length(alp_c)))      # samples x alpine clusters
cont_s <- factor(dat_s$continent[isa_s]); cm <- Matrix::sparseMatrix(i = isa_s, j = as.integer(cont_s), x = 1, dims = c(length(an_ix), nlevels(cont_s)))      # samples x continents (the continent of the sample itself)
n_cont <- function(rows) { Pb <- Prel[rows, cols_all, drop = FALSE] > 0; list(clusters = Matrix::rowSums((Pb %*% Wa) > 0), continents = Matrix::rowSums((Pb %*% cm) > 0)) }
ns <- n_cont(sp_rows); oth <- otu[eligible & otu$category != "Alpine specialist", ]; no <- n_cont(match(oth$otu, rownames(Prel)))
cont_tab <- bind_rows(data.frame(set = "Alpine specialists", continents = ns$continents), data.frame(set = "Other alpine OTUs", continents = no$continents)); cont_tab$continents <- pmin(cont_tab$continents, 4)
cont_sum <- cont_tab %>% count(set, continents) %>% group_by(set) %>% mutate(share = n / sum(n)) %>% ungroup() %>% as.data.frame(); write.csv(cont_sum, out_t("continent_occupancy.csv"), row.names = FALSE)
spec$alpine_clusters <- as.integer(ns$clusters); spec$continents <- as.integer(ns$continents); write.csv(spec, out_t("alpine_specialist_otus.csv"), row.names = FALSE)
try(message(sprintf("  continents occupied: alpine specialists median %d (%.0f%% in a single continent) vs other alpine OTUs median %d (%.0f%%); clusters occupied: specialists median %d, others median %d", median(ns$continents), 100 * mean(ns$continents == 1), median(no$continents), 100 * mean(no$continents == 1), median(ns$clusters), median(no$clusters))), silent = TRUE)   # (no other alpine OTUs: nothing to compare)
# --- one dot per mountain range, and the estimated number of specialist OTUs per sample at the same sequencing depth and share of unmapped reads
us_all <- if (all(c("unmapped_raw_counts", "total_raw_counts") %in% names(tab))) tab$unmapped_raw_counts / tab$total_raw_counts else rep(NA_real_, nrow(tab)); us_all[!is.finite(us_all)] <- median(us_all[is.finite(us_all)], na.rm = TRUE); us_all <- pmin(pmax(us_all, 0), 1)
dat_s$log10_reads <- log10(tab$alpha_total_n_reads[an_ix]); dat_s$unmapped_share <- us_all[an_ix]
lon_circ <- function(l) atan2(mean(sin(l * pi / 180)), mean(cos(l * pi / 180))) * 180 / pi
rng_all <- dat_s[ia & dat_s$range != "Other", ] %>% group_by(range) %>% summarise(clusters = n_distinct(cluster), bioprojects = n_distinct(bioproject), samples = n(), lat = median(lat), lon = lon_circ(lon), .groups = "drop") %>% left_join(rc_share %>% group_by(range) %>% summarise(mean_share_of_reads = mean(share), .groups = "drop"), by = "range") %>% as.data.frame()
rng_keep <- rng_all$range[rng_all$clusters >= CFG$min_range_clusters]
message(sprintf("Spatial units: %s: %d with alpine samples, %d with at least %d clusters (analysed): %s", region_kind, nrow(rng_all), length(rng_keep), CFG$min_range_clusters, paste(sprintf("%s (%d clusters, %d samples)", head(rng_all$range[order(-rng_all$samples)], 6), head(rng_all$clusters[order(-rng_all$samples)], 6), head(sort(rng_all$samples, decreasing = TRUE), 6)), collapse = ", ")))
cap_s <- function(ix) unlist(lapply(split(ix, paste(dat_s$cluster[ix], dat_s$range[ix])), function(i) if (length(i) > CFG$max_per_cluster) sample(i, CFG$max_per_cluster) else i), use.names = FALSE)
ia_s <- which(dat_s$group == "Alpine" & dat_s$range %in% rng_keep); il_s <- cap_s(which(dat_s$group == "Lowland")); if (length(il_s) > CFG$max_lowland_ref) il_s <- sample(il_s, CFG$max_lowland_ref)
dp <- NULL
if (length(peri_ix)) {                                                                              # the perialpine reference: at most max_per_cluster per cluster, at most max_lowland_ref samples
  Pp <- Prel[sp_rows, col_of[peri_ix], drop = FALSE]
  dp <- data.frame(cluster = cl_all[peri_ix], group = "Perialpine", lat = tab$Latitude[peri_ix], lon = tab$Longitude[peri_ix], share = as.numeric(Matrix::colSums(Pp)), n_spec = as.numeric(Matrix::colSums(Pp > 0)),
                   strategy = strat_tab[peri_ix], stringsAsFactors = FALSE)
  dp$bioproject <- if ("bioproject" %in% names(tab)) as.character(tab$bioproject[peri_ix]) else NA_character_; dp$sample <- as.character(tab[[CFG$id_table]][peri_ix])
  dp$range <- "Perialpine"; dp$continent <- NA_character_; dp$log10_reads <- log10(tab$alpha_total_n_reads[peri_ix]); dp$unmapped_share <- us_all[peri_ix]
  kp <- unlist(lapply(split(seq_len(nrow(dp)), dp$cluster), function(i) if (length(i) > CFG$max_per_cluster) sample(i, CFG$max_per_cluster) else i), use.names = FALSE)
  if (length(kp) > CFG$max_lowland_ref) kp <- sample(kp, CFG$max_lowland_ref); dp <- dp[kp, ]
  message(sprintf("  perialpine reference: %d samples, mean share of the reads from alpine specialists %.3f%%", nrow(dp), 100 * mean(dp$share)))
}
ms <- bind_rows(dat_s[c(cap_s(ia_s), il_s), ], dp); ms$range <- factor(ifelse(ms$group %in% c("Lowland", "Perialpine"), ms$group, ms$range), levels = c("Lowland", if (!is.null(dp)) "Perialpine", rng_keep)); ms$cluster <- factor(ms$cluster); ms$strategy <- droplevels(ms$strategy); str_ref <- levels(ms$strategy)[1]
std_reads <- median(ms$log10_reads[ms$group == "Alpine"]); std_un <- median(ms$unmapped_share[ms$group == "Alpine"])
f_rng <- as.formula(paste("n_spec ~ range", strategy_rhs(ms$strategy), "+ s(log10_reads, k = 4) +", if (sd(ms$unmapped_share) > 1e-6) "s(unmapped_share, k = 4) +", "s(cluster, bs = \"re\")"))
mR <- if (length(rng_keep) >= 3) tryCatch(mgcv::bam(f_rng, family = mgcv::nb(), data = ms, method = "fREML", discrete = TRUE), error = function(e) { message("  range model failed: ", conditionMessage(e)); NULL }) else NULL
rng_est <- NULL
if (!is.null(mR)) { nd <- data.frame(range = factor(levels(ms$range), levels = levels(ms$range)), log10_reads = std_reads, unmapped_share = std_un, cluster = ms$cluster[1], strategy = factor(str_ref, levels = levels(ms$strategy)))
  pr <- predict(mR, nd, type = "link", se.fit = TRUE, exclude = "s(cluster)", newdata.guaranteed = TRUE)
  rng_est <- data.frame(range = levels(ms$range), est = exp(pr$fit), lo = exp(pr$fit - 1.96 * pr$se.fit), hi = exp(pr$fit + 1.96 * pr$se.fit), stringsAsFactors = FALSE)
  rng_est$raw_mean <- as.numeric(tapply(ms$n_spec, ms$range, mean))[match(rng_est$range, levels(ms$range))]
  rng_est$distinct_specialists_observed <- vapply(rng_est$range, function(r) { w <- which(dat_s$range == r & dat_s$group == "Alpine"); if (r %in% c("Lowland", "Perialpine") || !length(w)) NA_integer_ else sum(Matrix::rowSums(Psp[, w, drop = FALSE] > 0) > 0) }, 1L)
  rng_est <- left_join(rng_est, rng_all, by = "range"); write.csv(rng_est, out_t("range_specialist_estimates.csv"), row.names = FALSE)
  ra <- rng_est[!rng_est$range %in% c("Lowland", "Perialpine"), ]; ra <- ra[order(-ra$est), ]
  message(sprintf("  estimated alpine specialist OTUs per sample at the same depth (median %.0f reads) and unmapped share (%.1f%%): %s; lowland reference %.2f", 10^std_reads, 100 * std_un, paste(sprintf("%s %.1f", head(ra$range, 4), head(ra$est, 4)), collapse = ", "), rng_est$est[rng_est$range == "Lowland"]))
  message(sprintf("  model of the number of specialist OTUs per sample: depth smooth edf %.1f, unmapped-share smooth edf %.1f", summary(mR)$s.table["s(log10_reads)", "edf"], if ("s(unmapped_share)" %in% rownames(summary(mR)$s.table)) summary(mR)$s.table["s(unmapped_share)", "edf"] else NA)) }
wm <- tryCatch(ggplot2::map_data("world"), error = function(e) NULL)
rd <- if (!is.null(rng_est)) rng_est[!rng_est$range %in% c("Lowland", "Perialpine"), ] else rng_all[rng_all$range %in% rng_keep, ]; if (is.null(rng_est)) rd$est <- rd$mean_share_of_reads
rd_few <- rng_all[!rng_all$range %in% rng_keep, ]                                                                    # ranges with too few clusters for an estimate: a grey open circle
pMap <- ggplot() + (if (!is.null(wm)) geom_polygon(data = wm, aes(long, lat, group = group), fill = "grey92", colour = NA)) + geom_point(data = rd_few, aes(lon, lat), shape = 1, colour = "grey35", size = 2.2, stroke = 0.7) + geom_point(data = rd[order(rd$est), ], aes(lon, lat, colour = est, size = clusters), alpha = 0.9) +
  geom_text(data = transform(head(rd[order(-rd$est), ], CFG$n_range_labels), hj = ifelse(lon > 140, 1, ifelse(lon < -140, 0, 0.5))), aes(lon, lat, label = sub("\\s*\\(.*$", "", range), hjust = hj), vjust = -1.4, size = 2.3, check_overlap = TRUE, show.legend = FALSE, colour = "grey20", inherit.aes = FALSE) +
  scale_colour_viridis_c(option = "magma", direction = -1, name = if (is.null(rng_est)) "Share of reads" else "Estimated specialist\nOTUs per sample") + scale_size_continuous(range = c(2.2, 7), name = "Clusters") +
  coord_fixed(1.25, xlim = c(-180, 180), ylim = c(-60, 80), expand = FALSE) + labs(x = NULL, y = NULL, title = sprintf("Where: one dot per mountain range (%d ranges; grey circle: %d with too few clusters)", nrow(rd) + nrow(rd_few), nrow(rd_few))) + theme_s + theme(legend.position = "bottom", legend.key.width = unit(0.9, "cm"), legend.title = element_text(size = 8), legend.text = element_text(size = 7.5), legend.box = "horizontal")
pRng <- ggplot() + theme_void() + labs(title = "Estimated number per mountain range - not available")
if (!is.null(rng_est)) { rp <- rng_est[order(rng_est$est), ]; rp <- rp[rp$range != "Perialpine", ]; rp <- tail(rp, 31); rp <- rbind(rng_est[rng_est$range == "Lowland" & !rng_est$range %in% rp$range, ], rp);   # main figure: perialpine is in the model and the tables, not drawn
   rp <- rp[order(rp$est), ]; rp$lab <- ifelse(is.na(rp$clusters), as.character(rp$range), sprintf("%s (%d; %.0f%% of reads)", rp$range, rp$clusters, 100 * rp$mean_share_of_reads)); rp$lab <- factor(rp$lab, levels = rp$lab); rp$kind <- ifelse(rp$range %in% c("Lowland", "Perialpine"), as.character(rp$range), "Alpine")
  pRng <- ggplot(rp, aes(y = lab)) + geom_linerange(aes(xmin = lo, xmax = hi, colour = kind), linewidth = 0.5) + geom_point(aes(x = raw_mean), shape = 1, size = 1.8, colour = "grey35") + geom_point(aes(x = est, colour = kind), size = 2.2) +
    scale_colour_manual(values = c(Alpine = "#C0392B", Lowland = "#7A9A7E", Perialpine = "#4FA3A5"), guide = "none") + scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    labs(x = "Specialist OTUs per sample\n(filled: adjusted, 95% CI;\nopen: raw)", y = NULL, title = "How many per mountain range?") + theme_s + theme(axis.text.y = element_text(size = 6.5), axis.title.x = element_text(size = 8.5), plot.title.position = "plot") }
pCont <- ggplot(cont_sum, aes(factor(continents, levels = 1:4, labels = c("1", "2", "3", "4+")), share, fill = set)) + geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = "grey30", linewidth = 0.2) +
  scale_fill_manual(values = c("Alpine specialists" = "#C0392B", "Other alpine OTUs" = "grey70"), name = NULL) + scale_y_continuous(labels = scales::percent) + labs(x = "Continents occupied", y = "Share of the OTUs", title = "How widespread?") + theme_s + theme(legend.position = "bottom", legend.text = element_text(size = 7), plot.title.position = "plot") + guides(fill = guide_legend(nrow = 2))

## ---- 5b. Supplementary figure: CLR abundance of the specialists along the season and the soil depth -----------------------------------------------------------
ds <- trimws(as.character(if ("Date_collected" %in% names(tab)) tab$Date_collected else env$sample_date))
prec <- ifelse(grepl("^\\d{4}-\\d{2}-\\d{2}$", ds), "day", ifelse(grepl("^\\d{4}-\\d{2}$", ds), "month", "other")); dte <- suppressWarnings(as.Date(ifelse(prec == "day", ds, ifelse(prec == "month", paste0(ds, "-15"), NA)), format = "%Y-%m-%d"))
doy <- as.integer(format(dte, "%j")); doy_al <- ifelse(tab$Latitude < 0, (doy + 182) %% 365, doy)
parse_depth <- function(x) {
  x0 <- tolower(trimws(as.character(x))); x0[x0 %in% c("", "na", "n/a", "nan", "none", "null", "unknown", "not applicable", "missing", "not collected", "not provided")] <- NA
  val <- rep(NA_real_, length(x0)); un <- rep(NA_character_, length(x0)); ok <- which(!is.na(x0)); x1 <- gsub("(?<=[0-9]),(?=[0-9])", ".", x0[ok], perl = TRUE)
  nums <- regmatches(x1, gregexpr("[0-9]*\\.?[0-9]+", x1)); val[ok] <- vapply(nums, function(z) if (length(z) >= 2) mean(as.numeric(z[1:2])) else if (length(z) == 1) as.numeric(z) else NA_real_, 1)
  un[ok] <- ifelse(grepl("mm", x1), "mm", ifelse(grepl("cm", x1), "cm", ifelse(grepl("(^|[^a-z])m([^a-z]|$)|meter|metre", x1), "m", NA_character_)))
  list(raw = x0, value = val, unit = un) }
if ("Depth_m" %in% names(tab)) { pd <- parse_depth(tab$Depth_m); no_u <- is.na(pd$unit) & is.finite(pd$value)
  u_def <- if (CFG$depth_unit == "auto") { q <- suppressWarnings(quantile(pd$value[no_u], 0.95, na.rm = TRUE)); if (is.finite(q) && q > 3) "cm" else "m" } else CFG$depth_unit
  depth_cm <- ifelse(is.na(pd$unit), pd$value * (if (u_def == "m") 100 else 1), ifelse(pd$unit == "cm", pd$value, ifelse(pd$unit == "mm", pd$value / 10, pd$value * 100))); depth_cm[!is.finite(depth_cm) | depth_cm < 0] <- NA
  bad <- unique(pd$raw[is_alp & !is.na(pd$raw) & !is.finite(depth_cm)])
  message(sprintf("Soil depth (Depth_m): %d of %d alpine samples have a non-empty value, %d were read as a depth (values without a unit taken as %s); median %.0f cm, range %.0f-%.0f cm, %d distinct values%s",
                  sum(is_alp & !is.na(pd$raw)), sum(is_alp), sum(is_alp & is.finite(depth_cm)), u_def, median(depth_cm[is_alp], na.rm = TRUE), suppressWarnings(min(depth_cm[is_alp], na.rm = TRUE)), suppressWarnings(max(depth_cm[is_alp], na.rm = TRUE)), length(unique(depth_cm[is_alp & is.finite(depth_cm)])),
                  if (length(bad)) paste0("; NOT understood, e.g.: ", paste(head(bad, 6), collapse = " | ")) else ""))
} else { depth_cm <- rep(NA_real_, nrow(tab)); message("Soil depth: the table has no Depth_m column") }
us <- if (all(c("unmapped_raw_counts", "total_raw_counts") %in% names(tab))) tab$unmapped_raw_counts / tab$total_raw_counts else rep(NA_real_, nrow(tab)); us[!is.finite(us)] <- median(us[is.finite(us)], na.rm = TRUE); us <- pmin(pmax(us, 0), 1)
message(sprintf("Panel C: %d alpine samples with a month / day, %d with a soil depth (median %.0f cm)", sum(is_alp & !is.na(doy_al)), sum(is_alp & !is.na(depth_cm)), median(depth_cm[is_alp], na.rm = TRUE)))
al <- data.frame(idx = alp_ix, cluster = factor(cl_all[alp_ix]), lat = tab$Latitude[alp_ix], lon = tab$Longitude[alp_ix], log10_reads = log10(tab$alpha_total_n_reads[alp_ix]), unmapped_share = us[alp_ix], strategy = strat_tab[alp_ix], doy_al = doy_al[alp_ix], log10_depth = log10(depth_cm[alp_ix] + 1), stringsAsFactors = FALSE)
cap_ix <- unlist(lapply(split(seq_len(nrow(al)), al$cluster), function(i) if (length(i) > CFG$max_per_cluster) sample(i, CFG$max_per_cluster) else i), use.names = FALSE); al <- al[sort(cap_ix), ]
# the richest phyla of the specialists, ties in alphabetical order
sp_ph <- ifelse(nzchar(spec$phylum), spec$phylum, "(no phylum)"); tb_ <- table(sp_ph); top_ph <- head(names(tb_)[order(-as.integer(tb_), names(tb_))], CFG$n_parts); part_of <- ifelse(sp_ph %in% top_ph, sp_ph, "Other phyla")
parts <- c(top_ph, if (any(part_of == "Other phyla")) "Other phyla"); cnt <- Xcnt[, col_of[al$idx], drop = FALSE]; totc <- Matrix::colSums(cnt)
Cs <- do.call(rbind, lapply(parts, function(p) Matrix::colSums(cnt[match(spec$otu[part_of == p], rownames(cnt)), , drop = FALSE]))); rownames(Cs) <- parts; rest <- totc - Matrix::colSums(Cs)
L <- log(rbind(Cs, `Non-specialists` = rest) + CFG$pseudocount); clr <- sweep(L, 2, colMeans(L)) / log(2); for (p in parts) al[[paste0("clr_", p)]] <- clr[p, ]
sall <- Matrix::colSums(Cs); al$`clr_All specialists` <- 0.5 * log2((sall + CFG$pseudocount) / (rest + CFG$pseudocount))
k_sp <- max(5, min(CFG$k_space, nrow(unique(al[, c("lat", "lon")])) - 2)); base_terms <- c("s(log10_reads, k = 4)", if (sd(al$unmapped_share) > 1e-6) "s(unmapped_share, k = 4)", sprintf("s(lat, lon, bs = \"sos\", k = %d)", k_sp), "s(cluster, bs = \"re\")")
all_parts <- c("All specialists", parts); mods <- list(); curves <- list()
fit_one <- function(part, xvar, term, d, grid, knots = NULL) { d$cluster <- droplevels(d$cluster); d$strategy <- droplevels(d$strategy); d$y <- d[[paste0("clr_", part)]]
  m <- tryCatch(mgcv::bam(as.formula(paste("y ~", paste(c(term, if (nlevels(d$strategy) > 1) "strategy", base_terms), collapse = " + "))), data = d, method = "fREML", discrete = TRUE, knots = knots), error = function(e) NULL); if (is.null(m)) return(NULL)
  nd <- d[rep(1, length(grid)), ]; for (v in names(d)) if (is.numeric(d[[v]])) nd[[v]] <- median(d[[v]], na.rm = TRUE); nd[[xvar]] <- grid; nd$cluster <- d$cluster[1]; nd$strategy <- factor(levels(d$strategy)[1], levels = levels(d$strategy))
  pr <- tryCatch(predict(m, nd, type = "terms", se.fit = TRUE, discrete = FALSE), error = function(e) NULL); tn <- paste0("s(", xvar, ")"); st <- summary(m)$s.table; if (is.null(pr) || !tn %in% colnames(pr$fit)) return(NULL)
  list(row = data.frame(part = part, variable = xvar, edf = st[tn, "edf"], F = st[tn, "F"], p = st[tn, "p-value"], n = nrow(d), stringsAsFactors = FALSE), curve = data.frame(part = part, variable = xvar, x = grid, effect = pr$fit[, tn], se = pr$se.fit[, tn]))
}
ds_ <- al[!is.na(al$doy_al), ]; dd_ <- al[is.finite(al$log10_depth), ]
for (p in all_parts) {
  if (nrow(ds_) >= CFG$min_n) { o <- fit_one(p, "doy_al", "s(doy_al, bs = \"cc\", k = 6)", ds_, seq(0, 364, length.out = 80), list(doy_al = c(0, 365))); if (!is.null(o)) { mods[[length(mods) + 1]] <- o$row; curves[[length(curves) + 1]] <- o$curve } }
  if (nrow(dd_) >= CFG$min_depth_n && length(unique(dd_$log10_depth)) >= 3) { o <- fit_one(p, "log10_depth", "s(log10_depth, k = 4)", dd_, seq(min(dd_$log10_depth), max(dd_$log10_depth), length.out = 60)); if (!is.null(o)) { mods[[length(mods) + 1]] <- o$row; curves[[length(curves) + 1]] <- o$curve } } }
mods <- bind_rows(mods); curves <- bind_rows(curves); if (nrow(mods)) { write.csv(mods, out_t("specialist_clr_models.csv"), row.names = FALSE)
  for (i in seq_len(nrow(mods))) message(sprintf("  %-18s %-12s edf %.1f, p %s (n = %d)", mods$part[i], mods$variable[i], mods$edf[i], format.pval(mods$p[i], digits = 2), mods$n[i])) } else message("  panel C: too few samples with a date / depth")
pcol <- c(pal, `Other phyla` = "grey55", `All specialists` = "black"); leg_levels <- c("All specialists", parts)       # the same colours and order in the season and the depth panels (and the phylum colours of panel A)
cplot <- function(vr, xlab, title, xlabs = NULL, n_have = NA, n_need = NA) { cc <- curves[curves$variable == vr, ]; if (!nrow(cc)) return(ggplot() + theme_void() + labs(title = sprintf("%s: %d usable alpine samples (at least %d needed)", title, as.integer(n_have), as.integer(n_need)))); cc$part <- factor(cc$part, levels = leg_levels)
  g <- ggplot(cc, aes(x, effect, colour = part, fill = part)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_ribbon(aes(ymin = effect - 1.96 * se, ymax = effect + 1.96 * se), alpha = 0.12, colour = NA) + geom_line(aes(linewidth = part == "All specialists")) +
    scale_linewidth_manual(values = c(`TRUE` = 1.3, `FALSE` = 0.7), guide = "none") + scale_colour_manual(values = pcol, limits = leg_levels, guide = "none") + scale_fill_manual(values = pcol, limits = leg_levels, guide = "none") + labs(x = xlab, y = "Partial effect on CLR abundance", title = title) + theme_s + theme(legend.position = "none")
  if (!is.null(xlabs)) g <- g + scale_x_continuous(breaks = log10(xlabs + 1), labels = xlabs); g }
pSeas <- cplot("doy_al", "Day of the year (southern hemisphere shifted by half a year)", "Season", n_have = nrow(ds_), n_need = CFG$min_n); pDep <- cplot("log10_depth", "Soil depth (cm; log10(x + 1) scale)", "Soil depth", c(0, 2, 5, 10, 20, 30, 50, 100), n_have = nrow(dd_), n_need = CFG$min_depth_n)

# ONE legend for the season and the depth panels: built from the fixed palette, independent of the data of either panel
leg_plot <- ggplot(data.frame(part = factor(leg_levels, levels = leg_levels), x = 1, y = 1), aes(x, y, colour = part, linewidth = part == "All specialists")) + geom_line() + scale_colour_manual(values = pcol, limits = leg_levels, name = NULL) +
  scale_linewidth_manual(values = c(`TRUE` = 1.3, `FALSE` = 0.7), guide = "none") + theme_s + theme(legend.position = "bottom", legend.text = element_text(size = 7.5), legend.margin = margin(0, 0, 0, 0)) + guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = c(1.3, rep(0.7, length(leg_levels) - 1)))))
leg_grob <- tryCatch({ g <- ggplotGrob(leg_plot); i <- grep("^guide-box", vapply(g$grobs, function(x) x$name, "")); i <- i[vapply(g$grobs[i], function(x) !inherits(x, "zeroGrob"), TRUE)]; if (length(i)) g$grobs[[i[1]]] else NULL }, error = function(e) NULL)

## ---- 6. Species distribution models of the alpine specialists (panels C, D, E) ---------------------------------------------------------------------------
# For every specialist OTU with enough presences: presence / absence in the analysed samples (alpine + lowland replicates; at most sdm_max_per_cluster samples per
# cluster, each cluster weighted equally) against climate (the annual CHELSA variables, which have future layers), soil and terrain, with log10 sequencing depth and the
# sequencing strategy as detection covariates (predictions at the median alpine depth and the reference strategy). Several learners (sdm_learners: logistic GLM, lasso,
# GAM, random forest, gradient boosting, neural net) are fitted in a spatial-block cross-validation (blocks = mountain range for alpine samples, 5-degree cell for lowland
# samples; sdm_folds folds); their out-of-fold predictions are combined by a ridge regression with non-negative weights on the logit scale (a stacked ensemble, "super
# learner"). The stack is evaluated out of fold (AUC, TSS) by refitting the ridge without each fold. Critical variables: permutation importance of the stack (drop of the
# AUC when one variable is shuffled). Response curves: partial dependence of the stack over the observed range, averaged over the alpine samples. Projections: the stack at
# every alpine unit with today's climate and with the CHELSA 2041-2070 and 2071-2100 climatologies (median of 5 GCMs; SSP1-2.6, SSP3-7.0, SSP5-8.5), soil and terrain
# unchanged; change = future - present suitability, summarised per OTU over the units where it occurs today. Units whose future climate lies outside the training range of a
# variable are flagged (extrapolation) and left out of the summaries. A soil organic carbon what-if (-20% / +20%) shows how sensitive the suitability is to a climate-driven
# change of the soil that the projections do not include.
auc_of <- function(y, p) { ok <- is.finite(p); y <- y[ok]; p <- p[ok]; n1 <- sum(y == 1); n0 <- sum(y == 0); if (n1 == 0 || n0 == 0) return(NA_real_); (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
tss_of <- function(y, p) { ok <- is.finite(p); y <- y[ok]; p <- p[ok]; if (length(unique(y)) < 2) return(NA_real_); th <- sort(unique(quantile(p, seq(0.02, 0.98, 0.02)))); max(vapply(th, function(t) mean(p[y == 1] >= t) + mean(p[y == 0] < t) - 1, 1)) }
lg <- function(p) qlogis(pmin(pmax(p, 1e-4), 1 - 1e-4))

sdm_on <- isTRUE(CFG$sdm) && nrow(spec) >= 1
fut <- NULL
if (sdm_on && !is.null(future_csv) && file.exists(future_csv)) {
  fut <- read.csv(future_csv, check.names = FALSE, stringsAsFactors = FALSE); fut <- fut[fut$scenario != "historical", , drop = FALSE]
  message(sprintf("Future climate: %s (%d rows; scenarios %s; periods %s)", future_csv, nrow(fut), paste(sort(unique(fut$scenario)), collapse = ", "), paste(sort(unique(fut$period)), collapse = ", ")))
} else if (sdm_on) message("No future climate file (5th argument / chelsa_future.csv): the models, importances and response curves are made, the projections are skipped")

if (sdm_on) {
  # the samples: the analysed alpine + lowland samples, at most sdm_max_per_cluster per cluster, weights = 1 / samples of the cluster (each cluster counts equally)
  s_ix <- unlist(lapply(split(an_ix, cl_all[an_ix]), function(i) if (length(i) > CFG$sdm_max_per_cluster) sample(i, CFG$sdm_max_per_cluster) else i), use.names = FALSE); s_ix <- sort(s_ix)
  s_w <- 1 / as.numeric(table(cl_all[s_ix])[cl_all[s_ix]]); s_w <- s_w / mean(s_w)
  # the predictors: the annual climate variables (with future layers), soil, terrain; a correlation filter (|r| > sdm_max_cor) keeps the first of a pair in the order of sdm_var_order
  pat <- c(CFG$sdm_climate, CFG$env_sets$Soil, CFG$env_sets$Terrain)
  cand <- unique(unlist(lapply(pat, function(p) grep(p, names(env), value = TRUE)))); cand <- cand[vapply(env[cand], is.numeric, TRUE)]
  cand <- cand[colMeans(is.na(env[s_ix, cand, drop = FALSE])) <= CFG$max_na]; if (!is.null(CFG$sdm_exclude)) cand <- cand[!grepl(CFG$sdm_exclude, cand)]
  ord <- c(intersect(CFG$sdm_var_order, cand), setdiff(cand, CFG$sdm_var_order)); E0 <- as.matrix(env[s_ix, ord, drop = FALSE])
  for (j in seq_len(ncol(E0))) { x <- E0[, j]; x[is.na(x)] <- median(x, na.rm = TRUE); E0[, j] <- x }
  E0 <- E0[, apply(E0, 2, sd) > 1e-8, drop = FALSE]; ord <- colnames(E0)
  keep_v <- character(0); for (v in ord) { if (!length(keep_v) || all(abs(suppressWarnings(cor(E0[, v], E0[, keep_v, drop = FALSE]))) <= CFG$sdm_max_cor)) keep_v <- c(keep_v, v) }
  sdm_vars <- keep_v; v_set <- ifelse(grepl(paste(CFG$sdm_climate, collapse = "|"), sdm_vars), "Climate", ifelse(grepl(paste(CFG$env_sets$Soil, collapse = "|"), sdm_vars), "Soil", "Terrain"))
  message(sprintf("SDM predictors (%d of %d after the |r| <= %.2f filter): %s", length(sdm_vars), length(ord), CFG$sdm_max_cor, paste(sdm_vars, collapse = ", ")))
  mu_v <- colMeans(E0[, sdm_vars, drop = FALSE]); sd_v <- apply(E0[, sdm_vars, drop = FALSE], 2, sd)
  zsc <- function(M) sweep(sweep(as.matrix(M[, sdm_vars, drop = FALSE]), 2, mu_v), 2, sd_v, "/")
  Zx <- zsc(E0); lr <- log10(tab$alpha_total_n_reads[s_ix]); lr_mu <- mean(lr); lr_sd <- sd(lr); lr_ref <- (median(log10(tab$alpha_total_n_reads[alp_ix])) - lr_mu) / lr_sd
  st_lev <- levels(droplevels(strat_tab[s_ix])); st_ref <- st_lev[1]
  D <- data.frame(Zx, lr = (lr - lr_mu) / lr_sd, check.names = FALSE); if (length(st_lev) > 1) D$strategy <- factor(as.character(strat_tab[s_ix]), levels = st_lev)
  ref_tech <- function(Dn) { Dn$lr <- lr_ref; if (!is.null(D$strategy)) Dn$strategy <- factor(st_ref, levels = st_lev); Dn }
  # spatial blocks -> folds: alpine samples by mountain range (or cluster when unassigned), lowland samples by 5-degree cell; the blocks are dealt to the folds in random order
  blk <- ifelse(seq_along(s_ix) %in% which(s_ix %in% alp_ix), ifelse(!is.na(rng_tab[s_ix]) & rng_tab[s_ix] != "Other", paste("R", rng_tab[s_ix]), paste("C", cl_all[s_ix])), paste("L", floor(tab$Latitude[s_ix] / 5), floor(tab$Longitude[s_ix] / 5)))
  ub <- sample(unique(blk)); fold <- setNames(rep_len(seq_len(CFG$sdm_folds), length(ub)), ub)[blk]
  message(sprintf("SDM data: %d samples (%d alpine, %d lowland; at most %d per cluster), %d spatial blocks in %d folds; learners: %s", length(s_ix), sum(s_ix %in% alp_ix), sum(!s_ix %in% alp_ix), CFG$sdm_max_per_cluster,
                  length(ub), CFG$sdm_folds, paste(CFG$sdm_learners, collapse = ", ")))
  # presence of every specialist in the SDM samples (raw counts > 0)
  Pres <- Xcnt[match(spec$otu, rownames(Xcnt)), col_of[s_ix], drop = FALSE] > 0
  npres <- Matrix::rowSums(Pres); ncl <- vapply(seq_len(nrow(Pres)), function(i) length(unique(cl_all[s_ix][as.logical(Pres[i, ])])), 1L)
  bp_s <- if ("bioproject" %in% names(tab)) as.character(tab$bioproject[s_ix]) else rep(NA_character_, length(s_ix))
  bp_s[is.na(bp_s) | !nzchar(bp_s)] <- paste0("cl_", cl_all[s_ix][is.na(bp_s) | !nzchar(bp_s)])            # no BioProject: its cluster stands in
  nbp <- vapply(seq_len(nrow(Pres)), function(i) length(unique(bp_s[as.logical(Pres[i, ])])), 1L)            # distinct BioProjects (studies) where the OTU occurs
  sdm_otus <- which(npres >= CFG$sdm_min_presences & ncl >= CFG$sdm_min_clusters & nbp >= CFG$sdm_min_bioprojects & npres <= length(s_ix) - CFG$sdm_min_presences)
  if (length(sdm_otus) > CFG$sdm_max_otus) sdm_otus <- sdm_otus[order(-npres[sdm_otus])][seq_len(CFG$sdm_max_otus)]
  message(sprintf("SDMs: %d of %d specialists have at least %d presences in at least %d clusters and %d BioProjects", length(sdm_otus), nrow(spec), CFG$sdm_min_presences, CFG$sdm_min_clusters, CFG$sdm_min_bioprojects))
  sdm_on <- length(sdm_otus) >= 1
}

# the learners: fit(Dtr, y, w) -> a predictor function(Dnew) -> P(presence)
gam_form <- NULL
learner <- function(name) switch(name,
  glm = function(Dt, y, w) { m <- suppressWarnings(glm(y ~ ., data = cbind(Dt, y = y), family = binomial, weights = w)); function(Dn) suppressWarnings(as.numeric(predict(m, Dn, type = "response"))) },
  lasso = function(Dt, y, w) { Mt <- model.matrix(~ ., Dt)[, -1, drop = FALSE]; m <- glmnet::cv.glmnet(Mt, y, family = "binomial", weights = w, alpha = 1, nfolds = 5)
    function(Dn) as.numeric(predict(m, model.matrix(~ ., Dn)[, -1, drop = FALSE], s = "lambda.1se", type = "response")) },
  gam = function(Dt, y, w) { vs <- intersect(sdm_vars, names(Dt)); f <- as.formula(paste("y ~", paste(c(sprintf("s(`%s`, k = 4)", vs), "lr", if (!is.null(Dt$strategy)) "strategy"), collapse = " + ")))
    m <- mgcv::bam(f, data = cbind(Dt, y = y), family = binomial, weights = w, select = TRUE, method = "fREML", discrete = TRUE); function(Dn) as.numeric(predict(m, Dn, type = "response")) },
  rf = function(Dt, y, w) { m <- ranger::ranger(x = Dt, y = factor(y, levels = c(0, 1)), probability = TRUE, num.trees = CFG$sdm_trees, min.node.size = 5, case.weights = w, num.threads = CFG$nthreads, seed = 1)
    function(Dn) as.numeric(predict(m, Dn, num.threads = CFG$nthreads)$predictions[, "1"]) },
  gbm = function(Dt, y, w) { m <- gbm::gbm(y ~ ., data = cbind(Dt, y = y), weights = w, distribution = "bernoulli", n.trees = CFG$sdm_trees, interaction.depth = 3, shrinkage = 0.02, bag.fraction = 0.7, n.minobsinnode = 5, verbose = FALSE)
    function(Dn) as.numeric(predict(m, Dn, n.trees = CFG$sdm_trees, type = "response")) },
  nnet = function(Dt, y, w) { Mt <- model.matrix(~ ., Dt)[, -1, drop = FALSE]; m <- nnet::nnet(Mt, y, weights = w, size = 5, decay = 0.1, maxit = 500, entropy = TRUE, trace = FALSE, MaxNWts = 5000)
    function(Dn) as.numeric(predict(m, model.matrix(~ ., Dn)[, -1, drop = FALSE])) },
  stop("unknown learner: ", name))
fit_safe <- function(name, Dt, y, w) tryCatch(learner(name)(Dt, y, w), error = function(e) NULL)
# ridge stack on the logit of the learners' predictions, non-negative weights; fold ids for lambda = the spatial folds
stack_fit <- function(O, y, w, fid) { ok <- colSums(is.finite(O)) == nrow(O); O <- O[, ok, drop = FALSE]; if (!ncol(O)) return(NULL)
  if (ncol(O) == 1) return(list(cols = colnames(O), a = 0, b = 1))
  L <- apply(O, 2, lg); m <- tryCatch(glmnet::cv.glmnet(L, y, family = "binomial", weights = w, alpha = 0, lower.limits = 0, foldid = as.integer(factor(fid))), error = function(e) NULL)
  if (is.null(m)) return(list(cols = colnames(O), a = 0, b = rep(1 / ncol(O), ncol(O))))
  cf <- as.numeric(coef(m, s = "lambda.min")); list(cols = colnames(O), a = cf[1], b = cf[-1]) }
stack_pred <- function(S, P) { if (is.null(S)) return(rep(NA_real_, nrow(P))); plogis(S$a + drop(apply(P[, S$cols, drop = FALSE], 2, lg) %*% S$b)) }

sdm_tab <- NULL; imp_tab <- NULL; pd_tab <- NULL; proj_tab <- NULL; soc_tab <- NULL
if (sdm_on) {
  t0 <- Sys.time(); alp_s <- which(s_ix %in% alp_ix)
  pd_rows <- if (length(alp_s) > CFG$sdm_pd_n) sample(alp_s, CFG$sdm_pd_n) else alp_s
  grid_of <- lapply(sdm_vars, function(v) seq(quantile(D[[v]], 0.02), quantile(D[[v]], 0.98), length.out = CFG$sdm_pd_grid)); names(grid_of) <- sdm_vars
  # the alpine units for the projections: every alpine sample of the SDM data, present and future predictors (future = the CHELSA climatologies of its coordinates)
  Dp <- ref_tech(D[alp_s, , drop = FALSE]); unit_p <- paste(cl_all[s_ix[alp_s]], rng_tab[s_ix[alp_s]], sep = " | ")
  fut_sets <- list(); novel <- list()
  if (!is.null(fut)) {
    key <- function(la, lo) sprintf("%.4f|%.4f", la, lo); fk <- key(fut$lat, fut$lon); sk <- key(env$lat[s_ix[alp_s]], env$lon[s_ix[alp_s]])
    clim_v <- sdm_vars[v_set == "Climate" & sdm_vars %in% names(fut)]
    for (sc in sort(unique(paste(fut$scenario, fut$period, sep = " ")))) {
      f <- fut[paste(fut$scenario, fut$period, sep = " ") == sc, , drop = FALSE]; m <- match(sk, fk[paste(fut$scenario, fut$period, sep = " ") == sc])
      Ef <- as.matrix(env[s_ix[alp_s], sdm_vars, drop = FALSE]); for (j in seq_len(ncol(Ef))) { x <- Ef[, j]; x[is.na(x)] <- mu_v[j]; Ef[, j] <- x }
      for (v in clim_v) { nv <- f[[v]][m]; Ef[!is.na(nv), v] <- nv[!is.na(nv)] }
      Zf <- zsc(as.data.frame(Ef)); Df <- Dp; for (v in sdm_vars) Df[[v]] <- Zf[, v]
      rngv <- apply(as.matrix(D[, clim_v, drop = FALSE]), 2, range); nov <- rowSums(sweep(Zf[, clim_v, drop = FALSE], 2, rngv[1, ], "<") | sweep(Zf[, clim_v, drop = FALSE], 2, rngv[2, ], ">")) > 0
      nov[is.na(m)] <- TRUE; fut_sets[[sc]] <- Df; novel[[sc]] <- nov
      message(sprintf("  %s: %d of %d alpine samples matched to the future climate; %.0f%% outside the training range of at least one climate variable", sc, sum(!is.na(m)), length(m), 100 * mean(nov)))
    }
  }
  soc_v <- grep(CFG$sdm_soc, sdm_vars, value = TRUE)[1]
  Dpd <- ref_tech(D[pd_rows, , drop = FALSE]); npd <- nrow(Dpd)
  Dpd_all <- lapply(setNames(sdm_vars, sdm_vars), function(v) { Dq <- Dpd[rep(seq_len(npd), CFG$sdm_pd_grid), , drop = FALSE]; Dq[[v]] <- rep(grid_of[[v]], each = npd); Dq })   # one data set per variable: every grid value x the alpine rows
  sdm_one <- function(k) {
    i <- sdm_otus[k]; y <- as.numeric(Pres[i, ]); o_id <- spec$otu[i]
    O <- matrix(NA_real_, length(y), length(CFG$sdm_learners), dimnames = list(NULL, CFG$sdm_learners))
    for (f in seq_len(CFG$sdm_folds)) { tr <- fold != f; te <- fold == f; if (length(unique(y[tr])) < 2) next
      for (ln in CFG$sdm_learners) { pf <- fit_safe(ln, D[tr, , drop = FALSE], y[tr], s_w[tr]); if (!is.null(pf)) O[te, ln] <- tryCatch(pf(D[te, , drop = FALSE]), error = function(e) NA_real_) } }
    S <- stack_fit(O, y, s_w, fold); if (is.null(S)) return(NULL)
    so <- rep(NA_real_, length(y)); for (f in seq_len(CFG$sdm_folds)) { tr <- fold != f; Sf <- stack_fit(O[tr, , drop = FALSE], y[tr], s_w[tr], fold[tr]); so[fold == f] <- stack_pred(Sf, O[fold == f, , drop = FALSE]) }   # the stack out of fold
    fits <- lapply(setNames(S$cols, S$cols), function(ln) fit_safe(ln, D, y, s_w)); fits <- fits[!vapply(fits, is.null, TRUE)]; S$cols <- intersect(S$cols, names(fits)); if (!length(S$cols)) return(NULL)
    if (length(S$b) != length(S$cols)) S <- stack_fit(O[, S$cols, drop = FALSE], y, s_w, fold)
    pr <- function(Dn) { P <- sapply(S$cols, function(ln) fits[[ln]](Dn)); if (is.null(dim(P))) P <- matrix(P, nrow = 1, dimnames = list(NULL, S$cols)); stack_pred(S, P) }
    a_full <- auc_of(y, pr(D))
    out <- list(); out$res <- data.frame(otu = o_id, presences = sum(y), clusters = ncl[i], auc_stack_cv = auc_of(y, so), tss_stack_cv = tss_of(y, so), auc_stack_train = a_full,
                             t(setNames(apply(O, 2, function(p) auc_of(y, p)), paste0("auc_cv_", colnames(O)))), t(setNames(S$b, paste0("w_", S$cols))[paste0("w_", CFG$sdm_learners)]), check.names = FALSE)
    # permutation importance (drop of the AUC of the stack on all samples; the mean of sdm_perm repeats)
    imp <- vapply(sdm_vars, function(v) mean(vapply(seq_len(CFG$sdm_perm), function(r) { Dq <- D; Dq[[v]] <- Dq[[v]][sample.int(nrow(Dq))]; a_full - auc_of(y, pr(Dq)) }, 1)), 1)
    out$imp <- data.frame(otu = o_id, variable = sdm_vars, set = v_set, importance = imp, share = pmax(imp, 0) / max(sum(pmax(imp, 0)), 1e-9))
    # partial dependence over the alpine samples (reference depth and strategy)
    out$pd <- bind_rows(lapply(sdm_vars, function(v) data.frame(otu = o_id, variable = v, z = grid_of[[v]], value = grid_of[[v]] * sd_v[[v]] + mu_v[[v]],
                                                                 p = as.numeric(tapply(pr(Dpd_all[[v]]), rep(seq_len(CFG$sdm_pd_grid), each = npd), mean)))))
    # projections over the alpine samples where the OTU occurs today (and all alpine samples)
    p0 <- pr(Dp); occ <- y[alp_s] == 1
    if (length(fut_sets)) out$proj <- bind_rows(lapply(names(fut_sets), function(sc) { p1 <- pr(fut_sets[[sc]]); ok <- !novel[[sc]]
      d <- p1 - p0; l2 <- log2((p1 + CFG$sdm_eps) / (p0 + CFG$sdm_eps))
      data.frame(otu = o_id, scenario = sub(" .*$", "", sc), period = sub("^.* ", "", sc), log2_occupied = median(l2[ok & occ]), log2_all = median(l2[ok]), change_occupied = median(d[ok & occ]), change_all = median(d[ok]), present_occupied = median(p0[ok & occ]),
                               share_units_decline = mean(tapply(d[ok], unit_p[ok], median) < 0), n_units = length(unique(unit_p[ok])), share_novel = mean(!ok)) }))
    # soil organic carbon what-if
    if (!is.na(soc_v)) out$soc <- bind_rows(lapply(CFG$sdm_soc_change, function(fc) { Dq <- Dp; raw_v <- Dq[[soc_v]] * sd_v[[soc_v]] + mu_v[[soc_v]]
      Dq[[soc_v]] <- (raw_v * (1 + fc) - mu_v[[soc_v]]) / sd_v[[soc_v]]                                  # soil organic carbon changed by fc (a share), everything else as today
      data.frame(otu = o_id, soc_change = fc, change_occupied = median(pr(Dq)[occ] - p0[occ])) }))
    out
  }
  # the OTUs in parallel (forked workers; the random forest then uses one thread each)
  nth <- max(1, CFG$nthreads); thr_rf <- CFG$nthreads; CFG$nthreads <- 1
  message(sprintf("Fitting %d SDMs on %d cores ...", length(sdm_otus), nth))
  chunks <- split(seq_along(sdm_otus), ceiling(seq_along(sdm_otus) / max(nth * 4, 1))); all_out <- list()
  for (ch in chunks) {
    oo <- if (nth > 1 && .Platform$OS.type == "unix") parallel::mclapply(ch, function(k) tryCatch(sdm_one(k), error = function(e) NULL), mc.cores = nth, mc.set.seed = TRUE) else lapply(ch, function(k) tryCatch(sdm_one(k), error = function(e) NULL))
    all_out <- c(all_out, oo); done <- length(all_out); ok_ <- Filter(Negate(is.null), all_out)
    message(sprintf("  %d of %d SDMs (%.1f min); stacked AUC (spatial CV) so far: median %.2f", done, length(sdm_otus), as.numeric(difftime(Sys.time(), t0, units = "mins")), median(vapply(ok_, function(o) o$res$auc_stack_cv, 1), na.rm = TRUE)))
  }
  CFG$nthreads <- thr_rf; all_out <- Filter(Negate(is.null), all_out)
  sdm_tab <- bind_rows(lapply(all_out, `[[`, "res")); imp_tab <- bind_rows(lapply(all_out, `[[`, "imp")); pd_tab <- bind_rows(lapply(all_out, `[[`, "pd")); proj_tab <- bind_rows(lapply(all_out, `[[`, "proj")); soc_tab <- bind_rows(lapply(all_out, `[[`, "soc"))
  if (nrow(sdm_tab)) {
    sdm_tab <- cbind(sdm_tab, spec[match(sdm_tab$otu, spec$otu), c("phylum", "class", "order", "family")])
    write.csv(sdm_tab, out_t("sdm_performance.csv"), row.names = FALSE); write.csv(imp_tab, out_t("sdm_importance.csv"), row.names = FALSE); write.csv(pd_tab, out_t("sdm_response_curves.csv"), row.names = FALSE)
    if (nrow(proj_tab)) write.csv(proj_tab, out_t("sdm_projections.csv"), row.names = FALSE); if (!is.null(soc_tab) && nrow(soc_tab)) write.csv(soc_tab, out_t("sdm_soc_whatif.csv"), row.names = FALSE)
    good_otu <- sdm_tab$otu[is.finite(sdm_tab$auc_stack_cv) & sdm_tab$auc_stack_cv >= CFG$sdm_min_auc]
    message(sprintf("SDMs: %d models; stacked AUC (spatial CV) median %.2f (learners: %s); %d with AUC >= %.2f are interpreted (importance, curves, projections)", nrow(sdm_tab), median(sdm_tab$auc_stack_cv, na.rm = TRUE),
                    paste(sprintf("%s %.2f", CFG$sdm_learners, vapply(paste0("auc_cv_", CFG$sdm_learners), function(cc) if (cc %in% names(sdm_tab)) median(sdm_tab[[cc]], na.rm = TRUE) else NA_real_, 1)), collapse = ", "), length(good_otu), CFG$sdm_min_auc))
    if (!length(good_otu)) { message("  no model reaches the AUC threshold: panels C-E use all models (flagged in the caption)"); good_otu <- sdm_tab$otu; sdm_weak <- TRUE } else sdm_weak <- FALSE
  } else sdm_on <- FALSE
}

# ---- panels C-E
sc_txt <- function(x) { x <- sub("ssp126", "SSP1-2.6", x); x <- sub("ssp370", "SSP3-7.0", x); sub("ssp585", "SSP5-8.5", x) }
var_lab <- function(v) { lab <- c(bio01 = "Mean annual temperature", bio02 = "Mean diurnal range", bio03 = "Isothermality", bio04 = "Temperature seasonality", bio05 = "Max. temp. warmest month", bio06 = "Min. temp. coldest month",
  bio07 = "Annual temperature range", bio08 = "Temp. wettest quarter", bio09 = "Temp. driest quarter", bio10 = "Temp. warmest quarter", bio11 = "Temp. coldest quarter", bio12 = "Annual precipitation", bio13 = "Precip. wettest month",
  bio14 = "Precip. driest month", bio15 = "Precipitation seasonality", bio16 = "Precip. wettest quarter", bio17 = "Precip. driest quarter", bio18 = "Precip. warmest quarter", bio19 = "Precip. coldest quarter",
  scd = "Snow cover days", fgd = "Growing season length", fcf = "Frost change frequency", phh2o_30cm_avg = "Soil pH", soc_30cm_avg = "Soil organic carbon", nitrogen_30cm_avg = "Soil nitrogen", cec_30cm_avg = "Cation exchange capacity",
  clay_30cm_avg = "Clay", sand_30cm_avg = "Sand", silt_30cm_avg = "Silt", bdod_30cm_avg = "Bulk density", elevation_m = "Elevation", slope_deg = "Slope", tpi_m = "Topographic position", roughness_m = "Roughness",
  aspect_northness = "Northness", aspect_eastness = "Eastness"); ifelse(v %in% names(lab), paste0(lab[v], " (", sub("_30cm_avg$", "", v), ")"), v) }
pC <- pD <- pE <- NULL
if (sdm_on) {
  ig <- imp_tab[imp_tab$otu %in% good_otu, ]; ig$phylum <- spec$phylum[match(ig$otu, spec$otu)]; ig$phylum[!nzchar(ig$phylum) | is.na(ig$phylum)] <- "(no phylum)"
  top_v <- ig %>% group_by(variable) %>% summarise(m = mean(share), .groups = "drop") %>% arrange(desc(m)) %>% head(CFG$sdm_top_vars)
  ph_top <- head(names(sort(table(ig$phylum[!duplicated(ig$otu)]), decreasing = TRUE)), CFG$sdm_heat_phyla); ig$ph <- ifelse(ig$phylum %in% ph_top, ig$phylum, "Other phyla")
  hm <- bind_rows(ig %>% filter(variable %in% top_v$variable) %>% group_by(variable, ph) %>% summarise(share = mean(share), n = n_distinct(otu), .groups = "drop"),
                  ig %>% filter(variable %in% top_v$variable) %>% group_by(variable) %>% summarise(share = mean(share), n = n_distinct(otu), .groups = "drop") %>% mutate(ph = "All specialists"))
  hm$variable <- factor(hm$variable, levels = rev(top_v$variable)); hm$ph <- factor(hm$ph, levels = c("All specialists", ph_top, if (any(ig$ph == "Other phyla")) "Other phyla"))
  n_ph <- ig %>% distinct(otu, ph) %>% count(ph); hm_lab <- setNames(sprintf("%s (%d)", n_ph$ph, n_ph$n), n_ph$ph); hm_lab["All specialists"] <- sprintf("All specialists (%d)", length(good_otu))
  pC <- ggplot(hm, aes(ph, variable, fill = 100 * share)) + geom_tile(colour = "white", linewidth = 0.4) + geom_text(aes(label = sprintf("%.0f", 100 * share)), size = 2.3, colour = ifelse(hm$share > 0.6 * max(hm$share), "white", "grey15")) +
    scale_fill_gradient(low = "#FBF3EC", high = "#8C2D04", name = "Importance\n(% of the\nmodel's total)") + scale_y_discrete(labels = function(v) var_lab(v)) + scale_x_discrete(labels = function(x) hm_lab[x]) +
    labs(x = NULL, y = NULL, title = "Critical variables") + theme_s + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7), axis.text.y = element_text(size = 7), panel.grid = element_blank(), legend.position = "bottom", legend.key.width = unit(0.3, "in"), legend.key.height = unit(0.12, "in"), legend.title = element_text(size = 7), legend.text = element_text(size = 6.5))
  # D: the response curves of the top variables (the stack, relative to each OTU's maximum), with today's alpine conditions and their future position underneath
  vD <- head(as.character(top_v$variable), CFG$sdm_curve_vars); pdg <- pd_tab[pd_tab$otu %in% good_otu & pd_tab$variable %in% vD, ]
  pdg <- pdg %>% group_by(otu, variable) %>% mutate(rel = p / max(p)) %>% ungroup(); pdm <- pdg %>% group_by(variable, value) %>% summarise(rel = median(rel), .groups = "drop")
  raw_alp <- as.matrix(env[s_ix[alp_s], vD, drop = FALSE])
  sh <- bind_rows(lapply(vD, function(v) data.frame(variable = v, what = "Today", x = raw_alp[, v])))
  if (length(fut_sets)) { pick <- intersect(CFG$sdm_show_scen, names(fut_sets))
    vDc <- vD[vD %in% clim_v]                                                                          # only climate moves in the projections
    if (length(vDc)) sh <- bind_rows(sh, bind_rows(lapply(pick, function(sc) bind_rows(lapply(vDc, function(v) data.frame(variable = v, what = sc_txt(sc), x = fut_sets[[sc]][[v]] * sd_v[[v]] + mu_v[[v]])))))) }
  sh <- sh %>% filter(is.finite(x)) %>% group_by(variable, what) %>% summarise(lo = quantile(x, 0.25), med = median(x), hi = quantile(x, 0.75), .groups = "drop")
  wl <- c("Today", sc_txt(intersect(CFG$sdm_show_scen, names(fut_sets)))); sh$what <- factor(sh$what, levels = wl); sh$y <- -0.1 - 0.09 * (as.integer(sh$what) - 1)
  wcol <- setNames(c("grey15", "#3B7DBF", "#C0392B", "#E08E2B")[seq_along(wl)], wl)
  lab_D <- setNames(var_lab(vD), vD); sh <- sh[!is.na(sh$what), ]; pdg$variable <- factor(pdg$variable, levels = vD); pdm$variable <- factor(pdm$variable, levels = vD); sh$variable <- factor(sh$variable, levels = vD)
  # the alpine sites on the median curve: today and under the scenarios of sdm_show_scen (climate variables move, the others stay)
  site_n <- min(length(alp_s), 250); site_i <- sample(seq_along(alp_s), site_n)
  on_curve <- bind_rows(lapply(vD, function(v) { cm <- pdm[pdm$variable == v, ]; cm <- cm[order(cm$value), ]
    bind_rows(lapply(wl, function(w) { x <- if (w == "Today") raw_alp[site_i, v] else { sc <- intersect(CFG$sdm_show_scen, names(fut_sets))[match(w, sc_txt(intersect(CFG$sdm_show_scen, names(fut_sets))))]
        if (v %in% clim_v && !is.na(sc)) fut_sets[[sc]][[v]][site_i] * sd_v[[v]] + mu_v[[v]] else NULL }
      if (is.null(x)) return(NULL); x <- x[is.finite(x)]; data.frame(variable = v, what = w, value = x, rel = approx(cm$value, cm$rel, xout = x, rule = 2)$y) })) }))
  on_curve$what <- factor(on_curve$what, levels = wl); on_curve$variable <- factor(on_curve$variable, levels = vD)
  pD <- ggplot() + geom_line(data = pdg, aes(value, rel, group = otu), colour = "grey70", linewidth = 0.25, alpha = 0.6) + geom_line(data = pdm, aes(value, rel), colour = "black", linewidth = 1) +
    geom_point(data = on_curve, aes(value, rel, colour = what), size = 0.7, alpha = 0.45, position = position_jitter(width = 0, height = 0.012, seed = 1)) +
    geom_segment(data = sh, aes(x = lo, xend = hi, y = y, yend = y, colour = what), linewidth = 2.2, lineend = "round") + geom_point(data = sh, aes(med, y, colour = what), size = 1.6, shape = 21, fill = "white", stroke = 0.8) +
    facet_wrap(~ variable, scales = "free_x", labeller = labeller(variable = lab_D), ncol = 2) + scale_colour_manual(values = wcol, name = "Alpine sites (interquartile range, median)") +
    scale_y_continuous(breaks = c(0, 0.5, 1), limits = c(min(sh$y) - 0.06, 1.02)) + labs(x = NULL, y = "Suitability (relative to its maximum)", title = "Response curves of the top variables") +
    theme_s + theme(legend.position = "bottom", legend.text = element_text(size = 7), legend.title = element_text(size = 7.5), strip.text = element_text(size = 7.5)) + guides(colour = guide_legend(nrow = 1))
  # E: projected change in suitability where the OTUs occur today
  if (!is.null(proj_tab) && nrow(proj_tab)) {
    pe <- proj_tab[proj_tab$otu %in% good_otu, ]; pe$phylum <- spec$phylum[match(pe$otu, spec$otu)]; pe$ph <- ifelse(pe$phylum %in% ph_top, pe$phylum, "Other phyla")
    sc_lab <- c(ssp126 = "SSP1-2.6", ssp245 = "SSP2-4.5", ssp370 = "SSP3-7.0", ssp585 = "SSP5-8.5"); pe$scen <- factor(ifelse(pe$scenario %in% names(sc_lab), sc_lab[pe$scenario], pe$scenario), levels = intersect(sc_lab, unique(ifelse(pe$scenario %in% names(sc_lab), sc_lab[pe$scenario], pe$scenario))))
    sign_p <- function(x) { x <- x[is.finite(x) & x != 0]; if (length(x) < 3) return(NA_real_); binom.test(sum(x < 0), length(x), 0.5)$p.value }
    stars <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ""))))
    dec <- pe %>% group_by(period, scen) %>% summarise(share = mean(log2_occupied < 0, na.rm = TRUE), p = sign_p(log2_occupied), y = max(log2_occupied, na.rm = TRUE), n = sum(is.finite(log2_occupied)), .groups = "drop") %>%
      mutate(lab = sprintf("%.0f%%%s", 100 * share, stars(p)))
    write.csv(bind_rows(dec %>% mutate(phylum = "All specialists"), pe %>% group_by(period, scen, phylum) %>% summarise(share = mean(log2_occupied < 0, na.rm = TRUE), p = sign_p(log2_occupied), n = sum(is.finite(log2_occupied)),
              median_log2 = median(log2_occupied, na.rm = TRUE), .groups = "drop")) %>% select(-any_of(c("y", "lab"))), out_t("sdm_projection_sign_tests.csv"), row.names = FALSE)
    pE <- ggplot(pe, aes(scen, log2_occupied)) + geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) + geom_boxplot(outlier.shape = NA, width = 0.55, fill = "grey95", linewidth = 0.35) +
      geom_jitter(aes(colour = ph), width = 0.15, height = 0, size = 0.9, alpha = 0.8) + geom_text(data = dec, aes(scen, y, label = lab), vjust = -0.6, size = 2.5, colour = "grey25") +
      facet_wrap(~ period, nrow = 1) + scale_colour_manual(values = c(pal, `Other phyla` = "grey55"), guide = "none") + scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
      labs(x = NULL, y = "log2(future / today suitability)\nwhere the OTU occurs today", title = "Projected change in suitability") + theme_s + theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 7.5), strip.text = element_text(size = 7.5))
  }
}

## ---- 7. Figures ----------------------------------------------------------------------------------------------------------------------------------------------
# Supplementary: season and soil depth (the former panel C)
cap_s <- paste("Supplementary Figure. Partial effect of the day of the year (cyclic; southern hemisphere shifted by half a year) and of the soil depth on the CLR abundance of the alpine specialists of each phylum (parts of the composition: specialists of the phyla shown, other specialists, all other reads; colours as in Figure 6A) and of all specialists together (2-part log ratio; another scale), GAMs on alpine samples with sequencing strategy, log10 depth, unmapped share, coordinates and a random cluster effect (at most", CFG$max_per_cluster, "samples per cluster).")
cls <- strwrap(cap_s, 200); png(file.path(out_folder, "figS_specialists_season_depth.png"), width = 14, height = 6 + 0.17 * length(cls), units = "in", res = 300)
grid.newpage(); pushViewport(viewport(layout = grid.layout(3, 2, heights = unit.c(unit(1, "null"), unit(0.42, "in"), unit(0.17 * length(cls) + 0.2, "in")))))
print(pSeas, vp = viewport(layout.pos.row = 1, layout.pos.col = 1)); print(pDep, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
if (!is.null(leg_grob)) { pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1:2)); grid.draw(leg_grob); popViewport() }
pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 1:2)); grid.text(paste(cls, collapse = "\n"), x = 0.01, just = "left", gp = gpar(fontsize = 9)); popViewport(2); dev.off()

# A: CIRCULAR tree of ALL the alpine specialists (domain > phylum > class > order > family > OTU), branches and outer band coloured by phylum; ring: the projected log2 change of
# suitability (sdm_proj_show; grey: not modelled); around the circle: the classes (number of specialists; * enriched in specialists vs all tested OTUs, Fisher, FDR < 0.05)
rk5 <- c("domain", "phylum", "class", "order", "family")
cls_e <- tested %>% mutate(cl = ifelse(nzchar(class), paste(phylum, class, sep = "|"), NA)) %>% filter(!is.na(cl)) %>% group_by(cl, phylum, class) %>% summarise(n_spec = sum(is_spec), n_otus = n(), .groups = "drop") %>% as.data.frame()
ts_ <- sum(cls_e$n_spec); to_ <- sum(cls_e$n_otus)
cls_e$p <- mapply(function(a, n) fisher.test(matrix(c(a, n - a, ts_ - a, (to_ - n) - (ts_ - a)), 2), alternative = "greater")$p.value, cls_e$n_spec, cls_e$n_otus); cls_e$fdr <- p.adjust(cls_e$p, "BH")
cls_e$expected <- cls_e$n_otus * ts_ / to_; write.csv(cls_e[order(cls_e$p), ], out_t("class_enrichment.csv"), row.names = FALSE)
circ_tree <- function() {
  ct <- spec; for (k in 1:5) { pk <- ct[[rk5[k]]]; ct[[paste0("p", k)]] <- ifelse(nzchar(pk), pk, paste0("(no ", rk5[k], ")")) }
  for (k in 1:5) ct[[paste0("k", k)]] <- do.call(paste, c(lapply(seq_len(k), function(j) ct[[paste0("p", j)]]), sep = "|"))
  ct <- ct[order(ct$k5, ct$otu), ]; NT <- nrow(ct); ct$ty <- seq_len(NT); ct$phy <- ifelse(nzchar(ct$phylum), ct$phylum, "(no phylum)")
  child <- data.frame(y = ct$ty, parent = ct$k5, phy = ct$phy, stringsAsFactors = FALSE); vseg <- list(); hseg <- list()
  for (d in 5:1) { nd <- child %>% group_by(parent) %>% summarise(ymin = min(y), ymax = max(y), yn = mean(y), phy = first(phy), .groups = "drop")
    vseg[[d]] <- data.frame(x = d, ymin = nd$ymin, ymax = nd$ymax, phy = nd$phy); hseg[[d]] <- data.frame(x = d, xend = d + 1, y = child$y, phy = child$phy)
    if (d > 1) child <- data.frame(y = nd$yn, parent = ct[[paste0("k", d - 1)]][match(nd$parent, ct[[paste0("k", d)]])], phy = nd$phy, stringsAsFactors = FALSE) else root <- nd }
  vseg <- bind_rows(vseg); hseg <- bind_rows(hseg); hseg0 <- data.frame(x = 0.3, xend = 1, y = root$yn); vseg0 <- if (nrow(root) > 1) data.frame(x = 0.3, ymin = min(root$yn), ymax = max(root$yn)) else NULL
  ph_band <- ct %>% group_by(phy) %>% summarise(ymin = min(ty) - 0.5, ymax = max(ty) + 0.5, .groups = "drop")
  pr_ <- if (!is.null(proj_tab) && nrow(proj_tab)) proj_tab[paste(proj_tab$scenario, proj_tab$period) == CFG$sdm_proj_show, ] else NULL
  ring <- data.frame(y = ct$ty, v = if (!is.null(pr_)) pr_$log2_occupied[match(ct$otu, pr_$otu)] else NA_real_)
  lim <- max(0.5, quantile(abs(ring$v), 0.98, na.rm = TRUE))
  YT <- NT * 1.05; cl_lab <- ct %>% group_by(p2, p3) %>% summarise(y = mean(ty), n = n(), .groups = "drop")
  e <- cls_e[match(paste(cl_lab$p2, cl_lab$p3, sep = "|"), cls_e$cl), ]; cl_lab$lab <- sprintf("%s (%d)%s", cl_lab$p3, cl_lab$n, ifelse(!is.na(e$fdr) & e$fdr < 0.05, " *", ""))
  cl_lab$ang <- 90 - 360 * (cl_lab$y - 0.5) / YT; cl_lab$hj <- ifelse(cl_lab$ang < -90, 1, 0); cl_lab$ang <- ifelse(cl_lab$ang < -90, cl_lab$ang + 180, cl_lab$ang)
  r_a <- 6.6; r_b <- 7.25; r_l <- 7.6; r_ph <- 10.2
  # the phylum names around the circle (outside the class names), tangential, in the phylum colour: no legend needed
  ph_lab <- ph_band %>% mutate(y = (ymin + ymax) / 2, n = ymax - ymin) %>% filter(n >= max(1, NT / 60))
  ph_lab$ang <- -360 * (ph_lab$y - 0.5) / YT; ph_lab$ang <- ifelse(ph_lab$ang < -90 & ph_lab$ang > -270, ph_lab$ang + 180, ph_lab$ang)
  ggplot() + geom_segment(data = vseg, aes(x = x, xend = x, y = ymin, yend = ymax, colour = phy), linewidth = 0.35) +
    geom_segment(data = hseg, aes(x = x, xend = xend, y = y, yend = y, colour = phy), linewidth = ifelse(hseg$x == 5, 0.2, 0.35)) +
    geom_segment(data = hseg0, aes(x = x, xend = xend, y = y, yend = y), colour = "grey40", linewidth = 0.35) +
    (if (!is.null(vseg0)) geom_segment(data = vseg0, aes(x = x, xend = x, y = ymin, yend = ymax), colour = "grey40", linewidth = 0.35) else NULL) +
    geom_tile(data = ring, aes(x = r_a, y = y, fill = v), width = 0.7, height = 1, colour = "white", linewidth = 0.1) +
    geom_rect(data = ph_band, aes(xmin = r_b - 0.15, xmax = r_b + 0.15, ymin = ymin, ymax = ymax), fill = unname(pal[ph_band$phy]), colour = NA) +
    geom_text(data = cl_lab, aes(x = r_l, y = y, label = lab, angle = ang, hjust = hj), size = 2.5) +
    geom_text(data = ph_lab, aes(x = r_ph, y = y, label = phy, angle = ang), size = 3.1, fontface = "bold", colour = unname(pal[ph_lab$phy])) +
    scale_colour_manual(values = pal, guide = "none") +
    scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC", midpoint = 0, limits = c(-lim, lim), oob = scales::squish, na.value = "grey85",
                         name = paste0("Projected log2 change of suitability, ", sc_txt(CFG$sdm_proj_show), " (grey: not modelled)"), guide = guide_colourbar(barwidth = 10, barheight = 0.6, title.position = "top", direction = "horizontal")) +
    scale_y_continuous(limits = c(0.5, YT + 0.5), expand = c(0, 0)) + scale_x_continuous(limits = c(-0.6, 10.8), expand = c(0, 0)) +
    labs(title = sprintf("Taxonomy of the %d alpine specialist OTUs", NT)) + coord_polar(theta = "y", clip = "off") + theme_void(base_size = 10) +
    theme(legend.position = "bottom", legend.box = "vertical", legend.title = element_text(size = 8.5), legend.text = element_text(size = 7.5), plot.title = element_text(face = "bold", size = 11), plot.margin = margin(18, 6, 6, 6))
}
pA <- circ_tree()
# Figure 6
sc_txt <- function(x) { x <- sub("ssp126", "SSP1-2.6", x); x <- sub("ssp370", "SSP3-7.0", x); sub("ssp585", "SSP5-8.5", x) }
sdm_cap <- if (sdm_on) sprintf(paste0("C-E: species distribution models of the %d specialists with at least %d presences in %d clusters and %d BioProjects (presence / absence in %d alpine and lowland samples, at most %d per cluster, each cluster weighted equally; predictors: %d climate (CHELSA annual variables), soil and terrain variables (elevation left out: it stands in for climate and cannot change in the projections) after a correlation filter, |r| <= %.1f; log10 sequencing depth and the sequencing strategy as detection covariates, predictions at the median alpine depth and the amplicon strategy). ",
  "Learners: %s, stacked by a ridge regression with non-negative weights on the logit of their out-of-fold predictions; %d-fold spatial-block cross-validation (blocks: mountain ranges for alpine samples, 5-degree cells for lowland samples). Stacked AUC out of fold: median %.2f; %d models with AUC >= %.2f are shown%s. ",
  "C: permutation importance (drop of the AUC when a variable is shuffled, as %% of the model's total), mean over the specialists of each phylum (number of OTUs in brackets). ",
  "D: response curves (partial dependence of the stack over the alpine samples, relative to each OTU's maximum; grey: OTUs, black: median) of the %d most important variables; dots: 250 alpine sites placed on the median curve, bars underneath: their interquartile range and median, today%s. ",
  "E: %s"),
  nrow(sdm_tab), CFG$sdm_min_presences, CFG$sdm_min_clusters, CFG$sdm_min_bioprojects, length(s_ix), CFG$sdm_max_per_cluster, sum(v_set == "Climate"), CFG$sdm_max_cor, paste(CFG$sdm_learners, collapse = ", "), CFG$sdm_folds,
  median(sdm_tab$auc_stack_cv, na.rm = TRUE), length(good_otu), CFG$sdm_min_auc, if (sdm_weak) " (none reached the threshold: all models are shown)" else "", length(vD),
  if (length(fut_sets)) paste0(" and under ", paste(sc_txt(intersect(CFG$sdm_show_scen, names(fut_sets))), collapse = " and "), " (soil and terrain unchanged)") else "",
  if (!is.null(pE)) "projected change in suitability (stack) between today and the CHELSA v2.1 climatologies (median of 5 GCMs: GFDL-ESM4, IPSL-CM6A-LR, MPI-ESM1-2-HR, MRI-ESM2-0, UKESM1-0-LL) of 2041-2070 and 2071-2100, soil and terrain held at today's values, as log2(future / today suitability, +0.01), median over the alpine samples where each OTU occurs today; one dot per OTU (colours: phyla as in A); numbers: share of the OTUs declining, with a two-sided sign test (*** p < 0.001, ** p < 0.01, * p < 0.05; per phylum: tables/sdm_projection_sign_tests.csv); alpine sites whose future climate lies outside the range of the training data are left out (tables/sdm_projections.csv). A soil organic carbon what-if (-20% / +20%) is in tables/sdm_soc_whatif.csv." else "no future climate file: no projections.") else ""
cap <- sprintf(paste0("Figure 6. Alpine specialist OTUs (%d of %d eligible OTUs, i.e. present in at least %.0f%% of the alpine units and in at least %d alpine clusters, %d BioProjects and %d mountain ranges). Specialist: an alpine indicator by occurrence (random draws of one sample per unit, a cluster split by mountain range or 5-degree cell, as many lowland as alpine units, %d draws): at least %.0f%% of its occurrences in alpine units and an indicator value (specificity x fidelity; Dufrene & Legendre 1997) above chance (permutation of the group labels within sequencing strategies, p <= %.2f), in at least %.0f%% of the draws; niche breadth and marginality are given in tables/otu_niche_breadth.csv. ",
                      "A: circular taxonomic tree of all %d alpine specialist OTUs (domain, phylum, class, order, family, OTU; branches and outer band coloured by phylum, phyla named around the circle); ring: the projected log2 change of suitability of each OTU (E, %s; grey: not modelled); around the circle: the classes (number of specialists; * enriched in specialists relative to all tested OTUs, one-sided Fisher test, FDR < 0.05; tables/class_enrichment.csv, family level: tables/family_enrichment.csv). ",
                      "B: one dot per mountain range (colour: the estimated number of alpine specialist OTUs per sample at the same sequencing depth, share of unmapped reads and sequencing strategy (amplicon); size: number of clusters; grey open circle: a range with too few clusters, i.e. independent studies, for an estimate) and the number of continents where the OTUs occur (alpine specialists vs the other alpine OTUs). B, right: the estimated number of alpine specialist OTUs per sample for every mountain range with at least a few clusters (number of clusters and the mean share of the reads from specialists over all samples in brackets; filled: expected number at the median alpine sequencing depth and share of unmapped reads, for the most frequent sequencing strategy, from a negative binomial GAM with a random cluster effect, 95%% interval; open: raw mean; green: lowland reference, non-alpine samples more than 20 km from an alpine area; the perialpine reference, within 20 km, is in the tables). Season and soil depth: Supplementary Figure. "),
               nrow(spec), sum(eligible), 100 * CFG$min_occ_alpine, CFG$spread_clusters, CFG$spread_bioprojects, CFG$spread_ranges, CFG$n_draws, 100 * CFG$spec_min, CFG$p_cut, 100 * CFG$min_draw_frac, nrow(spec), sc_txt(CFG$sdm_proj_show))
cap <- paste0(cap, gsub("%", "%%", sdm_cap, fixed = TRUE)); cap <- gsub("%%", "%", cap, fixed = TRUE)
cl_ <- strwrap(cap, 250); H <- 12
# the right block: 12 equal columns; top row: the map (6), the continents (2) and the mountain ranges (4); bottom row: importance (4), response curves (5), projections (3)
NEST <- function() grid.layout(2, 12, widths = unit(rep(1, 12), "null"), heights = unit(c(1, 1.25), "null"))
png(file.path(out_folder, "fig6_alpine_specialist_otus.png"), width = 22, height = H + 0.17 * length(cl_), units = "in", res = 300)
grid.newpage(); pushViewport(viewport(layout = grid.layout(2, 2, widths = unit(c(7.4, 11.5), "null"), heights = unit.c(unit(1, "null"), unit(0.17 * length(cl_) + 0.2, "in")))))
print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2)); pushViewport(viewport(layout = NEST()))
print(pMap, vp = viewport(layout.pos.row = 1, layout.pos.col = 1:6)); print(pCont, vp = viewport(layout.pos.row = 1, layout.pos.col = 7:8)); print(pRng, vp = viewport(layout.pos.row = 1, layout.pos.col = 9:12))
blank <- function(txt) ggplot() + annotate("text", x = 0, y = 0, label = txt, size = 3.2, colour = "grey30") + theme_void()
print(if (!is.null(pC)) pC else blank("No species distribution model (too few presences)"), vp = viewport(layout.pos.row = 2, layout.pos.col = 1:4))
print(if (!is.null(pD)) pD else blank(""), vp = viewport(layout.pos.row = 2, layout.pos.col = 5:9)); print(if (!is.null(pE)) pE else blank(if (sdm_on) "No future climate file: no projections" else ""), vp = viewport(layout.pos.row = 2, layout.pos.col = 10:12))
popViewport(2)
tag <- function(txt, vp) grid.text(txt, x = unit(0.05, "in"), y = unit(1, "npc") - unit(0.12, "in"), just = c("left", "top"), gp = gpar(fontsize = 17, fontface = "bold"), vp = vp)
tag("A", viewport(layout.pos.row = 1, layout.pos.col = 1)); pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2)); pushViewport(viewport(layout = NEST()))
tag("B", viewport(layout.pos.row = 1, layout.pos.col = 1)); tag("C", viewport(layout.pos.row = 2, layout.pos.col = 1)); tag("D", viewport(layout.pos.row = 2, layout.pos.col = 5)); tag("E", viewport(layout.pos.row = 2, layout.pos.col = 10)); popViewport(2)
pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1:2)); grid.text(paste(cl_, collapse = "\n"), x = 0.01, just = "left", gp = gpar(fontsize = 9)); popViewport(2); dev.off()
message("Done. Outputs in ", out_folder)
writeLines(capture.output(sessionInfo()), file.path(out_folder, "sessionInfo.txt"))
file.create(file.path(out_folder, ".done"))   # flag file for Snakemake
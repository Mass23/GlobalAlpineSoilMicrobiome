#!/usr/bin/env Rscript
# =============================================================================
# 1_alpha_overview.R  --  Figure 1
#   A (top, full width) : world map of all samples, lowland (green) / alpine (blue; drawn on top)
#   B (middle left)     : observed OTUs vs sequencing depth, GAM fit per group, adjusted for
#                         space (sos spline); tests of alpine vs lowland (level and curve shape)
#   C (middle right)    : alpine vs lowland boxplots of Shannon, total reads (log10) and the
#                         proportion of unmapped reads, with Wilcoxon rank-sum tests
#   D (bottom left)     : richness and Shannon vs the proportion of unmapped reads (GAM, per group)
#   E (bottom right)    : alpine-vs-lowland difference in richness and Shannon with and without
#                         adjusting for the unmapped proportion: does it explain the discrepancy?
#   THREE GROUPS (v2026-12-21): Lowland, Perialpine (non-alpine, within 20 km of an alpine polygon) and Alpine, from the column perialpine_alpine
#   (microbeatlas_filter_data.R; without it: two groups, from Alpine). Lowland is the reference: every test is alpine vs lowland and perialpine vs lowland.
#   All GAMs (B, D, E) have the SEQUENCING STRATEGY (AMPLICON / WGS, column `strategy`) as a fixed effect; B and D show the curves of the most
#   frequent strategy, E compares every alpine sample with itself as lowland (same strategy). C (raw distributions) is not adjusted.
#
# Input : <data_folder>/sample_data_filtered.tsv  (microbeatlas_filter_data.R; with the column `strategy`)
# Output: <out_folder>/fig1_alpha_overview.png, model reports, test tables, panel objects
# Usage : Rscript 1_alpha_overview.R [sample_table] [out_folder]
#         Snakemake passes the exact paths (all file names are defined in the Snakefile only)
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(mgcv)
  library(maps)
  library(grid)
})

## ---- 0. Folders and configuration --------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
# Snakemake passes: args[1] = sample table (TSV), args[2] = output folder. The defaults are for running by hand.
data_folder  <- "/home/renku/work/epfl-altshuler/GlobalAlpineSoilMicrobiome/data"
sample_table <- if (length(args) >= 1) as.character(args[1]) else file.path(data_folder, "sample_data_filtered.tsv")
out_folder   <- if (length(args) >= 2) as.character(args[2]) else file.path(dirname(data_folder), "results", "1_alpha_overview")
dir.create(out_folder, recursive = TRUE, showWarnings = FALSE)

CFG <- list(
  alpha_file  = sample_table,
  map_ylim    = c(-60, 83),     # latitude window of the map (Antarctica is cut by default)
  pt_size     = c(Lowland = 0.7,  Perialpine = 0.9, Alpine = 1.9),    # map point sizes (mm-ish; the map is printed 13 in wide: the alpine dots must read online)
  pt_alpha    = c(Lowland = 0.4,  Perialpine = 0.6, Alpine = 0.9),    # map point transparencies
  pt_halo     = 0.6,            # a white ring of this extra size around the alpine dots (0 = none): they stay visible over the lowland dots
  map_boxes   = TRUE,           # a box per continent on the map: samples, sequencing strategies and the main mountain ranges of the alpine samples
  box_n_ranges = 5,             # mountain ranges named per box (the most alpine clusters)
  gmba_path   = file.path(data_folder, "GMBA"),   # GMBA Mountain Inventory v2 (as in script 3): the mountain range of every alpine sample, for the boxes
  range_level = NA,             # as in script 3: NA = the ranges of the column Select_300
  range_max_km = 50,            # as in script 3: an alpine sample outside every polygon goes to the nearest one closer than this (km)
  depth_xmax  = 5e5,            # panel B: x axis is cut here (reads)
  log_y       = TRUE,           # panel B: log10 y axis for observed OTUs
  k_space     = 60,             # basis dimension of the sos spatial spline
  k_smooth    = 5,              # basis dimension of every 1-D smooth: small = smooth curves
  bs_smooth   = "ts",           # thin plate spline WITH shrinkage (the null space is penalised too)
  select      = FALSE,          # TRUE would add a second shrinkage penalty on top of "ts"
  thin_m      = 100,            # a LOCATION = samples within this radius (metres)
  cluster_re    = TRUE,           # ONE random intercept per cluster (column cluster_id from microbeatlas_filter_data.R: samples that share a
                                  #   BioProject or lie within thin_m metres of each other, directly or through a chain of such samples)
  min_cluster_n = 5,              # clusters with fewer samples (in the model data) share ONE level, as do samples without a cluster_id
  thin_alpine   = FALSE,          # thin a group to one random sample per location BEFORE modelling (cheaper, but discards samples): alpine ...
  thin_lowland  = TRUE,           # ... and lowland (data-rich: thinning costs little)
  thin_perialpine = TRUE,         # ... and perialpine
  max_re_levels = 3000,           # safety: the random effect may have at most this many levels (the cost grows steeply with the levels)
  n_plot_lowland = 20000,       # lowland points drawn behind the GAM curves (plot only)
  fig_width   = 13,             # inches
  row_heights = c(7.8, 4.2, 3.8), # inches: map (with the bands of the continent boxes) | B, C | D, E
  nthreads    = 4,
  cols        = c(Lowland = "#7C9885", Perialpine = "#4FA3A5", Alpine = "#2B6CB0")   # greyish green, teal, blue
)
set.seed(1)

# Spatial thinning: keep one randomly chosen sample per `radius_m` metres (greedy, in random order; radius 0 = distinct coordinates
# only). Exact great-circle neighbourhoods (3D coordinates, a hash of cells of the radius size).
thin_sites <- function(lat, lon, radius_m, n_max = Inf) {
  n <- length(lat); ord <- sample.int(n); r <- max(radius_m, 0); cell <- max(r, 1); R <- 6371008.8
  la <- lat * pi / 180; lo <- lon * pi / 180
  X <- R * cos(la) * cos(lo); Y <- R * cos(la) * sin(lo); Z <- R * sin(la)
  cx <- floor(X / cell); cy <- floor(Y / cell); cz <- floor(Z / cell)
  off <- 2^17; key <- function(a, b, c) sprintf("%.0f", (a + off) + 2^19 * (b + off) + 2^38 * (c + off))
  nb <- as.matrix(expand.grid(-1:1, -1:1, -1:1))
  seen <- new.env(hash = TRUE, parent = emptyenv()); keep <- integer(0)
  for (i in ord) {
    js <- unlist(mget(key(cx[i] + nb[, 1], cy[i] + nb[, 2], cz[i] + nb[, 3]), envir = seen, ifnotfound = list(NULL)), use.names = FALSE)
    if (length(js) && any((X[js] - X[i])^2 + (Y[js] - Y[i])^2 + (Z[js] - Z[i])^2 <= r^2)) next
    k <- key(cx[i], cy[i], cz[i]); seen[[k]] <- c(seen[[k]], i); keep[length(keep) + 1L] <- i
    if (length(keep) >= n_max) break
  }
  keep
}
# Location clusters: samples within `radius_m` metres of an earlier one share its cluster. Returns an integer cluster id per sample.
cluster_sites <- function(lat, lon, radius_m) {
  n <- length(lat); r <- max(radius_m, 0); cell <- max(r, 1); R <- 6371008.8
  la <- lat * pi / 180; lo <- lon * pi / 180
  X <- R * cos(la) * cos(lo); Y <- R * cos(la) * sin(lo); Z <- R * sin(la)
  cx <- floor(X / cell); cy <- floor(Y / cell); cz <- floor(Z / cell)
  off <- 2^17; key <- function(a, b, c) sprintf("%.0f", (a + off) + 2^19 * (b + off) + 2^38 * (c + off))
  nb <- as.matrix(expand.grid(-1:1, -1:1, -1:1))
  seen <- new.env(hash = TRUE, parent = emptyenv()); id <- integer(n); k <- 0L
  for (i in seq_len(n)) {
    js <- unlist(mget(key(cx[i] + nb[, 1], cy[i] + nb[, 2], cz[i] + nb[, 3]), envir = seen, ifnotfound = list(NULL)), use.names = FALSE)
    if (length(js)) {
      d2 <- (X[js] - X[i])^2 + (Y[js] - Y[i])^2 + (Z[js] - Z[i])^2; j <- which.min(d2)
      if (d2[j] <= r^2) { id[i] <- id[js[j]]; next }
    }
    k <- k + 1L; id[i] <- k; kk <- key(cx[i], cy[i], cz[i]); seen[[kk]] <- c(seen[[kk]], i)
  }
  id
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

# The group of every sample: Lowland / Perialpine / Alpine from perialpine_alpine (written by microbeatlas_filter_data.R), else Lowland / Alpine from Alpine
group3_of <- function(tab) {
  if ("perialpine_alpine" %in% names(tab)) g <- as.character(tab$perialpine_alpine) else {
    message("NOTE: no column perialpine_alpine in the sample table: two groups (Lowland / Alpine)"); g <- as.character(tab$Alpine) }
  factor(g, levels = c("Lowland", "Perialpine", "Alpine"))
}
GRP_LAB <- c(Alpine = "alpine", Perialpine = "perialpine")

## ---- 1. Data -------------------------------------------------------------------
# The sample table is a TSV without quoting (its text fields contain commas): read it with quote = "" so that
# a stray double quote cannot swallow the following lines; fill = FALSE makes a misaligned row an error.
read_sample_table <- function(path)
  read.delim(path, quote = "", comment.char = "", stringsAsFactors = FALSE, check.names = FALSE, fill = FALSE)

# ---- MAIN vs SI (v2026-12-22): by default the main figures compare alpine with lowland and leave the perialpine samples out;
# with the environment variable PERIALPINE=si (set by the Snakemake rules analysis_step_*_si) the three-group version is made for the SI.
THREE_GROUPS <- identical(toupper(Sys.getenv("PERIALPINE", "main")), "SI")
drop_perialpine <- function(tab) {
  if (THREE_GROUPS || !"perialpine_alpine" %in% names(tab)) return(tab)
  keep <- is.na(tab$perialpine_alpine) | tab$perialpine_alpine != "Perialpine"
  message(sprintf("Main figure: alpine vs lowland, %d perialpine samples left out (PERIALPINE=si for the three-group SI version)", sum(!keep)))
  tab[keep, , drop = FALSE]
}
raw <- read_sample_table(CFG$alpha_file)
raw <- drop_perialpine(raw)
required <- c("Longitude", "Latitude", "Alpine", "alpha_total_n_reads", "alpha_n_otus",
              "alpha_shannon", "total_raw_counts", "unmapped_raw_counts")
missing_cols <- setdiff(required, names(raw))
if (length(missing_cols)) stop("Missing columns in ", CFG$alpha_file, ": ",
                               paste(missing_cols, collapse = ", "))

d <- raw %>%
  mutate(
    Alpine        = group3_of(raw),            # Lowland / Perialpine / Alpine (the name `Alpine` is kept: it is the group factor)
    lon           = Longitude,
    lat           = Latitude,
    reads         = alpha_total_n_reads,       # mapped reads = depth behind the alpha metrics
    log10_reads   = log10(reads),
    richness      = alpha_n_otus,
    shannon       = alpha_shannon,
    unmapped_prop = unmapped_raw_counts / total_raw_counts,
    strategy      = strategy_of(raw)
  ) %>%
  filter(is.finite(lon), is.finite(lat), abs(lon) <= 180, abs(lat) <= 90,
         is.finite(reads), reads > 0, is.finite(richness), !is.na(Alpine))
d$Alpine <- droplevels(d$Alpine); GRP <- levels(d$Alpine); NONLOW <- setdiff(GRP, "Lowland")      # the groups compared with lowland
d$AlpineO <- factor(d$Alpine, levels = GRP, ordered = TRUE)   # for difference smooths: one per non-lowland group

n_grp <- table(d$Alpine)
message(sprintf("%d samples: %s", nrow(d), paste(sprintf("%s %d", names(n_grp), as.integer(n_grp)), collapse = ", ")))
strategy_table(d$Alpine, d$strategy)
grp_labels <- setNames(sprintf("%s (n = %s)", names(n_grp), format(as.integer(n_grp), big.mark = ",", trim = TRUE)),
                       names(n_grp))
fmt_p <- function(p) ifelse(p < 1e-4, "< 0.0001", sprintf("= %.4f", p))
# Significance stars: *** p < 0.001, ** p < 0.01, * p < 0.05, ns otherwise
lpad <- function(x) paste0(" ", gsub("\n", "\n ", x, fixed = TRUE))   # small left padding for annotations
stars <- function(p) ifelse(is.na(p), "n/a", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns"))))

theme_fig <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "none",
        plot.tag = element_text(face = "bold", size = 16),
        strip.background = element_rect(fill = "grey95"))

## ---- 2. Panel A: world map ---------------------------------------------------------
# The continent of a point (the same rules as script 3) and the GMBA mountain range of an alpine sample (as in script 3: the smallest Select_300
# polygon that contains it, else the nearest one within range_max_km; cached in the output folder)
continent_of <- function(lat, lon) {
  out <- rep("Other", length(lat))
  set <- function(cond, name) out[cond & out == "Other"] <<- name
  set(lat < -60, "Antarctica")
  set(lon >= -161 & lon <= -154 & lat >= 18 & lat <= 23, "Oceania")
  set(lon >= -170 & lon <= -50 & lat >= 12, "North America")
  set(lon >= -85 & lon <= -30 & lat < 12, "South America")
  set((lon >= 110 & lat < -9) | (lon >= 140 & lat < 0), "Oceania")
  set((lon >= -20 & lon <= 34 & lat >= -36 & lat <= 37) | (lon > 34 & lon <= 52 & lat >= -36 & lat <= 12), "Africa")
  set(lat >= 35 & lon >= -25 & lon <= 45 & !(lon >= 26 & lat < 43), "Europe")
  set(lat > -10 & lon > 26, "Asia")
  out
}
range_of <- function(lon, lat) {
  p <- CFG$gmba_path
  if (is.null(p) || !(file.exists(p) || dir.exists(p)) || !requireNamespace("sf", quietly = TRUE)) { message("Map boxes: no GMBA inventory (", p, ") or no sf: no mountain ranges named"); return(rep(NA_character_, length(lon))) }
  shp <- p
  if (dir.exists(p)) { fl <- list.files(p, pattern = "\\.shp$", recursive = TRUE, full.names = TRUE); fs <- fl[grepl("standard", basename(fl), ignore.case = TRUE) & !grepl("basic|broad", basename(fl), ignore.case = TRUE)]
                       shp <- if (length(fs)) fs[1] else if (length(fl)) fl[1] else NA_character_ }
  if (is.na(shp)) return(rep(NA_character_, length(lon)))
  cache <- file.path(out_folder, "gmba_ranges.rds"); key <- list(shp = shp, size = file.size(shp), level = CFG$range_level)
  polys <- NULL
  if (file.exists(cache)) { cc <- readRDS(cache); if (identical(cc$key, key)) polys <- cc$polys }
  if (is.null(polys)) {
    g <- sf::st_read(shp, quiet = TRUE); if (!"DBaseName" %in% names(g)) return(rep(NA_character_, length(lon)))
    sel <- if (is.na(CFG$range_level)) { if ("Select_300" %in% names(g)) { sc <- trimws(as.character(g$Select_300)); !is.na(sc) & nzchar(sc) & !(toupper(sc) %in% c("0", "FALSE", "F", "N", "NO", "NA")) } else rep(TRUE, nrow(g)) } else !is.na(g$Hier_Lvl) & g$Hier_Lvl == CFG$range_level
    old <- suppressMessages(sf::sf_use_s2(FALSE)); on.exit(suppressMessages(sf::sf_use_s2(old)), add = TRUE)
    g <- sf::st_transform(sf::st_make_valid(g[sel, ]), "+proj=moll +lon_0=0 +datum=WGS84 +units=m +no_defs")
    polys <- sf::st_sf(name = as.character(g$DBaseName), area = as.numeric(sf::st_area(g)), geometry = sf::st_geometry(g)); saveRDS(list(key = key, polys = polys), cache)
  }
  old <- suppressMessages(sf::sf_use_s2(FALSE)); on.exit(suppressMessages(sf::sf_use_s2(old)), add = TRUE)
  pts <- sf::st_transform(sf::st_as_sf(data.frame(lon = lon, lat = lat), coords = c("lon", "lat"), crs = 4326), sf::st_crs(polys))
  hit <- sf::st_intersects(pts, polys)
  out <- vapply(hit, function(h) if (length(h)) polys$name[h[which.min(polys$area[h])]] else NA_character_, "")
  miss <- which(is.na(out))
  if (length(miss)) { nn <- sf::st_nearest_feature(pts[miss, ], polys); dk <- as.numeric(sf::st_distance(pts[miss, ], polys[nn, ], by_element = TRUE)) / 1000
                      out[miss[dk <= CFG$range_max_km]] <- polys$name[nn[dk <= CFG$range_max_km]] }
  out
}
# One box per continent with alpine samples: the numbers of samples per group, the sequencing strategies of the alpine samples, and the mountain ranges
# with the most alpine clusters. The boxes sit in a band above (northern continents) and below (southern) the map, so they never hide samples,
# each with a thin line to the centre of the continent's alpine samples.
box_band <- 34                                                                             # height of each band in degrees of latitude
north_cont <- c("North America", "Europe", "Asia"); all_cont <- c("North America", "South America", "Europe", "Africa", "Asia", "Oceania")
map_boxes <- NULL
# a card per continent (a small ggplot drawn into the band): name, numbers of samples, a bar of the sequencing strategies of the alpine samples
# (labelled where wide enough), and the mountain ranges with the most alpine clusters
strat_cols <- c(AMPLICON = "#D9A441", WGS = "#7A5195", "RNA-SEQ" = "#E05C78", OTHER = "grey70")
strat_lab  <- c(AMPLICON = "amplicon", WGS = "shotgun", "RNA-SEQ" = "RNA-seq", OTHER = "other")
box_card <- function(b) {
  st <- strsplit(strsplit(b$strategies, ";")[[1]], "="); st <- setNames(as.numeric(vapply(st, `[`, "", 2)), vapply(st, `[`, "", 1))
  st <- st[st > 0]; st <- st[order(match(names(st), names(strat_cols)))]; sh <- st / sum(st)
  bar <- data.frame(k = names(sh), x0 = 0.03 + 0.94 * c(0, head(cumsum(sh), -1)), x1 = 0.03 + 0.94 * cumsum(sh), sh = as.numeric(sh))
  bar$fill <- ifelse(bar$k %in% names(strat_cols), strat_cols[bar$k], "grey70"); bar$lab <- ifelse(bar$sh >= 0.2, sprintf("%s %.0f%%", ifelse(bar$k %in% names(strat_lab), strat_lab[bar$k], tolower(bar$k)), 100 * bar$sh), ifelse(bar$sh >= 0.08, sprintf("%.0f%%", 100 * bar$sh), ""))
  rg <- strsplit(b$ranges, ";")[[1]]; mk <- function(r) if (length(r) && any(nzchar(r))) paste0("Main ranges: ", paste(r, collapse = ", ")) else "Main ranges: none assigned"
  wr <- function(r) strwrap(mk(r), b$wrap, exdent = 4)
  while (length(wr(rg)) > 2 && length(rg) > 1) rg <- head(rg, -1)                          # at most two lines: drop the smallest ranges that do not fit
  rg_txt <- paste(wr(rg), collapse = "\n")
  num <- sprintf("%s alpine (%d clusters)  \u00b7  %s lowland", format(b$n_alp, big.mark = ","), b$n_cl, format(b$n_low, big.mark = ","))
  ggplot() +
    annotate("text", x = 0.03, y = 0.89, label = b$continent, hjust = 0, fontface = "bold", size = 3.6) +            # title and numbers on separate lines: no overlap
    annotate("text", x = 0.03, y = 0.73, label = num, hjust = 0, size = 2.8, colour = "grey20") +
    geom_rect(data = bar, aes(xmin = x0, xmax = x1, ymin = 0.44, ymax = 0.61), fill = bar$fill, colour = "white", linewidth = 0.3) +
    geom_text(data = bar[nzchar(bar$lab), ], aes(x = (x0 + x1) / 2, y = 0.525, label = lab), size = 2.6, colour = "white", fontface = "bold") +
    annotate("text", x = 0.03, y = 0.37, label = rg_txt, hjust = 0, vjust = 1, size = 2.7, lineheight = 1.0, colour = "grey15") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void() + theme(plot.background = element_rect(fill = "white", colour = "grey55", linewidth = 0.4), plot.margin = margin(1, 1, 1, 1))
}
if (isTRUE(CFG$map_boxes)) {
  d$continent <- continent_of(d$lat, d$lon)
  ia <- which(d$Alpine == "Alpine"); rng <- rep(NA_character_, nrow(d)); rng[ia] <- range_of(d$lon[ia], d$lat[ia])
  cl <- if ("cluster_id" %in% names(d)) as.character(d$cluster_id) else as.character(seq_len(nrow(d)))
  str_lab <- c(AMPLICON = "amplicon", WGS = "shotgun", "RNA-SEQ" = "RNA-seq", OTHER = "other")
  conts <- intersect(all_cont, unique(d$continent[ia]))
  map_boxes <- bind_rows(lapply(conts, function(cn) {
    a <- ia[d$continent[ia] == cn]; nl <- sum(d$continent == cn & d$Alpine == "Lowland"); npr <- sum(d$continent == cn & d$Alpine == "Perialpine")
    st <- sort(table(as.character(d$strategy[a])), decreasing = TRUE); st <- st[st / length(a) >= 0.05]
    st_txt <- paste(sprintf("%s %.0f%%", ifelse(names(st) %in% names(str_lab), str_lab[names(st)], tolower(names(st))), 100 * st / length(a)), collapse = ", ")
    r <- rng[a]; ok <- !is.na(r) & r != "Other"
    top <- if (any(ok)) { k <- sort(tapply(cl[a][ok], r[ok], function(x) length(unique(x))), decreasing = TRUE); k <- k[seq_len(min(CFG$box_n_ranges, length(k)))]
                          sprintf("%s (%d)", names(k), as.integer(k)) } else character(0)                          # range (alpine clusters)
    st_all <- table(factor(as.character(d$strategy[a])))
    data.frame(continent = cn, clon = median(d$lon[a]), clat = median(d$lat[a]), north = cn %in% north_cont,
               n_alp = length(a), n_cl = length(unique(cl[a])), n_low = nl, n_peri = npr,
               strategies = paste(sprintf("%s=%d", names(st_all), as.integer(st_all)), collapse = ";"), ranges = paste(top, collapse = ";"),
               body = paste(c(sprintf("%d alpine (%d clusters), %d lowland", length(a), length(unique(cl[a])), nl), st_txt, paste(top, collapse = ", ")), collapse = " | "), stringsAsFactors = FALSE)
  }))
  if (!is.null(map_boxes) && nrow(map_boxes)) {                                             # evenly spread along each band, in the order of the continents' longitudes
    map_boxes <- map_boxes[order(!map_boxes$north, map_boxes$clon), ]; map_boxes$lon <- map_boxes$xmin <- map_boxes$xmax <- map_boxes$wrap <- NA_real_
    for (nb in c(TRUE, FALSE)) { w <- which(map_boxes$north == nb); k <- length(w); if (k) map_boxes$lon[w] <- -180 + (seq_len(k) - 0.5) * 360 / k }
    for (nb in c(TRUE, FALSE)) { w <- which(map_boxes$north == nb); k <- length(w); if (k) { map_boxes$wrap[w] <- floor(((CFG$fig_width - 0.8) / k - 0.35) / 0.064);          # characters per line of the range list (card width / character width)
                                                         map_boxes$xmin[w] <- -180 + (seq_len(k) - 1) * 360 / k + 4; map_boxes$xmax[w] <- -180 + seq_len(k) * 360 / k - 4 } }
    map_boxes$ymin <- ifelse(map_boxes$north, CFG$map_ylim[2] + 2.5, CFG$map_ylim[1] - box_band + 2.5); map_boxes$ymax <- map_boxes$ymin + box_band - 5
  }
  if (!is.null(map_boxes) && nrow(map_boxes)) { write.csv(map_boxes, file.path(out_folder, "map_continent_boxes.csv"), row.names = FALSE); message("Map boxes:\n", paste(sprintf("  %s: %s", map_boxes$continent, gsub("\n", " | ", map_boxes$body)), collapse = "\n")) }
}
world <- map_data("world"); world <- world[world$region != "Antarctica", ]
has_boxes <- !is.null(map_boxes) && nrow(map_boxes) > 0
map_yl <- CFG$map_ylim + if (has_boxes) c(-box_band * any(!map_boxes$north), box_band * any(map_boxes$north)) else 0
n_outside <- sum(d$lat < CFG$map_ylim[1] | d$lat > CFG$map_ylim[2])
if (n_outside > 0) message(n_outside, " samples fall outside the map latitude window (CFG$map_ylim)")

pA <- ggplot() +
  (if (has_boxes) annotate("rect", xmin = -180, xmax = 180, ymin = c(map_yl[1], CFG$map_ylim[2]), ymax = c(CFG$map_ylim[1], map_yl[2]), fill = "grey97", colour = NA) else NULL) +
  geom_polygon(data = world, aes(long, lat, group = group),
               fill = "grey93", colour = "grey75", linewidth = 0.15) +
  # lowland first, then perialpine, alpine on top so the (few) alpine points are not hidden
  geom_point(data = filter(d, Alpine == "Lowland"), aes(lon, lat, colour = Alpine),
             size = CFG$pt_size[["Lowland"]], alpha = CFG$pt_alpha[["Lowland"]], shape = 16) +
  geom_point(data = filter(d, Alpine == "Perialpine"), aes(lon, lat, colour = Alpine),
             size = CFG$pt_size[["Perialpine"]], alpha = CFG$pt_alpha[["Perialpine"]], shape = 16) +
  (if (CFG$pt_halo > 0) geom_point(data = filter(d, Alpine == "Alpine"), aes(lon, lat), colour = "white", size = CFG$pt_size[["Alpine"]] + CFG$pt_halo, shape = 16) else NULL) +
  geom_point(data = filter(d, Alpine == "Alpine"), aes(lon, lat, colour = Alpine),
             size = CFG$pt_size[["Alpine"]], alpha = CFG$pt_alpha[["Alpine"]], shape = 16) +
  (if (has_boxes) lapply(seq_len(nrow(map_boxes)), function(i) annotation_custom(ggplotGrob(box_card(map_boxes[i, ])), xmin = map_boxes$xmin[i], xmax = map_boxes$xmax[i], ymin = map_boxes$ymin[i], ymax = map_boxes$ymax[i])) else NULL) +
  scale_colour_manual(values = CFG$cols, labels = grp_labels, name = NULL) +
  # the colours of the strategy bars of the continent cards, as a second legend (points far outside the map: only the legend shows)
  (if (has_boxes) geom_point(data = data.frame(lon = -999, lat = -999, k = factor(names(strat_cols), levels = names(strat_cols))), aes(lon, lat, fill = k), shape = 22, size = 0) else NULL) +
  (if (has_boxes) scale_fill_manual(values = strat_cols, labels = strat_lab, name = "Sequencing strategy\n(alpine samples)") else NULL) +
  (if (has_boxes) guides(fill = guide_legend(override.aes = list(size = 5, colour = NA), order = 2, nrow = 1)) else NULL) +
  guides(colour = guide_legend(override.aes = list(size = 4, alpha = 1), order = 1)) +
  # not coord_quickmap: the panel fills the full width, so A, B and C share the same edges
  coord_cartesian(xlim = c(-180, 180), ylim = map_yl, expand = FALSE) +
  scale_y_continuous(breaks = seq(-50, 50, 50)) +
  labs(tag = "A", x = "Longitude", y = "Latitude") +
  theme_fig + theme(legend.position = "bottom")

## ---- 3. Models (panels B, D, E) ---------------------------------------------------------
# Modelling data: finite unmapped proportion, positive richness and Shannon
dm <- d %>% filter(is.finite(unmapped_prop), richness > 0, shannon > 0)

# Samples of one BioProject, or at one location (within CFG$thin_m metres), are not independent: left alone they make the curves and
# p-values overconfident. The column cluster_id (microbeatlas_filter_data.R) links such samples and gives every connected group one id; ONE
# random intercept per cluster is used (the effective number of independent units is then the number of clusters). A group can first be
# thinned to one random sample per location (thin_alpine / thin_lowland), which makes the random effect cheaper.
set.seed(7); n0 <- nrow(dm); keep_rows <- rep(TRUE, nrow(dm))
for (g in levels(dm$Alpine)) {
  if (isTRUE(switch(g, Alpine = CFG$thin_alpine, Perialpine = CFG$thin_perialpine, CFG$thin_lowland))) {
    ix <- which(dm$Alpine == g); keep_rows[ix] <- FALSE
    keep_rows[ix[thin_sites(dm$lat[ix], dm$lon[ix], CFG$thin_m)]] <- TRUE
  }
}
dm <- dm[keep_rows, ]
dm$strategy <- droplevels(dm$strategy); str_ref <- levels(dm$strategy)[1]               # the reference strategy: the curves of B and D are drawn for it
use_re <- isTRUE(CFG$cluster_re)
re_rhs <- ""; re_labels <- character(0)
if (use_re) {
  if ("cluster_id" %in% names(dm)) cl <- as.character(dm$cluster_id) else {
    message("  no column 'cluster_id' in the sample table (run microbeatlas_filter_data.R): the clusters are the locations only")
    cl <- paste0("L", cluster_sites(dm$lat, dm$lon, CFG$thin_m))
  }
  cl[is.na(cl) | !nzchar(cl)] <- "pooled_small"
  tb <- table(cl); cl[cl %in% names(tb)[tb < CFG$min_cluster_n]] <- "pooled_small"
  tb <- sort(table(cl[cl != "pooled_small"]), decreasing = TRUE)
  if (length(tb) > CFG$max_re_levels - 1) {
    cl[cl %in% names(tb)[seq(CFG$max_re_levels, length(tb))]] <- "pooled_small"
    message(sprintf("  cluster random effect: the %d smallest clusters are pooled as well (max_re_levels = %d)", length(tb) - (CFG$max_re_levels - 1), CFG$max_re_levels))
  }
  dm$re_cluster <- factor(cl)
  re_rhs <- "+ s(re_cluster, bs = 're')"; re_labels <- "s(re_cluster)"
  big <- sort(table(cl[cl != "pooled_small"]), decreasing = TRUE)
  message(sprintf("Cluster random effect: %d levels (%d clusters with >= %d samples + one pooled level holding %.1f%% of the samples); largest clusters: %s",
                  nlevels(dm$re_cluster), length(big), CFG$min_cluster_n, 100 * mean(cl == "pooled_small"),
                  paste(sprintf("%s (%.1f%%)", names(head(big, 3)), 100 * as.integer(head(big, 3)) / nrow(dm)), collapse = ", ")))
} else dm$re_cluster <- factor(rep("none", nrow(dm)))
excl_for <- function(m) intersect(c("s(lat,lon)", re_labels), vapply(m$smooth, function(s) s$label, ""))   # no spatial term, no cluster effect
message(sprintf("%d samples in the models (of %d): %s (thinning: alpine %s, perialpine %s, lowland %s)",
                nrow(dm), n0, paste(sprintf("%s %d", GRP, as.integer(table(dm$Alpine)[GRP])), collapse = ", "), isTRUE(CFG$thin_alpine), isTRUE(CFG$thin_perialpine), isTRUE(CFG$thin_lowland)))

fam <- list(richness = nb(), shannon = Gamma(link = "log"))
resp_lab <- c(richness = "Observed OTUs", shannon = "Shannon index")

# Lowland = reference level: the by-smooths (ordered factor) are alpine MINUS lowland and perialpine MINUS lowland, so their
# p-values test whether the alpine (perialpine) curve differs in shape from the lowland one
sm1 <- function(v, by = NULL) sprintf("s(%s, bs = '%s', k = %d%s)", v, CFG$bs_smooth, CFG$k_smooth,
                                      if (is.null(by)) "" else paste0(", by = ", by))
base_rhs <- paste("Alpine +", sm1("log10_reads"), "+", sm1("log10_reads", "AlpineO"),
                  sprintf("+ s(lat, lon, bs = 'sos', k = %d)", CFG$k_space), re_rhs, strategy_rhs(dm$strategy))
rhs_u <- c(m0  = base_rhs,                                                    # space + depth
           m1  = paste(base_rhs, "+", sm1("unmapped_prop")),                  # + unmapped (common)
           m1g = paste(base_rhs, "+", sm1("unmapped_prop"),                   # + unmapped (per group)
                       "+", sm1("unmapped_prop", "AlpineO")))

fit_gam <- function(resp, rhs)
  bam(as.formula(paste(resp, "~", rhs)), data = dm, family = fam[[resp]],
      method = "fREML", discrete = TRUE, select = CFG$select, nthreads = CFG$nthreads)

fits_u <- list()
for (resp in names(fam)) for (mm in names(rhs_u)) {
  key <- paste(resp, mm, sep = "__"); t_fit <- Sys.time()
  fits_u[[key]] <- fit_gam(resp, rhs_u[[mm]])
  message(sprintf("Fitted %s in %.1f min", key, as.numeric(difftime(Sys.time(), t_fit, units = "mins"))))
}
saveRDS(fits_u, file.path(out_folder, "fig1_gam_fits.rds"))
writeLines(unlist(lapply(names(fits_u), function(k)
  c(paste0("==== ", k, ": ", strsplit(k, "__")[[1]][1], " ~ ", rhs_u[[strsplit(k, "__")[[1]][2]]]),
    capture.output(print(summary(fits_u[[k]]))), "", capture.output(print(k.check(fits_u[[k]]))), ""))),
  file.path(out_folder, "fig1_gam_summaries.txt"))

# the effect of the sequencing strategy in every model (relative to the reference strategy, on the response scale: % difference)
strat_tab <- bind_rows(lapply(names(fits_u), function(k) { pt <- summary(fits_u[[k]])$p.table; i <- grep("^strategy", rownames(pt)); if (!length(i)) return(NULL)
  data.frame(model = k, level = sub("^strategy", "", rownames(pt)[i]), reference = str_ref, beta = pt[i, 1], se = pt[i, 2], pct = 100 * (exp(pt[i, 1]) - 1), p = pt[i, ncol(pt)]) }))
if (nrow(strat_tab)) { write.csv(strat_tab, file.path(out_folder, "fig1_strategy_effect.csv"), row.names = FALSE)
  for (i in which(grepl("__m0$", strat_tab$model))) message(sprintf("  strategy effect (%s): %s vs %s %+.0f%% (p %s)", sub("__m0$", "", strat_tab$model[i]), strat_tab$level[i], str_ref, strat_tab$pct[i], format.pval(strat_tab$p[i], digits = 2))) }

# tests of a group (alpine or perialpine) vs lowland: level (parametric term) and curve shape (difference smooth)
gam_tests <- function(m, term = "log10_reads", lev = "Alpine") {
  sm <- summary(m); pt <- sm$p.table; st <- sm$s.table
  i <- which(grepl(paste0("AlpineO", lev), rownames(st), fixed = TRUE) & grepl(term, rownames(st), fixed = TRUE))
  c(level_p = pt[paste0("Alpine", lev), ncol(pt)], shape_p = if (length(i)) st[i[1], ncol(st)] else NA_real_)
}

## ---- 4. Panel B: richness vs sequencing depth ------------------------------------------
m0 <- fits_u[["richness__m0"]]
annB <- data.frame(label = paste(vapply(rev(NONLOW), function(lev) { tB <- gam_tests(m0, lev = lev)
  sprintf("%s vs lowland: level %s, depth-curve shape %s", tools::toTitleCase(GRP_LAB[[lev]]), stars(tB[["level_p"]]), stars(tB[["shape_p"]])) }, ""), collapse = "\n"))

grid_depth <- bind_rows(lapply(levels(dm$Alpine), function(a) {
  x <- dm$log10_reads[dm$Alpine == a]
  data.frame(Alpine  = factor(a, levels = levels(dm$Alpine)),
             AlpineO = factor(a, levels = levels(dm$Alpine), ordered = TRUE),
             log10_reads = seq(quantile(x, .01), quantile(x, .99), length.out = 100))
}))
grid_depth$lat <- median(dm$lat); grid_depth$lon <- median(dm$lon)    # spatial term is excluded
grid_depth$re_cluster <- factor(levels(dm$re_cluster)[1], levels = levels(dm$re_cluster))                  # no cluster effect either
grid_depth$strategy <- factor(str_ref, levels = levels(dm$strategy))                                         # the reference strategy
pr <- predict(m0, grid_depth, type = "link", se.fit = TRUE, exclude = excl_for(m0),
              newdata.guaranteed = TRUE, discrete = FALSE)
li <- family(m0)$linkinv
grid_depth$reads <- 10^grid_depth$log10_reads
grid_depth$fit <- li(pr$fit)
grid_depth$lo  <- li(pr$fit - 1.96 * pr$se.fit)
grid_depth$hi  <- li(pr$fit + 1.96 * pr$se.fit)

# background points (all alpine, a random subset of lowland: for drawing only)
low_idx <- which(dm$Alpine == "Lowland")
peri_idx <- which(dm$Alpine == "Perialpine")
bg <- bind_rows(dm[sample(low_idx, min(CFG$n_plot_lowland, length(low_idx))), ],
                dm[peri_idx[sample.int(length(peri_idx), min(CFG$n_plot_lowland, length(peri_idx)))], ],
                dm[dm$Alpine == "Alpine", ])

pB <- ggplot() +
  geom_point(data = bg, aes(reads, richness, colour = Alpine), size = 0.4, alpha = 0.15, shape = 16) +
  geom_ribbon(data = grid_depth, aes(reads, ymin = lo, ymax = hi, fill = Alpine), alpha = 0.3) +
  geom_line(data = grid_depth, aes(reads, fit, colour = Alpine), linewidth = 1.1) +
  geom_text(data = annB, aes(label = lpad(label)), x = -Inf, y = Inf, hjust = 0, vjust = 1.3,
            size = 3.2, lineheight = 0.95, inherit.aes = FALSE) +
  scale_colour_manual(values = CFG$cols, name = NULL) +
  scale_fill_manual(values = CFG$cols, guide = "none") +
  scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  (if (CFG$log_y) scale_y_log10(breaks = c(10, 30, 100, 300, 1000, 3000)) else NULL) +
  coord_cartesian(xlim = c(900, CFG$depth_xmax), ylim = quantile(dm$richness, c(0.001, 0.999))) +
  labs(tag = "B", x = "Sequencing depth (mapped reads)", y = "Observed OTUs",
       subtitle = sprintf("GAM fit (95%% CI), adjusted for space\nand sequencing strategy (%s)", tolower(str_ref))) +
  theme_fig

## ---- 5. Panel C: boxplots and Wilcoxon tests ------------------------------------------------
metric_lab <- c(shannon = "Shannon index", reads = "Total reads (log10)",
                unmapped = "Unmapped reads (proportion)")
long <- d %>%
  transmute(Alpine,
            shannon  = alpha_shannon,
            reads    = log10(total_raw_counts),
            unmapped = unmapped_prop) %>%
  pivot_longer(-Alpine, names_to = "metric", values_to = "value") %>%
  filter(is.finite(value)) %>%
  mutate(metric = factor(metric_lab[metric], levels = metric_lab))

# Wilcoxon rank-sum test; Cliff's delta = 2W/(n1 n2) - 1 (> 0: alpine tends to be higher).
# With this many samples p-values are tiny: read the effect size.
wil <- long %>% group_by(metric) %>% group_modify(~ bind_rows(lapply(NONLOW, function(lev) {
  x <- .x$value[.x$Alpine == lev]; y <- .x$value[.x$Alpine == "Lowland"]
  w <- suppressWarnings(wilcox.test(x, y, exact = FALSE))
  data.frame(group = lev, n_group = length(x), n_lowland = length(y), W = unname(w$statistic), p = w$p.value,
             cliffs_delta = 2 * unname(w$statistic) / (as.numeric(length(x)) * as.numeric(length(y))) - 1,   # as.numeric: n1 * n2 overflows the integer range
             median_group = median(x), median_lowland = median(y))
}))) %>% ungroup()
write.csv(wil, file.path(out_folder, "fig1_panelC_wilcoxon.csv"), row.names = FALSE)
print(wil)
# significance bracket above each pair of boxes: stars + effect size
brk <- long %>% group_by(metric) %>%
  summarise(ymax = max(value), r = diff(range(value)), .groups = "drop") %>%
  left_join(wil, by = "metric") %>%
  mutate(k = match(group, rev(NONLOW)) - 1,                                    # the alpine bracket above the perialpine one
         x_end = match(group, GRP), y_line = ymax + (0.03 + 0.2 * k) * r, y_delta = y_line + 0.08 * r, star = stars(p),
         delta_lab = sprintf("\u03B4 = %.2f", cliffs_delta))

pC <- ggplot(long, aes(Alpine, value, fill = Alpine)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.25, width = 0.5, linewidth = 0.4) +
  geom_segment(data = brk, aes(x = 1, xend = x_end, y = y_line, yend = y_line), linewidth = 0.4, inherit.aes = FALSE) +
  geom_text(data = filter(brk, star != "ns"), aes(x = (1 + x_end) / 2, y = y_line, label = paste(star, delta_lab)),
            vjust = -0.3, size = 2.8, inherit.aes = FALSE) +
  geom_text(data = filter(brk, star == "ns"), aes(x = (1 + x_end) / 2, y = y_line, label = paste("ns", delta_lab)),
            vjust = -0.3, size = 2.8, inherit.aes = FALSE) +
  facet_wrap(~metric, nrow = 1, scales = "free_y", labeller = label_wrap_gen(14)) +
  scale_fill_manual(values = CFG$cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.45))) +
  scale_x_discrete(labels = c(Lowland = "Low.", Perialpine = "Peri.", Alpine = "Alp.")) +
  labs(tag = "C", x = NULL, y = NULL,
       subtitle = "Vs lowland: Wilcoxon; \u03B4 = Cliff's delta (> 0: higher)") +
  theme_fig

## ---- 6. Panel D: richness and Shannon vs the unmapped proportion ----------------------------------
# Per-group curves (m1g models), depth held at the overall median, space excluded
pred_unm <- function(resp) {
  m <- fits_u[[paste(resp, "m1g", sep = "__")]]
  bind_rows(lapply(levels(dm$Alpine), function(a) {
    x <- dm$unmapped_prop[dm$Alpine == a]
    nd <- data.frame(Alpine  = factor(a, levels = levels(dm$Alpine)),
                     AlpineO = factor(a, levels = levels(dm$Alpine), ordered = TRUE),
                     unmapped_prop = seq(quantile(x, .01), quantile(x, .99), length.out = 100),
                     log10_reads = median(dm$log10_reads), lat = median(dm$lat), lon = median(dm$lon),
                     re_cluster = factor(levels(dm$re_cluster)[1], levels = levels(dm$re_cluster)),
                     strategy = factor(str_ref, levels = levels(dm$strategy)))
    p <- predict(m, nd, type = "link", se.fit = TRUE, exclude = excl_for(m), newdata.guaranteed = TRUE, discrete = FALSE)
    li <- family(m)$linkinv
    data.frame(response = resp_lab[[resp]], Alpine = nd$Alpine, x = nd$unmapped_prop,
               fit = li(p$fit), lo = li(p$fit - 1.96 * p$se.fit), hi = li(p$fit + 1.96 * p$se.fit))
  }))
}
pu <- bind_rows(lapply(names(fam), pred_unm))
pu$response <- factor(pu$response, levels = resp_lab)

# does the curve against the unmapped proportion differ between alpine and lowland? (difference smooth)
unm_tests <- bind_rows(lapply(names(fam), function(resp) bind_rows(lapply(NONLOW, function(lev) {
  m <- fits_u[[paste(resp, "m1g", sep = "__")]]; st <- summary(m)$s.table
  i <- which(grepl(paste0("AlpineO", lev), rownames(st), fixed = TRUE) & grepl("unmapped_prop", rownames(st), fixed = TRUE))
  data.frame(response = resp, group = lev, unmapped_shape_diff_p = if (length(i)) st[i[1], ncol(st)] else NA_real_)
}))))
annD <- unm_tests %>% group_by(response) %>% summarise(label = paste(sprintf("%s curve differs from lowland: %s", tools::toTitleCase(GRP_LAB[group]), stars(unmapped_shape_diff_p)), collapse = "\n"), .groups = "drop") %>%
  mutate(response = factor(resp_lab[response], levels = resp_lab))

pD <- ggplot(pu, aes(x, fit, colour = Alpine)) +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = Alpine), alpha = 0.3, colour = NA) +
  geom_line(linewidth = 1.1) +
  geom_text(data = annD, aes(label = lpad(label)), x = -Inf, y = Inf, hjust = 0, vjust = 1.4,
            size = 3.2, inherit.aes = FALSE) +
  facet_wrap(~response, nrow = 1, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  scale_colour_manual(values = CFG$cols, name = NULL) +
  scale_fill_manual(values = CFG$cols, guide = "none") +
  labs(tag = "D", x = "Unmapped reads (proportion)", y = "Predicted value",
       subtitle = sprintf("GAM fits (95%% CI), adjusted for space, depth and strategy (%s)", tolower(str_ref))) +
  theme_fig

## ---- 7. Panel E: does the unmapped proportion explain the alpine-lowland difference? ---------------------
# (a) Coefficient of the Alpine term (log scale), kept in a table for reference. With a COMMON curve
#     for the unmapped proportion (m1) it is misleading when the groups' curves differ (panel D).
coef_tab <- bind_rows(lapply(names(fam), function(resp) bind_rows(lapply(c("m0", "m1"), function(mm) bind_rows(lapply(NONLOW, function(lev) {
  m <- fits_u[[paste(resp, mm, sep = "__")]]; sm <- summary(m); pt <- sm$p.table; rn <- paste0("Alpine", lev)
  b <- pt[rn, "Estimate"]; se <- pt[rn, "Std. Error"]
  data.frame(response = resp, model = mm, group = lev, beta = b, se = se,
             pct = 100 * (exp(b) - 1), pct_lo = 100 * (exp(b - 1.96 * se) - 1),
             pct_hi = 100 * (exp(b + 1.96 * se) - 1), p = pt[rn, ncol(pt)],
             depth_shape_p = gam_tests(m, lev = lev)[["shape_p"]], AIC = AIC(m), dev_expl = sm$dev.expl)
}))))))
write.csv(coef_tab, file.path(out_folder, "fig1_panelE_alpine_coefficients.csv"), row.names = FALSE)
write.csv(unm_tests, file.path(out_folder, "fig1_panelD_unmapped_group_difference.csv"), row.names = FALSE)

# (b) Plotted: effect STANDARDISED over the alpine samples. For every alpine sample, the model
#     prediction with its own (alpine) status vs the same sample (same depth, unmapped proportion,
#     location and sequencing strategy) treated as lowland, averaged on the log scale. This stays valid when the two
#     groups have different curves, which the single Alpine coefficient does not.
alpine_att <- function(m, lev = "Alpine") {                   # the samples of group `lev` (alpine or perialpine) vs the same samples as lowland
  nd1 <- dm[dm$Alpine == lev, ]
  nd0 <- nd1
  nd0$Alpine  <- factor("Lowland", levels = levels(dm$Alpine))
  nd0$AlpineO <- factor("Lowland", levels = levels(dm$Alpine), ordered = TRUE)
  X1 <- predict(m, nd1, type = "lpmatrix", discrete = FALSE)
  X0 <- predict(m, nd0, type = "lpmatrix", discrete = FALSE)
  a <- colMeans(X1 - X0)                                     # the spatial terms cancel out
  est <- sum(a * coef(m)); se <- sqrt(drop(t(a) %*% vcov(m) %*% a))
  data.frame(beta = est, se = se, pct = 100 * (exp(est) - 1),
             pct_lo = 100 * (exp(est - 1.96 * se) - 1), pct_hi = 100 * (exp(est + 1.96 * se) - 1),
             p = 2 * pnorm(-abs(est / se)))
}
att_tab <- bind_rows(lapply(names(fam), function(resp) bind_rows(lapply(c("m0", "m1g"), function(mm) bind_rows(lapply(NONLOW, function(lev)
  cbind(response = resp, model = mm, group = lev, alpine_att(fits_u[[paste(resp, mm, sep = "__")]], lev))))))))
write.csv(att_tab, file.path(out_folder, "fig1_panelE_alpine_effect.csv"), row.names = FALSE)
print(att_tab)

att_tab <- att_tab %>%
  mutate(star = stars(p),
         response = factor(resp_lab[response], levels = resp_lab),
         model = factor(c(m0 = "Space + depth", m1g = "+ unmapped proportion")[model],
                        levels = c("+ unmapped proportion", "Space + depth")),
         group = factor(group, levels = rev(NONLOW)))

pd_e <- position_dodge(width = 0.55)
pE <- ggplot(att_tab, aes(pct, model, colour = group)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(xmin = pct_lo, xmax = pct_hi), size = 0.45, position = pd_e) +
  geom_text(aes(x = pct_hi, label = star), hjust = -0.4, vjust = 0.75, size = 4, position = pd_e, show.legend = FALSE) +
  scale_colour_manual(values = CFG$cols, name = NULL, breaks = NONLOW) +
  facet_wrap(~response, ncol = 1, scales = "free_x") +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  labs(tag = "E", x = "Difference from the same samples as lowland\n(%, 95% CI)", y = NULL,
       subtitle = "Stars: differs from 0") +
  theme_fig + theme(strip.text = element_text(size = 9), legend.position = if (length(NONLOW) > 1) "bottom" else "none")

## ---- 8. Assemble and save --------------------------------------------------------------------
png(file.path(out_folder, "fig1_alpha_overview.png"), width = CFG$fig_width,
    height = sum(CFG$row_heights), units = "in", res = 300)
grid.newpage()

# align the left edge of the panel area of A, B and D (their y-axis labels differ in width)
left_mm <- function(p) {
  g <- ggplotGrob(p)
  i <- min(g$layout$l[grepl("^panel", g$layout$name)])
  convertWidth(sum(g$widths[seq_len(i - 1)]), "mm", valueOnly = TRUE)
}
L <- c(A = left_mm(pA), B = left_mm(pB), D = left_mm(pD))
pad <- function(p, delta_mm)
  p + theme(axis.title.y = element_text(margin = margin(r = 2.75 + delta_mm * 72.27 / 25.4)))
pA <- pad(pA, max(L) - L[["A"]]); pB <- pad(pB, max(L) - L[["B"]]); pD <- pad(pD, max(L) - L[["D"]])

pushViewport(viewport(layout = grid.layout(3, 2, heights = unit(CFG$row_heights, "null"),
                                           widths = unit(c(1.15, 1), "null"))))
print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1:2))
print(pB, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
print(pC, vp = viewport(layout.pos.row = 2, layout.pos.col = 2))
print(pD, vp = viewport(layout.pos.row = 3, layout.pos.col = 1))
print(pE, vp = viewport(layout.pos.row = 3, layout.pos.col = 2))
dev.off()

saveRDS(list(A = pA, B = pB, C = pC, D = pD, E = pE), file.path(out_folder, "fig1_panels.rds"))

summary_tab <- long %>% group_by(metric, Alpine) %>%
  summarise(n = n(), median = median(value), q25 = quantile(value, .25),
            q75 = quantile(value, .75), .groups = "drop")
write.csv(summary_tab, file.path(out_folder, "fig1_panelC_summary.csv"), row.names = FALSE)

message("Done. Outputs in ", out_folder)
file.create(file.path(out_folder, ".done"))   # flag file for Snakemake
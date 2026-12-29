#!/usr/bin/env Rscript
# Figure 1 — differential-abundance overview row (old FIG2A + FIG2B)
#
# Panels:  FIG1DE  one 6.5 x 1.9 in row, left to right:
#                  - percent of features DA per ome x tissue x exercise group,
#                    labelled with the count (old FIG2A)
#                  - UpSet of the features DA in each combination of tissues,
#                    bars stacked by ome (old FIG2B)
#                  - enriched pathways among the features DA in all three
#                    tissues (old FIG2Bii)
#
# Same numbers as FIG2A / FIG2B / FIG2Bii, redrawn to be readable at print
# size. Lives beside FIG2.R, which still builds the old panels and writes ST2c
# and ST2e; this script writes no tables.
#
# Drawn on one millimetre canvas at print size (coord_fixed), so the three
# parts share one baseline and every font size below is the printed size.
# The ome colours are not given a legend here: Figure 1's FIG1BC carries the
# ome legend with the same colours.
#
# Needs no consortium access. The first run downloads the public DA tables
# (about 7.7 GB) and runs the cross-tissue ORA; the small tables the panel
# draws from are then cached in staging/derived/fig1de_inputs.rds. A rerun
# says when that cache was written and asks whether to download again
# (default: no, just redraw).
#
#   Rscript figures/landscape/figure_1/FIG1DE.R
#
# To answer the question in advance: FIG1DE_REFRESH=1 rebuilds, =0 uses the
# cache.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(stringr)
  library(tidyr)
  library(MotrpacHumanPreSuspensionAnalysis)
})

# The folder this script is in, however it was started (Rscript, source(),
# or RStudio). Same locator as FIG1BC.R.
script_dir <- function() {
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", arg[1]))))
  }
  for (i in rev(seq_len(sys.nframe()))) {
    f <- sys.frame(i)$ofile
    if (!is.null(f)) return(dirname(normalizePath(f)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p)) return(dirname(normalizePath(p)))
  }
  root <- Sys.getenv("LANDSCAPE_ROOT", unset = "")
  if (nzchar(root)) return(file.path(root, "figure_1"))
  if (file.exists("FIG1DE.R")) return(normalizePath("."))
  stop("cannot tell where FIG1DE.R is. Run it with Rscript, source() it by ",
       "path, or set LANDSCAPE_ROOT to the figures/landscape directory.",
       call. = FALSE)
}
here <- script_dir()
if (!nzchar(Sys.getenv("LANDSCAPE_ROOT", unset = ""))) {
  Sys.setenv(LANDSCAPE_ROOT = normalizePath(file.path(here, ".."), winslash = "/"))
}
source(file.path(here, "..", "lib", "panel_export.R"))
source(file.path(here, "..", "lib", "highlights.R"))
source(file.path(here, "..", "lib", "da_overlap_helpers.R"))
source(file.path(here, "..", "lib", "input_cache.R"))

# ---- shared ----------------------------------------------------------------

# UpSet set rows, top to bottom.
TISSUE_SETS <- c("Adipose", "Blood", "Muscle")

# Heatmap rows, top to bottom: FIG2A's order. The UpSet stacks its bars in
# OME_LEVELS (lib/da_overlap_helpers.R) order, as FIG2B does.
HEAT_OME_LEVELS <- c(
  "Chromatin Accessibility (ATAC)", "Transcriptomics", "Proteomics",
  "Phosphoproteomics", "Metabolomics", "Methylation"
)
# Row labels; the full names are in FIG1BC's legend, keyed by the same colours.
HEAT_OME_SHORT <- c(
  "Chromatin Accessibility (ATAC)" = "ATAC", Transcriptomics = "RNA",
  Proteomics = "Prot", Phosphoproteomics = "Phospho",
  Metabolomics = "Metab", Methylation = "Methyl"
)
HEAT_TISSUES <- c("adipose", "blood", "muscle")
# The manuscript's abbreviations: AT adipose tissue, SKM skeletal muscle.
# Used for the heatmap columns and the UpSet rows alike.
HEAT_TISSUE_SHORT <- c(adipose = "AT", blood = "Blood", muscle = "SKM")
HEAT_GROUPS <- c("EE", "RE")

# ---- data ------------------------------------------------------------------

#' FIG2A's numbers: percent and count of features DA (FDR < 0.05) per ome x
#' tissue x group, each feature reduced to its most significant timepoint.
#' The same steps as fig2a() in FIG2.R, ending in a long table instead of the
#' two wide matrices.
fig1de_heat <- function(da) {
  per_feature <- da %>%
    filter(.data$contrast_type == "exercise_with_controls") %>%
    mutate(Ome = .data$assay) %>%
    select("Ome", "randomGroupCode", "tissue", "adj_p_value", "feature_id") %>%
    group_by(.data$randomGroupCode, .data$tissue, .data$feature_id, .data$Ome) %>%
    slice_min(.data$adj_p_value) %>%
    ungroup()

  out <- per_feature %>%
    group_by(.data$Ome, .data$tissue, .data$randomGroupCode) %>%
    summarize(
      pct = 100 * sum(.data$adj_p_value < 0.05) / n(),
      n_sig = sum(.data$adj_p_value < 0.05),
      .groups = "drop"
    ) %>%
    mutate(
      Group = if_else(.data$randomGroupCode == "ADUEndur", "EE", "RE"),
      Ome = if_else(.data$Ome %in% c("prot-ol", "prot-pr"), "prot-pr", .data$Ome),
      Ome = case_when(
        str_detect(.data$Ome, "metab") ~ "Metabolomics",
        str_detect(.data$Ome, "prot-pr") ~ "Proteomics",
        str_detect(.data$Ome, "prot-ph") ~ "Phosphoproteomics",
        str_detect(.data$Ome, "rna") ~ "Transcriptomics",
        str_detect(.data$Ome, "atac") ~ "Chromatin Accessibility (ATAC)",
        str_detect(.data$Ome, "methyl") ~ "Methylation",
        .default = .data$Ome
      ),
      tissue = as.character(.data$tissue)
    ) %>%
    select("Ome", "Group", "tissue", "pct", "n_sig")

  # FIG2A's pivot would fail on two rows for one cell; say so here instead.
  dup <- out %>% count(.data$Ome, .data$Group, .data$tissue) %>% filter(.data$n > 1)
  if (nrow(dup) > 0) {
    stop("FIG1DE: more than one DA row for ", nrow(dup), " ome x group x tissue cell(s)",
         call. = FALSE)
  }
  unknown <- setdiff(unique(out$Ome), HEAT_OME_LEVELS)
  if (length(unknown) > 0) {
    stop("FIG1DE: ome(s) with no heatmap row: ", paste(unknown, collapse = ", "),
         call. = FALSE)
  }

  # Every cell of the grid, blank (NA) where the ome was not run in a tissue.
  tidyr::expand_grid(Ome = HEAT_OME_LEVELS, Group = HEAT_GROUPS,
                     tissue = HEAT_TISSUES) %>%
    left_join(out, by = c("Ome", "Group", "tissue"))
}

#' FIG2B's numbers: features per exclusive combination of tissues, by ome.
#' ComplexUpset's default (exclusive intersections), counted directly.
fig1de_upset <- function(presence) {
  in_set <- as.matrix(presence[, TISSUE_SETS]) == 1
  pattern <- apply(in_set, 1, function(r) paste(TISSUE_SETS[r], collapse = "&"))
  data.frame(pattern = pattern, Ome = as.character(presence$Ome)) %>%
    filter(nzchar(.data$pattern)) %>%
    count(.data$pattern, .data$Ome, name = "n")
}

# Words kept in capitals when a pathway name is put in sentence case.
PATHWAY_ACRONYMS <- c("RNA", "DNA", "TGF", "MAPK", "VEGFA", "VEGFR2", "AP1",
                      "MHC", "EGFR", "WNT", "HIF1", "KIT", "PDGFRA", "RHOA")

#' A pathway's label: FIG2Bii's (database prefix dropped, underscores to
#' spaces), in sentence case so it fits at print size. Words with a digit or
#' in PATHWAY_ACRONYMS stay in capitals.
pathway_label <- function(set_short) {
  words_in <- strsplit(gsub("_", " ", sub("^[^_]*_", "", set_short)), " ")
  vapply(words_in, function(w) {
    up <- toupper(w)
    keep <- grepl("[0-9]", up) | up %in% PATHWAY_ACRONYMS
    w <- ifelse(keep, up, tolower(w))
    s <- paste(w, collapse = " ")
    paste0(toupper(substr(s, 1, 1)), substring(s, 2))
  }, character(1))
}

#' FIG2Bii's numbers: the curated pathways (config/highlights.json) in the ORA
#' of the features DA in adipose, blood and muscle alike.
fig1de_pathways <- function(ora) {
  curated_sets <- highlight_pathways("FIG2Bii")$set
  plot_df <- ora %>%
    filter(.data$contrast == "Adipose_Blood_Muscle", .data$set %in% curated_sets)
  missing <- setdiff(curated_sets, plot_df$set)
  if (length(missing) > 0) {
    stop(length(missing), " curated pathway(s) absent from this run's ORA: ",
         paste(utils::head(sort(missing), 5), collapse = ", "), call. = FALSE)
  }
  data.frame(set = plot_df$set,
             label = pathway_label(plot_df$set_short),
             stat = plot_df$statistic_column) %>%
    arrange(desc(.data$stat))
}

#' Run one stage with a timestamped start line and a finish line giving how
#' long it took and the run's total so far. The package calls behind the slow
#' stages print nothing, so without these a first run is a silent console for
#' the better part of an hour.
fig1de_stage <- local({
  t_run <- NULL
  function(what, expr, note = NULL) {
    if (is.null(t_run)) t_run <<- Sys.time()
    t0 <- Sys.time()
    message(sprintf("[%s] FIG1DE: %s%s ...", format(t0, "%H:%M:%S"), what,
                    if (is.null(note)) "" else paste0(" (", note, ")")))
    value <- force(expr)
    mins <- function(a, b) as.numeric(difftime(a, b, units = "mins"))
    t1 <- Sys.time()
    message(sprintf("[%s] FIG1DE:   done in %.1f min (%.1f min so far)",
                    format(t1, "%H:%M:%S"), mins(t1, t0), mins(t1, t_run)))
    value
  }
})

#' Everything the panel draws, from one pass over the DA tables.
fig1de_inputs_from_data <- function() {
  da <- fig1de_stage(
    "downloading and loading the DA tables", cross_tissue_da(epigen = TRUE),
    note = "about 7.7 GB from the public release, then loaded into memory")
  message(sprintf("FIG1DE:   %s DA rows across %d assays",
                  format(nrow(da), big.mark = ","), length(unique(da$assay))))
  sig <- fig1de_stage("selecting FDR < 0.05 features", significant_da(da))
  presence <- fig1de_stage(
    "building the tissue presence matrix",
    feature_presence_matrix(sig, by = "Tissue", sets = TISSUE_SETS))
  message(sprintf("FIG1DE:   %s features DA in at least one tissue",
                  format(nrow(presence), big.mark = ",")))
  ora <- fig1de_stage(
    "pathway enrichment", cross_tissue_ora(da, sig, presence),
    note = sprintf("%d tissue sets against every gene-set database; usually the longest step",
                   length(CROSS_TISSUE_ORA_SETS)))
  fig1de_stage("summarising for the panel",
               list(heat = fig1de_heat(da),
                    upset = fig1de_upset(presence),
                    pathways = fig1de_pathways(ora)))
}

# The three small tables, cached so the drawing can be tweaked without the
# 7.7 GB download and the ORA (lib/input_cache.R). On a rerun the script says
# when the cache was written and asks whether to download again; the default
# is no. FIG1DE_REFRESH=1 / =0 answers in advance. Under staging/, which git
# ignores.
INPUTS_CACHE <- file.path(landscape_root(), "staging", "derived", "fig1de_inputs.rds")

cached_fig1de_inputs <- function(path = INPUTS_CACHE) {
  cached_inputs(
    path = path,
    build = fig1de_inputs_from_data,
    version = as.character(utils::packageVersion("MotrpacHumanPreSuspensionAnalysis")),
    label = "FIG1DE",
    env_var = "FIG1DE_REFRESH",
    what = "Re-download the DA tables (~7.7 GB) and rerun the ORA"
  )
}

# ---- drawing ---------------------------------------------------------------

#' The row, from the list cached_fig1de_inputs() returns.
#'
#' All geometry in millimetres on a W x H canvas, worked out top-down as a
#' depth `d` and plotted at y = H - d.
draw_fig1de <- function(inp) {
  pt <- function(p) p / .pt                    # font size in pt -> geom size
  lw <- function(p) p * 96 / 72.27 / .pt        # line width in pt -> linewidth

  # Printed font sizes, pt.
  FS <- 6; FS_SMALL <- 5.5

  W <- 165.1; H <- 48.26                       # 6.5 x 1.9 in
  Y <- function(d) H - d
  OUTLINE <- "grey25"
  ome_cols <- MotrpacHumanPreSuspensionAnalysis::HUMAN_OME_COLORS
  tissue_cols <- MotrpacHumanPreSuspensionAnalysis::HUMAN_TISSUE_COLORS
  grp <- MotrpacHumanPreSuspensionAnalysis::HUMAN_EXERCISE_GROUP_COLORS
  group_cols <- c(EE = grp[["ADUEndur"]], RE = grp[["ADUResist"]])

  # -- heatmap (old FIG2A) ---------------------------------------------------
  H_LAB_X <- 9.4                               # ome labels end here
  H_CHIP <- c(9.9, 11.7)                       # ome colour chip
  H_X0 <- 12.4                                 # first cell
  CELL_W <- 6.4; CELL_H <- 5.2; GRP_GAP <- 1.2
  D_GRP <- c(0.6, 3.4)                         # EE / RE strip
  D_TIS_TXT <- 4.9                             # tissue names
  D_TIS <- c(6.2, 7.3)                         # tissue colour strip
  D_CELL0 <- 7.8
  HEAT_RAMP <- grDevices::colorRampPalette(c("white", "#9e9ac8"))(101)

  heat <- inp$heat %>%
    mutate(r = match(.data$Ome, HEAT_OME_LEVELS),
           c = (match(.data$Group, HEAT_GROUPS) - 1) * 3 + match(.data$tissue, HEAT_TISSUES),
           x0 = H_X0 + (.data$c - 1) * CELL_W + (.data$c > 3) * GRP_GAP,
           x1 = .data$x0 + CELL_W,
           d0 = D_CELL0 + (.data$r - 1) * CELL_H,
           d1 = .data$d0 + CELL_H)
  pct_max <- max(10, ceiling(max(heat$pct, na.rm = TRUE) / 10) * 10)
  heat$fill <- ifelse(is.na(heat$pct), "grey88",
                      HEAT_RAMP[1 + round(100 * pmin(heat$pct, pct_max) / pct_max)])
  heat$label <- ifelse(is.na(heat$n_sig), "NA", as.character(heat$n_sig))
  heat$text_col <- ifelse(is.na(heat$n_sig), "grey45", "black")
  D_CELLS_END <- D_CELL0 + length(HEAT_OME_LEVELS) * CELL_H

  heat_cols <- heat %>% distinct(.data$Group, .data$tissue, .data$c, .data$x0, .data$x1)
  heat_grps <- heat_cols %>% group_by(.data$Group) %>%
    summarize(x0 = min(.data$x0), x1 = max(.data$x1), .groups = "drop")
  heat_rows <- data.frame(Ome = HEAT_OME_LEVELS,
                          d = D_CELL0 + (seq_along(HEAT_OME_LEVELS) - 0.5) * CELL_H)

  # colour key under the heatmap
  KEY_X <- c(25.5, 48.5); D_KEY <- c(41.4, 42.9)
  key_n <- 50
  key <- data.frame(i = seq_len(key_n)) %>%
    mutate(x0 = KEY_X[1] + (.data$i - 1) / key_n * diff(KEY_X),
           x1 = KEY_X[1] + .data$i / key_n * diff(KEY_X),
           fill = HEAT_RAMP[1 + round(100 * (.data$i - 0.5) / key_n)])
  key_ticks <- data.frame(v = c(0, pct_max / 2, pct_max)) %>%
    mutate(x = KEY_X[1] + .data$v / pct_max * diff(KEY_X))

  # -- UpSet (old FIG2B) -----------------------------------------------------
  U_SETLAB_X <- 68.4                           # set names end here
  U_AXIS_X <- 69.2                             # bar axis
  U_X0 <- 69.8; UC_W <- 5.6                    # matrix columns
  D_TOP <- 3.6; D_BASE <- 30.2                 # bar area
  D_SET0 <- 32.4; SET_H <- 3.9                 # matrix rows

  totals <- inp$upset %>% group_by(.data$pattern) %>%
    summarize(total = sum(.data$n), .groups = "drop") %>%
    arrange(desc(.data$total), .data$pattern) %>%
    mutate(i = row_number(), x = U_X0 + (.data$i - 0.5) * UC_W)
  n_int <- nrow(totals)
  U_X1 <- U_X0 + n_int * UC_W
  # The tallest bar fills the bar area; ticks stop at or below it.
  y_max <- max(totals$total)
  y_ticks <- pretty(c(0, y_max), n = 3)
  y_ticks <- y_ticks[y_ticks <= y_max]
  bar_scale <- (D_BASE - D_TOP) / y_max
  bar_half <- 0.36 * UC_W

  # Stack order bottom to top: the reverse of OME_LEVELS, as ggplot stacked
  # FIG2B's bars (first level on top).
  stack <- inp$upset %>%
    mutate(Ome = factor(.data$Ome, levels = rev(OME_LEVELS))) %>%
    arrange(.data$pattern, .data$Ome) %>%
    group_by(.data$pattern) %>%
    mutate(top = cumsum(.data$n), bottom = .data$top - .data$n) %>%
    ungroup() %>%
    inner_join(totals, by = "pattern")

  set_rows <- data.frame(set = TISSUE_SETS,
                         d = D_SET0 + (seq_along(TISSUE_SETS) - 0.5) * SET_H)
  dots <- tidyr::expand_grid(pattern = totals$pattern, set = TISSUE_SETS) %>%
    inner_join(totals, by = "pattern") %>%
    inner_join(set_rows, by = "set") %>%
    mutate(on = mapply(function(p, s) s %in% strsplit(p, "&")[[1]],
                       .data$pattern, .data$set))
  links <- dots %>% filter(.data$on) %>% group_by(.data$pattern, .data$x) %>%
    summarize(d0 = min(.data$d), d1 = max(.data$d), n_on = n(), .groups = "drop") %>%
    filter(.data$n_on > 1)

  # The all-three-tissue column is the one the pathway bars describe.
  all3 <- totals %>% filter(.data$pattern == paste(TISSUE_SETS, collapse = "&"))
  if (nrow(all3) != 1) {
    stop("FIG1DE: no features DA in all three tissues, so nothing for the pathway bars to describe",
         call. = FALSE)
  }
  # From just above its count label to just below its last dot.
  D_BOX <- c(D_BASE - all3$total * bar_scale - 3.4,
             D_SET0 + length(TISSUE_SETS) * SET_H + 0.2)

  # -- pathway bars (old FIG2Bii) --------------------------------------------
  P_X0 <- 113.4; P_X1 <- W - 0.3
  D_FRAME <- c(0.6, 46.0)
  D_P0 <- 1.4; D_P1 <- 38.4                    # bar rows
  D_PAXIS <- 38.8
  BAR_X0 <- P_X0 + 0.8; BAR_X1 <- P_X1 - 1.0
  pw <- inp$pathways
  n_p <- nrow(pw)
  row_h <- (D_P1 - D_P0) / n_p
  p_ticks <- pretty(c(0, max(pw$stat)), n = 4)
  p_max <- max(p_ticks)
  pw <- pw %>%
    mutate(k = row_number(),
           d = D_P0 + (.data$k - 0.5) * row_h,
           x1 = BAR_X0 + .data$stat / p_max * (BAR_X1 - BAR_X0))
  p_tick_df <- data.frame(v = p_ticks) %>%
    mutate(x = BAR_X0 + .data$v / p_max * (BAR_X1 - BAR_X0))

  # -- assemble ----------------------------------------------------------------
  p <- ggplot() +
    # heatmap: group strip, tissue names and strip, cells, row labels, key
    annotate("rect", xmin = heat_grps$x0, xmax = heat_grps$x1,
             ymin = Y(D_GRP[2]), ymax = Y(D_GRP[1]),
             fill = group_cols[heat_grps$Group], colour = NA) +
    annotate("text", x = (heat_grps$x0 + heat_grps$x1) / 2, y = Y(mean(D_GRP)),
             label = heat_grps$Group, colour = "white", fontface = "bold", size = pt(FS)) +
    annotate("text", x = (heat_cols$x0 + heat_cols$x1) / 2, y = Y(D_TIS_TXT),
             label = HEAT_TISSUE_SHORT[heat_cols$tissue], size = pt(FS_SMALL)) +
    annotate("rect", xmin = heat_cols$x0, xmax = heat_cols$x1,
             ymin = Y(D_TIS[2]), ymax = Y(D_TIS[1]),
             fill = tissue_cols[heat_cols$tissue], colour = "grey55",
             linewidth = lw(0.25)) +
    annotate("rect", xmin = heat$x0, xmax = heat$x1,
             ymin = Y(heat$d1), ymax = Y(heat$d0),
             fill = heat$fill, colour = "grey30", linewidth = lw(0.3)) +
    annotate("text", x = (heat$x0 + heat$x1) / 2, y = Y((heat$d0 + heat$d1) / 2),
             label = heat$label, colour = heat$text_col, size = pt(FS)) +
    annotate("rect", xmin = H_CHIP[1], xmax = H_CHIP[2],
             ymin = Y(heat_rows$d + CELL_H / 2 - 0.25),
             ymax = Y(heat_rows$d - CELL_H / 2 + 0.25),
             fill = ome_cols[heat_rows$Ome], colour = NA) +
    annotate("text", x = H_LAB_X, y = Y(heat_rows$d), hjust = 1,
             label = HEAT_OME_SHORT[heat_rows$Ome], size = pt(FS)) +
    annotate("rect", xmin = key$x0, xmax = key$x1,
             ymin = Y(D_KEY[2]), ymax = Y(D_KEY[1]), fill = key$fill, colour = NA) +
    annotate("rect", xmin = KEY_X[1], xmax = KEY_X[2],
             ymin = Y(D_KEY[2]), ymax = Y(D_KEY[1]),
             fill = NA, colour = "grey30", linewidth = lw(0.25)) +
    annotate("text", x = KEY_X[1] - 1, y = Y(mean(D_KEY)), hjust = 1,
             label = "% features DA", size = pt(FS_SMALL)) +
    annotate("segment", x = key_ticks$x, xend = key_ticks$x,
             y = Y(D_KEY[2]), yend = Y(D_KEY[2] + 0.6),
             colour = "grey30", linewidth = lw(0.25)) +
    annotate("text", x = key_ticks$x, y = Y(D_KEY[2] + 2.1),
             label = format(key_ticks$v, trim = TRUE), size = pt(FS_SMALL)) +

    # UpSet: set stripes, bars, counts, axis, matrix dots and links
    annotate("rect", xmin = U_AXIS_X, xmax = U_X1,
             ymin = Y(set_rows$d + SET_H / 2 - 0.2), ymax = Y(set_rows$d - SET_H / 2 + 0.2),
             fill = tissue_cols[tolower(set_rows$set)], alpha = 0.45, colour = NA) +
    annotate("text", x = U_SETLAB_X, y = Y(set_rows$d), hjust = 1,
             label = HEAT_TISSUE_SHORT[tolower(set_rows$set)], size = pt(FS)) +
    annotate("rect", xmin = stack$x - bar_half, xmax = stack$x + bar_half,
             ymin = Y(D_BASE - stack$bottom * bar_scale),
             ymax = Y(D_BASE - stack$top * bar_scale),
             fill = ome_cols[as.character(stack$Ome)], colour = NA) +
    annotate("text", x = totals$x, y = Y(D_BASE - totals$total * bar_scale) + 0.4,
             vjust = 0, label = totals$total, size = pt(FS_SMALL)) +
    annotate("segment", x = U_AXIS_X, xend = U_AXIS_X,
             y = Y(D_BASE), yend = Y(D_BASE - max(y_ticks) * bar_scale),
             colour = OUTLINE, linewidth = lw(0.35)) +
    annotate("segment", x = U_AXIS_X, xend = U_X1, y = Y(D_BASE), yend = Y(D_BASE),
             colour = OUTLINE, linewidth = lw(0.35)) +
    annotate("segment", x = U_AXIS_X - 0.6, xend = U_AXIS_X,
             y = Y(D_BASE - y_ticks * bar_scale), yend = Y(D_BASE - y_ticks * bar_scale),
             colour = OUTLINE, linewidth = lw(0.35)) +
    annotate("text", x = U_AXIS_X - 0.9, y = Y(D_BASE - y_ticks * bar_scale), hjust = 1,
             label = format(y_ticks, big.mark = ",", trim = TRUE, scientific = FALSE),
             size = pt(FS_SMALL)) +
    annotate("text", x = U_AXIS_X - 9.6, y = Y((D_TOP + D_BASE) / 2), angle = 90,
             label = "Number of\ndifferential features", lineheight = 0.9,
             size = pt(FS)) +
    annotate("segment", x = links$x, xend = links$x, y = Y(links$d0), yend = Y(links$d1),
             colour = "grey15", linewidth = lw(0.9)) +
    annotate("point", x = dots$x, y = Y(dots$d), size = 1.5,
             colour = ifelse(dots$on, "grey15", "grey80")) +

    # the all-three column, boxed from its count down through its dots, and
    # opened out to the pathway frame (the zoom lines of the old panel)
    annotate("rect", xmin = all3$x - UC_W / 2 + 0.15, xmax = all3$x + UC_W / 2 - 0.15,
             ymin = Y(D_BOX[2]), ymax = Y(D_BOX[1]),
             fill = NA, colour = OUTLINE, linewidth = lw(0.45)) +
    annotate("segment", x = all3$x + UC_W / 2 - 0.15, xend = P_X0,
             y = Y(D_BOX), yend = Y(D_FRAME),
             colour = OUTLINE, linewidth = lw(0.45)) +

    # pathway bars
    annotate("rect", xmin = P_X0, xmax = P_X1, ymin = Y(D_FRAME[2]), ymax = Y(D_FRAME[1]),
             fill = NA, colour = OUTLINE, linewidth = lw(0.45)) +
    annotate("rect", xmin = BAR_X0, xmax = pw$x1,
             ymin = Y(pw$d + 0.42 * row_h), ymax = Y(pw$d - 0.42 * row_h),
             fill = "#E3D3BF", colour = NA) +
    annotate("text", x = BAR_X0 + 0.5, y = Y(pw$d), hjust = 0,
             label = pw$label, colour = "grey10", size = pt(FS_SMALL)) +
    annotate("segment", x = BAR_X0, xend = BAR_X1, y = Y(D_PAXIS), yend = Y(D_PAXIS),
             colour = OUTLINE, linewidth = lw(0.35)) +
    annotate("segment", x = p_tick_df$x, xend = p_tick_df$x,
             y = Y(D_PAXIS), yend = Y(D_PAXIS + 0.6),
             colour = OUTLINE, linewidth = lw(0.35)) +
    annotate("text", x = p_tick_df$x, y = Y(D_PAXIS + 2.0),
             label = format(p_tick_df$v, trim = TRUE), size = pt(FS_SMALL)) +
    # Plain text, not plotmath: plotmath draws its minus from the Symbol font,
    # which base pdf() references without embedding (so some viewers drop the
    # minus), and shrinks the subscript "10" to 4 pt.
    annotate("text", x = (BAR_X0 + BAR_X1) / 2, y = Y(D_PAXIS + 4.9),
             label = "-log10(p)", size = pt(FS)) +

    coord_fixed(ratio = 1, xlim = c(0, W), ylim = c(0, H),
                expand = FALSE, clip = "off") +
    theme_void(base_family = "sans") +
    theme(plot.margin = margin(0, 0, 0, 0))
  p
}

# ---- FIG1DE ----------------------------------------------------------------

fig1de <- function() {
  panel_init("FIG1DE")
  inputs <- cached_fig1de_inputs()
  fig1de_stage("drawing and exporting the panel",
               export_panel(draw_fig1de(inputs), "FIG1DE"))
}

run_panels(list(FIG1DE = fig1de))

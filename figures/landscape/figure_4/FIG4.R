#!/usr/bin/env Rscript
# Figure 4 — Clustering and PLIER latent variables
#
# Panels:  FIG4A  curated transcriptomics pathways enriched in the acute
#                 response (CAMERA-PR)
#          FIG4B  the same over global proteomics
#          FIG4C  fuzzy c-means cluster centroid trajectories, labelled
#          FIG4D  cluster ome composition and top pathway enrichment
#          FIG4E  cluster centroid trajectories, peak-spaced labels
#          FIG4F  VEGF signalling features in the late muscle cluster
#          FIG4G  cross-tissue RNA latent variables against the acute response
#          FIG4H  top pathways of those latent variables
#          FIG4I  TAMALIN transcript trajectory in adipose, blood and muscle
#
# FIG4G and FIG4H read the cross-tissue PLIER fit, which analysis/04_plier.R
# produces and no figure script refits. Until it has been run those two report
# SKIPPED with the command to run; the other seven panels build without it.
#
#   Rscript figures/landscape/analysis/04_plier.R   once, hours on a cold start
#   Rscript figures/landscape/FIG4.R                every panel
#   Rscript figures/landscape/FIG4.R FIG4D          one panel

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(dplyr)
  library(ggnewscale)
  library(ggplot2)
  library(gplots)
  library(patchwork)
  library(pheatmap)
  library(tidyr)
  library(MotrpacHumanPreSuspensionAnalysis)
})

# The folder this script is in, however it was started (Rscript, source(), or
# RStudio). Same locator as FIG3.R.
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
  if (nzchar(root)) return(file.path(root, "figure_4"))
  if (file.exists("FIG4.R")) return(normalizePath("."))
  stop("cannot tell where FIG4.R is. Run it with Rscript, source() it by ",
       "path, or set LANDSCAPE_ROOT to the figures/landscape directory.",
       call. = FALSE)
}
here <- script_dir()
if (!nzchar(Sys.getenv("LANDSCAPE_ROOT", unset = ""))) {
  Sys.setenv(LANDSCAPE_ROOT = normalizePath(file.path(here, ".."), winslash = "/"))
}
source(file.path(here, "..", "lib", "panel_export.R"))
source(file.path(here, "..", "lib", "highlights.R"))
source(file.path(here, "plier_helpers.R"))
source(file.path(here, "..", "lib", "single_feature_helpers.R"))
source(file.path(here, "..", "single_feature_plots.R"))
source(file.path(here, "FIG4_ED5_helpers.R"))

# ---- shared ----------------------------------------------------------------

# Printed sizes, pt. The panels this script draws itself (c, d, e, g, h, i) are
# drawn at the size they are placed at in the assembled figure
# (config/panel_map.json), so these are the sizes on the page. a, b and f come
# from package functions with fixed 12.6 pt fonts; assemble/ scales those to
# 5 pt (assemble/layouts/figure_4.json).
FIG4_FS <- 6          # labels, axes, legends
FIG4_FS_SMALL <- 5    # the cluster numbers in their circles
FIG4_FS_TITLE <- 6
# Tissue order across the c-means panels. The same three names as the helper's
# CMEANS_TISSUES, which is the heatmap strip order; this is the panel layout
# order, and FIG4C, FIG4D and FIG4E all read left to right in it.
TISSUE_ORDER <- c("adipose", "blood", "muscle")

# FIG4C sits directly on FIG4D, and the two share one plot area: the same left
# gutter (c's EE/RE labels; d's "# features" axis and pathway name) and the same
# right margin, both fixed in mm. FIG4C also gives each tissue the width d gives
# it (one share per cluster), so the tissue sections line up down the figure.
FIG4CD_GUTTER_MM <- 13.5
FIG4CD_RIGHT_MM <- 1

#' Draw a patchwork with everything left of its first panel padded out to
#' `left_mm`, and everything right of its last panel to `right_mm`.
fig4cd_draw_fixed <- function(plot, panel, left_mm = FIG4CD_GUTTER_MM,
                              right_mm = FIG4CD_RIGHT_MM) {
  g <- patchwork::patchworkGrob(plot)
  panels <- g$layout[grepl("^panel", g$layout$name), , drop = FALSE]
  l <- min(panels$l)
  r <- max(panels$r)
  n <- length(g$widths)
  mm <- function(i) {
    if (!length(i)) return(0)
    sum(vapply(i, function(j) grid::convertWidth(g$widths[j], "mm", valueOnly = TRUE),
               numeric(1)))
  }
  left <- mm(seq_len(l - 1L))
  right <- if (r < n) mm(seq.int(r + 1L, n)) else 0
  if (left > left_mm + 0.05 || right > right_mm + 0.05) {
    warning(sprintf("%s: its labels need %.1f mm left / %.1f mm right, more than the shared %g / %g mm; c and d will not line up",
                    panel, left, right, left_mm, right_mm), call. = FALSE)
  }
  g$widths[1] <- g$widths[1] + grid::unit(max(0, left_mm - left), "mm")
  g$widths[n] <- g$widths[n] + grid::unit(max(0, right_mm - right), "mm")
  # No grid.newpage(): export_panel() has already opened the page, and building
  # the grob above marks it used, so a new page here leaves a blank first page.
  grid::grid.draw(g)
}

# FIG4A and FIG4B do NOT share a CAMERA load: they call plot_enrich_heatmap()
# with different omes and different curated selections, so there is one result
# per panel and nothing to memoise.
#
# The c-means frame IS shared, and is memoised in helpers/FIG4_ED5.R rather than
# here: cmeans_plot_frame() takes no arguments, and ED5's panels and the
# cross-tissue heatmaps' row annotation want the same frame.

# One plier_selection("rna") pass behind FIG4G and FIG4H. Lazy and memoised: the
# fit is hundreds of megabytes and is not read at all when neither panel is
# selected, nor when analysis/04_plier.R has not been run.
rna_plier <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      cache <<- plier_selection("rna")
    }
    cache
  }
})

# ---- FIG4A and FIG4B share one z-score colour range ------------------------

# plot_enrich_heatmap() scales each panel's colours to that panel's own largest
# |z|, so a and b drew the same colour at different z. Both now use one
# symmetric range, the largest |z| either panel draws, and the figure carries one
# key for both (drawn by FIG4A, horizontal; assemble/layouts/figure_4.json).
#
# The rows are found the way plot_enrich_heatmap() finds them: contrast type,
# ome and tissues, sets tested in more than one tissue, sets significant
# somewhere, then the curated ids.
fig4ab_rows <- function(panel, ome, padj_cutoff = 0.05) {
  ids <- sprintf("%05d", as.numeric(gsub("[^[:digit:]]", "",
                                         highlight_pathways(panel)$set_id)))
  x <- MotrpacHumanPreSuspensionAnalysis::CAMERA_RESULTS |>
    filter(.data$contrast_type == "exercise_with_controls",
           .data$assay == ome,
           .data$tissue %in% c("adipose", "blood", "muscle"))
  if (length(unique(x$tissue)) > 1L) {
    x <- filter(x, length(unique(.data$tissue)) > 1L, .by = "set")
  }
  x |>
    filter(any(.data$adj_p_value < padj_cutoff), .by = "set") |>
    filter(as.character(.data$set_id) %in% ids)
}

fig4ab_z_limit <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      z <- c(fig4ab_rows("FIG4A", "transcript-rna-seq")$z.std,
             fig4ab_rows("FIG4B", "prot-pr")$z.std)
      cache <<- ceiling(max(abs(z), na.rm = TRUE) * 10) / 10
    }
    cache
  }
})

FIG4AB_COLORS <- c("#3366ff", "darkred")   # plot_enrich_heatmap()'s defaults

#' Run `draw` with the package's heatmap colour function swapped for one fixed
#' at +/- the shared limit; the original is put back afterwards.
fig4ab_with_shared_z <- function(draw) {
  limit <- fig4ab_z_limit()
  ns <- asNamespace("MotrpacHumanPreSuspensionAnalysis")
  original <- get(".enrich_heatmap_color_function", envir = ns)
  shared <- function(statistics, colors = FIG4AB_COLORS) {
    if (max(abs(statistics), na.rm = TRUE) > limit + 1e-9) {
      warning("a z-score is outside the shared FIG4A/B range +/-", limit,
              "; it is drawn at the end colour", call. = FALSE)
    }
    list(breaks = c(-limit, 0, limit),
         colors = c(colors[1L], "white", colors[2L]))
  }
  utils::assignInNamespace(".enrich_heatmap_color_function", shared,
                           "MotrpacHumanPreSuspensionAnalysis")
  on.exit(utils::assignInNamespace(".enrich_heatmap_color_function", original,
                                   "MotrpacHumanPreSuspensionAnalysis"))
  draw()
}

# ---- FIG4A — curated transcriptomics pathways ------------------------------

# CAMERA-PR over the transcriptomics differential analysis, drawn as a bubble
# heatmap: one row per pathway, one column per tissue x modality x timepoint
# contrast, colour the z-score and the bubble the significance. Only the
# exercise-with-controls contrasts are drawn, which is the delta-delta against
# the control arm rather than the raw post-versus-pre change.
#
# The twelve pathways are a hand selection, in config/highlights.json. The test
# itself is not recomputed here: CAMERA_RESULTS in the Analysis package is the
# published run over all three tissues, and this panel selects rows from it.
#
# Adipose, blood and muscle at once. plot_enrich_heatmap() keeps only sets
# tested in at least two tissues, so a pathway measured in one is dropped rather
# than drawn as a row of blanks.

fig4a <- function() {
  panel_init("FIG4A")

  # ---- the curated selection ----

  curated <- highlight_pathways("FIG4A")

  message(sprintf("        FIG4A: %d curated pathway(s) requested",
                  nrow(curated)))

  # ---- plot ----

  # One row label shortened for print. The package truncates this Reactome set
  # to "REACTOME_HSP90_CHAPERONE_CYCLE_FOR_STEROID_HORMONE...(12755)", twice
  # the length of every other row, and that one label sets the panel's width:
  # at 5 pt it is what kept panels a and b from sharing a row in Figure 4. The
  # full name is ...FOR_STEROID_HORMONE_RECEPTORS_SHR_IN_THE_PRESENCE_OF_LIGAND.
  # Only the label drawn changes; the statistics are CAMERA_RESULTS' own.
  FIG4A_LABELS <- c("12755" = "REACTOME_HSP90_CHAPERONE_CYCLE_(SHR)")
  camera <- MotrpacHumanPreSuspensionAnalysis::CAMERA_RESULTS
  camera$set_short <- as.character(camera$set_short)
  relabel <- as.character(camera$set_id) %in% names(FIG4A_LABELS)
  camera$set_short[relabel] <- FIG4A_LABELS[as.character(camera$set_id[relabel])]

  heatmap <- MotrpacHumanPreSuspensionAnalysis::plot_enrich_heatmap(
    x = camera,
    set_ids = curated$set_id,
    selected_ome = "transcript-rna-seq",
    selected_tissues = c("adipose", "blood", "muscle"),
    contrast_type = "exercise_with_controls",
    return_drawing = TRUE
  )

  message(sprintf("        FIG4A: drawing %d pathway(s) on a %.1f x %.1f in page; shared z range +/-%.1f",
                  heatmap$n_sets, heatmap$width, heatmap$height, fig4ab_z_limit()))

  # The one z-score key for a and b, horizontal, drawn in the empty bottom-left
  # corner of this page at the package's 12.6 pt so it scales to 5 pt with the
  # rest of the panel. It sits 0.3 in from the page's bottom-left corner; the
  # assembler clips it out from there (the a_zkey entry) and places it under the
  # heatmap.
  limit <- fig4ab_z_limit()
  tick <- floor(limit)
  zkey <- ComplexHeatmap::Legend(
    col_fun = circlize::colorRamp2(c(-limit, 0, limit),
                                   c(FIG4AB_COLORS[1], "white", FIG4AB_COLORS[2])),
    at = c(-tick, 0, tick), labels = c(-tick, 0, tick),
    title = "Z-score", title_position = "leftcenter",
    direction = "horizontal", border = "black",
    legend_width = grid::unit(1.6, "in"), grid_height = grid::unit(0.16, "in"),
    title_gp = grid::gpar(fontsize = 12.6, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 12.6)
  )
  draw <- function() {
    fig4ab_with_shared_z(heatmap$draw)
    grid::upViewport(0)
    ComplexHeatmap::draw(zkey, x = grid::unit(0.3, "in"), y = grid::unit(0.3, "in"),
                         just = c("left", "bottom"))
  }

  export_panel(draw, "FIG4A",
               width = heatmap$width, height = heatmap$height)
}

# ---- FIG4B — curated proteomics pathways -----------------------------------

# FIG4A over the global proteomics differential analysis instead of the
# transcriptomics one: the same CAMERA-PR results, the same bubble heatmap, the
# same exercise-with-controls contrasts, eight curated pathways rather than
# twelve.
#
# prot-pr is assayed in fewer tissues than transcriptomics, so this panel is
# narrower than FIG4A. The tissue set is not restricted here — the filter to
# sets tested in at least two tissues decides what is left, and which tissues
# those are is a property of the assay rather than of this figure.

fig4b <- function() {
  panel_init("FIG4B")

  # ---- the curated selection ----

  curated <- highlight_pathways("FIG4B")

  message(sprintf("        FIG4B: %d curated pathway(s) requested",
                  nrow(curated)))

  # ---- plot ----

  heatmap <- MotrpacHumanPreSuspensionAnalysis::plot_enrich_heatmap(
    x = MotrpacHumanPreSuspensionAnalysis::CAMERA_RESULTS,
    set_ids = curated$set_id,
    selected_ome = "prot-pr",
    selected_tissues = c("adipose", "blood", "muscle"),
    contrast_type = "exercise_with_controls",
    return_drawing = TRUE
  )

  message(sprintf("        FIG4B: drawing %d pathway(s) on a %.1f x %.1f in page; shared z range +/-%.1f",
                  heatmap$n_sets, heatmap$width, heatmap$height, fig4ab_z_limit()))

  export_panel(function() fig4ab_with_shared_z(heatmap$draw), "FIG4B",
               width = heatmap$width, height = heatmap$height)
}

# ---- FIG4C — cluster centroid trajectories, labelled -----------------------

# Every cluster in every tissue, one sparkline each, grouped into columns by the
# timepoint that cluster peaks at. Reading across the panel is reading when a
# response happens: the early column, then the middle, then late, within each
# tissue in turn.
#
# Two header strips run above — tissue, then peak timepoint — coloured from the
# package palettes so the column a sparkline sits in is legible without axis
# text. The sparklines themselves carry none: at half an inch per column the
# trajectories are shape, not measurement, and every panel shares one y scale so
# heights are comparable across the figure.
#
# Unlike FIG4E this labels EVERY cluster. Where the spread runs out of
# timepoints the leftovers fall back to their own peak and share one, which is
# the price of naming them all.

fig4c <- function() {
  panel_init("FIG4C")

  # ---- data ----

  centroids <- cmeans_plot_frame()

  # The columns: one per tissue x peak timepoint that any cluster actually falls
  # into. A peak group with no cluster in it draws no column rather than an empty
  # one, which is why this comes from the data and the ORDER comes from here.
  PEAK_ORDER <- c("P15-45M", "P3.5/4H", "P24H")

  groups <- unique(centroids[, c("tissue", "peak_timepoint")])
  groups <- groups[groups$tissue %in% TISSUE_ORDER &
                     groups$peak_timepoint %in% PEAK_ORDER, , drop = FALSE]
  groups <- groups[order(match(groups$tissue, TISSUE_ORDER),
                         match(groups$peak_timepoint, PEAK_ORDER)), , drop = FALSE]
  groups$column <- seq_len(nrow(groups))

  if (nrow(groups) == 0) {
    stop("no cluster peaks at any of the declared timepoints: ",
         paste(PEAK_ORDER, collapse = ", "), call. = FALSE)
  }

  # One y scale for the whole figure, headroom included, so a tall trajectory in
  # muscle and a flat one in adipose are drawn on the same ruler.
  LABEL_OFFSET <- 0.3
  y_limits <- c(min(centroids$value, na.rm = TRUE),
                max(centroids$value + LABEL_OFFSET, na.rm = TRUE))

  # ---- one column ----

  sparkline <- function(tissue, peak, first) {
    rows <- centroids[centroids$tissue == tissue &
                        centroids$peak_timepoint == peak, , drop = FALSE]
    rows$cluster <- as.character(rows$cluster)
    # See FIG4E: the axis factor spans every tissue, but only blood has P10M.
    rows$timepoint_short <- droplevels(rows$timepoint_short)

    # Ranked on distance from zero in either direction: a column of strongly
    # negative clusters would otherwise place every label at whichever timepoint
    # happened to be least negative.
    placed <- cmeans_label_positions(rows, fallback = TRUE, score = "abs")
    placed <- cmeans_apply_label_overrides(placed, tissue)

    labels <- merge(rows, placed, by = c("cluster", "timepoint_short"))
    labels$y <- labels$value + LABEL_OFFSET

    colors <- unique(rows[, c("cluster", "cluster_color")])
    colors <- stats::setNames(colors$cluster_color, colors$cluster)

    p <- ggplot(rows, aes(x = .data$timepoint_short, y = .data$value,
                          group = .data$cluster)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50",
                 linewidth = 0.25) +
      geom_line(color = "black", linewidth = 0.6, alpha = 0.7) +
      geom_line(aes(color = .data$cluster), linewidth = 0.5, alpha = 0.9) +
      # The cluster number, 5 pt bold, in a circle just big enough for "13".
      geom_point(data = labels, aes(y = .data$y, fill = .data$cluster),
                 shape = 21, color = "black", size = 2.7, stroke = 0.2) +
      geom_text(data = labels, aes(y = .data$y, label = .data$cluster),
                color = "black", size = FIG4_FS_SMALL / .pt, fontface = "bold") +
      scale_color_manual(values = colors, guide = "none") +
      scale_fill_manual(values = colors, guide = "none") +
      scale_y_continuous(limits = y_limits,
                         expand = expansion(mult = c(0.08, 0.16))) +
      coord_cartesian(clip = "off") +
      labs(x = NULL, y = NULL) +
      theme_bw(base_size = FIG4_FS) +
      theme(
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank(),
        legend.position = "none",
        panel.spacing = unit(0, "lines"),
        # 0.5 pt either side: the header strips span the columns in width
        # units, so the gaps between columns are kept small.
        plot.margin = margin(1, 0.5, 1, 0.5, "pt")
      )

    # Only the leftmost column names the arms.
    if (first) {
      p + facet_grid(arm ~ ., switch = "y") +
        theme(strip.text.y = element_text(size = FIG4_FS, angle = 0),
              strip.background = element_blank())
    } else {
      p + facet_grid(arm ~ .) + theme(strip.text.y = element_blank())
    }
  }

  columns <- lapply(seq_len(nrow(groups)), function(i) {
    sparkline(groups$tissue[i], groups$peak_timepoint[i], first = i == 1L)
  })

  # ---- header strips ----

  # Blood's column reads "P10-45M" because its P10M peaks were folded in; the
  # other tissues have no P10M to fold. Label only — the grouping already merged.
  groups$display <- ifelse(groups$tissue == "blood" &
                             groups$peak_timepoint == "P15-45M",
                           "P10-45M", groups$peak_timepoint)
  groups$timepoint_key <- names(CMEANS_TIMEPOINTS)[
    match(groups$peak_timepoint, unname(CMEANS_TIMEPOINTS))]

  timepoint_colors <- MotrpacHumanPreSuspensionAnalysis::HUMAN_ACUTE_TIMEPOINT_COLORS[
    unique(groups$timepoint_key)]
  if (anyNA(timepoint_colors)) {
    stop("timepoint not in HUMAN_ACUTE_TIMEPOINT_COLORS: ",
         paste(unique(groups$timepoint_key)[is.na(timepoint_colors)],
               collapse = ", "), call. = FALSE)
  }

  # Each tissue as wide as FIG4D draws it: one share per cluster, split evenly
  # across that tissue's peak columns. d orders its clusters tissue by tissue,
  # so with the same gutters (fig4cd_draw_fixed) the tissue sections line up.
  clusters_per_tissue <- table(factor(
    unique(centroids[centroids$peak_timepoint %in% PEAK_ORDER,
                     c("tissue", "cluster")])$tissue, levels = TISSUE_ORDER))
  columns_per_tissue <- table(factor(groups$tissue, levels = TISSUE_ORDER))
  widths <- as.numeric(clusters_per_tissue[groups$tissue] /
                         columns_per_tissue[groups$tissue])
  groups$xmax <- cumsum(widths)
  groups$xmin <- groups$xmax - widths

  # The header strips span the columns in the same width units.
  strip_x <- scale_x_continuous(limits = c(0, sum(widths)), expand = c(0, 0))

  peak_strip <- ggplot(groups) +
    geom_rect(aes(xmin = .data$xmin, xmax = .data$xmax,
                  ymin = 0, ymax = 1, fill = .data$timepoint_key), color = NA) +
    geom_text(aes(x = (.data$xmin + .data$xmax) / 2, y = 0.5, label = .data$display),
              color = "black", fontface = "bold", size = FIG4_FS / .pt) +
    scale_fill_manual(values = timepoint_colors, guide = "none") +
    strip_x + scale_y_continuous(expand = c(0, 0)) + theme_void()

  tissue_spans <- do.call(rbind, lapply(split(groups, groups$tissue), function(g) {
    data.frame(tissue = g$tissue[1], centre = (min(g$xmin) + max(g$xmax)) / 2,
               xmin = min(g$xmin), xmax = max(g$xmax),
               stringsAsFactors = FALSE)
  }))

  tissue_strip <- ggplot(tissue_spans) +
    geom_rect(aes(xmin = .data$xmin, xmax = .data$xmax, ymin = 0, ymax = 1,
                  fill = .data$tissue), color = NA) +
    geom_text(aes(x = .data$centre, y = 0.5, label = .data$tissue),
              color = "black", fontface = "bold", size = FIG4_FS / .pt) +
    scale_fill_manual(values = cmeans_tissue_colors(TISSUE_ORDER), guide = "none") +
    strip_x + scale_y_continuous(expand = c(0, 0)) + theme_void()

  # ---- plot ----
  # One flat layout, header strips spanning every column, so the first panel
  # column is the same for all three rows and the gutter can be fixed.
  n <- nrow(groups)
  design <- c(patchwork::area(1, 1, 1, n), patchwork::area(2, 1, 2, n),
              do.call(c, lapply(seq_len(n), function(i) patchwork::area(3, i))))
  # Strip heights fixed in mm so 6 pt labels fit them at any panel height.
  combined <- patchwork::wrap_plots(c(list(tissue_strip, peak_strip), columns),
                                    design = design) +
    patchwork::plot_layout(widths = widths,
                           heights = grid::unit(c(2.8, 2.6, 1), c("mm", "mm", "null"))) +
    # No outer margin: d sits directly under this panel in the figure.
    patchwork::plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0)))

  export_panel(function() fig4cd_draw_fixed(combined, "FIG4C"), "FIG4C")
}

# ---- FIG4D — cluster ome composition and top pathway enrichment ------------

# Three registers over one shared x axis of tissue x cluster: the cluster number,
# then how many features of each ome fall in it, then which curated pathways it
# is enriched for and how much of each pathway it accounts for.
#
# Clusters are ordered tissue by tissue and, within a tissue, by when they peak
# and in which direction — the same grouping that colours FIG4C. Reading left to
# right is reading the response in time.
#
# The pathway rows are ordered by clustering the enrichment matrix, so pathways
# that light up in the same clusters sit together. Adipose is excluded from that
# clustering: it enriches for far fewer sets than the other two and would
# otherwise dominate the distance.

fig4d <- function() {
  panel_init("FIG4D")

  BASE_SIZE <- FIG4_FS
  TEXT_SIZE <- FIG4_FS_SMALL / .pt  # the cluster numbers, 5 pt
  POINT_MAX <- 3.2                  # the largest enrichment dot
  CIRCLE_SIZE <- 3                  # the cluster circles, room for "13" at 5 pt
  KEY_PT <- 6
  # The one pathway this panel draws (cmeans_pathway_label(), "VEGFA/VEGFR2
  # Signaling"), shortened to fit the left gutter it shares with FIG4C.
  FIG4D_PATHWAY_SHORT <- "VEGF\nsignaling"

  # ---- the x axis: tissue x cluster, ordered by when the cluster peaks ----

  centroids <- cmeans_plot_frame()

  cluster_meta <- unique(centroids[, c("tissue", "cluster", "peak_timepoint",
                                       "peak_sign", "peak_group")])
  cluster_meta$tissue <- factor(cluster_meta$tissue, levels = TISSUE_ORDER)

  # Peak group order: every timepoint, positive before negative, so the columns
  # run forwards in time within each tissue.
  PEAK_ORDER <- c("P15-45M", "P3.5/4H", "P24H")
  group_levels <- as.vector(t(outer(PEAK_ORDER, c("Positive", "Negative"),
                                    paste, sep = "_")))
  cluster_meta$peak_group <- factor(cluster_meta$peak_group, levels = group_levels)

  cluster_meta <- cluster_meta[order(cluster_meta$tissue, cluster_meta$peak_group,
                                     as.integer(cluster_meta$cluster)), ,
                               drop = FALSE]
  cluster_meta <- cluster_meta[!is.na(cluster_meta$peak_group), , drop = FALSE]
  cluster_meta$label <- paste(cluster_meta$cluster, cluster_meta$tissue, sep = " - ")
  cluster_meta$label <- factor(cluster_meta$label, levels = cluster_meta$label)

  # One colour per tissue x cluster, keyed by the same label the x axis uses, so
  # the circle above a column is the colour that cluster carries in FIG4C.
  colour_lookup <- unique(centroids[, c("tissue", "cluster", "cluster_color")])
  colour_lookup$label <- paste(colour_lookup$cluster, colour_lookup$tissue,
                               sep = " - ")
  cluster_colors <- stats::setNames(
    colour_lookup$cluster_color[match(levels(cluster_meta$label),
                                      colour_lookup$label)],
    levels(cluster_meta$label)
  )
  if (anyNA(cluster_colors)) {
    stop("cluster with no colour: ",
         paste(names(cluster_colors)[is.na(cluster_colors)], collapse = ", "),
         call. = FALSE)
  }

  # ---- register 2: how many features of each ome per cluster ----

  assignments <- cmeans_hard_assignments()
  assignments <- assignments[!is.na(assignments$cluster), , drop = FALSE]

  # The ome's display name. metab is set explicitly: assay_codes carries a row per
  # metabolomics PLATFORM, so joining on it alone would split one cluster's
  # metabolites across a dozen legend entries.
  ome_text <- MotrpacBicQC::assay_codes[, c("assay_code", "omics_text")]
  ome_text <- unique(ome_text[!is.na(ome_text$assay_code), ])

  composition <- assignments |>
    count(.data$tissue, .data$cluster, .data$assay, name = "Count") |>
    left_join(ome_text, by = c("assay" = "assay_code"),
              relationship = "many-to-many") |>
    mutate(omics_text = if_else(.data$assay == "metab", "Metabolomics",
                                .data$omics_text)) |>
    filter(!is.na(.data$omics_text)) |>
    distinct(.data$tissue, .data$cluster, .data$assay, .data$omics_text,
             .data$Count) |>
    mutate(label = paste(.data$cluster, .data$tissue, sep = " - ")) |>
    filter(.data$label %in% levels(cluster_meta$label)) |>
    mutate(label = factor(.data$label, levels = levels(cluster_meta$label)))

  # ---- register 3: which curated pathways each cluster is enriched for ----

  # One pathway, the cmeans selection in config/highlights.json. The panel is
  # about where the VEGF signature lands across the clusters; ED5B draws the
  # fifteen curated sets.
  pathway <- cmeans_pathway()
  pathway_label <- cmeans_pathway_label()

  hits <- cmeans_ora_hits()
  hits$label <- paste(as.character(as.numeric(hits$cluster)), hits$tissue,
                      sep = " - ")

  enrichment <- hits |>
    filter(.data$set == pathway | as.character(.data$set_id) == pathway,
           .data$label %in% levels(cluster_meta$label)) |>
    left_join(ome_text, by = c("assay" = "assay_code"),
              relationship = "many-to-many") |>
    mutate(omics_text = if_else(.data$assay == "metab", "Metabolomics",
                                .data$omics_text)) |>
    # The share of the cluster that belongs to the pathway.
    mutate(included_ratio = .data$set_size_in_cluster / .data$cluster_size) |>
    distinct(.data$label, .data$omics_text, .data$included_ratio) |>
    mutate(label = factor(.data$label, levels = levels(cluster_meta$label)),
           set = pathway_label)

  # Dots are sized on ED5B's scale, the range over every curated pathway, so the
  # VEGF dots here are the size they are in the full grid.
  curated_sets <- highlight_pathways("ED5B")$set
  size_limits <- range(hits$set_size_in_cluster[hits$set %in% curated_sets] /
                         hits$cluster_size[hits$set %in% curated_sets])

  if (nrow(enrichment) == 0) {
    stop("'", pathway, "' is not enriched in any cluster.",
         "\n  The cmeans selection in config/highlights.json names it.", call. = FALSE)
  }
  message(sprintf("        FIG4D: %s enriched in %d of %d clusters",
                  pathway_label, length(unique(enrichment$label)),
                  nlevels(cluster_meta$label)))

  # One row, so there is nothing to order and nothing to cluster. The legacy ran
  # a hierarchical clustering here to group fifteen pathways that behaved alike.
  #
  # ED5B colours those fifteen by position in that clustering, recycling
  # CMEANS_SET_PALETTE down the rows. VEGF lands second and is #006400. One row
  # cannot compute a position in an ordering it does not build, so the hue is a
  # literal here; re-derive it after a re-clustering by building ED5B and reading
  # the VEGF row.
  VEGF_ROW_COLOR <- "#006400"

  set_colors <- stats::setNames(VEGF_ROW_COLOR, pathway_label)
  set_order <- pathway_label

  # ---- the tissue bands behind the dot plot ----

  bands <- do.call(rbind, lapply(split(cluster_meta, cluster_meta$tissue), function(g) {
    if (nrow(g) == 0) return(NULL)
    idx <- match(as.character(g$label), levels(cluster_meta$label))
    data.frame(tissue = as.character(g$tissue[1]),
               xmin = min(idx) - 0.5, xmax = max(idx) + 0.5,
               stringsAsFactors = FALSE)
  }))

  # ---- plot ----

  # Legend order follows the stack. With the axis reversed the stack is drawn from
  # the top down, so reverse = TRUE keeps the key in the order the bars read.
  circles <- ggplot(cluster_meta, aes(x = .data$label, y = 1)) +
    geom_point(aes(fill = .data$label), shape = 21, size = CIRCLE_SIZE,
               color = "black", show.legend = FALSE) +
    geom_text(aes(label = .data$cluster), size = TEXT_SIZE) +
    # No padding either side, in all three registers: the columns fill the plot
    # width, which FIG4C matches tissue by tissue.
    scale_x_discrete(drop = FALSE, expand = c(0, 0)) +
    scale_fill_manual(values = cluster_colors) +
    # The same x range as the bar and dot registers, whose bars and tissue bands
    # reach half a column past the first and last cluster. Without this the
    # circle row spans centre to centre and the circles drift off their columns
    # towards the ends. clip off: the end circles reach past the panel edge.
    coord_cartesian(xlim = c(0.5, nlevels(cluster_meta$label) + 0.5),
                    expand = FALSE, clip = "off") +
    theme_void(base_size = BASE_SIZE) +
    # No top margin: FIG4C sits directly on this row in the figure.
    theme(plot.margin = margin(t = 0, unit = "pt"))

  # fill is mapped INSIDE geom_col, not at the top level. ggnewscale gives the new
  # scale to layers added after new_scale_fill(), and a top-level aes is bound
  # before it — which silently left every bar on the default grey.
  bars <- ggplot(composition, aes(x = .data$label, y = .data$Count)) +
    # The tissue bands run behind this register too, so a column belongs to a
    # tissue for its whole height rather than only where the dots are.
    geom_rect(data = bands, aes(xmin = .data$xmin, xmax = .data$xmax,
                                fill = .data$tissue),
              ymin = -Inf, ymax = Inf, alpha = 0.2, inherit.aes = FALSE) +
    scale_fill_manual(values = cmeans_tissue_colors(TISSUE_ORDER)) +
    guides(fill = "none") +
    new_scale_fill() +
    geom_col(aes(fill = .data$omics_text), width = 0.8) +
    scale_x_discrete(drop = FALSE, expand = c(0, 0)) +
    # Bars hang DOWN from the cluster circles rather than rising from a baseline,
    # so the three registers read top to bottom in one direction: which cluster,
    # then what it is made of, then what it is enriched for.
    # Three ticks: at print height the register is ~12 mm, too short for six.
    scale_y_reverse(breaks = function(l) pretty(c(0, max(abs(l))), n = 2),
                    # 0, 1k, 2k: short tick labels keep the gutter FIG4C shares narrow.
                    labels = function(b) ifelse(b == 0, "0", paste0(b / 1000, "k")),
                    expand = expansion(mult = c(0.05, 0))) +
    scale_fill_manual(name = "Omics Layer",
                      values = MotrpacHumanPreSuspensionAnalysis::HUMAN_OME_COLORS) +
    labs(x = NULL, y = "# features") +
    theme_minimal(base_size = BASE_SIZE) +
    theme(
      axis.text.x = element_blank(),
      axis.text.y = element_text(size = FIG4_FS, colour = "black"),
      axis.title.y = element_text(size = FIG4_FS, lineheight = 0.9),
      axis.ticks.x = element_blank(),
      panel.grid.major.x = element_line(),
      panel.grid.major.y = element_line(color = NA),
      panel.grid.minor.y = element_line(color = NA),
      plot.margin = margin(t = 0.1, b = 0.1, unit = "pt"),
      # Its key is drawn by the dot register below, in one row with the size
      # key, so the 37 columns keep the panel's width.
      legend.position = "none"
    )

  dots <- ggplot(enrichment, aes(x = .data$label, y = .data$set)) +
    geom_rect(data = bands, aes(xmin = .data$xmin, xmax = .data$xmax,
                                fill = .data$tissue),
              ymin = -Inf, ymax = Inf, alpha = 0.2, inherit.aes = FALSE) +
    scale_fill_manual(values = cmeans_tissue_colors(TISSUE_ORDER)) +
    guides(fill = "none") +
    # A second fill scale on one plot: the bands are filled by tissue and the dots
    # by ome, and ggplot allows one scale per aesthetic without this.
    new_scale_fill() +
    geom_hline(aes(yintercept = .data$set, color = .data$set), alpha = 0.6) +
    # show.legend = TRUE: the key shows every ome on the scale, not only the
    # omes this register happens to have dots for.
    geom_point(aes(size = .data$included_ratio, fill = .data$omics_text),
               shape = 21, color = "black", show.legend = TRUE) +
    scale_color_manual(values = set_colors) +
    # Every ome the bars above draw, not only those with a dot, so this one key
    # serves both registers.
    scale_fill_manual(name = "Omics Layer",
                      values = MotrpacHumanPreSuspensionAnalysis::HUMAN_OME_COLORS,
                      limits = intersect(c("Transcriptomics", "Proteomics",
                                           "Phosphoproteomics", "Metabolomics"),
                                         unique(composition$omics_text)),
                      drop = FALSE, na.translate = FALSE) +
    # drop = FALSE is load-bearing. A discrete scale shows only the levels present
    # in ITS OWN data, so a cluster with no enrichment was dropped from this
    # register alone — compressing 37 columns to 21 and sliding every dot out from
    # under the bar it belongs to. The registers must share one x.
    scale_x_discrete(drop = FALSE, expand = c(0, 0)) +
    # The pathway named short, on two lines, so it fits the gutter FIG4C shares.
    scale_y_discrete(expand = expansion(mult = c(0.6, 0.6)),
                     labels = function(x) rep(FIG4D_PATHWAY_SHORT, length(x))) +
    scale_size_continuous(range = c(1, POINT_MAX), limits = size_limits) +
    # No y title. With one pathway the row label already names it, and patchwork
    # stacks this title into the same gutter as "Number of Features" above, where
    # the two overprint.
    labs(x = NULL, y = NULL, size = "Included Ratio") +
    theme_minimal(base_size = BASE_SIZE) +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_text(color = unname(set_colors[set_order]), size = FIG4_FS),
      axis.ticks.y = element_line(),
      panel.grid.major.x = element_line(color = "grey90"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      # Both keys, ome and size, in one row under the panel.
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(0.6, "mm"),
      legend.spacing.x = unit(2.5, "mm"),
      legend.key.spacing.x = unit(0.2, "mm"),
      legend.key.height = unit(2.6, "mm"),
      legend.title = element_text(size = FIG4_FS),
      legend.text = element_text(size = FIG4_FS),
      plot.margin = margin(t = 0.1, unit = "pt")
    ) +
    guides(color = "none",
           # Narrow keys: by default each key is as wide as the largest size
           # key, which spreads the four omes across the row.
           fill = guide_legend(order = 1, nrow = 1,
                               override.aes = list(shape = 22, size = 2.6, colour = NA),
                               theme = theme(legend.key.width = unit(2.2, "mm"))),
           size = guide_legend(order = 2, nrow = 1, override.aes = list(fill = "white")))

  # The circle row in mm, so 5 pt numbers always fit their circles; the dot row
  # is one pathway, a sliver.
  combined <- circles / bars / dots +
    patchwork::plot_layout(heights = grid::unit(c(3.6, 1, 4), c("mm", "null", "mm"))) +
    # No outer margin: c sits directly on this panel, and e directly under it.
    patchwork::plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0)))

  export_panel(function() fig4cd_draw_fixed(combined, "FIG4D"), "FIG4D")
}

# ---- FIG4E — cluster centroid trajectories, peak-spaced labels -------------

# One sparkline per selected cluster, faceted exercise arm by tissue. Each
# cluster carries its number once, placed at the timepoint where that cluster
# peaks — and no two clusters in a tissue take the same timepoint, so the labels
# spread along the x axis instead of stacking on whichever timepoint happens to
# be tallest.
#
# The panel is deliberately tiny: half an inch per tissue, drawn to sit inside
# Figure 4 rather than to be read on its own. Axis text is suppressed for the
# same reason; the trajectories are shape, not measurement.
#
# Which clusters appear comes from figure_4/cmeans.env (CMEANS_SPARKLINE_<TISSUE>),
# not from the enrichment. See helpers/FIG4_ED5.R.

fig4e <- function() {
  panel_init("FIG4E")

  # ---- data ----

  centroids <- cmeans_plot_frame()

  # The clusters drawn in each tissue.
  selections <- lapply(TISSUE_ORDER, function(tissue) {
    cmeans_clusters(paste0("SPARKLINE_", toupper(tissue)))
  })
  names(selections) <- TISSUE_ORDER

  for (tissue in TISSUE_ORDER) {
    have <- unique(centroids$cluster[centroids$tissue == tissue])
    missing <- setdiff(selections[[tissue]], have)
    if (length(missing) > 0) {
      stop(tissue, ": CMEANS_SPARKLINE_", toupper(tissue), " names cluster(s) the ",
           "clustering does not have: ", paste(missing, collapse = ", "),
           "\n  ", tissue, " is clustered at k = ", length(have),
           ". Re-clustering renumbers these; see figure_4/cmeans.env.", call. = FALSE)
    }
  }

  # ---- plot ----

  sparkline <- function(tissue, first) {
    rows <- centroids[centroids$tissue == tissue &
                        centroids$cluster %in% selections[[tissue]], , drop = FALSE]
    rows$cluster <- factor(rows$cluster, levels = selections[[tissue]])
    # droplevels: the axis factor is built across ALL tissues so the levels are in
    # one order, but only blood has P10M. Left in, adipose and muscle draw an
    # empty leading slot and their trajectories start a quarter of the way across
    # the panel — a timepoint that looks missing rather than absent.
    rows$timepoint_short <- droplevels(rows$timepoint_short)

    # The label sits slightly above the trajectory it names.
    # No fallback: FIG4E keeps one label per timepoint and reports what that
    # leaves out. FIG4C takes the same placement WITH a fallback.
    placed <- cmeans_label_positions(rows, fallback = FALSE, score = "signed")
    # The algorithm retires a timepoint once used, so it can place at most one
    # label per timepoint: a tissue with more selected clusters than timepoints
    # leaves the weakest unlabelled. That is the legacy's behaviour and the price
    # of the spread; it is reported rather than left to be noticed.
    unlabelled <- setdiff(selections[[tissue]], placed$cluster)
    if (length(unlabelled) > 0) {
      message(sprintf("        FIG4E: %s cluster(s) %s unlabelled - only %d timepoint(s) to place %d cluster(s)",
                      tissue, paste(unlabelled, collapse = ", "),
                      length(unique(rows$timepoint_short)),
                      length(selections[[tissue]])))
    }
    labels <- merge(rows, placed, by = c("cluster", "timepoint_short"))
    labels$y <- labels$value + 0.3

    colors <- unique(rows[, c("cluster", "cluster_color")])
    colors <- stats::setNames(colors$cluster_color, as.character(colors$cluster))

    strip_fill <- unname(
      MotrpacHumanPreSuspensionAnalysis::HUMAN_TISSUE_COLORS[tissue]
    )

    p <- ggplot(rows, aes(x = .data$timepoint_short, y = .data$value,
                          group = .data$cluster)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50",
                 linewidth = 0.25) +
      # Black underlay then the cluster colour, so a pale trajectory still reads
      # against the panel.
      geom_line(color = "black", linewidth = 0.6, alpha = 0.7) +
      geom_line(aes(color = .data$cluster), linewidth = 0.5, alpha = 0.9) +
      # The cluster number, 5 pt bold, in a circle just big enough for "13".
      geom_point(data = labels, aes(y = .data$y, fill = .data$cluster),
                 shape = 21, color = "black", size = 2.7, stroke = 0.2) +
      geom_text(data = labels, aes(y = .data$y, label = .data$cluster),
                color = "black", size = FIG4_FS_SMALL / .pt, fontface = "bold") +
      scale_color_manual(values = colors, guide = "none") +
      scale_fill_manual(values = colors, guide = "none") +
      coord_cartesian(ylim = c(-0.2, 2.6), clip = "off") +
      labs(x = NULL, y = NULL) +
      theme_bw(base_size = FIG4_FS) +
      theme(
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank(),
        legend.position = "none",
        panel.spacing = unit(0.01, "cm"),
        plot.margin = margin(0, 3, 0, 0),
        strip.background.x = element_rect(fill = strip_fill, color = NA),
        strip.text.x = element_text(face = "bold", size = FIG4_FS,
                                    margin = margin(0.4, 0, 0.4, 0, "mm"))
      )

    # Only the leftmost tissue carries the arm labels down the side; repeating
    # them on all three would triple the width of a panel this narrow.
    if (first) {
      p + facet_grid(arm ~ tissue, switch = "y") +
        theme(strip.text.y = element_text(size = FIG4_FS, angle = 180),
              strip.background.y = element_blank())
    } else {
      p + facet_grid(arm ~ tissue) +
        theme(strip.text.y = element_blank(),
              strip.background.y = element_blank())
    }
  }

  panels <- lapply(seq_along(TISSUE_ORDER), function(i) {
    sparkline(TISSUE_ORDER[i], first = i == 1L)
  })

  export_panel(function() print(patchwork::wrap_plots(panels, nrow = 1) +
    # No outer margin: e sits close under d in the figure.
    patchwork::plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0)))), "FIG4E")
}

# ---- FIG4F — VEGF signalling features in the late muscle cluster -----------

# One row per feature, one column per exercise-with-controls contrast in every
# tissue, adipose, blood and muscle. Rows are the features measured in all
# three, clustered. Three strips on the right name each feature's cluster per
# tissue in the per-cluster colours FIG4C and FIG4D use.
#
# No second tissue: a feature is here because it lands in the named muscle
# cluster and for no other reason.
#
# The pathway comes from config/highlights.json; the ome and clusters from
# figure_4/cmeans.env.
#
# ComplexHeatmap is attached, not qualified, at the top of this script: the
# Analysis package's cell-drawing function calls textGrob() unqualified, and
# only finds it because attaching ComplexHeatmap attaches grid. Without that the
# panel dies with "could not find function textGrob".

#' Short timepoint names for FIG4F's key (the same style as panel c's strips),
#' so the key is narrow enough to sit beside the gene labels without covering
#' them. The package hard-codes the long names in two internal helpers; they are
#' swapped for the duration of `draw` only and restored on exit.
FIG4F_TIMEPOINT_SHORT <- c(
  "during 20 min" = "D20M", "during 40 min" = "D40M",
  "post 10 min" = "P10M", "post 15/30/45 min" = "P15-45M",
  "post 3.5/4 hr" = "P3.5/4H", "post 24 hr" = "P24H"
)
fig4f_with_short_timepoints <- function(draw) {
  ns <- asNamespace("MotrpacHumanPreSuspensionAnalysis")
  old_labels <- get(".add_contrast_labels", envir = ns)
  old_colors <- get(".contrast_colors", envir = ns)
  shorten <- function(x) {
    hit <- x %in% names(FIG4F_TIMEPOINT_SHORT)
    x[hit] <- FIG4F_TIMEPOINT_SHORT[x[hit]]
    x
  }
  new_labels <- function() {
    out <- old_labels()
    lev <- shorten(levels(out$contrast_labels))
    out$contrast_labels <- factor(shorten(as.character(out$contrast_labels)),
                                  levels = lev)
    out
  }
  new_colors <- function(...) {
    out <- old_colors(...)
    names(out) <- shorten(names(out))
    out
  }
  utils::assignInNamespace(".add_contrast_labels", new_labels, ns = "MotrpacHumanPreSuspensionAnalysis")
  utils::assignInNamespace(".contrast_colors", new_colors, ns = "MotrpacHumanPreSuspensionAnalysis")
  on.exit({
    utils::assignInNamespace(".add_contrast_labels", old_labels, ns = "MotrpacHumanPreSuspensionAnalysis")
    utils::assignInNamespace(".contrast_colors", old_colors, ns = "MotrpacHumanPreSuspensionAnalysis")
  }, add = TRUE)
  draw()
}

fig4f <- function() {
  panel_init("FIG4F")

  # ---- data ----

  pathway <- cmeans_pathway()
  ome <- cmeans_setting("OME")

  selection <- cmeans_heatmap_features(
    pathway, ome,
    tissue = "muscle",
    clusters = cmeans_clusters("HEATMAP_MUSCLE_LATE")
  )
  message(sprintf("        FIG4F: %d %s feature(s) of %s",
                  length(selection$feature_ids), ome, cmeans_pathway_label()))

  # ---- plot ----

  # The heatmap draws itself onto the device export_panel() opens rather than
  # returning an object; see cmeans_feature_heatmap() for why.
  draw_heatmap <- function() fig4f_with_short_timepoints(function() {
    cmeans_feature_heatmap(
      annotation = selection$annotation,
      feature_ids = selection$feature_ids,
      selected_tissue = CMEANS_TISSUES,
      selected_ome = ome,
      contrast_type = "exercise_with_controls",
      verbose = FALSE
    )
  })

  export_panel(draw_heatmap, "FIG4F")
}

# ---- FIG4G — cross-tissue RNA latent variables -----------------------------

# One row per selected latent variable, one column per tissue x arm x timepoint.
# A bubble's colour is the median difference between that arm and the controls in
# the LV's within-participant change from baseline; its size is -log10 of the
# adjusted p of that comparison, capped at 3; it is outlined where the adjusted p
# clears 0.05.
#
# Rows run in the cross-tissue agreement order every LV panel of these two
# figures uses — ascending blood-vs-muscle correlation — so this panel, ED6B and
# ED6C read left to right the same way.
#
# The response grid itself is analysis/04_plier.R's, not this panel's: ED6E draws
# the same grid over the metabolomics fit, and one computation means the two
# cannot disagree about what a comparison is.

fig4g <- function() {
  skip <- skip_if_no_fit("FIG4G")
  if (!is.null(skip)) return(skip)

  panel_init("FIG4G")

  selection <- rna_plier()
  plier_report_selection(selection)

  response <- selection$response
  rows <- selection$lv_names

  # At print size: 2.1 mm cells and 6 pt text. The largest bubble keeps the
  # legacy proportion (diameter = cell): radius 3 / divisor = 1.05 mm.
  bubble <- fig4g_bubble(response, rows)

  # The Tissue / Modality / Timepoint key is not drawn here: Figure 4 shows it
  # once, in panel f's legend. The two keys of this panel stack on its right.
  draw <- function() fig4g_draw(bubble)

  export_panel(draw, "FIG4G")
}

#' Draw FIG4G's bubble heatmap. The two keys are packed into one column first:
#' left to ComplexHeatmap they wrap into two columns as soon as they are taller
#' than the eight LV rows, and the second runs off the page.
fig4g_draw <- function(bubble) {
  keys <- do.call(ComplexHeatmap::packLegend,
                  c(bubble$legends, list(direction = "vertical",
                                         gap = grid::unit(1.5, "mm"))))
  ComplexHeatmap::draw(bubble$heatmap,
                       heatmap_legend_list = list(keys),
                       merge_legend = FALSE,
                       show_annotation_legend = FALSE,
                       # left room for the strip names (Tissue / Modality /
                       # Timepoint), which ComplexHeatmap draws past the body
                       padding = grid::unit(c(1, 9, 1, 1), "mm"))
}

#' FIG4G's bubble heatmap at print size, from the response grid and the LV rows.
fig4g_bubble <- function(response, rows) {
  cell_mm <- 1.95
  divisor <- 3 / (cell_mm / 2)
  plier_bubble_heatmap(
    effect = response$effect[rows, , drop = FALSE],
    size = response$neglog10_padj[rows, , drop = FALSE],
    comparisons = response$comparisons,
    cell_border = "black",
    radius_divisor = divisor,
    cell_size = grid::unit(cell_mm, "mm"),
    base_fontsize = FIG4_FS / 0.9,
    legend_fontsize = FIG4_FS,
    row_fontsize = FIG4_FS,
    circle_lwd = 0.8,
    legend_point_mm = 2 * c(0, 1, 2, 3) / divisor,
    anno_size = grid::unit(cell_mm, "mm"),
    # the second title on two lines (on one it runs past the panel's edge),
    # and its four sizes in two columns, so both keys stack within the rows
    legend_titles = c("log2FC", "-log10\n(adj. p)"),
    legend_point_ncol = 2
  )
}

# ---- FIG4H — what those latent variables are made of -----------------------

# Rows are the union of the strongest pathways of each selected latent variable,
# columns those latent variables in the same order FIG4G draws them, and a cell
# is PLIER's AUC for that pathway in that LV.
#
# Ranked on U, coloured by Uauc, which is what the legacy did. The two are not
# the same order: U is a prior set's loading on the LV, Uauc the AUC of that
# association, and where an LV is associated with more than PLIER_PATHWAYS_PER_LV
# sets the choice decides which make the cut. On this fit that is LV13 and LV33,
# and it moves five rows.
#
# ED6Aii ranks the same pathways by Uauc. That split is the legacy's — its bar
# plots read Uauc and this heatmap read U — and it is reproduced rather than
# unified.
#
# Two things the legacy stated by hand are derived here:
#
#   - How many pathways each LV contributes. It took 5 from most LVs, 4 from one
#     and 1 from two others, as literal `[1:5]` / `[1:4]` / `[1:1]` subscripts.
#     Those are min(5, sets the LV is associated with at all): LV15 has 4, LV54
#     and LV84 have 1. Dropping the unassociated entries is that rule stated once
#     rather than three numbers a refit invalidates.
#   - The row labels. They were a vector of 23 display strings positionally
#     matched to the union, so a refit that reordered one pathway relabelled
#     every row below it. They come off the pathway ids now.

fig4h <- function() {
  skip <- skip_if_no_fit("FIG4H")
  if (!is.null(skip)) return(skip)

  panel_init("FIG4H")

  PATHWAYS_PER_LV <- plier_env_int("PLIER_PATHWAYS_PER_LV")

  selection <- rna_plier()
  plier_report_selection(selection)

  loading <- selection$fit$U
  auc <- selection$fit$Uauc
  columns <- plier_lv_index(selection$lv_names)

  top_pathways <- unique(unlist(lapply(columns, function(i) {
    ranked <- rownames(loading)[order(-loading[, i])][seq_len(PATHWAYS_PER_LV)]
    ranked[loading[ranked, i] > 0]
  })))
  message(sprintf("        %d pathways, from the top %d by loading of each of %d latent variables",
                  length(top_pathways), PATHWAYS_PER_LV, length(columns)))

  auc_mat <- auc[top_pathways, columns, drop = FALSE]
  colnames(auc_mat) <- selection$lv_names

  # At print size: 5 pt labels on a 4.8 pt (1.7 mm) row pitch and a short row
  # tree, so 23 pathways fit the left column's height with the heatmap wholly
  # under its "AUC" title band (a taller heatmap rises into the band and the
  # title lands on the first row label).
  export_panel(
    plier_auc_heatmap(auc_mat, plier_pathway_label(rownames(auc_mat)),
                      title_mm = 3.5, fontsize = FIG4_FS_SMALL,
                      treeheight_row = 12, cellheight = 4.8, angle_col = 45),
    "FIG4H"
  )
}

# ---- FIG4I — TAMALIN transcript trajectories -------------------------------

# The same transcript in three tissues, one sub-plot each, under one collected
# legend. Exercise-group means with 95% confidence intervals across the acute
# timepoints.
#
# The plot is one entry of the single-feature catalog in single_feature_plots.R.

fig4i <- function() {
  panel_init("FIG4I")
  export_panel(fig4i_print_size(single_feature_plot("FIG4I")), "FIG4I")
}

#' The FIG4I catalog plot with its text at the printed size and its legend
#' moved under the plots in one untitled row, so the three sub-plots get the
#' panel's whole width and their strip labels (tissue, ENSG id) fit. Applied
#' here rather than in single_feature_plots.R, which other figures share;
#' point and line sizes are the catalog's own.
fig4i_print_size <- function(p) {
  fs <- FIG4_FS
  # The y-axis title is the same on all three; keep the first, so the other
  # two plots get its width back.
  for (i in seq_len(length(p))[-1]) {
    p[[i]] <- p[[i]] + theme(axis.title.y = element_blank())
  }
  # ...and that one on two lines, so it fits the plot's height.
  p[[1]] <- p[[1]] + labs(y = "log2(normalized\nvalue)") +
    theme(axis.title.y = element_text(size = fs, lineheight = 0.9))
  p <- p + patchwork::plot_annotation(theme = theme(
    legend.position = "bottom", legend.box = "horizontal",
    legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.3, "mm")))
  p & theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.key.spacing.x = unit(0.6, "mm"),
    text = element_text(size = fs, colour = "black"),
    axis.text = element_text(size = fs, colour = "black"),
    axis.title = element_text(size = fs),
    # 5 pt: "ENSG00000161835.11" is wider than a sub-plot at 6 pt.
    strip.text = element_text(size = FIG4_FS_SMALL, margin = margin(0.5, 0.5, 0.5, 0.5)),
    strip.text.x = element_text(size = FIG4_FS_SMALL, margin = margin(0.5, 0.5, 0.5, 0.5)),
    plot.title = element_text(size = fs),
    legend.text = element_text(size = fs),
    legend.title = element_blank(),
    legend.key.size = unit(2.4, "mm"),
    legend.spacing.y = unit(0.3, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(1, 1, 1, 1)
  )
}

run_panels(list(
  FIG4A = fig4a,
  FIG4B = fig4b,
  FIG4C = fig4c,
  FIG4D = fig4d,
  FIG4E = fig4e,
  FIG4F = fig4f,
  FIG4G = fig4g,
  FIG4H = fig4h,
  FIG4I = fig4i
))

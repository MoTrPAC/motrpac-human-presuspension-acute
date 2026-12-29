#!/usr/bin/env Rscript
# Figure 7 — Secretome
#
# Panels:  FIG7S  secretome filtering steps, printed as panel a
#                                                      (also writes ST7b)
#          FIG7A  exerkine candidates: tissue direction against plasma
#                 direction                            (also writes ST7a)
#          FIG7B  CX3CL1 (fractalkine) across muscle and adipose transcript
#                 and Olink
#          FIG7C  CCN1 across muscle and adipose transcript, blood Olink and
#                 muscle protein
#          FIG7D  CCN1 against its receptor transcripts, within tissue, arm
#                 and timepoint
# Tables:  ST7a   exerkine candidate list               (written by FIG7A)
#          ST7b   secreted DA genes: HPA secretome, plasma protein and
#                 direction                             (written by FIG7S)
#
# There is no tables/ST7.R: ST7a is FIG7A's own numbers, written from the frame
# the panel was about to select its rows from, and config/table_map.json records
# it against this script.
#
# The COMPARTMENTS extracellular scores FIG7A reads are vendored under
# figure_7/sources/; see docs/external_dependencies.md.
#
# Needs consortium data access. FIG7D reads the adipose and muscle transcript
# qc matrices through load_qc().
#
#   Rscript figures/landscape/FIG7.R          every panel
#   Rscript figures/landscape/FIG7.R FIG7A    one panel

suppressPackageStartupMessages({
  library(circlize)
  library(ComplexHeatmap)
  library(ggh4x)
  library(ggplot2)
  library(patchwork)
  library(WGCNA)
  # load_differential_analysis(), which plot_single_feature() calls, resolves its
  # lazy-loaded DA objects by name through the search path, so the Analysis
  # package has to be attached and not only namespace-qualified.
  library(MotrpacHumanPreSuspensionAnalysis)
})

# This script's folder, under Rscript, source() or RStudio's Source button.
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
  if (nzchar(root)) return(file.path(root, "figure_7"))
  if (file.exists("FIG7.R")) return(normalizePath("."))
  stop("cannot tell where FIG7.R is. Run it with Rscript, source() it by ",
       "path, or set LANDSCAPE_ROOT to the figures/landscape directory.",
       call. = FALSE)
}
here <- script_dir()
if (!nzchar(Sys.getenv("LANDSCAPE_ROOT", unset = ""))) {
  Sys.setenv(LANDSCAPE_ROOT = normalizePath(file.path(here, ".."), winslash = "/"))
}
source(file.path(here, "..", "lib", "panel_export.R"))
source(file.path(here, "..", "lib", "table_export.R"))
source(file.path(here, "..", "lib", "highlights.R"))
source(file.path(here, "..", "lib", "single_feature_helpers.R"))
source(file.path(here, "..", "single_feature_plots.R"))
source(file.path(here, "FIG7_ED9_helpers.R"))
source(file.path(here, "FIG7S_secretome_steps.R"))

# Print sizes: 6 pt text, 5 pt where a panel needs it.
FIG7_FS <- 6

# ---- shared ----------------------------------------------------------------

# There is no shared loader here. The one load more than one panel makes — the
# four-ome secretome DA (FIG7A, FIG7D) — is memoised in helpers/FIG7_ED9.R
# instead, because ED9A and ED9B read it with the same arguments. FIG7D's
# load_qc() is this figure's alone and is read once.

# ---- FIG7S — secretome filtering steps -------------------------------------

# Exercise-responsive genes filtered step by step: DA in a tissue (muscle or
# adipose RNA or protein, blood RNA), listed as secreted by the Human Protein
# Atlas, measured in plasma protein, DA there, and finally split by whether the
# tissue and plasma directions agree. Bar length is log10 of the gene count.
# Printed as panel a; the ID stays FIG7S so the older panels keep theirs.
#
# This panel also writes ST7b, one row per secreted gene with its layers, HPA
# location, plasma status and direction. The counting is Gayatri Iyer's, ported
# in FIG7S_secretome_steps.R.

fig7s <- function() {
  panel_init("FIG7S")

  exerkine_genes <- unique(exerkine_candidate_table(
    exerkine_candidate_frame(), plasma_da_proteins(secretome_da()))$gene_symbol)
  steps <- secretome_steps(secretome_steps_da(), hpa_secretome(), exerkine_genes)

  export_table(steps$secreted[, table_spec("ST7b")$columns, drop = FALSE], "ST7b")
  style <- Sys.getenv("FIG7S_STYLE", unset = FIG7S_STYLE)
  p <- switch(style,
    sankey = secretome_steps_sankey(steps$secreted, nrow(steps$gene_table), fontsize = FIG7_FS),
    bar    = secretome_steps_plot(steps$seg, fontsize = FIG7_FS),
    stop("FIG7S_STYLE must be 'sankey' or 'bar', not '", style, "'", call. = FALSE))
  export_panel(p, "FIG7S")
}

# "sankey": the secreted genes flowing through the plasma steps, the last split
# enlarged. "bar": Gayatri's original, one log-scale bar per step. The
# FIG7S_STYLE environment variable overrides this for one run.
FIG7S_STYLE <- "sankey"

# ---- FIG7A — exerkine candidates against the plasma direction --------------

# Genes whose plasma Olink protein rises after exercise and whose tissue
# feature (muscle or adipose transcript, protein or phosphosite; blood
# transcript) is also differentially abundant, restricted to genes that are
# extracellular by either annotation: a COMPARTMENTS score of at least 4, or an
# HPA secretome location (panel a's secreted genes); see exerkine_main_genes().
# One column per tissue-ome, each cell the tissue direction against the plasma
# direction. Row annotation: the exercise arm, whether the gene is one of panel
# a's secretome hits, and the COMPARTMENTS score (0-5, dashed line at 4).
#
# This panel also writes ST7a, the full candidate list at every score and
# plasma direction, from the same frame the heatmap selects its rows from.
# ED9B draws the rows this panel leaves out.

fig7a <- function() {
  panel_init("FIG7A")

  candidates <- exerkine_candidate_frame()
  write_st7a(candidates, plasma_da_proteins(secretome_da()))

  main <- candidates[candidates$gene_symbol %in%
                       exerkine_main_genes(candidates, hpa_secreted_symbols()), , drop = FALSE]
  m <- candidate_heatmap_matrix(main)
  colnames(m) <- short_candidate_colnames(colnames(m))

  # Plasma is Up on every row, so only the two Up cells, Mixed and Absent occur.
  colors <- CANDIDATE_CELL_COLORS[c("Tissue Up & Blood Up", "Tissue Down & Blood Up",
                                    "Mixed", "Absent")]

  # Rows that are also among panel a's secretome hits (HPA-secreted, DA in
  # plasma) are marked in their own column.
  print <- c(FIG7A_PRINT, list(secretome_hits = rownames(m) %in% secretome_main_genes()))
  heatmap <- candidate_heatmap(
    m, colors,
    candidate_row_annotation(
      main, rownames(m), score_range = c(0, 5),
      baseline = 0, border = FALSE,
      axis_param = list(at = c(0, 4), labels = c("0", "4")),
      print = print
    ),
    print = print
  )

  # Legends under the heatmap, stacked: the panel is a tall, narrow column.
  export_panel(function() {
    ComplexHeatmap::draw(heatmap, heatmap_legend_side = "bottom",
                         annotation_legend_side = "bottom", merge_legends = TRUE,
                         legend_grouping = "original",
                         padding = grid::unit(c(1, 1, 1, 1), "mm"), newpage = FALSE)
    # The COMPARTMENTS cut-off, so a reader sees which rows pass on HPA alone.
    mark_compartments_cutoff()
  }, "FIG7A")
}

FIG7A_PRINT <- list(fontsize = FIG7_FS, cell_width = 2.4, cell_height = 2.25, score_width = 7)

# ---- ST7a — exerkine candidate list ----------------------------------------

# Every candidate tissue x assay x contrast, before the score and plasma
# direction cut FIG7A draws. It is FIG7A's own input rather than a table of its
# own, which is why it is written here.
write_st7a <- function(candidates, plasma) {
  export_table(
    exerkine_candidate_table(candidates, plasma)[, table_spec("ST7a")$columns, drop = FALSE],
    "ST7a"
  )
}

# ---- FIG7B — CX3CL1 trajectories -------------------------------------------

# One secreted protein followed through three measurements: the transcript in
# muscle and in adipose, and the circulating protein by Olink. Exercise-group
# means with 95% confidence intervals across the acute timepoints, three
# sub-plots in a row under one collected legend.
#
# The plot is one entry of the single-feature catalog in single_feature_plots.R.

fig7b <- function() {
  panel_init("FIG7B")
  export_panel(fig7_print_size(single_feature_plot("FIG7B")), "FIG7B")
}

#' A single-feature catalog plot with every text element set to the printed
#' size. The catalog (single_feature_plots.R) is shared with other figures, so
#' the sizes are applied here, over the whole patchwork, as FIG3D does. Point
#' and line sizes are the catalog's own.
fig7_print_size <- function(p) {
  fs <- FIG7_FS
  p & theme(
    text = element_text(size = fs, colour = "black"),
    axis.text = element_text(size = fs, colour = "black"),
    axis.text.x = element_text(size = fs, colour = "black"),
    axis.text.y = element_text(size = fs, colour = "black"),
    axis.title = element_text(size = fs),
    strip.text = element_text(size = fs, margin = margin(1, 1, 1, 1)),
    plot.title = element_text(size = fs),
    plot.subtitle = element_text(size = fs),
    legend.text = element_text(size = fs),
    legend.title = element_blank(),
    legend.key.size = unit(2.4, "mm"),
    legend.spacing.x = unit(0.5, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(1, "mm"),
    plot.margin = margin(1, 1, 1, 1)
  )
}

# ---- FIG7C — CCN1 trajectories ---------------------------------------------

# The same protein through four measurements: the transcript in muscle and in
# adipose, the circulating protein by Olink, and the muscle protein by mass
# spectrometry. Two sub-plots per row under one collected legend.
#
# CCN1 is also ED3C, drawn the other way: sex-split, muscle and adipose only.
#
# One more entry of the single-feature catalog in single_feature_plots.R.

fig7c <- function() {
  panel_init("FIG7C")
  export_panel(fig7_print_size(single_feature_plot("FIG7C")), "FIG7C")
}

# ---- FIG7D — CCN1 against its receptor transcripts -------------------------

# Biweight midcorrelation of the CCN1 transcript with fifteen integrin, VEGF
# receptor and co-receptor transcripts, computed over the participants of one
# tissue x exercise arm x post-exercise timepoint. Stars are nominal p; a cell
# is outlined when the receptor is itself differentially abundant against
# control in that arm and timepoint.

DA_LABEL <- "DA gene (adj. p < 0.05)"

fig7d <- function() {
  panel_init("FIG7D")

  cor_df <- ccn1_receptor_correlations(
    MotrpacHumanPreSuspensionData::load_qc(), secretome_da())

  strip_colors <- strip_themed(
    background_y = elem_list_rect(fill = unname(TISSUE_COLORS[levels(factor(cor_df$Tissue))])),
    background_x = elem_list_rect(fill = unname(EXERCISE_COLORS[levels(cor_df$group)]))
  )

  fs <- FIG7_FS
  p <- ggplot(cor_df, aes(x = Timepoint, y = gene_symbol, fill = bicor)) +
    geom_tile(color = "#fcfcfb", linewidth = 0.25) +
    geom_tile(data = cor_df[cor_df$is_DA, , drop = FALSE],
              aes(color = DA_LABEL), fill = NA, linewidth = 0.35) +
    geom_text(aes(label = sig_stars), color = "black", size = 7 / .pt, vjust = 0.75) +
    scale_fill_gradient2(low = "#2a78d6", mid = "white", high = "#e34948",
                         midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1),
                         name = "bicor") +
    scale_color_manual(name = NULL, values = stats::setNames("black", DA_LABEL)) +
    guides(color = guide_legend(override.aes = list(fill = "grey95")),
           fill = guide_colorbar(barwidth = unit(12, "mm"), barheight = unit(1.8, "mm"),
                                 title.vjust = 0.9)) +
    scale_x_discrete(limits = CCN1_TIMEPOINTS,
                     labels = SECRETOME_TIMEPOINT_LABELS[CCN1_TIMEPOINTS]) +
    facet_grid2(Tissue ~ group, strip = strip_colors,
                scales = "free_y", space = "free_y") +
    labs(x = NULL, y = NULL) +
    theme_bw(base_size = fs) +
    theme(
      text = element_text(size = fs, colour = "black"),
      axis.text = element_text(size = fs, colour = "black"),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      axis.ticks = element_line(linewidth = 0.25),
      panel.grid = element_blank(),
      panel.border = element_rect(linewidth = 0.35),
      panel.spacing = unit(0.6, "mm"),
      strip.text = element_text(size = fs, face = "bold", color = "black",
                                margin = margin(1, 1, 1, 1)),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box = "vertical",
      legend.title = element_text(size = fs),
      legend.text = element_text(size = fs),
      legend.key.size = unit(2.4, "mm"),
      legend.spacing.y = unit(0.5, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(1, "mm"),
      plot.margin = margin(1, 1, 1, 1)
    )

  export_panel(p, "FIG7D")
}

run_panels(list(
  FIG7S = fig7s,
  FIG7A = fig7a,
  FIG7B = fig7b,
  FIG7C = fig7c,
  FIG7D = fig7d
))

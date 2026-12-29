#!/usr/bin/env Rscript
# Extended Data 9 — Secretome supplement
#
# Panels:  ED9A  exerkine candidates shared across tissues, by exercise arm
#          ED9B  exerkine candidates not shown in FIG7A
#          ED9C  FLNA phosphosite S1533, muscle and adipose
#          ED9D  CCN1 transcript in adipose against muscle, per timepoint
#
# The COMPARTMENTS extracellular scores ED9A and ED9B read are vendored under
# figure_7/sources/; see docs/external_dependencies.md.
#
# Needs consortium data access. ED9D reads the adipose and muscle transcript
# qc matrices through load_qc().
#
#   Rscript figures/landscape/ED9.R          every panel
#   Rscript figures/landscape/ED9.R ED9B     one panel

suppressPackageStartupMessages({
  library(circlize)
  library(ComplexHeatmap)
  library(ComplexUpset)
  library(ggplot2)
  library(patchwork)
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
  if (file.exists("ED9.R")) return(normalizePath("."))
  stop("cannot tell where ED9.R is. Run it with Rscript, source() it by ",
       "path, or set LANDSCAPE_ROOT to the figures/landscape directory.",
       call. = FALSE)
}
here <- script_dir()
if (!nzchar(Sys.getenv("LANDSCAPE_ROOT", unset = ""))) {
  Sys.setenv(LANDSCAPE_ROOT = normalizePath(file.path(here, ".."), winslash = "/"))
}
source(file.path(here, "..", "lib", "panel_export.R"))
source(file.path(here, "..", "lib", "highlights.R"))
source(file.path(here, "..", "lib", "single_feature_helpers.R"))
source(file.path(here, "..", "single_feature_plots.R"))
source(file.path(here, "FIG7_ED9_helpers.R"))
source(file.path(here, "FIG7S_secretome_steps.R"))

# ---- shared ----------------------------------------------------------------

# There is no shared loader here. The one frame ED9A and ED9B both build — the
# exerkine candidates — is memoised in helpers/FIG7_ED9.R instead, because
# FIG7A reads it with the same arguments. ED9D's load_qc() is this figure's
# alone and is read once.

# ---- ED9A — exerkine candidates shared across tissues ----------------------

# The FIG7A candidate frame, one UpSet per arm (EE only, RE only, both), each
# gene counted once in the intersection of the tissues it is differentially
# abundant in. Bars are filled by the ome that carries the gene: within a
# tissue the highest-priority ome (protein, then transcript, then phosphosite);
# across tissues "Mixed" when they disagree.

OME_LABEL <- c("prot-pr" = "Protein", "transcript-rna-seq" = "Transcript",
               "prot-ph" = "Phospho")
OME_PRIORITY <- c(Protein = 1, Transcript = 2, Phospho = 3)
OME_FILL <- c(
  Protein    = unname(MotrpacHumanPreSuspensionAnalysis::HUMAN_OME_COLORS["prot-pr"]),
  Transcript = unname(MotrpacHumanPreSuspensionAnalysis::HUMAN_OME_COLORS["transcript-rna-seq"]),
  Phospho    = unname(MotrpacHumanPreSuspensionAnalysis::HUMAN_OME_COLORS["prot-ph"]),
  Mixed      = "grey50"
)
TISSUE_SETS <- c("Muscle", "Adipose", "Blood")
ARMS <- c("EE", "RE", "Both")

ed9a <- function() {
  panel_init("ED9A")

  candidates <- exerkine_candidate_frame()

  # One row per gene x tissue, carrying that tissue's best ome.
  per_tissue <- unique(data.frame(
    gene_symbol = candidates$gene_symbol,
    Tissue = unname(TISSUE_DISPLAY[candidates$tissue]),
    Omics = unname(OME_LABEL[candidates$assay]),
    Exercise2 = candidates$Exercise2,
    stringsAsFactors = FALSE
  ))
  per_tissue <- per_tissue[order(per_tissue$gene_symbol, per_tissue$Tissue,
                                 OME_PRIORITY[per_tissue$Omics]), ]
  per_tissue <- per_tissue[!duplicated(per_tissue[, c("gene_symbol", "Tissue")]), ]

  # One row per gene: presence in each tissue, one ome for the fill.
  genes <- unique(per_tissue$gene_symbol)
  presence <- data.frame(gene_symbol = genes, stringsAsFactors = FALSE)
  for (tissue in TISSUE_SETS) {
    presence[[tissue]] <- genes %in% per_tissue$gene_symbol[per_tissue$Tissue == tissue]
  }
  ome_by_gene <- tapply(per_tissue$Omics, per_tissue$gene_symbol, function(x) {
    if (length(unique(x)) == 1) unique(x) else "Mixed"
  })
  presence$Omics <- factor(unname(ome_by_gene[genes]), levels = names(OME_FILL))
  presence$Exercise2 <- factor(
    unname(tapply(per_tissue$Exercise2, per_tissue$gene_symbol, unique)[genes]),
    levels = ARMS
  )
  stopifnot(nrow(presence) == length(genes), !anyNA(presence$Omics))

  # ComplexUpset drops a set with no members and applies the stripes by
  # position, so each arm passes only the tissues it has, with their own colours.
  # Drawn at print size: 6 pt text, one ome key (on the first UpSet, listing
  # every ome so it serves all three).
  fs <- ED9_FS
  upset_plots <- lapply(ARMS, function(arm) {
    arm_presence <- presence[presence$Exercise2 == arm, c(TISSUE_SETS, "Omics")]
    sets <- TISSUE_SETS[colSums(arm_presence[, TISSUE_SETS, drop = FALSE]) > 0]
    key <- if (arm == ARMS[1]) {
      guide_legend(title = "Ome", keywidth = unit(2.5, "mm"), keyheight = unit(2.5, "mm"),
                   override.aes = list(fill = unname(OME_FILL)))
    } else "none"
    ComplexUpset::upset(
      arm_presence,
      sets,
      sort_sets = FALSE,
      min_size = 1,
      base_annotations = list(
        "Genes" = intersection_size(
          counts = TRUE,
          mapping = aes(fill = Omics),
          bar_number_threshold = 1,         # counts above the bars, in black
          text = list(size = fs / .pt),
          width = 0.7,
          show.legend = TRUE          # a key for every ome, even one absent from this arm
        ) +
          scale_fill_manual(values = OME_FILL, drop = FALSE, guide = key) +
          scale_y_continuous(expand = expansion(mult = c(0, 0.45)),
                             breaks = function(l) unique(floor(pretty(l, 3)))) +
          ggtitle(ED9A_TITLES[[arm]])
      ),
      # Tissue colour on the set-size bars, not as matrix stripes: ComplexUpset
      # draws stripes as fixed-width lines, which overrun the rows at print size.
      set_sizes = upset_set_size(mapping = aes(fill = group),
                                 geom = geom_bar(width = 0.6, colour = "grey40", linewidth = 0.2)) +
        # ComplexUpset's `group` here is each set's position among the set names
        # sorted alphabetically, not the name itself.
        scale_fill_manual(values = setNames(unname(TISSUE_COLORS[sort(sets)]), seq_along(sets)),
                          guide = "none") +
        ylab("Genes") +
        theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)),
      matrix = intersection_matrix(geom = geom_point(size = 1.3),
                                   segment = geom_segment(linewidth = 0.35)),
      width_ratio = 0.22,
      height_ratio = 0.9,
      stripes = "white",
      name = NULL,
      themes = upset_default_themes(
        text = element_text(size = fs),
        axis.text = element_text(size = fs),
        axis.title = element_text(size = fs),
        plot.title = element_text(size = fs + 1, face = "bold"),
        legend.text = element_text(size = fs),
        legend.title = element_text(size = fs, face = "bold"),
        panel.grid.minor = element_blank()
      )
    )
  })
  # Each UpSet's height follows its number of tissue rows (RE has two).
  rows <- vapply(ARMS, function(arm) {
    sum(colSums(presence[presence$Exercise2 == arm, TISSUE_SETS, drop = FALSE]) > 0)
  }, numeric(1))
  p <- wrap_plots(upset_plots, ncol = 1, heights = 2.2 + rows)

  export_panel(function() print(p), "ED9A")
}

ED9_FS <- 6

# ED9D's facet titles, as in the submitted figure. Only adipose and muscle are
# plotted, so the post-exercise biopsy is the 30 or 45 min one; the shared
# SECRETOME_TIMEPOINT_LABELS ("P15-45M") also covers blood's 15 min draw.
ED9D_TIMEPOINT_LABELS <- c(pre_exercise = "Pre exercise", post_15_30_45_min = "Post 30/45 min",
                           post_3.5_4_hr = "Post 3.5/4 hr", post_24_hr = "Post 24 hr")
ED9A_TITLES <- list(EE = "EE only", RE = "RE only", Both = "Both EE and RE")

# ---- ED9B — exerkine candidates not shown in FIG7A -------------------------

# The same frame as FIG7A, every gene that panel leaves out
# (exerkine_main_genes()): a plasma protein that falls after exercise, or one
# that rises but is extracellular by neither COMPARTMENTS (score >= 4) nor the
# HPA secretome. Cells carry both plasma directions, so all four direction pairs
# occur. Rows are split into those two groups; the Secretome column marks HPA
# secretome hits (in the first group only, by construction) and the Score bar
# has FIG7A's dashed line at 4.

ed9b <- function() {
  panel_init("ED9B")

  candidates <- exerkine_candidate_frame()

  secreted <- hpa_secreted_symbols()
  main_genes <- exerkine_main_genes(candidates, secreted)
  rest <- candidates[!candidates$gene_symbol %in% main_genes, , drop = FALSE]

  m <- candidate_heatmap_matrix(rest)
  colnames(m) <- short_candidate_colnames(colnames(m))

  # Two groups, by why a gene is here: its plasma protein falls (whatever its
  # extracellular evidence), or it rises but neither annotation calls it
  # extracellular.
  plasma <- rest$blood_direction[match(rownames(m), rest$gene_symbol)]
  why <- factor(ifelse(plasma == "Down", "Plasma down", "Plasma up, not extracellular"),
                levels = c("Plasma down", "Plasma up, not extracellular"))

  print <- c(ED9B_PRINT, list(secretome_hits = rownames(m) %in% secreted, row_split = why))
  heatmap <- candidate_heatmap(
    m, CANDIDATE_CELL_COLORS,
    candidate_row_annotation(
      rest, rownames(m), score_range = c(0, 5),
      baseline = 0, border = FALSE,
      axis_param = list(at = c(0, 4), labels = c("0", "4")),
      print = print
    ),
    print = print
  )

  export_panel(function() {
    ComplexHeatmap::draw(heatmap, heatmap_legend_side = "bottom",
                         annotation_legend_side = "bottom", merge_legends = TRUE,
                         legend_grouping = "original",
                         padding = grid::unit(c(1, 1, 1, 1), "mm"), newpage = FALSE)
    mark_compartments_cutoff(nlevels(why))
  }, "ED9B")
}

# Drawn like FIG7A (FIG7A_PRINT in FIG7.R): 6 pt, the same cell size.
ED9B_PRINT <- list(fontsize = 6, cell_width = 2.4, cell_height = 2.25, score_width = 7)

# ---- ED9C — FLNA phosphosite S1533 -----------------------------------------

# One phosphosite on filamin A, in the two tissues that quantify it: muscle
# under the isoform-2 accession, adipose under the canonical one. Exercise-group
# means with 95% confidence intervals across the acute timepoints, under one
# collected legend. A point is filled black where that timepoint's adjusted p
# value is below 0.05.
#
# The plot is one entry of the single-feature catalog in single_feature_plots.R.

ed9c <- function() {
  panel_init("ED9C")
  export_panel(single_feature_plot("ED9C"), "ED9C")
}

# ---- ED9D — CCN1 transcript in adipose against muscle ----------------------

# Every participant with both biopsies at a timepoint, coloured by exercise
# group, with a least-squares line per group and its Pearson r and p in the
# facet. Pre-exercise pools all three groups.

ed9d <- function() {
  panel_init("ED9D")

  points <- ccn1_cross_tissue(MotrpacHumanPreSuspensionData::load_qc())
  stats <- ccn1_cross_tissue_stats(points)

  timepoints <- names(ED9D_TIMEPOINT_LABELS)[names(ED9D_TIMEPOINT_LABELS) %in% points$Timepoint]
  points$Timepoint <- factor(points$Timepoint, levels = timepoints,
                             labels = ED9D_TIMEPOINT_LABELS[timepoints])
  points$group <- factor(points$group, levels = c("CON", "EE", "RE"))

  captions <- aggregate(label ~ Timepoint, data = stats,
                        FUN = function(x) paste(x, collapse = "\n"))
  captions$Timepoint <- factor(captions$Timepoint, levels = timepoints,
                               labels = ED9D_TIMEPOINT_LABELS[timepoints])

  # Drawn at print size (6 pt): the r and p lines sit under each facet's strip,
  # and the group key runs along the bottom.
  fs <- ED9_FS
  p <- ggplot(points, aes(x = Adipose, y = Muscle, color = group)) +
    geom_point(size = 0.6, alpha = 0.7, stroke = 0) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.45, alpha = 0.15) +
    geom_text(data = captions, aes(label = label), color = "black",
              x = -Inf, y = Inf, hjust = -0.04, vjust = 1.15, size = fs / .pt,
              lineheight = 0.9, inherit.aes = FALSE) +
    facet_wrap(~ Timepoint, ncol = 2, scales = "free") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.42))) +
    scale_color_manual(name = NULL, values = EXERCISE_COLORS[c("CON", "EE", "RE")]) +
    labs(x = "Adipose CCN1 (log2 normalized)", y = "Muscle CCN1 (log2 normalized)") +
    theme_minimal(base_size = fs) +
    theme(text = element_text(size = fs), axis.text = element_text(size = fs),
          axis.title = element_text(size = fs), strip.text = element_text(size = fs, face = "bold"),
          legend.text = element_text(size = fs), legend.position = "bottom",
          legend.key.size = unit(2.5, "mm"), legend.margin = margin(0, 0, 0, 0),
          panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.2),
          panel.spacing = unit(2, "mm"), plot.margin = margin(2, 2, 2, 2))

  export_panel(p, "ED9D")
}

run_panels(list(
  ED9A = ed9a,
  ED9B = ed9b,
  ED9C = ed9c,
  ED9D = ed9d
))

#!/usr/bin/env Rscript
# Figure 3 — Resistance vs endurance exercise
#
# Panels:  FIG3A    logFC RE vs EE per tissue x ome, with UpSet bars
#          FIG3B    muscle transcriptomics pathway enrichment, RE vs EE
#                                          (also writes ST3a, ST3b and ST3c)
#          FIG3C    features responding in opposite directions to EE and RE
#          FIG3D    CAR 6:0, BCKDHB, CBFA2T3 and LRRC14B trajectories
#          FIG3EFG  VO2peak association and acute response, EE-specific,
#                   RE-specific and shared transcripts
# Tables:  ST3a     EE muscle-only ORA features     (written by FIG3B)
#          ST3b     RE muscle-only ORA features     (written by FIG3B)
#          ST3c     all-muscle RE/EE-only ORA       (written by FIG3B)
#
# Needs consortium data access. FIG3EFG additionally reads the baseline clinical
# x omics fit, which is not in this repository and is not cheap: run
#
#   Rscript figures/landscape/analysis/03_clinical_omics.R
#
# once and it is cached. Without it FIG3EFG reports SKIPPED and the other four
# panels still build.
#
#   Rscript figures/landscape/FIG3.R          every panel
#   Rscript figures/landscape/FIG3.R FIG3B    one panel

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(ComplexUpset)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(tidyr)
  # Attached, not just namespace-qualified: load_differential_analysis()
  # resolves the per-tissue DA objects by name off the search path.
  library(MotrpacHumanPreSuspensionAnalysis)
})

# The folder this script is in, however it was started. Rscript passes
# --file=; source() leaves `ofile` on its frame; RStudio's Run/Source knows the
# open file. Without this, an interactive run looks for NA/../lib.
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
  if (nzchar(root)) return(file.path(root, "figure_3"))
  if (file.exists("FIG3.R")) return(normalizePath("."))
  stop("cannot tell where FIG3.R is. Run it with Rscript, source() it by ",
       "path, or set LANDSCAPE_ROOT to the figures/landscape directory.",
       call. = FALSE)
}
here <- script_dir()
# panel_export.R locates figures/landscape/ from --file= too; tell it directly
# so an interactive session resolves the same root.
if (!nzchar(Sys.getenv("LANDSCAPE_ROOT", unset = ""))) {
  Sys.setenv(LANDSCAPE_ROOT = normalizePath(file.path(here, ".."), winslash = "/"))
}
source(file.path(here, "..", "lib", "panel_export.R"))
source(file.path(here, "..", "lib", "table_export.R"))
source(file.path(here, "..", "lib", "highlights.R"))
source(file.path(here, "..", "lib", "single_feature_helpers.R"))
source(file.path(here, "..", "single_feature_plots.R"))
source(file.path(here, "FIG3_ED4_helpers.R"))

# ---- shared ----------------------------------------------------------------

# FIG3A and FIG3B are two readings of one RE-vs-EE feature table, built with the
# same arguments, so one load serves both. Lazy and memoised rather than loaded
# at the top of the script: the DA tables should not be read to build FIG3D.
re_vs_ee_features <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) cache <<- re_vs_ee_feature_table()
    cache
  }
})

# opposite_ee_re_table() is NOT shared with ED4F: FIG3C calls it with
# selected_tissues = "all" and ED4F with "muscle", so the two are different
# loads, and they are in different scripts besides.

# ---- FIG3A — logFC resistance vs endurance, per tissue x ome ---------------

# Top row: for every feature, logFC of the resistance arm against its control
# plotted against logFC of the endurance arm against its control, one facet per
# tissue. Features significant in the direct RE-vs-EE contrast are drawn as
# filled circles coloured by which single-group contrasts they are also
# significant in; the rest are grey. Bottom row: an UpSet plot per tissue over
# the same three significance calls, with the intersection bars coloured to
# match.

# Print sizes, pt. Every panel is drawn at the size it is placed at in the
# assembled figure (config/panel_map.json), so these are the printed sizes:
# 6 pt for all text, 7 pt for titles. The e-g gene labels are 5 pt
# (FIG3_ED4_helpers.R).
FIG3_FS <- 6
FIG3_FS_TITLE <- 7

fig3a <- function() {
  panel_init("FIG3A")
  final_plot <- draw_fig3a(re_vs_ee_features())
  export_panel(function() print(final_plot), "FIG3A")
}

#' FIG3A's drawing, from the RE-vs-EE feature table.
draw_fig3a <- function(categorized) {
  fs <- FIG3_FS

  # "Only EE" / "Only RE" take the exercise-group palette; the two categories
  # that are not a single exercise group get their own colours.
  category_colors <- c(
    "Only EE"     = MotrpacHumanPreSuspensionAnalysis::HUMAN_EXERCISE_GROUP_COLORS[["ADUEndur"]],
    "Only RE"     = MotrpacHumanPreSuspensionAnalysis::HUMAN_EXERCISE_GROUP_COLORS[["ADUResist"]],
    "Both Groups" = "brown",
    "Neither"     = "#86C5D8"
  )

  # Paint one UpSet intersection in a category colour. Only the matrix dots and
  # the size bar are recoloured; every other component keeps its ComplexUpset
  # default.
  color_intersection <- function(sets, category) {
    upset_query(
      intersect = sets,
      color = category_colors[[category]],
      fill  = category_colors[[category]],
      only_components = c("intersections_matrix", "Intersection size")
    )
  }

  not_re_ee_hit <- dplyr::filter(categorized, sig_contrast != "Sig")
  re_ee_hit     <- dplyr::filter(categorized, sig_contrast == "Sig")

  scatter <- ggplot() +
    # Diagonal and axes, so the quadrants read without a grid.
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    geom_vline(xintercept = 0, color = "black") +
    geom_hline(yintercept = 0, color = "black") +
    maybe_rasterise(
      geom_point(
        data = not_re_ee_hit,
        aes(x = logFC_ADUEndur, y = logFC_ADUResist),
        color = "grey", size = 0.15, shape = 20
      ),
      nrow(not_re_ee_hit), "FIG3A"
    ) +
    maybe_rasterise(
      geom_point(
        data = re_ee_hit,
        aes(x = logFC_ADUEndur, y = logFC_ADUResist, fill = Significant_in),
        color = "black", size = 0.8, shape = 21, stroke = 0.2
      ),
      nrow(re_ee_hit), "FIG3A"
    ) +
    scale_fill_manual(values = category_colors, name = "Significant in") +
    guides(fill = guide_legend(nrow = 1, override.aes = list(size = 1.6, stroke = 0.3))) +
    labs(
      x = "logFC (EE vs Control)",
      y = "logFC (RE vs Control)",
      title = NULL
    ) +
    facet_grid(~ tissue) +
    theme_minimal(base_size = fs) +
    theme(
      text = element_text(size = fs, colour = "black"),
      axis.text = element_text(size = fs, colour = "black"),
      strip.text = element_text(size = FIG3_FS_TITLE),
      panel.spacing.x = unit(2.5, "mm"),
      legend.position = "bottom",
      legend.margin = margin(0.5, 0, 1.5, 0),
      legend.box.spacing = unit(0.5, "mm"),
      legend.key.size = unit(2.4, "mm"),
      legend.title = element_text(size = fs),
      legend.text = element_text(size = fs),
      plot.margin = margin(1, 1, 0, 1)
    )

  # One UpSet per tissue, in the tissue order the feature table is sorted into.
  # The set names are printed beside the first one only: the three share rows,
  # and the scatter strips above already name the tissue, so the UpSets carry
  # no tissue title of their own.
  tissues <- unique(categorized$tissue)
  upset_list <- lapply(tissues, function(tissue_i) {
    first <- identical(tissue_i, tissues[1])
    df_tiss <- categorized |>
      dplyr::filter(tissue == tissue_i) |>
      dplyr::select(feature_id, assay, sig_contrast, sig_ee_single,
                    sig_re_single) |>
      dplyr::distinct() |>
      dplyr::mutate(dplyr::across(
        c(sig_contrast, sig_ee_single, sig_re_single), ~ . == "Sig"
      )) |>
      dplyr::rename(
        EE_vs_RE    = sig_contrast,
        EE_vs_Ctrl  = sig_ee_single,
        RE_vs_Ctrl  = sig_re_single
      ) |>
      # Drop features significant in none of the three comparisons.
      dplyr::filter(EE_vs_RE | EE_vs_Ctrl | RE_vs_Ctrl)

    # upset_query() errors on an intersection a tissue has no members for, so
    # the triple intersection is only queried where it exists.
    custom_colors <- list(
      color_intersection(c("EE_vs_RE", "EE_vs_Ctrl"), "Only EE"),
      color_intersection(c("EE_vs_RE", "RE_vs_Ctrl"), "Only RE"),
      color_intersection("EE_vs_RE", "Neither")
    )

    # The two intersections no category colours (significant against control
    # only) take a light grey rather than ComplexUpset's dark default, so their
    # black counts read. Queried only where the bar is drawn: upset_query()
    # errors on an intersection below min_size.
    only_set <- function(set) {
      others <- setdiff(c("EE_vs_RE", "EE_vs_Ctrl", "RE_vs_Ctrl"), set)
      sum(df_tiss[[set]] & !df_tiss[[others[1]]] & !df_tiss[[others[2]]])
    }
    for (set in c("RE_vs_Ctrl", "EE_vs_Ctrl")) {
      if (only_set(set) >= 3) {
        custom_colors[[length(custom_colors) + 1L]] <- upset_query(
          intersect = set, fill = "grey78", color = "grey78",
          only_components = "Intersection size"
        )
      }
    }

    if (tissue_i == "muscle" || tissue_i == "blood") {
      # Appended by length rather than at a fixed index, so adding an entry to
      # the list above cannot silently overwrite this one.
      custom_colors[[length(custom_colors) + 1L]] <- color_intersection(
        c("EE_vs_RE", "EE_vs_Ctrl", "RE_vs_Ctrl"), "Both Groups"
      )
    }

    ComplexUpset::upset(
      df_tiss,
      intersect = c("EE_vs_RE", "EE_vs_Ctrl", "RE_vs_Ctrl"),
      # Intersections are listed explicitly and neither they nor the sets are
      # re-sorted, so every tissue uses the same column order.
      sort_intersections = FALSE,
      sort_sets = FALSE,
      intersections = list(
        c("EE_vs_RE", "EE_vs_Ctrl", "RE_vs_Ctrl"),
        c("RE_vs_Ctrl", "EE_vs_RE"),
        c("EE_vs_Ctrl", "EE_vs_RE"),
        "EE_vs_RE",
        "RE_vs_Ctrl",
        "EE_vs_Ctrl"
      ),
      name = NULL,
      encode_sets = FALSE,
      min_size = 3,
      set_sizes = FALSE,
      # Short bars: the exact counts are printed on them, so the bar height
      # only has to show order of magnitude.
      height_ratio = 0.8,
      base_annotations = list(
        # The assay fill legend is dropped here so it is not repeated per tissue.
        # Counts are turned on end: upright, adjacent four-digit counts collide
        # at print size (muscle's 2483 and 2480). A bar taller than 70% of the
        # tallest carries its count inside, at its top; the rest above, with
        # headroom for a four-digit count over a bar just under that cut. (At
        # half the tallest, muscle's 2483 / 2480 bars were too short to hold
        # their count and it ran out of the bottom.) All counts are black, and
        # the bars no query colours (significant against control only) are a
        # light grey so black reads on them.
        "Intersection size" = intersection_size(
          counts = TRUE,
          bar_number_threshold = 0.7,
          text_colors = c(on_background = "black", on_bar = "black"),
          text = list(size = fs / .pt, angle = 90, vjust = 0.5),
          text_mapping = aes(
            y = exclusive_intersection_size,
            hjust = ifelse(exclusive_intersection_size <=
                             0.7 * max(exclusive_intersection_size, na.rm = TRUE),
                           -0.15, 1.1)
          )
        ) +
          scale_y_continuous(expand = expansion(mult = c(0, 0.75))) +
          ylab(if (first) "Intersection\nsize" else NULL) +
          guides(fill = "none")
      ),
      matrix = intersection_matrix(
        geom = geom_point(shape = "square", size = 1.3),
        segment = geom_segment(linetype = "dotted", linewidth = 0.25)
      ),
      queries = custom_colors,
      themes = upset_modify_themes(list(
        "Intersection size" = theme(
          text = element_text(size = fs, colour = "black"),
          axis.text.y = element_text(size = fs, colour = "black"),
          axis.title.y = if (first) element_text(size = fs, lineheight = 0.9)
                         else element_blank(),
          plot.margin = margin(0, 1, 0, 1)
        ),
        "intersections_matrix" = theme(
          text = element_text(size = fs, colour = "black"),
          axis.text.y = if (first) element_text(size = fs, colour = "black") else element_blank(),
          axis.title = element_blank(),
          plot.margin = margin(0, 1, 0, 1)
        )
      ))
    )
  })

  combined_upset <- patchwork::wrap_plots(upset_list, nrow = 1)

  scatter / combined_upset +
    plot_layout(heights = c(1.35, 1))
}

# ---- FIG3B — muscle transcriptomics pathway enrichment, RE vs EE -----------

# Over-representation analysis of the features that are significant in the
# RE-vs-EE contrast and in exactly one exercise arm. ORA is run per tissue x
# assay x arm against that tissue x assay's own measured genes as background;
# only muscle transcriptomics clears the 50-feature minimum. The top 15
# signatures per arm are drawn as a bubble heatmap, coloured by -log10 p-value
# and shaded by BH-adjusted significance.
#
# This panel also writes three supplementary sub-tables, all of them by-products
# of the loop below rather than separate computations:
#
#   ST3a  the muscle transcriptomics features significant in EE only — the ORA's
#         own input list for that arm
#   ST3b  the same for RE
#   ST3c  the accumulated ORA results the panel plots the top 15 of
#
# Writing them anywhere else would mean a second pass over the same fit, and the
# panel plots a slice of ST3c, so the two could disagree about a p-value.

fig3b <- function() {
  panel_init("FIG3B")

  categorized <- re_vs_ee_features()

  # ORA per tissue x assay x arm. Metabolomics and phosphoproteomics are
  # skipped: their signature databases (RefMet, PTMsigDB) are not gene sets.
  all_ora_results <- data.frame()

  # The per-arm input lists ST3a and ST3b report, captured as the loop builds
  # them. Muscle transcriptomics only, which is what those two sub-tables are.
  ora_inputs <- list()

  for (tissue_i in MotrpacHumanPreSuspensionAnalysis::tissue_available_list()) {
    assays_i <- categorized |>
      dplyr::filter(tissue == tissue_i) |>
      dplyr::pull(assay) |>
      unique()

    for (assay_i in assays_i) {
      if (assay_i == "metab" || assay_i == "prot-ph") next

      for (group_i in c("Only EE", "Only RE")) {
        contrast_i <- if (group_i == "Only EE") "EE" else "RE"

        # Every gene measured in this tissue x assay is the ORA background.
        all_results <- categorized |>
          dplyr::filter(tissue == tissue_i, assay == assay_i) |>
          dplyr::left_join(
            MotrpacHumanPreSuspensionAnalysis::HUMAN_FEATURE_TO_GENE,
            by = c("feature_id", "assay")
          ) |>
          dplyr::filter(!is.na(gene_symbol))

        sig_results <- all_results |>
          dplyr::filter(Significant_in == group_i, adj_p_value < 0.1)

        message(paste(tissue_i, group_i, assay_i, nrow(sig_results)))

        # Too few hits to over-represent anything.
        if (nrow(sig_results) < 50) next

        if (tissue_i == "muscle" && assay_i == "transcript-rna-seq") {
          ora_inputs[[contrast_i]] <- sig_results
        }

        significant <- as.character(unique(sig_results$gene_symbol))
        all_feats   <- as.character(unique(all_results$gene_symbol))

        ora_results <- MotrpacHumanPreSuspensionAnalysis::run_ORA(
          input = significant,
          background = all_feats
        )

        all_ora_results <- rbind(
          all_ora_results,
          dplyr::mutate(
            ora_results,
            tissue = tissue_i,
            assay = assay_i,
            contrast = contrast_i
          )
        )
      }
    }
  }

  all_ora_results$contrast <- as.factor(all_ora_results$contrast)

  write_st3a(ora_inputs)
  write_st3b(ora_inputs)
  write_st3c(all_ora_results)

  # Top 15 signatures per arm, then the database prefix stripped off the label.
  ora_figure <- all_ora_results |>
    dplyr::filter(tissue == "muscle") |>
    dplyr::group_by(contrast) |>
    dplyr::arrange(adj_p_value, .by_group = TRUE) |>
    dplyr::slice_head(n = 15) |>
    dplyr::ungroup() |>
    dplyr::filter(adj_p_value < 0.05) |>
    dplyr::mutate(
      neg_log10_p = -log10(p_value),
      set_short = truncate_set_label(
        stringr::str_remove(set, paste0("^", database, "_"))
      )
    )

  # The curated subset drawn (config/highlights.json, "FIG3B"): the top 15 per
  # arm above, minus the terms whose names were cut off at print size and the
  # terms that repeat a concept already shown. Matched on set_short, the label
  # the panel prints. A curated term missing from this run's top 15 is an
  # error rather than a silently shorter panel.
  curated <- highlight_pathways("FIG3B")$set
  missing <- setdiff(curated, ora_figure$set_short)
  if (length(missing) > 0) {
    stop("FIG3B: ", length(missing), " curated term(s) not in this run's top 15 ",
         "per arm: ", paste(missing, collapse = ", "),
         "\n  The FIG3B selection in config/highlights.json was made against a ",
         "different ORA than the one this build produced.", call. = FALSE)
  }
  ora_figure <- dplyr::filter(ora_figure, set_short %in% curated)

  dotplot <- draw_fig3b(ora_figure)
  export_panel(dotplot, "FIG3B")
}

#' A pathway's printed label: the set name with underscores as spaces, in
#' sentence case, so a full name fits on its bar at print size. Words with a
#' digit, roman numerals and the acronyms below stay in capitals; labels that
#' already carry lower case (MitoCarta-style names) are left as they are.
FIG3B_ACRONYMS <- c("RNA", "DNA", "II", "III", "IV", "ATP", "NADH", "TCA", "S", "G1", "G2",
                    "M", "MAPK", "TGF", "MHC")

fig3b_label <- function(set_short) {
  vapply(set_short, function(s) {
    if (grepl("[a-z]", s)) return(s)
    words <- strsplit(gsub("_", " ", s), " ")[[1]]
    keep <- grepl("[0-9]", words) | words %in% FIG3B_ACRONYMS
    words <- ifelse(keep, words, tolower(words))
    out <- paste(words, collapse = " ")
    paste0(toupper(substr(out, 1, 1)), substring(out, 2))
  }, character(1), USE.NAMES = FALSE)
}

#' FIG3B's drawing: one bar per enriched pathway, its length -log10(p), its
#' colour the arm (EE / RE) it was selected for, lightened so the pathway name
#' written over it in black stays legible. The same form as Figure 1's pathway
#' bars.
#'
#' Every term drawn has adj. p < 0.05 in the arm it was selected for; the
#' figure legend says so. A term selected in both arms gets a bar for each,
#' sharing its row.
draw_fig3b <- function(ora_figure) {
  fs <- FIG3_FS
  arm_cols <- c(
    EE = MotrpacHumanPreSuspensionAnalysis::HUMAN_EXERCISE_GROUP_COLORS[["ADUEndur"]],
    RE = MotrpacHumanPreSuspensionAnalysis::HUMAN_EXERCISE_GROUP_COLORS[["ADUResist"]]
  )
  # 55% of the way to white: light enough for black text, still the arm's hue.
  arm_fill <- vapply(arm_cols, function(col)
    grDevices::colorRampPalette(c(col, "white"))(100)[56], character(1))

  df <- data.frame(
    set_short = as.character(ora_figure$set_short),
    arm = as.character(ora_figure$contrast),
    stat = ora_figure$neg_log10_p,
    stringsAsFactors = FALSE
  )
  # Rows in the order they were selected, arm by arm (EE first), top down.
  order_sets <- unique(df$set_short)
  df$label <- factor(fig3b_label(df$set_short),
                     levels = rev(fig3b_label(order_sets)))
  df$arm <- factor(df$arm, levels = c("EE", "RE"))
  labels <- df[!duplicated(df$set_short), ]

  ggplot(df, aes(x = .data$stat, y = .data$label)) +
    geom_col(aes(fill = .data$arm), width = 0.86,
             position = position_dodge2(preserve = "single", padding = 0.05)) +
    geom_text(data = labels, inherit.aes = FALSE,
              mapping = aes(x = 0, y = .data$label, label = .data$label),
              hjust = 0, nudge_x = 0, size = fs / .pt, colour = "black") +
    scale_fill_manual(values = arm_fill, name = NULL, drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(title = "Muscle Transcriptomics", x = expression(-log[10](p)), y = NULL) +
    guides(fill = guide_legend(nrow = 1, override.aes = list(colour = NA))) +
    theme_minimal(base_size = fs) +
    theme(
      text = element_text(size = fs, colour = "black"),
      axis.text.x = element_text(size = fs, colour = "black"),
      axis.text.y = element_blank(),
      axis.ticks.x = element_line(linewidth = 0.25),
      axis.ticks.length.x = unit(0.6, "mm"),
      axis.line.x = element_line(linewidth = 0.3),
      panel.grid = element_blank(),
      plot.title = element_text(size = FIG3_FS_TITLE, face = "bold", hjust = 0.5,
                                margin = margin(0, 0, 0.8, 0)),
      legend.position = "top",
      legend.justification = "right",
      legend.key.size = unit(2.4, "mm"),
      legend.text = element_text(size = fs),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(0.4, "mm"),
      # A 3 mm left margin, kept clear for the arrows assemble/ draws in from
      # panel a's muscle UpSet.
      plot.margin = margin(1, 1, 1, 3, "mm")
    )
}

# ---- ST3a, ST3b — the ORA input lists --------------------------------------

# One sub-table per arm, same schema. entrez_gene and gene_symbol are already on
# the frame: the ORA background join above attached them, and they are what the
# gene sets were matched on.
write_ora_input <- function(ora_inputs, arm, table_id) {
  input_rows <- ora_inputs[[arm]]
  if (is.null(input_rows)) {
    stop(table_id, ": no muscle transcriptomics input list for the ", arm,
         " arm — the ORA loop skipped it, so there is nothing to report.",
         call. = FALSE)
  }
  export_table(
    as.data.frame(input_rows)[, table_spec(table_id)$columns, drop = FALSE],
    table_id
  )
}

write_st3a <- function(ora_inputs) write_ora_input(ora_inputs, "EE", "ST3a")
write_st3b <- function(ora_inputs) write_ora_input(ora_inputs, "RE", "ST3b")

# ---- ST3c — the accumulated ORA --------------------------------------------

# Muscle only, matching what the panel plots and what the table reports. The
# other tissue x assay combinations never clear the 50-feature minimum, so this
# filter is a statement of scope rather than a reduction.
write_st3c <- function(all_ora_results) {
  st3c <- all_ora_results |>
    dplyr::filter(tissue == "muscle") |>
    # z.std is the two-sided p converted to a z score by the inverse normal cdf.
    # A p small enough to round to zero sends qnorm to Inf, so it is capped at 15 —
    # beyond that the score is reporting the floating-point floor, not the data.
    dplyr::mutate(
      z.std = stats::qnorm(1 - .data$p_value / 2),
      z.std = ifelse(is.infinite(.data$z.std), 15, .data$z.std),
      contrast = as.character(.data$contrast)
    ) |>
    as.data.frame()

  export_table(st3c[, table_spec("ST3c")$columns, drop = FALSE], "ST3c")
}

# ---- FIG3C — features responding in opposite directions to EE and RE -------

# Every feature that is significantly UP in one exercise arm and significantly
# DOWN in the other at the same timepoint, plotted as its endurance logFC
# against its resistance logFC. Point outline is the tissue, fill is the ome, and
# the labelled points are those furthest from agreement.
#
# The diagonal is what the panel is about: a feature on it responds the same way
# to both arms, and everything here is off it by construction — the second and
# fourth quadrants are the whole population.
#
# Ported from Opposite_EE_vs_RE.Rmd, which drew this as
# `opposite_ee_vs_re_all_per_tissue.pdf`. The frame and the label rule are in
# helpers/FIG3_ED4.R, shared with ED4F, which is the same Rmd's muscle-only
# version.

fig3c = function() {
  panel_init("FIG3C")

  opposite = opposite_ee_re_table(selected_tissues = "all")

  tissue_colors = lookup_colors(
  MotrpacHumanPreSuspensionAnalysis::HUMAN_TISSUE_COLORS,
  sort(unique(as.character(opposite$tissue))), "tissue"
  )

  # Built before export_panel() opens its device: draw_fig3c() renders the two
  # legends to grobs, and doing that on the open PDF starts a blank first page.
  p = draw_fig3c(opposite, tissue_colors)
  export_panel(p, "FIG3C")
}

#' One legend of a ggplot, as a grob, for placing inside a plot.
legend_grob <- function(p) {
  g <- ggplotGrob(p)
  i <- grep("^guide-box", g$layout$name)
  i <- i[vapply(g$grobs[i], function(x) !inherits(x, "zeroGrob"), logical(1))]
  if (length(i) == 0) stop("no legend to extract", call. = FALSE)
  g$grobs[[i[1]]]
}

# Short ome names for FIG3C's legend, so the ome and tissue keys fit together
# in the plot's empty south-west corner.
FIG3C_OME_SHORT <- c(Metabolomics = "Metab", Phosphoproteomics = "Phospho",
                     Transcriptomics = "RNA", Proteomics = "Prot")

#' FIG3C's drawing. Both legends sit inside the plot, stacked in its empty
#' south-west corner, the ome names abbreviated. The EE / RE figurine icons
#' added at assembly are dropped.
draw_fig3c <- function(opposite, tissue_colors) {
  fs <- FIG3_FS
  ome_scale <- ome_fill_scale(opposite$assay)
  short <- FIG3C_OME_SHORT[ome_scale$labels]
  # unname(): a named labels vector is matched to the breaks by name.
  ome_scale$labels <- unname(ifelse(is.na(short), ome_scale$labels, short))

  legend_theme <- theme(
    legend.title = element_text(size = fs, face = "bold"),
    legend.text = element_text(size = fs),
    legend.key.size = unit(2.4, "mm"),
    legend.spacing.y = unit(0.4, "mm"),
    legend.margin = margin(0.5, 0.5, 0.5, 0.5),
    legend.background = element_rect(fill = scales::alpha("white", 0.8), colour = NA)
  )

  # color and fill are mapped at the top level, not inside geom_point: the label
  # layer below recolours itself with after_scale(fill), which can only see an
  # aesthetic it inherits. The zero lines are drawn with inherit.aes = FALSE so
  # they do not pick up either scale.
  base = ggplot(opposite, aes(x = .data$logFC_Endur, y = .data$logFC_Resist,
                             color = .data$tissue, fill = .data$assay)) +
    geom_hline(yintercept = 0, linewidth = 0.25, color = "grey80",
               inherit.aes = FALSE) +
    geom_vline(xintercept = 0, linewidth = 0.25, color = "grey80",
               inherit.aes = FALSE) +
    geom_point(size = 1.3, shape = 21, stroke = 0.5) +
    geom_text_repel(
      aes(label = .data$plot_label, color = after_scale(fill)),
      size = fs / .pt, box.padding = 0.15, point.padding = 0.1,
      max.overlaps = Inf, max.iter = 10000, force = 2, force_pull = 1,
      min.segment.length = 0, segment.size = 0.2, segment.alpha = 0.6,
      show.legend = FALSE
    ) +
    scale_color_manual(name = "tissue", values = tissue_colors) +
    scale_fill_manual(name = "ome", values = ome_scale$colors,
                      labels = ome_scale$labels) +
    guides(fill = guide_legend(order = 1, override.aes = list(size = 1.6, color = "black", stroke = 0.3)),
           color = guide_legend(order = 2, override.aes = list(size = 1.6, fill = "white", stroke = 0.7))) +
    labs(
      title = "Differential EE vs RE responses",
      x = "log2FC endurance",
      y = "log2FC resistance"
    ) +
    theme_minimal(base_size = fs) +
    theme(
      text = element_text(size = fs, colour = "black"),
      axis.text = element_text(size = fs, colour = "black"),
      plot.title = element_text(size = FIG3_FS_TITLE, hjust = 0.5),
      plot.margin = margin(1, 1, 1, 1)
    ) +
    legend_theme

  # One legend grob holding both keys, ome above tissue, left-aligned.
  legends <- legend_grob(base + theme(legend.box = "vertical",
                                      legend.box.just = "left",
                                      legend.spacing.y = unit(0.6, "mm"),
                                      legend.key.size = unit(2.2, "mm")))

  base + theme(legend.position = "none") +
    patchwork::inset_element(legends, left = 0, bottom = 0, right = 0.32, top = 0.5,
                             align_to = "panel", clip = FALSE, on_top = TRUE)
}

# ---- FIG3D — CAR 6:0, BCKDHB, CBFA2T3 and LRRC14B trajectories -------------

# Four features whose responses separate between the resistance and endurance
# exercise groups, each drawn as the exercise-group mean with a 95% confidence
# interval across the acute timepoints. A point is filled black where that
# timepoint's adjusted p value is below 0.05. The four sub-plots sit two per row
# under one collected legend.
#
# The plot is one entry of the single-feature catalog in single_feature_plots.R.

fig3d <- function() {
  panel_init("FIG3D")
  export_panel(fig3d_print_size(single_feature_plot("FIG3D")), "FIG3D")
}

#' The FIG3D catalog plot with every text element set to the printed size.
#'
#' The plot itself comes from single_feature_plots.R, which other figures share,
#' so the sizes are applied here, over the whole patchwork, rather than there.
#' Point and line sizes are the catalog's own.
fig3d_print_size <- function(p) {
  fs <- FIG3_FS
  p & theme(
    text = element_text(size = fs, colour = "black"),
    axis.text = element_text(size = fs, colour = "black"),
    axis.title = element_text(size = fs),
    strip.text = element_text(size = fs, margin = margin(1, 1, 1, 1)),
    plot.title = element_text(size = fs),
    plot.subtitle = element_text(size = fs),
    legend.text = element_text(size = fs),
    # The catalog's legend titles (randomGroupCode, below_p_cutoff) are
    # variable names, and with them the one-line legend is wider than the
    # panel. Untitled, the group and significance keys stack on two lines.
    legend.title = element_blank(),
    legend.box = "vertical",
    legend.spacing.y = unit(0.3, "mm"),
    legend.key.size = unit(2.4, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(1, 1, 1, 1)
  )
}

# ---- FIG3EFG — VO2peak association and acute response ----------------------

# One figure in place of the three dumbbell panels e, f and g. Muscle transcripts
# whose baseline abundance is associated with VO2peak (FDR < 0.05 in the
# analysis/03_clinical_omics.R fit) and that respond to acute exercise in a
# category's pattern, capped at the 70 rows VO2MAX_MAX_ROWS allows per category.
# Columns are the three categories, rows the three post-exercise timepoints;
# within a block, one row per transcript, the EE and RE z statistics joined by a
# segment and the VO2peak association tiled beside it. One legend, one z axis and
# one VO2peak colour scale for all nine blocks.
#
# The categories are declared in VO2MAX_PANELS in helpers/FIG3_ED4.R, which is
# where the drawing lives.

fig3efg <- function() {
  # The manifest marks CLINICAL_OMICS_TABLE must_exist for this panel, so an
  # unrun fit is reported with the command that produces it rather than dying on
  # a missing path. A fit produced elsewhere therefore has to be named in
  # CLINICAL_OMICS_TABLE, not only in FIG3_CLINICAL_OMICS_TABLE, for this panel
  # to run.
  skip <- skip_if_no_fit("FIG3EFG")
  if (!is.null(skip)) return(skip)

  panel_init("FIG3EFG")

  export_panel(function() print(vo2max_dumbbell_combined()), "FIG3EFG")
}

run_panels(list(FIG3A = fig3a, FIG3B = fig3b, FIG3C = fig3c, FIG3D = fig3d,
                FIG3EFG = fig3efg))

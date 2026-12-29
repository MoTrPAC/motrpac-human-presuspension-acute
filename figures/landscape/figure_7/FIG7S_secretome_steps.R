# FIG7S_secretome_steps.R — the secretome filtering steps behind FIG7S and
# ST7b.
#
# Exercise-responsive genes (muscle, adipose or blood; RNA or protein) are
# filtered step by step to genes the Human Protein Atlas lists as secreted,
# then to those measured in plasma protein (Olink), then to those
# differentially abundant there, and finally split by whether the tissue and
# plasma directions agree. Genes are matched by Ensembl ID, with a gene-symbol
# fallback for plasma (e.g. CCL3).
#
# Ported from precovid-analyses 8f76df4 (Gayatri Iyer, "Add HPA secretome bar
# plot for exerkine figure"),
# figures/landscape/figure_8/new_secretome_figure/tissue_blood_secretome_v2.R.
# The counting is unchanged. What differs:
#   - the DA frame is secretome_da() (FIG7_ED9_helpers.R), the same four omes
#     and exercise-vs-control contrasts the original read through
#     load_differential_analysis(), with Ensembl IDs from
#     HUMAN_FEATURE_TO_GENE as combine_with_featgene = TRUE gives them;
#   - the HPA columns come from a trimmed copy of proteinatlas.tsv vendored at
#     figure_7/sources/hpa_secretome_location.tsv;
#   - "in the exerkine list" is checked against this repo's own ST7a genes
#     rather than a copy of the supplementary workbook.
#
# Sourced after FIG7_ED9_helpers.R. Attaches no packages.

SECRETOME_STEP_LAYERS <- c("Muscle RNA", "Muscle protein", "Adipose RNA",
                           "Adipose protein", "Blood RNA")  # phospho-only genes not counted

SECRETOME_STEPS <- c("DA in tissue", "HPA secreted", "Secreted, measured in plasma",
                     "Secreted, DA in plasma", "Direction: tissue vs plasma")

SECRETOME_SEC_COLORS <- c("Secreted to blood" = "#2C7FB8", "Secreted elsewhere" = "#F28E2B")
SECRETOME_DIR_COLORS <- c("Concordant up" = "#C51B7D", "Concordant down" = "#4D9221",
                          "Discordant" = "grey50", "Mixed" = "grey80")

#' Up / Down / Mixed across a gene's significant contrasts.
secretome_call_direction <- function(logFC) {
  dplyr::case_when(all(logFC > 0) ~ "Up", all(logFC < 0) ~ "Down", .default = "Mixed")
}

#' Gene, Ensembl ID and HPA secretome location, one row per Ensembl ID.
hpa_secretome <- function(path = NULL) {
  if (is.null(path)) {
    path <- panel_source("figure_7", "hpa_secretome_location.tsv",
                         env_var = "ACUTE_HPA_SECRETOME_TSV")
  }
  x <- utils::read.delim(path, check.names = FALSE, quote = "", na.strings = "",
                         stringsAsFactors = FALSE, colClasses = "character")
  x <- data.frame(hpa_gene = x$Gene, ensembl_gene = x$Ensembl,
                  hpa_secretome_location = x$`Secretome location`,
                  stringsAsFactors = FALSE)
  x <- x[!is.na(x$ensembl_gene), , drop = FALSE]
  x[!duplicated(x$ensembl_gene), , drop = FALSE]
}

#' Gene symbols HPA calls secreted, to blood or elsewhere: the two groups the
#' secretome steps carry forward. FIG7A and ED9B split candidates on this.
hpa_secreted_symbols <- function(hpa = hpa_secretome()) {
  loc <- hpa$hpa_secretome_location
  unique(hpa$hpa_gene[!is.na(loc) & grepl("^Secreted|Locally secreted", loc)])
}

#' The DA frame in the original's shape: one row per contrast, with layer,
#' gene symbol and Ensembl ID.
secretome_steps_da <- function(da = secretome_da()) {
  mapping <- MotrpacHumanPreSuspensionAnalysis::HUMAN_FEATURE_TO_GENE
  mapping <- mapping[mapping$assay %in% unique(da$assay), c("assay", "feature_id", "ensembl_gene")]
  idx <- match(paste(da$assay, da$feature_id), paste(mapping$assay, mapping$feature_id))
  da$ensembl_gene <- sub("\\..*$", "", as.character(mapping$ensembl_gene)[idx])

  tissue_title <- tools::toTitleCase(da$tissue)
  da$layer <- dplyr::case_when(
    da$tissue == "blood" & da$assay == "prot-ol" ~ "Plasma protein",
    da$tissue == "blood" & da$assay == "transcript-rna-seq" ~ "Blood RNA",
    da$tissue %in% c("muscle", "adipose") & da$assay == "transcript-rna-seq" ~ paste(tissue_title, "RNA"),
    da$tissue %in% c("muscle", "adipose") & da$assay == "prot-pr" ~ paste(tissue_title, "protein"),
    da$tissue %in% c("muscle", "adipose") & da$assay == "prot-ph" ~ paste(tissue_title, "phospho"),
    .default = NA_character_)
  da <- da[!is.na(da$layer), , drop = FALSE]

  # Missing Ensembl IDs filled from symbols that map to exactly one ID.
  has_both <- !is.na(da$ensembl_gene) & da$ensembl_gene != "" &
    !is.na(da$gene_symbol) & da$gene_symbol != ""
  pairs <- unique(da[has_both, c("gene_symbol", "ensembl_gene")])
  pairs <- pairs[!pairs$gene_symbol %in% pairs$gene_symbol[duplicated(pairs$gene_symbol)], ]
  missing <- is.na(da$ensembl_gene) | da$ensembl_gene == ""
  da$ensembl_gene[missing] <- pairs$ensembl_gene[match(da$gene_symbol[missing], pairs$gene_symbol)]
  da[!is.na(da$ensembl_gene) & da$ensembl_gene != "", , drop = FALSE]
}

#' Every step's genes: the per-gene table (ST7b), and the bar segments FIG7S
#' draws.
#'
#' @param da secretome_steps_da().
#' @param hpa hpa_secretome().
#' @param exerkine_genes Gene symbols in ST7a, for the in_exerkine_list column.
secretome_steps <- function(da, hpa, exerkine_genes) {
  `%>%` <- dplyr::`%>%`
  fdr <- SECRETOME_FDR

  gene_labels <- da %>%
    dplyr::filter(!is.na(gene_symbol), gene_symbol != "") %>%
    dplyr::distinct(ensembl_gene, gene_symbol) %>%
    dplyr::group_by(ensembl_gene) %>%
    dplyr::summarise(gene_symbol = dplyr::first(gene_symbol), .groups = "drop")

  gene_dir <- da %>%
    dplyr::filter(adj_p_value < fdr) %>%
    dplyr::group_by(ensembl_gene, layer) %>%
    dplyr::summarise(direction = secretome_call_direction(logFC), .groups = "drop")

  tissue_dir <- gene_dir %>% dplyr::filter(layer %in% SECRETOME_STEP_LAYERS)

  da_layers <- tissue_dir %>%
    dplyr::group_by(ensembl_gene) %>%
    dplyr::summarise(da_layers = paste(layer[order(match(layer, SECRETOME_STEP_LAYERS))],
                                       collapse = "; "),
                     .groups = "drop")

  plasma <- da %>% dplyr::filter(layer == "Plasma protein")
  plasma_dir <- gene_dir %>%
    dplyr::filter(layer == "Plasma protein") %>%
    dplyr::select(ensembl_gene, plasma_direction = direction)
  plasma_sym_dir <- plasma %>%
    dplyr::filter(adj_p_value < fdr, !is.na(gene_symbol), gene_symbol != "") %>%
    dplyr::group_by(gene_symbol) %>%
    dplyr::summarise(direction = secretome_call_direction(logFC), .groups = "drop")

  gene_table <- da_layers %>%
    dplyr::left_join(gene_labels, by = "ensembl_gene") %>%
    dplyr::left_join(hpa, by = "ensembl_gene") %>%
    dplyr::left_join(plasma_dir, by = "ensembl_gene") %>%
    dplyr::mutate(
      secretome_group = dplyr::case_when(
        grepl("Secreted to blood", hpa_secretome_location) ~ "Secreted to blood",
        grepl("^Secreted|Locally secreted", hpa_secretome_location) ~ "Secreted elsewhere",
        .default = "Not secreted / not annotated"),
      ens_measured = ensembl_gene %in% plasma$ensembl_gene,
      sym_measured = gene_symbol %in% plasma$gene_symbol | hpa_gene %in% plasma$gene_symbol,
      plasma_direction = ifelse(ens_measured, plasma_direction,
                                dplyr::coalesce(
                                  plasma_sym_dir$direction[match(gene_symbol, plasma_sym_dir$gene_symbol)],
                                  plasma_sym_dir$direction[match(hpa_gene, plasma_sym_dir$gene_symbol)])),
      plasma_status = dplyr::case_when(!is.na(plasma_direction) ~ "DA in plasma",
                                       ens_measured | sym_measured ~ "Measured, not DA",
                                       .default = "Not measured"),
      in_exerkine_list = ifelse(gene_symbol %in% exerkine_genes | hpa_gene %in% exerkine_genes,
                                "Yes", "No"),
      gene_label = dplyr::coalesce(gene_symbol, hpa_gene, ensembl_gene)) %>%
    dplyr::select(ensembl_gene, gene_label, da_layers, secretome_group, hpa_secretome_location,
                  plasma_status, plasma_direction, in_exerkine_list)

  secreted <- gene_table %>% dplyr::filter(secretome_group != "Not secreted / not annotated")

  # Tissue against plasma direction, per layer, then one call per gene: the
  # same in every layer, otherwise Mixed.
  concordance <- tissue_dir %>%
    dplyr::inner_join(secreted %>% dplyr::filter(plasma_status == "DA in plasma") %>%
                        dplyr::select(ensembl_gene, plasma_direction), by = "ensembl_gene") %>%
    dplyr::mutate(concordance = dplyr::case_when(
      direction == "Mixed" | plasma_direction == "Mixed" ~ "Mixed",
      direction == "Up" & plasma_direction == "Up" ~ "Concordant up",
      direction == "Down" & plasma_direction == "Down" ~ "Concordant down",
      .default = "Discordant")) %>%
    dplyr::group_by(ensembl_gene) %>%
    dplyr::summarise(concordance = ifelse(dplyr::n_distinct(concordance) == 1,
                                          dplyr::first(concordance), "Mixed"),
                     .groups = "drop")

  secreted <- secreted %>% dplyr::left_join(concordance, by = "ensembl_gene")

  # Bar segments: each step's total on a log10 scale, split by group.
  steps <- SECRETOME_STEPS
  in_plasma <- secreted %>% dplyr::filter(plasma_status == "DA in plasma")
  group_order <- c("Not split", names(SECRETOME_SEC_COLORS), names(SECRETOME_DIR_COLORS))

  seg <- dplyr::bind_rows(
    dplyr::tibble(step = steps[1], group = "Not split", n = nrow(gene_table)),
    secreted %>% dplyr::count(group = secretome_group) %>% dplyr::mutate(step = steps[2]),
    secreted %>% dplyr::filter(plasma_status != "Not measured") %>%
      dplyr::count(group = secretome_group) %>% dplyr::mutate(step = steps[3]),
    in_plasma %>% dplyr::count(group = secretome_group) %>% dplyr::mutate(step = steps[4]),
    in_plasma %>% dplyr::count(group = concordance) %>% dplyr::mutate(step = steps[5])
  ) %>%
    dplyr::mutate(group = factor(group, levels = group_order)) %>%
    dplyr::arrange(step, group) %>%
    dplyr::group_by(step) %>%
    dplyr::mutate(total = sum(n),
                  len = log10(total),
                  xmax = len * cumsum(n) / total,
                  xmin = len * (cumsum(n) - n) / total) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(y = match(step, rev(steps)))

  list(gene_table = gene_table, secreted = as.data.frame(secreted), seg = seg)
}

#' The genes FIG7S ends on: HPA-secreted and differentially abundant in plasma
#' protein. FIG7A draws exactly these rows, so panel b continues where panel a
#' stops, and ED9B draws every other exerkine candidate.
#'
#' Memoised: FIG7S, FIG7A and ED9B all want the same list, with no arguments.
secretome_main_genes <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    steps <- secretome_steps(secretome_steps_da(), hpa_secretome(), character(0))
    s <- steps$secreted
    cache <<- sort(unique(s$gene_label[s$plasma_status == "DA in plasma"]))
    cache
  }
})

#' FIG7S as a Sankey: the secreted genes flowing through the plasma steps.
#'
#' Columns are the HPA secretome group, measured in plasma or not, DA in plasma
#' or not, and the tissue-plasma direction. Flows keep the secretome group's
#' colour throughout; genes that drop out end in a grey node. Heights are
#' linear in genes, so the first step (all DA genes against the secreted ones)
#' is stated in the header rather than drawn: at this scale its 12,000-odd
#' genes would flatten everything after it.
#'
#' @param secreted secretome_steps()$secreted.
#' @param n_tissue Genes DA in tissue (nrow of secretome_steps()$gene_table).
#' @param fontsize Text size in pt.
secretome_steps_sankey <- function(secreted, n_tissue, fontsize = 6) {
  g <- data.frame(
    s1 = secreted$secretome_group,
    s2 = ifelse(secreted$plasma_status == "Not measured", "Not measured", "Measured in plasma"),
    s3 = ifelse(secreted$plasma_status == "DA in plasma", "DA in plasma",
                ifelse(secreted$plasma_status == "Not measured", NA, "Measured, not DA")),
    s4 = ifelse(secreted$plasma_status == "DA in plasma", secreted$concordance, NA),
    stringsAsFactors = FALSE
  )
  levels <- list(
    s1 = names(SECRETOME_SEC_COLORS),
    s2 = c("Measured in plasma", "Not measured"),
    s3 = c("DA in plasma", "Measured, not DA"),
    s4 = names(SECRETOME_DIR_COLORS)
  )
  total <- nrow(g)
  gap <- total * 0.045
  node_w <- 0.07

  # Node rectangles per column, stacked from the top (y = 0 downwards). The
  # direction split is drawn separately, enlarged.
  nodes <- do.call(rbind, lapply(1:3, function(k) {
    col <- names(levels)[k]
    n <- vapply(levels[[k]], function(l) sum(g[[col]] == l, na.rm = TRUE), numeric(1))
    keep <- n > 0
    n <- n[keep]
    top <- -(cumsum(n) - n) - gap * (seq_along(n) - 1)
    data.frame(col = k, node = names(n), n = n, ymax = top, ymin = top - n,
               stringsAsFactors = FALSE)
  }))
  node_at <- function(k, l) nodes[nodes$col == k & nodes$node == l, ]

  # Ribbons between consecutive columns, split by secretome group.
  sigmoid <- function(x0, x1, y0a, y0b, y1a, y1b, fill) {
    t <- seq(0, 1, length.out = 40)
    s <- t * t * (3 - 2 * t)
    x <- x0 + (x1 - x0) * t
    data.frame(x = c(x, rev(x)),
               y = c(y0a + (y1a - y0a) * s, rev(y0b + (y1b - y0b) * s)),
               fill = fill)
  }
  ribbons <- list()
  rid <- 0
  for (k in 1:2) {
    from <- names(levels)[k]
    to <- names(levels)[k + 1]
    flows <- stats::aggregate(list(n = rep(1, nrow(g))),
                              by = list(a = g[[from]], b = g[[to]], s1 = g$s1), FUN = sum)
    flows <- flows[!is.na(flows$b), , drop = FALSE]
    if (nrow(flows) == 0) next
    # Leaving a node: ordered by target, then group. Arriving: by source, then group.
    flows <- flows[order(match(flows$a, levels[[k]]), match(flows$b, levels[[k + 1]]),
                         match(flows$s1, levels$s1)), ]
    used_out <- stats::setNames(numeric(0), character(0))
    used_in <- stats::setNames(numeric(0), character(0))
    arrive <- flows[order(match(flows$b, levels[[k + 1]]), match(flows$a, levels[[k]]),
                          match(flows$s1, levels$s1)), ]
    arrive$off <- stats::ave(arrive$n, arrive$b, FUN = function(v) cumsum(v) - v)
    for (i in seq_len(nrow(flows))) {
      f <- flows[i, ]
      a <- node_at(k, f$a)
      b <- node_at(k + 1, f$b)
      o_out <- if (is.na(used_out[f$a])) 0 else used_out[f$a]
      used_out[f$a] <- o_out + f$n
      o_in <- arrive$off[arrive$a == f$a & arrive$b == f$b & arrive$s1 == f$s1]
      rid <- rid + 1
      r <- sigmoid(k + node_w / 2, k + 1 - node_w / 2,
                   a$ymax - o_out, a$ymax - o_out - f$n,
                   b$ymax - o_in, b$ymax - o_in - f$n, f$s1)
      r$id <- rid
      ribbons[[rid]] <- r
    }
  }
  ribbons <- do.call(rbind, ribbons)
  ribbons$fill <- unname(SECRETOME_SEC_COLORS[ribbons$fill])

  node_fill <- c(SECRETOME_SEC_COLORS,
                 "Measured in plasma" = "grey35", "DA in plasma" = "grey35",
                 "Not measured" = "grey80", "Measured, not DA" = "grey80")
  nodes$fill <- unname(node_fill[nodes$node])
  nodes$label <- paste0(nodes$node, " (", nodes$n, ")")

  # The direction split of the genes DA in plasma, enlarged: a stack spanning
  # most of the column height, joined to its source node by a grey wedge.
  da <- node_at(3, "DA in plasma")
  dir_n <- vapply(levels$s4, function(l) sum(g$s4 == l, na.rm = TRUE), numeric(1))
  dir_n <- dir_n[dir_n > 0]
  zoom_h <- total * 0.62
  zoom_gap <- zoom_h * 0.03
  scale <- (zoom_h - zoom_gap * (length(dir_n) - 1)) / sum(dir_n)
  ztop <- -(cumsum(dir_n) - dir_n) * scale - zoom_gap * (seq_along(dir_n) - 1)
  zoom <- data.frame(node = names(dir_n), n = dir_n, ymax = ztop, ymin = ztop - dir_n * scale,
                     fill = unname(SECRETOME_DIR_COLORS[names(dir_n)]), stringsAsFactors = FALSE)
  zoom$label <- paste0(zoom$node, " (", zoom$n, ")")
  zx <- 3.62
  wedge <- data.frame(x = c(3 + node_w / 2, zx - node_w / 2, zx - node_w / 2, 3 + node_w / 2),
                      y = c(da$ymax, max(zoom$ymax), min(zoom$ymin), da$ymin))

  headers <- data.frame(
    x = c(1, 2, 3, zx) - node_w / 2,
    label = c(sprintf("HPA secreted: %s of %s\ngenes DA in tissue", total, format(n_tissue, big.mark = ",")),
              "Measured in\nplasma protein", "DA in\nplasma protein",
              sprintf("Direction, tissue vs plasma\n(the %s, enlarged)", sum(dir_n)))
  )
  ytop <- gap * 0.8

  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = wedge, ggplot2::aes(x = x, y = y), fill = "grey92", colour = NA) +
    ggplot2::geom_polygon(data = ribbons,
                          ggplot2::aes(x = x, y = y, group = id, fill = fill),
                          alpha = 0.45, colour = NA) +
    ggplot2::geom_rect(data = nodes,
                       ggplot2::aes(xmin = col - node_w / 2, xmax = col + node_w / 2,
                                    ymin = ymin, ymax = ymax, fill = fill),
                       colour = NA) +
    ggplot2::geom_rect(data = zoom,
                       ggplot2::aes(xmin = zx - node_w / 2, xmax = zx + node_w / 2,
                                    ymin = ymin, ymax = ymax, fill = fill),
                       colour = NA) +
    ggplot2::geom_text(data = nodes,
                       ggplot2::aes(x = col + node_w / 2 + 0.03, y = (ymin + ymax) / 2, label = label),
                       hjust = 0, size = fontsize / ggplot2::.pt, lineheight = 0.9) +
    ggplot2::geom_text(data = zoom,
                       ggplot2::aes(x = zx + node_w / 2 + 0.03, y = (ymin + ymax) / 2, label = label),
                       hjust = 0, size = fontsize / ggplot2::.pt) +
    ggplot2::geom_text(data = headers,
                       ggplot2::aes(x = x, y = ytop, label = label),
                       hjust = 0, vjust = 0, size = fontsize / ggplot2::.pt, lineheight = 0.9,
                       fontface = "bold") +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_x_continuous(limits = c(1 - node_w / 2, 4.3), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(min(nodes$ymin), ytop + gap * 4.2), expand = c(0, 0)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme_void(base_size = fontsize) +
    ggplot2::theme(plot.margin = ggplot2::margin(1, 1, 1, 1))
}

#' The FIG7S bar plot: one bar per filtering step, length log10(genes), split
#' by group, with each step's count and split written after the bar.
#'
#' @param seg secretome_steps()$seg.
#' @param fontsize Text size in pt.
secretome_steps_plot <- function(seg, fontsize = 6) {
  `%>%` <- dplyr::`%>%`
  steps <- SECRETOME_STEPS
  group_order <- c("Not split", names(SECRETOME_SEC_COLORS), names(SECRETOME_DIR_COLORS))

  labs_df <- seg %>%
    dplyr::group_by(step, y, total, len) %>%
    dplyr::summarise(detail = paste0(n, " ", tolower(sub("^Secreted ", "", group)), collapse = ", "),
                     .groups = "drop") %>%
    dplyr::mutate(label = ifelse(step == steps[1], format(total, big.mark = ","),
                                 paste0(format(total, big.mark = ","), "  (", detail, ")")))

  ggplot2::ggplot(seg) +
    ggplot2::geom_rect(ggplot2::aes(xmin = xmin, xmax = xmax, ymin = y - 0.35, ymax = y + 0.35,
                                    fill = group)) +
    ggplot2::geom_text(data = labs_df, ggplot2::aes(x = len + 0.06, y = y, label = label),
                       hjust = 0, size = fontsize / ggplot2::.pt) +
    ggplot2::scale_fill_manual(values = c("Not split" = "grey40", SECRETOME_SEC_COLORS,
                                          SECRETOME_DIR_COLORS),
                               breaks = intersect(group_order[-1], as.character(seg$group))) +
    ggplot2::scale_y_continuous(breaks = seq_along(steps), labels = rev(steps),
                                expand = ggplot2::expansion(add = 0.45)) +
    ggplot2::scale_x_continuous(breaks = 0:4, labels = c("1", "10", "100", "1,000", "10,000"),
                                limits = c(0, 7.2), expand = ggplot2::expansion(mult = c(0, 0))) +
    ggplot2::labs(x = "Number of genes (log scale)", y = NULL) +
    ggplot2::theme_minimal(base_size = fontsize) +
    ggplot2::theme(
      text = ggplot2::element_text(size = fontsize, color = "black"),
      axis.text = ggplot2::element_text(size = fontsize, color = "black"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(linewidth = 0.25, color = "grey88"),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = fontsize),
      legend.key.size = grid::unit(2.2, "mm"),
      legend.spacing.x = grid::unit(0.8, "mm"),
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.box.spacing = grid::unit(1, "mm"),
      plot.margin = ggplot2::margin(2, 2, 1, 1)
    ) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1))
}

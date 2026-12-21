#!/usr/bin/env Rscript
# Figure 1 — merged panels B + C: sampling timeline with the samples measured
#
# Panels:  FIG1BC  sampling timeline (old FIG1B) with each group x timepoint's
#                  sample counts drawn inside its cell (old FIG1C)
#
# Lives beside FIG1.R rather than in it while the two versions are compared.
# FIG1.R still builds FIG1C and writes ST1c and ST2b; this script writes no
# tables. When FIG1C is retired, fold this panel into FIG1.R and share
# acute_vials() / fig1bc_counts() instead of keeping the copies here.
#
# Everything is drawn on one millimetre canvas (coord_fixed), so the timeline,
# the header boxes and the cells share one x coordinate and line up by
# construction. Only the group icons (assets/biorender/) and the tissue icons
# (assets/icons/) are images; the frame is rectangles, text and lines. See
# FIG1BC_MERGE_PLAN.md for the layout spec.
#
# Needs consortium data access: load_qc(epigen = TRUE), as for FIG1C, but only
# on the first run. The vial table is then cached in
# staging/derived/fig1bc_vials.rds and later runs only redraw.
#
#   Rscript figures/landscape/figure_1/FIG1BC.R
#
# To reload from the data (e.g. after new QC files):
#   FIG1BC_REFRESH=1 Rscript figures/landscape/figure_1/FIG1BC.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(stringr)
  library(MotrpacHumanPreSuspensionData)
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
  if (nzchar(root)) return(file.path(root, "figure_1"))
  if (file.exists("FIG1BC.R")) return(normalizePath("."))
  stop("cannot tell where FIG1BC.R is. Run it with Rscript, source() it by ",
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

# ---- shared ----------------------------------------------------------------

# Same six omes, in the same order, as FIG1C.
OME_LEVELS <- c(
  "Transcriptomics", "Metabolomics", "Proteomics", "Phosphoproteomics",
  "Chromatin Accessibility (ATAC)", "Methylation"
)

TISSUE_LEVELS <- c("blood", "adipose", "muscle")   # top to bottom in a cell

# Header text as panel B printed it. Keyed by timepoint code, so FIG1C's
# TIMEPOINT_LABELS (in FIG1.R) are not touched.
HEADER_LABELS <- c(
  pre_exercise      = "Pre-Ex",
  during_20_min     = "During\n20 Min",
  during_40_min     = "During\n40 Min",
  post_10_min       = "Post\n10 Min",
  post_15_30_45_min = "Post\n15-45 Min",
  post_3.5_4_hr     = "Post\n3.5/4 Hrs",
  post_24_hr        = "Post\n24 Hrs"
)

GROUP_LABELS <- c(ADUResist = "RE", ADUEndur = "EE", ADUControl = "CON")

# One muted base colour per group. Everything group-coloured is derived from
# it, so the panel reads as one palette: the band is a light tint, the cells a
# lighter one, and the group icon is recoloured to shades of it (the BioRender
# art arrives green / rust / purple). Taken from the package palette every
# other figure uses for the groups (green / orange / purple), so FIG1 matches
# them; the tints below are what mute it.
GROUP_COLS <- stats::setNames(
  unname(MotrpacHumanPreSuspensionAnalysis::HUMAN_EXERCISE_GROUP_COLORS[names(GROUP_LABELS)]),
  unname(GROUP_LABELS)
)
BAND_TINT <- 0.45                 # band = base lightened 45% toward white
CELL_TINT <- 0.85                 # cells inside the band
EXERCISE_GREEN <- "#92C47C"       # panel B's exercise segment
OUTLINE <- "#555555"
BREAK_FILL <- "#333333"

# ---- data ------------------------------------------------------------------

# One row per measured vial on the acute visit. Copied from FIG1.R's
# acute_vials() so that script stays untouched while both exist.
acute_vials <- function() {
  qc_object <- MotrpacHumanPreSuspensionData::load_qc(
    epigen = TRUE,
    gsutil = Sys.getenv("GSUTIL", unset = "gsutil"),
    repo_local_dir = epigen_qc_dir()
  )
  vial_blocks <- list()
  for (tiss in names(qc_object)) {
    for (assay1 in names(qc_object[[tiss]])) {
      vial_blocks[[length(vial_blocks) + 1L]] <-
        data.frame(vialLabel = names(qc_object[[tiss]][[assay1]][["qc_norm"]])) %>%
        mutate(tissue = tiss, assay = assay1)
    }
  }
  all_vials <- bind_rows(vial_blocks)

  MotrpacHumanPreSuspensionData::load_pheno()$pheno_data %>%
    select("pid", "vialLabel", "visitcode", "randomGroupCode", "Timepoint") %>%
    right_join(all_vials, by = "vialLabel") %>%
    filter(.data$visitcode == "ADU_BAS")
}

# acute_vials(), saved once so the drawing can be tweaked without the bucket
# listing, the epigenomics download and the full load_qc() each run. The
# vial table is small (one row per vial) and lives under staging/, which git
# ignores. It is rebuilt when it is missing, when the installed data package
# version differs from the one that wrote it, or when FIG1BC_REFRESH=1.
# Counting happens after the cache, so edits to fig1bc_counts() apply at once.
VIALS_CACHE <- file.path(landscape_root(), "staging", "derived", "fig1bc_vials.rds")

cached_acute_vials <- function(path = VIALS_CACHE,
                               refresh = Sys.getenv("FIG1BC_REFRESH") %in% c("1", "true", "TRUE")) {
  data_version <- as.character(utils::packageVersion("MotrpacHumanPreSuspensionData"))
  if (!refresh && file.exists(path)) {
    cached <- readRDS(path)
    if (identical(cached$data_version, data_version)) {
      message(sprintf("FIG1BC: using cached vials from %s (written %s; set FIG1BC_REFRESH=1 to reload)",
                      path, format(cached$written, "%Y-%m-%d %H:%M")))
      return(cached$vials)
    }
    message(sprintf("FIG1BC: cached vials were written with data package %s, installed is %s; reloading",
                    cached$data_version, data_version))
  }
  vials <- acute_vials()
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(vials = vials, data_version = data_version, written = Sys.time()), path)
  message(sprintf("FIG1BC: saved vials to %s", path))
  vials
}

#' Participants measured per group x timepoint x tissue x ome.
#'
#' The same roll-up FIG1C plots (one row per participant x tissue x ome x
#' timepoint, the two proteomics platforms folded together), counted here
#' rather than by geom_bar. Timepoints stay as codes so the header can use
#' panel B's wording.
fig1bc_counts <- function(vials) {
  per_participant <- vials %>%
    mutate(ome = case_when(
      str_detect(.data$assay, "metab") ~ "Metabolomics",
      str_detect(.data$assay, "prot-pr") ~ "Proteomics",
      str_detect(.data$assay, "prot-ol") ~ "Proteomics",
      str_detect(.data$assay, "prot-ph") ~ "Phosphoproteomics",
      str_detect(.data$assay, "rna") ~ "Transcriptomics",
      str_detect(.data$assay, "methyl") ~ "Methylation",
      str_detect(.data$assay, "atac") ~ "Chromatin Accessibility (ATAC)",
      .default = .data$assay
    )) %>%
    select("pid", "tissue", "Timepoint", "randomGroupCode", "ome") %>%
    distinct() %>%
    mutate(
      ome = factor(.data$ome, levels = OME_LEVELS),
      tissue = factor(.data$tissue, levels = TISSUE_LEVELS),
      Group = factor(GROUP_LABELS[as.character(.data$randomGroupCode)],
                     levels = unname(GROUP_LABELS)),
      Timepoint = factor(as.character(.data$Timepoint),
                         levels = names(HEADER_LABELS))
    )

  # FIG1C would show these as an NA facet; this layout has no cell for them,
  # so say what is dropped rather than drop it silently.
  unplaced <- per_participant %>%
    filter(is.na(.data$ome) | is.na(.data$tissue) |
             is.na(.data$Group) | is.na(.data$Timepoint))
  if (nrow(unplaced) > 0) {
    warning(sprintf(
      "FIG1BC: %d participant x tissue x ome x timepoint rows have a group, timepoint, tissue or ome with no cell in the panel and are not drawn",
      nrow(unplaced)
    ), call. = FALSE)
  }

  per_participant %>%
    filter(!is.na(.data$ome), !is.na(.data$tissue),
           !is.na(.data$Group), !is.na(.data$Timepoint)) %>%
    count(.data$Group, .data$Timepoint, .data$tissue, .data$ome, name = "n")
}

# ---- icons -----------------------------------------------------------------

#' Read a transparent PNG and shrink it to about `max_px` on its long side.
#'
#' The PNGs are drawn at 12x; embedding them at that size would put up to 57
#' full-resolution copies in the PDF. A tissue icon is drawn about 5 mm tall,
#' so 200 px is still ~1000 dpi. Box-averaged on premultiplied alpha, so edges
#' do not pick up a dark halo from the transparent pixels' RGB.
#'
#' `recolor`, a colour, redraws the icon in shades of it: each pixel's
#' lightness is kept and mapped from a dark shade of the colour to a pale tint,
#' so the line work and shading survive but the hue is the group's.
load_icon <- function(path, max_px = 200, recolor = NULL) {
  img <- png::readPNG(path)
  if (length(dim(img)) == 2) img <- array(img, c(dim(img), 1))
  ch <- dim(img)[3]
  if (ch == 1) img <- array(c(img, img, img, array(1, dim(img)[1:2])), c(dim(img)[1:2], 4))
  if (ch == 2) img <- array(c(img[, , 1], img[, , 1], img[, , 1], img[, , 2]), c(dim(img)[1:2], 4))
  if (ch == 3) img <- array(c(img, array(1, dim(img)[1:2])), c(dim(img)[1:2], 4))

  f <- floor(max(dim(img)[1:2]) / max_px)
  if (f > 1) {
    h <- floor(dim(img)[1] / f) * f
    w <- floor(dim(img)[2] / f) * f
    img <- img[seq_len(h), seq_len(w), , drop = FALSE]
    for (k in 1:3) img[, , k] <- img[, , k] * img[, , 4]
    out <- array(0, c(h / f, w / f, 4))
    for (i in seq_len(f)) {
      for (j in seq_len(f)) {
        out <- out + img[seq(i, h, f), seq(j, w, f), , drop = FALSE]
      }
    }
    out <- out / f^2
    a <- out[, , 4]
    for (k in 1:3) out[, , k] <- ifelse(a > 0, out[, , k] / pmax(a, 1e-6), 0)
    img <- pmin(pmax(out, 0), 1)
  }
  if (!is.null(recolor)) {
    lum <- 0.299 * img[, , 1] + 0.587 * img[, , 2] + 0.114 * img[, , 3]
    opaque <- img[, , 4] > 0.1
    rng <- stats::quantile(lum[opaque], c(0.02, 0.98), names = FALSE)
    lum <- pmin(pmax((lum - rng[1]) / max(rng[2] - rng[1], 1e-6), 0), 1)
    # Dark lines to the group colour itself, so the figure stands out from
    # its band (a 45% tint) the way panel B's icons did.
    dark <- grDevices::col2rgb(shade(recolor, 0.55))[, 1] / 255
    light <- grDevices::col2rgb(tint(recolor, 0.1))[, 1] / 255
    for (k in 1:3) img[, , k] <- dark[k] + (light[k] - dark[k]) * lum
  }
  list(raster = grDevices::as.raster(img), aspect = dim(img)[2] / dim(img)[1])
}

#' Width and height of an image of `aspect` (w/h) fitted inside bw x bh.
fit_box <- function(aspect, bw, bh) {
  if (aspect >= bw / bh) c(w = bw, h = bw / aspect) else c(w = bh * aspect, h = bh)
}

#' An annotation_raster layer centred on (x, y), fitted inside bw x bh.
icon_layer <- function(icon, x, y, bw, bh) {
  s <- fit_box(icon$aspect, bw, bh)
  annotation_raster(icon$raster, interpolate = TRUE,
                    xmin = x - s[["w"]] / 2, xmax = x + s[["w"]] / 2,
                    ymin = y - s[["h"]] / 2, ymax = y + s[["h"]] / 2)
}

# ---- drawing ---------------------------------------------------------------

#' Lighten a colour toward white by `amount` (0 = unchanged, 1 = white).
tint <- function(col, amount) {
  m <- grDevices::col2rgb(col) / 255
  m <- m + (1 - m) * amount
  stats::setNames(grDevices::rgb(m[1, ], m[2, ], m[3, ]), names(col))
}

#' Darken a colour toward black by `amount` (0 = unchanged, 1 = black).
shade <- function(col, amount) {
  m <- grDevices::col2rgb(col) / 255 * (1 - amount)
  stats::setNames(grDevices::rgb(m[1, ], m[2, ], m[3, ]), names(col))
}

#' The merged panel, from counts as fig1bc_counts() returns them.
#'
#' All geometry is in millimetres on a canvas W wide and H tall. Positions are
#' worked out top-down as a depth `d` and plotted at y = H - d.
draw_fig1bc <- function(counts, asset_dir) {
  pt <- function(p) p / .pt                    # font size in pt -> geom size
  lw <- function(p) p * 96 / 72.27 / .pt        # line width in pt -> linewidth

  # Font sizes in pt, as printed (the canvas is drawn at print size).
  FS_HEADER <- 7; FS_TIMELINE <- 7; FS_DAY <- 6.5; FS_GROUP <- 8.5
  FS_TICK <- 6; FS_AXIS <- 7; FS_LEGEND <- 6.5

  # -- layout --------------------------------------------------------------
  # Drawn at print size (6 in wide), so every font size below is the size
  # it prints at. Change W and the manifest width together.
  W <- 152.4                                   # canvas width: 6 in
  LAB_W <- 20                                  # group label column
  PAD_R <- 1                                   # right margin inside the band
  GAP <- 1.6                                   # between timepoint columns
  n_tp <- length(HEADER_LABELS)
  CW <- (W - LAB_W - PAD_R - (n_tp - 1) * GAP) / n_tp
  col_x0 <- LAB_W + (seq_len(n_tp) - 1) * (CW + GAP)
  col_x1 <- col_x0 + CW
  col_mid <- (col_x0 + col_x1) / 2

  D_DAY <- 1.5                                 # Day 1 / Day 2 line
  D_BAR0 <- 3.0; D_BAR1 <- 7.2                 # timeline bar
  D_HDR0 <- 10.5                               # header box top
  D_ROW0 <- 16.4                               # first group band; as in panel B
  D_HDR1 <- D_ROW0                             # the header box sits on it
  ROW_H <- 12; ROW_GAP <- 1.0                  # band height, gap between bands
  CELL_PAD <- 0.5                              # icons and bars clear the band edge
  ICON_FRAC <- 0.2                             # icon zone: left 20% of a cell
  BAR_PAD_R <- 1.0                             # bar zone right padding

  groups <- names(GROUP_COLS)
  band_fill <- tint(GROUP_COLS, BAND_TINT)
  cell_fill <- tint(GROUP_COLS, CELL_TINT)
  row_d0 <- D_ROW0 + (seq_along(groups) - 1) * (ROW_H + ROW_GAP)
  names(row_d0) <- groups
  D_ROWS_END <- max(row_d0) + ROW_H
  D_TICK_LAB <- D_ROWS_END + 2.5               # tick labels and the axis title
  H <- D_ROWS_END + 4.2
  Y <- function(d) H - d

  slot_h <- (ROW_H - 2 * CELL_PAD) / length(TISSUE_LEVELS) # one tissue in a cell
  bar_slot <- (slot_h - 0.3) / length(OME_LEVELS)         # one ome in a tissue
  bar_th <- bar_slot * 0.85

  # Axis: three ticks, 0 / step / 2*step, with 2*step covering the largest count.
  max_n <- max(counts$n, 1)
  step <- ceiling(max_n / 2 / 5) * 5
  axis_max <- 2 * step
  bar_x0 <- col_x0 + ICON_FRAC * CW
  bar_w <- col_x1 - BAR_PAD_R - bar_x0

  # -- geometry tables -----------------------------------------------------
  cells <- expand.grid(Group = groups, Timepoint = names(HEADER_LABELS),
                       stringsAsFactors = FALSE) %>%
    mutate(col = match(.data$Timepoint, names(HEADER_LABELS)),
           x0 = col_x0[.data$col], x1 = col_x1[.data$col],
           # A cell is where its timepoint's column crosses the band, edge
           # to edge, as in panel B; c0 is where its contents start.
           d0 = row_d0[.data$Group],
           d1 = row_d0[.data$Group] + ROW_H,
           c0 = .data$d0 + CELL_PAD,
           fill = cell_fill[.data$Group])

  bars <- counts %>%
    mutate(Group = as.character(.data$Group),
           Timepoint = as.character(.data$Timepoint)) %>%
    inner_join(cells, by = c("Group", "Timepoint")) %>%
    mutate(k = as.integer(.data$tissue), j = as.integer(.data$ome),
           dc = .data$c0 + (.data$k - 1) * slot_h + 0.15 + (.data$j - 0.5) * bar_slot,
           xmin = bar_x0[.data$col],
           xmax = bar_x0[.data$col] + .data$n / axis_max * bar_w[.data$col],
           ymin = Y(.data$dc + bar_th / 2), ymax = Y(.data$dc - bar_th / 2))

  icons_at <- counts %>%
    distinct(.data$Group, .data$Timepoint, .data$tissue) %>%
    mutate(Group = as.character(.data$Group),
           Timepoint = as.character(.data$Timepoint)) %>%
    inner_join(cells, by = c("Group", "Timepoint")) %>%
    mutate(k = as.integer(.data$tissue),
           x = .data$x0 + ICON_FRAC * CW / 2,
           y = Y(.data$c0 + (.data$k - 0.5) * slot_h))

  # -- timeline ------------------------------------------------------------
  # Segment widths as fractions of the bar, measured off panel B.
  seg <- data.frame(
    label = c("30 Min Rest", "40 Min Exercise", "4 Hours Rest", "", "30 Min"),
    frac = c(0.146, 0.284, 0.446, 0.033, 0.091),
    fill = c("white", EXERCISE_GREEN, "white", BREAK_FILL, "white")
  )
  seg$x1 <- cumsum(seg$frac) / sum(seg$frac) * W
  seg$x0 <- c(0, head(seg$x1, -1))
  ex0 <- seg$x0[2]; ex1 <- seg$x1[2]
  rest0 <- seg$x0[3]; rest_w <- seg$x1[3] - seg$x0[3]
  brk <- seg[4, ]
  day2 <- seg[5, ]
  post_min <- function(m) rest0 + m / 240 * rest_w   # minutes after exercise

  # Connectors drawn as panel B drew them: a short drop from the bar, a
  # straight angled run, and a short drop into the header box. `drop` is the
  # first drop's length. Post 10 drops further than Post 15-45, which starts
  # to its right, so the two long runs stay parallel instead of crossing.
  DROP_IN <- 0.9                                     # last drop, into the box
  conn <- list(
    list(from = ex0,              to = col_mid[1], drop = 0.8),
    list(from = (ex0 + ex1) / 2,  to = col_mid[2], drop = 0.8),
    list(from = ex1,              to = col_mid[3], drop = 0.8),
    list(from = post_min(10),     to = col_mid[4], drop = 1.6),
    list(from = post_min(30),     to = col_mid[5], drop = 0.6),
    list(from = post_min(230),    to = col_mid[6], drop = 0.8),
    list(from = day2$x1,          to = col_mid[7], drop = 0.8)
  )
  conn_paths <- bind_rows(lapply(seq_along(conn), function(i) {
    cc <- conn[[i]]
    data.frame(id = i,
               x = c(cc$from, cc$from, cc$to, cc$to),
               d = c(D_BAR1, D_BAR1 + cc$drop, D_HDR0 - DROP_IN, D_HDR0))
  }))

  day1_mid <- brk$x0 / 2
  day_gap <- 5.5                                     # half-gap around "Day 1"
  # Dotted line on either side of "Day 1" only; panel B has none before "Day 2".
  day_lines <- data.frame(
    x = c(0, day1_mid + day_gap),
    xend = c(day1_mid - day_gap, brk$x0 - 1)
  )

  # -- group labels --------------------------------------------------------
  group_icons <- lapply(groups, function(g)
    load_icon(file.path(asset_dir, "biorender", paste0("group_", g, ".png")),
              recolor = GROUP_COLS[[g]]))
  names(group_icons) <- groups
  tissue_icons <- lapply(TISSUE_LEVELS, function(t)
    load_icon(file.path(asset_dir, "icons", paste0(t, ".png"))))
  names(tissue_icons) <- TISSUE_LEVELS

  icon_w <- ICON_FRAC * CW - 0.4
  icon_h <- slot_h - 0.3
  tissue_layers <- lapply(seq_len(nrow(icons_at)), function(i) {
    icon_layer(tissue_icons[[as.character(icons_at$tissue[i])]],
               icons_at$x[i], icons_at$y[i], icon_w, icon_h)
  })
  group_layers <- lapply(groups, function(g) {
    icon_layer(group_icons[[g]], LAB_W / 2, Y(row_d0[[g]] + ROW_H * 0.38),
               LAB_W - 4, ROW_H * 0.56)
  })

  # -- axis ----------------------------------------------------------------
  ticks <- expand.grid(col = seq_len(n_tp), t = 0:2) %>%
    mutate(x = bar_x0[.data$col] + .data$t / 2 * bar_w[.data$col],
           label = as.character(.data$t * step))
  grid_x <- ticks %>% filter(.data$t > 0)
  grid_lines <- cells %>%
    inner_join(grid_x, by = "col", relationship = "many-to-many")

  # -- assemble ------------------------------------------------------------
  p <- ggplot() +
    # group bands, then the cells where the timepoint columns cross them
    annotate("rect", xmin = 0, xmax = W,
             ymin = Y(row_d0 + ROW_H), ymax = Y(row_d0),
             fill = band_fill[groups], colour = NA) +
    annotate("rect", xmin = cells$x0, xmax = cells$x1,
             ymin = Y(cells$d1), ymax = Y(cells$d0),
             fill = cells$fill, colour = NA) +
    # light gridlines at the inner ticks, and the zero line
    annotate("segment", x = grid_lines$x, xend = grid_lines$x,
             y = Y(grid_lines$d1 - CELL_PAD), yend = Y(grid_lines$c0),
             colour = "grey82", linewidth = lw(0.3)) +
    annotate("segment", x = bar_x0[cells$col], xend = bar_x0[cells$col],
             y = Y(cells$d1 - CELL_PAD), yend = Y(cells$c0),
             colour = "grey55", linewidth = lw(0.4)) +
    # bars
    geom_rect(data = bars,
              aes(xmin = .data$xmin, xmax = .data$xmax,
                  ymin = .data$ymin, ymax = .data$ymax, fill = .data$ome)) +
    tissue_layers +
    group_layers +
    annotate("text", x = LAB_W / 2, y = Y(row_d0 + ROW_H * 0.82),
             label = groups, fontface = "bold", size = pt(FS_GROUP),
             colour = shade(GROUP_COLS[groups], 0.45)) +
    # band outlines over the cell fills, so the edges stay unbroken
    annotate("rect", xmin = 0, xmax = W,
             ymin = Y(row_d0 + ROW_H), ymax = Y(row_d0),
             fill = NA, colour = OUTLINE, linewidth = lw(0.6)) +
    # timeline: Day line, bar, break, connectors, header boxes
    annotate("segment", x = day_lines$x, xend = day_lines$xend,
             y = Y(D_DAY), yend = Y(D_DAY),
             colour = "grey60", linetype = "dotted", linewidth = lw(0.6)) +
    annotate("text", x = c(day1_mid, (day2$x0 + day2$x1) / 2), y = Y(D_DAY),
             label = c("Day 1", "Day 2"), size = pt(FS_DAY), colour = "grey45") +
    annotate("rect", xmin = seg$x0, xmax = seg$x1,
             ymin = Y(D_BAR1), ymax = Y(D_BAR0),
             fill = seg$fill, colour = OUTLINE, linewidth = lw(0.6)) +
    annotate("segment",
             x = brk$x0 + brk$frac * W * c(0.25, 0.55),
             xend = brk$x0 + brk$frac * W * c(0.45, 0.75),
             y = Y(D_BAR1 + 0.6), yend = Y(D_BAR0 - 0.6),
             colour = "white", linewidth = lw(0.9)) +
    annotate("text", x = (seg$x0 + seg$x1)[seg$label != ""] / 2,
             y = Y((D_BAR0 + D_BAR1) / 2), label = seg$label[seg$label != ""],
             size = pt(FS_TIMELINE), colour = "black") +
    geom_path(data = conn_paths, aes(x = .data$x, y = Y(.data$d), group = .data$id),
              colour = OUTLINE, linewidth = lw(0.5), linejoin = "mitre") +
    # Each timepoint is one tall rectangle from its header box down through
    # all three bands, lassoing that timepoint's cells, as in panel B. The
    # header box is its top, closed off by the first band's top edge.
    annotate("rect", xmin = col_x0, xmax = col_x1,
             ymin = Y(D_HDR1), ymax = Y(D_HDR0),
             fill = "white", colour = NA) +
    annotate("rect", xmin = col_x0, xmax = col_x1,
             ymin = Y(D_ROWS_END), ymax = Y(D_HDR0),
             fill = NA, colour = OUTLINE, linewidth = lw(0.6)) +
    annotate("text", x = col_mid, y = Y((D_HDR0 + D_HDR1) / 2),
             label = unname(HEADER_LABELS), size = pt(FS_HEADER), lineheight = 0.88) +
    # x axis under the bottom row only
    annotate("segment", x = ticks$x, xend = ticks$x,
             y = Y(D_ROWS_END), yend = Y(D_ROWS_END + 0.8),
             colour = OUTLINE, linewidth = lw(0.4)) +
    annotate("text", x = ticks$x, y = Y(D_TICK_LAB), label = ticks$label,
             size = pt(FS_TICK), colour = "grey20") +
    # axis title on the tick-label line, under the group labels, ending
    # just short of the first column's "0"
    annotate("text", x = bar_x0[1] - 2.2, y = Y(D_TICK_LAB), hjust = 1,
             label = "Number of Samples", size = pt(FS_AXIS)) +
    scale_fill_manual(values = MotrpacHumanPreSuspensionAnalysis::HUMAN_OME_COLORS[OME_LEVELS],
                      limits = OME_LEVELS, drop = FALSE, name = NULL) +
    guides(fill = guide_legend(nrow = 1)) +
    coord_fixed(ratio = 1, xlim = c(0, W), ylim = c(0, H),
                expand = FALSE, clip = "off") +
    theme_void(base_family = "sans") +
    theme(
      legend.position = "bottom",
      legend.text = element_text(size = FS_LEGEND),
      legend.key.size = unit(2.4, "mm"),
      legend.key.spacing.x = unit(2.2, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(1, "mm"),
      plot.margin = margin(1, 1, 1, 1, "mm")
    )
  p
}

# ---- FIG1BC ----------------------------------------------------------------

fig1bc <- function() {
  panel_init("FIG1BC")
  counts <- fig1bc_counts(cached_acute_vials())
  asset_dir <- file.path(landscape_root(), figure_folder("figure_1"), "assets")
  export_panel(draw_fig1bc(counts, asset_dir), "FIG1BC")
}

run_panels(list(FIG1BC = fig1bc))

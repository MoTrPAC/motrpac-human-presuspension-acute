# Figure 1 B+C merge — handoff plan

Goal: replace Figure 1 panels B (BioRender sampling timeline) and C (ggplot sample counts)
with a single R-built panel that keeps panel B's look and puts each group × timepoint's
sample counts inside the matching panel-B cell. Target: roughly half the combined height of
the current B + C. Must be built in R from `FIG1.R` (the BioRender license has lapsed, so
nothing should need BioRender again).

Visual target: `assets/reference/merged_BC_mockup_horizontal.png` (counts in that mockup are
eyeballed placeholders, not real data).

## Layout spec

- **Top:** panel B timeline exactly as now — dotted "Day 1 / Day 2" line, bar segments
  (30 Min Rest | 40 Min Exercise [green] | 4 Hours Rest | // break | 30 Min), elbow connectors
  down to 7 header boxes (Pre-Ex, During 20 Min, During 40 Min, Post 10 Min, Post 15-45 Min,
  Post 3.5/4 Hrs, Post 24 Hrs).
- **Body:** 3 colored row bands (RE teal, EE orange, CON lavender), group icon + label at left,
  7 cells per row aligned under the header boxes (= `facet_grid(Group ~ Timepoint)`).
- **Inside each cell:**
  - left 20%: tissue icons stacked top→bottom in the order blood, adipose, muscle, drawn **only
    for tissues actually measured** in that group × timepoint (data-driven, not hand-placed);
  - right 80%: horizontal bars, one cluster per tissue row, one bar per ome (6 omes, colors
    `HUMAN_OME_COLORS[OME_LEVELS]`), length = number of samples.
- Shared x axis (0 / 35 / 70) under the bottom row only, axis title "Number of Samples";
  ome legend in one row at the bottom.
- RE × During 20/40 Min stay as empty cells.

## Assets (all in `assets/`)

| file | what | notes |
|---|---|---|
| `icons/{blood,adipose,muscle}.{svg,png,pdf}` | tissue icons, original (not BioRender) | transparent bg; colored from the package's tissue palette: blood `#d7191c`, muscle `#abd9e9`, adipose `#ffffbf`. PNG is 12× scale. |
| `biorender/group_{RE,EE,CON}.png` | group icons cut from panel B | transparent bg, 1200 dpi render of ~300 ppi source art; labels (RE/EE/CON) are NOT in the image — draw them in R. BioRender art: keep the "Created in BioRender" credit. |
| `biorender/panelB_frame_no_tissue_icons.{pdf,svg,_600dpi.png}` | original panel B with tissue icons removed | option B below |
| `biorender/panelB_full.*`, `biorender/panelA.*` | original panels, vector crops of `Figure1_Overview.pdf` | reference / panel A reuse |
| `reference/*` | mockups and the matplotlib scripts that drew them | reference only, not part of the build |

## Recommended approach (A): rebuild the frame in R

The original panel-B cells are only ~38.6 × 31 pt (0.54 × 0.43 in) at full page width — too
small for 18 bars + icons. So instead of overlaying on the BioRender frame, rebuild the frame
in R (it is just rectangles, text and elbow lines) with taller rows, reusing only the three
group icons.

Suggested structure:

1. `body`: ggplot of the counts (sketch below), `facet_grid(Group ~ Timepoint)`, strips off,
   per-group panel tint via `geom_rect(..., fill = group colour, inherit.aes = FALSE)` or
   `ggh4x::facet_grid2(strip/background per row)`.
2. `header`: a ggplot on a 0–1 canvas with `geom_rect` / `geom_text` / `geom_segment` for the
   timeline bar, connectors and 7 header boxes. Box x-centers must equal the facet column
   centers — easiest if both plots share the same left gutter and panel widths (patchwork
   `plot_layout(widths=...)` or build both from one coordinate system).
3. `labels`: left column with the group colour bands, icon (`ggpath::geom_from_path()` or
   `cowplot::draw_image()`) and RE/EE/CON text.
4. Assemble with patchwork (`header / (labels | body)`), export via `export_panel()`.

Colors to reuse from panel B (sampled from the PDF render): RE band `#93D1BE`, EE band
`#EDB488`, CON band `#BEBBDB`, exercise segment green `#92C47C`, cell/box outlines dark grey
(~`#555555`).

## Alternative (B): overlay on the extracted frame

Use `biorender/panelB_frame_no_tissue_icons_600dpi.png` as background
(`cowplot::ggdraw() + draw_image()`) and `draw_plot(body, x, y, w, h)` on top. Only viable if
the tiny cells are acceptable. Cell geometry in the frame (PDF points; frame crop is
x 0–467.7, y 178–334, origin top-left):

- column cell x-ranges (width 38.6): Pre-Ex 85.2, D20 ≈135.3, D40 ≈186.9, P10 ≈238.5,
  P15-45 289.0, P3.5/4 339.6, P24 390.3 (left edges)
- row cell y-ranges: RE 221.9–253.2, EE 258.7–290.0, CON 297.0–328.2
- convert to npc: x/467.7, y_npc = (334 − y)/156

## Body sketch (untested — no data access when drafted)

```r
library(ggpath)

ICON_DIR <- file.path(here, "assets", "icons")
XMAX <- 75; ICON_X <- -XMAX * 0.25   # icon zone = left 20% of each cell
BAR_H <- 0.135

bars <- sample_counts %>%                       # as built in fig1c()
  count(Group, Timepoint, tissue, ome) %>%
  mutate(y = as.integer(tissue) + (as.integer(ome) - 3.5) * BAR_H)

icons <- sample_counts %>%
  distinct(Group, Timepoint, tissue) %>%
  mutate(y = as.integer(tissue), x = ICON_X / 2,
         path = file.path(ICON_DIR, paste0(tissue, ".png")))

body <- ggplot() +
  geom_col(data = bars, aes(x = n, y = y, fill = ome),
           orientation = "y", width = BAR_H * 0.9) +
  geom_from_path(data = icons, aes(x = x, y = y, path = path), width = 0.12) +
  geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey60") +
  facet_grid(Group ~ Timepoint) +
  scale_x_continuous(limits = c(ICON_X, XMAX), breaks = c(0, 35, 70), expand = c(0, 0)) +
  scale_y_reverse(limits = c(3.5, 0.5), expand = c(0, 0)) +
  scale_fill_manual(values = HUMAN_OME_COLORS[OME_LEVELS]) +
  labs(x = "Number of Samples", y = NULL, fill = "Ome") +
  theme_bw() +
  theme(strip.text = element_blank(), strip.background = element_blank(),
        axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "bottom")
```

Notes:
- `count()` drops empty combos; bars only exist where measured, which is what we want.
  Check `facet_grid` still shows RE × During cells (it crosses all factor levels).
- `tissue` levels are `blood, adipose, muscle` in `fig1c()` — keeps the top→bottom order.
- `TIMEPOINT_LABELS` in `FIG1.R` differ slightly from panel B's header text
  ("Post 15/30/45 Min" vs "Post 15-45 Min"); pick one and use it in both places.
- Pipeline bookkeeping: FIG1B is currently listed under `not_built` in
  `config/panel_map.json`; the merged panel becomes a built panel with these asset
  dependencies, and FIG1C is retired (ST1c / ST2b writers stay).

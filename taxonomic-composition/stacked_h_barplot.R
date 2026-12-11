# ————————————————————————————————————————————————————————————
# USER SETTINGS
# ————————————————————————————————————————————————————————————
metadata = read_csv("~/Microbiome-Visualization/dataset/metadata_cleaned.csv")
taxonomic_profile_c = read_csv("~/Microbiome-Visualization/dataset/metaphlan/taxonomic_profile_c.csv")
id_col <- "subject_id"  # id colname of metadata

plot_title      <- "Taxonomic Composition by Toxicity Above Zero"
group_cols <- c("toxicity_above_zero")   # col 1 = rows, col 2 (optional) = panels within a row

min_abundance   <- 5     # taxa below this in every sample of a group are collapsed
other_label     <- "Other"  # taxa below min_abundance are collapsed into this
legend_title    <- "Taxonomy Class"
drop_na_groups  <- TRUE    # TRUE removes samples with NA in any group column
na_label        <- "NA"     # label used for NA when drop_na_groups = FALSE
ncol_panels     <- NULL     # NULL = automatic layout
show_n_in_title <- FALSE    # TRUE appends (n = ...) to each panel title

output_file     <- "~/Microbiome-Visualization/taxonomic-composition/img/toxicity_above_zero.png"
output_dpi      <- 300

# ————————————————————————————————————————————————————————————
# PACKAGES & VALIDATION
# ————————————————————————————————————————————————————————————
suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(tibble)
    library(readr)
    library(ggplot2)
    library(ggh4x)
    library(scales)
    library(RColorBrewer)
})

stopifnot(
    exists("taxonomic_profile_c"),
    length(group_cols) >= 1,
    length(group_cols) <= 3
)

stopifnot(
    all(group_cols %in% colnames(metadata)),
    !anyDuplicated(metadata[[id_col]])
)

# ————————————————————————————————————————————————————————————
# PREPARE METADATA FOR GROUPING
# ————————————————————————————————————————————————————————————
meta <- as.data.frame(metadata)[, c(id_col, group_cols), drop = FALSE]

if (drop_na_groups) {   # if TRUE, clean row with NA in grouping col(s)
    meta <- meta[complete.cases(meta[, group_cols, drop = FALSE]), , drop = FALSE]
}

meta$panel_label <- do.call(    # panel label: "col1 = val1 | col2 = val2"
    paste,
    c(lapply(group_cols, function(g) paste0(g, "=", meta[[g]])), sep = ", ")
)

# ————————————————————————————————————————————————————————————
# PREPARE TAXONOMY MATRIX
# ————————————————————————————————————————————————————————————
tax_df    <- as.data.frame(taxonomic_profile_c)
tax_names <- as.character(tax_df[[1]])

stopifnot(
    !anyNA(tax_names),
    !anyDuplicated(tax_names)
)

taxa_mat <- as.matrix(tax_df[, -1, drop = FALSE])
mode(taxa_mat) <- "numeric"  # ensure numeric even if read as character
rownames(taxa_mat) <- tax_names
common <- intersect(colnames(taxa_mat), meta[[id_col]])
meta     <- meta[match(common, meta[[id_col]]), , drop = FALSE]
taxa_mat <- taxa_mat[, common, drop = FALSE]

# ————————————————————————————————————————————————————————————
# ARRANGE PANELS IN DESCENCING ORDER BY GROUP SIZE
# ————————————————————————————————————————————————————————————
gs <- as.data.frame(table(meta$panel_label), stringsAsFactors = FALSE)
names(gs) <- c("panel", "n")
gs <- gs[order(-gs$n, gs$panel), , drop = FALSE]
panel_levels <- gs$panel

# ————————————————————————————————————————————————————————————
# COLLAPSE RARE TAXA IN OTHER 
# ————————————————————————————————————————————————————————————
kept_by_group <- lapply(panel_levels, function(p) {
    ids <- meta[[id_col]][meta$panel_label == p]
    sub <- taxa_mat[, ids, drop = FALSE]
    rownames(sub)[apply(sub, 1, max) >= min_abundance]
})
names(kept_by_group) <- panel_levels

collapse_group <- function(p) {
    ids     <- meta[[id_col]][meta$panel_label == p]
    sub     <- taxa_mat[, ids, drop = FALSE]
    is_kept <- rownames(sub) %in% kept_by_group[[p]]
    out <- rbind(sub[is_kept, , drop = FALSE],
                 colSums(sub[!is_kept, , drop = FALSE]))
    rownames(out)[nrow(out)] <- other_label
    sweep(out, 2, colSums(out), "/")   # renormalize so each sample sums to 1
}

collapsed <- lapply(panel_levels, collapse_group)
names(collapsed) <- panel_levels

# Shared legend: every taxon kept in at least one group, ordered by overall mean
all_kept    <- unique(unlist(kept_by_group))
taxa_order  <- names(sort(rowMeans(taxa_mat[all_kept, , drop = FALSE]), decreasing = TRUE))
fill_levels <- c(taxa_order, other_label)

# ————————————————————————————————————————————————————————————
# ARRANGE SAMPLES WITHIN PANEL BY COMPOSITIONAL SIMILARITY (BRAY-CURTIS)
# ————————————————————————————————————————————————————————————
order_samples <- function(p) {
    ids <- meta[[id_col]][meta$panel_label == p]
    if (length(ids) < 2) return(ids)
    d  <- dist(t(taxa_mat[, ids, drop = FALSE]), method = "manhattan") / 2
    hc <- hclust(d, method = "average")
    ids[hc$order]
}
sample_order_by_panel <- setNames(lapply(panel_levels, order_samples), panel_levels)

pos_lookup <- bind_rows(lapply(panel_levels, function(p) {
    ids <- sample_order_by_panel[[p]]
    n   <- length(ids)
    tibble(panel = p, sample = ids, pos = n - seq_len(n) + 1)
}))

# ————————————————————————————————————————————————————————————
# 6. LAYOUT GEOMETRY
#    Everything is drawn in layout units. One unit = unit_in inches,
#    so bar thickness and fonts keep the same physical size.
unit_in    <- 0.1    # inches per layout unit (controls physical bar thickness)
bar_frac   <- 0.9    # bar thickness as a fraction of one sample slot (fixed)
panel_w      <- 40     # bar area width: 0 = 0%, 100 = 100%
label_w      <- 7      # space left of each panel for sample names and its y-axis title
left_title_w <- 1      # small margin on the far left of the figure
gap_w        <- 2      # horizontal gap between columns
axis_h       <- 4.5    # space below each panel for tick labels and its x-axis title
right_pad    <- 3      # room on the right so the last "100%" label is not clipped
gap_h      <- 4      # vertical gap between panels in the same column
title_h    <- 2.5    # space above each panel for its title
tick_len   <- 0.6    # tick length
legend_pad <- 1      # extra inches for the legend
top_title_h <- 0   # layout units reserved above the figure

n_panels <- length(panel_levels)

# Each panel's value for the first grouping column (decides the figure column)
panel_first <- as.character(
    meta[[group_cols[1]]][match(panel_levels, meta$panel_label)]
)

# Figure columns: one per level of the first grouping column,
# ordered by total number of samples (largest first)
col_totals <- tapply(gs$n, panel_first, sum)
col_levels <- names(sort(col_totals, decreasing = TRUE))

col_of <- match(panel_first, col_levels)                  # figure column of each panel
row_of <- ave(seq_len(n_panels), col_of, FUN = seq_along) # position within its column
n_cols <- length(col_levels)

# Height of each panel block: title + bars + x-axis
block_h <- title_h + as.numeric(gs$n) + axis_h

# Each column's stacked height, the tallest column sets the figure height
stack_h <- as.numeric(tapply(block_h + gap_h, col_of, sum)) - gap_h
panels_h <- max(stack_h)            # height of the panel area
total_h  <- panels_h + top_title_h  # full figure height, including the title area
total_w <- n_cols * (label_w + panel_w) + (n_cols - 1) * gap_w + left_title_w + right_pad

# Panel title text
panel_title_map <- setNames(panel_levels, panel_levels)
if (show_n_in_title) {
    panel_title_map <- setNames(paste0(gs$panel, " (n = ", gs$n, ")"), gs$panel)
}

# Stack panels inside each column in grid-row order (top to bottom)
layout <- tibble(
    panel   = panel_levels,
    title   = unname(panel_title_map[panel_levels]),
    n       = as.numeric(gs$n),
    row     = row_of,
    col     = col_of,
    block_h = block_h
) |>
    arrange(col, row) |>
    group_by(col) |>
    mutate(offset    = lag(cumsum(block_h + gap_h), default = 0),
           block_top = panels_h - offset,    # top of the title strip
           top       = block_top - title_h,  # top of the bar area
           base      = top - n) |>           # bottom of the bar area
    ungroup() |>
    mutate(x0 = (col - 1) * (label_w + panel_w + gap_w) + label_w + left_title_w,
           x1 = x0 + panel_w)

# One row per sample: vertical centre, left edge of its panel
samples_layout <- bind_rows(lapply(panel_levels, function(p) {
    ids <- sample_order_by_panel[[p]]
    k   <- seq_along(ids)
    lay <- layout[layout$panel == p, ]
    tibble(panel  = p,
           sample = ids,
           yc     = lay$base + lay$n - k + 0.5,
           x0     = lay$x0,
           base   = lay$base)
}))

# ————————————————————————————————————————————————————————————
# 6b. BAR RECTANGLES (stacked manually, first legend class at 0%)
# ————————————————————————————————————————————————————————————
to_long <- function(m, p) {
    as.data.frame(m) |>
        rownames_to_column("taxon") |>
        pivot_longer(-taxon, names_to = "sample", values_to = "abundance") |>
        mutate(panel = p)
}

bars <- bind_rows(lapply(panel_levels, function(p) to_long(collapsed[[p]], p))) |>
    mutate(taxon = factor(taxon, levels = fill_levels)) |>
    arrange(panel, sample, taxon) |>
    group_by(panel, sample) |>
    mutate(xmax = cumsum(abundance) * panel_w,
           xmin = (cumsum(abundance) - abundance) * panel_w) |>
    ungroup() |>
    left_join(samples_layout, by = c("panel", "sample")) |>
    mutate(xmin = x0 + xmin,
           xmax = x0 + xmax,
           ymin = yc - bar_frac / 2,
           ymax = yc + bar_frac / 2)

# ————————————————————————————————————————————————————————————
# 6c. PANEL FRAMES, TITLES, AXES AND SAMPLE LABELS
# ————————————————————————————————————————————————————————————
frames <- layout |>
    transmute(xmin = x0, xmax = x1, ymin = base, ymax = top)

strips <- layout |>
    transmute(xmin = x0, xmax = x1, ymin = top, ymax = top + title_h,
              label = title,
              lx = (x0 + x1) / 2,
              ly = top + title_h / 2)

sample_labels <- samples_layout |>
    transmute(sample, lx = x0 - 0.8, ly = yc)

# Per-panel y-axis title ("Sample"), just left of the sample names
ylab_df <- layout |>
    transmute(x = x0 - 6.2, y = base + n / 2, label = "Sample")

# Per-panel x-axis title, centred under each panel's tick labels
xlab_df <- layout |>
    transmute(x = x0 + panel_w / 2, y = base - 3.2, label = "Relative Abundance (%)")

pct <- c(0, 25, 50, 75, 100)
ticks <- bind_rows(lapply(seq_len(n_panels), function(i) {
    tibble(x    = layout$x0[i] + pct / 100 * panel_w,
           base = layout$base[i],
           lab  = pct)
})) |>
    mutate(yend = base - tick_len,
           label_y = base - tick_len - 1)

title_buffer <- 3     # layout units kept empty at each end of the title
max_title_pt <- 13     # upper limit (9 pt matches the earlier look)
safety       <- 0.85  # extra margin, because rendered text can be wider than measured

title_strings <- unname(panel_title_map[panel_levels])

# Measure on a fixed off-screen device so results don't depend on the display.
# par(ps = 12) makes cex = 1 correspond to 12 pt.
pdf(NULL)
par(ps = 12, cex = 1)
title_widths_in <- vapply(title_strings, function(s) {
    graphics::strwidth(s, units = "inches", cex = 1, font = 2)
}, numeric(1))
dev.off()

# Usable width inside a panel, after the buffers
avail_in <- (panel_w - 2 * title_buffer) * unit_in

# Size at which the longest title fits the usable width, with safety margin
title_pt   <- 12                          # fixed title size in points
title_size <- title_pt / ggplot2::.pt    # ggplot2 text size is in mm

# ————————————————————————————————————————————————————————————
# COLOR
# ————————————————————————————————————————————————————————————
custom_pal <- c(
    "#1F78B4",  # dark blue
    "#A6CEE3",  # light blue
    "#FF7F00",  # dark orange
    "#FDBF6F",  # light orange
    "#33A02C",  # dark green
    "#B2DF8A",  # light green
    "#E31A1C",  # dark red
    "#FB9A99",  # light red
    "#6A3D9A",  # dark purple
    "#CAB2D6",  # light purple
    "#8C510A",  # dark brown
    "#D8B365"   # light brown
)

n_taxa    <- length(taxa_order)
n_extra   <- max(0, n_taxa - length(custom_pal))
extra_pal <- if (n_extra > 0) {
    colorRampPalette(brewer.pal(8, "Set2"))(n_extra)
} else {
    character(0)
}
base_pal <- c(custom_pal, extra_pal)[seq_len(n_taxa)]

pal <- setNames(base_pal, taxa_order)
pal <- c(pal, setNames("grey80", other_label))

# ————————————————————————————————————————————————————————————
# PLOT
# ————————————————————————————————————————————————————————————
p <- ggplot() +
    geom_rect(data = strips,
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = "grey90", colour = "grey40", linewidth = 0.3) +
    geom_rect(data = bars,
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = taxon),
              colour = NA) +
    geom_rect(data = frames,
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = NA, colour = "grey40", linewidth = 0.3) +
    geom_segment(data = ticks,
                 aes(x = x, xend = x, y = base, yend = yend),
                 colour = "black", linewidth = 0.3) +
    geom_text(data = ticks,
              aes(x = x, y = label_y, label = lab),
              colour = "black", size = 8 / ggplot2::.pt) +
    geom_text(data = sample_labels,
              aes(x = lx, y = ly, label = sample),
              colour = "black", hjust = 1, size = 5 / ggplot2::.pt) +
    geom_text(data = strips,
              aes(x = lx, y = ly, label = label),
              colour = "black", fontface = "bold", size = title_size) +
    geom_text(data = ylab_df,
              aes(x = x, y = y, label = label),
              colour = "black", angle = 90, size = 10 / ggplot2::.pt) +
    geom_text(data = xlab_df,
              aes(x = x, y = y, label = label),
              colour = "black", size = 10 / ggplot2::.pt) +
    scale_fill_manual(values = pal, breaks = fill_levels,
                      drop = FALSE, name = legend_title) +
        labs(title = plot_title) +
    coord_fixed(ratio = 1, xlim = c(0, total_w), ylim = c(0, total_h), expand = FALSE) +
    theme_void(base_size = 11) +
    theme(
        legend.position = "right",
        legend.text     = element_text(colour = "black", size = 10),
        legend.title    = element_text(colour = "black", face = "bold", size = 12),
        legend.key.size = unit(0.6, "cm"),
        legend.box.margin = margin(l = 5, unit = "pt"),  # space between plot and legend
        plot.margin     = margin(t = 5, r = 10, b = 5, l = 10, unit = "pt"),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.title      = element_text(colour = "black", face = "bold",
                                       size = 18, hjust = 0.5,
                                       margin = margin(b = 15)),
        plot.title.position = "plot"   # centre over the full image, including the legend
    )

ggsave(
    filename  = output_file,
    plot      = p,
    width     = total_w * unit_in + legend_pad + 0.3,  # 0.3 in for plot margins
    height    = (total_h + 2) * unit_in,
    dpi       = output_dpi,
    bg        = "white",
    limitsize = FALSE
)

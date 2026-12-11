# ————————————————————————————————————————————————————————————
# USER SETTINGS
# ————————————————————————————————————————————————————————————
metadata = read_csv("~/Microbiome-Visualization/dataset/metadata_cleaned.csv")
taxonomic_profile_c = read_csv("~/Microbiome-Visualization/dataset/metaphlan/taxonomic_profile_c.csv")
id_col <- "subject_id"  # id colname of metadata

plot_title      <- "Taxonomic Composition by Toxicity Above Zero"
group_cols <- c("toxicity_above_zero")   # col 1 = rows, col 2 (optional) = panels within a row

min_abundance   <- 5        # taxa below this in every sample of a group are collapsed
other_label     <- "Other"  # taxa below min_abundance are collapsed into this
legend_title    <- "Taxonomy Class"
drop_na_groups  <- TRUE     # TRUE removes samples with NA in any group column
na_label        <- "NA"     # label used for NA when drop_na_groups = FALSE
show_n_in_title <- FALSE    # TRUE appends (n = ...) to each panel title

output_file     <- "~/Microbiome-Visualization/taxonomic-composition/img/toxicity_above_zero_2.png"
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

if (drop_na_groups) {
    meta <- meta[complete.cases(meta[, group_cols, drop = FALSE]), , drop = FALSE]
}

meta$panel_label <- do.call(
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
mode(taxa_mat) <- "numeric"
rownames(taxa_mat) <- tax_names
common   <- intersect(colnames(taxa_mat), meta[[id_col]])
meta     <- meta[match(common, meta[[id_col]]), , drop = FALSE]
taxa_mat <- taxa_mat[, common, drop = FALSE]

# ————————————————————————————————————————————————————————————
# ARRANGE PANELS IN DESCENDING ORDER BY GROUP SIZE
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
    sweep(out, 2, colSums(out), "/")
}

collapsed <- lapply(panel_levels, collapse_group)
names(collapsed) <- panel_levels

all_kept    <- unique(unlist(kept_by_group))
taxa_order  <- names(sort(rowMeans(taxa_mat[all_kept, , drop = FALSE]), decreasing = TRUE))
fill_levels <- c(taxa_order, other_label)

# ————————————————————————————————————————————————————————————
# ARRANGE SAMPLES WITHIN PANEL BY COMPOSITIONAL SIMILARITY
# ————————————————————————————————————————————————————————————
order_samples <- function(p) {
    ids <- meta[[id_col]][meta$panel_label == p]
    if (length(ids) < 2) return(ids)
    d  <- dist(t(taxa_mat[, ids, drop = FALSE]), method = "manhattan") / 2
    hc <- hclust(d, method = "average")
    ids[hc$order]
}
sample_order_by_panel <- setNames(lapply(panel_levels, order_samples), panel_levels)

# ————————————————————————————————————————————————————————————
# 6. LAYOUT GEOMETRY
#    One unit = unit_in inches. Bars are vertical: one slot per sample.
# ————————————————————————————————————————————————————————————
unit_in        <- 0.1    # inches per layout unit
bar_frac       <- 0.9    # bar width as a fraction of one sample slot
slot_w         <- 1      # width of one sample slot (layout units)
min_panel_w    <- 0     # minimum panel width so titles fit
panel_h        <- 40     # bar height for 0-100%
title_h        <- 2.5    # space above each panel for its title
axis_h         <- 8.5    # space below bars for rotated sample names and "Sample" title
label_w        <- 7      # space left of each panel for tick labels and y-axis title
gap_w          <- 4      # horizontal gap between panels in a row
gap_h          <- 5      # vertical gap between rows
left_pad       <- 2      # margin on the far left
right_pad      <- 3      # margin on the far right
tick_len       <- 0.6    # tick length
title_pt       <- 12      # panel title font size (points)
legend_pad     <- 3      # extra inches for the legend (reduce if too much white space)
title_space_in <- 0.8    # inches above the panels for the plot title

n_panels <- length(panel_levels)

# First grouping column decides the row of each panel
panel_first <- as.character(
    meta[[group_cols[1]]][match(panel_levels, meta$panel_label)]
)
row_totals <- tapply(gs$n, panel_first, sum)
row_levels <- names(sort(row_totals, decreasing = TRUE))
row_of     <- match(panel_first, row_levels)
n_rows     <- length(row_levels)

row_h    <- title_h + panel_h + axis_h
total_h  <- n_rows * row_h + (n_rows - 1) * gap_h

panel_title_map <- setNames(panel_levels, panel_levels)
if (show_n_in_title) {
    panel_title_map <- setNames(paste0(gs$panel, " (n = ", gs$n, ")"), gs$panel)
}

# Panel positions: rows top to bottom, panels left to right within a row
layout <- tibble(
    panel = panel_levels,
    title = unname(panel_title_map[panel_levels]),
    n     = as.numeric(gs$n),
    row   = row_of
) |>
    mutate(width = pmax(n * slot_w, min_panel_w),
           base  = (n_rows - row) * (row_h + gap_h) + axis_h,  # bottom of bar area
           top   = base + panel_h) |>                           # top of bar area
    arrange(row) |>
    group_by(row) |>
    mutate(x0 = left_pad + lag(cumsum(label_w + width + gap_w), default = 0) + label_w) |>
    ungroup()

total_w <- max(layout$x0 + layout$width) + right_pad

# One row per sample: horizontal centre, panel edge and base
samples_layout <- bind_rows(lapply(panel_levels, function(p) {
    ids    <- sample_order_by_panel[[p]]
    lay    <- layout[layout$panel == p, ]
    offset <- (lay$width - lay$n * slot_w) / 2   # centre bars inside wider panels
    tibble(panel  = p,
           sample = ids,
           xc     = lay$x0 + offset + (seq_along(ids) - 0.5) * slot_w,
           base   = lay$base)
}))

# ————————————————————————————————————————————————————————————
# 6b. BAR RECTANGLES (stacked upward, first legend class at the bottom)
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
    mutate(hi = cumsum(abundance),
           lo = cumsum(abundance) - abundance) |>
    ungroup() |>
    left_join(samples_layout, by = c("panel", "sample")) |>
    mutate(xmin = xc - bar_frac * slot_w / 2,
           xmax = xc + bar_frac * slot_w / 2,
           ymin = base + lo * panel_h,
           ymax = base + hi * panel_h)

# ————————————————————————————————————————————————————————————
# 6c. PANEL FRAMES, TITLES, AXES AND SAMPLE LABELS
# ————————————————————————————————————————————————————————————
frames <- layout |>
    transmute(xmin = x0, xmax = x0 + width, ymin = base, ymax = top)

strips <- layout |>
    transmute(xmin = x0, xmax = x0 + width, ymin = top, ymax = top + title_h,
              label = title,
              lx = x0 + width / 2,
              ly = top + title_h / 2)

# Y-axis: percentage ticks on the left of each panel
ticks <- layout |>
    select(x0, base) |>
    tidyr::crossing(pct = c(0, 25, 50, 75, 100)) |>
    mutate(y = base + pct / 100 * panel_h)

# Y-axis title, one per panel
ylab_df <- layout |>
    transmute(x = x0 - 6.5, y = base + panel_h / 2, label = "Relative Abundance (%)")

# Sample names, rotated, under each bar
sample_labels <- samples_layout |>
    transmute(sample, x = xc, y = base - 0.8)

# X-axis title, one per panel
xlab_df <- layout |>
    transmute(x = x0 + width / 2, y = base - 6.5, label = "Sample")

title_size <- title_pt / ggplot2::.pt

# ————————————————————————————————————————————————————————————
# COLOR
# ————————————————————————————————————————————————————————————
custom_pal <- c(
    "#1F78B4", "#A6CEE3", "#FF7F00", "#FDBF6F",
    "#33A02C", "#B2DF8A", "#E31A1C", "#FB9A99",
    "#6A3D9A", "#CAB2D6", "#8C510A", "#D8B365"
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
                 aes(x = x0 - tick_len, xend = x0, y = y, yend = y),
                 colour = "black", linewidth = 0.3) +
    geom_text(data = ticks,
              aes(x = x0 - 1.2, y = y, label = pct),
              colour = "black", hjust = 1, size = 8 / ggplot2::.pt) +
    geom_text(data = sample_labels,
              aes(x = x, y = y, label = sample),
              colour = "black", angle = 60, hjust = 1, vjust = 0.5,
              size = 5 / ggplot2::.pt) +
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
        legend.position   = "right",
        legend.text       = element_text(colour = "black", size = 10),
        legend.title      = element_text(colour = "black", face = "bold", size = 12),
        legend.key.size   = unit(0.6, "cm"),
        legend.box.margin = margin(l = 5, unit = "pt"),
        plot.margin       = margin(t = 5, r = 10, b = 5, l = 10, unit = "pt"),
        plot.background   = element_rect(fill = "white", colour = NA),
        plot.title        = element_text(colour = "black", face = "bold",
                                         size = 18, hjust = 0.5,
                                         margin = margin(b = 15)),
        plot.title.position = "plot"
    )

ggsave(
    filename  = output_file,
    plot      = p,
    width     = total_w * unit_in + legend_pad + 0.3,
    height    = total_h * unit_in + title_space_in,
    dpi       = output_dpi,
    bg        = "white",
    limitsize = FALSE
)
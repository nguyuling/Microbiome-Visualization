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

# ————————————————————————————————————————————————————————————
# USER SETTINGS
# ————————————————————————————————————————————————————————————

# compulsory to provide
taxa_profile    <- as.data.frame(read_csv("~/Microbiome-Visualization/dataset/metaphlan/taxonomic_profile_c.csv", show_col_types = FALSE))
metadata        <- as.data.frame(read_csv("~/Microbiome-Visualization/dataset/metadata/metadata_cleaned.csv", show_col_types = FALSE))
taxa_col        <- as.character(taxa_profile[[1]])  # column name of taxa in taxonomic profile
sample_col      <- "subject_id"                 # column name of sample id in metadata
plot_title      <- "Taxonomic Composition by Toxicity Above Zero"
group_cols      <- c("toxicity_above_zero")     # col 1 decides panel rows, col 2 and 3 are optional
output_file     <- "~/Microbiome-Visualization/taxonomic-composition/img/toxicity_above_zero.png"

# customizable settings
drop_na         <- TRUE                         # TRUE removes samples with NA in grouping column, FALSE keeps all samples
ncol_panels     <- NULL                         # NULL = automatic layout
show_sample_size <- FALSE                       # TRUE appends (n = ...) to each panel title
panel_title_override <- character(0)            # c("toxicity_above_zero=NA" = "Toxicity unknown")
top_n           <- 10                           # showing top n taxa only, the rest taxa_by_panel as other
other_label     <- "Other"                      # label name for taxa below top_n
legend_title    <- "Taxonomy Class"
output_dpi      <- 300

# ————————————————————————————————————————————————————————————
# DATA VALIDATION
# ————————————————————————————————————————————————————————————
stopifnot(
    exists("taxa_profile"),                     # taxonomic profile provided must exist
    !anyNA(taxa_col),                           # taxa column must have no NA
    !anyDuplicated(taxa_col),                   # no duplicated taxa
    exists("metadata"),                         # metadata provided must exist
    !anyNA(metadata[[sample_col]]),             # sample column must have no NA
    !anyDuplicated(metadata[[sample_col]]),     # no duplicated sample id
    length(group_cols) >= 1,                    # at least 1 grouping columns
    length(group_cols) <= 3,                    # at most 3 grouping columns
    all(group_cols %in% colnames(metadata))     # grouping column(s) must be exist in metadata
)

# ————————————————————————————————————————————————————————————
# PREPARE TAXONOMY & METADATA
#   metadata (dataframe) : subject_id, group_col, panel_label
#   taxa_mat (matrix) : of taxonomy level name x samples
# ————————————————————————————————————————————————————————————

# prepare metadata for grouping
metadata <- metadata |> select(all_of(c(sample_col, group_cols)))   # keep only metadata's subject_id and group_cols
if (drop_na) {                                                      # if set to TRUE
    metadata <- metadata |> drop_na(all_of(group_cols))             # remove rows with NA value from metadata df
}

# prepare taxonomy matrix
taxa_mat <- as.matrix(taxa_profile[, -1, drop = FALSE])             # convert relative abundance value into matrix
mode(taxa_mat) <- "numeric"                                         # ensure relative abundances are numeric
rownames(taxa_mat) <- taxa_col                                      # assign taxa name to each row of relative abundances
key <- intersect(colnames(taxa_mat), metadata[[sample_col]])        # find sample ids present in both taxa and metadata
metadata <- metadata[match(key, metadata[[sample_col]]), , drop = FALSE]    # ensure sequence of sample id is same in both taxa and metadata
taxa_mat <- taxa_mat[, key, drop = FALSE]                           # drop taxa rows with unmatched samples id

# prepare the panel label of each sample
metadata$panel_label <- do.call(                                    # create column to store panel label of each sample, then call the paste function on the vector 
    paste,                                                          # function to concat strings
    c(lapply(group_cols, function(g) paste0(g, "=", metadata[[g]])), sep = ", ")    # the vector that function paste applied on
    # perform concat(s) of group_col_name=value as list(s), then return as a vector separated by comma
)

# ————————————————————————————————————————————————————————————
# ARRANGE PANELS, COLLAPSED TAXA, SAMPLES WITHIN PANEL
#   panel_sample_size (dataframe) : panel, sample size
#   panels (string) : panel name
#   legend_labels (string) : top_taxa, other_label
#   taxa_by_panel (list) : panels (string), taxa_mat (matrix)
#   sample_order_by_panel (list) : panels, list of samples id ordered by similarity 
# ————————————————————————————————————————————————————————————

# arrange panels in descending order by their sample size
panel_sample_size <- metadata |>
    dplyr::count(panel = panel_label, name = "sample_size") |>      # count the sample size of each panel
    dplyr::arrange(dplyr::desc(sample_size), panel)                 # arrange panel in descending order of their sample sizes
panels <- panel_sample_size$panel                                   # return a vector of panel name in descending sequence

# collapse rare taxa to other
top_taxa <- head(names(sort(rowSums(taxa_mat), decreasing = TRUE)), top_n)  # find the top n taxa based on their relative abundance across samples
legend_labels <- c(top_taxa, other_label)                           # return all displayable taxa labels
collapse_group <- function(p) {
    ids <- metadata[[sample_col]][metadata$panel_label == p]        # perform indexing for each panel
    taxa <- taxa_mat[, ids, drop = FALSE]                           # use the indexing to extract subsets from taxa mat for each panel 
    taxa_labels <- ifelse(rownames(taxa) %in% top_taxa, rownames(taxa), other_label)    # check if the taxa is in top n, return its taxa name, else name it other
    prop.table(rowsum(taxa, taxa_labels), 2)                        # sum up taxa with with other label, then ensure abundance value of each column sum to 1
}
taxa_by_panel <- setNames(lapply(panels, collapse_group), panels)   # run collapse_group() on each panel and merge their outputs to list

# arrange samples within panel by compositional similarity (bray-curtis)
order_samples <- function(p) {
    ids <- metadata[[sample_col]][metadata$panel_label == p]        # perform indexing for each panel
    if (length(ids) < 2) return(ids)                                # if there is only 1 sample in the panel, return the sample_id
    distance <- dist(t(taxa_mat[, ids, drop = FALSE]), method = "manhattan") / 2    # compute distance between samples within panel
    cluster <- hclust(distance, method = "average")                 # perform clustering on the samples within panel based on similarity
    ids[cluster$order]                                              # return the sample_id in order based on similarity
}
sample_order_by_panel <- setNames(lapply(panels, order_samples), panels)    # apply order_samples() on all panels

# ————————————————————————————————————————————————————————————
# LAYOUT GEOMETRY
#    Everything is drawn in layout units. One unit = unit_in inches,
# ————————————————————————————————————————————————————————————
unit_in         <- 0.1  # inches per layout unit (controls physical bar thickness)
bar_frac        <- 0.9  # bar thickness as a fraction of one sample slot (fixed)
panel_w         <- 40   # bar area width: 0 = 0%, 100 = 100%
label_w         <- 7    # space left of each panel for sample names and its y-axis title
left_title_w    <- 1    # small margin on the far left of the figure
gap_w           <- 2    # horizontal gap between columns
axis_h          <- 4.5  # space below each panel for tick labels and its x-axis title
right_pad       <- 3    # room on the right so the last "100%" label is not clipped
gap_h           <- 4    # vertical gap between panels in the same column
title_h         <- 2.5  # space above each panel for its title
tick_len        <- 0.6  # tick length
legend_pad      <- 1    # extra inches for the legend
top_title_h     <- 0    # layout units reserved above the figure

n_panels <- length(panels)

# Each panel's value for the first grouping column (decides the figure column)
panel_first <- as.character(
    metadata[[group_cols[1]]][match(panels, metadata$panel_label)]
)

# Figure columns: one per level of the first grouping column,
# ordered by total number of samples (largest first)
col_totals <- tapply(panel_sample_size$sample_size, panel_first, sum)
col_levels <- names(sort(col_totals, decreasing = TRUE))

col_of <- match(panel_first, col_levels)                  # figure column of each panel
row_of <- ave(seq_len(n_panels), col_of, FUN = seq_along) # position within its column
n_cols <- length(col_levels)

# Height of each panel block: title + bars + x-axis
block_h <- title_h + as.numeric(panel_sample_size$sample_size) + axis_h

# Each column's stacked height, the tallest column sets the figure height
stack_h <- as.numeric(tapply(block_h + gap_h, col_of, sum)) - gap_h
panels_h <- max(stack_h)            # height of the panel area
total_h  <- panels_h + top_title_h  # full figure height, including the title area
total_w <- n_cols * (label_w + panel_w) + (n_cols - 1) * gap_w + left_title_w + right_pad

# Panel title text
default_title <- panels
display_title <- default_title
if (show_sample_size) {
    display_title <- paste0(default_title, " (n = ", panel_sample_size$sample_size, ")")
}
ov <- unname(panel_title_override[default_title])  # NA where no override
display_title <- ifelse(is.na(ov), display_title, ov)
panel_title_map <- setNames(display_title, panels)

# Stack panels inside each column in grid-row order (top to bottom)
layout <- tibble(
    panel   = panels,
    title   = unname(panel_title_map[panels]),
    n       = as.numeric(panel_sample_size$sample_size),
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
samples_layout <- bind_rows(lapply(panels, function(p) {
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

bars <- bind_rows(lapply(panels, function(p) to_long(taxa_by_panel[[p]], p))) |>
    mutate(taxon = factor(taxon, levels = legend_labels)) |>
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

title_strings <- unname(panel_title_map[panels])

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
    scale_fill_manual(values = pal, breaks = legend_labels,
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

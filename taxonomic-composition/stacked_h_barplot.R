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
plot_title      <- "Taxonomic Composition by PPI and Steroids"
group_cols      <- c("PPI", "steroids")         # col 1 decides panel rows, col 2 and 3 are optional
output_file     <- "~/Microbiome-Visualization/taxonomic-composition/img/ppi_steroids.png"

# customizable settings
drop_na         <- TRUE                         # TRUE removes samples with NA in grouping column, FALSE keeps all samples
ncol_panels     <- NULL                         # NULL = automatic layout
show_sample_size <- FALSE                       # TRUE appends (n = ...) to each panel title
panel_title_override <- c(
    "PPI=TRUE, steroids=TRUE"   = "PPI + Steroids",
    "PPI=TRUE, steroids=FALSE"  = "PPI only",
    "PPI=FALSE, steroids=TRUE"  = "Steroids only",
    "PPI=FALSE, steroids=FALSE" = "Neither"
)
# character(0) OR 
# c(
#   "A=TRUE, B=TRUE" = "A & B",
#   "A=TRUE, B=FALSE" = "A only",
#   "A=FALSE, B=TRUE" = "B only",
#   "A=FALSE, B=FALSE" = "None"
# )
top_n           <- 10                           # showing top n taxa only, the rest taxa_by_panel as other
other_label     <- "Other"                      # label name for taxa below top_n
xtitle          <- "Relative Abundance (%)"     # x-axis title
ytitle          <- "Sample"                     # y-axis title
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
# ————————————————————————————————————————————————————————————

# arrange panels in descending order by their sample size
panel_sample_size <- metadata |>
    dplyr::count(panel = panel_label, name = "sample_size") |>      # count the sample size of each panel
    dplyr::arrange(dplyr::desc(sample_size), panel)                 # arrange panel in descending order of their sample sizes
panel_title <- panel_sample_size$panel                              # return a vector of panel name in descending sequence

# collapse rare taxa to other
top_taxa <- head(names(sort(rowSums(taxa_mat), decreasing = TRUE)), top_n)  # find the top n taxa based on their relative abundance across samples
legend_labels <- c(top_taxa, other_label)                           # return all displayable taxa labels
collapse_group <- function(p) {
    ids <- metadata[[sample_col]][metadata$panel_label == p]        # perform indexing for each panel
    taxa <- taxa_mat[, ids, drop = FALSE]                           # use the indexing to extract subsets from taxa mat for each panel 
    taxa_labels <- ifelse(rownames(taxa) %in% top_taxa, rownames(taxa), other_label)    # check if the taxa is in top n, return its taxa name, else name it other
    prop.table(rowsum(taxa, taxa_labels), 2)                        # sum up taxa with with other label, then ensure abundance value of each column sum to 1
}
taxa_by_panel <- setNames(lapply(panel_title, collapse_group), panel_title) # run collapse_group() on each panel and merge their outputs to list

# arrange samples within panel by compositional similarity (bray-curtis)
order_samples <- function(p) {
    ids <- metadata[[sample_col]][metadata$panel_label == p]        # perform indexing for each panel
    if (length(ids) < 2) return(ids)                                # if there is only 1 sample in the panel, return the sample_id
    distance <- dist(t(taxa_mat[, ids, drop = FALSE]), method = "manhattan") / 2    # compute distance between samples within panel
    cluster <- hclust(distance, method = "average")                 # perform clustering on the samples within panel based on similarity
    ids[cluster$order]                                              # return the sample_id in order based on similarity
}
sample_order_by_panel <- setNames(lapply(panel_title, order_samples), panel_title)  # apply order_samples() on all panels

# ————————————————————————————————————————————————————————————
# CALCULATION OF LAYOUT (MARGIN, PADDING, WIDTH, HEIGHT, LENGTH)
# ————————————————————————————————————————————————————————————
unit_in     <- 0.1  # inches per layout unit

# margin (m), padding (p), length (len), width (w)
plot_m      <- 3    # margin surround content, between columns, between panels
ytitle_m    <- 0.5  # left and right margin of the y-axis title
ylab_m      <- 0.5  # left and right margin of y-axis labels (samples)
xtick_m     <- 0.5  # top and bottom margin of x-axis labels
ptitle_p    <- 1    # top and bottom padding of panel title
tick_len    <- 0.6  # length of x-axis tick
bar_w       <- 60   # length of bar (%)

# calculate text length, height (in units), size
text_len <- function(s, pt, face = 1) {                             # function return the width of the longest label (in inches)
    pdf(NULL); on.exit(dev.off())
    max(vapply(s, function(x) grid::convertWidth(
                grid::grobWidth(grid::textGrob(x, gp = grid::gpar(fontsize = pt, fontface = face))), "in", valueOnly = TRUE),
        numeric(1)))}
ylab_w <- ceiling(text_len(unlist(sample_order_by_panel, use.names = FALSE), 5) / unit_in)   # return width of longest ylabel (in units)
xlab_extra <- ceiling(text_len("100", 8) / 2 / unit_in) + 1         # space for last x-axis label (in units)
pt2u <- function(pt) pt / 72 / unit_in                              # function to convert font size (pt) to layout units
ptitle_h <- pt2u(12)                                                # panel title text height
xtick_h <- pt2u(8)                                                  # x-axis tick label height
xtitle_h <- pt2u(10)                                                # x-axis title height
ytitle_w <- pt2u(10)                                                # y-axis title width (rotated)
ptitle_size <- 12 / ggplot2::.pt                                    # panel title font size

# arrangement of panel in panel columns, each panel contains samples with the same panel_label
n_panels <- length(panel_title)                                     # count number of panels
first_col_value <- as.character(metadata[[group_cols[1]]][match(panel_title, metadata$panel_label)])    # return value of the first grouping column for each panel
col_size <- tapply(panel_sample_size$sample_size, first_col_value, sum) # calculate samples size of each panel col
col_size_sorted <- names(sort(col_size, decreasing = TRUE))         # sort the panel cols by sample size in descending order
col_pos <- match(first_col_value, col_size_sorted)                  # return col position of each panel
row_pos <- ave(seq_len(n_panels), col_pos, FUN = seq_along)         # return row position of each panel
n_cols <- length(col_size_sorted)                                   # count the number of panel cols

# total height (h) and width (w) of a panel
y_axis <- ytitle_m + ytitle_w + ytitle_m + ylab_m + ylab_w + ylab_m # width of y-axis title and labels
panel_w <- y_axis + bar_w + xlab_extra                              # width of panel from left to right
strip_h <- ptitle_p + ptitle_h + ptitle_p                     # height of panel title header row
bars_h <- as.numeric(panel_sample_size$sample_size)                 # total height of all bars (depends on sample size)
panel_h <- strip_h + bars_h + tick_len + 2 * xtick_m + xtick_h + xtitle_h # height of a panel from top to bottom

# total height (h) and width (w) of panel columns
plot_w <- n_cols * panel_w + (n_cols - 1) * plot_m                  # total width of panel columns
plot_h <- max(tapply(panel_h + plot_m, col_pos, sum)) - plot_m      # total height of panel columns (highest col)

# panel title (default, optional sample size, optional override)
display_title <- panel_title                                        # set panel_title as default to display
if (show_sample_size) {                                             # if TRUE for show sample size
    display_title <- paste0(panel_title, " (n = ", panel_sample_size$sample_size, ")")  # display title is append with sample size
}
custom <- unname(panel_title_override[panel_title])                 # extract the user-customed panel title, if any
display_title <- ifelse(is.na(custom), display_title, custom)       # set customed panel title to display, if not set then use default
panel_title_map <- setNames(display_title, panel_title)             # mapping table between default and display panel title

# calculate legend width
legend_label_chars <- 22            # maximum character of legend label in a line
legend_wrap <- scales::label_wrap(legend_label_chars)   # wrap line if legend label > max for a line
legend_w <- max(text_len(unlist(strsplit(legend_wrap(legend_labels), "\n")), 10),   # calculate the width of the legend block
                   text_len("Taxonomy Class", 12, face = 2)) + 0.5

# colour palette for taxa segments
palette_lib <- c(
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
n_extra <- max(0, length(top_taxa) - length(palette_lib))    # count extra taxa
palette <- c(palette_lib, colorRampPalette(brewer.pal(8, "Set2"))(max(n_extra, 1)))[seq_along(top_taxa)]   # colour palette used
taxa_palette <- setNames(c(palette, "grey80"), c(top_taxa, other_label))    # mapping of taxa to colour palette

# ————————————————————————————————————————————————————————————
# COMPUTATION OF LAYOUT (PANEL, SAMPLES, BAR)
# ————————————————————————————————————————————————————————————

# compute layout of panels top to bottom within each column
panel_layout <- tibble(panel = panel_title,
                 title = unname(panel_title_map[panel_title]),
                 n = bars_h, row = row_pos, col = col_pos, panel_h = panel_h) |>
    arrange(col, row) |>
    group_by(col) |>
    mutate(offset = lag(cumsum(panel_h + plot_m), default = 0),     # calculate a panel height and its bottom margin
           panel_top = plot_h - offset,                             # top of a panel block
           bar_top = panel_top - strip_h,                           # top of a bar area
           base = bar_top - n) |>                                   # bottom of a bar area
    ungroup() |>
    mutate(col_x0 = (col - 1) * (panel_w + plot_m),                 # left edge of a panel column
           x0 = col_x0 + y_axis,                                    # left edge of a bar area
           x1 = x0 + bar_w)                                         # right edge of a bar area

# compute layout for each sample's bar
samples_layout <- bind_rows(lapply(panel_title, function(p) {       # apply function on each panel title, then stack the table
    ids <- sample_order_by_panel[[p]]                               # perform indexing on clustered samples
    lay <- panel_layout[panel_layout$panel == p, ]                  # set the assigned panel based on the panel name
    tibble(panel = p, sample = ids, yc = lay$base + lay$n - seq_along(ids) + 0.5, x0 = lay$x0)
}))

# compute layout of each each taxa within each sample bar 
to_long <- function(m, p) {                                         # function that convert the taxa by panel matrix to long table
    as.data.frame(m) |>
        rownames_to_column("taxon") |>
        pivot_longer(-taxon, names_to = "sample", values_to = "abundance") |>
        mutate(panel = p)
}
bars_layout <- bind_rows(lapply(panel_title,
        function(p) to_long(taxa_by_panel[[p]], p))) |>
    mutate(taxon = factor(taxon, levels = legend_labels)) |>
    arrange(panel, sample, taxon) |>
    group_by(panel, sample) |>
    mutate(xmax = cumsum(abundance) * bar_w, xmin = (cumsum(abundance) - abundance) * bar_w) |>
    ungroup() |>
    left_join(samples_layout, by = c("panel", "sample")) |>
    mutate(xmin = x0 + xmin, xmax = x0 + xmax, ymin = yc - 0.45, ymax = yc + 0.45)

# compute layout of each element of each panel
frames <- panel_layout |>                                           # frames for each panel
    transmute(xmin = x0, xmax = x1, ymin = base, ymax = bar_top)
strips <- panel_layout |>                                           # panel title strip for each panel
    transmute(xmin = x0, xmax = x1, ymin = bar_top, ymax = bar_top + strip_h,
              label = title, lx = (x0 + x1) / 2, ly = bar_top + strip_h / 2)
sample_labels <- samples_layout |>                                  # y-axis labels for each panel
    transmute(sample, lx = x0 - ylab_m, ly = yc)
ytitles <- panel_layout |>                                          # y-axis title for each panel
    transmute(x = col_x0 + ytitle_m + ytitle_w / 2, y = base + n / 2, label = ytitle)
xtitles <- panel_layout |>                                          # x-axis title for each panel
    transmute(x = x0 + bar_w / 2,
              y = base - tick_len - 2 * xtick_m - xtick_h - xtitle_h / 2,
              label = xtitle)
pct <- c(0, 25, 50, 75, 100)                                        # set the x-axis lines
ticks <- panel_layout |>                                            # set the ticks on x-axis of each panel
    select(x0, base) |>
    tidyr::crossing(pct = pct) |>
    mutate(x = x0 + pct / 100 * bar_w,
           yend = base - tick_len,
           label_y = base - tick_len - xtick_m - xtick_h / 2)

# ————————————————————————————————————————————————————————————
# PLOT
# ————————————————————————————————————————————————————————————
plot_m_pt <- plot_m * unit_in * 72                                  # calculate plot margin in points for theme()

# draw plot
p <- ggplot() +
    geom_rect(data = strips,                                        # panel title strip background
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = "grey90", colour = "grey40", linewidth = 0.3) +
    geom_rect(data = bars_layout,                                   # bars with taxa segments
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = taxon),
              colour = NA) +
    geom_rect(data = frames,                                        # panel frame
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = NA, colour = "grey40", linewidth = 0.3) +
    geom_segment(data = ticks,                                      # x-axis label ticks
                 aes(x = x, xend = x, y = base, yend = yend),
                 colour = "black", linewidth = 0.3) +
    geom_text(data = ticks,                                         # x-axis labels (percentage)
              aes(x = x, y = label_y, label = pct),
              colour = "black", size = 8 / ggplot2::.pt) +
    geom_text(data = sample_labels,                                 # y-axis labels (sample id)
              aes(x = lx, y = ly, label = sample),
              colour = "black", hjust = 1, size = 5 / ggplot2::.pt) +
    geom_text(data = strips,                                        # panel title
              aes(x = lx, y = ly, label = label),
              colour = "black", fontface = "bold", size = ptitle_size) +
    geom_text(data = ytitles,                                       # y-axis title
              aes(x = x, y = y, label = label),
              colour = "black", angle = 90, size = 10 / ggplot2::.pt) +
    geom_text(data = xtitles,                                       # x-axis title
              aes(x = x, y = y, label = label),
              colour = "black", size = 10 / ggplot2::.pt) +
    scale_fill_manual(                                              # legend
              values = taxa_palette, breaks = legend_labels,
              labels = legend_wrap, drop = FALSE, name = legend_title) +
    labs(title = plot_title) +                                      # plot title
    coord_fixed(                                                    # set coordinate system in units
              ratio = 1, xlim = c(0, plot_w), ylim = c(0, plot_h), expand = FALSE) +
    theme_void(base_size = 11) +                                    # remove axes, gridlines and bg
    theme(
        legend.position = "right",
        legend.justification = "center",
        legend.box.margin = margin(l = plot_m_pt),
        legend.text = element_text(colour = "black", size = 10),
        legend.title = element_text(colour = "black", face = "bold", size = 12),
        legend.key.size = unit(0.6, "cm"),
        plot.margin = margin(plot_m_pt, plot_m_pt, plot_m_pt, plot_m_pt),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.title = element_text(colour = "black", face = "bold",
                                            size = 18, hjust = 0.5,
                                            margin = margin(b = plot_m_pt)),  # gap below title
        plot.title.position  = "plot"
    )

# save plot as image
ggsave(
    filename  = output_file,
    plot      = p,
    width     = (plot_w + 3 * plot_m) * unit_in + legend_w,
    height    = (plot_h + 3 * plot_m) * unit_in + 18 * 1.2 / 72,
    dpi       = output_dpi,
    bg        = "white",
    limitsize = FALSE
)
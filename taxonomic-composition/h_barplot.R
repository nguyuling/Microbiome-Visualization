suppressPackageStartupMessages({
    library(dplyr)          # data manipulation
    library(tidyr)          # pivot_longer(), crossing()
    library(tibble)         # tibble(), rownames_to_column()
    library(readr)          # read_csv()
    library(ggplot2)        # plotting
    library(ggh4x)          # extra ggplot2 helpers
    library(scales)         # label_wrap()
    library(RColorBrewer)   # colour palettes
})

#! ————————————————————————————————————————————————————————————
#! USER SETTINGS
#! ————————————————————————————————————————————————————————————
plot_title      <- "Taxonomic Composition by\nToxicity Above Zero and Performance Status"
group_cols      <- c("toxicity_above_zero", "performance_status")   # col 1 = panel columns, col 2 and 3 = panels within a column
output_file     <- "~/Microbiome-Visualization/taxonomic-composition/img/toxicity_performance_hbar.png"
taxa_profile    <- as.data.frame(read_csv("~/Microbiome-Visualization/dataset/metaphlan/taxonomic_profile_c.csv", show_col_types = FALSE))
metadata        <- as.data.frame(read_csv("~/Microbiome-Visualization/dataset/metadata/metadata_cleaned.csv", show_col_types = FALSE))
taxa_col        <- as.character(taxa_profile[[1]])  # column name of taxa in taxonomic profile
sample_col      <- "subject_id"                     # column name of sample id in metadata

# customizable settings
panel_title_override <- c(
    "toxicity_above_zero=TRUE, performance_status=0"  = "Toxicity Above Zero, Fully Active",
    "toxicity_above_zero=TRUE, performance_status=1"  = "Toxicity Above Zero, Light Activity",
    "toxicity_above_zero=TRUE, performance_status=2"  = "Toxicity Above Zero, Limited Mobility",
    "toxicity_above_zero=TRUE, performance_status=3"  = "Toxicity Above Zero, Severe Disability",
    "toxicity_above_zero=FALSE, performance_status=0" = "Toxicity Zero, Fully Active",
    "toxicity_above_zero=FALSE, performance_status=1" = "Toxicity Zero, Light Activity",
    "toxicity_above_zero=FALSE, performance_status=2" = "Toxicity Zero, Limited Mobility",
    "toxicity_above_zero=FALSE, performance_status=3" = "Toxicity Zero, Severe Disability"
)
# panel_title_override <- character(0)                # default panel arrangement and title (testing)
# panel_title_override <- c(                          # custom panel arrangement and title
#   "a=TRUE, b=TRUE"   = "A & B",
#   "a=TRUE, b=FALSE"  = "A only",
#   "a=FALSE, b=TRUE"  = "B only",
#   "a=FALSE, b=FALSE" = "None"
# )
drop_na          <- TRUE                            # TRUE removes samples with NA in grouping columns
show_sample_size <- FALSE                           # TRUE appends (n = ...) to each panel title
top_n            <- 10                              # showing top n taxa only, the rest collapsed to other
other_label      <- "Other"                         # label name for taxa below top_n
xtitle           <- "Relative Abundance (%)"        # x-axis title (bottom)
ytitle           <- "Sample"                        # y-axis title (left, rotated)
legend_title     <- "Taxonomy Class"
output_dpi       <- 300

# font size / layout settings
unit_in      <- 0.1                                 # inches per layout unit
font_family  <- "serif"
pltitle_size <- 42                                  # plot title font size
ptitle_size  <- 22                                  # panel title font size
xtitle_size  <- 18                                  # x-axis title font size (Relative Abundance)
xlab_size    <- 12                                  # x-axis labels font size (percentages)
ytitle_size  <- 18                                  # y-axis title font size (Sample)
ylab_size    <- 12                                  # y-axis labels font size (sample names)
lgtitle_size <- 24                                  # legend title font size
lglab_size   <- 22                                  # legend labels font size

#! ————————————————————————————————————————————————————————————
#! DATA VALIDATION
#! ————————————————————————————————————————————————————————————
stopifnot(
    exists("taxa_profile"),                                         # taxonomic profile provided must exist
    !anyNA(taxa_col),                                               # taxa column must have no NA
    !anyDuplicated(taxa_col),                                       # no duplicated taxa
    exists("metadata"),                                             # metadata provided must exist
    !anyNA(metadata[[sample_col]]),                                 # sample column must have no NA
    !anyDuplicated(metadata[[sample_col]]),                         # no duplicated sample id
    length(group_cols) >= 1,                                        # at least 1 grouping column
    length(group_cols) <= 3,                                        # at most 3 grouping columns
    all(group_cols %in% colnames(metadata))                         # grouping column(s) must exist in metadata
)

#! ————————————————————————————————————————————————————————————
#! PREPARE TAXONOMY & METADATA
#! ————————————————————————————————————————————————————————————
metadata <- metadata |> select(all_of(c(sample_col, group_cols)))   # keep only sample id and group columns
if (drop_na) {                                                      # if set to TRUE
    metadata <- metadata |> drop_na(all_of(group_cols))             # remove rows with NA in grouping columns
}

taxa_mat <- as.matrix(taxa_profile[, -1, drop = FALSE])             # relative abundances as matrix
mode(taxa_mat) <- "numeric"                                         # ensure relative abundances are numeric
rownames(taxa_mat) <- taxa_col                                      # assign taxa name to each row
key <- intersect(colnames(taxa_mat), metadata[[sample_col]])        # samples present in both tables
metadata <- metadata[match(key, metadata[[sample_col]]), , drop = FALSE]   # same sample order in both tables
taxa_mat <- taxa_mat[, key, drop = FALSE]                           # keep only matched samples

metadata$panel_label <- do.call(                                    # panel label, e.g. "toxicity_above_zero=TRUE, performance_status=0"
    paste,                                                          # join the label parts
    c(lapply(group_cols, function(g) paste0(g, "=", metadata[[g]])), sep = ", ")
)

#! ————————————————————————————————————————————————————————————
#! ARRANGE PANELS, COLLAPSED TAXA, SAMPLES WITHIN PANEL
#! ————————————————————————————————————————————————————————————
panel_info <- metadata |>
    distinct(across(all_of(c("panel_label", group_cols))))          # one row per panel with its group values
all_panels <- panel_info$panel_label                                # all panel labels

# default sort of a grouping column's values
rank_panels <- function(g) {                                        # rank each panel by its value in column g
    x  <- metadata[[g]]
    lv <- if (is.factor(x)) {                                       # factor: level order
        levels(droplevels(x))
    } else if (is.logical(x)) {                                     # logical: TRUE before FALSE
        as.character(sort(unique(x[!is.na(x)]), decreasing = TRUE))
    } else if (is.numeric(x)) {                                     # numeric: numeric order
        as.character(sort(unique(x[!is.na(x)])))
    } else {                                                        # character: alphabetical
        sort(unique(as.character(x[!is.na(x)])))
    }
    pos <- match(as.character(panel_info[[g]]), lv)                 # position of each panel's value
    pos[is.na(pos)] <- length(lv) + 1                               # unknown values go last
    pos
}

if (length(panel_title_override) > 0) {                             # user-customised order and titles
    missing_keys <- setdiff(all_panels, names(panel_title_override))    # panels without a key
    extra_keys   <- setdiff(names(panel_title_override), all_panels)    # keys matching no panel
    if (length(missing_keys) > 0) {                                 # all or none
        stop("panel_title_override is missing these panels (provide all or none):\n  ",
             paste(missing_keys, collapse = "\n  "))
    }
    if (length(extra_keys) > 0) {                                   # ignore stale keys, but tell the user
        warning("panel_title_override keys not found in data (ignored): ",
                paste(extra_keys, collapse = ", "))
    }
    ov_pos        <- match(all_panels, names(panel_title_override)) # override position of each panel
    col_of_panel  <- as.character(panel_info[[group_cols[1]]])      # column value of each panel
    ov_col_levels <- unique(col_of_panel[order(ov_pos)])            # column order from the override
    first_key     <- match(col_of_panel, ov_col_levels)             # column rank from the override
    within_keys   <- list(ov_pos)                                   # position within a column from the override
} else {                                                            # default sort
    first_key   <- rank_panels(group_cols[1])                       # columns by the default sort of column 1
    within_keys <- lapply(group_cols[-1], rank_panels)              # then columns 2 and 3 inside each column
}

panel_order     <- do.call(order, c(list(first_key), within_keys))  # final panel order
panel_title     <- all_panels[panel_order]                          # panel labels in drawing order
n_panels        <- length(panel_title)                              # number of panels
first_col_value <- as.character(panel_info[[group_cols[1]]][panel_order])  # column value of each panel
col_levels      <- unique(first_col_value)                          # figure columns, in order
n_cols          <- length(col_levels)                               # number of panel columns
col_pos         <- match(first_col_value, col_levels)               # figure column of each panel
row_pos         <- ave(seq_len(n_panels), col_pos, FUN = seq_along) # position within its column

panel_sample_size <- metadata |>
    dplyr::count(panel = panel_label, name = "sample_size") |>      # count sample size of each panel
    dplyr::arrange(match(panel, panel_title))                       # arrange in same order as panel_title

# collapse rare taxa to other
top_taxa      <- head(names(sort(rowSums(taxa_mat), decreasing = TRUE)), top_n)  # top n taxa across all samples
legend_labels <- c(top_taxa, other_label)                           # all displayable taxa labels

collapse_group <- function(p) {                                     # collapse one panel's taxa
    ids         <- metadata[[sample_col]][metadata$panel_label == p]   # samples in this panel
    taxa        <- taxa_mat[, ids, drop = FALSE]                    # their abundances
    taxa_labels <- ifelse(rownames(taxa) %in% top_taxa, rownames(taxa), other_label)  # rename non-top taxa to other
    prop.table(rowsum(taxa, taxa_labels), 2)                        # sum groups, each sample sums to 1
}
taxa_by_panel <- setNames(lapply(panel_title, collapse_group), panel_title)

# order samples within panel by similarity (Bray-Curtis)
order_samples <- function(p) {
    ids <- metadata[[sample_col]][metadata$panel_label == p]        # samples in this panel
    if (length(ids) < 2) return(ids)                                # one sample: nothing to order
    distance <- dist(t(taxa_mat[, ids, drop = FALSE]), method = "manhattan") / 2  # pairwise distance
    cluster  <- hclust(distance, method = "average")                # hierarchical clustering
    ids[cluster$order]                                              # samples in clustered order
}
sample_order_by_panel <- setNames(lapply(panel_title, order_samples), panel_title)

# set panel title
ptitle <- panel_title                                               # default title is the panel label
if (show_sample_size) {                                             # if TRUE, append sample size
    ptitle <- paste0(panel_title, " (n = ", panel_sample_size$sample_size, ")")
}
custom <- unname(panel_title_override[panel_title])                 # user title for each panel, if any
ptitle <- ifelse(is.na(custom), ptitle, custom)                     # use user title if given

#! ————————————————————————————————————————————————————————————
#! CALCULATION OF LAYOUT (MARGIN, PADDING, WIDTH, HEIGHT, LENGTH)
#! ————————————————————————————————————————————————————————————
# functions
text_len <- function(s, pt, face = 1) {                             # to calculate the width of the longest string, in inches
    pdf(NULL); on.exit(dev.off())                                   # measure on a temporary device
    max(vapply(s, function(x) grid::convertWidth(
        grid::grobWidth(grid::textGrob(x, gp = grid::gpar(fontsize = pt, fontface = face, fontfamily = font_family))),
        "in", valueOnly = TRUE), numeric(1)))
}

text_u <- function(s, pt, face = 1)                                 # to calculate the width of the longest string, in units
    ceiling(text_len(s, pt, face) / unit_in)

pt2u <- function(pt) pt / 72 / unit_in                              # to convert font size from points to layout units

wrap_title <- function(s, max_u) {                                  # to wrap panel title after reaching maximum width, no line limit
    words <- strsplit(s, " ", fixed = TRUE)[[1]]                    # split title into words
    lines <- words[1]                                               # start the first line
    for (w in words[-1]) {                                          # add each remaining word
        cand <- paste(lines[length(lines)], w)                      # try adding to the current line
        if (text_u(cand, ptitle_size, 2) <= max_u) {                # if fits, extend the line
            lines[length(lines)] <- cand
        } else {                                                    # if not fit, start a new line
            lines <- c(lines, w)
        }
    }
    lines
}

# axes title
xtitle_h    <- pt2u(xtitle_size)                                    # x-axis title height (below bars)
ytitle_len  <- pt2u(ytitle_size)                                    # y-axis title width (rotated, left of sample names)

# axes labels
ylab_gap    <- 2                                                    # gap between bars and sample names
ylab_len    <- text_u(unlist(sample_order_by_panel, use.names = FALSE), ylab_size)  # width of the longest sample name
xlab_gap    <- 1                                                    # gap between tick and percentage labels
xlab_h      <- ceiling(pt2u(xlab_size)) + xlab_gap                  # height taken by percentage labels
xtick_h     <- 1                                                    # length of tick
xlab_right  <- text_u("100", xlab_size) / 2                         # extra padding to display last x-axis label in full

# bars
bar_h       <- 2                                                    # height of one bar slot (one sample), parallel to y-axis
bar_len     <- 60                                                   # length of bar (0-100%), parallel to x-axis
n_bar       <- as.numeric(panel_sample_size$sample_size)            # number of bars per panel
bars_h      <- n_bar * bar_h                                        # total height of all bars in a panel

# panel title (ptitle)
ptitle_m    <- 3                                                    # margin above and below
ptitle_overflow <- 14                                               # max panel title overflow to each side (in case of panel_title > bar_len), in units
ptitle_line_h <- pt2u(ptitle_size) * 0.95                           # height of one title line
ptitle_line <- unname(Map(wrap_title, ptitle, bar_len + 2 * ptitle_overflow))    # wrap to bars plus allowed overflow
ptitle_n    <- lengths(ptitle_line)                                 # number of lines of each panel title
ptitle_lines <- vapply(ptitle_line, paste, character(1), collapse = "\n")   # panel title with line breaks
ptitle_len  <- vapply(ptitle_line, function(l) text_u(l, ptitle_size, 2), numeric(1)) # width of the widest title line, in units
ptitle_h    <- ptitle_m + ptitle_n * ptitle_line_h + ptitle_m       # title band height of each panel

# panel width (same for every column, so frames in a column line up)
y_axis_len  <- ytitle_len + ylab_gap + ylab_len + ylab_gap          # left block: y-axis title, sample names, gap
left_pad    <- max(0, ptitle_len / 2 - y_axis_len - bar_len / 2)    # extra space left, only if title overflows
right_pad   <- max(0, ptitle_len / 2 - bar_len / 2, xlab_right)     # extra space right, if title or "100" overflows
col_len     <- left_pad + y_axis_len + bar_len + right_pad          # full width of one panel column

# panel height (each panel has its own title band)
x_axis_h    <- xtick_h + xlab_gap + xlab_h + xtitle_h               # below bars: tick, gap, percentages, title
panel_h     <- ptitle_h + bars_h + x_axis_h                         # full height of each panel

# plot figure
plot_m      <- 8                                                    # margin surrounding content, between columns, between panels
plot_w      <- n_cols * col_len + (n_cols - 1) * plot_m             # total width of panel columns
plot_h      <- max(tapply(panel_h + plot_m, col_pos, sum)) - plot_m # tallest column sets figure height

# legend
lg_wrap     <- scales::label_wrap(22)                               # wrap long legend labels, maximum n char per line
lg_w        <- max(text_len(unlist(strsplit(lg_wrap(legend_labels), "\n")), lglab_size),    # width of legend is the widest legend label
                   text_len("Taxonomy Class", lgtitle_size, face = 2)) + 0.5   # or the legend title

# colour palette for taxa segments ("Other" is always grey)
palette_lib <- c(
    "#1F78B4", "#A6CEE3", "#FF7F00", "#FDBF6F",
    "#33A02C", "#B2DF8A", "#E31A1C", "#FB9A99",
    "#6A3D9A", "#CAB2D6", "#8C510A", "#D8B365"
)
n_extra      <- max(0, length(top_taxa) - length(palette_lib))      # colours needed beyond the palette library
palette      <- c(palette_lib, colorRampPalette(brewer.pal(8, "Set2"))(max(n_extra, 1)))[seq_along(top_taxa)]
taxa_palette <- setNames(c(palette, "grey80"), c(top_taxa, other_label))    # taxa -> its colour

#! ————————————————————————————————————————————————————————————
#! COMPUTATION OF LAYOUT (PANEL, SAMPLES, BAR)
#! ————————————————————————————————————————————————————————————
# panel positions: columns left to right, panels top to bottom within a column
panel_layout <- tibble(panel = panel_title, title = ptitle_lines, n = n_bar,
                       row = row_pos, col = col_pos, n_lines = ptitle_n,
                       ptitle_h = ptitle_h, panel_h = panel_h,
                       bars_h = bars_h) |>                          # bar length of each panel
    arrange(col, row) |>                                            # order by column, then position in column
    group_by(col) |>
    mutate(offset    = lag(cumsum(panel_h + plot_m), default = 0),  # height of the panels above this one in its column
           panel_top = plot_h - offset,                             # top of a panel block
           bar_top   = panel_top - ptitle_h,                        # top of bar area (below title)
           base      = bar_top - bars_h) |>                         # bottom of bar area (0%)
    ungroup() |>
    mutate(col_x0   = (col - 1) * (col_len + plot_m),               # left edge of a panel column
           frame_x0 = col_x0 + left_pad + y_axis_len,               # left edge of bar area
           frame_x1 = frame_x0 + bar_len,                           # right edge of bar area
           title_x  = (frame_x0 + frame_x1) / 2)                    # title always centred on bars

samples_layout <- bind_rows(lapply(panel_title, function(p) {       # one row per sample
    ids <- sample_order_by_panel[[p]]                               # samples in clustered order
    lay <- panel_layout[panel_layout$panel == p, ]                  # this panel's layout
    tibble(panel = p, sample = ids,
           yc = lay$bar_top - (seq_along(ids) - 0.5) * bar_h,       # vertical centre of each bar, first sample at top
           x0 = lay$frame_x0)                                       # left edge of the bar area
}))

to_long <- function(m, p) {                                         # convert a panel's matrix to long format
    as.data.frame(m) |>
        rownames_to_column("taxon") |>                              # taxa names as a column
        pivot_longer(-taxon, names_to = "sample", values_to = "abundance") |>
        mutate(panel = p)                                           # tag rows with the panel
}
bars_layout <- bind_rows(lapply(panel_title, function(p) to_long(taxa_by_panel[[p]], p))) |>
    mutate(taxon = factor(taxon, levels = legend_labels)) |>        # fix stacking and legend order
    arrange(panel, sample, taxon) |>                                # stacking order within each bar
    group_by(panel, sample) |>
    mutate(xmax = cumsum(abundance) * bar_len,                      # right end of each segment
           xmin = (cumsum(abundance) - abundance) * bar_len) |>     # left end of each segment
    ungroup() |>
    left_join(samples_layout, by = c("panel", "sample")) |>         # attach bar position
    mutate(xmin = x0 + xmin, xmax = x0 + xmax,                      # shift to figure coordinates
           ymin = yc - 0.45 * bar_h, ymax = yc + 0.45 * bar_h)      # bar thickness is 0.9 of a slot

frames <- panel_layout |>                                           # outline of each bar area
    transmute(xmin = frame_x0, xmax = frame_x1, ymin = base, ymax = bar_top)
titles <- panel_layout |>                                           # title above each frame, centred on bars
    transmute(x = title_x, y = bar_top + ptitle_m, label = title)
sample_labels <- samples_layout |>                                  # sample name left of each bar
    transmute(sample, lx = x0 - ylab_gap, ly = yc)
ytitles <- panel_layout |>                                          # y-axis title for each panel
    transmute(x = col_x0 + left_pad + ytitle_len / 2, y = base + bars_h / 2, label = ytitle)
xtitles <- panel_layout |>                                          # x-axis title for each panel
    transmute(x = title_x,
              y = base - xtick_h - xlab_gap - xlab_h - xtitle_h / 2,
              label = xtitle)
xlab <- c(0, 25, 50, 75, 100)                                       # percentage ticks
ticks <- panel_layout |>                                            # ticks on the x-axis of each panel
    select(frame_x0, base) |>
    tidyr::crossing(xlab = xlab) |>                                 # one row per panel per tick
    mutate(x     = frame_x0 + xlab / 100 * bar_len,                 # position of each tick along the bars
           yend  = base - xtick_h,                                  # tick runs down from the bars
           lab_y = base - xtick_h - xlab_gap - xlab_h / 2)          # label position

#! ————————————————————————————————————————————————————————————
#! PLOT
#! ————————————————————————————————————————————————————————————
plot_m_pt <- plot_m * unit_in * 72                                  # plot margin in points for theme()

p <- ggplot() +
    geom_rect(data = bars_layout,                                   # bars with taxa segments
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = taxon),
              colour = NA) +
    geom_rect(data = frames,                                        # panel frame
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = NA, colour = "grey40", linewidth = 0.3) +
    geom_segment(data = ticks,                                      # x-axis tick marks
                 aes(x = x, xend = x, y = base, yend = yend),
                 colour = "black", linewidth = 0.3) +
    geom_text(data = ticks,                                         # x-axis labels (percentage)
              aes(x = x, y = lab_y, label = xlab),
              colour = "black", family = font_family, size = xlab_size / ggplot2::.pt) +
    geom_text(data = sample_labels,                                 # y-axis labels (sample id), not rotated
              aes(x = lx, y = ly, label = sample),
              colour = "black", family = font_family, size = ylab_size / ggplot2::.pt,
              hjust = 1, vjust = 0.5) +
    geom_text(data = titles,                                        # panel titles
              aes(x = x, y = y, label = label),
              colour = "black", family = font_family, size = ptitle_size / ggplot2::.pt,
              fontface = "bold", vjust = 0, lineheight = 0.9) +
    geom_text(data = ytitles,                                       # y-axis title
              aes(x = x, y = y, label = label),
              colour = "black", family = font_family, size = ytitle_size / ggplot2::.pt, angle = 90) +
    geom_text(data = xtitles,                                       # x-axis title
              aes(x = x, y = y, label = label),
              colour = "black", family = font_family, size = xtitle_size / ggplot2::.pt) +
    scale_fill_manual(values = taxa_palette, breaks = legend_labels,  # legend
                      labels = lg_wrap, drop = FALSE, name = legend_title) +
    labs(title = plot_title) +                                      # figure title
    coord_fixed(ratio = 1, xlim = c(0, plot_w), ylim = c(0, plot_h), expand = FALSE) +  # layout units
    theme_void(base_size = 11) +                                    # remove axes, gridlines and background
    theme(
        text                 = element_text(family = font_family),
        legend.position      = "right",                             # legend on the right
        legend.justification = "center",                            # vertically centred
        legend.box.margin    = margin(l = plot_m_pt),               # gap between content and legend
        legend.text          = element_text(family = font_family, colour = "black", size = lglab_size, margin = margin(l = 12)),
        legend.title         = element_text(family = font_family, colour = "black", face = "bold", size = lgtitle_size, margin = margin(b = 12)),
        legend.key.size      = unit(1.5, "cm"),                     # size of legend colour box
        legend.key.spacing.y = unit(3, "pt"),                       # gap between legend colour boxes
        plot.margin          = margin(t = plot_m_pt + 30, r = plot_m_pt, b = plot_m_pt, l = plot_m_pt),  # equal blank border, extra space above title
        plot.background      = element_rect(fill = "white", colour = NA),
        plot.title           = element_text(family = font_family, colour = "black", face = "bold",
                                            size = pltitle_size, hjust = 0.5, margin = margin(b = plot_m_pt)),  # gap below title
        plot.title.position  = "plot"                               # centre title over the whole image
    )

# save plot as image
ggsave(
    filename  = output_file,
    plot      = p,
    width     = (plot_w + 3 * plot_m) * unit_in + lg_w,             # content, margins and legend
    height    = (plot_h + 3 * plot_m) * unit_in + pltitle_size * 1.2 / 72,    # content, margins and title
    dpi       = output_dpi,
    bg        = "white",
    limitsize = FALSE
)
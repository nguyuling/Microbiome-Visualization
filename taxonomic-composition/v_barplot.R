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
# input files path, their columns name, output folder path
taxa_file       <- "~/Microbiome-Visualization/dataset/metaphlan/taxonomic_profile_c.csv"
taxa_col        <- "class"                          # column name of taxa in taxonomic profile
metadata_file   <- "~/Microbiome-Visualization/dataset/metadata/metadata_cleaned.csv"
sample_col      <- "subject_id"                     # column name of sample id in metadata
output_path     <- "~/Microbiome-Visualization/taxonomic-composition/img"

# compulsory to provide
plot_title      <- "Taxonomic Composition by \n"
group_cols      <- c("", "")    # grouping column(s) from metadata
dim             <- c(, )        # number of row, col
ptitle_map      <- c(                               # top to bottom, left to right (column-based arrangement)
    "",
    ""
)
# "a=TRUE, b=TRUE" = "Both A and B",
# "a=TRUE, b=FALSE" = "A only",
# "a=FALSE, b=TRUE" = "B only",
# "a=FALSE, b=FALSE" = "None"
# "<blank>" = ""                                    # insert an empty panel

# customizable settings
drop_na          <- TRUE                            # TRUE removes samples with NA in grouping columns
show_sample_size <- FALSE                           # TRUE appends (n = sample_size) to each panel title
top_n            <- 10                              # showing top n taxa only, the rest collapsed to other
other_label      <- "Other"                         # label name for taxa below top_n
xtitle           <- "Sample"                        # x-axis title (bottom)
ytitle           <- "Relative Abundance (%)"        # y-axis title (left, rotated)
legend_title     <- "Taxonomy Class"
ylab             <- c(0, 20, 40, 60, 80, 100)       # y-axis labels
output_dpi       <- 300

# font / bar settings
font_family  <- "serif"                             # font type e.g. "sans"
pltitle_size <- 42                                  # plot title font size
ptitle_size  <- 22                                  # panel title font size
xtitle_size  <- 18                                  # x-axis title font size (Sample)
xlab_size    <- 12                                  # x-axis labels font size (sample names)
ytitle_size  <- 18                                  # y-axis title font size (Relative Abundance)
ylab_size    <- 12                                  # y-axis labels font size (percentages)
lgtitle_size <- 24                                  # legend title font size
lglab_size   <- 22                                  # legend labels font size
bar_w        <- 2                                   # width of a bar slot (one sample), parallel to x-axis
bar_h        <- 80                                  # height of a bar (0-100)%, parallel to y-axis

#! ————————————————————————————————————————————————————————————
#! DATA VALIDATION
#! ————————————————————————————————————————————————————————————
taxa_profile    <- as.data.frame(read_csv(taxa_file, show_col_types = FALSE))
metadata        <- as.data.frame(read_csv(metadata_file, show_col_types = FALSE))

stopifnot(
    exists("taxa_profile"),                                         # taxonomic profile provided must exist
    !anyNA(taxa_profile[[taxa_col]]),                               # taxa column must have no NA
    !anyDuplicated(taxa_profile[[taxa_col]]),                       # no duplicated taxa
    exists("metadata"),                                             # metadata provided must exist
    !anyNA(metadata[[sample_col]]),                                 # sample column must have no NA
    !anyDuplicated(metadata[[sample_col]]),                         # no duplicated sample id
    length(group_cols) >= 1,                                        # at least 1 grouping column
    length(group_cols) <= 3,                                        # at most 3 grouping columns
    all(group_cols %in% colnames(metadata)),                        # grouping column(s) must exist in metadata
    length(dim) == 2,                                               # dim must be c(rows, columns)
    all(dim >= 1),                                                  # at least 1 row and 1 column
    all(dim == round(dim)),                                         # dim in whole numbers only
    length(ptitle_map) > 0,                                         # panel titles are compulsory
    !anyDuplicated(names(ptitle_map)[names(ptitle_map) != "<blank>"])   # no non-blank panel titles may appear twice
)

if (length(ptitle_map) != dim[1] * dim[2]) {                        # total panels must be same with dimensions (n x m)
    stop("ptitle_map has ", length(ptitle_map), " entries but dim = c(", dim[1], ", ", dim[2],
         ") has ", dim[1] * dim[2], " cells",
         if (length(ptitle_map) > dim[1] * dim[2]) " (too many entries)" else " (too few entries)")
}

#! ————————————————————————————————————————————————————————————
#! PREPARE TAXONOMY & METADATA
#! ————————————————————————————————————————————————————————————
# taxonomy profile matrix
taxa_mat <- taxa_profile |>
    tibble::column_to_rownames(taxa_col) |>                         # convert taxa to rowname
    as.matrix()                                                     # convert to matrix
mode(taxa_mat) <- "numeric"                                         # ensure relative abundances are numeric

# metadata dataframe
metadata <- metadata |> select(all_of(c(sample_col, group_cols)))   # keep only sample id and group columns
if (drop_na) metadata <- metadata |> drop_na(all_of(group_cols))    # TRUE remove rows with NA values in grouping columns

# clean unmatched samples
ids <- intersect(colnames(taxa_mat), metadata[[sample_col]])        # the foreign key that links metadata and taxa profile
metadata <- metadata[match(ids, metadata[[sample_col]]), , drop = FALSE]   # clean metadata to keep only rows with matched id
taxa_mat <- taxa_mat[, ids, drop = FALSE]                           # clean taxa to keep only rows with matched id

# generate label for each sample using the grouping col = its value
metadata$panel_label <- do.call(
    paste,                                                          # join the label
    c(lapply(group_cols, function(g) paste0(g, "=", metadata[[g]])), sep = ", ") # generate panel_label
)

#! ————————————————————————————————————————————————————————————
#! ARRANGE PANELS, COLLAPSED TAXA, SAMPLES WITHIN PANEL
#! ————————————————————————————————————————————————————————————
# every possible panel label, built from the levels of each grouping column
labels_possible <- do.call(expand.grid, c(                          # all possible panel labels
    lapply(group_cols, function(g) sort(unique(as.character(metadata[[g]])))),  # sorted levels of each column
    stringsAsFactors = FALSE)) |>
    (\(combos) do.call(paste, c(lapply(seq_along(group_cols),       # label each combination
        function(i) paste0(group_cols[i], "=", combos[[i]])), sep = ", ")))()

# check ptitle_map labels against the data
labels_real    <- names(ptitle_map)[names(ptitle_map) != "<blank>"] # all non-blank label in ptitle_map
labels_unknown <- setdiff(labels_real, labels_possible)             # label that matches no possible panel
if (length(labels_unknown) > 0) {                                   # if unknown label
    stop("ptitle_map has unknown label (check spelling):\n  ", paste(labels_unknown, collapse = "\n  "))   # flag a typo
}
labels_missing <- setdiff(unique(metadata$panel_label), labels_real)    # panels with samples but no matching label
if (length(labels_missing) > 0) {                                   # if missing label
    stop("ptitle_map is missing these panels (they have samples):\n  ", paste(labels_missing, collapse = "\n  "))
}
labels_zero <- setdiff(labels_real, unique(metadata$panel_label))   # valid label with 0 samples
if (length(labels_zero) > 0) {                                      # panel is left blank
    message("ptitle_map label with no samples are left blank: ", paste(labels_zero, collapse = ", "))
}

# panel title, row and col position (row first, counted from top left)
panels <- tibble(
    label       = names(ptitle_map),                                # group_col=value
    ptitle      = unname(ptitle_map),                               # customed panel title
    row         = (seq_along(label) - 1) %/% dim[2] + 1,            # row position, counted from top
    col         = (seq_along(label) - 1) %%  dim[2] + 1,            # column position, counted from left
    sample_size = coalesce(as.integer(table(metadata$panel_label)[label]), 0L)
) |>
    mutate(has_bar = label != "<blank>" & sample_size > 0)          # TRUE only for panels with sample size > 0

# per-panel data: collapsed taxa matrix and clustered sample order
top_taxa      <- head(names(sort(rowSums(taxa_mat), decreasing = TRUE)), top_n)  # top n taxa across all samples
legend_labels <- c(top_taxa, other_label)                           # all displayable taxa labels
panel_data <- lapply(panels$label[panels$has_bar], function(p) {
    ids <- metadata[[sample_col]][metadata$panel_label == p]        # samples in this panel
    relab <- taxa_mat[, ids, drop = FALSE]                          # their relative abundances
    taxa_labels <- ifelse(rownames(relab) %in% top_taxa, rownames(relab), other_label)  # rename rare taxa to other
    taxa <- prop.table(rowsum(relab, taxa_labels), 2)               # collapsed taxa composition, each sample sums to 1

    if (length(ids) < 2) {                                          # one sample: nothing to order
        order <- ids
    } else {
        distance <- dist(t(taxa_mat[, ids, drop = FALSE]), method = "manhattan") / 2  # pairwise distance
        cluster  <- hclust(distance, method = "average")            # hierarchical clustering
        order <- ids[cluster$order]                                 # samples in clustered order for each panel
    }
    list(taxa = taxa, order = order)                                # return both taxa relab and sample order as lists for each panel
})
names(panel_data) <- panels$label[panels$has_bar]                   # set row name using non-blank panel labels

#! ————————————————————————————————————————————————————————————
#! CALCULATION OF LAYOUT (MARGIN, PADDING, WIDTH, HEIGHT, LENGTH)
#! ————————————————————————————————————————————————————————————
unit_in      <- 0.1                                 # inches per layout unit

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

wrap_title <- function(s, max_u) {                                  # to wrap panel title so each line fits within max_u, no line limit
    if (!nzchar(s)) return("")                                      # blank panel has no title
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
ytitle_w    <- pt2u(ytitle_size)                                    # y-axis title width (rotated, left of labels)

# axes labels
xlab_gap    <- 2                                                    # gap between bars and rotated sample names
xlab_len    <- text_u(unlist(lapply(panel_data, `[[`, "order"), use.names = FALSE), xlab_size)  # width of the longest sample name
xlab_h      <- ceiling(xlab_len * sin(pi / 3))                      # height taken by rotated sample names (60 degrees)
ylab_gap    <- 1                                                    # gap between tick and percentage labels
ylab_w      <- text_u("100", ylab_size)                             # width of the longest percentage label
ytick_w     <- 1                                                    # length of tick

# panel title (ptitle)
ptitle_m    <- 3                                                    # margin above and below
ptitle_overflow <- 14                                               # allowed title overflow to each side of the bars, in units
ptitle_line_h <- pt2u(ptitle_size) * 0.95                           # height of one title line

# panel height and width (bars set the length, titles set the overflow)
x_axis_h    <- xlab_gap + xlab_h + xtitle_h                         # height of x-axis title, labels, gap
y_axis_w    <- ytitle_w + ylab_w + ylab_gap + ytick_w               # width of y-axis title, labels, ticks, gap

# panels layout settings
panels <- panels |>
    mutate(bars_w     = sample_size * bar_w,                        # total width of bars in the panel
           title_wrap = vapply(Map(wrap_title,
                                   case_when(!has_bar ~ "",          # exclude panel that has no bar
                                             show_sample_size ~ paste0(ptitle, " (n = ", sample_size, ")"),
                                             TRUE ~ ptitle),
                                   bars_w + 2 * ptitle_overflow),   # wrap each title to bars plus allowed overflow
                               paste, character(1), collapse = "\n"),  # title with line breaks
           title_w    = vapply(strsplit(title_wrap, "\n", fixed = TRUE),
                               function(l) if (length(l)) text_u(l, ptitle_size, 2) else 0, numeric(1)),  # widest title line
           title_h    = ptitle_m + lengths(strsplit(title_wrap, "\n", fixed = TRUE)) * ptitle_line_h + ptitle_m,  # title strip height
           left_pad   = pmax(0, title_w / 2 - y_axis_w - bars_w / 2),  # extra space left, only if title overflows
           right_pad  = pmax(0, title_w / 2 - bars_w / 2),          # extra space right, only if title overflows
           panel_w    = if_else(has_bar, left_pad + y_axis_w + bars_w + right_pad, 0),  # full panel width
           panel_h    = if_else(has_bar, title_h + bar_h + x_axis_h, 0)) |>  # full panel height
    group_by(row) |>                                                # group by row for row-wide values
    mutate(row_title_h = max(c(0, title_h[has_bar])),               # tallest title in this row
           row_h       = if (any(has_bar)) row_title_h + bar_h + x_axis_h else 0) |>  # full height of this row
    ungroup()

# figure height and width
plot_m      <- 8                                                    # margin between panels in a row and between rows
plot_h      <- sum(panels$row_h[!duplicated(panels$row)]) + (dim[1] - 1) * plot_m   # tallest row stack sets figure height
plot_w      <- max(tapply(panels$panel_w, panels$row, sum)) + (dim[2] - 1) * plot_m # widest row sets figure width
row_w <- tapply(panels$panel_w, panels$row, sum) + (tapply(panels$panel_w, panels$row, length) - 1) * plot_m   # width of each row, including gaps

# legend
lg_wrap     <- scales::label_wrap(22)                               # wrap long legend labels, maximum n char per line
lg_w        <- max(text_len(unlist(strsplit(lg_wrap(legend_labels), "\n")), lglab_size),  # width of legend is the widest legend label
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
to_long <- function(m, k) {                                         # convert a panel's matrix to long format
    as.data.frame(m) |>
        rownames_to_column("taxon") |>                              # taxa names as a column
        pivot_longer(-taxon, names_to = "sample", values_to = "abundance") |>
        mutate(label = k)                                           # tag rows with the panel label
}

# panel positions: rows top to bottom, panels left to right within a row
panels <- panels |>
    arrange(row, col) |>                                            # arrange panels by row, then column
    group_by(row) |>                                                # group by row to prepare for width calculation
    mutate(panel_x0 = lag(cumsum(panel_w + plot_m), default = 0) +   # left edge: panel widths and gaps to the left
                      (plot_w - row_w[as.character(row[1])]) / 2) |>  # shift the row to the centre
    ungroup() |>
    mutate(panel_y1 = plot_h - vapply(row, function(r) sum((row_h + plot_m)[!duplicated(row) & row < r]), numeric(1)),  # top edge: plot height minus rows above
           bar_y1   = panel_y1 - row_title_h,                       # top of bar area, shared by the row
           bar_y0   = bar_y1 - bar_h,                               # bottom of bar area (0%)
           bar_x0   = panel_x0 + left_pad + y_axis_w,               # left edge of bar area
           bar_x1   = bar_x0 + bars_w,                              # right edge of bar area
           ptitle_x = (bar_x0 + bar_x1) / 2,                        # title centred in panel
           ptitle_y = bar_y1 + ptitle_m,                            # title baseline, just above the bar area
           ytitle_x = panel_x0 + left_pad + ytitle_w / 2,           # x centre of the y-axis title
           ytitle_y = bar_y0 + bar_h / 2,                           # y centre of the y-axis title
           xtitle_x = ptitle_x,                                     # x centre of the x-axis title
           xtitle_y = bar_y0 - xlab_gap - xlab_h - xtitle_h / 2)   # y of the x-axis title

# samples layout: within a panel
samples <- bind_rows(lapply(names(panel_data), function(k) {
    ids <- panel_data[[k]]$order                                    # samples in clustered order
    lay <- panels[panels$label == k, ]                              # layout of this panel
    tibble(label = k, sample = ids,
           x0 = lay$bar_x0,                                         # left edge of the bar area
           y0 = lay$bar_y0,                                         # bottom edge of the bar area
           xc = x0 + (seq_along(ids) - 0.5) * bar_w,                # horizontal centre of each bar, first sample at left
           ly = y0 - xlab_gap)                                      # y of the rotated sample name
}))

# bars layout, within panels of a row
bars <- bind_rows(lapply(names(panel_data), function(k) to_long(panel_data[[k]]$taxa, k))) |>
    mutate(taxon = factor(taxon, levels = legend_labels)) |>        # format taxa to factor
    arrange(label, sample, taxon) |>                                # arrange by label, then sample, then taxon
    group_by(label, sample) |>
    mutate(ymax = cumsum(abundance) * bar_h,                        # top end of each taxa segment
           ymin = (cumsum(abundance) - abundance) * bar_h) |>       # bottom end of each taxa segment
    ungroup() |>
    left_join(samples, by = c("label", "sample")) |>                # attach panel position
    mutate(ymin = y0 + ymin, ymax = y0 + ymax,                      # shift to figure coordinates
           xmin = xc - 0.45 * bar_w, xmax = xc + 0.45 * bar_w)      # bar thickness is 0.9 of a slot

ylabs <- panels |> filter(has_bar) |>                               # percentage ticks on the y-axis of each panel
    select(bar_x0, bar_y0) |>                                       # include the bar area left edge and bottom edge
    tidyr::crossing(ylab = ylab) |>                                 # one row per panel per tick
    mutate(tick_y  = bar_y0 + ylab / 100 * bar_h,                   # y position of each tick along the bars
           tick_x0 = bar_x0 - ytick_w,                              # tick starts left of the bars
           tick_x1 = bar_x0,                                        # tick ends at the bars
           lab_x   = tick_x0 - ylab_gap)                            # x position of each percentage label

#! ————————————————————————————————————————————————————————————
#! PLOT
#! ————————————————————————————————————————————————————————————
plot_m_pt <- plot_m * unit_in * 72                                  # plot margin in points for theme()

p <- ggplot() +
    geom_rect(data = bars,                                          # taxa segments of each bar
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = taxon),
              colour = NA) +
    geom_rect(data = panels |> filter(has_bar),                     # per-panel bars
              aes(xmin = bar_x0, xmax = bar_x1, ymin = bar_y0, ymax = bar_y1),
              fill = NA, colour = "grey40", linewidth = 0.3) +
    geom_segment(data = ylabs,                                      # y-axis tick marks
                 aes(x = tick_x0, xend = tick_x1, y = tick_y, yend = tick_y),
                 colour = "black", linewidth = 0.3) +
    geom_text(data = ylabs,                                         # y-axis labels (percentage)
              aes(x = lab_x, y = tick_y, label = ylab),
              colour = "black", family = font_family, size = ylab_size / ggplot2::.pt, hjust = 1) +
    geom_text(data = samples,                                       # x-axis labels (sample id), rotated
              aes(x = xc, y = ly, label = sample),
              colour = "black", family = font_family, size = xlab_size / ggplot2::.pt,
              angle = 60, hjust = 1, vjust = 0.5) +
    geom_text(data = panels |> filter(has_bar),                     # panel titles
              aes(x = ptitle_x, y = ptitle_y, label = title_wrap),
              colour = "black", family = font_family, size = ptitle_size / ggplot2::.pt,
              fontface = "bold", vjust = 0, lineheight = 0.9) +
    geom_text(data = panels |> filter(has_bar),                     # y-axis title
              aes(x = ytitle_x, y = ytitle_y), label = ytitle,
              colour = "black", family = font_family, size = ytitle_size / ggplot2::.pt, angle = 90) +
    geom_text(data = panels |> filter(has_bar),                     # x-axis title
              aes(x = xtitle_x, y = xtitle_y), label = xtitle,
              colour = "black", family = font_family, size = xtitle_size / ggplot2::.pt) +
    scale_fill_manual(values = taxa_palette, breaks = legend_labels, # legend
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
    filename = file.path(output_path, paste0(tolower(paste(group_cols, collapse = "_")), "_vbar.png")),
    plot      = p,
    width     = (plot_w + 3 * plot_m) * unit_in + lg_w,             # content, margins and legend
    height    = (plot_h + 3 * plot_m) * unit_in + pltitle_size * 1.2 / 72,    # content, margins and title
    dpi       = output_dpi,
    bg        = "white",
    limitsize = FALSE
)
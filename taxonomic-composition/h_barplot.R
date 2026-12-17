#! ————————————————————————————————————————————————————————————
#! USER SETTINGS
#! ————————————————————————————————————————————————————————————
# input files and columns name
taxa_profile    <- as.data.frame(read_csv("~/Microbiome-Visualization/dataset/metaphlan/taxonomic_profile_c.csv", show_col_types = FALSE))
taxa_col        <- "class"                          # column name of taxa in taxonomic profile
metadata        <- as.data.frame(read_csv("~/Microbiome-Visualization/dataset/metadata/metadata_cleaned.csv", show_col_types = FALSE))
sample_col      <- "subject_id"                     # column name of sample id in metadata

# compulsory to provide
plot_title      <- "Taxonomic Composition by\nToxicity Above Zero and Performance Status"
group_cols      <- c("toxicity_above_zero", "performance_status")   # col 1 = panel columns, col 2 and 3 = panels within a column
dim             <- c(4, 2)                          # number of row, col
ptitle_map <- c(                                    # column-based arrangement of panels
    "toxicity_above_zero=TRUE, performance_status=0"  = "Toxicity Above Zero, Fully Active",
    "toxicity_above_zero=TRUE, performance_status=1"  = "Toxicity Above Zero, Light Activity",
    "toxicity_above_zero=TRUE, performance_status=2"  = "Toxicity Above Zero, Limited Mobility",
    "toxicity_above_zero=TRUE, performance_status=3"  = "Toxicity Above Zero, Severe Disability",
    "toxicity_above_zero=FALSE, performance_status=0" = "Toxicity Zero, Fully Active",
    "toxicity_above_zero=FALSE, performance_status=1" = "Toxicity Zero, Light Activity",
    "toxicity_above_zero=FALSE, performance_status=2" = "Toxicity Zero, Limited Mobility",
    "toxicity_above_zero=FALSE, performance_status=3" = "Toxicity Zero, Severe Disability"
) # use "<blank>" = "" to insert an empty panel
output_file     <- "~/Microbiome-Visualization/taxonomic-composition/img/toxicity_performance_hbar.png"

# customizable settings
drop_na          <- TRUE                            # TRUE removes samples with NA in grouping columns
show_sample_size <- FALSE                           # TRUE appends (n = sample_size) to each panel title
top_n            <- 10                              # showing top n taxa only, the rest collapsed to other
other_label      <- "Other"                         # label name for taxa below top_n
xtitle           <- "Relative Abundance (%)"        # x-axis title
ytitle           <- "Sample"                        # y-axis title
legend_title     <- "Taxonomy Class"
xlab             <- c(0, 25, 50, 75, 100)           # x-axis labels
output_dpi       <- 300

# font size / layout settings
unit_in      <- 0.1                                 # inches per layout unit
font_family  <- "serif"                             # font type e.g. "sans"
pltitle_size <- 42                                  # plot title font size
ptitle_size  <- 22                                  # panel title font size
xtitle_size  <- 18                                  # x-axis title font size
xlab_size    <- 12                                  # x-axis labels font size
ytitle_size  <- 18                                  # y-axis title font size
ylab_size    <- 12                                  # y-axis labels font size
lgtitle_size <- 24                                  # legend title font size
lglab_size   <- 22                                  # legend labels font size

#! ————————————————————————————————————————————————————————————
#! DATA VALIDATION
#! ————————————————————————————————————————————————————————————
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
labels_zero <- setdiff(labels_real, unique(metadata$panel_label))  # valid label with 0 samples
if (length(labels_zero) > 0) {                                     # panel is left blank
    message("ptitle_map label with no samples are left blank: ", paste(labels_zero, collapse = ", "))
}

# panel title, row and col position
panels <- tibble(
    label       = names(ptitle_map),                                # group_col=value
    ptitle       = unname(ptitle_map),                              # customed panel title
    row         = (seq_along(label) - 1) %%  dim[1] + 1,            # row position
    col         = (seq_along(label) - 1) %/% dim[1] + 1,            # column position
    sample_size = coalesce(as.integer(table(metadata$panel_label)[label]), 0L)
) |>
    mutate(has_bar = label != "<blank>" & sample_size > 0)          # TRUE only for panels with sample size > 0

# per-panel data: collapsed taxa matrix and clustered sample order
top_taxa      <- head(names(sort(rowSums(taxa_mat), decreasing = TRUE)), top_n)  # top n taxa across all samples
legend_labels <- c(top_taxa, other_label)                           # all displayable taxa labels
panel_data <- lapply(panels$label[panels$has_bar], function(p) {
    ids <- metadata[[sample_col]][metadata$panel_label == p]        # samples in this panel
    relab <- taxa_mat[, ids, drop = FALSE]                           # their relative abundances
    taxa_labels <- ifelse(rownames(relab) %in% top_taxa, rownames(relab), other_label)  # rename rare taxa to other
    taxa <- prop.table(rowsum(relab, taxa_labels), 2)                # collapsed taxa composition, each sample sums to 1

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
ytitle_len  <- pt2u(ytitle_size)                                    # y-axis title width (rotated, left of sample names)

# axes labels
ylab_gap    <- 2                                                    # gap between bars and sample names
ylab_len    <- text_u(unlist(lapply(panel_data, `[[`, "order"), use.names = FALSE), ylab_size)   # width of the longest sample name
xlab_gap    <- 1                                                    # gap between tick and percentage labels
xlab_h      <- ceiling(pt2u(xlab_size)) + xlab_gap                  # height taken by percentage labels
xlab_right  <- text_u("100", xlab_size) / 2                         # extra padding to display last x-axis label in full
xtick_h     <- 1                                                    # length of tick

# bars
bar_h       <- 2                                                    # height of one bar slot (one sample), parallel to y-axis
bar_len     <- 60                                                   # length of bar (0-100%), parallel to x-axis; also the panel length

# panel title (ptitle)
ptitle_m    <- 3                                                    # margin above and below
ptitle_line_h <- pt2u(ptitle_size) * 0.95                           # height of one title line

# panel height and width (fixed for every column, set by the bar length)
x_axis_h    <- xtick_h + xlab_gap + xlab_h + xtitle_h               # below bars: tick, gap, percentages, title
y_axis_len  <- ytitle_len + ylab_gap + ylab_len + ylab_gap          # y-axis block (title, sample names, gaps)
right_pad   <- xlab_right                                           # room for the "100" label past the bar end
col_len     <- y_axis_len + bar_len + right_pad                     # full width of one panel column

# add wrapped panel title, title strip height, bars height, total panel height
panels <- panels |>
    mutate(title_wrap   = vapply(lapply(case_when(!has_bar ~ "",    # exclude panel that has no bar
                                                  show_sample_size ~ paste0(ptitle, " (n = ", sample_size, ")"),
                                                  TRUE ~ ptitle),
                                        wrap_title, max_u = bar_len),   # wrap each title if > panel length
                            paste, character(1), collapse = "\n"),  # title with line breaks
           title_h = ptitle_m + lengths(strsplit(title_wrap, "\n", fixed = TRUE)) * ptitle_line_h + ptitle_m,  # title strip height
           bars_h  = sample_size * bar_h,                           # total height of bars in the panel
           panel_h = if_else(has_bar, title_h + bars_h + x_axis_h, 0))  # full panel height

# figure height and panel positions
plot_m      <- 8                                                    # margin between panels in a column and between columns
plot_h      <- max(tapply(panels$panel_h, panels$col, sum)) + (dim[1] - 1) * plot_m   # tallest column sets figure height
plot_w      <- dim[2] * col_len + (dim[2] - 1) * plot_m             # total width of the panel

# legend
lg_wrap     <- scales::label_wrap(22)                               # wrap long legend labels, maximum n char per line
lg_w        <- max(text_len(unlist(strsplit(lg_wrap(legend_labels), "\n")), lglab_size),  # width of legend is the widest legend label
                   text_len("Taxonomy Class", lgtitle_size, face = 2)) + 0.5   # or the legend title

# colour palette for taxa segments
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

# panel layout
panels <- panels |>
    arrange(col, row) |>                                            # arrange panels by column, then row
    group_by(col) |>                                                # group by column to prepare for height calculation
    mutate(panel_y1 = plot_h - lag(cumsum(panel_h + plot_m), default = 0)) |>  # top edge: plot height minus the panels and gaps above
    ungroup() |>
    mutate(panel_x0 = (col - 1) * (col_len + plot_m),               # left edge of a panel
           bar_y1   = panel_y1 - title_h,                           # top of bar area
           bar_y0   = bar_y1 - bars_h,                              # bottom of bar area
           bar_x0   = panel_x0 + y_axis_len,                        # left edge of bar area
           bar_x1   = bar_x0 + bar_len,                             # right edge of bar area
           ptitle_x  = (bar_x0 + bar_x1) / 2,                       # title centred in panel
           ptitle_y = bar_y1 + ptitle_m,
           xtitle_x  = ptitle_x,                                   # x centre of the x-axis title
           xtitle_y  = bar_y0 - xtick_h - xlab_gap - xlab_h - xtitle_h / 2, # y of the x-axis title
           ytitle_x  = panel_x0 + ytitle_len / 2,                  # x centre of the y-axis title
           ytitle_y  = bar_y0 + bars_h / 2)                        # y centre of the y-axis title

# samples layout: within a panel
samples <- bind_rows(lapply(names(panel_data), function(k) {
    ids <- panel_data[[k]]$order                                    # samples in clustered order
    lay <- panels[panels$label == k, ]                              # layout of this panel
    tibble(label = k, sample = ids,
           yc = lay$bar_y1 - (seq_along(ids) - 0.5) * bar_h,        # vertical centre of each bar, first sample at top
           x0 = lay$bar_x0,                                        # left edge of the bar area
           lx = x0 - ylab_gap)                                       # right edge of y-axis label
}))

# bars layout, within panels of a column
bars <- bind_rows(lapply(names(panel_data), function(k) to_long(panel_data[[k]]$taxa, k))) |>
    mutate(taxon = factor(taxon, levels = legend_labels)) |>        # format taxa to factor 
    arrange(label, sample, taxon) |>                                # arrange by label, then sample, then taxon
    group_by(label, sample) |>
    mutate(xmax = cumsum(abundance) * bar_len,                      # right edge of each taxa segment
           xmin = (cumsum(abundance) - abundance) * bar_len) |>     # left edge of each taxa segment
    ungroup() |>
    left_join(samples, by = c("label", "sample")) |>                # attach panel position
    mutate(xmin = x0 + xmin, xmax = x0 + xmax,                      # shift to figure coordinates
           ymin = yc - 0.45 * bar_h, ymax = yc + 0.45 * bar_h)

xlabs <- panels |> filter(has_bar) |>                               # ticks on the x-axis of each panel
    select(bar_x0, bar_y0) |>                                       # include the bar area left edge and bottom edge
    tidyr::crossing(xlab = xlab) |>                                 # one row per panel per tick
    mutate(y       = bar_y0 - xtick_h - xlab_gap - xlab_h / 2,      # y position of each x-axis label of each panel
           tick_x  = bar_x0 + xlab / 100 * bar_len,                 # x position of each tick
           tick_y0 = bar_y0,                                        # bottom edge of tick
           tick_y1 = bar_y0 - xtick_h)                              # top edge of tick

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
    geom_segment(data = xlabs,                                      # x-axis tick marks
                 aes(x = tick_x, xend = tick_x, y = tick_y0, yend = tick_y1),
                 colour = "black", linewidth = 0.3) +
    geom_text(data = xlabs,                                         # x-axis labels (percentage)
              aes(x = tick_x, y = y, label = xlab),
              colour = "black", family = font_family, size = xlab_size / ggplot2::.pt) +
    geom_text(data = samples,                                       # y-axis labels (sample id)
              aes(x = lx, y = yc, label = sample),
              colour = "black", family = font_family, size = ylab_size / ggplot2::.pt,
              hjust = 1, vjust = 0.5) +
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
    filename  = output_file,
    plot      = p,
    width     = (plot_w + 3 * plot_m) * unit_in + lg_w,             # content, margins and legend
    height    = (plot_h + 3 * plot_m) * unit_in + pltitle_size * 1.2 / 72,    # content, margins and title
    dpi       = output_dpi,
    bg        = "white",
    limitsize = FALSE
)
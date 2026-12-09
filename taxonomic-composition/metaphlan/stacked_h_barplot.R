# ————————————————————————————————————————————————————————————
# USER SETTINGS
# ————————————————————————————————————————————————————————————

metadata_clean_path <- "~/Microbiome-Visualization/dataset/metadata_cleaned.csv"
id_col <- "subject_id"  # id colname of metadata
group_cols <- c("age_group")   # metadata col(s) used for grouping

min_abundance   <- 0.05     # taxa below this in every sample of a group are collapsed
other_label     <- "Other"  # taxa below min_abundance are collapsed into this
legend_title    <- "Taxonomy Class"
drop_na_groups  <- TRUE    # TRUE removes samples with NA in any group column
na_label        <- "NA"     # label used for NA when drop_na_groups = FALSE
ncol_panels     <- NULL     # NULL = automatic layout
show_n_in_title <- FALSE    # TRUE appends (n = ...) to each panel title

output_file     <- "~/Microbiome-Visualization/img/taxonomic_composition_hbarplot.png"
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

metadata <- read_csv(metadata_clean_path)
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
    c(lapply(group_cols, function(g) paste0(g, " = ", meta[[g]])), sep = " | ")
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
message("Taxa: ", nrow(taxa_mat), " | Samples used: ", length(common))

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
# LONG-FORMAT DATA FOR PLOTTING
# ————————————————————————————————————————————————————————————
to_long <- function(m, p) {
    as.data.frame(m) |>
        rownames_to_column("taxon") |>
        pivot_longer(-taxon, names_to = "sample", values_to = "abundance") |>
        mutate(panel = p)
}

plot_df <- bind_rows(lapply(panel_levels, function(p) to_long(collapsed[[p]], p))) |>
    left_join(pos_lookup, by = c("panel", "sample")) |>
    mutate(is_other = taxon == other_label) |>
    group_by(sample) |>
    arrange(is_other, desc(abundance), .by_group = TRUE) |>
    mutate(xmax = cumsum(abundance),
           xmin = xmax - abundance) |>
    ungroup() |>
    select(-is_other)

plot_df$taxon <- factor(plot_df$taxon, levels = fill_levels)

panel_title_map <- setNames(panel_levels, panel_levels)
if (show_n_in_title) {
    panel_title_map <- setNames(paste0(gs$panel, " (n = ", gs$n, ")"), gs$panel)
}
plot_df$panel <- factor(plot_df$panel, levels = panel_levels,
                        labels = panel_title_map[panel_levels])

# One y scale per panel, labelled with that panel's own sample names
y_scales <- lapply(panel_levels, function(p) {
    ids <- sample_order_by_panel[[p]]
    n   <- length(ids)
    scale_y_continuous(
        limits = c(0.5, n + 0.5),
        breaks = n - seq_len(n) + 1,
        labels = ids,
        expand = c(0, 0),
        name   = "Sample"
    )
})

# ————————————————————————————————————————————————————————————
# COLOR
# ————————————————————————————————————————————————————————————
n_taxa   <- length(taxa_order)
base_pal <- colorRampPalette(brewer.pal(12, "Paired"))(max(n_taxa, 3))
pal      <- setNames(base_pal[seq_len(n_taxa)], taxa_order)
pal      <- c(pal, setNames("grey80", other_label))

# ————————————————————————————————————————————————————————————
# PLOT
# ————————————————————————————————————————————————————————————
n_panels <- length(panel_levels)
if (is.null(ncol_panels)) ncol_panels <- ceiling(sqrt(n_panels))
nrow_panels <- ceiling(n_panels / ncol_panels)
max_n       <- max(gs$n)

# One y scale per panel: sample names as ticks, "Sample" as the title
y_scales <- lapply(panel_levels, function(p) {
    ids <- sample_order_by_panel[[p]]
    n   <- length(ids)
    scale_y_continuous(
        limits = c(0.5, n + 0.5),
        breaks = n - seq_len(n) + 1,
        labels = ids,
        expand = c(0, 0),
        name   = "Sample"
    )
})

p <- ggplot(plot_df, aes(x = abundance, y = pos, fill = taxon)) +
    geom_col(orientation = "y", width = 0.9, colour = NA,
             position = position_stack(reverse = TRUE)) +
    facet_wrap(~panel, scales = "free_y", ncol = ncol_panels,
               axes = "all", axis.labels = "all") +
    facetted_pos_scales(y = y_scales) +
    scale_fill_manual(values = pal, breaks = fill_levels, drop = FALSE) +
    scale_x_continuous(expand = c(0, 0), labels = percent_format(accuracy = 1),
                       name = NULL) +
    guides(fill = guide_legend(ncol = 1, title = legend_title)) +
    theme_bw(base_size = 11) +
    theme(
        text             = element_text(colour = "black"),
        axis.text        = element_text(colour = "black"),
        axis.text.y      = element_text(colour = "black", size = 5),
        axis.ticks.y     = element_line(colour = "black", linewidth = 0.2),
        axis.title       = element_text(colour = "black"),
        strip.text       = element_text(colour = "black", face = "bold"),
        strip.background = element_rect(fill = "grey90", colour = "grey40"),
        legend.position  = "right",
        legend.text      = element_text(colour = "black"),
        legend.title     = element_text(colour = "black"),
        panel.grid       = element_blank(),
        plot.title       = element_text(colour = "black")
    )

ggsave(
    filename  = output_file,
    plot      = p,
    width     = 16,
    height    = nrow_panels * max(4, max_n * 0.18) + 1,
    dpi       = output_dpi,
    bg        = "white",
    limitsize = FALSE
)

print(p)
library(tidyverse)
library(patchwork)
library(RColorBrewer)

samples_per_panel <- 20
panels_per_row    <- 3
threshold         <- 3   # percent; classes below this in every sample go to "Other"

sample_order <- colnames(rel_abundance_c)
n_samples    <- length(sample_order)
n_panels     <- ceiling(n_samples / samples_per_panel)

# 1. Long format; rescale each sample so it sums to exactly 100
plot_df <- rel_abundance_c |>
    rownames_to_column("class") |>
    pivot_longer(-class, names_to = "sample", values_to = "abundance") |>
    group_by(sample) |>
    mutate(abundance = 100 * abundance / sum(abundance)) |>
    ungroup() |>
    mutate(sample     = factor(sample, levels = sample_order),
           sample_idx = as.integer(sample),
           panel_id   = ceiling(sample_idx / samples_per_panel),
           slot       = as.character((sample_idx - 1) %% samples_per_panel + 1))

# 2. Keep classes that reach the threshold in at least one sample
class_stats <- plot_df |>
    group_by(class) |>
    summarise(max_abund  = max(abundance),
              mean_abund = mean(abundance),
              .groups    = "drop") |>
    arrange(desc(mean_abund))

keep      <- class_stats |> filter(max_abund >= threshold) |> pull(class)
has_other <- any(class_stats$max_abund < threshold)

# 3. Collapse the rest and re-sum
plot_df <- plot_df |>
    mutate(class = if_else(class %in% keep, class, "Other")) |>
    group_by(panel_id, slot, sample, class) |>
    summarise(abundance = sum(abundance), .groups = "drop") |>
    mutate(class = factor(class, levels = c(keep, if (has_other) "Other")))

# 4. Palette with distinct colours for each level
n_levels <- nlevels(plot_df$class)
base_pal <- c(brewer.pal(12, "Paired"), brewer.pal(8, "Dark2"),
              brewer.pal(9, "Set1"))
pal      <- setNames(base_pal[seq_len(n_levels)], levels(plot_df$class))
if (has_other) pal["Other"] <- "grey70"

slot_names <- as.character(1:samples_per_panel)

# 5. One vertical bar plot per panel, all with 20 slots
make_panel <- function(p) {
    d     <- filter(plot_df, panel_id == p)
    first <- (p - 1) * samples_per_panel + 1
    last  <- min(p * samples_per_panel, n_samples)
    s     <- sample_order[first:last]
    
    labels <- setNames(c(s, rep("", samples_per_panel - length(s))), slot_names)
    
    ggplot(d, aes(x = slot, y = abundance, fill = class)) +
        geom_col(position = position_stack(reverse = TRUE), width = 0.8) +
        scale_x_discrete(limits = slot_names, labels = labels, drop = FALSE) +
        scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
        scale_fill_manual(values = pal, name = "Class", drop = FALSE) +
        labs(title = paste0("Samples ", first, "-", last),
             x = "Sample", y = "Relative abundance (%)") +
        theme_minimal() +
        theme(axis.text.x = element_text(size = 5, color = "black",
                                         angle = 45, hjust = 1, vjust = 1),
              axis.text.y = element_text(size = 5, color = "black"),
              axis.title = element_text(size = 8, color = "black"),
              plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
              plot.title.position = "panel")
}

plots <- lapply(seq_len(n_panels), make_panel)

wrap_plots(plots, ncol = panels_per_row) +
    plot_layout(guides = "collect") &
    theme(legend.position = "right",
          legend.text = element_text(size = 6, color = "black"),
          legend.key.size = unit(0.3, "cm")) &
    guides(fill = guide_legend(ncol = 1))
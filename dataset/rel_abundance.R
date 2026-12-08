library(tidyverse)

# Data Cleaning
rel_abundance <- read.csv("~/Microbiome-Visualization/dataset/rel_abundance.csv")
rel_abundance <- as.data.frame(rel_abundance, check.names = FALSE)  # coerce dataset to df
names(rel_abundance)[1] <- "taxa"               # name first column taxa
rownames(rel_abundance) <- rel_abundance$taxa   # make taxa the rowname of the first row
rel_abundance <- rel_abundance |> select(-taxa) # drop the taxa col
stopifnot(any(grepl("^k__", rownames(rel_abundance))))  # check if the rownames are taxa format

# Taxa Look Up Table
rank_names <- c(
    k = "kingdom",
    p = "phylum",
    c = "class",
    o = "order",
    f = "family",
    g = "genus",
    s = "species"
)

# Function
extract_taxa <- function(df, rank) {    # function that extract table from rel_abundance based on rank
    pattern <- paste0("\\|", rank, "__[^|]+$")
    keep <- grepl(pattern, trimws(rownames(df)))
    out <- df[keep, , drop = FALSE]
    new_names <- sub(paste0("^.*\\|", rank, "__"), "", rownames(out))
    rownames(out) <- make.unique(new_names)
    out
}

# Function Calling
rel_abundance_c <- extract_taxa(rel_abundance, "c")   # extract class rows
rel_abundance_s <- extract_taxa(rel_abundance, "s")   # extract species rows
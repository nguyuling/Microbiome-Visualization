# Extracting Specific Taxa Level from Taxonomic Profiling Table

# SET file path
mtdata <- read_csv("~/Microbiome-Visualization/dataset/metadata.csv")
taxonomic_profile <- read.csv("~/Microbiome-Visualization/dataset/metaphlan/taxonomic_profile.csv")

library(tidyverse)

# Data Cleaning
taxonomic_profile <- as.data.frame(taxonomic_profile, check.names = FALSE)  # coerce dataset to df
names(taxonomic_profile)[1] <- "taxa"               # name first column taxa
rownames(taxonomic_profile) <- taxonomic_profile$taxa   # make taxa the rowname of the first row
taxonomic_profile <- taxonomic_profile |> select(-taxa) # drop the taxa col
stopifnot(any(grepl("^k__", rownames(taxonomic_profile))))  # check if the rownames are taxa format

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
extract_taxa <- function(df, rank) {    # function that extract table from taxonomic_profile based on rank
    pattern <- paste0("\\|", rank, "__[^|]+$")
    keep <- grepl(pattern, trimws(rownames(df)))
    out <- df[keep, , drop = FALSE]
    new_names <- sub(paste0("^.*\\|", rank, "__"), "", rownames(out))
    rownames(out) <- make.unique(new_names)
    out
}

# Function Calling
taxonomic_profile_c <- extract_taxa(taxonomic_profile, "c")   # extract class rows
taxonomic_profile_s <- extract_taxa(taxonomic_profile, "s")   # extract species rows
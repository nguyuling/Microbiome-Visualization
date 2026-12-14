library(tidyverse)

# ————————————————————————————————————————————————————————————
# USER SETTINGS
# ————————————————————————————————————————————————————————————
taxonomy_path   <- "~/Microbiome-Visualization/dataset/metaphlan/taxonomic_profile.csv"
taxonomy_c_path <- "~/Microbiome-Visualization/dataset/metaphlan/taxonomic_profile_c.csv"
taxonomy_s_path <- "~/Microbiome-Visualization/dataset/metaphlan/taxonomic_profile_s.csv"

# ————————————————————————————————————————————————————————————
# DF LOADING AND VALIDATION
# ————————————————————————————————————————————————————————————
taxonomic_profile <- read_csv(taxonomy_path, show_col_types = FALSE)
names(taxonomic_profile)[1] <- "taxa"
stopifnot(any(grepl("^k__", taxonomic_profile$taxa)))

# ————————————————————————————————————————————————————————————
# TAXA EXTRACTION
# ————————————————————————————————————————————————————————————
rank_names <- c(
    k = "kingdom",
    p = "phylum",
    c = "class",
    o = "order",
    f = "family",
    g = "genus",
    s = "species"
)

extract_taxa <- function(df, rank) {
    pattern <- paste0("\\|", rank, "__[^|]+$")
    keep <- grepl(pattern, trimws(df$taxa))
    out <- df[keep, , drop = FALSE]
    out$taxa <- make.unique(sub(paste0("^.*\\|", rank, "__"), "", out$taxa))
    names(out)[names(out) == "taxa"] <- rank_names[[rank]]
    out
}

taxonomic_profile_c <- extract_taxa(taxonomic_profile, "c")
taxonomic_profile_s <- extract_taxa(taxonomic_profile, "s")

# ————————————————————————————————————————————————————————————
# SAVE EXTRACTED TAXA AS CSV
# ————————————————————————————————————————————————————————————
write_csv(taxonomic_profile_c, taxonomy_c_path, row.names = FALSE)
write_csv(taxonomic_profile_s, taxonomy_s_path, row.names = FALSE)
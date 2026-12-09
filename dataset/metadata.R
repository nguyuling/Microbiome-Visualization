library(tidyverse)

# ————————————————————————————————————————————————————————————
# USER SETTINGS
# ————————————————————————————————————————————————————————————
metadata_path <- "~/Microbiome-Visualization/dataset/metadata.csv"
cleaned_path   <- "~/Microbiome-Visualization/dataset/metadata_cleaned.csv"
id_col        <- "subject_id"

numeric_bins <- list(  # clusters for numeric cols
    age = list(
        breaks = c(0, 40, 60, 80, Inf),
        labels = c("<40", "40-59", "60-79", ">=80")
    ),
    BMI = list(
        breaks = c(0, 18.5, 25, 30, Inf),
        labels = c("Underweight", "Normal", "Overweight", "Obese")
    )
)

# ————————————————————————————————————————————————————————————
# DATA CLEANING
# ————————————————————————————————————————————————————————————

# import metadata
metadata <- read_csv(metadata_path, show_col_types = FALSE, name_repair = "unique")

# rename colname (sample name) to align with taxonomic profile
metadata[[id_col]] <- gsub("-", ".", metadata[[id_col]])

metadata <- metadata |>
    # all yes/no cols to boolean
    mutate(across(c(antibiotics_current_use, ORR, history_of_therapy, toxicity_above_zero, PFS12),
                  ~ case_when(
                      tolower(trimws(.x)) == "yes" ~ TRUE,
                      tolower(trimws(.x)) == "no"  ~ FALSE,
                      TRUE                         ~ NA
                  ))) |>
    # all character cols to sentence case
    mutate(across(c(body_site, study_condition, age_category, gender), str_to_sentence)) |>
    # change the col name, make value boolean
    mutate(treatment_colitis = str_detect(disease, "treatment_colitis"), .keep = "unused") |>
    # split into 2 col, make value boolean
    mutate(PPI = str_detect(treatment, regex("PPI", ignore_case = TRUE)),
           steroids = str_detect(treatment, regex("steroids", ignore_case = TRUE)))
# validate setting inputs
stopifnot(
    id_col %in% colnames(metadata),
    !anyDuplicated(metadata[[id_col]]),
    all(names(numeric_bins) %in% colnames(metadata)),
    all(lengths(lapply(numeric_bins, `[[`, "breaks")) ==
            lengths(lapply(numeric_bins, `[[`, "labels")) + 1)
)

# perform clustering
for (col in names(numeric_bins)) {
    b <- numeric_bins[[col]]
    new_col <- paste0(col, "_group")
    metadata[[new_col]] <- cut(as.numeric(metadata[[col]]), breaks = b$breaks, labels = b$labels, right = FALSE, include.lowest = TRUE)
}

# remove unnecessary cols
metadata <- metadata |>
    select(-c(study_name, age, non_westernized, sequencing_platform, DNA_extraction_kit, PMID, minimum_read_length, median_read_length, treatment, curator, BMI))

# save cleaned metadata
write.csv(metadata, cleaned_path, row.names = FALSE)
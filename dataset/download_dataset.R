library(curatedMetagenomicData) 
library(SummarizedExperiment)
library(ExperimentHub)
library(S4Vectors)

#            id                                           title rdataclass
# gene_families <- ExperimentHub()[["EH7505"]]    # EH7505 EH7505             2022-04-13.LeeKA_2022.gene_families  dgCMatrix
# marker_abundance <- ExperimentHub()[["EH7506"]] # EH7506 EH7506          2022-04-13.LeeKA_2022.marker_abundance     matrix
# marker_presence <- ExperimentHub()[["EH7507"]]  # EH7507 EH7507           2022-04-13.LeeKA_2022.marker_presence     matrix
# path_abundance <- ExperimentHub()[["EH7508"]]   # EH7508 EH7508         2022-04-13.LeeKA_2022.pathway_abundance     matrix
# path_coverage <- ExperimentHub()[["EH7509"]]    # EH7509 EH7509          2022-04-13.LeeKA_2022.pathway_coverage     matrix
rel_abundance <- ExperimentHub()[["EH7510"]]    # EH7510 EH7510        2022-04-13.LeeKA_2022.relative_abundance     matrix

# retrieve metadata using experiment name
mtdata_name <- ExperimentHub()["EH7510"]$title
mtdata <- colData(curatedMetagenomicData(mtdata_name, dryrun = FALSE)[[1]])

# download dataset / metadata as csv
setwd("~/Microbiome-Visualization/dataset/metaphlan")
write.csv(mtdata, "metadata.csv", row.names = FALSE)
write.csv(rel_abundance, "taxonomic_profile.csv", row.names = FALSE)
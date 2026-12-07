# main.R - Example workflow for mzReactionMineR
# This script demonstrates the usage of the mzReactionMineR package

# Import of libraries required here in main file
library(mzReactionMineR)
library(SummarizedExperiment)
library(dplyr)
library(tidyr)

# ---- 1. Data Import ----
# Mock data (small real data subset)
features_file <- "mock_data/peaklist52_mzmine.csv"  # peaklist5_mzmine.csv"
sample_meta_data_file <- "mock_data/plate5.csv"  # first column needs to be called filename for QC plotting (hardcoded)

# Real data
plate <- "EGL20261103_plate 4,8,12,16 P_full_feature_table.csv"
feature_base_folder <- "data/purines/"
features_file <- paste0(feature_base_folder, "FeatureTables/", plate)
sample_meta_data_file <- "data/purines/Metafile screen purines_rep1.csv"  # first column needs to be called filename for QC plotting (hardcoded)

# Import data (mzmine_to_se), make sure to specify the correct field separator of .csv on error!!!!
sample_meta_data <- read.csv(sample_meta_data_file, sep = ";")
se <- mzmine_to_se(features_file,
                  sep = ",",
                  sample_meta_data = sample_meta_data,
)  # assays = "area")
cat("Imported SummarizedExperiment:\n")
print(se)


# ---- Blank Subtraction ----
sample_col <- colnames(colData(se))[1]
blank_candidates <- as.character(
  colData(se)[[sample_col]][colData(se)$Enzyme == "NC"]
)

if (length(blank_candidates) == 0) {
  stop("No blank samples found: expected Enzyme == 'NC'.")
}

se_blanked <- blankSubtractionSE(
  object = se,
  assay = "area",
  sample_col = sample_col,
  blanks = blank_candidates,
  ratio = 3,
  ratio_type = "maximum",
  min_detection_blank = 1,
  id_col = "id"
)
cat("\nBlank subtraction applied.\n")

# ---- 2. Data Processing ----
# Filter SummarizedExperiment (filterSe)
se_filtered <- filterSe(object = se_blanked,
                        assay = "area",
                        sample_col = colnames(colData(se_blanked))[1], # use first colData column as sample_col
                        # group_col = "none",
                        # not_in = tail(rownames(colData(se_blanked)), 1),
                        min_abundance = 500,
                        min_pct = 0.0001,
                        min_n = 1L,
                        mz_range = c(100, 1000),
                        rt_range = c(0.0, 6.5)
                        )
cat("\nFiltered SummarizedExperiment:\n")
print(se_filtered)

# ---- Export Filtered Data ----
# Export the filtered assay matrix (area) with rowData for mzMine re-import
filtered_export <- cbind(as.data.frame(rowData(se_filtered)), as.data.frame(assay(se_filtered, "area")))
write.csv(filtered_export, file = paste0(feature_base_folder, "FilteredFeatureTables/", plate), row.names = FALSE)
cat("\nFiltered data exported to filtered_features.csv\n")

# Export the existing 3x-filtered features with NC columns for the Python comparison.
enrichment_ids <- rowData(se_filtered)$id
se_enrichment_export <- se[rowData(se)$id %in% enrichment_ids, ]
enrichment_export <- cbind(
  as.data.frame(rowData(se_enrichment_export)),
  as.data.frame(assay(se_enrichment_export, "area"))
)
write.csv(
  enrichment_export,
  file = paste0(feature_base_folder, "FilteredFeatureTables/enrichment_", plate),
  row.names = FALSE
)
cat("\n3x-filtered enrichment feature table exported.\n")

# ---- 3. Execute Python Script ----
# Run match_pools.py script which is processing filtered_features.csv and creates matched_pool_areas.xlsx
# system("python python/match_pools.py")
# !!!execution manually better with: (testpy11) fmoorhof@ocean:/raid/data/fmoorhof/PhD/Data/Repositories/Playground/New_MzMine/mzReactionMineR> ./python/match_pools.py 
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
plate <- "EGL20261023_plate 4 AA_full_feature_table.csv"
feature_base_folder <- "data/aromatics/"
features_file <- paste0(feature_base_folder, "FeatureTables/", plate)
sample_meta_data_file <- "data/aromatics/Metafile screen aromatics and alkaloids_rep1.csv"  # first column needs to be called filename for QC plotting (hardcoded)

# Import data (mzmine_to_se), make sure to specify the correct field separator of .csv on error!!!!
sample_meta_data <- read.csv(sample_meta_data_file, sep = ";")
se <- mzmine_to_se(features_file,
                  sep = ",",
                  sample_meta_data = sample_meta_data,
)  # assays = "area")
cat("Imported SummarizedExperiment:\n")
print(se)


# ---- Blank Subtraction ----
# Identify blank sample where Enzyme == "NC" (negative control)
blank_candidates <- rownames(colData(se))[colData(se)$Enzyme == "NC"]
blank_sample <- if (length(blank_candidates) > 0) blank_candidates[1] else NULL  # only use first blank of potentially multiple
# hard coded blank on plate substraction for blankSubtractionSE (aromatics: pre-last column in colData)
# blank_sample <- tail(rownames(colData(se)), 2)[1]
se_blanked <- blankSubtractionSE(
  object = se,
  assay = "area",
  sample_col = colnames(colData(se))[1],
  blanks = blank_sample,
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
                        min_abundance = 1000,
                        min_pct = 0.0001,
                        min_n = 1L,
                        mz_range = c(100, 500),
                        rt_range = c(0.5, 6.0)
                        )
cat("\nFiltered SummarizedExperiment:\n")
print(se_filtered)

# ---- Export Filtered Data ----
# Export the filtered assay matrix (area) with rowData for mzMine re-import
filtered_export <- cbind(as.data.frame(rowData(se_filtered)), as.data.frame(assay(se_filtered, "area")))
write.csv(filtered_export, file = paste0(feature_base_folder, "FilteredFeatureTables/", plate), row.names = FALSE)
cat("\nFiltered data exported to filtered_features.csv\n")

# ---- 3. Execute Python Script ----
# Run match_pools.py script which is processing filtered_features.csv and creates matched_pool_areas.xlsx
# system("python python/match_pools.py")
# !!!execution manually better with: (testpy11) fmoorhof@ocean:/raid/data/fmoorhof/PhD/Data/Repositories/Playground/New_MzMine/mzReactionMineR> ./python/match_pools.py 
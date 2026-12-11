R package for downstream analysis of mass spectrometry data after peak picking with external software.

Funded by the German Federal Ministry of Education and Research and the state of Saxony-Anhalt as part of the project DiP-NA-WIR.

This package contains various functions used during analysis of 
    different metabolomics experiments. The main use is to simplify statistical
    workflows of output from other software like MZmine.

## Supported functionalities
```mermaid
graph TD
    A[Input] -->|MZmine data| B[Data Import]
    B --> C[Data Processing]
    C --> C1[Filtering]
    C --> C2[Normalization]
    C --> C3[Alignment]
    C --> C4[Statistical Analysis]
    C --> C5[Spectra Processing]
    C1 --> D1[filterSe]
    C1 --> D2[filterSe_ims]
    C1 --> D3[filter_spec]
    C2 --> D4[normalizePQN]
    C3 --> D5[join_aligner]
    C3 --> D6[join_aligner_ims]
    C3 --> D7[join_se_sirius]
    C4 --> D8[anovaLimma]
    C4 --> D9[contrastLimma]
    C5 --> D10[filterIntensity]
    C5 --> D11[filterMzValues]
    C5 --> D12[applyProcessing]
    C --> E[Output]
    E --> E1[QC_plots]
    E --> E2[se_to_long]
    E --> E3[mass_difference_network]
```

## Install
Requires R language
```
git clone https://github.com/DavidRuescher95/mzReactionMineR.git
cd mzReactionMineR

R
> install.packages("BiocManager")
> devtools::install(".")
```

## Usage
See `main.R` for an example minimal workflow of how to use and combine functionalities of this project.

### Creating purine data matrices
Run the matching script from the repository root. The output workbook is named after the filtered feature table and saved in `data/purines/DataMatrix` by default:
```bash
python python/match_pools.py \
  --filtered "data/purines/FilteredFeatureTables/EGL20261105_plate 1,5,9,13 P_full_feature_table.csv"
```
This creates `data/purines/DataMatrix/EGL20261105_plate 1,5,9,13 P_full_feature_table.xlsx`.

To process every CSV directly inside a filtered-feature folder, use `--filtered-dir`:
```bash
python python/match_pools.py \
  --filtered-dir "data/purines/FilteredFeatureTables/Batches" \
  --out-dir "data/purines/DataMatrix"
```
Each CSV is processed separately and gets a correspondingly named `.xlsx` workbook. The folder scan is non-recursive, and all files in one run use the same pools file, plate metadata, and matching options. Automatically named workbooks are replaced when rerun. Use `--pools` and `--plate` to select different input metadata files, or `--out-dir` to change the output folder. `--out-xlsx` sets an exact workbook path for a single input and cannot be combined with `--filtered-dir`.

processing of the other pools (keep in mind the metafile_rep changes at half the batch, else: `ValueError: No samples mapped to enzyme 'NC' were found for enrichment comparison.`)
```
# aromatics
python python/match_pools.py   --filtered-dir "data/aromatics/FilteredFeatureTables/Batches"   --out-dir "data/aromatics/DataMatrix" --metafile "data/aromatics/Metafile screen aromatics and alkaloids_rep1.csv" --reference-masses "data/aromatics/2OGD Screen Aromatics and Alkaloids Masses LCMS.csv"
# amino acids
python python/match_pools.py   --filtered-dir "data/aminoAcids/FilteredFeatureTables/"   --out-dir "data/aminoAcids/DataMatrix" --metafile "data/aminoAcids/Metafile screen amino acids_rep1.csv" --reference-masses "data/aminoAcids/2OGD Screen Amino acids Masses LCMS.csv"
```

## Troubleshooting install:
No R on system and no sudo access -> use R within conda:
```
conda create -n r -c conda-forge r-base r-languageserver r-devtools
conda activate r

R
> install.packages("BiocManager")
> devtools::install(".")
```
no dev tool package installed or location cwd (".") not found
```
install.packages("devtools")

devtools::install(
  "path/to/your/mzReactionMineR",
  dependencies = TRUE,
)
```


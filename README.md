# Developmental PCA / Clustering Pipeline for MNTB Neurons

This repository contains the complete analysis pipeline used to quantify and visualize developmental changes in MNTB principal neurons, including group-specific effects (iMNTB vs TeNT).
The pipeline performs:

data loading and cleanup

PCA construction on a reference population

projection of other groups/ages into that same PCA space

K-means clustering and 2D/3D visualization

cluster geometry summaries (ellipsoids, centroids, closest cells)

PERMANOVA (Euclidean and Mahalanobis distance) with significance heatmaps

This code was used to generate the figures and statistical results for Heller et al., 2025.

It's necessary having RStudio Version 2025.09.1+401 (2025.09.1+401) and R 4.4.3 to load and run the code.


---

## 🔁 High-level workflow

The master workflow lives in `procedures_reviewed.R`. Conceptually it does this:

1. **Load libraries and helper functions**
2. **Standardize working directory**
3. **Load all input CSV files**
4. **Prepare feature matrices and split cells by Age × Group**
5. *(Optional)* Run classic PCA on specific subsets
6. *(Optional)* Plot PCA scree / cumulative variance / scatter
7. **Project datasets from multiple ages into a single PCA reference space**
8. **Assemble merged PC score tables with metadata (Age, Group, Firing Pattern, ID)**
9. **Run K-means and generate 3D cluster visualizations (plotly)**
10. **Repeat analysis for the contralateral dataset (including P0)**
11. **Generate 2D and 3D “age cloud” plots with ellipsoids, centroids, and closest cells**
12. **Run PERMANOVA and produce heatmaps of R² and significance**

All of those steps are already coded in `procedures_reviewed.R`.

---
## Quick start

From the repository root, install the R packages listed below and run the reviewed driver.

```sh
Rscript --vanilla PCA_final/procedures_reviewed.R
```

The driver reads `CSV_files/`, writes four heatmap PDFs under `PCA_final/fig_output/`, and replaces `PCA_final/analysis_snapshot.rds`. To retain the snapshot, copy both reviewed scripts to a fresh directory and set `HELLER_CSV_DIR` to the absolute input directory before running the copy. The driver specifies three clusters. See [the results review](RESULTS_REVIEW.md) for changes to cell identifiers, projections and statistics, and the outstanding P2 provenance issue.

## 📁 Repository Contents

### `procedures_reviewed.R`
Main driver script of the analysis.

Key responsibilities:
- Loads and attaches all required packages.
- Detects its own location and sets the working directory (so file paths work whether you run it from RStudio or via `Rscript`).
- Sources `mFun_reviewed.R` (which defines all custom helpers).
- Loads multiple input CSVs (physiology, projected scores, contralateral data).
- Builds age/group–specific subsets like `P4_iMNTB`, `P6_TeNT`, etc.
- Performs PCA projection using a reference population (typically `P9_iMNTB`).
- Merges projected scores with metadata.
- Calls custom plotting/analysis functions to:
  - create 3D plotly visualizations with ellipsoids and centroids,
  - highlight the closest cells to each centroid,
  - generate 2D projections with optional Mahalanobis or Euclidean distance logic,
  - run and visualize PERMANOVA.

The script is logically organized into 12 numbered sections (see below under **Pipeline Stages**).

### `mFun_reviewed.R`
This file is required by `procedures_reviewed.R`. It is expected to define (at minimum):

- **Data handling / wrangling**
  - `load_data()`
  - `split_by_variable()`
  - `merge_col()`

- **Visualization / plotting helpers**
  - `plot_pca_scree()`
  - `plot_cumulative_var()`
  - `plot_pca()`, `plot_pca_fviz()`
  - `kmeans_plotly_age2()`
  - `kmeans_plotly_age3()`
  - `kmeans_plotly_age3_2d()` (and the `..._grayRed` variant / styling)
  - `plot_permanova_heatmaps()`

- **Stats / summaries**
  - `vp_by_var()`, `vp_by_var_stats()` (violin plots of features per cluster/age/group)
  - `permanova_after_kmeans()` (wrapper around `adonis2`, `betadisper`, etc.)
  - `multi_pca_projection_factominer()`  
    (build a PCA on a reference dataset and project other datasets into that same space)

`procedures_reviewed.R` assumes these functions exist and will fail if they are missing.

---

## 📦 Dependencies

All libraries are loaded at the top of `procedures_reviewed.R` in a clean, reproducible way:

```
#### 1. Libraries and setup ###################################################
suppressPackageStartupMessages({
  # Core data handling
  library(dplyr)
  library(tidyr)
  library(readr)
  
  # Plotting (2D, layouts, labels)
  library(ggplot2)
  library(ggrepel)       # label repel on scatter
  library(ggpubr)        # ggarrange
  library(patchwork)     # wrap_plots / plot_layout
  library(grid)
  library(gridExtra)
  
  # Color tools
  library(RColorBrewer)
  library(viridis)
  
  # Interactive / 3D plotting
  library(plotly)
  
  # Multivariate analysis
  library(FactoMineR)    # PCA() and PCA structure
  library(factoextra)    # PCA visualization helpers
  library(vegan)         # adonis2, betadisper, permutest
  
  # Diagnostics / optional helpers
  library(ggcorrplot)    # correlograms
  library(corrplot)      # loadings correlation / contributions
  library(FactoInvestigate)  # investigate_pca()
  
  # Conflict resolver
  library(conflicted)
})
```

Install missing packages with this R block.
```
required_packages <- c(
  "dplyr","tidyr","readr",
  "ggplot2","ggrepel","ggpubr","patchwork","grid","gridExtra",
  "RColorBrewer","viridis","plotly",
  "FactoMineR","factoextra","vegan",
  "ggcorrplot","corrplot","FactoInvestigate",
  "conflicted", "GGally", "ape", "dendextend", "gghalves", "pvclust", "robustbase"
)

install.packages(setdiff(required_packages, rownames(installed.packages())))
```
## 📂 Input data

The active driver reads four files from `CSV_files/`.

- `TeNT_Ephys_latency.csv` supplies electrophysiology and firing patterns.
- `Combined_projection_all_v2.csv` supplies the all-age PC coordinates used for PERMANOVA and centroid analyses.
- `data_contra_vp.csv` and `P4&6iMNTB_mapped_P9iMNTB_with_Features_Clusters.csv` supply the two violin-plot cohorts.

`PCA_Scores_Clusters.csv` and `P4_P6_project_P9.csv` are additional exports.

## 📝 License
This work is licensed under the Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International License. https://creativecommons.org/licenses/by-nc-nd/4.0/



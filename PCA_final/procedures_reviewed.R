
# procedures_reviewed.R -----------------------------------------------------------------
#
# Master analysis workflow:
# - load packages / data
# - preprocess and split by Age × Group
# - project datasets into a reference PCA space
# - run k-means / visualization in 2D & 3D
# - run PERMANOVA + plot significance heatmaps
#
# NOTE:
#   This script assumes mFun_reviewed.R is in the same directory and defines:
#   - load_data()
#   - split_by_variable()
#   - merge_col()
#   - vp_by_var(), vp_by_var_stats()
#   - plot_pca(), plot_pca_fviz(), plot_pca_scree(), plot_cumulative_var(), ...
#   - kmeans_plotly_age2(), kmeans_plotly_age3(), kmeans_plotly_age3_2d_grayRed()
#   - permanova_after_kmeans(), plot_permanova_heatmaps(), etc.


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

# source() supplies ofile; Rscript supplies --file; an interactive run can start in PCA_final.
source_files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(source_files)) {
  dirname(normalizePath(tail(source_files, 1)[[1]]))
} else if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  getwd()
}
setwd(script_dir)
# --- now that WD is correct, source helper functions from same folder ---
source(file.path(script_dir, "mFun_reviewed.R"))
message("Loaded mFun_reviewed.R")

# make sure dplyr::select and plotly::layout win
conflicted::conflict_prefer("select", "dplyr")
conflicted::conflict_prefer("layout", "plotly")
conflicted::conflict_prefer("filter", "dplyr")

#### 1b. Reproducibility metadata ############################################
analysis_seed <- 123
set.seed(analysis_seed)

session_info <- list(
  timestamp      = Sys.time(),
  R_version      = R.version.string,
  platform       = .Platform$OS.type,    # fixed: .Platform, not R.Platform
  R_arch         = .Platform$r_arch,
  analysis_seed  = analysis_seed,
  wd             = getwd()
)
print(session_info)

#### 2. Input file names ######################################################

filename          <- "TeNT_Ephys_latency.csv"
combined_all_projection  <- "Combined_projection_all_v2.csv"
data_contra_vp_p4_to_p9 <- "data_contra_vp.csv"
data_iMNTB_inProgress <- "P4&6iMNTB_mapped_P9iMNTB_with_Features_Clusters.csv"

#### 3. Load raw data and basic filtering #####################################

csv_dir <- Sys.getenv("HELLER_CSV_DIR", unset = file.path(script_dir, "..", "CSV_files"))
# Older cloud setups stage the scripts separately and link this directory.
if (!dir.exists(csv_dir) && !nzchar(Sys.getenv("HELLER_CSV_DIR"))) {
  csv_dir <- "~/Documents/R_PCA_files/R_PCA_Heller_et_al_2025/CSV_files"
}
raw_cells <- load_data(filename, dir_path = csv_dir, make_id = FALSE)
df <- raw_cells

# Drop NA/NaN Latency rows if Latency exists
if ("Latency" %in% colnames(df)) {
  df <- df[!is.na(df$Latency) & !is.nan(df$Latency), ]
}

combined_all_projection    <- load_data(combined_all_projection, dir_path = csv_dir, make_id = FALSE)
# Preserve the supplied projection, but flag cell identifiers whose source is unresolved.
matched <- match(combined_all_projection$`Cell ID`, raw_cells$Cell_ID)
group_conflicts <- sum(combined_all_projection$ID != raw_cells$ID[matched], na.rm = TRUE)
pattern_conflicts <- sum(combined_all_projection$`Firing Pattern` != raw_cells$Firing_Pattern[matched], na.rm = TRUE)
if (anyNA(matched) || group_conflicts || pattern_conflicts) {
  warning(sprintf("Combined projection cell IDs: %d unmatched, %d group conflicts, %d firing-pattern conflicts. Verify cell identities against source records before interpreting individual-cell results.",
                  sum(is.na(matched)), group_conflicts, pattern_conflicts), immediate. = TRUE)
}
data_contra_vp_p4_to_p9  <- load_data(data_contra_vp_p4_to_p9, dir_path = csv_dir, make_id = FALSE)
data_contra_vp_p4_to_p9  <- merge_col_by_keys(data_contra_vp_p4_to_p9,df,merge_col = "Latency",key_col1 = "Cell_ID")
data_iMNTB_inProgress <- load_data(data_iMNTB_inProgress, dir_path = csv_dir, make_id = FALSE)

#### 3b. Basic data QC ########################################################

if (!("Latency" %in% colnames(df))) {
  message("Note: 'Latency' column not found in df. Proceeding without Latency.")
}

# Check ID format Age_Group
bad_ids <- df$ID[!grepl("^P[0-9]+_", df$ID)]
if (length(bad_ids) > 0) {
  warning("Some IDs don't look like 'P4_iMNTB' / 'P6_TeNT': ",
          paste(unique(bad_ids), collapse = ", "))
}

# Quick table for sanity
message("Counts by Age x Group from df$ID:")
print(table(sub("_(.*)$","", df$ID), sub("^(P[0-9]+_)", "", df$ID)))

#### 4. Derive clean numeric matrices and split by Age/Group ##################
# We build:
#   m          : numeric features only (no ID / categories)
#   m_ID       : numeric features + ID
#   m_firing   : numeric features + firing pattern + ID
#
# Then we split by "ID" to get P4_iMNTB, P4_TeNT, etc. using split_by_variable()

# Keep only non-categorical columns
m <- df %>%
  dplyr::select(
    !c("Cell_ID", "ID", "Firing_Pattern", "Spikes_200pA", "Depol_Block")
  ) %>%
  as.data.frame()

m_ID <- df %>%
  dplyr::select(
    !c("Cell_ID", "Firing_Pattern", "Spikes_200pA", "Depol_Block")
  ) %>%
  as.data.frame()

m_firing <- df %>%
  dplyr::select(
    !c("Cell_ID", "Spikes_200pA", "Depol_Block")
  ) %>%
  as.data.frame()

# Harmonize column names (Latency may or may not exist)
feature_names <- c(
  Input_Resistance = "Rinput", Tau_Membrane = "Tau", Threshold_Current = "I thres.",
  AP_Halfwidth = "AP HW", Max_DepolRate = "Max. dep.", Max_RepolRate = "Max. rep ",
  AP_Amplitude = "AP amp", Voltage_Threshold = "AP thres.", RMP = "RMP",
  Sag_90mV = "Sag", Latency = "Latency", Firing_Pattern = "Firing Pattern", ID = "ID"
)
label_features <- function(data) {
  stopifnot(all(names(data) %in% names(feature_names)))
  names(data) <- unname(feature_names[names(data)])
  data
}
m <- label_features(m)
m_ID <- label_features(m_ID)
m_firing <- label_features(m_firing)
stopifnot(!anyNA(df$Cell_ID), !anyDuplicated(df$Cell_ID))
rownames(m_firing) <- df$Cell_ID

# Split by "ID" which encodes Age_Group like "P4_iMNTB", etc.
# Assumes split_by_variable(df, split_col="ID") returns a named list
# with elements like "P4_iMNTB", "P4_TeNT", etc.

ages <- c("P4","P6","P9","P14")

split_list <- split_by_variable(m_firing, split_col = "ID")

for (age in ages) {
  assign(paste0(age, "_iMNTB"),
         as.data.frame(split_list[[paste0(age, "_iMNTB")]]))
  assign(paste0(age, "_TeNT"),
         as.data.frame(split_list[[paste0(age, "_TeNT")]]))
  
  # combined iMNTB + TeNT for that age
  assign(
    paste0(age, "_data"),
    rbind(
      get(paste0(age, "_iMNTB")),
      get(paste0(age, "_TeNT"))
    )
  )
  
  # convenience copies with "f" suffix (for firing info)
  assign(paste0(age, "_iMNTBf"), get(paste0(age, "_iMNTB")))
  assign(paste0(age, "_TeNTf"),  get(paste0(age, "_TeNT")))
  assign(paste0(age, "_dataf"),  get(paste0(age, "_data")))
}


#### 5. (Optional) Classic PCA analyses / plots ###############################
# NOTE:
#   These are exploratory blocks. if(0)
#   You can set if(1) locally when you want to run them.


# --- Example: PCA on P9_iMNTB only ------------------------------------------
if(1){
  pca_in_P9 <- prep_pca_input(P9_iMNTB,
                              id_col     = "ID",
                              firing_col = "Firing Pattern")
  
  df_tmp     <- pca_in_P9$df_tmp
  m_tmp      <- pca_in_P9$m_tmp
  m_ID_tmp   <- pca_in_P9$m_ID_tmp
  m_fire_tmp <- pca_in_P9$m_fire_tmp
  
  ncp  <- min(ncol(m_tmp), nrow(m_tmp) - 1L)
  dpca <- prcomp(m_tmp, scale. = TRUE, center = TRUE, retx = TRUE)
  res.pca <- FactoMineR::PCA(m_tmp, ncp = ncp, graph = FALSE)
}

# --- Example: compare ages/groups and run PCA on the combined data P4 P6 P9 ----------
if(0){
  combo_df <- rbind(P4_TeNT, P6_TeNT, P9_TeNT) #Here it is possible to set the df you want to analyse together
  
  pca_in_combo <- prep_pca_input(combo_df,
                                 id_col     = "ID",
                                 firing_col = "Firing Pattern")
  
  df_tmp     <- pca_in_combo$df_tmp
  m_tmp      <- pca_in_combo$m_tmp
  m_ID_tmp  <- pca_in_combo$m_ID_tmp
  m_fire_tmp <- pca_in_combo$m_fire_tmp
  
  ncp  <- 3
  dpca <- prcomp(m_tmp, scale. = TRUE, center = TRUE, retx = TRUE)
  res.pca <- FactoMineR::PCA(m_tmp, ncp = ncp, graph = FALSE)
  }

# (More combos like P4_iMNTB vs P9_iMNTB, etc., follow the same pattern.)


if(1){
  #### 6. (Optional) PCA visualization helpers ##################################
    # scree
  p_scree <- plot_pca_scree(
    res.pca,
    bar_fill  = "grey30",
    bar_color = "white",
    title     = "Scree Plot"
  )
  
  # cumulative variance
  p_cumvar <- plot_cumulative_var(
    dpca,
    gradient   = c("lightblue", "grey30"),
    show_line  = FALSE
  )
  
  # k-means clusters in PC space
  clusters <- pca_clusters(
    res.pca,
    dim    = 1:3,
    nclust = 3
  )
  
  # attach CellID to df_tmp so we can merge metadata
  df_for_plot <- df_tmp
  df_for_plot$CellID <- rownames(res.pca$ind$coord)
  
  clusters_merged <- dplyr::left_join(
    clusters,
    df_for_plot,
    by = "CellID"
  )
  
  # now plot directly from clusters_merged
  p_clusters <- plot_clusters(
    df         = clusters_merged,
    dims       = c("PC1","PC2"),          # or c("PC1","PC3")
    color_by   = "Cluster",               # color by k-means cluster/or Group
    shape_by   = "Firing Pattern",        # shape by firing pattern
    ellipse_by = "Cluster",               # ellipses per cluster
    title      = "QC: k-means clusters in PCA space"
  )
  print(p_clusters)
  
}

#### 7. PCA projection across ages / conditions ###############################
# Goal:
#   Use one reference group (P9_iMNTB) as "control_data".
#   Project multiple other groups (P4_iMNTB, P4_TeNT, P6_iMNTB, P6_TeNT, P9_TeNT)
#   into that same PCA space using multi_pca_projection_factominer()
#
# Assumes:
#   - multi_pca_projection_factominer() is the cleaned version in myFun.R
#   - It returns a list:
#       $control_pcscores  = control scores in PC space
#       $<dataset name>    = projected scores for that dataset
#       $control_pca       = PCA model
#

control_data <- P9_iMNTB %>%
  dplyr::select(!c("ID", "Firing Pattern"))

new_datasets <- list(
  P4_iMNTB  %>% dplyr::select(!c("ID", "Firing Pattern")),
  P4_TeNT   %>% dplyr::select(!c("ID", "Firing Pattern")),
  P6_iMNTB  %>% dplyr::select(!c("ID", "Firing Pattern")),
  P6_TeNT   %>% dplyr::select(!c("ID", "Firing Pattern")),
  P9_TeNT   %>% dplyr::select(!c("ID", "Firing Pattern"))
)

dataset_names <- c(
  "P4 iMNTB", "P4 TeNT",
  "P6 iMNTB", "P6 TeNT",
  "P9 TeNT"
)

projected_results <- multi_pca_projection_factominer(
  control_data   = control_data,
  new_datasets   = new_datasets,
  dataset_names  = dataset_names
)

# If desired:
if(0){
plot_pca_projection_factominer(projected_results)
}

#### 8. Build merged score tables for downstream k-means ######################
# We combine all projected PC scores (PC1..PC3) with metadata:
#   Firing Pattern, ID, etc.

data_f <- rbind(
  P4_iMNTB %>% dplyr::select(!c("ID")),
  P4_TeNT  %>% dplyr::select(!c("ID")),
  P6_iMNTB %>% dplyr::select(!c("ID")),
  P6_TeNT  %>% dplyr::select(!c("ID")),
  P9_iMNTB %>% dplyr::select(!c("ID")),
  P9_TeNT  %>% dplyr::select(!c("ID"))
)

data_id <- rbind(
  P4_iMNTB %>% dplyr::select(!c("Firing Pattern")),
  P4_TeNT  %>% dplyr::select(!c("Firing Pattern")),
  P6_iMNTB %>% dplyr::select(!c("Firing Pattern")),
  P6_TeNT  %>% dplyr::select(!c("Firing Pattern")),
  P9_iMNTB %>% dplyr::select(!c("Firing Pattern")),
  P9_TeNT  %>% dplyr::select(!c("Firing Pattern"))
)

pc_scores_f_3d <- rbind(
  projected_results$`P4 iMNTB`,
  projected_results$`P4 TeNT`,
  projected_results$`P6 iMNTB`,
  projected_results$`P6 TeNT`,
  projected_results$control_pcscores,
  projected_results$`P9 TeNT`
) %>%
  as.data.frame()

# keep first 3 PC dims, then merge back metadata
pc_scores_f_3d <- merge_col(
  pc_scores_f_3d[, 1:3],
  data_f,
  merge_col = "Firing Pattern"
)

pc_scores_f_id_3d <- merge_col(
  pc_scores_f_3d,
  data_id,
  merge_col = "ID"
)


#### 9. k-means + 3D visualization of projected data ##########################
# Here we construct Age and Group from ID (e.g. "P6_iMNTB" -> Age="P6", Group="iMNTB"),
# then run our 3D k-means / ellipsoid visualizations.

pc_scores_kmeans <- pc_scores_f_id_3d %>%
  mutate(
    Age   = sub("_(iMNTB|TeNT)", "", ID),
    Group = sub(".*_",          "", ID)
  )

# gray/red age-group ellipsoids in PC space
# NOTE: this call uses the cleaned version 
result_3D_age_p4_to_p9 <- kmeans_plotly_age2(
  data             = pc_scores_kmeans,
  symbol_by        = "Firing Pattern",
  symbol_by_group  = "Group",
  color_by         = "Age",
  scale_data       = FALSE,
  pca              = FALSE,
  nstart           = 25,
  n_clusters      = 3,
  grid             = TRUE
)

#### 10. Contra side analysis #################################################
# Prepare 'combined_all_projection' and run the same style of 3D clustering / ellipsoids,
# then prep for PERMANOVA.

combined_all_projection <- combined_all_projection %>%
  mutate(
    Age   = sub("_(iMNTB|TeNT|NonInjected)", "", ID),
    Group = sub(".*_",                       "", ID)
  )

result_3D_combined_all_projection <- kmeans_plotly_age2(
  data             = combined_all_projection,
  symbol_by        = "Firing Pattern",
  symbol_by_group  = "Group",
  color_by         = "Age",
  scale_data       = FALSE,
  pca              = FALSE,
  nstart           = 25,
  n_clusters      = 3,
  grid             = TRUE
)

# Re-map clusters for downstream plotting (optional)
data_contra_vp_p4_to_p9 <- data_contra_vp_p4_to_p9 %>%
  mutate(
    Cluster = dplyr::case_when(
      Cluster == 1 ~ 3,
      Cluster == 2 ~ 1,
      Cluster == 3 ~ 2,
      TRUE         ~ Cluster
    )
  )

data_iMNTB_vp_p4_to_p9 <- data_iMNTB_inProgress %>% select(-c(Dim.1:Dim.10))
data_iMNTB_vp_p4_to_p9 <-  merge_col_by_keys(data_iMNTB_vp_p4_to_p9,df,merge_col = "Latency",key_col1= "ID",key_col2 = "RMP")
data_iMNTB_vp_p4_to_p9 <- dplyr::rename(
  data_iMNTB_vp_p4_to_p9, Rinput = `Input Resistance`, Tau = `Tau Membrane`,
  `I thres.` = `Threshold Current`, `AP amp` = `AP Amplitude`, `AP HW` = `AP Halfwidth`,
  `AP thres.` = `Voltage Threshold`, `Max. dep.` = `Max DepolRate`,
  `Max. rep ` = `Max RepolRate`, Sag = `Sag 90mV`
)

# Re-map clusters for downstream plotting (optional)
data_iMNTB_vp_p4_to_p9 <- data_iMNTB_vp_p4_to_p9 %>%
  mutate(
    Cluster = dplyr::case_when(
      Cluster == 3 ~ 1,
      Cluster == 2 ~ 3,
      Cluster == 1 ~ 2,
      TRUE         ~ Cluster
    )
  )


# Example downstream violin plot calls:
if(1){
vp_imntb <- vp_by_var_stats(data_iMNTB_vp_p4_to_p9, cluster_col = "Cluster",
                            separate = FALSE, center_line = "mean", legend = FALSE)
vp_tent  <- vp_by_var_stats(data_contra_vp_p4_to_p9,   cluster_col = "Cluster",
                            separate = FALSE, center_line = "mean", legend = FALSE)
}

#### 11. Contra side INCLUDING P0 #############################################
# We keep P0 in (combined_all_projection), compute closest-centroid lines and 2D/3D plots
# using kmeans_plotly_age3() / kmeans_plotly_age3_2d().

combined_all_projection <- combined_all_projection %>%
  mutate(
    Age   = sub("_(iMNTB|TeNT|NonInjected)", "", ID),
    Group = sub(".*_",                       "", ID)
  )

closest_centroids_cells_euclidean <- kmeans_plotly_age3(
  data              = combined_all_projection,
  symbol_by         = "Firing Pattern",
  symbol_by_group   = "Group",
  color_by          = "Age",
  scale_data        = FALSE,
  pca               = FALSE,
  nstart            = 25,
  n_clusters       = 3,
  grid              = TRUE,
  distance_method   = "euclidean",
  top_n             = 5
)

# 2D projections: color/shape rules from grayRed version, dim pairs selectable
closest_centroids_cells_euclidean_pc1_pc2 <- kmeans_plotly_age3_2d(
  data              = combined_all_projection,
  symbol_by         = "Firing Pattern",
  symbol_by_group   = "Group",
  color_by          = "Age",
  scale_data        = FALSE,
  pca               = FALSE,
  nstart            = 25,
  n_clusters       = 3,
  grid              = TRUE,
  distance_method   = "euclidean",
  top_n             = 5,
  dim_pair          = c("PC1","PC2")
)

closest_centroids_cells_euclidean_pc1_pc3 <- kmeans_plotly_age3_2d(
  data              = combined_all_projection,
  symbol_by         = "Firing Pattern",
  symbol_by_group   = "Group",
  color_by          = "Age",
  scale_data        = FALSE,
  pca               = FALSE,
  nstart            = 25,
  n_clusters       = 3,
  grid              = TRUE,
  distance_method   = "euclidean",
  top_n             = 5,
  dim_pair          = c("PC1","PC3")
)

# Subset without P0 for Mahalanobis highlight examples (P4/P6/P9 only)
p4_to_p9_df <- combined_all_projection %>%
  dplyr::filter(Age %in% c("P4", "P6", "P9"))

closest_centroids_cells_mahal_pc1_pc2 <- kmeans_plotly_age3_2d(
  data              = p4_to_p9_df,
  symbol_by         = "Firing Pattern",
  symbol_by_group   = "Group",
  color_by          = "Age",
  scale_data        = FALSE,
  pca               = FALSE,
  nstart            = 25,
  n_clusters       = 3,
  grid              = TRUE,
  distance_method   = "mahalanobis",
  top_n             = 5,
  dim_pair          = c("PC1","PC2")
)

closest_centroids_cells_mahal_pc1_pc3 <- kmeans_plotly_age3_2d(
  data              = p4_to_p9_df,
  symbol_by         = "Firing Pattern",
  symbol_by_group   = "Group",
  color_by          = "Age",
  scale_data        = FALSE,
  pca               = FALSE,
  nstart            = 25,
  n_clusters       = 3,
  grid              = TRUE,
  distance_method   = "mahalanobis",
  top_n             = 5,
  dim_pair          = c("PC1","PC3")
)


#### 12. PERMANOVA + heatmaps #################################################
# We run PERMANOVA on the 3D PC space we just clustered/ellipsoid'ed:
#   - once using Mahalanobis distance
#   - once using Euclidean distance
# Then we visualize significance matrices using plot_permanova_heatmaps().

res_mahalanobis <- permanova_after_kmeans(
  km_out                 = result_3D_combined_all_projection,
  formula_rhs            = "Age * Group",
  n_pc                   = 3,
  distance               = "mahalanobis",
  robust                 = TRUE,   # optional robust covariance for Mahalanobis
  permutations           = 999,
  pairwise               = TRUE,
  pairwise_factor        = c("Age","Group"),
  p_adjust               = "BH",
  check_dispersion       = TRUE,
  recompute_cov_for_pairs = FALSE  # keep pooled/global covariance for pairwise
)

res_euclidean <- permanova_after_kmeans(
  km_out                 = result_3D_combined_all_projection,
  formula_rhs            = "Age * Group",
  n_pc                   = 3,
  distance               = "euclidean",
  robust                 = TRUE,
  permutations           = 999,
  pairwise               = TRUE,
  pairwise_factor        = c("Age","Group"),
  p_adjust               = "BH",
  check_dispersion       = TRUE,
  recompute_cov_for_pairs = FALSE
)

plots_mahal <- plot_permanova_heatmaps(
  res_mahalanobis,
  metric_label = "Mahalanobis"
)

plots_euc <- plot_permanova_heatmaps(
  res_euclidean,
  metric_label = "Euclidean"
)

# You can print them (ggplot objects):
print(plots_mahal$R2_heatmap)
print(plots_mahal$Significance_heatmap)
print(plots_euc$R2_heatmap)
print(plots_euc$Significance_heatmap)

# Save PERMANOVA heatmaps
save_figure(plots_mahal$R2_heatmap,           "PERMANOVA_R2_mahalanobis.pdf")
save_figure(plots_mahal$Significance_heatmap, "PERMANOVA_sig_mahalanobis.pdf")
save_figure(plots_euc$R2_heatmap,             "PERMANOVA_R2_euclidean.pdf")
save_figure(plots_euc$Significance_heatmap,   "PERMANOVA_sig_euclidean.pdf")

#### 13. Save analysis workspace snapshot ####################################
saveRDS(
  list(
    pc_scores_kmeans   = pc_scores_kmeans,
    projected_results  = projected_results,
    result_3D_age_p4_to_p9      = result_3D_age_p4_to_p9,
    result_3D_combined_all_projection = result_3D_combined_all_projection,
    res_mahalanobis    = res_mahalanobis,
    res_euclidean      = res_euclidean,
    closest_centroids_cells_euclidean = closest_centroids_cells_euclidean,
    closest_centroids_cells_euclidean_pc1_pc2 = closest_centroids_cells_euclidean_pc1_pc2,
    closest_centroids_cells_mahal_pc1_pc2     = closest_centroids_cells_mahal_pc1_pc2,
    closest_centroids_cells_euclidean_pc1_pc3 = closest_centroids_cells_euclidean_pc1_pc3,
    closest_centroids_cells_mahal_pc1_pc3     = closest_centroids_cells_mahal_pc1_pc3
  ),
  file = file.path(script_dir, "analysis_snapshot.rds")
)

message("Saved snapshot to analysis_snapshot.rds")


# End of procedures_reviewed.R ###############################################################################


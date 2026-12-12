# Run from the repository root after regenerating the snapshot.
raw <- read.csv("CSV_files/TeNT_Ephys_latency.csv", check.names = FALSE)
combined <- read.csv("CSV_files/Combined_projection_all_v2.csv", check.names = FALSE)
result <- readRDS("PCA_final/analysis_snapshot.rds")
cells <- raw[!is.na(raw$Latency), ]
features <- cells[, setdiff(names(cells), c("ID", "Cell_ID", "Firing_Pattern", "Depol_Block", "Spikes_200pA"))]
fit <- FactoMineR::PCA(features[cells$ID == "P9_iMNTB", ], ncp = 3, graph = FALSE)
expected <- predict(fit, features)$coord
aligned <- match(cells$Cell_ID, combined$`Cell ID`)
scores <- result$pc_scores_kmeans[cells$Cell_ID, ]
stopifnot(nrow(cells) == 118, !anyDuplicated(combined$`Cell ID`), !anyNA(aligned),
          all(combined$ID[aligned] == cells$ID),
          all(combined$`Firing Pattern`[aligned] == cells$Firing_Pattern),
          max(abs(expected - as.matrix(combined[aligned, 1:3]))) < 1e-8,
          max(abs(expected - as.matrix(scores[, 1:3]))) < 1e-8)

# Independent two-group R² from between-group and total sums of squares.
X <- as.matrix(combined[, c("PC1", "PC2", "PC3")])
group <- sub("_", ".", combined$ID)
set.seed(123)
S <- robustbase::covMcd(X)$cov
for (method in c("euclidean", "mahalanobis")) {
  table <- result[[paste0("res_", method)]]$pairwise
  precision <- if (method == "euclidean") diag(3) else solve(S)
  stopifnot(nrow(table) == choose(length(unique(group)), 2), !anyDuplicated(table$contrast),
            isTRUE(all.equal(table$p_adj, p.adjust(table$p, "BH"))))
  for (i in seq_len(nrow(table))) {
    labels <- strsplit(table$contrast[i], " vs ", fixed = TRUE)[[1]]
    a <- X[group == labels[1], , drop = FALSE]
    b <- X[group == labels[2], , drop = FALSE]
    z <- scale(rbind(a, b), center = TRUE, scale = FALSE)
    delta <- colMeans(a) - colMeans(b)
    between <- nrow(a) * nrow(b) / nrow(z) * drop(delta %*% precision %*% delta)
    total <- sum((z %*% precision) * z)
    stopifnot(table$n1[i] == nrow(a), table$n2[i] == nrow(b),
              abs(table$R2[i] - between / total) < 1e-9)
  }
}

centroids <- result$closest_centroids_cells_euclidean
stopifnot(centroids$distance_method == "euclidean")
for (label in names(centroids$topk_closest)) {
  rows <- which(combined$ID == label)
  distances <- sqrt(rowSums(scale(X[rows, , drop = FALSE], scale = FALSE)^2))
  top <- head(order(distances), 5)
  observed <- centroids$topk_closest[[label]]
  stopifnot(all(observed$CellID == combined$`Cell ID`[rows[top]]),
            max(abs(observed$Distance - distances[top])) < 1e-9)
}
cat("Verified 118 cell identities and PC scores, both pairwise tables, and 3D Euclidean nearest cells.\n")

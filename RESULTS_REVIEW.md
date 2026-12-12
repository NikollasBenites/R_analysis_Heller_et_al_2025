# Results review

Reviewed the active scripts, all six bundled CSVs, the tracked R snapshot at `ba1deca`, and regenerated figures using R 4.4.3. The repository contains no manuscript panels, captions or published tables. The comparisons below concern the repository outputs. The archived scripts under `deprecated/` were outside the active run.

## Cell identity and cohort membership

Before correction, 163 of the 171 identifiers in the combined projection occurred in the 189-row raw electrophysiology table. Among those 163, 124 disagreed on age/condition and 78 on firing pattern. Comparing just the group totals concealed these discrepancies.

All 118 P4, P6 and P9 rows have complete latency data. An independent PCA fit to the 19 P9 iMNTB controls gave exactly one match per raw cell across all 171 projected rows using PC1–PC3 with an absolute tolerance of 1e-8. The largest discrepancy was below 3e-11. All 118 matched on condition and firing pattern, and **every matched row carried a different cell ID**. The corrected CSV replaces those 118 identifiers and preserves all coordinates, group labels and firing patterns. This correction changes the names attached to points and nearest-cell tables. It has no effect on the group-level permutation statistics.

**P2 requires the original recording records.** Eight projected IDs are absent from the raw table. Four are labeled NonInjected and four iMNTB. Ten additional IDs occur under a different condition. Six labeled TeNT occur under NonInjected, two labeled NonInjected occur under iMNTB, and two labeled iMNTB occur under TeNT. The raw table lacks the latency needed to repeat the 11-feature projection for the early ages. The driver flags the conflicts and retains the supplied P2 assignments. P2 nearest-cell labels and contrasts involving P2 remain provisional.

The two violin cohorts each have 59 cells. The TeNT table matches raw records by cell ID. Each iMNTB row has a unique raw match on condition and RMP, with concordant input resistance. Each cohort produces 11 feature tests. Tied values generate Wilcoxon warnings and R uses its asymptotic approximation for those comparisons. These statistics compare features across clusters derived from physiology and should be read as descriptive. The separate 36-row score export has no cell IDs. Its cluster numbers alone cannot establish a cell-by-cell correspondence between analyses.

## PCA, centroids and figures

- The old helper standardized new observations with the sample SD while FactoMineR fitted the controls with a population SD. For 19 controls this shrank all 99 non-reference projections by a factor of √(18/19), about 2.67%. Predicting with the fitted model now places controls and new cells on the same scale. The corrected 118-row score table agrees with the independent combined export.
- Positional renaming assigned incorrect feature labels to PCA loadings. For example, the column labeled RMP contained threshold current. Features now retain their identities by source name. The snapshot indexes the 118-row score table by recording ID.
- The 3D result saved as Euclidean used Mahalanobis distance. The Euclidean result now ranks cells by ordinary distance, and the Mahalanobis distance fields report distances in place of squared distances. The 95% inclusion checks still use squared distances and chi-square cutoffs. The 2D views display a projection of the **3D** nearest-cell ranking.
- The inner 3D shell in the nearest-cell figure used 0.2 SD despite the documented 1 SD. It now uses 1 SD. The 1 SD and 2 SD display shells are distinct from the 95% inclusion calculation.
- The script now requests three clusters explicitly in all seven calls. Previously, unattended runs could fall back to two, including in the 2D helper even when an external caller supplied three to the other prompts.
- The scree plot uses all 11 reference dimensions. Both PC1–PC3 nearest-cell views are saved alongside the PC1–PC2 views. All four heatmap filenames match their PDF format. Each heatmap has 132 off-diagonal tiles representing 66 mirrored contrasts. Asterisks encode effect-size thresholds conditional on BH-adjusted p < 0.05.

## PERMANOVA results

The original pairwise Mahalanobis implementation estimated covariance anew for each pair even when the driver requested the global estimate. The corrected calculation uses one robust covariance estimated from all 171 PC triplets. The whitening operation also keeps coordinates in covariance order. Each revised pairwise R² was independently checked from between-group and total sums of squares.

| Result on supplied group assignments | Original | Revised |
|---|---:|---:|
| Euclidean contrasts with BH-adjusted p < 0.05 | 61 / 66 | 61 / 66 |
| Mahalanobis contrasts with BH-adjusted p < 0.05 | 53 / 66 | 62 / 66 |
| Euclidean age × condition interaction p | 0.232 | 0.232 |
| Mahalanobis age × condition interaction p | 0.090 | 0.090 |

The marginal interaction tests use 999 permutations. The design has 12 observed age/condition combinations and several empty combinations. The reported interaction p-values do not test separate age and condition main effects. Dispersion-test p-values are 0.082 for Euclidean and 0.124 for Mahalanobis. The scripts permute cells without animal-level blocking. The bundled tables provide no explicit animal identifier with which to verify independence or recompute an animal-blocked analysis.

| Mahalanobis contrast crossing the 0.05 threshold | Original adjusted p | Revised adjusted p |
|---|---:|---:|
| P0 NonInjected vs P1 NonInjected | 0.2183 | 0.0429 |
| P1 NonInjected vs P2 TeNT | 0.0813 | 0.0042 |
| P2 iMNTB vs P0 NonInjected | 0.0868 | 0.0042 |
| P2 iMNTB vs P1 NonInjected | 0.1100 | 0.0200 |
| P2 iMNTB vs P4 TeNT | 0.1214 | 0.0122 |
| P2 iMNTB vs P6 TeNT | 0.1212 | 0.0433 |
| P2 NonInjected vs P2 TeNT | 0.3960 | 0.0091 |
| P2 NonInjected vs P3 NonInjected | 0.1100 | 0.0053 |
| P3 NonInjected vs P6 TeNT | 0.0599 | 0.0042 |

## Reproduce the checks

From the repository root, run the driver followed by the independent result checks.

```sh
Rscript --vanilla PCA_final/procedures_reviewed.R
Rscript --vanilla PCA_final/check_results.R
```

The checks verify raw-cell matches and PC scores, sample sizes and R² for all 132 metric-specific contrasts, BH adjustment, and the 3D Euclidean nearest-cell tables. The original snapshot and inputs remain available at commit `ba1deca`.

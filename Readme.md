# Invariant Coordinate Selection: An Overview and Recent Developments

This repository contains the R code to reproduce the illustrative examples and figures of the paper:

Archimbaud, A., Nordhausen, K. and Ruiz, A.M. (2026): Invariant Coordinate Selection: An Overview and Recent Developments. Under review.


# Reproduce results

The main code files, written in R, are in the folder **scripts**:

| Script | Content | Output | Figure in the paper |
|---|---|---|---|
| `run_illustrative_examples.R` | Whitening vs PCA (simulated bivariate normal data) | `figures/whitenpca.pdf` | Figure 1 |
| | Structure revealed by ICS vs whitening and PCA (simulated four-variate data) | `figures/Structure.pdf` | Figure 3 |
| | ICS as an ICA method: COV-COV4 (FOBI) vs COV-MLC | `figures/ica_example.pdf` | Figure 6 |
| `run_clustering_crabs_biplot.R` | *crabs* data: screeplots and biplots for ICS (TCOV2-COV) and PCA | `figures/crabs_ics_pca_biplots.pdf` | Figure 4 |
| `run_clustering_crabs.R` | *crabs* data: tandem clustering (k-means) on ICS and PCA components and Adjusted Rand Index reported in Section 3.2; same figure with scatterplots instead of biplots | `figures/crabs_ics_pca.pdf` | – |
| `run_outlier_detection_HTP.R` | Outlier detection on the *HTP* data: ICS (COV-COV4 and COV4-COV), Mahalanobis distance, robust Mahalanobis distance (MCD), ROBPCA | `figures/HTP_outliers.pdf` | Figure 5 |


In addition in the folder **figures** all ready figures are provided as pdfs.


# Authors
Aurore Archimbaud, Klaus Nordhausen and Anne M. Ruiz

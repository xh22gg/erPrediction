#' erPrediction: Predict estrogen receptor status from gene expression
#'
#' A regularised logistic regression model (elastic net) that predicts the
#' estrogen receptor (ER) status of breast tumours from METABRIC-compatible
#' mRNA expression z-scores.
#'
#' The package provides functions to train the model ([fit_er_models()]),
#' predict ER status for single samples or whole batches ([predict_er()]),
#' evaluate performance with ROC/PRC curves, bootstrap confidence intervals
#' and SHAP-based interpretation ([evaluate_er_models()], [test_metrics()],
#' [explain_model()]), and write a performance report ([write_er_report()]).
#'
#' Small example data sets are shipped in `inst/extdata`:
#' `example_compact.csv` (five-gene expression input), `example_labeled.csv`
#' (five-gene expression with true IHC status for evaluation) and
#' `er_compact.rds` (a fitted five-gene model).
#'
#' @keywords internal
#' @importFrom stats plogis quantile sd rank coef median runif setNames
#' @importFrom grDevices png dev.off hcl.colors adjustcolor colorRampPalette
#' @importFrom graphics abline axis barplot image legend lines mtext par points text
#' @importFrom utils write.csv read.csv head tail
"_PACKAGE"

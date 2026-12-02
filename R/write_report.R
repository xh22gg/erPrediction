#' Write a model performance report
#'
#' Writes a Markdown report (`model_report.md`) summarising the ER models,
#' the selected gene panel, the test metrics and the paired-bootstrap
#' comparison of the compact and full models. The report links to the figures
#' and tables produced by [evaluate_er_models()] in the same directory.
#'
#' @param output_dir A directory containing the outputs of
#'   [evaluate_er_models()] (in particular `paired_bootstrap.csv`).
#' @param models A named list of fitted ER model objects containing at least a
#'   `compact` element.
#' @param metrics A metrics data.frame as returned by
#'   [evaluate_er_models()].
#' @param n_train An integer, the number of training patients.
#'
#' @return Invisibly, the path to the written report file.
#'
#' @examples
#' \dontrun{
#' model <- readRDS(system.file("extdata", "er_compact.rds",
#'                              package = "erPrediction", mustWork = TRUE))
#' lab <- read.csv(system.file("extdata", "example_labeled.csv",
#'                             package = "erPrediction", mustWork = TRUE))
#' x <- as.matrix(lab[, model$features])
#' y <- as.integer(lab$er_status == "Positive")
#' out <- tempfile("er_report_"); dir.create(out)
#' metrics <- evaluate_er_models(list(full = model, compact = model),
#'                               x, y, lab$patient_id, out)
#' write_er_report(out, list(full = model, compact = model), metrics, n_train = 120)
#' }
#'
#' @export
write_er_report <- function(output_dir, models, metrics, n_train) {
  compact <- models$compact
  rows <- apply(metrics, 1, function(row) {
    values <- as.numeric(row[c("auroc", "average_precision", "accuracy", "sensitivity", "specificity")])
    sprintf("| %s | %.3f | %.3f | %.3f | %.3f | %.3f |",
            row["model"], values[1], values[2], values[3], values[4], values[5])
  })
  bootstrap_file <- file.path(output_dir, "paired_bootstrap.csv")
  comparison <- if (file.exists(bootstrap_file)) {
    delta <- read.csv(bootstrap_file)
    auc <- delta[delta$metric == "auroc" & delta$comparison == "compact_minus_full", ]
    if (nrow(auc)) sprintf("Compact minus full AUROC: %+.3f (paired bootstrap 95%% CI [%+.3f, %+.3f]).",
                            auc$estimate, auc$lower_95, auc$upper_95) else ""
  } else {
    ""
  }
  report <- c(
    "# METABRIC | ER status prediction", "",
    sprintf("IHC endpoint. Stratified split: %d training patients and %d test patients (%d ER-positive).",
            n_train, metrics$n_test[1], metrics$n_positive[1]), "",
    "Both models use binomial elastic net. In each of five training folds, genes are ranked by absolute association with IHC status. Mean validation AUROC selects hyperparameters, with the one-standard-error rule favoring a smaller compact panel. Thresholds maximize balanced accuracy on training out-of-fold predictions.", "",
    sprintf("The compact fit uses %s. Alpha is %g, lambda/lambda_max is %g, and the probability threshold is %.3f.",
            paste(compact$features, collapse = ", "), compact$metadata$alpha,
            compact$metadata$lambda_ratio, compact$threshold), "",
    "| Model | AUROC | AP | Accuracy | Sensitivity | Specificity |",
    "|---|---:|---:|---:|---:|---:|", rows, "",
    comparison, "",
    "![ROC and precision-recall](roc_pr.png)", "",
    "![Confusion matrices](confusion_matrices.png)", "",
    "SHAP contributions use training feature means as background and are additive on the ER-positive log-odds scale.", "",
    "![Feature importance](feature_importance.png)", "",
    "![Full model SHAP](shap_summary_full.png)", "",
    "![Compact model SHAP](shap_summary_compact.png)", "",
    "![Compact model case explanations](compact_local_shap.png)", "",
    "Performance was measured on an internal METABRIC split. Prediction requires compatible mRNA expression z-scores.", "",
    "[Test metrics](test_metrics.csv) | [Gene importance](feature_importance.csv) | [Usage](../README.md)"
  )
  path <- file.path(output_dir, "model_report.md")
  writeLines(report, path)
  invisible(path)
}

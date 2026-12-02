#' ROC and precision-recall curve points
#'
#' Internal helper computing recall, false-positive rate and precision at the
#' observed probability cut-offs.
#'
#' @param y Integer vector of 0/1 labels.
#' @param prob Numeric vector of predicted probabilities.
#' @return A data.frame with columns `recall`, `fpr` and `precision`.
#' @noRd
curve_points <- function(y, prob) {
  rows <- order(prob, decreasing = TRUE)
  last <- which(!duplicated(prob[rows], fromLast = TRUE))
  tp <- cumsum(y[rows])[last]
  fp <- last - tp
  data.frame(recall = c(0, tp / sum(y)), fpr = c(0, fp / sum(1 - y)),
             precision = c(1, tp / last))
}

#' Classification performance metrics
#'
#' Computes discrimination and calibration-free classification metrics for a
#' vector of ER-positive probabilities: AUROC, average precision (AUPRC),
#' accuracy, sensitivity, specificity, balanced accuracy and precision, plus
#' the confusion-matrix counts.
#'
#' @param y An integer vector of 0/1 labels (1 = ER positive).
#' @param prob A numeric vector of ER-positive probabilities.
#' @param threshold A probability threshold; predictions at or above it are
#'   classified as positive.
#'
#' @return A named numeric vector with elements `auroc`, `average_precision`,
#'   `accuracy`, `sensitivity`, `specificity`, `balanced_accuracy`,
#'   `precision`, `tp`, `tn`, `fp` and `fn`.
#'
#' @examples
#' y <- c(1, 1, 0, 0, 1, 0)
#' p <- c(0.9, 0.7, 0.2, 0.1, 0.6, 0.3)
#' test_metrics(y, p, threshold = 0.5)
#'
#' @export
test_metrics <- function(y, prob, threshold) {
  curve <- curve_points(y, prob)
  pred <- prob >= threshold
  tp <- sum(pred & y == 1)
  tn <- sum(!pred & y == 0)
  fp <- sum(pred & y == 0)
  fn <- sum(!pred & y == 1)
  sensitivity <- tp / (tp + fn)
  specificity <- tn / (tn + fp)
  c(auroc = sum(diff(curve$fpr) * (head(curve$recall, -1) + tail(curve$recall, -1)) / 2),
    average_precision = sum(diff(curve$recall) * tail(curve$precision, -1)),
    accuracy = mean(pred == y), sensitivity = sensitivity, specificity = specificity,
    balanced_accuracy = (sensitivity + specificity) / 2,
    precision = if (tp + fp > 0) tp / (tp + fp) else NA_real_,
    tp = tp, tn = tn, fp = fp, fn = fn)
}

#' Paired bootstrap comparison of two models
#'
#' Internal helper comparing AUROC, average precision and balanced accuracy
#' between a full and a compact model with a stratified paired bootstrap.
#'
#' @param y Integer vector of 0/1 labels.
#' @param prob Named list of probability vectors.
#' @param threshold Named vector of thresholds.
#' @param metrics Named list of `test_metrics()` results.
#' @param draws Number of bootstrap replications.
#' @return A data.frame of estimates and 95% confidence intervals.
#' @noRd
paired_bootstrap <- function(y, prob, threshold, metrics, draws = 2000L) {
  set.seed(21527L)
  strata <- split(seq_along(y), factor(y, levels = c(1, 0)))
  keys <- c("auroc", "average_precision", "balanced_accuracy")
  compare <- function(full, compact) cbind(full, compact, compact_minus_full = compact - full)
  point <- compare(metrics$full[keys], metrics$compact[keys])
  samples <- replicate(draws, {
    rows <- unlist(lapply(strata, function(i) i[sample.int(length(i), replace = TRUE)]),
                   use.names = FALSE)
    full <- test_metrics(y[rows], prob$full[rows], threshold[["full"]])
    compact <- test_metrics(y[rows], prob$compact[rows], threshold[["compact"]])
    as.vector(compare(full[keys], compact[keys]))
  })
  ci <- t(apply(samples, 1, quantile, c(.025, .975)))
  data.frame(expand.grid(metric = keys, comparison = colnames(point)), estimate = as.vector(point),
             lower_95 = ci[, 1], upper_95 = ci[, 2], bootstrap_draws = draws)
}

#' SHAP values for an ER model
#'
#' Computes exact marginal SHAP values for a linear ER model. Because the
#' model is linear on the log-odds scale, each gene's contribution is its
#' coefficient times the deviation of the sample's expression from the
#' training mean, and contributions are additive with the model prediction.
#'
#' @param model A fitted ER model object (with `features`, `coefficients`,
#'   `intercept` and `training_means`).
#' @param x A numeric matrix of expression z-scores (samples x genes).
#'
#' @return A list with components `shap` (a matrix of SHAP contributions),
#'   `eta` (log-odds predictions), `baseline` (expected log-odds),
#'   `importance` (a ranked data.frame of gene importance) and `error`
#'   (maximum additivity error).
#'
#' @examples
#' set.seed(215)
#' x <- matrix(rnorm(60 * 20), nrow = 60,
#'             dimnames = list(NULL, paste0("g", 1:20)))
#' y <- rep(c(0, 1), each = 30)
#' folds <- c(rep(1:5, length.out = 30), rep(1:5, length.out = 30))
#' fit <- fit_er_models(x, y, folds)
#' explanation <- explain_model(fit$compact, x)
#' head(explanation$importance)
#'
#' @export
explain_model <- function(model, x) {
  genes <- model$features
  values <- x[, genes, drop = FALSE]
  beta <- model$coefficients[genes]
  mu <- model$training_means[genes]
  baseline <- model$intercept + sum(beta * mu)
  shap <- sweep(sweep(values, 2, mu, "-"), 2, beta, "*")
  eta <- er_log_odds(model, values)
  impact <- colMeans(abs(shap))
  i <- order(-impact, genes)
  importance <- data.frame(rank = seq_along(i), gene = genes[i], mean_abs_shap = impact[i],
                           coefficient = beta[i], training_mean = mu[i], row.names = NULL)
  list(shap = shap, eta = eta, baseline = baseline, importance = importance,
       error = max(abs(eta - (baseline + rowSums(shap)))))
}

#' Representative local SHAP examples
#'
#' Internal helper picking one correctly classified and one misclassified
#' sample and returning their per-gene SHAP contributions.
#'
#' @param explanation Output of `explain_model()`.
#' @param x Numeric matrix of expression values.
#' @param y Integer vector of labels.
#' @param ids Sample identifiers.
#' @param prob Predicted probabilities.
#' @param pred Predicted labels.
#' @return A data.frame of local explanations.
#' @noRd
local_examples <- function(explanation, x, y, ids, prob, pred) {
  groups <- list(correct = which(pred == y), error = which(pred != y))
  cases <- lapply(names(groups), function(group) {
    rows <- groups[[group]]
    if (!length(rows)) return(NULL)
    error <- abs(y[rows] - prob[rows])
    i <- rows[order(abs(error - median(error)), ids[rows])[1]]
    shap <- explanation$shap[i, ]
    genes <- names(shap)[order(-abs(shap), names(shap))]
    data.frame(example = group, patient_id = ids[i], observed = y[i], predicted = pred[i],
               probability_positive = prob[i], baseline_log_odds = explanation$baseline,
               predicted_log_odds = explanation$eta[i], gene = genes,
               expression = as.numeric(x[i, genes]), shap_log_odds = unname(shap[genes]))
  })
  do.call(rbind, cases)
}

#' Plot evaluation results
#'
#' Internal helper drawing ROC/PR curves, confusion matrices, feature
#' importance, SHAP summaries and local case explanations to PNG files.
#'
#' @param y Integer vector of labels.
#' @param prob Named list of probability vectors.
#' @param scores Test metrics data.frame.
#' @param explanations Named list of `explain_model()` results.
#' @param x Numeric matrix of expression values.
#' @param local Local explanation data.frame.
#' @param output_dir Output directory.
#' @return Invisibly `NULL`.
#' @noRd
plot_results <- function(y, prob, scores, explanations, x, local, output_dir) {
  colors <- c(full = "#176D70", compact = "#A7452A")
  labels <- c(full = "Full", compact = "Compact")
  signed_shap_colors <- colors
  colors <- colors[names(prob)]
  labels <- labels[names(prob)]
  png_file <- function(name, width = 1600, height = 850) {
    png(file.path(output_dir, name), width = width, height = height, res = 150)
  }
  curves <- lapply(prob, function(p) curve_points(y, p))

  png_file("roc_pr.png")
  par(mfrow = c(1, 2))
  plot(0:1, 0:1, type = "n", main = "ROC", xlab = "False-positive rate", ylab = "Sensitivity")
  abline(0, 1, lty = 3, col = "grey50")
  for (name in names(curves)) lines(curves[[name]]$fpr, curves[[name]]$recall, col = colors[name], lwd = 2)
  legend("bottomright", sprintf("%s  %.3f", labels, scores$auroc), col = colors, lwd = 2, bty = "n")
  plot(0:1, 0:1, type = "n", main = "Precision-recall", xlab = "Recall", ylab = "Precision")
  abline(h = mean(y), lty = 3, col = "grey50")
  for (name in names(curves)) lines(curves[[name]]$recall, curves[[name]]$precision,
                                    type = "S", col = colors[name], lwd = 2)
  legend("bottomleft", sprintf("%s  AP %.3f", labels, scores$average_precision),
         col = colors, lwd = 2, bty = "n")
  dev.off()

  png_file("confusion_matrices.png")
  par(mfrow = c(1, 2), mar = c(5, 6.5, 4, 1.5))
  if (length(prob) == 1L) par(mfrow = c(1, 1))
  for (name in names(prob)) {
    m <- scores[scores$model == name, ]
    values <- matrix(c(m$tn, m$fp, m$fn, m$tp), 2)
    image(1:2, 1:2, values, axes = FALSE, col = hcl.colors(12, "Blues", rev = TRUE),
          xlab = "Predicted ER status", ylab = "",
          main = sprintf("%s | threshold %.3f", labels[name], m$threshold), asp = 1)
    axis(1, 1:2, c("Negative", "Positive"))
    axis(2, 1:2, c("Negative", "Positive"), las = 1)
    mtext("Observed IHC status", side = 2, line = 4.8)
    text(rep(1:2, 2), rep(1:2, each = 2), values, font = 2, cex = 1.4,
         col = ifelse(values > max(values) / 2, "white", "black"))
  }
  dev.off()

  png_file("feature_importance.png")
  par(mfrow = c(1, 2), mar = c(4.3, 5.5, 3, 1))
  if (length(prob) == 1L) par(mfrow = c(1, 1))
  maximum <- max(vapply(explanations, function(e) max(e$importance$mean_abs_shap), numeric(1)))
  for (name in names(explanations)) {
    d <- head(explanations[[name]]$importance, 12)
    barplot(rev(d$mean_abs_shap), names.arg = rev(toupper(d$gene)), horiz = TRUE, las = 1,
            border = NA, col = colors[name], xlim = c(0, maximum * 1.08), main = labels[name],
            xlab = "Mean absolute SHAP (log-odds)")
  }
  dev.off()

  palette <- colorRampPalette(c("#28649B", "#CDD1D7", "#A83330"))(100)
  for (name in names(explanations)) {
    e <- explanations[[name]]
    genes <- rev(head(e$importance$gene, 12))
    png_file(paste0("shap_summary_", name, ".png"), 1300, 950)
    par(mar = c(5.3, 5.7, 3, 1))
    plot(NA, xlim = range(c(0, e$shap[, genes])), ylim = c(0.5, length(genes) + 0.5),
         yaxt = "n", ylab = "", xlab = "SHAP contribution to ER-positive log-odds",
         main = paste(labels[name], "model | Test-set SHAP"))
    abline(v = 0, col = "grey55", lty = 3)
    axis(2, seq_along(genes), toupper(genes), las = 1)
    for (j in seq_along(genes)) {
      gene <- genes[j]
      expression_rank <- rank(x[, gene]) / nrow(x)
      points(e$shap[, gene], j + runif(nrow(x), -.25, .25), pch = 16, cex = .52,
             col = adjustcolor(palette[ceiling(100 * expression_rank)], alpha.f = .55))
    }
    mtext("Relative expression: blue = low, red = high", side = 1, line = 4.2, cex = .85)
    dev.off()
  }

  if (is.null(local)) return(invisible(NULL))
  colors <- signed_shap_colors
  png_file("compact_local_shap.png")
  par(mfrow = c(1, 2), mar = c(4.3, 5.5, 4.2, 1))
  for (group in unique(local$example)) {
    d <- local[local$example == group, ]
    v <- rev(d$shap_log_odds)
    barplot(v, names.arg = rev(toupper(d$gene)), horiz = TRUE, las = 1, border = NA,
            col = ifelse(v >= 0, colors["full"], colors["compact"]), xlim = range(c(0, v)) * 1.15,
            xlab = "SHAP contribution to log-odds", main = paste(group, "| Patient", d$patient_id[1]))
    abline(v = 0, col = "grey45")
    mtext(sprintf("Observed %s | P(ER+) %.3f", ifelse(d$observed[1], "ER+", "ER-"),
                  d$probability_positive[1]), line = .3)
  }
  dev.off()
}

#' Evaluate ER models on a test set
#'
#' Computes test-set performance for one or more fitted ER models, writes
#' metrics, predictions, bootstrap comparisons, SHAP values and diagnostic
#' figures to `output_dir`, and returns the metrics table.
#'
#' The function writes `test_metrics.csv`, `test_predictions.csv`,
#' `paired_bootstrap.csv`, `cv_tuning.csv`, `feature_importance.csv`,
#' `shap_additivity.csv`, `compact_local_shap.csv` and several PNG figures.
#'
#' @param models A named list of fitted ER model objects (for example
#'   `list(full = fit$full, compact = fit$compact)`).
#' @param x A numeric matrix of expression z-scores for the test samples, with
#'   gene symbols as column names.
#' @param y An integer vector of 0/1 labels for the test samples.
#' @param ids A character vector of sample identifiers.
#' @param output_dir A directory in which to write the results.
#'
#' @return A data.frame with one row per model and the columns produced by
#'   [test_metrics()] plus `model`, `n_test`, `n_positive`, `n_negative`,
#'   `prevalence_positive` and `threshold`.
#'
#' @examples
#' \dontrun{
#' model <- readRDS(system.file("extdata", "er_compact.rds",
#'                              package = "erPrediction", mustWork = TRUE))
#' lab <- read.csv(system.file("extdata", "example_labeled.csv",
#'                             package = "erPrediction", mustWork = TRUE))
#' x <- as.matrix(lab[, model$features])
#' y <- as.integer(lab$er_status == "Positive")
#' evaluate_er_models(list(full = model, compact = model), x, y, lab$patient_id, tempdir())
#' }
#'
#' @export
evaluate_er_models <- function(models, x, y, ids, output_dir) {
  save_csv <- function(data, file) write.csv(data, file.path(output_dir, file), row.names = FALSE)
  prob <- lapply(models, predict_er, newdata = as.data.frame(x), type = "prob")
  threshold <- vapply(models, function(m) m$threshold, numeric(1))
  scores <- Map(function(p, cut) test_metrics(y, p, cut), prob, threshold)
  metrics <- data.frame(model = names(models), n_test = length(y), n_positive = sum(y),
                        n_negative = sum(1 - y), prevalence_positive = mean(y), threshold,
                        do.call(rbind, scores))
  save_csv(metrics, "test_metrics.csv")

  predictions <- data.frame(patient_id = ids, observed = y)
  for (name in names(models)) {
    predictions[[paste0(name, "_probability_positive")]] <- prob[[name]]
    predictions[[paste0(name, "_class")]] <- as.integer(prob[[name]] >= threshold[name])
  }
  save_csv(predictions, "test_predictions.csv")
  if (all(c("full", "compact") %in% names(models))) {
  save_csv(paired_bootstrap(y, prob, threshold, scores), "paired_bootstrap.csv")
  }

  explanations <- lapply(models, explain_model, x = x)
  importance <- Map(function(e, name) data.frame(model = name, e$importance),
                    explanations, names(models))
  save_csv(do.call(rbind, importance), "feature_importance.csv")
  save_csv(data.frame(model = names(models), scale = "ER-positive log-odds",
                      background = "training feature means", n_checked = length(y),
                      baseline_log_odds = vapply(explanations, function(e) e$baseline, numeric(1)),
                      max_abs_error = vapply(explanations, function(e) e$error, numeric(1))),
           "shap_additivity.csv")
  local <- NULL
  if ("compact" %in% names(models)) {
  local <- local_examples(explanations$compact, x, y, ids, prob$compact, predictions$compact_class)
  save_csv(local, "compact_local_shap.csv")
  }

  tuning_rows <- do.call(rbind, lapply(names(models), function(name) {
    meta <- models[[name]]$metadata
    if (is.null(meta)) return(NULL)
    data.frame(model = name, n_features = meta$n_features, alpha = meta$alpha,
               lambda_ratio = meta$lambda_ratio, mean_auc = meta$mean_auc,
               se_auc = meta$se_auc, lambda = meta$lambda, n_nonzero = meta$n_nonzero,
               stringsAsFactors = FALSE)
  }))
  if (!is.null(tuning_rows) && nrow(tuning_rows)) save_csv(tuning_rows, "cv_tuning.csv")

  plot_results(y, prob, metrics, explanations, x, local, output_dir)
  metrics
}

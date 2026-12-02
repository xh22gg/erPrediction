#' Standardised gene association scores
#'
#' Internal helper computing the standardised association between each gene
#' and the binary label.
#'
#' @param x Numeric matrix of expression values.
#' @param y Integer vector of 0/1 labels.
#' @return Named numeric vector of gene scores.
#' @noRd
gene_scores <- function(x, y) {
  centered <- sweep(x, 2, colMeans(x), "-")
  scales <- sqrt(colMeans(centered^2))
  scales[scales == 0] <- 1
  drop(crossprod(sweep(centered, 2, scales, "/"), y - mean(y))) / nrow(x)
}

#' Select the top-ranked genes
#'
#' Internal helper returning column indices of the highest absolute scores.
#'
#' @param x Numeric matrix of expression values.
#' @param scores Named numeric vector of gene scores.
#' @param size Number of genes to keep.
#' @return Integer vector of column indices.
#' @noRd
select_genes <- function(x, scores, size) {
  if (size == ncol(x)) return(seq_len(size))
  head(order(-abs(scores), colnames(x), method = "radix"), size)
}

#' Fit a path of elastic-net logistic models
#'
#' Internal helper returning coefficients along a sequence of lambda values.
#'
#' @param x Numeric matrix of expression values.
#' @param y Integer vector of 0/1 labels.
#' @param scores Named numeric vector of gene scores.
#' @param alpha Elastic-net mixing parameter.
#' @param ratios Numeric vector of lambda/lambda-max ratios.
#' @return A list with `beta` (coefficient matrix) and `lambdas`.
#' @noRd
elastic_net_path <- function(x, y, scores, alpha, ratios) {
  lambda_max <- max(abs(scores)) / alpha
  lambdas <- ratios * lambda_max
  fit <- glmnet::glmnet(x, y, family = "binomial", alpha = alpha,
                        lambda = c(lambda_max, lambdas))
  list(beta = as.matrix(coef(fit, s = lambdas)), lambdas = lambdas)
}

#' Fold AUROC
#'
#' Internal helper computing the area under the ROC curve.
#'
#' @param y Integer vector of 0/1 labels.
#' @param probability Numeric vector of predicted probabilities.
#' @return A numeric AUROC.
#' @noRd
fold_auc <- function(y, probability) {
  n_pos <- sum(y)
  n_neg <- length(y) - n_pos
  (sum(rank(probability)[y == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

#' Balanced-accuracy threshold
#'
#' Internal helper choosing the probability threshold that maximises balanced
#' accuracy; ties are broken towards 0.5.
#'
#' @param y Integer vector of 0/1 labels.
#' @param probability Numeric vector of predicted probabilities.
#' @return A numeric threshold.
#' @noRd
balanced_threshold <- function(y, probability) {
  rows <- order(probability, decreasing = TRUE)
  scores <- probability[rows]
  last <- which(!duplicated(scores, fromLast = TRUE))
  tp <- cumsum(y[rows])[last]
  fp <- last - tp
  n_pos <- sum(y)
  n_neg <- length(y) - n_pos
  quality <- tp * n_neg + (n_neg - fp) * n_pos
  thresholds <- scores[last]
  if (scores[1] < 1) {
    thresholds <- c(thresholds, 1)
    quality <- c(quality, n_pos * n_neg)
  }
  thresholds[order(-quality, abs(thresholds - 0.5), -thresholds)[1]]
}

#' Fit elastic-net ER classification models
#'
#' Trains regularised logistic regression models with [glmnet::glmnet()]:
#' a `"full"` model using all genes and a `"compact"` model using a small gene
#' panel. Hyperparameters (alpha, lambda ratio and panel size) are selected by
#' five-fold cross-validated mean AUROC within the supplied folds, and the
#' compact panel is chosen with the one-standard-error rule.
#'
#' @param x A numeric matrix of expression z-scores (samples x genes), with
#'   gene symbols as column names and samples as rows.
#' @param y An integer vector of 0/1 labels (1 = ER positive), one per row of
#'   `x`.
#' @param fold_id An integer vector assigning each sample to a cross-validation
#'   fold (values 1 to 5).
#'
#' @return A list with components:
#'   \describe{
#'     \item{full}{A model object using all genes.}
#'     \item{compact}{A model object using the selected small gene panel.}
#'     \item{tuning}{A data.frame of cross-validation results.}
#'     \item{oof}{A data.frame of out-of-fold predictions.}
#'   }
#'   Each model object contains `features`, `coefficients`, `intercept`,
#'   `threshold`, `training_means` and `metadata`.
#'
#' @examples
#' set.seed(215)
#' x <- matrix(rnorm(80 * 25), nrow = 80,
#'             dimnames = list(NULL, paste0("g", 1:25)))
#' y <- rep(c(0, 1), each = 40)
#' folds <- c(rep(1:5, length.out = 40), rep(1:5, length.out = 40))
#' fit <- fit_er_models(x, y, folds)
#' names(fit)
#' fit$compact$features
#'
#' @export
fit_er_models <- function(x, y, fold_id) {
  if (ncol(x) <= 5L) {
    stop("Training full and compact models requires at least 6 gene columns.", call. = FALSE)
  }
  sizes <- unique(c(ncol(x), pmin(c(5L, 10L, 15L), ncol(x))))
  alphas <- c(0.25, 0.75)
  ratios <- c(0.20, 0.07, 0.025, 0.01)
  tuning <- expand.grid(lambda_ratio = ratios, alpha = alphas, n_features = sizes)
  tuning$model <- ifelse(tuning$n_features == ncol(x), "full", "compact")
  oof <- matrix(NA_real_, nrow(x), nrow(tuning))

  for (fold in 1:5) {
    valid <- fold_id == fold
    x_fit <- x[!valid, , drop = FALSE]
    y_fit <- y[!valid]
    scores <- gene_scores(x_fit, y_fit)
    for (size in sizes) {
      cols <- select_genes(x_fit, scores, size)
      for (alpha in alphas) {
        ids <- which(tuning$n_features == size & tuning$alpha == alpha)
        path <- elastic_net_path(x_fit[, cols, drop = FALSE], y_fit, scores[cols], alpha, ratios)
        eta <- x[valid, cols, drop = FALSE] %*% path$beta[-1, , drop = FALSE]
        oof[valid, ids] <- plogis(sweep(eta, 2, path$beta[1, ], "+"))
      }
    }
  }

  auc <- sapply(1:5, function(fold) {
    valid <- fold_id == fold
    apply(oof[valid, , drop = FALSE], 2, function(p) fold_auc(y[valid], p))
  })
  colnames(auc) <- paste0("auc_fold_", 1:5)
  tuning <- cbind(tuning, mean_auc = rowMeans(auc), se_auc = apply(auc, 1, sd) / sqrt(5), auc)

  ranked <- order(-tuning$mean_auc, -tuning$lambda_ratio, -tuning$alpha)
  full <- ranked[tuning$model[ranked] == "full"][1]
  compact <- ranked[tuning$model[ranked] == "compact"]
  best <- compact[1]
  eligible <- compact[tuning$mean_auc[compact] >= tuning$mean_auc[best] - tuning$se_auc[best]]
  compact <- eligible[which.min(tuning$n_features[eligible])]
  tuning$selected <- seq_len(nrow(tuning)) %in% c(full, compact)

  scores <- gene_scores(x, y)
  refit <- function(id) {
    config <- tuning[id, ]
    cols <- select_genes(x, scores, config$n_features)
    genes <- colnames(x)[cols]
    path <- elastic_net_path(x[, cols, drop = FALSE], y, scores[cols], config$alpha, ratios)
    k <- match(config$lambda_ratio, ratios)
    coefficients <- setNames(path$beta[-1, k], genes)
    metadata <- c(as.list(config[c("model", "n_features", "alpha", "lambda_ratio", "mean_auc", "se_auc")]),
                  list(lambda = path$lambdas[k], n_nonzero = sum(coefficients != 0)))
    list(features = genes, coefficients = coefficients, intercept = unname(path$beta[1, k]),
         threshold = balanced_threshold(y, oof[, id]),
         training_means = colMeans(x[, cols, drop = FALSE]), metadata = metadata)
  }
  list(full = refit(full), compact = refit(compact), tuning = tuning,
       oof = data.frame(fold_id = fold_id, y = y, full = oof[, full], compact = oof[, compact]))
}

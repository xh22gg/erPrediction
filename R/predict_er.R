#' Linear predictor of an ER model
#'
#' Internal helper that computes the log-odds of ER-positive status for a
#' matrix of expression z-scores.
#'
#' @param model A fitted ER model object.
#' @param expression A numeric matrix of expression z-scores, one row per sample.
#' @return A numeric vector of log-odds for the ER-positive class.
#' @noRd
er_log_odds <- function(model, expression) {
  model$intercept + as.vector(expression %*% model$coefficients[model$features])
}

#' Predict estrogen receptor (ER) status
#'
#' Predicts the ER status of breast tumours (Positive/Negative) from
#' METABRIC-compatible mRNA expression z-scores using a fitted elastic-net
#' model, as returned by [fit_er_models()] or stored in
#' `inst/extdata/er_compact.rds`.
#'
#' @param model A fitted ER model: a list with elements `features`,
#'   `coefficients`, `intercept`, `threshold` and `training_means`.
#' @param newdata A data.frame with one sample per row and one column per
#'   gene listed in `model$features`. Values must be finite numeric z-scores.
#' @param type One of `"class"` (default; returns `"Positive"`/`"Negative"`)
#'   or `"prob"` (returns the ER-positive probability).
#'
#' @return For `type = "class"`, a character vector with one prediction per
#'   row of `newdata`. For `type = "prob"`, a numeric vector of ER-positive
#'   probabilities in `[0, 1]`.
#'
#' @examples
#' set.seed(215)
#' x <- matrix(rnorm(80 * 25), nrow = 80,
#'             dimnames = list(NULL, paste0("g", 1:25)))
#' y <- rep(c(0, 1), each = 40)
#' folds <- c(rep(1:5, length.out = 40), rep(1:5, length.out = 40))
#' fit <- fit_er_models(x, y, folds)
#' newdata <- as.data.frame(x[1:5, , drop = FALSE])
#' predict_er(fit$compact, newdata)
#' predict_er(fit$compact, newdata, type = "prob")
#'
#' @export
predict_er <- function(model, newdata, type = c("class", "prob")) {
  type <- match.arg(type)
  stopifnot(is.data.frame(newdata))
  genes <- model$features
  missing <- setdiff(genes, names(newdata))
  if (length(missing)) stop("Missing genes: ", paste(missing, collapse = ", "))
  if (any(genes %in% names(newdata)[duplicated(names(newdata))])) stop("Duplicate gene columns.")
  expression <- as.matrix(as.data.frame(newdata)[, genes, drop = FALSE])
  if (!is.numeric(expression) || any(!is.finite(expression))) stop("Supply finite numeric z-scores.")

  probability <- plogis(er_log_odds(model, expression))
  if (type == "prob") return(probability)
  as.character(ifelse(probability >= model$threshold, "Positive", "Negative"))
}

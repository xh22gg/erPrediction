make_toy_training <- function(n = 80, p = 25, seed = 215) {
  set.seed(seed)
  x <- matrix(rnorm(n * p), nrow = n, ncol = p,
              dimnames = list(NULL, paste0("g", 1:p)))
  y <- rep(c(0, 1), each = n / 2)
  folds <- c(rep(1:5, length.out = n / 2), rep(1:5, length.out = n / 2))
  x[, 1] <- x[, 1] + 1.5 * y
  list(x = x, y = y, folds = folds)
}

test_that("predict_er returns class labels and probabilities", {
  toy <- make_toy_training()
  fit <- fit_er_models(toy$x, toy$y, toy$folds)
  newdata <- as.data.frame(toy$x[1:10, , drop = FALSE])

  cls <- predict_er(fit$compact, newdata)
  expect_type(cls, "character")
  expect_length(cls, 10)
  expect_true(all(cls %in% c("Positive", "Negative")))

  prob <- predict_er(fit$compact, newdata, type = "prob")
  expect_length(prob, 10)
  expect_true(all(prob >= 0 & prob <= 1))
})

test_that("predict_er rejects missing genes", {
  toy <- make_toy_training()
  fit <- fit_er_models(toy$x, toy$y, toy$folds)
  bad <- as.data.frame(toy$x[1:3, , drop = FALSE])
  bad <- bad[, -1, drop = FALSE]
  expect_error(predict_er(fit$compact, bad), "Missing genes")
})

test_that("fit_er_models returns full and compact models", {
  toy <- make_toy_training(p = 8)
  fit <- fit_er_models(toy$x, toy$y, toy$folds)
  
  expect_named(fit, c("full", "compact", "tuning", "oof"))
  expect_length(fit$full$features, 8)
  expect_true(all(fit$compact$features %in% colnames(toy$x)))
})

test_that("test_metrics returns the expected named vector", {
  y <- c(1, 1, 0, 0, 1, 0)
  p <- c(0.9, 0.7, 0.2, 0.1, 0.6, 0.3)
  m <- test_metrics(y, p, threshold = 0.5)
  expect_named(m, c("auroc", "average_precision", "accuracy", "sensitivity",
                    "specificity", "balanced_accuracy", "precision",
                    "tp", "tn", "fp", "fn"))
  expect_true(m["auroc"] >= 0 && m["auroc"] <= 1)
  expect_equal(unname(m["accuracy"]), 1)
})

test_that("shipped example data are present and well formed", {
  compact <- read.csv(system.file("extdata", "example_compact.csv",
                                  package = "erPrediction"))
  labeled <- read.csv(system.file("extdata", "example_labeled.csv",
                                  package = "erPrediction"))
  expect_named(compact, c("gata3", "ccne1", "mapt", "egfr", "bcl2"))
  expect_true(all(c("patient_id", "gata3", "ccne1", "mapt", "egfr", "bcl2",
                    "er_status") %in% names(labeled)))
  expect_true(all(labeled$er_status %in% c("Positive", "Negative")))
  expect_true(all(is.finite(as.matrix(compact))))
})

test_that("bundled five-gene model predicts the example data", {
  path <- system.file("extdata", "er_compact.rds", package = "erPrediction")
  skip_if(path == "", "bundled model not available")
  model <- readRDS(path)
  samples <- read.csv(system.file("extdata", "example_compact.csv",
                                  package = "erPrediction"))
  pred <- predict_er(model, samples)
  prob <- predict_er(model, samples, type = "prob")
  expect_length(pred, nrow(samples))
  expect_true(all(pred %in% c("Positive", "Negative")))
  expect_true(all(prob >= 0 & prob <= 1))
})

test_that("example_compact samples are held out and cover both classes", {
  compact <- read.csv(system.file("extdata", "example_compact.csv",
                                  package = "erPrediction"))
  labeled <- read.csv(system.file("extdata", "example_labeled.csv",
                                  package = "erPrediction"))

  first_rows <- labeled[1:10, names(compact), drop = FALSE]
  duplicate_of_head <- any(vapply(seq_len(nrow(compact)), function(i) {
    all(abs(first_rows[i, ] - compact[i, ]) < 1e-9)
  }, logical(1)))
  expect_false(duplicate_of_head)

  path <- system.file("extdata", "er_compact.rds", package = "erPrediction")
  skip_if(path == "", "bundled model not available")
  model <- readRDS(path)
  pred <- predict_er(model, compact)
  expect_true(any(pred == "Positive"))
  expect_true(any(pred == "Negative"))
})

test_that("the bundled model reproduces its recorded metadata", {
  path <- system.file("extdata", "er_compact.rds", package = "erPrediction")
  skip_if(path == "", "bundled model not available")
  model <- readRDS(path)
  expect_setequal(model$features, c("gata3", "ccne1", "mapt", "egfr", "bcl2"))
  expect_true(is.numeric(model$coefficients))
  expect_length(model$coefficients, length(model$features))
  expect_true(is.finite(model$intercept))
  expect_true(model$threshold > 0 && model$threshold < 1)
  expect_true(model$metadata$mean_auc > 0.5)
  expect_equal(model$metadata$n_features, length(model$features))
})

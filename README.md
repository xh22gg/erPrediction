# erPrediction

Predict **estrogen receptor (ER)** status of breast tumours from
METABRIC-compatible mRNA expression z-scores, using a regularised logistic
regression (elastic net) model. The package includes functions to train the
model, predict single samples or batches, evaluate performance (ROC/PRC,
bootstrap confidence intervals), interpret the model with SHAP values, and
write a performance report.

## Installation

```r
remotes::install_github("xh22gg/erPrediction")
```

## Quick start

Small example data and a fitted five-gene model are shipped in `inst/extdata`
and can be read with `system.file()`.

```r
library(erPrediction)

model   <- readRDS(system.file("extdata", "er_compact.rds", package = "erPrediction"))
samples <- read.csv(system.file("extdata", "example_compact.csv", package = "erPrediction"))

predict_er(model, samples)
predict_er(model, samples, type = "prob")
```

## Training your own model

```r
train <- read.csv(system.file("extdata", "example_expression.csv", package = "erPrediction"))
x <- as.matrix(train[, setdiff(names(train), "er_status")])
y <- as.integer(train$er_status == "Positive")

set.seed(215)
fit <- fit_er_models(x, y, fold_id = sample(rep(1:5, length.out = nrow(x))))

length(fit$full$features)
fit$compact$features
predict_er(fit$compact, as.data.frame(x[1:5, , drop = FALSE]))
```

## Model performance

The five-gene model (GATA3, CCNE1, MAPT, EGFR, BCL2) reached an **AUROC of
0.953** on a 375-sample held-out internal METABRIC test set (compact panel,
elastic net with alpha = 0.25 and lambda/lambda_max = 0.025); the full-gene
model reached 0.964. The figures below are produced by `evaluate_er_models()`.

![ROC and precision-recall curves](man/figures/roc_pr.png)

![Feature importance (mean absolute SHAP)](man/figures/feature_importance.png)

![Confusion matrices](man/figures/confusion_matrices.png)

SHAP contributions are exact and additive on the ER-positive log-odds scale,
using training feature means as the background.

### Reproducing the evaluation

`evaluate_er_models()` recomputes all metrics, tables and figures from a
fitted model and a test matrix. It writes `test_metrics.csv`,
`test_predictions.csv`, `feature_importance.csv`, `shap_additivity.csv`,
`compact_local_shap.csv` and the PNG figures into `output_dir`. When both a
`full` and a `compact` model are supplied, it also writes
`paired_bootstrap.csv`.

```r
library(erPrediction)

model <- readRDS(system.file("extdata", "er_compact.rds", package = "erPrediction"))
lab   <- read.csv(system.file("extdata", "example_labeled.csv", package = "erPrediction"))

x <- as.matrix(lab[, model$features])
y <- as.integer(lab$er_status == "Positive")

metrics <- evaluate_er_models(list(compact = model), x, y, lab$patient_id, tempdir())
write_er_report(tempdir(), list(compact = model), metrics, n_train = model$metadata$training_patients)
```

Note that `example_labeled.csv` is a demonstration subset: it mixes patients
used to train the shipped model with patients from the internal test split, so
metrics computed on it are **not a held-out evaluation** and must not be
reported as model performance. The headline numbers above come from the
375-patient internal test split of the training pipeline.

## Data

* `inst/extdata/example_compact.csv` – five-gene expression z-scores used as
  example input for `predict_er()`.
* `inst/extdata/example_expression.csv` – 200 METABRIC records x 39 genes with
  true IHC status, used to train a full-vs-compact model with `fit_er_models()`.
* `inst/extdata/example_labeled.csv` – 120 demonstration records with true IHC
  status, mixing training and held-out patients; suitable for showing how
  `evaluate_er_models()` is called, but not for reporting performance.
* `inst/extdata/er_compact.rds` – the fitted five-gene model.

Expression values must be on the METABRIC mRNA z-score scale.

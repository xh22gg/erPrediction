# Example data

These files are small METABRIC-derived examples used by the functions and
documentation. Expression values are mRNA z-scores on the METABRIC scale.

| File | Contents |
|---|---|
| `example_compact.csv` | 10 samples (5 `Positive`, 5 `Negative`), five genes: `gata3`, `ccne1`, `mapt`, `egfr`, `bcl2`. Input for `predict_er()`. |
| `example_labeled.csv` | 120 demonstration records with the same five genes plus `patient_id` and true `er_status` (`Positive`/`Negative`). Input for `evaluate_er_models()`. |
| `example_expression.csv` | 200 demonstration records x 39 genes plus `er_status`. Input for `fit_er_models()`. |
| `er_compact.rds` | The fitted five-gene elastic-net model (features GATA3, CCNE1, MAPT, EGFR, BCL2). |

Access them through `system.file()`, for example:

```r
readRDS(system.file("extdata", "er_compact.rds", package = "erPrediction"))
```

These files are demonstration data only. They mix patients used to train the
bundled model with patients from the internal test split, so metrics computed
on them are not a held-out evaluation and must not be reported as model
performance.

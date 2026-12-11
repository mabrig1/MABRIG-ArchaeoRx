# Kaggle six-model benchmark: reported results

Recorded 2026-12-11 from user-supplied console output, not from independently retrieved Kaggle files. The aggregate metrics are preserved as printed in `kaggle-benchmark-reported-v311.json`. This is a preliminary pilot report, not a verified production release.

Ridge has the lowest precipitation MAE (40.021231 mm/year) and absolute bias (9.666683); TimesFM has the lowest precipitation RMSE (50.333260 mm/year). Drift has the lowest temperature MAE (0.207214 °C), RMSE (0.260445 °C) and absolute bias (0.161999 °C). All six model statuses reported passed. Do not infer statistical significance from 12 configured held-out values per variable. The requested device was cuda:0 for pretrained models; actual device utilization and speedups remain unverified. These are retrospective forecasts of modeled paleoclimate, not independent observations.

Next gate: retrieve research_manifest.json, benchmark_manifest.json, both climate CSV files and model_predictions.csv; recompute all metrics from unrounded predictions, verify fold separation and source hashes. Then conduct additional blocked time-series evaluation, sensitivity analysis and independent proxy validation. No discovery claim.

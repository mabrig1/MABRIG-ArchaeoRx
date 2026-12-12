# V3.4 reported scientific verification

On 2026-12-12 the user supplied the Kaggle console output confirming V3.4 VERIFIED: 43,776 predictions; saved aggregates independently recomputed. This records a reported successful in-notebook integrity audit, not independent retrieval of raw prediction files by the assistant.

- Drift won all 304 temperature cells on MAE in the selected holdouts.
- Rainfall foundation models won 249/304 cells (81.91%); Chronos-3 Small 124, TimesFM 84, Chronos-3 Mini 41. Persistence 28, Ridge 18, Drift 9.
- Chronos-3 Small's area-weighted aggregated grid forecasts had precipitation MAE 35.479132 mm/year, lower than the previous direct national-series Ridge result 40.021231 (11.35% reduction). Different forecasting strategies and potentially different batch context; not a causal attribution to aggregation alone.
- Ridge retains lowest absolute precipitation bias in the reported aggregated forecasts. Drift leads temperature.

Next gates: permanently save V3.4 outputs, including verified_v33_source, verification.json, maps and sensitivity CSV; inspect temporal and spatial omission sensitivity; test cross-series context and new holdouts. No new archaeological finding or proxy validation claimed.

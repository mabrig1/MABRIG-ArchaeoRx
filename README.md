# MABRIG ArchaeoRx v0.1

A local Python computational archaeology application to investigate the earliest documented human presence in Nigeria using secondary evidence. The seed dataset is a manually curated, source-linked six-record registry, **not raw measurements** and not an exhaustive site inventory. No new fossil or site discovery has been made.

## Run on Windows (PowerShell)
1. Extract the ZIP and open a terminal inside `ArchaeoRx`.
2. Run `py -m pip install -r requirements.txt`.
3. Run `py app.py`.
4. Open `http://127.0.0.1:8765` in a browser. Keep the terminal open; Ctrl+C stops the server.

On macOS/Linux use `python3` in place of `py`. Python 3.10+ recommended. The app binds only to localhost by default. Do not expose this development server to the internet; authentication, durable storage, production hardening and deployment are not implemented. There are no paid API dependencies. Installation requires internet access if dependencies are missing.

## Modules
- Evidence atlas: six source-linked observations, including one dated fossil record. The 11.7–16.3 ka display represents published approximate age interpretations (minimum and older domains), not a confidence interval. Other reports on the same skeleton are not independent fossils.
- Chronology audit: CSV validation, SHA-256, separate dated/undated evidence, descriptive fossil ranking. Dates are not automatically calibrated; a specialist must harmonize conventions, dating methods and association strength. Uploaded source assertions are not independently verified by the app.
- Morphometric lab: complete matching landmarks, reference-only GPA and PCA, held-out target projection and nearest reference shape distances. No automated species or ancestry inference. Real coordinates are required for real empirical work. Explicitly synthetic datasets are allowed only as tests and labeled in results. Input source URLs and protocol IDs are asserted by the uploader, not proof of provenance. Semilandmark sliding and imputation are not implemented.
- Spatial validation: logistic baseline and random forest, grouped regional cross-validation, ROC-AUC and average precision; compares recorded presences against sampled background, not confirmed absences. Inputs must be regionally independent, period-matched and sampling-bias audited. No exact coordinates or prospecting maps are included. Not a calibrated site discovery probability.
- JSON export, source registry CSV and blank input templates. Original user-supplied scripts retained in `original/` for reference only; these original scripts generate synthetic data and are not the app's empirical engine.

## Tests
`py -m unittest discover -s tests -v` (or `python3` instead of `py`). Tests generate synthetic fixtures solely to verify numerical invariance and model execution. They do not demonstrate archaeological validity.

## Sources and next steps
- Harvati et al. (2011): https://doi.org/10.1371/journal.pone.0024024 — source of the approximate age interpretations; complete original specimen-level coordinates not bundled.
- Cerasoni et al. (2023): https://doi.org/10.1016/j.isci.2023.106153 — environmental context. Supplemental CSVs, XLSX and scripts are listed at https://pmc.ncbi.nlm.nih.gov/articles/PMC9950523/ under Supplemental information. Retrieve, audit licensing, checksum and ingest them before empirical reanalysis.
- Comparative mandible study (2024): https://paleoanthropology.org/ojs/index.php/paleo/article/view/1052 — same Iwo Eleru skeleton, distinct morphology study.
- Nigeria’s Archaeological Heritage (2016): https://doi.org/10.1177/2158244016651111 — reported Acheulean implements and disputed chronology.

Next release: raw data acquisition, document extraction with manual validation, calibrated chronology, archaeological expert review, external morphometric replication in R, spatial sampling audit and independent benchmark. No new field sites should be publicly identified by precise coordinates; coordinate access should be managed with heritage authorities.


## Cloudflare edition (v0.2)
See [deployment instructions](CLOUDFLARE.md). The Worker provides the evidence registry and chronology audit; advanced computational modules continue to run in Python. The public deployment is separate from the local Python server.


## Version 2.3 — research integration edition
See [INTEGRATIONS.md](INTEGRATIONS.md) for pinned c14bazAAR, geomorph and PyLithics submodules and separate-process adapters. The Worker adds research CSV auditing and capability reporting. Clone recursively to obtain upstream repositories. No new empirical findings or external package runs are claimed.


## V2.4 empirical data edition
The [empirical audit](research/EMPIRICAL_V24.md) profiles 456 Nigerian radiocarbon determinations from the pinned p3k14c 2022.06 release. No new fossil discovery is claimed. See `/api/empirical-audit` after deployment.


## V2.5 literature intelligence pilot
See [source catalogue and methods](research/LITERATURE_V25.md). Search `/api/literature` and `/api/literature/audit`. Fifteen manually curated claims retain source links, access levels and disputed interpretations.


## V2.6 paleoenvironmental proxy laboratory
See [Lake Tilla audit](research/PALEO_V26.md) and `/api/paleoenvironment`. Authentic pollen counts analyzed; climate grid reconstruction remains pending.


## V2.7 Bayesian chronology pilot
See [calibration methods](research/CHRONOLOGY_V27.md) and `/api/bayesian-chronology`. Conditional single-date calibrations of 294 charcoal determinations under two curve scenarios; no new fossil discovery or stratigraphic sequence model.


## V2.8 evidence convergence pilot
See [AECI methods](research/CONVERGENCE_V28.md) and `/api/convergence`. Categorical evidence status and source dependencies, not discovery probabilities.


## V2.9 cross-language validation
See [validation methods](research/VALIDATION_V29.md) and `/api/validation`. Same sources, separate code implementations; not independent investigator validation.

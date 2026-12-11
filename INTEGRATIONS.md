# ArchaeoRx V2.3 research integrations

The three GPL upstream projects are pinned Git submodules, not copied into the Worker or represented as original MABRIG code. Their own license and citation terms apply. Dataset licenses must be checked separately before redistribution.

## Clone

```bash
git clone --recurse-submodules https://github.com/mabrig1/MABRIG-ArchaeoRx.git
cd MABRIG-ArchaeoRx
# for an existing clone:
git submodule update --init --recursive
```

## Radiocarbon (R)
Install the pinned submodule using R (install dependencies as needed):

```r
install.packages("remotes")
remotes::install_local("upstream/c14bazAAR", upgrade="never")
```

```bash
Rscript integrations/radiocarbon.R nigeria_radiocarbon.csv
```

This requests the p3k14c source, filters explicit Nigerian country labels, drops coordinates, and writes uncalibrated dates and provenance. A zero-row output is possible; do not fabricate data or assume coverage. Check source terms before sharing records. Do not import conventional radiocarbon years as calibrated BP or direct fossil ages.

## Morphometric replication (R >= 4.4)

```r
remotes::install_local("upstream/geomorph", upgrade="never")
```

```bash
Rscript integrations/morphometry.R landmarks.csv reference_distances.csv
```

Input follows the original Python morphology CSV schema. Outputs reference-only pairwise distances for independent comparison; verify homologous landmarks, units and licenses. Actual Iho Eleru raw landmarks are not included. A numerical agreement study has not yet been executed.

## Lithic drawings (Python >= 3.10)

```bash
python -m venv lithic-env
# activate the environment using your platform's command
python -m pip install ./upstream/PyLithics
python integrations/run_lithics.py my_project --pages
# manually validate metadata and scale bars, then:
python integrations/run_lithics.py my_project
```

Use licensed plates and manually review detection, scales and measurements. The upstream package outputs processed_metrics.csv and review information; it does not date or identify the first humans. For the portal profile, use standardized numeric names (length_mm, width_mm, area_mm2, centroid_size, procrustes_distance, c14age, c14std or PC1 etc.) after checking units and documenting transformations.

## Cloudflare portal
V2.3 retains existing domains and adds an integration catalog, a CSV quality audit with SHA-256 and a capabilities endpoint. The external R/Python tools execute on a research computer or notebook environment, not Cloudflare. No external raw datasets or empirical results are bundled. The audit is not a scientific validation of the external tools. See upstream-lock.json for commit IDs. No exact sensitive archaeological coordinates should be shared publicly.

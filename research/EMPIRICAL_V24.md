# V2.4 empirical data audit

Retrieved 2026-12-11: [p3k14c 2022.06](https://www.p3k14c.org/data/p3k14c_2022.06.csv), 25855422 bytes, SHA-256 `5c92b7ae96959bc2924409cf66a8919aac955a4abac5545fad26f3fb209eca0c`. Cite Bird et al. (2022), https://doi.org/10.1038/s41597-022-01118-7 and the specific release. Explicit Nigeria country labels only; no spatial inference or exact coordinates are published. Source CSV is not redistributed; the audit is aggregate apart from the published benchmark lab ID.

Run `python -m pip install pandas`, then `python research/audit_p3k.py`. The script retrieves the exact pinned release and refuses checksum changes. It profiles nonnegative age and positive error, counts IDs and sources, and computes bins and quantiles. Compare the 16 reproduced fields against `research/empirical-audit.json`.

456 determinations, 97 distinct nonmissing site IDs, 456 valid numeric age/error pairs, all from Kay_WestAfrica. Oldest age I-1753 is 11200 +/- 200 conventional radiocarbon years BP, charcoal associated with the burial, not direct human bone; see https://doi.org/10.1371/journal.pone.0024024. No new archaeological discovery. No calibration performed. Distinct lab IDs do not establish independent occupations. Do not compare uncalibrated radiocarbon years and U-series dates without harmonization. Raw Iho Eleru supplementary data retrieval timed out and has not been analyzed. This is a pinned snapshot, not a claim about the newest possible dataset.

The portal displays the computed aggregate and serves /api/empirical-audit. Upstream R/Python integrations remain separate and were not executed here. Reproduction and six Worker tests passed in a remote sandbox; production deployment unverified.

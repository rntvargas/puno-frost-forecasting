# Reproducing the Puno frost forecasting study

[Project overview in Spanish](../README.md) · [Archived software v9.2 on Zenodo](https://doi.org/10.5281/zenodo.24671211)

Version 9.2. This archive contains executable Python and R code and aggregate numerical results for eleven conventional SENAMHI stations. The later test runs from 1 January 2017 to 29 November 2026. All dates are observation labels. There are 29,954, 29,870 and 29,791 verified station–dates per model at leads of one, three and five future observation dates.

## Rendering tables and figures from the included results

Use Python 3.12 and the packages in requirements.txt. From the root of the extracted archive, run the following commands in a terminal.

    python -m pip install -r requirements.txt
    python exhibits.py displays

The displays directory will contain all numerical LaTeX tables, vector figures, the graphical abstract and its caption. For the separate 600 dpi TIFF, install requirements-image.txt and run python export_graphical_tiff.py displays. To typeset the article, use the separate manuscript ZIP with pdfLaTeX and BibTeX. It includes the figures and tables already generated.

The Zenodo release includes the rendered displays. Tables S1–S12 give station metrics, S13–S36 annual scores and S37–S102 joint station–year scores for both windows. S103–S104 contain the paired bootstrap, S105–S107 the residuals, S108–S119 the seasonal coverage and reliability, and S120–S122 the 2012 scale pilot. Figures S1–S8 compare occupied probability bins. To verify the exact bytes of the extracted release on a system with GNU coreutils, run `sha256sum -c SHA256SUMS` from the root before regenerating outputs.

### Render the station coverage figure in the README

From the repository root, run the following commands after installing the core dependencies.

```bash
python -m pip install -r requirements-image.txt
python docs/readme_figure.py
```

The script plots each station at its published coordinates and computes the plotted percentage as 100 times the empirical Ridge coverage at the first future observation date, using all available months. [Station metrics](../results/station.csv) · [Station coordinates](../results/locations.csv)

## Reproducing the statistical analysis

The reference environment was Python 3.12.14 on Windows, NumPy 2.3.5, pandas 3.0.1, ReportLab 4.4.9 and R 4.5.2 with mgcv 1.9-3. Install mgcv with its R dependencies. Ensure Rscript is on PATH or set RSCRIPT to the executable. Use the original SENAMHI archives for replication.

1. Obtain the eleven daily QC temperature files via the [SENAMHI historical download service](https://www.senamhi.gob.pe/site/descarga-datos/). The provider may require registration. The file prefixes and SHA-256 hashes are in inputs/historical_checksums.csv. Store these files in one local directory.
2. Choose a new output directory. The following command fits and calibrates the historical models, checks earlier predictions, downloads the indexed monthly observations, then calculates the later forecasts, block intervals, quality counts, station metadata, annual analyses, reliability bins and exhibits.

       python rebuild.py --qc PATH_TO_QC_FILES --work NEW_WORK_DIRECTORY

   An existing, lawfully obtained cache can be supplied via the optional --cache PATH_TO_RESPUESTAS argument. A cache contains catalogo.json and station-ID directories with periodos.json and monthly JSON responses. The provider archive is available from the [Observatorio](https://observatorio.senamhi.gob.pe/investigadores/datos/). Full URLs and checksums are in inputs/months.csv. The canonical data hash skips variable request metadata while retaining every column and reading. A revision to the scientific payload is reported instead of being silently treated as the frozen release. Do not publish the local work directory as a public data deposit.

3. The workflow compares every regenerated summary CSV with the distributed reference, using absolute and relative tolerances of 1e-7. Copies of the original supplementary inputs and the historical-station coordinates used to select sites are in the pipeline directories. The current coordinates and altitudes are recorded in results/locations.csv; neither set is a predictor.

If the v7 forecast file and source archive are already present, an alternative is:

    python evaluate.py PATH_TO_pronosticos_recientes.csv.gz
    python audit.py PATH_TO_update_v7 --online
    python diagnostics.py PATH_TO_historico_v6.csv pipeline/recent/modelos PATH_TO_pronosticos_recientes.csv.gz
    python exhibits.py displays

The --online switch cross-checks the official station detail pages against the frozen catalogue. Both routes write aggregate tables to results when run directly. The full rebuild writes its new outputs in the work directory.

## Numerical outputs

| File | Unit and interpretation |
|---|---|
| [pooled.csv](../results/pooled.csv) | Case-weighted metrics for all dates, 2017–2025, partial 2026 and June–August |
| [station.csv](../results/station.csv), [equal_station.csv](../results/equal_station.csv) | Each station's scores and the mean/median across the eleven station scores with equal site weight |
| [year_all.csv](../results/year_all.csv), [year_JJA.csv](../results/year_JJA.csv) | Each year and lead for the whole record and for austral winter |
| [site_year_all.csv](../results/site_year_all.csv), [site_year_JJA.csv](../results/site_year_JJA.csv) | Station × year × lead × model. An absent combination has zero eligible cases |
| [year_fixed_station_month.csv](../results/year_fixed_station_month.csv), [fixed_station_month_cells.csv](../results/fixed_station_month_cells.csv) | First-target Ridge comparison using station–calendar-month combinations represented in every year |
| [paired_intervals.csv](../results/paired_intervals.csv) | Ridge minus persistence and GAM minus ridge for RMSE, CRPS and both Brier scores, for three block lengths |
| [coverage_intervals.csv](../results/coverage_intervals.csv) | Empirical central-90% coverage and its temporal bootstrap interval for each model and horizon |
| [reliability.csv](../results/reliability.csv) | Mean predicted probability, event frequency, event count and total count in each occupied bin |
| [availability_qc.csv](../results/availability_qc.csv), [annual_observation_counts.csv](../results/annual_observation_counts.csv) | Mutually exclusive temperature QC flags, missing station–dates, eligibility and annual observation coverage |
| [conditional_residuals.csv](../results/conditional_residuals.csv) | Observed minus calibrated mean by model, horizon, site and target season or all months. Sample spread, skewness, excess kurtosis, quantiles, tail frequencies and interval coverage |
| [conditional_reliability_bins.csv](../results/conditional_reliability_bins.csv), [conditional_reliability.csv](../results/conditional_reliability.csv) | Counts, events, and mean probabilities and outcomes in each occupied bin, then ECE and signed probability error for each threshold and stratum |
| [historical_scale_folds.csv](../results/historical_scale_folds.csv) | Fold sample sizes, 2011 residual mean, common and seasonal scales (°C) and fallback flags |
| [historical_scale_pooled.csv](../results/historical_scale_pooled.csv), [historical_scale_sites.csv](../results/historical_scale_sites.csv) | Held-out 2012 verification of common and seasonal scales by calendar season, pooled and by station |
| [locations.csv](../results/locations.csv) | Official current and historical IDs, latitude/longitude in decimal degrees and elevation in metres |

RMSE and CRPS use degrees Celsius. bs0 and bs2 are dimensionless Brier scores at Tmin ≤ 0 °C and Tmin ≤ −2 °C. cover, below, above, event0 and event2 are proportions. width is full central-interval width in degrees Celsius. Positive bias means the raw point calculation was warmer than observed. issue_pct and verified_pct use percentages. A sample forecast requires fourteen consecutive usable daily minima ending at its origin. Recent targets never enter fitting or uncertainty calibration.

The cross-publication check used station charts and the Puno daily bulletin for 13 July 2019. Aggregate agreement counts are in inputs/cross_publication_check.csv. The chart capture code is in pipeline/recent/contrastar.py; a new capture reflects the chart visible on the new access date.

## Source rights and deposit

SENAMHI retains rights over its source information under its [published terms, particularly sections 3 and 5](https://www.senamhi.gob.pe/?p=terminos-condiciones). The terms permit use with attribution, restrict commercialisation of the information and reserve rights of reproduction and distribution. We have not identified a separate open licence permitting unrestricted republication of these two complete archives. This deposit contains processing scripts, source identifiers, checksums, metadata and derived aggregate statistics. Raw observation files and row-level forecast files containing observed minima are acquired from their provider. The terms of a different open-data product do not establish the status of the historical and Observatorio series.

Información recopilada y trabajada por el Servicio Nacional de Meteorología e Hidrología del Perú. Quienes utilizan estos datos asumen responsabilidad por su uso. The forecasts and study metrics are research outputs.

The authors archived version 9.2 on Zenodo. Cite its version-specific DOI when using the code and numerical results. The authors released their original code and derived material under CC BY 4.0. [Version 9.2](https://doi.org/10.5281/zenodo.24671211) · [License](https://creativecommons.org/licenses/by/4.0/)


## Experimental settings

See [experimental_design.json](../experimental_design.json) for the settings used to produce the numerical archive. In the legacy CSV schema, horizon_days (or days in bootstrap files) is the offset in future observation dates. A block length counts consecutive calendar dates. DJF is December through February, MAM March through May, JJA June through August and SON September through November. Seasonal diagnostics group by target date. ECE is reported as a proportion in CSV and as percentage points in print. Positive signed probability error indicates overforecasting. Empty bins are omitted. The diagrams suppress bins with fewer than ten cases for legibility, while ECE uses every occupied bin.

The scale pilot fits Ridge using 2000–2010, estimates the location correction and scales using other stations' 2011 records and verifies at the withheld site in 2012. All recent forecasts are the original fixed-calibration forecasts. The pilot is retrospective and exploratory. No 2017–2026 forecasts use the pilot estimates.

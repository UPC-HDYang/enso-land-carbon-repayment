# Land carbon lost in strong El Niño events is mostly not regained within two years

Haidi Yang, Masoud Rostami, Bijan Fallah and Li-Yun Fu

This repository accompanies the 26 November 2026 revision of the study. It contains the analysis and plotting code, the authors’ calculated results, and inventories for obtaining upstream data directly from their providers.

## Reproduce the reported values and figures

All commands run from the repository root. With the included results, you can recalculate the 396 formatted values, draw main Figures 1, 2 and 5, and draw all seven supplementary figures.

```sh
python verify.py
python -B manuscript_merged/scripts/mg_values.py
python -B manuscript_merged/scripts/mg_redraw_main.py --out figures
python -B manuscript_merged/scripts/mg_redraw_si.py figures
python verify.py --figures figures --offline
```

The values script requires NumPy. To match the original rendering, use Python 3.12 with the following packages in separate environments.

| Figures | NumPy | Matplotlib | Pillow |
|---|---:|---:|---:|
| Main | 1.26.4 | 3.9.2 | 10.4.0 |
| Supplementary | 2.2.6 | 3.11.2 | 13.0.0 |

The figure commands generate vector PDFs and PNGs. The offline verification compares all ten generated PDFs with the original figure checksums.

### Complete Figures 3, 4 and 6 with local provider inputs

1. **Figure 3.** Download the NOAA CPC ERSSTv5 file `ersst5.nino.mth.91-20.ascii` into `data/raw/enso_indices/`. The program computes an August–July mean Niño-3.4 anomaly for each study year. [NOAA CPC ERSSTv5 Niño indices](https://www.cpc.ncep.noaa.gov/data/indices/ersst5.nino.mth.91-20.ascii)
2. **Figure 4.** Download `oni.ascii.txt` into the same directory. Both NOAA series are updated by the provider. The original snapshots are identified by name and SHA-256 in `INPUTS.tsv`; an updated file will trigger a version-mismatch error. Obtain the archived version to match the original figure. [NOAA CPC Oceanic Niño Index](https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt)
3. **Figure 6.** Download `GRAY_50M_SR_W.zip` from Natural Earth. With rasterio and Pillow installed, run `python fetch/prepare_relief.py GRAY_50M_SR_W.zip figstyle/data/ne_gray_50m_sr_w_75N_60S.png`. This crops the grayscale raster to 75°N–60°S. The figure script checks the derived file before using it. [Natural Earth relief archive](https://naciscdn.org/naturalearth/50m/raster/GRAY_50M_SR_W.zip)

After placing the provider files locally, use the main-figure environment to run these commands. Each figure can also be requested separately.

```sh
python -B manuscript_merged/scripts/mg_redraw_main.py --out figures --figures 3 4 6
python verify.py --figures figures
```

## What the repository contains

| Location | Contents |
|---|---|
| `analysis/` | Event losses, repayment fractions, regression coefficients, confidence intervals, robustness classifications, biomass and fire summaries, cross-checks, and study-level figure inputs. The plotted regional inversion curves are cumulative anomalies for the 2015 and 2023 event windows. The annual residual sink combines emissions, atmospheric growth and ocean uptake. The CMIP6 CSV and model citations record identifiers and attribution. |
| `code/repay/`, `code/asym/` | Budget accounting, threshold tests, regressions, model comparisons, bootstrap analyses, robustness experiments and the original source-data preparation code. |
| `planb/`, `external/gcb2d/` | The authors’ own annual posterior flux estimates for eleven regions and two inversion configurations over six years, plus a netCDF reader. |
| `manuscript_*/scripts/`, `figstyle/` | Figure and table functions and the authors’ plotting styles. |
| `docs/` | Scientific design documents and sensitivity addenda. The design checksum map records the original frozen hashes and the hashes of the public protocol copies. |
| `INPUTS.tsv`, `data/manifest.csv`, `inputs/`, `fetch/` | Provider sources, versions, coverage, file-identification and checksum records, and software for obtaining and processing the data locally. |

The three files with names beginning `r1_` and `r3_` in `analysis/` contain only the eight validation targets used by the event-accounting code. The related event-loss paper has a separate code repository. [Tropical carbon losses during strong El Niño events](https://github.com/UPC-HDYang/enso-tropical-carbon-losses)

## Rebuild from the original inputs

1. Use `INPUTS.tsv` to obtain provider inputs and place them at the paths listed. Check the SHA-256 of each original file before analysis. Source and grid details are in `DATA_SOURCES.md`.
2. For CMIP6, `analysis/cmip6_datasets.csv` identifies each collection, member, variable, version and source node. Query ESGF by the exact dataset identifier. `inputs/cmip6_asym/MANIFEST_raw.tsv` records filenames, archive checksums and retrieval nodes for the 6,971 source files. `inputs/cmip6_asym/plan.json` is the study’s selected model list and experiments. For the reductions, run `python fetch/cmip6_prep.py run` once the external region weights are available. By default the program uses the distributed, hash-verified study plan. If a provider no longer serves a snapshot, use the archived dataset identifiers and checksums when requesting it. Place processed series under `processed/cmip6_asym/`, with `plan.json`, `EXCLUSIONS.tsv`, `MANIFEST_raw.tsv` and `SHA256SUMS` from `inputs/cmip6_asym/`. Verify the series against the recorded hashes. [ESGF data portal](https://esgf-node.ornl.gov/search/cmip6/)
3. For SMOS-IB, obtain the yearly provider archives for 2011–2024. Run `python fetch/smos_prep.py 2011` and repeat for the remaining years, or pass several years in one call. This writes the local annual aggregates under `processed/smos_ib/`. Their expected digests are in `inputs/smos_ib/SHA256SUMS`. The data-preparation scripts use netCDF4. [SMOS-IB version used](https://doi.org/10.5281/zenodo.17647385)
4. For raw analysis, use NumPy and the netCDF C library; if discovery fails, set `NETCDF_LIBRARY` to the library’s full path. Budget sensitivity B5 also uses openpyxl. Work in a copy and move aside archived target outputs before recalculating them. The scripts protect existing outputs. The observational order is `repay_check.py`, `repay_global.py`, `repay_products.py`, `repay_fire.py`, `repay_summary.py`, `repay_slope_ci.py`, `repay_biomass.py`, `repay_own2025.py`, then the three `repay_posthoc_*.py` sensitivity scripts. In `code/asym/`, run `asym_check.py k12`, `asym_check.py k3`, `asym_trendy.py`, `asym_esm.py`, and `asym_future.py`. After obtaining the control-run reductions and the matching ONI source, `check_control_runs.py` compares their slopes and ratios with the study estimates.
5. A raw-data reconstruction requires access to external providers and two auxiliary grids whose exact preparation is incompletely documented. The distributed author results support the offline verification described above. Source hash fields in the statistical results refer to the original runs. `SHA256SUMS` identifies the public files.

## Licences

The authors’ Python code uses the MIT licence in `LICENSE`. Their derived estimates, event summaries and study protocols use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cite the study and its authors and credit upstream providers when using their data. `DATA_SOURCES.md` provides the attribution for the underlying products.

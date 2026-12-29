# Excess deaths among people with rheumatoid arthritis and deaths attributed to the disease: a repeated cross-sectional study

This code compares excess all-cause deaths among people with rheumatoid arthritis (RA) with deaths attributed to RA as the underlying cause. It also estimates trends and the effects of four mortality profiles on years of life lost and disability-adjusted life-years (DALYs). All inputs are aggregate data.

## Run from a clean directory

The repository contains code only. See [Data access and input versions](Research_Code/DATA_ACCESS.md) for the source queries, file names, checksums and permitted-use guidance. Obtain third-party inputs directly. A separate aggregate data package and dictionary may be requested subject to provider terms. Reference results are needed only for the comparison step.

Use zsh and Python 3.14 with pandas 3.0.1 and NumPy 2.4.2. Run the following from the repository root. A virtual environment keeps the dependencies visible to `python3 -I`.

```sh
cd Research_Code
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
zsh run_all.sh --check-inputs
zsh run_all.sh output
```

The default layout places `Research_Data/` **beside** `Research_Code/`, inside the checkout. To keep data outside the checkout, set `export DATA=/absolute/path/to/Research_Data` before both commands. Relative paths in [config.sh](Research_Code/config.sh) and the output argument resolve from `Research_Code/`. Use a fresh output directory. The runner stops on errors. The `summaries/` directory contains four text files with additional statistics. Other messages go to the terminal. No network connection is needed during analysis.

- `--check-inputs` checks Python imports, file presence, readability and nonzero size. It reports any fallback inputs. It does not verify file contents.
- `prepared/` contains the provincial panel, location map, registered death counts and restricted GBD intermediates. The four profiles span 29,520 rows including the global aggregate. The analyses use 204 countries and territories, excluding the aggregate to prevent double counting.
- `final/`, `display/`, `gbd_trends/` and `figdata/` contain numeric results. Figure outputs are data series, with no image rendering step.

## Result guide

File names below are relative to the output directory. Prefixes such as `T3` and `G11` refer to files, independently of display numbering.

| Analysis | Files and interpretation |
|---|---|
| Canada, ages ≥40, fiscal years 2007–08 to 2023–24 (Table 1) | `display/table_values.json` → `table1` for pooled and 2023 estimates by age and sex. For the restricted 2023 row use `final/conservative_5yr.json` → `2023_ge40` with the restricted row of `figdata/Figure2_ratios.csv`. See `summaries/conservative_ci.txt` for the intervals. |
| Annual estimates (eTable 2, Figure 1A) | `figdata/Figure1_canada_annual.csv` for counts, shares and ratio intervals, `display/std_certified_vs_excess.csv` for standardised rates, `final/T3_canada_standardised_annual.csv` for standardised rate ratios (SRRs). Add `figdata/Figure1_gbd_canada_annual.csv`, ages ≥40, limited to 2007–2023. |
| Period changes (eTable 3, Figure 1B) | `display/std_change_periods.json` simulates all three death counts. Use `gbd_trends/G6_numbers.json` and `G7_canada_gbd_ccdss_weights.csv` for GBD. Subtract 100 from each `figdata/Figure1B_*` index for percentage change from the 2007–09 mean. The 2023 endpoint differs from the 2021–23 mean. |
| Age composition and pandemic (eTables 4–5) | `display/TableS4_age_share.csv` and `summaries/age_shift.txt` for reweighting. `final/T3_*.csv`, `T3b_*.csv`, `T3c_*.csv` and `extra_numbers.json` for SRRs, trends, bootstrap contrasts and additional deaths. |
| Provinces, ages ≥50 (eTable 6) | `final/T4_provinces_50plus.csv` and `final/key_numbers.json` → `provinces`. `summaries/build_provincial_panel.txt` reports 2023–24 coverage and the median standard error across adjacent complete years at ages ≥80. |
| European comparisons and modelled range (eTable 7, Figure 2) | `final/T5_international.csv` for cohort counts and excess estimates, `display/table_values.json` for Danish rate ratios, `figdata/Figure2_ratios.csv` for registered denominators and intervals. Select the pooled and 2023 Canada rows for all ages ≥40, the restricted 2023 estimate, four European rows and the world range. Plot the four world ratios from `final/T6_global_45_89.csv` for 2023. |
| Canadian sensitivities (eTable 8) | `final/T1_canada_annual_excess_vs_coded.csv` → `excess_vs_nonra` divided by `coded_statcan` for the alternate comparator. `final/conservative_5yr.json` and `display/last_numbers.json` give the five-year age-by-sex estimates. Divide `final/T6b_*.csv` modelled excess by the matching `45_89` certified count from `conservative_5yr.json`. |
| Registered deaths and GBD (eTables 9–10) | `display/gbd_vs_who_registered.csv` and `gbd_trends/G1_*.csv`. WHO counts cover all ages, GBD ages ≥20. Annual changes use successive available log counts. Australia has 19 observations in 2000–19, with 2005 absent. The separate Canadian check at ages ≥40 uses changes in counts in `summaries/gbd_trend_checks.txt`. |
| Observed and expected trends (eTable 11, Figure 3) | `gbd_trends/G10_*.json`, `G11_*.csv`, `G12_expected_sensitivity.json` and `figdata/Figure3_gbd_observed_expected.csv`. Convert percentage deviations (`obs_over_exp*` and `observed_vs_expected`) to ratios with `1 + value/100`. Subtract 100 from figure indices. The world series uses seven super-regions from 1990 and 204 countries and territories for the country comparison from 2000. |
| Regional profiles (eTable 12, eFigure) | `final/T7_superregion_2023.csv` or `figdata/FigureS1_superregions.csv`. Use all four `ratio_*` profile columns, their minimum and maximum, and `coded_per_1000_cases`. |
| Burden (eTable 13, Figure 4) | `display/canada_daly_ge40.json` for Canada including intervals. Use `final/T6_global_45_89.csv` for both years and `figdata/Figure4_dalys_world.csv` for 2023. Keep years lived with disability fixed and replace GBD years of life lost with excess years of life lost. Display thousands for Canada and millions worldwide. |

## Interpretation and reproducibility

- Year denotes the start of the Canadian fiscal year and the corresponding calendar year for cause-of-death and GBD counts. Expected deaths use whole-population mortality in each age, sex and year cell. The primary denominator is registered M05–M06 deaths. Canadian standardisation uses the 2007–09 RA distribution. GBD trend comparisons use the global 2019 RA distribution at ages ≥40.
- Canadian ratio intervals use 20,000 Poisson draws with seed 20261123. Excess and SMR intervals use the Poisson variance of observed deaths with expected deaths fixed. Period changes use 5,000 simulations and pandemic SRR contrasts use 4,000 bootstrap draws. `T1` and `T2` contain intermediate 10,000-draw intervals. Use the display sources above for the 20,000-draw intervals. The auxiliary `std_change` in `table_values.json` holds non-RA deaths fixed.
- Restricted estimates multiply each five-year age-by-sex excess rate by the matching GBD case count, pooling ages ≥90. The aggregate-band `T2` diagnostic and the ages ≥20 GBD denominators in `canada_yll_trend.json` are separate calculations.
- In `T5`, `coded` uses the 2019 GBD estimate at ages ≥20 for France and Denmark. Figure 2 uses WHO counts for France (2019) and Denmark (2000–18, annual mean). Veneto uses the cohort count. European ratio intervals combine a normal approximation for excess deaths with Poisson draws for attributed deaths. The four global profiles define a scenario range. No confidence interval is assigned to this range.
- For 2000–23, `G10_counterfactual.json` → `superregion_units` → `2000_2023` measures the change between two points on the expected series anchored in 1990. The `country_units` comparison constructs expected rates from the 2000 observations. Re-anchoring the super-region series in 2000 would answer a different question. The two series have different starting assumptions.

## Compare against a reference package

```sh
python3 -I check_against_published.py output "${DATA:-../Research_Data}/results"
```

This requires the complete reference set, including the optional GBD age-standardised export for `global_asr`. The checker compares 49 CSV/JSON files and three prepared CSVs. It reports exact matches and numerical agreement within a relative tolerance of 1e-9. No GBD comparison was made for Veneto. In that row of `Figure2_ratios.csv`, the reference fields `gbd_deaths` and `ratio_vs_gbd` duplicate `certified` and `ratio`. The code leaves these fields empty. The checker reports this difference separately only if both duplicates match exactly and the remaining values agree. Missing inputs or other discrepancies give a nonzero exit status. A supplied map or WHO extract can match without having been rebuilt.

No software licence is specified. Third-party data remain subject to the source terms. Keep data and outputs outside public version control.

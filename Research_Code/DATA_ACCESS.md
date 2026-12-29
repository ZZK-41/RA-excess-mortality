# Input files and permitted use

All paths are relative to `Research_Data/` unless overridden in [config.sh](config.sh). Use the named releases and English labels. The SHA-256 values identify the packaged copies of shared inputs and the original files for restricted inputs. `File_inventory.csv` lists the sizes and checksums of all other files in the study data package. The Eurostat files retain the provider’s `updated` field for release identification. Export metadata, ZIP packaging and row order can affect checksums.

Keep the raw files, extracted tables, prepared GBD cells and outputs local. Public availability does not grant redistribution rights. Follow each provider's access, attribution and reuse conditions, including for derived tables.

## Canadian and European inputs

| Local path | Source and selection |
|---|---|
| `raw_open/ccdss/ccdss_RA_age_crude_mortality.csv` | [Public Health Agency of Canada, CCDSS data tool](https://health-infobase.canada.ca/ccdss/), 2025 release. Select rheumatoid arthritis, crude all-cause mortality rate and rate ratio per 100,000. Export all geographies, age group types, ages, sexes and fiscal years 2007–08 through 2023–24. Keep the English CSV title line and original character encoding. For the RA criteria and exclusions, see the CCDSS disease-specific case definitions, version 2024 (appendix eTable 1 and eMethods 1). |
| `raw_open/statcan/13100150-eng.zip` | [Statistics Canada table 13-10-0150-01](https://www150.statcan.gc.ca/t1/tbl1/en/tv.action?pid=1310015001), full English CSV ZIP containing `13100150.csv`. The analysis uses M05 and M06 by sex and age. |
| `raw_open/france_eurostat/eurostat_fr_deaths_2019.json` | [Eurostat demo_magec](https://doi.org/10.2908/DEMO_MAGEC). Annual deaths, France (FR), 2019, unit NR, all single ages and sexes, JSON-stat 2.0. |
| `raw_open/france_eurostat/eurostat_fr_population_2019_2020.json` | [Eurostat demo_pjan](https://doi.org/10.2908/DEMO_PJAN). Same filters for 1 January 2019 and 2020, both years in a single JSON-stat file. The two population values are averaged. |
| `raw_open/france_eurostat/france_snds_2019_table2.csv` | Transcribe the female and male 2019 case counts in [the French national cohort, Table 2](https://doi.org/10.1016/j.jbspin.2022.105460). Use the header `age_start,female_RA_patients,male_RA_patients` and one row per five-year group starting at 0 through 95 (last group open), without thousands separators. The total death count is a published constant in `final_analysis.py`. |

The [Veneto cohort](https://doi.org/10.1136/rmdopen-2025-006394) supplies the prevalent cohort size, deaths, underlying-cause count and incident-cohort SMR with its interval directly in `final_analysis.py`. No individual records or additional input file are needed.

See the [CCDSS source and licence](https://open.canada.ca/data/dataset/9525c8c0-554a-461b-a763-f1657acb9c9d), [Statistics Canada Open Licence](https://www.statcan.gc.ca/en/terms-conditions/open-licence) and [Eurostat reuse conditions](https://ec.europa.eu/eurostat/help/copyright-notice). Credit the source studies when using transcribed aggregates.

## GBD 2023

Use the [IHME GBD Results tool](https://vizhub.healthdata.org/gbd-results/) under the applicable [non-commercial agreement](https://www.healthdata.org/sites/default/files/files/free-of-charge_non-commercial_user_agreement.pdf). Each user should obtain access directly. Do not redistribute downloaded datasets or full-resolution extracts. Limit published results to the necessary data covered by the agreement and include the required citation and notices.

Choose GBD 2023, All Population, male, female and both sexes. Select RA (cause 627) or all causes (294). Request Number and Rate unless otherwise indicated. Include central estimates and uncertainty bounds. Keep the original ZIP with one English CSV per query. The download ID is assigned by the tool. Rename each ZIP using the table below.

- **20+ grid** includes five-year ages 20–24 through 90–94, 95+ and the separate aggregate 20+.
- **40+ grid** includes five-year ages 40–44 through 90–94, 95+ and the separate aggregate **20+**.
- **Countries** means the 204 countries and territories **plus Global**, 205 locations in total.
- **Annual** means Global, the seven super-regions (IDs 4, 31, 64, 103, 137, 158 and 166) and Australia, Canada, Denmark, Finland, France, Italy, Japan, Netherlands, Sweden, United Kingdom and United States of America.

### `raw_restricted/gbd2023/files_2019_2023/`

| File name | Cause | Measures | Locations | Ages | Years | SHA-256 |
| --- | --- | --- | --- | --- | --- | --- |
| `IHME-GBD_2023_DATA-aaf6002d-1.zip` | RA | Deaths, Prevalence, YLDs, YLLs | Countries | 20+ grid (and All ages) | 2023 | 2ec6a4f5ed93f39050f05db382bb007e20ac811c33ff2689859d2140c56766b1 |
| `IHME-GBD_2023_DATA-c82898aa-1.zip` | RA | Deaths, Prevalence, YLDs, YLLs | Countries | 20+ grid | 2019 | 4d7926efd51b27625089f133d2f1081abdcd1bd40a496811e59c111282f7829d |
| `IHME-GBD_2023_DATA-8e54c028-1.zip` | All causes | Deaths | Countries | 20+ grid | 2019, 2023 | 420c67b78ed3c137fb77cbbac81b7b806656a64aa6ad7b605c5a0435068939c9 |

### `raw_restricted/gbd2023/files_annual_1990_2023/`

| File name | Cause | Measures | Metric | Locations | Ages | Years | SHA-256 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `IHME-GBD_2023_DATA-04c719ed-1.zip` | RA | DALYs, Deaths, YLDs, YLLs | Number, Rate | Annual | 40+ grid | 1990–2001 | 4d3a9dfecb5e3ea165d819046dc8da69d88c2d95314d7057e2c8d4dec45c556e |
| `IHME-GBD_2023_DATA-d1117f20-1.zip` | RA | DALYs, Deaths, YLDs, YLLs | Number, Rate | Annual | 40+ grid | 2002–2012 and 2023 | 3513cb1623f5890246446a5f9e52d0131e4ef355de18314831d596f91c1dc5f2 |
| `IHME-GBD_2023_DATA-f5ad253b-1.zip` | RA | DALYs, Deaths, YLDs, YLLs | Number, Rate | Annual | 40+ grid | 2013–2023 | 66fc4c424b7f48b7179cb9fc31f8b413655c0f7c825a1310e65027196680c458 |
| `IHME-GBD_2023_DATA-0e1e6620-1.zip` | All causes | Deaths | Number, Rate | Annual | 40+ grid | 1990–2023 | e61127bbe608370888ad6120b2d561106d0bdd1d87ed16b7f070693580ff70b0 |
| `IHME-GBD_2023_DATA-d9e5f203-1.zip` | RA | Prevalence | Number, Rate | Annual except Global | 40+ grid | 1990–2023 | 23a6beb44a8ee01aeaca4edf472eb765182f118bf1774986ef46bc5f7637e4b1 |
| `IHME-GBD_2023_DATA-a4d3c489-1.zip` | RA | Prevalence | Number, Rate | Global | 40+ grid and age-standardised rate | 1990–2023 | 022216dbb5c5e4d54d6031923a09474037e9edb35260cb724a94f005deceeda9 |
| `IHME-GBD_2023_DATA-80a09abe-1.zip` | RA | Deaths, Prevalence, YLDs, YLLs | Number, Rate | Countries | 40+ grid | 2000 | ec02bbbd334de57ec609efdc1a6618ed646618fd77779404becb34d3ae3f6820 |
| `IHME-GBD_2023_DATA-4af37d63-1.zip` | RA | Deaths, Prevalence, YLDs, YLLs | Number, Rate | Countries | 40+ grid | 2010 | 7321c3d699d4bf12f048483720a1747ff8e5d20f3076912df6095e92f9f4f199 |
| `IHME-GBD_2023_DATA-532d5fea-1.zip` | All causes | Deaths | Number, Rate | Countries | 40+ grid | 2000, 2010 | e7e6f650ce75bbd31e8cd34eb07b195cf548058b18b5d1be49fc48e990d9c05a |
| `IHME-GBD_2023_DATA-6a682da3-1.zip` (optional) | RA | Deaths, Prevalence, YLDs, YLLs | Rate | Countries | Age-standardized | 1990–2023 | 517771bcecf36941c535f69143aab3a49339e4b20cd11d86e42a1247636de0c5 |

The annual RA death, DALY, YLD and YLL exports overlap in 2023. Matching duplicate means are retained once. The age-standardised export `6a682da3` supplies only the auxiliary `global_asr` block in `gbd_trend_numbers.json`. Include it for a full reference comparison. It can be omitted for the age-specific analyses.

### Location mapping

Use either the two GBD Results location metadata files (`raw_restricted/gbd_tool_metadata/gbd_results_hierarchy.json` with `data.locations` and `gbd_results_metadata_en.json` with `data.location`, tool version 8352), or a permitted `analysis_data/gbd_location_map.csv`. The runner uses the CSV when either JSON is absent. For a CSV derived from the [GBD 2023 hierarchy](https://ghdx.healthdata.org/), use one row per country or territory, excluding Global, with the header `location_id,location_name,super_region,super_region_id,region`. Use English GBD labels, UTF-8 and ascending super-region ID, region and location name.

## WHO Mortality Database

Obtain all six standard ICD-10 parts from [WHO raw data files](https://www.who.int/data/data-collection-tools/who-mortality-database), covering 1988–2002, 2003–07, 2008–12, 2013–16, 2017–20 and 2021 onward. The reference files end in 2024. Save them under `raw_restricted/who_mortality_database/`.

`who_ra_deaths.py` uses M05 and M06 national totals with no subdivisions. If any archive is absent, the runner requires a permitted `analysis_data/who_ra_underlying_deaths.csv` instead of processing partial years. Obtain source files directly from WHO, use them for non-commercial purposes and follow the source acknowledgement and disclaimer requirements. WHO provides the original information. Responsibility for analysis and interpretation rests with the analysts.

| File | SHA-256 |
|---|---|
| morticd10_part1.zip | 593f4ff0c53ece2ed3008c651322b02101bc810704cd994d3da93b44f59a607b |
| morticd10_part2.zip | 89e84551bbe71c5a5c4d688b4cb5208e515de24ea4d188dad3543fb3e5f4c00e |
| morticd10_part3.zip | af2eb7589b4819265a59f727aad975a2b82ba5c9a208eaa74b59b2c42bb0d248 |
| morticd10_part4.zip | 2de453eb53c4c78276cb7a4f52b7165d056fdd7bb1cee4388c08b84dabffb04d |
| morticd10_part5.zip | 6baa52d694e95b1bc5c97c2905ea29e3502e43cc7e6bee8610e4c10862ac0d6f |
| morticd10_part6.zip | cfbb3374a460c71dfb943bef8556396335f5449eccf655adbb4575c5ee6b7197 |

## Danish Atlas of Disease Mortality

Use only the published aggregate results linked from the [Danish register study](https://doi.org/10.1371/journal.pmed.1004023). Download the three files from the [OSF Results folder](https://osf.io/zafhu/) and save them under `raw_restricted/danish_atlas/`. The OSF project metadata do not specify a separate data licence. Obtain the files at source and confirm reuse terms before redistribution.

| OSF file | Local name | SHA-256 |
|---|---|---|
| [02_main_estimates.txt](https://osf.io/download/cbuqn/) | atlas_02_main_estimates.txt | 608df2a5607050d2d65e8e88c666ac3c981c429ecd835a09cc6b6c77a5d3e807 |
| [04_MRR.txt](https://osf.io/download/zpn59/) | atlas_04_MRR.txt | d3d65a930d3999f407cf770d92eaffae82c80a7a5494ad234cf2c748e7d7e708 |
| [06_incidences_by_age.txt](https://osf.io/download/h5qzy/) | atlas_06_incidences_by_age.txt | 623d069686a5dc5ad4ab589c528cb245bca14c2065df274a9caed77f4abc9084 |

Use IDs 10919 (M05) and 10920 (M06). The age-specific profiles also use ID 0 for the whole population. Keep the original space-delimited files.

## Checksums of other inputs and the data inventory

| File | SHA-256 |
|---|---|
| `File_inventory.csv` | c1fee13088b480972862e553036a24e9fec01233a0d0afc9d9a8a711157aae55 |
| `analysis_data/gbd_location_map.csv` | 36e264cde216f6a3381952b0e8f3c6671930392e3cfec0f89141ef49ea2653c5 |
| `analysis_data/provincial_panel.csv` | 1ea53e37dcb0783289de9c00cba07010e1fd0010e1b86314f78ad259e614f331 |
| `analysis_data/who_ra_underlying_deaths.csv` | b8e4953d2b089f22092f3426dfa4b180ba6fa80430fe40df545e715829bad97a |
| `raw_open/ccdss/ccdss_RA_age_crude_mortality.csv` | 1de55ce8845356eaef467949de5b5e981e08cc3fb1ef704dd3c1263636f75c2e |
| `raw_open/france_eurostat/eurostat_fr_deaths_2019.json` | 64e4c2132b58d18369b1772d3385bb42af3982137904ae3ed86e18116039d26c |
| `raw_open/france_eurostat/eurostat_fr_population_2019_2020.json` | 1a938c8364944026bf0f08a27ee6ed3c1dcf1446cf0ada7190f8afc1aedfb624 |
| `raw_open/france_eurostat/france_snds_2019_table2.csv` | 5fab42ecd8cbfba7aede91aacca268ad202e183babfe056f9fa9712a9a21d27e |
| `raw_open/statcan/13100150-eng.zip` | 405647d75cb3e45b5e4701cee6dcee5bea82b87c11f88cad6b4c77f32d40f97f |
| `raw_restricted/gbd_tool_metadata/gbd_results_hierarchy.json` | 247eebaf3521b2d562e9aec8762175441b026c8e838364a44ea740a5790cd907 |
| `raw_restricted/gbd_tool_metadata/gbd_results_metadata_en.json` | 36f55829e6691b3baa4451793c8354c8127e717216e02a1fee29d86858e6bd49 |

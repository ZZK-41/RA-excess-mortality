#!/bin/zsh
# Usage: zsh run_all.sh [--check-inputs | output_folder]
set -e
HERE=${0:a:h}; cd "$HERE"
source ./config.sh
OUT=${1:-output}; S=code; P=code/prepare
if (( $# > 1 )); then echo "Usage: zsh run_all.sh [--check-inputs | output_folder]" >&2; exit 2; fi
missing=0
require_file() {
    if [[ ! -f $1 || ! -r $1 || ! -s $1 ]]; then
        echo "Missing, empty or unreadable: $1" >&2
        missing=1
    fi
}
for f in "$CCDSS" "$STATCAN" "$FR"/{france_snds_2019_table2.csv,eurostat_fr_deaths_2019.json,eurostat_fr_population_2019_2020.json} \
    "$ATLAS"/{atlas_02_main_estimates.txt,atlas_04_MRR.txt,atlas_06_incidences_by_age.txt} \
    "$GBD_2019_2023"/IHME-GBD_2023_DATA-{aaf6002d,c82898aa,8e54c028}-1.zip \
    "$GBD_ANNUAL"/IHME-GBD_2023_DATA-{04c719ed,d1117f20,f5ad253b,0e1e6620,d9e5f203,a4d3c489,80a09abe,4af37d63,532d5fea}-1.zip; do
    require_file "$f"
done
if [[ ! -f "$GBD_ANNUAL/IHME-GBD_2023_DATA-6a682da3-1.zip" ]]; then
    echo "Optional 6a682da3 export absent. The auxiliary global_asr field will be omitted."
fi
HAVE_MAP=1
if [[ ! -f $GBD_HIER || ! -f $GBD_META ]]; then
    HAVE_MAP=0
    echo "GBD metadata pair incomplete. Using supplied map: $LOCMAP_SUPPLIED"
    require_file "$LOCMAP_SUPPLIED"
else
    require_file "$GBD_HIER"; require_file "$GBD_META"
fi
HAVE_WHO=1
for z in "${WHO_ZIPS[@]}"; do [[ -f $z ]] || HAVE_WHO=0; done
if (( HAVE_WHO )); then
    for z in "${WHO_ZIPS[@]}"; do require_file "$z"; done
else
    echo "WHO archive set incomplete. Using supplied extract: $WHO_SUPPLIED"
    require_file "$WHO_SUPPLIED"
fi
if (( missing )); then echo "See DATA_ACCESS.md and config.sh." >&2; exit 1; fi
python3 -I -c 'import numpy, pandas, sys; print("Python", sys.version.split()[0], "pandas", pandas.__version__, "NumPy", numpy.__version__)'
if [[ $OUT == --check-inputs ]]; then echo "Required files available. Contents have not been checked."; exit 0; fi
if [[ ${OUT:A} == ${DATA:A}/results || ${OUT:A} == ${DATA:A}/results/* || ${OUT:A} == ${DATA:A} ]]; then
    echo "Choose an output folder separate from the input and reference data." >&2
    exit 2
fi
mkdir -p $OUT/prepared $OUT/final $OUT/display $OUT/figdata $OUT/gbd_trends $OUT/logs
run() { local d=$1 name=$2; shift 2; echo "== $name"; python3 -I $d/$name.py "$@" > $OUT/logs/$name.log 2>&1 || { echo "failed: $name (see $OUT/logs/$name.log)"; exit 1; } }
# 1. analysis inputs derived from the raw files
PANEL=$OUT/prepared/provincial_panel.csv; CELLS=$OUT/prepared/gbd_cells_profiles.csv.gz; LOCMAP=$OUT/prepared/gbd_location_map.csv
WHO=$OUT/prepared/who_ra_underlying_deaths.csv
run $P build_provincial_panel   $CCDSS $PANEL
run $P build_gbd_cells          $GBD_2019_2023 $CCDSS $ATLAS/atlas_06_incidences_by_age.txt $CELLS $OUT/prepared/gbd_analysis_cells.csv
if (( HAVE_MAP )); then run $P build_location_map $GBD_HIER $GBD_META $GBD_2019_2023 $LOCMAP
else cp "$LOCMAP_SUPPLIED" "$LOCMAP"; fi
if (( HAVE_WHO )); then run $S who_ra_deaths "$WHO" "${WHO_ZIPS[@]}"
else cp "$WHO_SUPPLIED" "$WHO"; fi
run $S gbd_trend_checks         $GBD_ANNUAL $GBD_2019_2023 $STATCAN
# 2. Canada, Europe, and global results
run $S final_analysis           $CCDSS $PANEL $STATCAN $GBD_2019_2023 $CELLS $FR $ATLAS $OUT/final
run $S gbd_superregion          $LOCMAP $CELLS $OUT/final/T7_superregion_2023.csv
run $S std_certified            $CCDSS $STATCAN $OUT/display/std_certified_vs_excess.csv
run $S std_change_periods       $CCDSS $STATCAN $OUT/display/std_change_periods.json
run $S conservative_5yr         $CCDSS $STATCAN $GBD_2019_2023 $OUT/final/conservative_5yr.json
run $S conservative_ci          $CCDSS $STATCAN $GBD_2019_2023
run $S canada_yll_trend         $CCDSS $STATCAN $GBD_2019_2023 $OUT/final/canada_yll_trend.json
run $S figure_data              $CCDSS $STATCAN $GBD_2019_2023 $OUT/final $WHO $OUT/figdata
run $S table_values             $CCDSS $STATCAN $ATLAS $WHO $OUT/final/T5_international.csv $OUT/display/table_values.json
run $S display_tables           $OUT/final $CCDSS $STATCAN $GBD_2019_2023 $OUT/display
run $S last_numbers             $CCDSS $STATCAN $GBD_2019_2023 $OUT/final/T3_canada_standardised_annual.csv $OUT/display/last_numbers.json
run $S extra_numbers            $CCDSS $OUT/final/extra_numbers.json
run $S age_shift                $CCDSS $STATCAN $OUT/display/TableS4_age_share.csv
run $S canada_daly_table        $CCDSS $GBD_2019_2023 $OUT/display/canada_daly_ge40.json
run $S gbd_vs_who               $WHO $GBD_2019_2023 $OUT/final/T5_international.csv $OUT/display/gbd_vs_who_registered.csv
# 3. GBD trends, 1990-2023
run $S gbd_trends               $GBD_ANNUAL $GBD_2019_2023 $LOCMAP $WHO $OUT/display/std_certified_vs_excess.csv $OUT/final/T3_canada_standardised_annual.csv $OUT/gbd_trends
run $S gbd_annual               $GBD_ANNUAL $GBD_2019_2023 $CCDSS $OUT/gbd_trends
run $S gbd_expected             $GBD_ANNUAL $GBD_2019_2023 $LOCMAP $OUT/gbd_trends $OUT/figdata
run $S gbd_counterfactual       $GBD_ANNUAL $GBD_2019_2023 $LOCMAP $OUT/gbd_trends
run $S gbd_expected_sensitivity $GBD_ANNUAL $OUT/gbd_trends/G12_expected_sensitivity.json
run $S gbd_trend_figdata        $OUT/gbd_trends $OUT/figdata
# 4. derived series for figures and tables (numbers only; no plotting)
run $S figure1b_population      $OUT/final/T3_canada_standardised_annual.csv $OUT/figdata/Figure1B_whole_population_index.csv
run $S derive_figure_data       $OUT $OUT/figdata
echo "done: $OUT"

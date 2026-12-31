#!/bin/bash
# The photovoltaic experiment from the raw data to the tables. Results go to $OUT/photovoltaic (default: rerun/photovoltaic).
# Usage: RAW_ALICE=/folder RAW_YULARA=/folder RAW_PVDAQ=/folder bash run_all.sh     (files: RAW_DATA_MD5.txt)
set -e
cd "$(dirname "$0")"; export OUT="${OUT:-$(cd .. && pwd)/rerun}"; R="$OUT/photovoltaic"; mkdir -p "$R"
for a in AS11 AS13 AS14 AS33; do python3 1_performance_model.py $a; done
python3 2_daily_index.py
python3 3_clean_and_envelope.py
python3 4_faults.py > "$R/pv_log.txt"
python3 5_tables.py > "$R/pv_tables.txt"
python3 6_predicted_days.py > "$R/predicted_days.txt"
for w in 181 91 365; do python3 7_price_on_measured_noise.py $w > "$R/price_output_$w.txt"; done
python3 8_envelope_excursions.py > "$R/envelope_output.txt"

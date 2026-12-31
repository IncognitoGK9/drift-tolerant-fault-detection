#!/bin/bash
# Reruns the paper from this repository and checks the results against the paper and against the saved results.
#   bash reproduce.sh          about 15 minutes: uses the saved noise runs and the saved photovoltaic runs
#   bash reproduce.sh full     everything from zero. The solar data must be downloaded first (see README) and given as
#                              RAW_ALICE=/folder RAW_YULARA=/folder RAW_PVDAQ=/folder bash reproduce.sh full
set -e
cd "$(dirname "$0")"; export OUT="${OUT:-$PWD/rerun}"; mkdir -p "$OUT/simulation" "$OUT/photovoltaic"
if [ "$1" = full ]; then
  bash simulation/run_all.sh
  bash photovoltaic/run_all.sh
else
  [ -d "$OUT/simulation/noise_runs" ] || cp -r results/simulation/noise_runs "$OUT/simulation/"
  bash simulation/run_all.sh
  cp results/photovoltaic/{pv_runs.csv.gz,envelope_by_stream.csv,width_without_model.csv,narrower_envelope.csv} "$OUT/photovoltaic/"
  cp results/photovoltaic/{price_*,envelope_windows.csv,envelope_runs.csv,envelope_output.txt} "$OUT/photovoltaic/"                 # steps 7 and 8 need the daily streams, which come from the raw data
  (cd photovoltaic && python3 5_tables.py > "$OUT/photovoltaic/pv_tables.txt" && python3 6_predicted_days.py > "$OUT/photovoltaic/predicted_days.txt")
fi
python3 figures/fig2_twin.py; python3 figures/fig3_law.py
python3 compare_results.py "$OUT"
python3 check_paper.py "$OUT"

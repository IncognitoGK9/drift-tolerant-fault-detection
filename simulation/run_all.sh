#!/bin/bash
# All simulations of the paper. Results go to $OUT/simulation (default: rerun/simulation in the repository).
# If $OUT/simulation/noise_runs exists, the long noise runs in it are used and not repeated.
set -e
cd "$(dirname "$0")"; export OUT="${OUT:-$(cd .. && pwd)/rerun}"; R="$OUT/simulation"; N="$R/noise_runs"; mkdir -p "$R"
gcc -O3 -march=native -ffast-math -o detectors detectors.c -lm
gcc -O3 -march=native -ffast-math -o further further_detectors.c -lm
if [ ! -d "$N" ]; then
  mkdir "$N"; echo "noise runs (long)"
  cat > "$N/jobs" <<'EOF'
null_a ./detectors null 1000 11 c g 0
null_b ./detectors null 1000 12 c g 0
o1.1 ./detectors null 2000 21 c g 0 1.1
o1.25 ./detectors null 2000 21 c g 0 1.25
o1.5 ./detectors null 2000 21 c g 0 1.5
o2 ./detectors null 2000 22 c g 0 2
o4 ./detectors null 2000 22 c g 0 4
o10 ./detectors null 2000 22 c g 0 10
n_rg ./detectors null 2000 31 r g 0.0502
n_sg ./detectors null 2000 31 s g 0.0502
n_cu ./detectors null 2000 32 c u 0
n_ct ./detectors null 2000 32 c t 0
n_cr ./detectors null 2000 32 c r 0
n_crs ./detectors null 2000 34 c rs 0
f_a ./further null 1000 11 0
f_b ./further null 1000 12 0
EOF
  export N; xargs -P "${JOBS:-$(getconf _NPROCESSORS_ONLN)}" -L 1 bash -c 'f=$0; "$@" > "$N/$f.txt"' < "$N/jobs"
  cat "$N/null_a.txt" "$N/null_b.txt" > "$N/null_const.txt"; cat "$N/f_a.txt" "$N/f_b.txt" > "$N/further_detectors_noise.txt"
  rm "$N"/null_?.txt "$N"/f_?.txt "$N/jobs"
fi
python3 lemma1.py > "$R/lemma1_output.txt"
python3 efficiency_range.py > "$R/efficiency_range_output.txt"
python3 false_alarms.py > "$R/false_alarms_output.txt"
python3 run_detectors.py > /dev/null
python3 -c "import numpy as np, sys; print(*np.median(np.loadtxt(sys.argv[1]), 0))" "$N/further_detectors_noise.txt" > "$R/further_detectors_thresholds.txt"
for q in 1.1 1.25 1.5 2 4 10; do echo $q $(./further delay 4000 21 $q < "$R/further_detectors_thresholds.txt"); done > "$R/further_detectors_delay.txt"
for x in 4.67 6.1 8 12 16; do for q in 1.5 4 10; do echo $x $(./detectors delay 2000 31 $q $x $x $x $x 1.6); done; done > "$R/high_thresholds.txt"
(python3 references.py 2; python3 references.py 4) > "$R/references_output.txt"
python3 price_of_tolerance.py
python3 level_jumps.py
python3 law.py

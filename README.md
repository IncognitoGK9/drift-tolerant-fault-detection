# How Slow Is Too Slow? Code and results

> **Z. Ombiro, A. M. Abdelmoniem and B. S. Kasamani, "How Slow Is Too Slow? The Price of Tolerating Drift in Sequential Fault Detection,"** manuscript prepared for *IEEE Transactions on Signal Processing*, 2026.
> Corresponding author: Zablon Ombiro (zablon.ombiro@strathmore.edu)

This repository holds every script, setting, seed and saved result behind the figures, tables and numbers of the paper and its supplement, and a checker that compares each reported number with the saved results.

## The question and the answer

A monitor of a physical system must accept some slow normal drift: a solar array ages, collects dust and follows the seasons. Suppose that the level may fall by at most `rho_-` and rise by at most `rho_+` per step, and call `w = rho_- + rho_+` the drift width. A fault lowers the level by `r` per step from an unknown time on.

- **Blind spot (known).** A fault with `r <= w` can look exactly like normal drift, so no detector that keeps its false-alarm guarantee can find it on every normal path.
- **The open question.** How long does detection take when `r` is just above `w`, and how much of that time is due to the tolerance?
- **The intuitive answer is wrong.** One would subtract the drift and expect evidence to grow at the margin `r - w`. But the normal path that looks most like the fault starts to drift *before* the fault begins and so stays closer to it afterwards. This V-shaped "twin" (Lemma 1) leaves only the evidence of a slower fault, with effective rate `r_eff = r - sqrt(r w)`.
- **The limit.** No detector with false alarms controlled at level `gamma` can be faster, to first order, than `k* = (6 log(gamma) / (I r_eff^2))^(1/3)` steps, where `I = 1/sigma^2` (Theorem 1). Against a fixed baseline the tolerance multiplies the delay by `(1 - sqrt(w/r))^(-2/3)`: the *price of tolerance* (Corollary 1). It is 2.27 at `r = 2w` and 1.59 at `r = 4w`.
- **Detectors.** A scan that correlates the data with the shape of the twin attains the limit (Theorem 2), also when `r` and `w` are unknown (Corollary 2). A plain least-squares trend test over many windows has the same false-alarm guarantee and is within a factor 1.26 of the limit (Proposition 1). Both work in *cone coordinates* `z_t = y_t + rho_- t`, in which every normal path is nondecreasing; this is why their false alarms can be calibrated on pure noise.

The experiments answer three questions in turn: do simulations agree with the theory; does the price of tolerance survive real measurement noise; and what happens with faults added to real, drifting data.

## Quick check

```bash
pip install -r requirements.txt
python3 check_paper.py results     # compares every reported number with the saved results, a few seconds
```

Each line shows a number as printed in the paper and the value recomputed from the result files. The script ends with an error if one of them does not match.

## Reproducing the results

```bash
bash reproduce.sh                  # reruns the simulations and tables, then checks them again (needs gcc)
```

`reproduce.sh` writes to `rerun/` and never changes `results/`. It reuses the saved noise runs and the saved photovoltaic runs, because these need either long simulations or the raw solar data. To repeat everything from zero, download the solar data (see below) and run

```bash
RAW_ALICE=/folder RAW_YULARA=/folder RAW_PVDAQ=/folder bash reproduce.sh full
```

`compare_results.py rerun` then lists, file by file, how the rerun differs from the saved results, and `check_paper.py rerun` checks the rerun against the paper.

Times on two processor cores: `check_paper.py` a few seconds; `reproduce.sh` about 18 minutes; the noise runs about 28 minutes more; the solar part from the raw files about 8 minutes.

To repeat only the experiment on measured noise for the four arrays in Alice Springs:

```bash
export OUT=$PWD/rerun RAW_ALICE=/folder
cd photovoltaic
for a in AS11 AS13 AS14 AS33; do python3 1_performance_model.py $a; done     # daily measured and modelled energy
python3 3_clean_and_envelope.py                                              # outage days, level jumps, noise level, envelope
python3 7_price_on_measured_noise.py 181                                     # the experiment; 91 and 365 for the robustness runs
```

Step 3 also treats the further streams of step 2 when they are present; they are not needed here.

## Layout

| Folder or file | Content |
|---|---|
| `simulation/` | Checks of the theory and comparison of detectors on simulated Gaussian noise (Python and C) |
| `photovoltaic/` | The solar experiments, steps 1 to 8, from the raw data to the tables |
| `figures/` | Scripts of the figures |
| `results/` | Saved results of all scripts, as used in the paper |
| `PROTOCOL.md` | Settings of every experiment, including what was fixed before and after seeing data |
| `check_paper.py` | Every reported number against the result files |
| `compare_results.py` | A rerun against the saved results, file by file |
| `reproduce.sh` | Reruns and checks |

## Which script gives which result

| Result in the paper | Script | Saved result |
|---|---|---|
| Figs. 1, 3 and 5, diagrams of the problem, the model and the setup of the studies | drawn in the LaTeX source of the paper | |
| Figs. 2 and 4, closest normal path and its gap to the faulty path | `figures/fig2_twin.py` | `results/figures/fig_vtwin_a.png`, `fig_vtwin_b.png` |
| Fig. 6(a), delay against the law | `simulation/law.py`, `figures/fig3_law.py` | `results/simulation/law.json` |
| Fig. 6(b), price of tolerance in simulation | `simulation/price_of_tolerance.py`, `figures/fig3_law.py` | `price_of_tolerance.csv` |
| Lemma 1 in 27 cases | `simulation/lemma1.py` | `lemma1.json` |
| Efficiency of the 12 shapes | `simulation/efficiency_range.py` | `efficiency_range_output.txt` |
| Exact thresholds, false alarms | `simulation/detectors.c`, `false_alarms.py` | `noise_runs/`, `false_alarms_output.txt` |
| Table II, scans | `simulation/detectors.c`, `run_detectors.py` | `detectors_results.json` |
| Table II, likelihood ratio, slope window, adaptive chart | `simulation/further_detectors.c` | `further_detectors_delay.txt` |
| Trend scan at higher thresholds | `simulation/detectors.c` | `high_thresholds.txt` |
| Table III and Table S2, price of tolerance on measured noise | `photovoltaic/7_price_on_measured_noise.py` | `results/photovoltaic/price_summary_*.json`, `price_runs_*.csv.gz` |
| Table IV, predicted and observed days | `photovoltaic/6_predicted_days.py` | `predicted_days.txt` |
| Width and noise level of the solar streams | `photovoltaic/` steps 1 to 4 | `envelope_by_stream.csv`, `width_without_model.csv`, `narrower_envelope.csv` |
| Table S3 and Section S5, faults added to measured output | `photovoltaic/4_faults.py`, `5_tables.py` | `pv_runs.csv.gz`, `pv_tables.txt` (also holds the tables with training thresholds and for the 24 further streams, which the supplement gives in words) |
| Table S4, drift outside the envelope | `photovoltaic/8_envelope_excursions.py` | `envelope_windows.csv`, `envelope_runs.csv`, `envelope_output.txt` |
| Level jumps (Theorem S1) | `simulation/level_jumps.py` | `level_jumps.csv` |
| Table S1, gated, frozen and ungated references (Theorem S3) | `simulation/references.py` | `references_output.txt` |

The algorithm box and Table I contain no data. The numerical check of Theorem S2 (detectors with a fixed memory) is computed in `check_paper.py`.

## The experiments and why they are there

1. **Checks of the theory** (`simulation/`). The exact quadratic program for the nearest normal path is compared with the closed form of Lemma 1. The scan is run on the least favourable stream at three false-alarm levels to see how close its delay comes to `k*`, and with and without drift to see the price of tolerance.
2. **Detectors at equal false-alarm probability** (Table II). Seven detectors are given the exact threshold at which half of the pure-noise runs raise an alarm, so that their delays can be compared fairly.
3. **Price of tolerance on measured noise** (step 7, Table III). Simulated Gaussian noise is replaced by the measured residuals of four solar arrays, with their slow trend removed. A drift inside a known envelope and a ramp fault are added. The delays on a base that does not use the drift allowance and on the least favourable base are compared; their ratio should equal the price of tolerance, whatever the threshold and the noise level, and the naive margin predicts a clearly smaller ratio. The protocol was fixed before the run. The drift and the faults are synthetic, so the experiment shows that the law survives real noise, not how often real drift is least favourable.
4. **Faults added to measured output** (steps 1 to 6, Tables IV and S3). The real drift is kept, the envelope is estimated on the first 60 % of each stream, and faults in physical units are added to the rest. The results are mixed and are reported as they are: faults faster than the envelope are found at the predicted time, slower ones are often missed, false alarms are about three times the target, and a year-on-year chart finds at least as many faults as the scan.
5. **Drift outside the envelope** (step 8, Table S4). Tests whether the false alarms of point 4 come from drift in the test period that the training period did not contain. They do in part.

## Solar data

The raw data belong to their providers and are not copied here. They are free to download:
- DKA Solar Centre, https://dkasolarcentre.com.au: four arrays in Alice Springs (`RAW_ALICE`) and three at Yulara (`RAW_YULARA`);
- NREL PVDAQ, system 2107, https://openei.org/wiki/PVDAQ: files `2107_electrical_data.csv` and `2107_irradiance_data.csv` (`RAW_PVDAQ`).

`photovoltaic/RAW_DATA_MD5.txt` lists the file names and MD5 sums of the versions used. The providers may since have added data to their files, and the results can then differ.

| Step | What it does |
|---|---|
| 1 | Four arrays in Alice Springs: measured daily energy, and the energy that a pvlib model predicts from the weather |
| 2 | Further streams: daily energy over plane-of-array insolation |
| 3 | All streams: outage days, level jumps, noise level and envelope |
| 4 | Faults in physical units, all detectors, all runs |
| 5, 6 | Tables; predicted and observed days |
| 7 | Price of tolerance on the measured noise of the four arrays, with a controlled drift |
| 8 | Share of windows outside the envelope, and false alarms with and without such a window |

Step 3 gives 31 streams: the four arrays and 27 further ones. In three inverters (02, 06, 07) no run of 365 days fits after the training period, so the paper reports 24 further streams.

## Reproducibility

All random numbers have fixed seeds. On 26 December 2026 the simulations and the solar steps 1 to 6 were repeated from zero with the scripts of this repository:

- **Simulations** (Linux, x86-64, Python 3.13, numpy 2.5.5, scipy 1.18.1, pandas 3.1.2, scikit-learn 1.10.0, cvxpy 1.10.0). The noise runs, detector delays, reference results, law, price and level jumps are identical to the results of the earlier runs. The quadratic programs of Lemma 1 agree to about ten digits.
- **Solar part, steps 1 to 6** (Linux, 64-bit ARM, Python 3.10, pvlib 0.15.2), from the raw files. All 162,316 runs give the same alarm day and the same threshold as before, and the tables are identical.

Steps 7 and 8 were added on 30 December 2026. Their daily streams were prepared from the raw files of the four arrays with steps 1 and 3 (64-bit ARM, Python 3.10, pvlib 0.15.2; raw files matching `RAW_DATA_MD5.txt`), and the noise levels and envelopes of the four arrays agreed with `envelope_by_stream.csv`. The two steps were run twice (Linux, x86-64, numpy 2.5.3, pandas 3.0.5, scipy 1.18.1), and the two runs gave identical summaries.

`check_paper.py` recomputes the reported numbers from the result files, at the precision printed in the paper and its supplement, and all agree. Other compilers, processors or package versions can change the last digits, and figures can differ by single pixels.

## Licence

MIT, see `LICENSE`. The licence covers the code and the saved results, not the raw data.

# How Slow Is Too Slow? Code and results

> **Z. Ombiro, A. M. Abdelmoniem and B. S. Kasamani, "How Slow Is Too Slow? The Price of Tolerating Drift in Sequential Fault Detection,"** manuscript prepared for *IEEE Transactions on Signal Processing*, 2026.
> Corresponding author: Zablon Ombiro (zablon.ombiro@strathmore.edu)

A monitor that accepts slow normal drift cannot see a fault that is slower than this drift. The paper gives the shortest possible detection delay just above this blind spot, and detectors that reach it. This repository holds every script, setting, seed and saved result behind the figures, tables and numbers of the paper and its supplement.

## Check the paper

```bash
pip install -r requirements.txt
python3 check_paper.py results     # compares every reported number with the saved results, a few seconds
bash reproduce.sh                  # reruns the simulations and tables, then checks them again (needs gcc)
```

`reproduce.sh` writes to `rerun/` and never changes `results/`. It uses the saved noise runs and the saved photovoltaic runs. To repeat these too, from zero:

```bash
RAW_ALICE=/folder RAW_YULARA=/folder RAW_PVDAQ=/folder bash reproduce.sh full
```

Times on two processor cores: `check_paper.py` a few seconds; `reproduce.sh` about 18 minutes; the noise runs about 28 minutes more; the solar part from the raw files about 3 minutes.

## Which script gives which result

| Result in the paper | Script | Saved result |
|---|---|---|
| Fig. 2, closest normal path | `figures/fig2_twin.py` | `results/figures/fig_vtwin_*.png` |
| Fig. 3(a), delay against the law | `simulation/law.py`, `figures/fig3_law.py` | `results/simulation/law.json` |
| Fig. 3(b), price of tolerance | `simulation/price_of_tolerance.py`, `figures/fig3_law.py` | `price_of_tolerance.csv` |
| Lemma 1 in 27 cases | `simulation/lemma1.py` | `lemma1.json` |
| Efficiency of the 12 shapes | `simulation/efficiency_range.py` | `efficiency_range_output.txt` |
| Exact thresholds, false alarms | `simulation/detectors.c`, `false_alarms.py` | `noise_runs/`, `false_alarms_output.txt` |
| Table II, scans | `simulation/detectors.c`, `run_detectors.py` | `detectors_results.json` |
| Table II, likelihood ratio, slope window, adaptive chart | `simulation/further_detectors.c` | `further_detectors_delay.txt` |
| Trend scan at higher thresholds | `simulation/detectors.c` | `high_thresholds.txt` |
| Level jumps (Theorem 4) | `simulation/level_jumps.py` | `level_jumps.csv` |
| Gated, frozen and ungated references | `simulation/references.py` | `references_output.txt` |
| Width and noise level of the solar streams | `photovoltaic/` steps 1 to 4 | `results/photovoltaic/envelope_by_stream.csv`, `width_without_model.csv`, `narrower_envelope.csv` |
| Table III and the supplementary solar tables | `photovoltaic/4_faults.py`, `5_tables.py` | `pv_runs.csv.gz`, `pv_tables.txt` |
| Predicted and observed days | `photovoltaic/6_predicted_days.py` | `predicted_days.txt` |

`PROTOCOL.md` gives the settings. Fig. 1 is a diagram without data.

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

Step 3 gives 31 streams: the four arrays and 27 further ones. In three inverters (02, 06, 07) no run of 365 days fits after the training period, so the paper reports 24 further streams.

## Reproducibility

All random numbers have fixed seeds. On 26 December 2026 everything was repeated from zero with the scripts of this repository:

- **Simulations** (Linux, x86-64, Python 3.13, numpy 2.5.5, scipy 1.18.1, pandas 3.1.2, scikit-learn 1.10.0, cvxpy 1.10.0). The noise runs, detector delays, reference results, law, price and level jumps are identical to the results of the earlier runs. The quadratic programs of Lemma 1 agree to about ten digits.
- **Solar part** (Linux, 64-bit ARM, Python 3.10, pvlib 0.15.2), from the raw files. All 162,316 runs give the same alarm day and the same threshold as before, and the tables are identical.
- **Paper.** `check_paper.py` recomputes the reported numbers from the result files, at the precision printed in the paper and its supplement, and all agree.

`compare_results.py` lists, file by file, how a new rerun differs from the saved results. Other compilers, processors or package versions can change the last digits, and figures can differ by single pixels.

## Licence

MIT, see `LICENSE`. The licence covers the code and the saved results, not the raw data.

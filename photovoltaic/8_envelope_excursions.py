"""Step 8, drift outside the envelope (Section VI-C; supplement, Table S4).

Share of 90-day windows whose least-squares slope lies outside the 1/99 envelope of step 3, in the training period (2 % by
construction) and in the test period of the four Alice Springs arrays; and the share of the no-fault runs of step 4 with an
alarm, split by whether the run contains a window that falls faster than the envelope allows.

Usage: python3 8_envelope_excursions.py
Input in $OUT/photovoltaic: streams/clean_<array>.csv.gz, envelope_by_stream.csv (step 3) and pv_runs.csv.gz (step 4).
Output in $OUT/photovoltaic: envelope_windows.csv, envelope_runs.csv; the printed summary is saved as envelope_output.txt."""
import os
import numpy as np, pandas as pd

OUT = os.path.join(os.environ.get("OUT", "rerun"), "photovoltaic"); DATA = os.path.join(OUT, "streams"); H = 90; D = 365
env = pd.read_csv(os.path.join(OUT, "envelope_by_stream.csv")).set_index("stream")
runs = pd.read_csv(os.path.join(OUT, "pv_runs.csv.gz"))
runs = runs[(runs.fault == "none") & (runs.share == 0.1)]


def window_slopes(y):
    """least-squares slope over every window of H calendar days (at least H/2 valid days), NaN where not defined; as in step 3"""
    t = np.arange(len(y), dtype=float); ok = np.isfinite(y).astype(float); yy = np.where(ok > 0, y, 0.0)
    C = [np.r_[0.0, np.cumsum(v)] for v in (ok, ok * t, ok * t * t, yy, yy * t)]; a = np.arange(0, max(1, len(y) - H + 1))
    n, St, Stt, Sy, Sty = [c[a + H] - c[a] for c in C]; den = n * Stt - St ** 2; g = (n >= H / 2) & (den > 0)
    out = np.full(len(a), np.nan); out[g] = (n * Sty - St * Sy)[g] / den[g]; return out


rows = []; tab = []
for name in ("AS11", "AS13", "AS14", "AS33"):
    d = pd.read_csv(os.path.join(DATA, f"clean_{name}.csv.gz")); e = env.loc[name]
    x = d.log_level.where(~d.outage.astype(bool)).values.astype(float); seg = d.segment.values
    valid = np.where(np.isfinite(x))[0]; end = valid[int(e.train_days) - 1] + 1                       # first calendar index of the test period
    lo, hi = -e.rho_minus_pct_per_month / 3044.0, e.rho_plus_pct_per_month / 3044.0                   # log units per day
    sl = np.full(len(x), np.nan)                                                                    # slope of the window starting at each day
    for j in np.unique(seg):
        i = np.where(seg == j)[0]
        if len(i) >= H: s = window_slopes(np.where(seg == j, x, np.nan)[i[0]:i[-1] + 1]); sl[i[0]:i[0] + len(s)] = s
    start = np.arange(len(x)); tr = (start + H <= end) & np.isfinite(sl); te = (start >= end) & np.isfinite(sl)
    row = dict(array=name, train_windows=int(tr.sum()), test_windows=int(te.sum()))
    for lab, m in (("train", tr), ("test", te)):
        row[lab + "_below"] = float((sl[m] < lo).mean()); row[lab + "_above"] = float((sl[m] > hi).mean()); row[lab + "_outside"] = row[lab + "_below"] + row[lab + "_above"]
    # runs of the paper: index among the valid, live days -> calendar index
    y = 100 * d.log_level.values.astype(float); ok = (~d.outage.astype(bool)).values & np.isfinite(y); cal = np.where(ok)[0]; cal = cal[y[cal] > -69.3]
    for det in ("scan 1/99", "trend 10/90", "yoy", "cusum"):
        g = runs[(runs.stream == name) & (runs.det == det)]
        for nu, first in zip(g.onset.values, g["first"].values):
            a, b = cal[nu], cal[min(nu + D, len(cal) - 1)]; w = sl[a:max(a, b - H + 1)]; w = w[np.isfinite(w)]
            tab.append(dict(array=name, det=det, onset=int(nu), alarm=bool(first >= 0), below=bool((w < lo).any()), above=bool((w > hi).any()), share_below=float((w < lo).mean()) if len(w) else np.nan))
    rows.append(row)
R = pd.DataFrame(rows); print(R.round(3).to_string(index=False)); R.to_csv(os.path.join(OUT, "envelope_windows.csv"), index=False, float_format="%.4g")
T = pd.DataFrame(tab); T.to_csv(os.path.join(OUT, "envelope_runs.csv"), index=False)
print("\nno-fault runs (target 10 %): alarm share by whether the run contains a 90-day window that falls faster than the envelope")
g = T.groupby(["det", "below"]).alarm.agg(["mean", "size"]).round(3); print(g.to_string())
print("\nby array, scan 1/99"); print(T[T.det == "scan 1/99"].groupby(["array", "below"]).alarm.agg(["mean", "size"]).round(3).to_string())
print("\nshare of runs with such a window:", T[T.det == "scan 1/99"].groupby("array").below.mean().round(3).to_dict(), "all:", round(float(T[T.det == "scan 1/99"].below.mean()), 3))
print("pooled windows: train outside %.4f (below %.4f), test outside %.4f (below %.4f)" % (
    np.average(R.train_outside, weights=R.train_windows), np.average(R.train_below, weights=R.train_windows), np.average(R.test_outside, weights=R.test_windows), np.average(R.test_below, weights=R.test_windows)))

"""Step 7, the price of tolerance on measured noise (Section VI-B, Table III; supplement, Table S2). Protocol: PROTOCOL.md, 6.

The residuals of the four Alice Springs arrays, with their slow trend removed, serve as noise. A drift inside a known envelope
and a ramp fault are added, and the scan and the trend scan are run in cone coordinates. On a base that rises by a per step in
cone coordinates the delay should follow the effective rate r - sqrt(r a), so the ratio of the delays on the least favourable
base (a = w) and on the falling base (a = 0) should equal the price of tolerance (1 - sqrt(w/r))^(-2/3).

Usage: python3 7_price_on_measured_noise.py [window]     window: days of the centred median that removes the trend (181)
Input: $OUT/photovoltaic/streams/clean_<array>.csv.gz from step 3.
Output in $OUT/photovoltaic: price_runs_<window>.csv.gz (one row per run) and price_summary_<window>.json."""
import json, os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(os.environ.get("OUT", "rerun"), "photovoltaic"); DATA = os.path.join(OUT, "streams")
WIN = int(sys.argv[1]) if len(sys.argv) > 1 else 181
sys.path.insert(0, HERE)
from detectors import families, scan_stats, D

RHO = 0.025; W = 2 * RHO                                    # envelope in noise units per day
BASES = {"A falling": 0.0, "B constant": RHO, "C least favourable": W}      # slope in cone coordinates
RATIOS = [1.5, 2.0, 4.0, 8.0]; STEP = 30; START = 730; GAP = D + 90; NBOOT = 2000; BLOCK = 13
ARRAYS = ["AS11", "AS13", "AS14", "AS33"]; LS = np.arange(3, 513)


def mad_sd(e):
    e = e[np.isfinite(e)]; return 1.4826 * np.median(np.abs(e - np.median(e)))


def noise(name):
    """detrended, standardised residuals of one array"""
    d = pd.read_csv(os.path.join(DATA, f"clean_{name}.csv.gz")); ok = (~d.outage.astype(bool)) & d.log_level.notna()
    y = 100 * d.log_level[ok].values.astype(float); seg = d.segment[ok].values; live = y > -69.3; y, seg = y[live], seg[live]
    e = np.empty_like(y)
    for s in np.unique(seg):
        i = seg == s; m = pd.Series(y[i]).rolling(WIN, center=True, min_periods=60).median().values
        m = np.where(np.isfinite(m), m, np.nanmedian(y[i])); e[i] = y[i] - m
    phi = float(np.clip(np.corrcoef(e[:-1], e[1:])[0, 1], 0, 0.95)); s = mad_sd(e) * np.sqrt((1 + phi) / (1 - phi))
    return e / s, s, phi


def scan_parts(F):
    """S[f]: response of the scan to a unit rising slope; R[d, f]: response to a unit falling ramp d days after the onset"""
    S = np.zeros(len(F)); R = np.zeros((D + 1, len(F)), np.float32); d = np.arange(D + 1)
    for f, (j, kap, a, c, nv) in enumerate(F):
        j = int(j); a = int(a); p = np.arange(a, 1); q = p + j; v = np.where(q <= 0, q, (1 - kap) * q).astype(float) - c
        S[f] = (p * v).sum() / nv; L = len(v); i = np.arange(L, dtype=float)
        Sv = np.r_[np.cumsum(v[::-1])[::-1], 0.0]; Siv = np.r_[np.cumsum((i * v)[::-1])[::-1], 0.0]
        qq = L - 1 - d; ok = qq >= 0; qv = qq[ok]
        R[ok, f] = -(Siv[qv] - qv * Sv[qv]) / nv; R[~ok, f] = -(Siv[0] - qq[~ok] * Sv[0]) / nv
    return S.astype(np.float32), R


def trend_all(x, n):
    T = len(x); i = np.arange(T, dtype=float); S0 = np.r_[0, np.cumsum(x)]; S1 = np.r_[0, np.cumsum(x * i)]; e = np.arange(n, T)
    Z = np.full((T - n, len(LS)), -np.inf, np.float32)
    for f, L in enumerate(LS):
        ok = e - L + 1 >= 0; ee = e[ok]; c = ee - (L - 1) / 2; nv = np.sqrt(L * (L * L - 1.) / 12)
        Z[ok, f] = -((S1[ee + 1] - S1[ee + 1 - L]) - c * (S0[ee + 1] - S0[ee + 1 - L])) / nv
    return Z


def trend_parts():
    S = np.zeros(len(LS), np.float32); R = np.zeros((D + 1, len(LS)), np.float32); d = np.arange(D + 1)[:, None]
    for f, L in enumerate(LS):
        p = np.arange(-L + 1, 1) + (L - 1) / 2; nv = np.sqrt(L * (L * L - 1.) / 12); S[f] = -nv
        R[:, f] = (np.clip(np.arange(-L + 1, 1)[None, :] + d, 0, None) * p[None, :]).sum(1) / nv
    return S, R


F = families(); SS, RS = scan_parts(F); ST, RT = trend_parts(); rows = []; info = {}
for name in ARRAYS:
    z, s, phi = noise(name); T = len(z); on = np.arange(START, T - D - 1, STEP); info[name] = dict(days=int(T), noise_level_pct=float(s), phi=phi, runs=int(len(on)))
    far = np.abs(on[:, None] - on[None, :]) > GAP
    for det, Z, S, R in (("scan", scan_stats(z, F, START)[1], SS, RS), ("trend", trend_all(z, START), ST, RT)):
        paths = {}                                           # (base, ratio) -> [run, day] running statistic
        for b, a in BASES.items():
            for q in [0.0] + RATIOS:
                P = np.empty((len(on), D + 1), np.float32)
                for i, nu in enumerate(on):
                    P[i] = (Z[nu - START:nu - START + D + 1] + a * S[None, :] + (q * W) * R).max(1)
                paths[b, q] = P
        m0 = paths["A falling", 0.0].max(1)
        x = np.array([np.quantile(m0[far[i]], 0.9) if far[i].any() else np.nan for i in range(len(on))])
        for (b, q), P in paths.items():
            hit = P > x[:, None]; first = np.where(hit.any(1), hit.argmax(1), -1)
            rows += [(name, det, b, q, int(nu), int(fd), float(xx)) for nu, fd, xx in zip(on, first, x) if np.isfinite(xx)]
    print(name, info[name], flush=True)

runs = pd.DataFrame(rows, columns="array det base ratio onset first thr".split()); runs.to_csv(os.path.join(OUT, f"price_runs_{WIN}.csv.gz"), index=False)


def med(g):
    v = np.where(g["first"].values >= 0, g["first"].values, 9999.0); return float(np.median(v))


def reff(q, a): r = q * W; return r - np.sqrt(r * a)


out = {"window": WIN, "arrays": info, "rows": [], "price": []}
rng = np.random.default_rng(20261230)
for det in ("scan", "trend"):
    dd = runs[runs.det == det]
    for scope in ARRAYS + ["all"]:
        g = dd if scope == "all" else dd[dd.array == scope]; x = float(g[g.base == "A falling"].groupby("onset").thr.first().median()) if scope != "all" else float(g.thr.median())
        for b, a in BASES.items():
            nf = g[(g.base == b) & (g.ratio == 0)]; out["rows"].append(dict(det=det, scope=scope, base=b, ratio=0.0, runs=len(nf), alarm_share=float((nf["first"] >= 0).mean()), median_delay=None, predicted=None, thr=x))
            for q in RATIOS:
                h = g[(g.base == b) & (g.ratio == q)]
                out["rows"].append(dict(det=det, scope=scope, base=b, ratio=q, runs=len(h), alarm_share=float((h["first"] >= 0).mean()), median_delay=med(h), predicted=float((3 * x * x / reff(q, a) ** 2) ** (1 / 3)), thr=x))
        # price of tolerance: ratio of median delays, bootstrap over blocks of consecutive onsets within arrays
        for q in RATIOS:
            piv = g[g.ratio == q].pivot_table(index=["array", "onset"], columns="base", values="first"); piv = piv.where(piv >= 0, 9999.0)
            keys = [(k, v.values) for k, v in piv.groupby(level="array")]

            def stat(blocks):
                m = np.median(np.vstack(blocks), 0); return m[2] / m[0], m[1] / m[0], m[2] / m[1]

            obs = stat([v for _, v in keys]); bs = []
            for _ in range(NBOOT):
                pick = []
                for _, v in keys:
                    nb = int(np.ceil(len(v) / BLOCK)); st = rng.integers(0, max(1, len(v) - BLOCK + 1), nb)
                    pick.append(np.vstack([v[s0:s0 + BLOCK] for s0 in st])[:len(v)])
                bs.append(stat(pick))
            lo, hi = np.percentile(np.array(bs), [2.5, 97.5], axis=0)
            pred = ((reff(q, 0) / reff(q, W)) ** (2 / 3), (reff(q, 0) / reff(q, RHO)) ** (2 / 3), (reff(q, RHO) / reff(q, W)) ** (2 / 3))
            out["price"].append(dict(det=det, scope=scope, ratio=q, columns=["C/A", "B/A", "C/B"], observed=list(map(float, obs)), low=list(map(float, lo)), high=list(map(float, hi)), predicted=list(map(float, pred)), margin_prediction=float(((q * W) / (q * W - W)) ** (2 / 3))))
json.dump(out, open(os.path.join(OUT, f"price_summary_{WIN}.json"), "w"), indent=1)
for p in out["price"]:
    if p["scope"] == "all": print(p["det"], "r/w", p["ratio"], "C/A obs %.2f [%.2f, %.2f] pred %.2f (margin %.2f) | B/A obs %.2f [%.2f, %.2f] pred %.2f" % (p["observed"][0], p["low"][0], p["high"][0], p["predicted"][0], p["margin_prediction"], p["observed"][1], p["low"][1], p["high"][1], p["predicted"][1]))

"""Every number that the paper and its supplement report from an experiment, recomputed from the result files.
Usage: python3 check_paper.py results      (saved results)      python3 check_paper.py rerun      (your own rerun)
Prints one line per number or table row and stops with an error if one does not match at the precision printed in the paper."""
import json, sys
import numpy as np, pandas as pd
R = sys.argv[1] if len(sys.argv) > 1 else "results"; S, V = R + "/simulation/", R + "/photovoltaic/"; n = [0, 0]


def check(what, paper, value, digits=None):
    """paper: the printed text, or (low, high) for a statement such as 'at most' or 'about'"""
    if isinstance(paper, tuple): ok = paper[0] <= value <= paper[1]; shown = f"{value:.4g}"; paper = f"{paper[0]:g} to {paper[1]:g}"
    else:
        d = len(paper.split(".")[1]) if "." in paper else 0; shown = f"{value:.{d}f}"
        ok = abs(float(paper) - value) <= 0.5001 * 10 ** -d                      # rounding, ties either way
    n[0] += ok; n[1] += not ok; print(f"{'ok   ' if ok else 'WRONG'} {what}: paper {paper}, here {shown}")


def row(what, paper, values):
    p = paper.split("&"); assert len(p) == len(values), what
    ok = all(abs(float(a) - v) <= 0.5001 * 10 ** -(len(a.strip().split(".")[1]) if "." in a else 0) for a, v in zip(p, values))
    n[0] += ok; n[1] += not ok; print(f"{'ok   ' if ok else 'WRONG'} {what}: paper {paper}, here {' & '.join(f'{v:.3g}' for v in values)}")


print("== Lemma 1 (supplement, Geometry)")
g = json.load(open(S + "lemma1.json"))
check("cases", "27", g["n"]); check("largest error of the leading term, %", "8.5", 100 * g["max_lead"]); check("the same at k = 47, %", "3.4", 100 * g["lead_at_k47"])
check("with the correction, %", "0.93", 100 * g["max_corr"]); check("spread over envelopes", (0, 1e-12), g["spread_asym"])

print("== The law and the price (Section VIII-A, Fig. 3)")
law = pd.DataFrame(json.load(open(S + "law.json"))); law["x"] = law["mean"] / law.kstar
for gam, lo, hi in ((1e4, "1.15", "1.16"), (1e6, "1.11", "1.12"), (1e8, "1.08", "1.09")):
    x = law[law.gamma == gam].x; check(f"delay / k*, gamma {gam:.0e}, smallest", lo, x.min()); check(f"delay / k*, gamma {gam:.0e}, largest", hi, x.max())
check("fault speeds r/w, smallest", "1.05", law.q.min()); check("fault speeds r/w, largest", "4", law.q.max()); check("runs per point", "2000", law.nruns.min())
check("naive law / k* at r = 2w", "0.70", ((2 - np.sqrt(2)) / 1) ** (2 / 3))
check("lower bound / k* at r = 2w, gamma 1e4 (below the naive 0.70)", (0, 0.70), (law.lower_bound / law.kstar)[(law.q == 2) & (law.gamma == 1e4)].iloc[0])
p = pd.read_csv(S + "price_of_tolerance.csv"); t = p.pivot_table(index=["k", "gamma"], columns="arm", values="mean_delay"); price = lambda q: (1 - q ** -0.5) ** (-2 / 3)
check("price of tolerance, largest deviation from Corollary 1, % (within 1.2)", (0, 1.2), 100 * np.max(np.abs(t.oracle / t.flat / price(t.index.get_level_values(0).values) - 1)))
e = p.pivot_table(index=["k", "gamma"], columns="arm", values="se"); check("standard error of the ratio", (0, 0.0125), (t.oracle / t.flat * np.sqrt((e.oracle / t.oracle) ** 2 + (e.flat / t.flat) ** 2)).max())
check("price at r = 4w (below 1.6)", (1, 1.6), price(4.0))

print("== False alarms (Section VIII-A)")
N = lambda f: np.loadtxt(S + f"noise_runs/{f}.txt"); null = N("null_const"); th = np.median(null, 0); formula = np.sqrt(2 * np.log(4 * 1e4 * 256 * 12))
check("formula threshold", "6.10", formula); check("exact threshold", "4.69", th[0]); check("pure-noise runs", "2000", len(null)); check("of these above the formula threshold", "1", (null[:, 0] > formula).sum())
for f, name, v in (("null_const", "worst normal path", "0.50"), ("n_rg", "rising at w", "0.13"), ("n_sg", "switching speeds", "0.28"), ("n_crs", "autoregressive, long-run variance", "0.16")): check("alarm probability, " + name, v, (N(f)[:, 0] > th[0]).mean())
for f, name in (("n_ct", "t noise"), ("n_cr", "autoregressive, no correction")): check("alarm probability, " + name + " (nearly every run)", (0.99, 1), (N(f)[:, 0] > th[0]).mean())

print("== Efficiency of the 12 shapes (Section VI)")
eff = open(S + "efficiency_range_output.txt").read(); check("smallest efficiency for r/w in [1.5, 10]", "0.995", float(eff.split("[1.5, 10]: ")[1].split()[0]))
print("== Table II")
Q = ["1.1", "1.25", "1.5", "2", "4", "10"]; D = json.load(open(S + "detectors_results.json")); F = np.array([[float(x.split("(")[0]) for x in l.split()[1:]] for l in open(S + "further_detectors_delay.txt")]); T = np.loadtxt(S + "further_detectors_thresholds.txt")
SE = np.array([[float(x.split("(")[1][:-1]) for x in l.split()[1:]] for l in open(S + "further_detectors_delay.txt")])
d = np.array([D[q]["delay"] for q in Q]).T; se = np.array([D[q]["se"] for q in Q]).T; o = [np.median(N("o" + q)) for q in Q]
check("threshold, shape known, smallest", "4.42", min(o)); check("threshold, shape known, largest", "4.64", max(o)); row("thresholds of the other six", "4.69&4.67&4.53&262.7&3.78&0.98", [th[0], th[1], th[2], T[27], T[2], T[9]])
used = {"scan, shape known": ("40.1&40.0&39.8&39.7&39.2&38.7", d[0]), "scan, 12 shapes": ("40.8&40.3&40.0&39.8&39.5&39.4", d[1]), "trend scan": ("40.1&39.9&39.7&39.5&39.5&39.8", d[2]), "two-block scan": ("43.3&42.7&42.1&41.6&41.5&42.5", d[3]),
        "likelihood ratio": ("79.9&74.5&70.4&66.9&62.8&60.7", F[:, 27]), "one slope window": ("44.8&42.4&40.4&38.8&38.5&41.1", F[:, 2]), "adaptive chart": ("76.4&61.6&52.7&46.0&41.4&42.0", F[:, 9])}
for k, (a, v) in used.items(): row(k, a, v)
check("largest standard error in the table", (0, 0.3), max(se[:4].max(), SE[:, [27, 2, 9]].max())); check("slope window that is best at r = 2w (of 7)", "2", np.argmin(F[3, :7])); check("adaptive chart that is best at r = 2w (of 20)", "2", np.argmin(F[3, 7:27]))


def eta(q):                                                                      # efficiency of the trend scan
    lam = np.linspace(1, 3, 200001); s, m = lam - 1, q - 1; return ((m * (lam / 4 - 1 / 6) - s ** 2 * (lam / 4 - s / 6)) * np.sqrt(12) / lam ** 1.5 / ((q - np.sqrt(q)) / np.sqrt(3))).max()


row("first-order factor of the trend scan", "1.00&1.01&1.02&1.03&1.06&1.10", [eta(float(q)) ** (-2 / 3) for q in Q])
check("the same, largest over all speeds (Proposition 1)", "1.26", eta(1e9) ** (-2 / 3)); check("the same for r <= 2w (Section I)", (1, 1.035), eta(2.0) ** (-2 / 3))
s = d[1]; check("two-block scan against the 12-shape scan, smallest, %", "5", 100 * (d[3] / s - 1).min()); check("largest, %", "8", 100 * (d[3] / s - 1).max())
check("likelihood ratio, % slower, smallest", (50, 60), 100 * (F[:, 27] / s - 1).min()); check("largest", (90, 100), 100 * (F[:, 27] / s - 1).max())
check("slope window for r >= 1.5w, % slower at most", (-5, 5), 100 * (F[2:, 2] / s[2:] - 1).max()); check("at 1.1w, %", "10", 100 * (F[0, 2] / s[0] - 1))
check("adaptive chart at 4w, %", "5", 100 * (F[4, 9] / s[4] - 1)); check("at 10w, %", "7", 100 * (F[5, 9] / s[5] - 1)); check("at 2w, %", "16", 100 * (F[3, 9] / s[3] - 1)); check("at 1.1w, times", (1.8, 2), F[0, 9] / s[0])
check("adaptive chart with 7 points, shortest delay", "65", F[:, 7].min()); check("longest delay (90)", (88, 91), F[:, 7].max())
H = np.loadtxt(S + "high_thresholds.txt"); f12 = H[np.isclose(H[:, 0], 6.1), 6].mean() / 40; check("12 shapes, formula threshold, delay / k*", "1.22", f12)
r = {x: H[np.isclose(H[:, 0], x) & (H[:, 1] == 10)][0] for x in (4.67, 8, 12, 16)}; row("trend scan / known shape at r = 10w, thresholds 4.67, 8, 12, 16", "0.98&1.04&1.07&1.08", [v[9] / v[3] for v in r.values()])

print("== Level jumps (Section VIII-A)")
b = pd.read_csv(S + "level_jumps.csv").pivot(index="gamma", columns="Lambda", values="mean_delay"); row("extra delay (theory 30)", "30.0&30.1&30.0", (b[1.8] - b[0]).tolist())
print("== References (Section VIII-A and supplement, Table IV)")
for q, whole, rows in ((2, "12.0", {"gated_0.5": "1.33&1.33", "gated_0.05": "0.41&0.41", "frozen_0.5": "1.99&1.99", "frozen_0.05": "0.75&0.75", "capped_0.5": "1.99&8.02", "capped_0.05": "0.75&4.64"}),
                       (4, "6.9", {"gated_0.5": "0.95&0.95", "gated_0.05": "0.45&0.45", "frozen_0.5": "1.46&1.46", "frozen_0.05": "0.76&0.76", "capped_0.5": "1.46&5.43", "capped_0.05": "0.76&4.02"})):
    x = json.load(open(S + f"references_{q}.json")); check(f"r = {q}w, whole fault", whole, x["fault3k"])
    for k, a in rows.items(): row(f"r = {q}w, {k}", a, x[k]["mean"][:2])
    if q == 2: check("open steps after the onset", "32", x["gated_0.5"]["mean"][2]); check("bound on them", "50", x["Nbound"]); check("gate level", "3.46", x["xg"]); check("bound, cap 0.5", "25.0", 0.5 * x["Nbound"]); check("bound, cap 0.05", "2.5", 0.05 * x["Nbound"])

print("== Photovoltaic streams (Section VIII-B)")
E = pd.read_csv(V + "envelope_by_stream.csv").set_index("stream"); A = E[E.index.str.startswith("AS")]; W = E.rho_minus_pct_per_month + E.rho_plus_pct_per_month; nar = pd.read_csv(V + "narrower_envelope.csv").set_index("stream"); nm = pd.read_csv(V + "width_without_model.csv")
yrs = (pd.to_datetime(A.last_day) - pd.to_datetime(A.first_day)).dt.days / 365.25; check("shortest record, years", "13", yrs.min()); check("longest record, years", "17", yrs.max())
check("median width, four arrays", "6.0", W[A.index].median()); check("the same without a model", "9.7", nm.width_pct_per_month.median()); check("narrower envelope", "3.2", nar.loc[A.index].width_10_90_pct_per_month.median()); check("median width, further streams", "12.7", W[~W.index.str.startswith("AS") & W.index.isin(nar.index)].median())
check("noise level, smallest, %", "2.0", A.noise_longrun_pct.min()); check("noise level, largest, %", "2.8", A.noise_longrun_pct.max())
share = 100 * 4.65 * A.noise_longrun_pct * np.sqrt(12 / 90 ** 3) / (W[A.index] / 30.44); check("noise share of the width, smallest, %", "12", share.min()); check("largest, %", "22", share.max())
P = pd.read_csv(V + "pv_runs.csv.gz"); P["hit"] = P["first"] >= 0; C = ["scan 1/99", "scan 10/90", "trend 10/90", "cusum", "adaptive", "yoy"]
m = P[(P.group == "pvlib") & (P.share == .1)]; tr = P[(P.group == "pvlib") & (P.share == 0)]; ix = P[(P.group == "index") & (P.share == 0)]; sh = lambda x: x.groupby(["fault", "det", "stream"]).hit.mean()
check("further streams", "24", ix.stream.nunique()); check("runs per fault, four arrays", "200", len(m[(m.det == "yoy") & (m.fault == "none")])); check("smallest threshold, noise units", "7", tr[tr.det == "scan 1/99"].thr.min()); check("largest", "24", tr[tr.det == "scan 1/99"].thr.max())
days = {}
for k, a in A.iterrows():
    z = tr[(tr.stream == k) & (tr.det == "scan 1/99") & (tr.fault == "soil 0.5%/d")]; fall, wd = a.rho_minus_pct_per_month / 30.44, W[k] / 30.44
    lag = lambda b: (3 * z.thr.iloc[0] ** 2 * a.noise_longrun_pct ** 2 / (.5 - np.sqrt(.5 * b)) ** 2) ** (1 / 3); days[k] = [lag(fall), lag(wd), z[z.hit]["first"].median()]
for i, (w_, a) in enumerate((("predicted days, constant level", "45&59&49&20"), ("predicted days, worst case", "60&171&59&25"), ("observed days", "41&55&47&17"))): row(w_, a, [v[i] for v in days.values()])
for f, a in (("deg 2%/yr", "0.03"), ("deg 5%/yr", "0.07"), ("soil 0.05%/d", "0.24"), ("soil 0.1%/d", "0.48"), ("soil 0.2%/d", "0.96"), ("soil 0.5%/d", "2.39")):
    v = float(f.split()[1].split("%")[0]); check("Table III, r/w, median over the runs, " + f, a, np.median((v / 365.25 if "yr" in f else v) * 30.44 / W[m[(m.det == "yoy") & (m.fault == f)].stream]))
M = sh(m).groupby(["fault", "det"]).mean().unstack()
for f, a in (("none", "0.32&0.30&0.31&0.29&0.27&0.28"), ("deg 2%/yr", "0.33&0.32&0.32&0.37&0.29&0.44"), ("deg 5%/yr", "0.33&0.34&0.39&0.64&0.34&0.54"), ("soil 0.05%/d", "0.44&0.75&0.76&0.83&0.70&0.83"), ("soil 0.1%/d", "0.62&0.83&0.83&1.00&0.83&0.97"),
             ("soil 0.2%/d", "0.97&1.00&1.00&1.00&0.83&1.00"), ("soil 0.5%/d", "1.00&1.00&1.00&1.00&0.98&1.00"), ("step 10%", "0.65&0.67&0.66&0.83&0.65&0.83")): row("Table III, " + f, a, M.loc[f, C].tolist())
row("Table III, median delay", "27&32&34&66&28&31", m[m.hit & (m.fault == "soil 0.5%/d")].groupby("det")["first"].median()[C].tolist())
s = sh(tr); u = s.groupby(["fault", "det"]); me, lo, hi, md = u.mean().unstack(), u.min().unstack(), u.max().unstack(), tr[tr.hit].groupby(["fault", "det"])["first"].median().unstack()
print("== Supplement, photovoltaic tables")
TV = """none|0.21 0.00 0.57 179&0.19 0.00 0.46 184&0.17 0.00 0.41 132&0.12 0.00 0.25 244&0.25 0.00 0.57 168&0.03 0.00 0.10 269
deg 2%/yr|0.21 0.00 0.57 175&0.19 0.00 0.46 181&0.32 0.00 0.57 158&0.22 0.00 0.55 260&0.25 0.00 0.57 168&0.07 0.00 0.27 225
deg 5%/yr|0.21 0.00 0.57 172&0.23 0.00 0.64 169&0.39 0.00 0.66 152&0.52 0.27 0.90 291&0.25 0.00 0.57 167&0.18 0.00 0.39 274
soil 0.05%/d|0.23 0.00 0.64 141&0.66 0.29 0.96 190&0.69 0.29 1.00 146&1.00 1.00 1.00 216&0.43 0.00 1.00 175&0.96 0.83 1.00 222
soil 0.1%/d|0.52 0.00 1.00 192&1.00 0.98 1.00 158&0.99 0.97 1.00 144&1.00 1.00 1.00 158&0.59 0.03 1.00 132&1.00 1.00 1.00 134
soil 0.2%/d|0.97 0.86 1.00 126&1.00 1.00 1.00 90&1.00 1.00 1.00 78&1.00 1.00 1.00 113&1.00 0.98 1.00 102&1.00 1.00 1.00 75
soil 0.5%/d|1.00 1.00 1.00 46&1.00 1.00 1.00 43&1.00 1.00 1.00 38&1.00 1.00 1.00 72&1.00 1.00 1.00 35&1.00 1.00 1.00 40
step 5%|0.24 0.00 0.68 94&0.34 0.15 0.71 59&0.43 0.10 0.76 32&0.86 0.54 1.00 212&0.32 0.00 0.75 64&0.39 0.12 1.00 113
step 10%|0.37 0.02 1.00 7&0.62 0.36 1.00 28&0.66 0.32 0.96 14&1.00 1.00 1.00 134&0.54 0.17 1.00 6&0.81 0.31 1.00 48"""
for l in TV.split("\n"):
    f, a = l.split("|"); row("Table V, " + f, "&".join(a.replace("&", " ").split()), [x for c in C for x in (me.loc[f, c], lo.loc[f, c], hi.loc[f, c], md.loc[f, c])])
check("no fault, training thresholds, smallest mean share, %", "3", 100 * me.loc["none", C].min()); check("largest mean share, %", "25", 100 * me.loc["none", C].max()); check("largest share on one array, %", "57", 100 * hi.loc["none", C].max())
X = sh(ix).groupby(["fault", "det"]).mean().unstack()
for f, a in (("none", "0.50&0.52&0.62&0.23&0.23&0.46"), ("deg 5%/yr", "0.50&0.52&0.62&0.44&0.25&0.50"), ("soil 0.1%/d", "0.60&0.72&0.79&1.00&0.55&0.92"), ("soil 0.2%/d", "0.84&1.00&1.00&1.00&0.82&0.99"), ("soil 0.5%/d", "1.00&1.00&1.00&1.00&0.96&1.00")): row("Table VI, " + f, a, X.loc[f, C].tolist())
check("further streams, no fault, smallest share, %", "23", 100 * X.loc["none", C].min()); check("largest share, %", "62", 100 * X.loc["none", C].max())
print(f"\n{n[0]} checks agree with the paper, {n[1]} do not."); sys.exit(1 if n[1] else 0)

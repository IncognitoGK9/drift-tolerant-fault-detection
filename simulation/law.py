"""Mean delay of the scan (shape known, formula threshold) against k* on the least favourable stream (Fig. 6(a), Theorems 1 and 2).
w = 0.02; r/w = 1.05 to 4; gamma = 1e4, 1e6, 1e8; 2,000 runs per point. The slowest script here."""
import json, os, time
import numpy as np
from geometry import build_templates, finite_lower_bound, gauss_threshold, geometric_lags, kstar, run_scan
OUT = os.path.join(os.environ.get("OUT", "rerun"), "simulation"); os.makedirs(OUT, exist_ok=True)
w = 0.02; gammas = [1e4, 1e6, 1e8]; res = []
for q in [1.05, 1.10, 1.25, 2.0, 4.0]:
    t0 = time.time()
    ks = {g: kstar(q * w, w, g) for g in gammas}
    lags = geometric_lags(int(1.8 * ks[1e8]), ratio=1.03)
    tm = build_templates(lags, [q])
    Pmax = max(t[2] for t in tm); H = Pmax + 200; Tmax = int(4 * ks[1e8])
    th = {g: gauss_threshold(g, len(tm)) for g in gammas}
    out, pre, cens = run_scan(tm, q, w, H, Tmax, 2000, 11, th)
    for g in gammas:
        d = np.array(out[g], float)
        lb = finite_lower_bound(g, q * w, w, hist=H)[0]
        res.append(dict(q=q, gamma=g, kstar=ks[g], lower_bound=lb, mean=float(d.mean()), se=float(d.std(ddof=1) / np.sqrt(len(d))),
                                nruns=len(d), pre=pre[g], cens=cens[g], ntempl=len(tm)))
    print("r/w", q, round(time.time() - t0, 1), "s", flush=True)
    json.dump(res, open(os.path.join(OUT, "law.json"), "w"), indent=1)

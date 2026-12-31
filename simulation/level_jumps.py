"""Level jumps (Theorem S1): the delay of the band scan against that of the scan without jumps.
Noise level 1, rho_- = rho_+ = 0.015 (w = 0.03), r = 3w, jump allowance Lambda = 1.8 (0.9 each way), so n* = Lambda / (r - w) = 30.
For every lag up to 220 the template is the residual of the relaxed problem of Theorem S1 on a window that starts 150 steps before
the assumed onset (cvxpy, Clarabel), centred by the largest value over all normal paths of the window (linear programme, HiGHS).
2,000 runs; threshold sqrt(2 log(4 gamma J)). Lambda = 0 is the scan without jumps."""
import os, time
import numpy as np, cvxpy as cp, scipy.sparse as sp
from scipy.optimize import linprog
from scipy.signal import fftconvolve
OUT = os.path.join(os.environ.get("OUT", "rerun"), "simulation"); os.makedirs(OUT, exist_ok=True)
RM = RP = 0.015; W_ = RM + RP; K = 3.0; R = K * W_; M = R - W_; LM = LP = 0.9; LAM = LM + LP; NST = LAM / M
P = 150; J = 220; H = 420; GAMMAS = [1e4, 1e6, 1e12]; TR = 2000; rng = np.random.default_rng(20261103)
REFF = R - np.sqrt(R * W_); kst = lambda g: (6 * np.log(g) / REFF ** 2) ** (1 / 3)
def template(j, lam):
    t = np.arange(-P, j + 1); D = cp.Variable(len(t)); inc = cp.diff(D); post = (t[1:] >= 1)
    cons = [inc[~post] >= -W_, inc[post] >= M] if (~post).any() else [inc >= M]
    obj = cp.sum_squares(cp.pos(-D)) + cp.sum_squares(cp.pos(D - lam))
    cp.Problem(cp.Minimize(obj), cons).solve(solver=cp.CLARABEL)
    d = D.value; ds = -np.maximum(-d, 0) + np.maximum(d - lam, 0); v = -ds; n = len(v)
    i, k = np.triu_indices(n, 1); h = (k - i).astype(float); rows = np.arange(len(i))
    A = sp.csr_matrix((np.r_[np.ones(len(i)), -np.ones(len(i))], (np.r_[rows, rows], np.r_[k, i])), shape=(len(i), n))
    Aub = sp.vstack([A, -A]); lp_, lm_ = (LP, LM) if lam > 0 else (0.0, 0.0); bub = np.r_[lp_ + RP * h, lm_ + RM * h]
    bounds = [(0, 0)] + [(None, None)] * (n - 1)
    lp = linprog(-v, A_ub=Aub, b_ub=bub, bounds=bounds, method="highs")
    return v, -lp.fun, float(np.sqrt((ds ** 2).sum()))
def pair(lam, nh):
    """noise-free faulty path and twin over T = -H..Tmax (onset 0), pause pair for horizon nh"""
    T = np.arange(-H, 400); nst = lam / M; lead = (nh - nst) * (np.sqrt(K) - 1); t0 = W_ * lead / M
    bu = (LP if lam > 0 else 0) * np.clip((T - t0) / max(nst, 1e-9), 0, 1); bd = (LM if lam > 0 else 0) * np.clip((T - t0) / max(nst, 1e-9), 0, 1)
    b = RP * T + bu; x = np.where(T <= -lead, b, RP * (-lead) - RM * (T + lead) - bd)
    return T, b - R * np.maximum(T, 0), x
rows = ["Lambda,gamma,log_gamma,nstar,kstar,threshold,pred_matched,mean_delay,se,median_delay,censored,fa_twin_2gamma_proxy"]
for lam in [LAM, 0.0]:
    t0 = time.time(); TPL = [template(j, lam) for j in range(1, J + 1)]
    T, f, x = pair(lam, (lam / M) + kst(1e6)); on = H
    for name, mean in [("fault", f), ("twin", x)]:
        Y = mean[None, :] + rng.standard_normal((TR, len(T)))
        S = np.full((TR, len(T)), -np.inf)
        for j, (v, h, d) in enumerate(TPL, start=1):
            if d <= 1e-9: continue                                          # lags inside the pause: no evidence yet
            c = fftconvolve(Y, v[None, ::-1], mode="valid", axes=1)      # c[:, s] = <Y[s:s+len(v)], v>, window ends at s+len(v)-1
            Z = (c - h) / np.sqrt((v ** 2).sum()); e0 = len(v) - 1
            S[:, e0:] = np.maximum(S[:, e0:], Z)
        if name == "twin": Ztwin = S
        else: Sf = S
    for g in GAMMAS:
        x_g = np.sqrt(2 * np.log(4 * g * J))
        dd = [d for (_, _, d) in TPL]; pm = next((j for j, d in enumerate(dd, start=1) if d >= x_g), None)
        post = Sf[:, on + 1:]; hit = post > x_g; ok = hit.any(1); first = np.where(ok, hit.argmax(1) + 1, post.shape[1])
        fa = (Ztwin[:, on - 60:] > x_g).any(1).mean()
        rows.append(f"{lam:g},{g:.0e},{np.log(g):.3f},{lam / M:.2f},{kst(g):.2f},{x_g:.4f},{pm},{first.mean():.3f},{first.std() / np.sqrt(TR):.3f},{np.median(first):.1f},{(~ok).mean():.4f},{fa:.4f}")
        print(rows[-1], f"[{time.time() - t0:.0f}s]", flush=True)
open(os.path.join(OUT, "level_jumps.csv"), "w").write("\n".join(rows) + "\n")

"""Compares a rerun with the saved results, file by file. Usage: python3 compare_results.py rerun
Text and tables: every number is compared; the largest relative difference is printed. Figures: pixel by pixel."""
import gzip, os, re, sys
import numpy as np
A, B = "results", sys.argv[1] if len(sys.argv) > 1 else "rerun"
NUM = re.compile(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?"); TIME = re.compile(r"\[\d+s\]"); bad = 0


def text(p):
    return TIME.sub("", (gzip.open(p, "rt") if p.endswith(".gz") else open(p)).read())


for root, _, files in sorted(os.walk(A)):
    for f in sorted(files):
        a = os.path.join(root, f); b = os.path.join(B, os.path.relpath(a, A))
        if not os.path.exists(b): print(f"{'NOT RERUN':22s}{a}"); continue
        if f.endswith(".png"):
            import matplotlib.pyplot as plt
            x, y = plt.imread(a), plt.imread(b); d = np.abs(x - y).max() if x.shape == y.shape else np.inf
            r = "same" if d == 0 else f"pixels differ, {d:.2g}"
        else:
            s, t = text(a), text(b); r = "same"
            if s != t:
                u, v = NUM.findall(s), NUM.findall(t)
                if len(u) != len(v) or NUM.sub("", s).split() != NUM.sub("", t).split(): r = "DIFFERENT"; bad += 1
                else:
                    u, v = np.array(u, float), np.array(v, float); r = f"numbers within {np.max(np.abs(u - v) / np.maximum(np.maximum(np.abs(u), np.abs(v)), 1e-9)):.1e}"
        print(f"{r:28s}{a}")
sys.exit(1 if bad else 0)

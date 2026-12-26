"""Templates of the matched scan (Section V): the direction v(j, kappa) = m - (projection of m on the nondecreasing sequences),
where m rises with slope 1 up to the assumed onset, j steps before the present, and has slope 1 - kappa after it."""
import numpy as np
KAPPA_GRID = [1.25 * 1.26 ** i for i in range(12)]           # the 12 shapes, 1.25 to 16


def template(j, kappa):
    """Block start offset a (<=0, relative to e) and coefficients of v on the two linear pieces, and ||v||.
    m(p) = q for q<=0, (1-kappa) q for q>0, q = p + j, p = position relative to e (p<=0)."""
    n = int(j * (np.sqrt(kappa) + 1) * 2) + 20
    p = np.arange(-n + 1, 1); q = p + j; m = np.where(q <= 0, q, (1 - kappa) * q).astype(float)
    suf = np.cumsum(m[::-1])[::-1] / np.arange(len(m), 0, -1)       # mean of m[s..end]
    s = int(np.argmax(suf)); c = suf[s]; a = int(p[s])                # isotonic fit of last block = max suffix mean
    v = m[s:] - c
    return a, c, float(np.sqrt((v ** 2).sum()))

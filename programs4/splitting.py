"""splitting.py: numerical test of Section 4.8 (Lemma 6, Corollaries 4.4, 4.5, 4.8). NOT a part of any proof. Needs numpy and scipy.
usage: python splitting.py [seed]      (about two minutes)

1. Lemma 6 on random pairs of vectors and random orthogonal splittings: largest value of (left side - right side).
   With the condition on the signs it must be <= 0 up to rounding; without the condition it is clearly positive (control).
2. Smallest value of kappa(V) - T_d(N) that a descent from random starts finds inside three families. It must be >= 0 up to rounding.
   The families: all coordinates >= 0; vectors (cos t z, sin t z) in a sum of two planes; products of two vectors of the plane."""
import sys
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
alpha = lambda s: 2 / np.pi * np.arcsin(np.clip(np.abs(s), 0, 1))
unit = lambda v: v / np.linalg.norm(v, axis=-1, keepdims=True)

def T(d, N):
    k, r = divmod(N, d)
    return d * k * (k - 1) // 2 + r * k

def kappa(V):
    G = alpha(V @ V.T)
    return (G.sum() - np.trace(G)) / 2

def lemma8(runs):
    good = bad = -9.0
    for _ in range(runs):
        n = int(rng.integers(2, 6)); size = rng.integers(1, 4, n)                    # n parts of dimension 1 to 3
        part = np.repeat(np.arange(n), size); d = len(part)
        x = unit(rng.normal(size=d) * rng.random(n)[part] ** 2); y = unit(rng.normal(size=d) * rng.random(n)[part] ** 2)
        X = np.array([x * (part == m) for m in range(n)]); r = np.linalg.norm(X, axis=1)
        p = alpha(r) / alpha(r).sum()
        bad = max(bad, (p * alpha(X @ y / r)).sum() - alpha(x @ y))
        y = y * np.where(X @ y < 0, -1, 1)[part]                                     # now all products are >= 0
        good = max(good, (p * alpha(X @ y / r)).sum() - alpha(x @ y))
    return good, bad

def smallest(family, n, d, N, starts):
    best = 9.0
    for _ in range(starts):
        r = minimize(lambda q: kappa(family(q.reshape(N, n))), rng.normal(size=N * n), method="L-BFGS-B", options=dict(maxiter=300))
        best = min(best, r.fun - T(d, N))
    return best

corner = lambda q: unit(np.abs(q) + 1e-12)                                           # Corollary 4.4
def comparable(q):                                                                   # Corollary 4.5, R^4 = plane + plane: (cos t z, sin t z)
    z = unit(q[:, :2]); t = q[:, 2:3]
    return np.hstack([np.abs(np.cos(t)) * z, np.abs(np.sin(t)) * z])
product = lambda q: np.einsum('ni,nj->nij', unit(q[:, :2]), unit(q[:, 2:4])).reshape(len(q), 4)   # Corollary 4.8

if __name__ == "__main__":
    g, b = lemma8(100000)
    print("Lemma 6, 100000 random splittings: left - right at most %.1e with the condition on the signs, %.3f without it" % (g, b))
    for N in (5, 6, 7, 9, 10, 13):
        print("N = %2d, smallest kappa - T found: coordinates >= 0 in R^3 %.1e, in R^4 %.1e, in R^5 %.1e; two planes %.1e; products %.1e"
              % (N, smallest(corner, 3, 3, N, 10), smallest(corner, 4, 4, N, 10), smallest(corner, 5, 5, N, 10),
                 smallest(comparable, 3, 4, N, 10), smallest(product, 4, 4, N, 10)))

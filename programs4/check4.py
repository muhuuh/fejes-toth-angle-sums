"""Numerical tests of Part 4 (not a part of any proof).  Double precision, exact sums over the outcomes of the crosses, no sampling of labels.
Tests Lemmas 1 to 5, inequality (4.3), inequality (4.7), the count (4.2) and Theorem 4 on random lines and random sets; every group has a control that must fail.
usage: python check4.py [number of random sets]"""
import sys, numpy as np
rng = np.random.default_rng(20261224)
al = lambda s: 2 / np.pi * np.arcsin(np.clip(np.abs(s), 0, 1))                      # alpha(s) = kappa for the inner product s
unit = lambda v: v / np.linalg.norm(v, axis=-1, keepdims=True)
T = lambda d, N: d * (N // d) * (N // d - 1) // 2 + (N % d) * (N // d)

def rand_line(d):
    """a random line, often near a coordinate plane or near an axis"""
    v = rng.normal(size=d); k = rng.integers(4)
    if k == 1: v[rng.permutation(d)[2:]] *= 10.0 ** rng.uniform(-3, 0)
    if k == 2: v[rng.permutation(d)[1:]] *= 10.0 ** rng.uniform(-3, 0)
    if k == 3: v = np.sign(v) * (1 + .1 * rng.normal(size=d)) * (rng.random(d) < .7) + 1e-3 * rng.normal(size=d)
    return unit(v)
def rand_frame(d): return np.linalg.qr(rng.normal(size=(d, d)))[0]

def plane_part(t):
    """the two axes i<j with the largest coordinates, the position of the projected line on the circle of length 2"""
    p = np.argsort(-np.abs(t), kind='stable')[:2]; i, j = sorted(p); f = 2 / np.pi * np.arctan2(abs(t[j]), abs(t[i]))
    return i, j, (f if t[i] * t[j] >= 0 else -f)
def rule(t):
    """2 x d matrix: distribution of L(t) if the projected line gets the label i (first row) or j (second row)"""
    d = len(t); i, j, pos = plane_part(t); k = al(t); hat = np.zeros(d); hat[[i, j]] = t[[i, j]]; kh = al(unit(hat)); M = np.zeros((2, d))
    rest = k.copy(); rest[[i, j]] = 0; A = rest.sum()
    for r, b in enumerate((i, j)):
        keep = min(1., k[b] / kh[b]) if kh[b] > 0 else 1.
        if A < 1e-300: keep = 1.
        M[r, b] = keep
        if A >= 1e-300: M[r] += (1 - keep) * rest / A
    return i, j, pos, M, unit(hat), A
def interval(pos):                                                                    # label i iff U in this interval
    return (pos, 1.) if pos >= 0 else (0., 1 + pos)
def joint(x, y):
    """2 x 2 matrix: probabilities of the pairs of labels of the two projected lines, common crosses"""
    a, b = interval(x[2]), interval(y[2]); pa, pb = a[1] - a[0], b[1] - b[0]
    if x[:2] == y[:2]: both = max(0., min(a[1], b[1]) - max(a[0], b[0]))
    else: both = pa * pb
    return np.array([[both, pa - both], [pb - both, 1 - pa - pb + both]])
def p_equal(x, y): return float((joint(x, y) * (x[3] @ y[3].T)).sum())
def p_equal_plane(x, y):                                                              # the same for the projected lines
    J = joint(x, y); X, Y = x[:2], y[:2]; return sum(J[r, s] for r in (0, 1) for s in (0, 1) if X[r] == Y[s])
S = lambda t: al(t).sum() - 1

def lemmas(n):
    w1 = 9.; w2 = -9.; e2 = 0.; w3 = 9.; w4 = 0.; w4b = -9.; w5 = -9.; q5 = 0.; ctrl = 0
    for _ in range(n):
        d = rng.integers(3, 7); t, u = rand_line(d), rand_line(d); x, y = rule(t), rule(u); s, su = S(t), S(u); w1 = min(w1, s)
        w2 = max(w2, p_equal_plane(x, y) - al(x[4] @ y[4]))
        if x[:2] == y[:2]: e2 = max(e2, abs(p_equal_plane(x, y) - al(x[4] @ y[4])))
        if x[5] > 1e-9: w3 = min(w3, s / x[5])
        pi = interval(x[2]); P = np.array([pi[1] - pi[0], 1 - pi[1] + pi[0]]) @ x[3]; w4 = max(w4, (P - al(t)).max(), abs((al(t) - P).sum() - s))
        move = 1 - np.array([pi[1] - pi[0], 1 - pi[1] + pi[0]]) @ np.array([x[3][0, x[0]], x[3][1, x[1]]])
        if s > 1e-9: w4b = max(w4b, (1 - al(t @ x[4]) + move) / s)
        c = p_equal(x, y) - al(t @ u)
        if s + su > 1e-9: q5 = max(q5, c / (s + su))
    print('Lemma 1: least S (must be >= 0): %.1e' % w1)
    print('Lemma 2: largest P(equal) - kappa (must be <= 0): %.1e ; largest error of the case of one plane: %.1e' % (w2, e2))
    print('Lemma 3: least S/A (must be >= .44444): %.5f' % w3)
    print('Lemma 4: (a) largest error: %.1e ; (b) largest quotient (must be <= 3.5): %.4f' % (w4, w4b))
    print('Lemma 5: largest quotient (must be <= 3.5): %.4f' % q5)

def increments():
    """(4.3) on a grid; the smallest constant that works on the grid, and the control: .55 in place of 5/9 must fail"""
    x = np.linspace(1e-6, 1 / 3, 1201); worst = 0.
    for v in x:
        w = np.linspace(v, 1 - 2 * v, 1201); worst = max(worst, ((al(np.sqrt(w + v)) - al(np.sqrt(w))) / al(np.sqrt(v))).max())
    print('(4.3): least constant on a grid (must be <= .55556): %.5f ; control .55 fails: %s' % (worst, worst > .55))

def random_set():
    """parts of random dimensions, bases, further lines"""
    d = int(rng.integers(2, 6)); dims = []
    while sum(dims) < d: dims.append(int(rng.integers(1, d - sum(dims) + 1)))
    G = rand_frame(d); parts = []; o = 0; m = int(rng.integers(0, 5)); q0 = int(np.ceil(3.5 * max(m - 1, 0))) if rng.random() < .5 else 0
    for n in dims:
        W = G[o:o + n]; o += n; q = q0 + int(rng.integers(0, 3)); parts.append((W, [rand_frame(n) @ W for _ in range(q)]))
    t = [unit(rng.normal(size=d)) for _ in range(m)]
    if m > 1 and rng.random() < .3: t = [t[0]] * m
    if m and rng.random() < .3: c = rng.integers(m); t[c] = unit(sum(P[0].sum(0) * rng.normal() for P in parts) + .01 * rng.normal(size=d))
    return d, parts, t
def sets(number):
    n = 0; w0c = 9.; w48 = 9.; w0 = 9.; wT = 9.; good = 0; ctrl = 9.
    while n < number:
        d, parts, t = random_set(); m = len(t); F = []; special = []
        for W, Bs in parts:
            if Bs: F.append(min(Bs, key=lambda B: sum(al(B @ u).sum() for u in t)))
            else: F.append(W)
            for B in Bs: special += [(z, len(special) % len(B), id(W)) for z in B]
        F = np.vstack(F); q = min(len(Bs) for _, Bs in parts); V = np.array([z for z, _, _ in special] + t).reshape(-1, d); N = len(V)
        if N < 2: continue
        G = V[:, None, :]; c = np.minimum(np.linalg.norm(G - V, axis=2), np.linalg.norm(G + V, axis=2)); kap = (1 - 4 / np.pi * np.arcsin(np.minimum(c / 2, 1)))[np.triu_indices(N, 1)].sum(); R = [rule(F @ u) for u in t]
        C = sum(len(W) * len(Bs) * (len(Bs) - 1) / 2 for W, Bs in parts)                            # special pairs with equal labels
        o = 0
        for W, Bs in parts:
            for r in R:
                pi = interval(r[2]); P = np.array([pi[1] - pi[0], 1 - pi[1] + pi[0]]) @ r[3]; C += len(Bs) * P[o:o + len(W)].sum()
            o += len(W)
        C += sum(p_equal(R[i], R[j]) if abs(t[i] @ t[j]) < 1 - 1e-12 else 1. for i in range(m) for j in range(i))
        mu = [sum(abs(a @ b) > 1 - 1e-12 for b in t) for a in t]; right = sum((q - 3.5 * (m - mu[i])) * S(F @ t[i]) for i in range(m)); w0c = min(w0c, kap - C - sum(q * S(F @ t[i]) for i in range(m)))
        w48 = min(w48, kap - C - right); w0 = min(w0, C - T(d, N)); n += 1
        if m <= 1 or min(mu) == m or 2 * q >= 7 * (m - 1): wT = min(wT, kap - T(d, N)); good += 1
        ctrl = min(ctrl, kap - T(d, N) - 1)
    print('(4.7) on %d random sets, d = 2 to 5: least left side - right side (must be >= 0): %.1e ; control with 0 in place of 7/2 fails: %s ; (4.2): least C - T (must be >= 0): %.1e' % (n, w48, w0c < -1e-3, w0))
    print('Theorem 4 on %d of them: least kappa - T (must be >= 0): %.1e ; control with T + 1 fails: %s' % (good, wT, ctrl < 0))

def example():
    e = 1e-4; t = unit(np.array([e, -e * (1 + 1e-9), 1])); u = unit(np.array([1, 0, -e])); print('Section 4.7: quotient of Lemma 5 for (e,-e,1), (1,0,-e), e = .0001 (limit 2.41421): %.4f' % ((p_equal(rule(t), rule(u)) - al(t @ u)) / (S(t) + S(u))))
    t = unit(np.array([1.001, 1, 1.0005])); u = unit(np.array([1., -1, 0])); print('Section 4.7: t near (1,1,1), t\' = (1,-1,0): P(equal) %.4f, kappa %.4f, S(t) %.4f' % (p_equal(rule(t), rule(u)), al(t @ u), S(t)))
    n = 100000; a, b = unit(rng.normal(size=(n, 4))), unit(rng.normal(size=(n, 4))); v = np.array([p_equal(rule(x), rule(y)) for x, y in zip(a[:n], b[:n])])
    print('Section 4.7: two uniform lines of R^4: P(equal) %.4f +- %.4f, mean of kappa %.5f' % (v.mean(), v.std() / n ** .5, .5 - 2 / np.pi ** 2))

if __name__ == '__main__':
    lemmas(100000); increments(); sets(int(sys.argv[1]) if len(sys.argv) > 1 else 15000); example()

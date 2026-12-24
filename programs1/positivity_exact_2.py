"""Second exact check of the constants for d = 4..52, written separately from positivity_exact.py (own intervals, own matrices), with two extra parts:
 - the matrix forms of C0 and C1 are compared with the kernels as they are defined in the text, at 400 random points (floating point, tolerance 1e-12);
 - controls: changed constants must be refused, and the constants extrapolated to d = 53 must fail.
usage: python positivity_exact_2.py"""
import os, json, numpy as np
from fractions import Fraction as F
from math import factorial
HERE = os.path.dirname(os.path.abspath(__file__)); H = [F(0), F(1, 8), F(1, 4), F(1, 2)]; L = [H[i + 1] - H[i] for i in range(3)]; KEYS = ('eta', 'm', 'N2', 't2', 'N3', 't3', 'NM', 'tM')

# ---------- rational enclosures: Machin's formula for pi, Taylor series for sin and cos ----------
def atan_inv(k, n=80):
    s = F(0)
    for i in range(n): s += F((-1) ** i, (2 * i + 1) * k ** (2 * i + 1))
    e = F(1, (2 * n + 1) * k ** (2 * n + 1)); return s - e, s + e
D = 10 ** 50
def outward(x): lo, hi = x; return F((lo.numerator * D) // lo.denominator, D), F(-((-hi.numerator * D) // hi.denominator), D)
class V:
    __slots__ = ('a', 'b')
    def __init__(s, a, b=None): s.a, s.b = (a, a) if b is None else outward((a, b))
    def __add__(s, o): o = o if isinstance(o, V) else V(F(o)); return V(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return V(-s.b, -s.a)
    def __sub__(s, o): return s + (-(o if isinstance(o, V) else V(F(o))))
    def __rsub__(s, o): return V(F(o)) - s
    def __mul__(s, o): o = o if isinstance(o, V) else V(F(o)); p = [s.a * o.a, s.a * o.b, s.b * o.a, s.b * o.b]; return V(min(p), max(p))
    __rmul__ = __mul__
    def inv(s): assert s.a > 0 or s.b < 0; return V(1 / s.b, 1 / s.a)
a, b = atan_inv(5), atan_inv(239); PI = V(16 * a[0] - 4 * b[1], 16 * a[1] - 4 * b[0])
def trig(x, k):                                          # sin (k=1) or cos (k=0) of an interval with |x| <= 7
    s = V(F(0)); p = V(F(1))
    for i in range(70):
        if i % 2 == k: s = s + p * F((-1) ** (i // 2), factorial(i))
        p = p * x
    e = F(7 ** 70, factorial(70)); return s + V(-e, e)
sn = lambda q: trig(PI * q, 1)
cs = lambda q: trig(PI * q, 0)
def positive_pivots(A):
    n = len(A); A = [r[:] for r in A]; m = []
    for k in range(n):
        if not A[k][k].a > 0: return False, m + [float(A[k][k].a)]
        m.append(float(A[k][k].a)); iv = A[k][k].inv()
        for i in range(k + 1, n):
            for j in range(k + 1, n): A[i][j] = A[i][j] - A[i][k] * A[k][j] * iv
    return True, m
TR = {}                                                  # slopes of the interpolant and int r'^2 for cos(pi t)-1 and sin(pi t)
for nm, f in (('c', lambda t: cs(t) - 1), ('s', lambda t: sn(t))):
    sl = [(f(H[c + 1]) - f(H[c])) * (1 / L[c]) for c in range(3)]
    en = [PI * PI * (L[c] / 2) - (sn(2 * H[c + 1]) - sn(2 * H[c])) * PI * F(1, 4) * (1 if nm == 'c' else -1) - sl[c] * sl[c] * L[c] for c in range(3)]
    assert all(e.a > 0 for e in en); TR[nm] = (sl, en)
def psd(N, tau, nm):
    if min(tau) <= 0: return False, [float(min(tau))]
    sl, en = TR[nm]; S = sum((en[c] * (1 / tau[c]) for c in range(3)), V(F(0))); B = [[None] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            v = V(F(N[i][j]))
            if i < 3: v = v + sl[i] * N[3][j]
            if j < 3: v = v + sl[j] * N[i][3]
            if i < 3 and j < 3: v = v + sl[i] * sl[j] * N[3][3]
            B[i][j] = v
    B[3][3] = B[3][3] + S.inv(); return positive_pivots(B)
def semidefinite(A):
    A = [r[:] for r in A]; n = len(A)
    for k in range(n):
        if A[k][k] < 0 or (A[k][k] == 0 and any(A[k][j] for j in range(k, n))): return False
        if A[k][k] == 0: continue
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            for j in range(k, n): A[i][j] -= f * A[k][j]
    return True
def lq(t): return [max(F(0), min(t, H[c + 1]) - H[c]) + max(F(0), min(t, 1 - H[c]) - (1 - H[c + 1])) for c in range(3)]

# ---------- constants ----------
def raw(s):
    j = json.load(open(os.path.join(HERE, 'data', s + '.json'))); assert [F(x) for x in j['nodes']] == H; f = lambda v: [f(x) for x in v] if isinstance(v, list) else F(v)
    return dict(n=j['n'], **{k: f(j[k]) for k in KEYS})
def mix(t, X, Y): return [mix(t, x, y) for x, y in zip(X, Y)] if isinstance(X, list) else t * X + (1 - t) * Y
def constants(d, a, b, extrapolate=False):
    X, Y = raw(a), raw(b); t = (F(2, d - 2) - F(2, Y['n'] - 2)) / (F(2, X['n'] - 2) - F(2, Y['n'] - 2)); assert extrapolate or 0 <= t <= 1
    return dict(n=d, t=t, **{k: mix(t, X[k], Y[k]) for k in KEYS})

# ---------- kernels in floating point, as defined in the text ----------
def kernels(Z, P, S):
    g = lambda v: np.array([[float(x) for x in r] for r in v]) if isinstance(v[0], list) else np.array([float(x) for x in v]); h = np.array([0, .125, .25, .5]); Lc = np.diff(h)
    w = lambda t: np.clip(np.minimum(t, 1 - t)[:, None] - h[:3], 0, Lc); l = lambda t: np.clip(t[:, None] - h[:3], 0, Lc) + np.clip(t[:, None] - (1 - h[1:]), 0, Lc)
    br = np.minimum(w(P), w(S)) - w(P) * w(S) / Lc; sg = np.where((P - .5) * (S - .5) < 0, -1., 1.); C, Sn = lambda t: np.cos(np.pi * t), lambda t: np.sin(np.pi * t)
    e = lambda t: np.column_stack([l(t), C(t) - 1]); o = lambda t: np.column_stack([w(t), Sn(t)]); q = lambda x, N, y: np.einsum('ni,ij,nj->n', x, N, y)
    A2 = q(e(P), g(Z['N2']), e(S)) + sg * (br @ g(Z['t2'])); A3 = q(o(P), g(Z['N3']), o(S)) + br @ g(Z['t3']); M = q(l(P), g(Z['NM']), l(S)) + sg * (br @ g(Z['tM']))
    eta = float(Z['eta']); g0 = lambda t: C(t) - 1 + 2 * t; E0 = eta / 4 * (g0(P) + g0(S)) + (1 + eta) / 2 * (abs(1 - P - S) - abs(P - S)) - eta / 2 * C(P) * C(S)
    O = (1 + eta) * np.minimum(np.minimum(P, S), np.minimum(1 - P, 1 - S)) - eta / 2 * Sn(P) * Sn(S); d = Z['n']
    return .5 - 1 / d + E0 - (d - 2) / (d - 1) * (A2 + M), O - (d - 2) / (d + 1) * A3, e, o, br, sg
def check(Z):
    n, e, m = Z['n'], Z['eta'], Z['m']; r = {}; N2, N3, NM, t2, t3, tM = [Z[k] for k in ('N2', 'N3', 'NM', 't2', 't3', 'tM')]
    r['symmetric'] = all(M[i][j] == M[j][i] for M in (N2, N3, NM) for i in range(len(M)) for j in range(len(M))); r['E1'] = 2 * e == (n - 2) * (1 - m)
    one = [2 * x for x in L] + [F(-2)]; A21 = [sum(one[i] * N2[i][j] for i in range(4)) for j in range(4)]; M1 = [sum(one[i] * NM[i][j] for i in range(3)) for j in range(3)]
    r['E2'] = sum(x * y for x, y in zip(A21, one)) == 1 - m and sum(x * y for x, y in zip(M1, one)) == m
    r['E3'] = all(A21[c] + M1[c] == e / 2 + (1 + e) + (1 - m) / 2 for c in range(3)) and A21[3] == e / 4 + e / 2 + (1 - m) / 4; r['E4'] = 1 + e == t2[0] + tM[0]; r['E5'] = 2 * (-A21[0] - M1[0]) == m - 3 - 3 * e
    r['A2'], r['A3'] = psd(N2, t2, 'c'), psd(N3, t3, 's'); k = F(n - 2, n + 1); bb = F(n - 2, n - 1); tau1 = [1 + e - k * x for x in t3]; tau0 = [1 + e - bb * (x + y) for x, y in zip(t2, tM)]
    C1 = [[-k * N3[i][j] + ((1 + e) / L[i] if i == j and i < 3 else 0) - (e / 2 if i == j == 3 else 0) for j in range(4)] for i in range(4)]; r['C1'] = psd(C1, tau1, 's')
    Q = [[F(0)] * 5 for _ in range(5)]; Q[0][0] = F(1, 2) - F(1, n) + (1 + e) / 2 - e / 2; Q[0][4] = Q[4][0] = e / 4 - e / 2; Q[4][4] = -e / 2
    for c in range(3): Q[0][1 + c] = Q[1 + c][0] = e / 2 - (1 + e); Q[1 + c][1 + c] += (1 + e) / L[c]
    for i in range(4):
        for j in range(4): Q[1 + i][1 + j] -= bb * (N2[i][j] + (NM[i][j] if i < 3 and j < 3 else 0))
    v = [F(n)] + [(n - 1) * x for x in one]; r['null vector'] = all(sum(x * y for x, y in zip(R, v)) == 0 for R in Q); r['C0'] = psd([R[1:] for R in Q[1:]], tau0, 'c')
    P, S = np.random.default_rng(3).random(400), np.random.default_rng(4).random(400); c0, c1, ev, od, br, sg = kernels(Z, P, S); fl = lambda M: np.array([[float(x) for x in R] for R in M]); one_ = np.ones((400, 1))
    k0 = np.einsum('ij,jk,ik->i', np.hstack([one_, ev(P)]), fl(Q), np.hstack([one_, ev(S)])) + sg * (br @ np.array([float(x) for x in tau0])); k1 = np.einsum('ij,jk,ik->i', od(P), fl(C1), od(S)) + br @ np.array([float(x) for x in tau1])
    r['difference'] = max(abs(k0 - c0).max(), abs(k1 - c1).max())
    low = [[NM[i][j] - (tM[i] / L[i] if i == j else 0) for j in range(3)] for i in range(3)]; nod = [H[1], H[2], 1 - H[2], 1 - H[1]]
    W = [[sum(x * low[i][j] * y for i, x in enumerate(lq(p)) for j, y in enumerate(lq(q))) for q in nod] for p in nod]; r['Wmin'] = min(map(min, W)); r['M'] = semidefinite(low) and min(tM) >= 0 and r['Wmin'] >= 0
    r['ok'] = all(r[k] for k in ('symmetric', 'E1', 'E2', 'E3', 'E4', 'E5', 'null vector', 'M')) and all(r[k][0] for k in ('A2', 'A3', 'C1', 'C0')) and r['difference'] < 1e-12; return r

if __name__ == '__main__':
    allok = True; print('columns: smallest pivot of A2, A3, C1, C0; smallest node value of M; largest difference between matrix form and definition')
    for d, a, b in [(d, 'X4', 'X8') for d in range(4, 9)] + [(d, 'Y8', 'Y52') for d in range(8, 53)]:
        Z = constants(d, a, b); r = check(Z); allok &= r['ok']
        print('d=%2d (%s,%s) weight %-8s %s  ' % (d, a, b, Z['t'], 'OK' if r['ok'] else 'FAILS'), '  '.join('%.4g' % min(r[k][1]) for k in ('A2', 'A3', 'C1', 'C0')), ' %.3g  %.0e' % (float(r['Wmin']), r['difference']), flush=True)
    print('ALL CONDITIONS HOLD for d = 4..52' if allok else 'NOT ALL CONDITIONS HOLD')
    Z = constants(20, 'Y8', 'Y52'); n = 0; change = lambda k, i, x: {**Z, k: [[y + (x if (p, q) == (i, i) else 0) for q, y in enumerate(R)] for p, R in enumerate(Z[k])]}
    for k in ('N2', 'NM'): r = check(change(k, 1, F(1, 10 ** 9))); n += not (r['E2'] and r['E3'] and r['null vector'])
    n += not check(change('N3', 3, F(-6)))['A3'][0]; n += not check(change('N3', 3, F(60)))['C1'][0]; print('controls: refused', n, 'of 4')
    r = check(constants(53, 'Y8', 'Y52', True)); print('constants extrapolated to d = 53:', 'accepted' if r['ok'] else 'refused; failing conditions: ' + ', '.join(k for k in ('A2', 'A3', 'C1', 'C0', 'M') if not (r[k][0] if isinstance(r[k], tuple) else r[k])))

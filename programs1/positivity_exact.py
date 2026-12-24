"""Exact check of the constants for every dimension d = 4..52: the relations (E1)-(E5) and the positivity of A2, A3, C1, C0 and M (text, sections 1.4 to 1.6).
usage: python positivity_exact.py            all d = 4..52 (d = 8 with both sets)
       python positivity_exact.py FILE d     one set of constants, read as constants for R^d
All arithmetic is with fractions.  The numbers pi, sin, cos are replaced by intervals with rational end points (no floating point number is used).

Method for a kernel  k(P,S) = f(P)^T Q f(S) + sum_c tau_c [sign] br_c(P,S),  f = (three piecewise linear functions, trigonometric function g):
 g = sum_c sigma_c p_c + r  with r = 0 at the nodes;  sum_c tau_c [sign] br_c - r r/S is positive semidefinite, S = sum_c n_c/tau_c, n_c = int_cell r'^2;
 so k is positive semidefinite if the matrix of f^T Q f in the basis (p_0,p_1,p_2,r), plus 1/S at the place (r,r), is positive definite: all pivots > 0."""
import sys, os, json
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); KEYS = ('N2', 't2', 'N3', 't3', 'NM', 'tM')

# ---------- intervals with rational end points ----------
DEN = 2 ** 160
def dn(x): return Fr((x.numerator * DEN) // x.denominator, DEN)
def up(x): return -dn(-x)
class R:
    def __init__(s, l, h=None): s.l = Fr(l); s.h = Fr(l if h is None else h); assert s.l <= s.h
    def __add__(s, o): o = o if isinstance(o, R) else R(o); return R(dn(s.l + o.l), up(s.h + o.h))
    __radd__ = __add__
    def __neg__(s): return R(-s.h, -s.l)
    def __sub__(s, o): return s + (-(o if isinstance(o, R) else R(o)))
    def __rsub__(s, o): return R(o) - s
    def __mul__(s, o): o = o if isinstance(o, R) else R(o); p = [s.l * o.l, s.l * o.h, s.h * o.l, s.h * o.h]; return R(dn(min(p)), up(max(p)))
    __rmul__ = __mul__
    def inv(s): assert s.l > 0 or s.h < 0; return R(dn(1 / s.h), up(1 / s.l))
    def __truediv__(s, o): return s * (o if isinstance(o, R) else R(o)).inv()
def atan_inv(k, N=60):                                  # arctan(1/k): alternating series with decreasing terms
    t = Fr(0); T = []
    for j in range(N): t += Fr((-1) ** j, (2 * j + 1) * k ** (2 * j + 1)); T.append(t)
    return R(min(T[-1], T[-2]), max(T[-1], T[-2]))
PI = 16 * atan_inv(5) - 4 * atan_inv(239); assert PI.h - PI.l < Fr(1, 10 ** 40)
def trig(x, odd):                                       # Taylor series for 0 <= x <= 6.4; the remainder is at most the first omitted term
    x2 = x * x; term = x if odd else R(1); tot = R(0); j = 1 if odd else 0
    while j < 60: tot = tot + term; term = -(term * x2 / ((j + 1) * (j + 2))); j += 2
    b = max(abs(term.l), abs(term.h)) * 2; return R(tot.l - b, tot.h + b)
sin = lambda x: trig(x, True)
cos = lambda x: trig(x, False)
def pivots(A):                                          # elimination without row exchanges; True if every pivot is > 0
    n = len(A); A = [[x if isinstance(x, R) else R(x) for x in r] for r in A]; p = []
    for k in range(n):
        p.append(A[k][k])
        if not A[k][k].l > 0: return False, p
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            for j in range(k + 1, n): A[i][j] = A[i][j] - f * A[k][j]
    return True, p
def semidefinite(A):                                    # exact, zero pivots allowed
    A = [r[:] for r in A]; n = len(A)
    for k in range(n):
        if A[k][k] < 0 or (A[k][k] == 0 and any(A[k][k:])): return False
        if A[k][k] == 0: continue
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            for j in range(k, n): A[i][j] -= f * A[k][j]
    return True

# ---------- constants ----------
def fractions(x): return [fractions(y) for y in x] if isinstance(x, list) else Fr(x)
def load(fn): j = json.load(open(fn)); return dict(d=j['n'], **{k: fractions(j[k]) for k in ('nodes', 'eta', 'm') + KEYS})
def mix(t, x, y): return [mix(t, u, v) for u, v in zip(x, y)] if isinstance(x, list) else t * x + (1 - t) * y
def interpolate(X, Y, d):
    """constants for dimension d between the dimensions of X and Y: linear in 2/(d-2)"""
    nu = lambda k: Fr(2, k - 2); t = (nu(d) - nu(Y['d'])) / (nu(X['d']) - nu(Y['d'])); assert 0 <= t <= 1 and X['eta'] == Y['eta'] and X['nodes'] == Y['nodes']
    return dict(d=d, weight=t, nodes=X['nodes'], eta=X['eta'], **{k: mix(t, X[k], Y[k]) for k in ('m',) + KEYS})

# ---------- the checks ----------
def check(Z, d):
    h, eta, m = Z['nodes'], Z['eta'], Z['m']; N2, N3, NM, t2, t3, tM = [Z[k] for k in ('N2', 'N3', 'NM', 't2', 't3', 'tM')]
    nc = len(h) - 1; L = [b - a for a, b in zip(h, h[1:])]; b2 = Fr(d - 2, d - 1); b3 = Fr(d - 2, d + 1); ok = {}; piv = {}
    ok['symmetric'] = all(M[i][j] == M[j][i] for M in (N2, N3, NM) for i in range(len(M)) for j in range(len(M)))
    e1 = [2 * x for x in L] + [Fr(-2)]                                                     # (l_0, l_1, l_2, cos(pi t)-1) at t = 1
    A1 = [sum(e1[i] * N2[i][j] for i in range(nc + 1)) for j in range(nc + 1)]; M1 = [sum(e1[i] * NM[i][j] for i in range(nc)) for j in range(nc)]
    ok['E1'] = 2 * eta == (d - 2) * (1 - m)
    ok['E2'] = sum(x * y for x, y in zip(A1, e1)) == 1 - m and sum(x * y for x, y in zip(M1, e1)) == m
    ok['E3'] = all(A1[c] + M1[c] == eta / 2 + (1 + eta) + (1 - m) / 2 for c in range(nc)) and A1[nc] == 3 * eta / 4 + (1 - m) / 4
    ok['E4'] = 1 + eta == t2[0] + tM[0]
    ok['E5'] = 2 * (-A1[0] - M1[0]) == m - 3 - 3 * eta
    # C1 = O - b3 A3 in the basis (w_0,w_1,w_2,sin);  C0 = 1/2-1/d+E0-b2(A2+M) in the basis (1,l_0,l_1,l_2,cos-1)
    C1 = [[-b3 * N3[i][j] + ((1 + eta) / L[i] if i == j < nc else 0) - (eta / 2 if i == j == nc else 0) for j in range(nc + 1)] for i in range(nc + 1)]
    n = nc + 2; Q = [[Fr(0)] * n for _ in range(n)]; g = nc + 1; Q[0][0] = 1 - Fr(1, d); Q[0][g] = Q[g][0] = -eta / 4; Q[g][g] = -eta / 2
    for c in range(nc): Q[0][1 + c] = Q[1 + c][0] = -1 - eta / 2; Q[1 + c][1 + c] = (1 + eta) / L[c]
    for i in range(nc + 1):
        for j in range(nc + 1): Q[1 + i][1 + j] -= b2 * (N2[i][j] + (NM[i][j] if i < nc and j < nc else 0))
    k = [Fr(d)] + [(d - 1) * x for x in e1]; ok['null vector of C0'] = all(sum(a * b for a, b in zip(r, k)) == 0 for r in Q); C0 = [r[1:] for r in Q[1:]]
    for name, M, tau, odd in (('A2', N2, t2, 0), ('A3', N3, t3, 1), ('C1', C1, [1 + eta - b3 * x for x in t3], 1), ('C0', C0, [1 + eta - b2 * (x + y) for x, y in zip(t2, tM)], 0)):
        if min(tau) <= 0: ok[name] = False; piv[name] = [min(tau)]; continue
        f = sin if odd else cos; sg = 1 if odd else -1; S = R(0); sl = []
        for a, b, t in zip(h, h[1:], tau):
            df = f(PI * b) - f(PI * a); sl.append(df / (b - a)); S = S + (PI * PI * (b - a) / 2 + sg * PI * (sin(2 * PI * b) - sin(2 * PI * a)) / 4 - df * df / (b - a)) / t
        A = [[M[i][j] + (sl[i] * M[nc][j] if i < nc else 0) + (sl[j] * M[i][nc] if j < nc else 0) + (sl[i] * sl[j] * M[nc][nc] if i < nc and j < nc else 0) for j in range(nc + 1)] for i in range(nc + 1)]
        A[nc][nc] = A[nc][nc] + S.inv(); ok[name], p = pivots(A); piv[name] = [x.l for x in p]
    # M = l^T (NM - diag(tM/L)) l + sum_c 4 tM_c int_cell b_r b_r dr.  The first part: positive semidefinite, and values >= 0 at the four points 1/8, 1/4, 3/4, 7/8
    low = [[NM[i][j] - (tM[i] / L[i] if i == j else 0) for j in range(nc)] for i in range(nc)]
    ell = lambda t: [max(Fr(0), min(t, b) - a) + max(Fr(0), min(t, 1 - a) - (1 - b)) for a, b in zip(h, h[1:])]; assert ell(Fr(1)) == e1[:nc]
    pts = h[1:-1] + [1 - t for t in h[1:-1]]; W = [[sum(x[i] * low[i][j] * y[j] for i in range(nc) for j in range(nc)) for y in map(ell, pts)] for x in map(ell, pts)]
    ok['M'] = semidefinite(low) and len(pts) <= 4 and min(map(min, W)) >= 0 and min(tM) >= 0; piv['node value of M'] = [min(map(min, W))]
    return ok, piv
def show(d, name, Z):
    ok, piv = check(Z, d); good = all(ok.values())
    print('d=%2d  %-22s %s  ' % (d, name, 'all conditions hold' if good else 'FAILS: ' + ', '.join(k for k, v in ok.items() if not v)) + '  '.join('%s %.3g' % (k, float(min(v))) for k, v in piv.items()), flush=True); return good

if __name__ == '__main__':
    if len(sys.argv) > 2: show(int(sys.argv[2]), os.path.basename(sys.argv[1]), load(sys.argv[1])); sys.exit()
    X4, X8, Y8, Y52 = [load(os.path.join(HERE, 'data', s + '.json')) for s in ('X4', 'X8', 'Y8', 'Y52')]; good = True
    print('last columns (rounded): smallest pivot of A2, A3, C1, C0 and smallest entry of the 4x4 matrix of node values of M')
    for X, Y, a, b in ((X4, X8, 'X4', 'X8'), (Y8, Y52, 'Y8', 'Y52')):
        for d in range(X['d'], Y['d'] + 1): Z = interpolate(X, Y, d); t = Z['weight']; good &= show(d, a if t == 1 else b if t == 0 else '%s %s + %s %s' % (t, a, 1 - t, b), Z)
    print('ALL CONDITIONS HOLD for d = 4..52' if good else 'NOT ALL CONDITIONS HOLD')

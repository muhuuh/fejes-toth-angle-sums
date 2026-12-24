"""First box program.  Proves G(x,y,z) <= 0 for all triples of lines, for one set of constants, with G < 0 unless the triple is
coplanar or one line is orthogonal to the other two.
usage: python prove.py ../data/X4.json [threads] [BC] [1/a0]
Regions (b = 1-B): crossing A <= 1/16, b <= 1/16;  tube 1/32 <= A <= 1-a0/2, b <= min(1/64, A/BC, (1-A)/BC);  frame 1-A <= a0;  main chart: the rest.
Every part must report 0 open boxes.  The last line is then PROVED."""
import sys, os, json, time, hashlib, datetime, ctypes as ct, numpy as np
from fractions import Fraction as Fr
from concurrent.futures import ThreadPoolExecutor
from mpmath import iv, mp
iv.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))
ptr = lambda a: a.ctypes.data_as(ct.c_void_p)

# ---------- constants: exact fractions -> pairs of doubles, rounded outward ----------
def ivf(x): x = Fr(x); return iv.mpf(x.numerator) / iv.mpf(x.denominator)
def pair(x):
    """Fraction (or string, integer) or mpmath interval -> [lower double, upper double]"""
    if isinstance(x, (Fr, str, int)):
        x = Fr(x); v = float(x)
        return [v, v] if Fr(v) == x else [np.nextafter(v, -np.inf), np.nextafter(v, np.inf)]
    return [np.nextafter(float(mp.mpf(x.a)), -np.inf), np.nextafter(float(mp.mpf(x.b)), np.inf)]

def parameters(d):
    """constants for the C++ part.  The trigonometric functions are split as  cos(pi t)-1 = sum se_c l_c + r_even,  sin(pi t) = sum so_c w_c + r_odd;
    N2, N3 are passed in the bases (l_0..,r_even), (w_0..,r_odd)."""
    h = [Fr(x) for x in d['nodes']]; nc = len(h) - 1; L = [b - a for a, b in zip(h, h[1:])]; pi = iv.pi
    se = [(iv.cos(pi * ivf(b)) - iv.cos(pi * ivf(a))) / ivf(b - a) for a, b in zip(h, h[1:])]
    so = [(iv.sin(pi * ivf(b)) - iv.sin(pi * ivf(a))) / ivf(b - a) for a, b in zip(h, h[1:])]
    def change_basis(N, sl):
        n = nc + 1; Q = [[ivf(x) for x in r] for r in N]; T = [[iv.mpf(int(i == j)) for j in range(n)] for i in range(n)]
        for j in range(nc): T[nc][j] = sl[j]
        return [[sum(T[x][i] * Q[x][y] * T[y][j] for x in range(n) for y in range(n)) for j in range(n)] for i in range(n)]
    out = []
    for x in h + L + [Fr(d['eta']), Fr(d['m'])]: out += pair(x)
    for M in (change_basis(d['N2'], se), change_basis(d['N3'], so)):
        for r in M:
            for x in r: out += pair(x)
    for r in d['NM']:
        for x in r: out += pair(x)
    for k in ('t2', 't3', 'tM'):
        for x in d[k]: out += pair(x)
    for x in se + so: out += pair(x)
    return nc, np.array(out)

# ---------- exact check of (E2)-(E5) and of the shape of the constants; coefficients of the kernels near P = S = 1 ----------
def exact_checks(d):
    Q = lambda N: [[Fr(x) for x in r] for r in N]
    N2, N3, NM = Q(d['N2']), Q(d['N3']), Q(d['NM']); h = [Fr(x) for x in d['nodes']]; nc = len(h) - 1; L = [b - a for a, b in zip(h, h[1:])]
    u = [2 * x for x in L] + [Fr(-2)]                                  # values of (l_0,..,cos(pi t)-1) at t=1
    Nu = [sum(r[j] * u[j] for j in range(nc + 1)) for r in N2]; Mu = [sum(r[j] * u[j] for j in range(nc)) for r in NM]
    T = dict(a0=sum(x * y for x, y in zip(u, Nu)), a1=-Nu[0], a2=N2[0][0], c0=Nu[nc], c1=-N2[0][nc], c2=N2[nc][nc],
             b0=N3[0][0], b1=N3[0][nc], b2=N3[nc][nc], m0=sum(x * y for x, y in zip(u, Mu)), m1=-Mu[0], m2=NM[0][0])
    low = [Nu[0], -N2[0][0], N2[0][nc], -Nu[nc], N2[nc][0], -N2[nc][nc], Mu[0], -NM[0][0]]
    eta, m = Fr(d['eta']), Fr(d['m'])
    chk = {'E2': T['a0'] == 1 - m and T['m0'] == m,
           'E3': all(Nu[c] + Mu[c] == 1 + 3 * eta / 2 + (1 - m) / 2 for c in range(nc)) and Nu[nc] == 3 * eta / 4 + (1 - m) / 4,
           'E4': 1 + eta == Fr(d['t2'][0]) + Fr(d['tM'][0]),
           'E5': m - 3 - 3 * eta == 2 * (T['a1'] + T['m1']),
           'nodes': all((32 * x).denominator == 1 for x in h) and h[0] == 0 and h[-1] == Fr(1, 2) and h[1] >= Fr(1, 16),
           'symmetric': all(M[i][j] == M[j][i] for M in (N2, N3, NM) for i in range(len(M)) for j in range(len(M))),
           'signs': eta > -1 and m > 0 and all(Fr(x) >= 0 for k in ('t2', 't3', 'tM') for x in d[k])}
    return T, low, chk

# ---------- the two shared libraries ----------
class Library:
    def __init__(s, d, name):
        s.dll = ct.CDLL(os.path.join(HERE, name)); nc, p = parameters(d); s.dll.setpar(ct.c_int(nc), ptr(p))

def grid(lims, ns):
    e = [np.linspace(a, b, n + 1) for (a, b), n in zip(lims, ns)]
    return [np.array([e[0][i:i + 2], e[1][j:j + 2], e[2][k:k + 2]]) for i in range(ns[0]) for j in range(ns[1]) for k in range(ns[2])]

def subdivide(call, boxes, width, threads, maxl=4000):
    """runs call(box, left, maxl, number_left, worst) on every box; returns (accepted boxes, open boxes, list of open boxes, worst bound)"""
    def job(b):
        v = np.array(b, float).ravel(); left = np.zeros((maxl, width)); nl = ct.c_int(0); w = ct.c_double(0)
        n = call(ptr(v), ptr(left), ct.c_int(maxl), ct.byref(nl), ct.byref(w)); return n, nl.value, left[:min(nl.value, maxl)].copy(), w.value
    with ThreadPoolExecutor(threads) as ex: r = list(ex.map(job, boxes))
    return sum(x[0] for x in r), sum(x[1] for x in r), np.concatenate([x[2] for x in r]), max(x[3] for x in r)

def isosceles(lib, A0, b1, n=32):
    """dG/db(A,b) = A [ mean of d^2G_s/dA db (.,b) over [0,A] + d_b(T/A) ].  For A in the i-th cell the mean of the upper bounds h_1..h_i is monotone
    in A, so it is at most max(mean(h_1..h_(i-1)), mean(h_1..h_i))."""
    def f(name, v): v = np.array(v, float); o = np.zeros(8); getattr(lib.dll, name)(ptr(v), ptr(o)); return o
    e = np.linspace(0, A0, n + 1); g = np.linspace(0, b1, n + 1); w = -9e9
    for j in range(n):
        H = [f('isohess', [e[i], e[i + 1], g[j], g[j + 1]])[1] for i in range(n)]; K = [f('isokink', [e[i], e[i + 1], g[j], g[j + 1]])[3] for i in range(n)]
        for i in range(n):
            a = sum(H[:i + 1]) / (i + 1); p = sum(H[:i]) / i if i else a; x = max(a, p) + K[i] + 1e-9
            if not (a < 9e9 and p < 9e9 and x < 9e9): return 9e9      # also refuses "not a number"
            w = max(w, x)
    return w

def frame(lib, sg, tm, threads):
    """mean test on (beta,t) in [0,1]x[0,tm]; boxes that stay open are passed on to the next finer partition of [0,a0]"""
    e = np.linspace(0, 1, 17); f = np.linspace(0, tm, 17); B = [[e[i], e[i + 1], f[j], f[j + 1]] for i in range(16) for j in range(16)]; n = 0; w = -9e9
    lib.dll.runframe.restype = ct.c_longlong
    for K, minw in ((1, .05), (2, .02), (4, .01), (8, .004), (16, .002)):
        c, nl, left, x = subdivide(lambda v, l, ml, k, ws: lib.dll.runframe(ct.c_double(sg), v, ct.c_int(K), ct.c_double(minw), l, ml, k, ws), B, 4, threads)
        n += c - nl; w = max(w, x); assert nl == len(left)            # x is the largest bound of the accepted boxes of this stage
        if nl == 0: break
        B = list(left)
    return n, nl, w

def prove(f, threads=4, BC=8, ia=16, minw=2e-6, maxn=2 * 10**7):
    assert ia in (16, 32, 64) and BC in (8, 16, 32); d = json.load(open(f)); A0 = b1 = 1 / 16; a0 = 1 / ia; bT = 1 / 64; AT = 1 / 32; t0 = time.time()
    T, low, chk = exact_checks(d); ok = all(chk.values()); print('exact identities', chk)
    main = Library(d, 'main_chart.dll'); main.dll.run.restype = ct.c_longlong; main.dll.setreg(ptr(np.array([A0, b1, bT, a0, 1e-9, AT, .8, BC], float)))
    loc = Library(d, 'local_regions.dll'); loc.dll.runtube.restype = ct.c_longlong; loc.dll.setframe(ct.c_double(a0)); loc.dll.setbc(ct.c_double(BC))
    pi = iv.pi; B0 = ivf(T['b0']) + 2 * pi * ivf(T['b1']) + pi * pi * ivf(T['b2']); B1 = ivf(T['b1']) + pi * ivf(T['b2'])
    p = np.array([z for x in list(T.values()) + low + [B0, B1] for z in pair(x)]); loc.dll.settop(ptr(p))
    def line(name, n, nl, w=None): print('%-32s boxes %8d open %6d  %5.0fs' % (name, n, nl, time.time() - t0) + ('  worst bound %.6f' % w if w is not None else ''), flush=True); return nl == 0
    for name, ch, lim, ns in (('main chart (A/B,B,q)', 0, [(0, 1), (0, 1), (0, 1.75)], (16, 16, 16)), ('crossing b<=A (A,b/A,q)', 1, [(0, A0), (0, 1), (0, 1.75)], (4, 16, 28)),
                              ('crossing A<=b (A/b,b,q)', 2, [(0, 1), (0, b1), (0, 1.75)], (16, 4, 28))):
        n, nl, left, w = subdivide(lambda v, l, ml, k, ws: main.dll.run(ct.c_int(ch), v, ct.c_double(minw), ct.c_longlong(maxn), l, ml, k, ws), grid(lim, ns), 6, threads); ok &= line(name, n, nl)
    w = isosceles(loc, A0, b1); ok &= w < 0; print('%-32s cells %8d worst bound %.6f' % ('isosceles (A,b)', 32 * 32, w))
    tm = 1.01 * np.sin(np.pi * a0 / 2)
    for name, sg, t1 in (('frame C<=1', 1., 1.), ('frame C<=1, azimuth>=90', 2., tm), ('frame C>=1', -1., 1.)): ok &= line(name, *frame(loc, sg, t1, threads))
    m = round((1 - a0 / 2 - AT) * 2 * ia); assert AT + m / (2 * ia) == 1 - a0 / 2
    for name, sg in (('tube C<=1', 1.), ('tube C>=1', -1.)):
        n, nl, left, w = subdivide(lambda v, l, ml, k, ws: loc.dll.runtube(ct.c_double(sg), v, ct.c_double(1e-4), ct.c_double(bT), l, ml, k, ws), grid([(AT, 1 - a0 / 2), (0, bT), (0, 1)], (m, 1, 4)), 6, threads); ok &= line(name, n, nl)
    return ok

if __name__ == "__main__":
    sha = lambda f: hashlib.sha256(open(f, 'rb').read()).hexdigest()[:16]; f = sys.argv[1]; th, BC, ia = [int(x) for x in sys.argv[2:5]] + [4, 8, 16][len(sys.argv[2:5]):]
    print(datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M UTC'), 'input', os.path.basename(f), sha(f), {x: sha(os.path.join(HERE, x)) for x in ('interval_jets.h', 'kernels.h', 'main_chart.cpp', 'local_regions.cpp', 'prove.py')})
    print('regions: tube b <= min(1/64,A/%d,(1-A)/%d), frame 1-A <= 1/%d' % (BC, BC, ia)); print('PROVED (all parts closed)' if prove(f, th, BC, ia) else 'NOT PROVED')

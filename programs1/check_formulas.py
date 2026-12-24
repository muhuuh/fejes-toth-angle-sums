"""Numerical test that text and programs speak about the same functions (floating point; this is a test, not a part of the proof).
 1. F(x,y,z) - 3(1-1/d) from the definition of the kernels K_z with vectors in R^d   against   the deviation form G(A,B,q) of the text;
 2. the enclosures of both box programs at single points   against   the deviation form;
 3. smallest eigenvalues of C0, C1, C2, C3 on 200 random points, and the double integral of K_z for random measures (all must be >= 0);
 4. the largest value of G at random triples (must not be positive, up to rounding of about 1e-15 at nearly coplanar triples).
usage: python check_formulas.py        (both shared libraries must have been compiled)"""
import os, sys, json, ctypes as ct, numpy as np
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from positivity_exact import load, interpolate; pi = np.pi; rng = np.random.default_rng(2026)
SETS = [(s, load(os.path.join(HERE, 'data', s + '.json'))) for s in ('X4', 'X8', 'Y8', 'Y52')]
def fl(v): return np.array([[float(x) for x in r] for r in v]) if isinstance(v, list) and isinstance(v[0], list) else np.array([float(x) for x in v]) if isinstance(v, list) else float(v)
def floats(Z): return {k: fl(v) for k, v in Z.items()}
h = np.array([0, .125, .25, .5]); L = np.diff(h)
def basis(t): t = np.asarray(t, float)[..., None]; r = np.clip(t - h[:3], 0, L); f = np.clip(t - (1 - h[1:]), 0, L); return r + f, r - f          # l_c, w_c
def kernels(Z, P, S):
    lP, wP = basis(P); lS, wS = basis(S); c, s = np.cos, np.sin; eP, eS = [np.concatenate([l, (c(pi * t) - 1)[..., None]], -1) for l, t in ((lP, P), (lS, S))]; oP, oS = [np.concatenate([w, s(pi * t)[..., None]], -1) for w, t in ((wP, P), (wS, S))]
    br = np.minimum(wP, wS) - wP * wS / L; sg = np.where((P > .5) == (S > .5), 1., -1.); q = lambda a, N, b: ((a @ N) * b).sum(-1); eta = Z['eta']; g0 = lambda t: c(pi * t) - 1 + 2 * t
    E0 = eta / 4 * (g0(P) + g0(S)) + (1 + eta) / 2 * (abs(1 - P - S) - abs(P - S)) - eta / 2 * c(pi * P) * c(pi * S)
    O = (1 + eta) * np.minimum(np.minimum(P, S), np.minimum(1 - P, 1 - S)) - eta / 2 * s(pi * P) * s(pi * S)
    return E0, O, q(eP, Z['N2'], eS) + sg * (br @ Z['t2']), q(oP, Z['N3'], oS) + br @ Z['t3'], q(lP, Z['NM'], lS) + sg * (br @ Z['tM'])
def coefficients(Z, d, P, S): E0, O, A2, A3, M = kernels(Z, P, S); be = (d - 2) / (d - 1); C3 = (d - 2) / (d + 1) * A3; return .5 - 1 / d + E0 - be * (A2 + M), O - C3, be * A2, C3, M
def angle(u, v): c = abs((u * v).sum(-1)); s = np.linalg.norm(u - (u * v).sum(-1)[..., None] * v, axis=-1); return 2 / pi * np.arctan2(s, c)                    # unit 90 degrees
def K(Z, d, z, x, y):
    x = x * np.where((x * z).sum(-1) < 0, -1, 1)[..., None]; y = y * np.where((y * z).sum(-1) < 0, -1, 1)[..., None]; u = x - (x * z).sum(-1)[..., None] * z; v = y - (y * z).sum(-1)[..., None] * z
    nu, nv = np.linalg.norm(u, axis=-1), np.linalg.norm(v, axis=-1); ok = (nu > 0) & (nv > 0); u = u / np.where(nu > 0, nu, 1)[..., None]; v = v / np.where(nv > 0, nv, 1)[..., None]
    psi = np.where(ok, 4 / pi * np.arctan2(np.linalg.norm(u - v, axis=-1), np.linalg.norm(u + v, axis=-1)), 1.); c = np.cos(pi / 2 * psi); C0, C1, C2, C3, M = coefficients(Z, d, angle(x, z), angle(y, z))
    P2 = ((d - 1) * c * c - 1) / (d - 2); P3 = ((d + 1) * c ** 3 - 3 * c) / (d - 2); return C0 + C1 * c + C2 * P2 + C3 * P3 + M * ((d - 2) / (d - 1) - np.minimum(psi, 2 - psi))
def F(Z, d, x, y, z): return angle(x, y) + angle(y, z) + angle(z, x) + K(Z, d, z, x, y) + K(Z, d, x, y, z) + K(Z, d, y, z, x)
def V(Z, P, S, e, rho):
    E0, O, A2, A3, M = kernels(Z, P, S); n = 1 + e * e; p = 4 / pi * np.arctan(e); return rho * O * 2 * e * e / n - A2 * 4 * e * e / n ** 2 + rho * A3 * 4 * e * e * (1 - e * e) / n ** 3 - M * np.minimum(p, 2 - p)
def side(A, B, q): a, b = A * pi / 2, B * pi / 2; return 4 / pi * np.arcsin(np.sqrt(np.clip(np.sin((a + b) / 2) ** 2 - q * q / (1 + q * q) * np.sin(a) * np.sin(b), 0, 1)))
def G(Z, A, B, q):
    """deviation form of the text; C = side(A,B,q) must satisfy B <= C <= 2-B"""
    C = side(A, B, q); a, b, s = A * pi / 2, B * pi / 2, (A + B + C) * pi / 4; D = A + B - C; si = np.where(C <= 1, 1., -1.); C1 = np.minimum(C, 2 - C); eta = Z['eta']; ex = q * np.sin(s - a) / np.sin(s); ey = q * np.sin(s - b) / np.sin(s); S = lambda t: np.sin(pi * t)
    return (1 + eta) * (D + 2 * np.minimum(np.maximum(A + B - 1, 0), D)) + eta * S(D / 2) * (S(C + D / 2) - S(A - D / 2) - S(B - D / 2)) + V(Z, A, B, q, 1.) + V(Z, A, C1, ex, -si) + V(Z, B, C1, ey, -si)
def triple(x, y, z):
    """names the lines so that A = angle(x,z) <= B = angle(y,z) <= angle(x,y); returns A, B, q = cot(psi_z/2)"""
    T = np.stack([angle(y, z), angle(x, z), angle(x, y)]); X = np.stack([x, y, z]); o = np.argsort(T, 0); I = np.arange(len(x)); y, x, z = X[o[0], I], X[o[1], I], X[o[2], I]      # the vertex opposite to the largest angle is z
    x = x * np.where((x * z).sum(-1) < 0, -1, 1)[:, None]; y = y * np.where((y * z).sum(-1) < 0, -1, 1)[:, None]; u = x - (x * z).sum(-1)[:, None] * z; v = y - (y * z).sum(-1)[:, None] * z; u /= np.linalg.norm(u, axis=1)[:, None]; v /= np.linalg.norm(v, axis=1)[:, None]
    return angle(x, z), angle(y, z), np.linalg.norm(u + v, axis=1) / np.linalg.norm(u - v, axis=1)
unit = lambda x: x / np.linalg.norm(x, axis=-1)[..., None]
print('1. definition in R^d against the deviation form'); worst = -9.
for d, Z in [(4, SETS[0][1]), (6, interpolate(SETS[0][1], SETS[1][1], 6)), (8, SETS[1][1]), (8, SETS[2][1]), (20, interpolate(SETS[2][1], SETS[3][1], 20)), (52, SETS[3][1])]:
    Z = floats(Z); n = 60000; w = np.concatenate([np.ones((n // 3, d)), np.tile(np.r_[1, 1, 1, np.zeros(d - 3)], (n // 3, 1)), rng.random((n // 3, d)) ** 6]); x, y, z = [unit(rng.normal(size=(n, d)) * w) for _ in range(3)]
    f = F(Z, d, x, y, z) - 3 * (1 - 1 / d); A, B, q = triple(x, y, z); g = G(Z, A, B, q); k = np.argmax(f); worst = max(worst, f.max())
    print('   d=%2d  %d triples  largest difference %.1e   largest G %.2e (at A=%.4f B=%.4f q=%.4f)' % (d, n, abs(f - g).max(), f[k], A[k], B[k], q[k]), flush=True)
print('4. largest value of G at these triples: %.2e' % worst)
print('2. enclosures of the box programs at single points: largest distance of the deviation form from the enclosure')
ptr = lambda a: a.ctypes.data_as(ct.c_void_p); sys.path.insert(0, os.path.join(HERE, 'program_1')); import importlib.util
def module(name, path): sp = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
P1 = module('p1', os.path.join(HERE, 'program_1', 'prove.py')); P2 = module('p2', os.path.join(HERE, 'program_2', 'prove.py'))
def corner(Z, A, B, C1, sg):
    """G for three lines with angles A, B, C' and type sg, through q (tan^2(psi_z/2) from the half angle formula)"""
    a, b, c = A * pi / 2, B * pi / 2, (C1 if sg > 0 else 2 - C1) * pi / 2; s = (a + b + c) / 2; q = np.sqrt(np.sin(s) * np.sin(s - c) / (np.sin(s - a) * np.sin(s - b))); return float(G(Z, np.float64(A), np.float64(B), np.float64(q)))
for name, Zq in SETS:
    Z = floats(Zq); f = os.path.join(HERE, 'data', name + '.json'); d = json.load(open(f)); m = P1.Library(d, 'main_chart.dll'); l = P1.Library(d, 'local_regions.dll'); T, low, _ = P1.exact_checks(d); from mpmath import iv
    B0 = P1.ivf(T['b0']) + 2 * iv.pi * P1.ivf(T['b1']) + iv.pi ** 2 * P1.ivf(T['b2']); B1 = P1.ivf(T['b1']) + iv.pi * P1.ivf(T['b2']); l.dll.settop(ptr(np.array([z for x in list(T.values()) + low + [B0, B1] for z in P1.pair(x)])))
    L2 = P2.library(); L2.setX(P2.p(P2.constants(f))); far = lambda lo, hi, v: max(lo - v, v - hi, 0.); w = {k: 0. for k in ('main 1', 'main 2', 'frame 1', 'frame 2', 'tube 1', 'tube 2', 'isosceles 1', 'isosceles 2')}; n = {k: 0 for k in w}; o = np.zeros(40)
    def note(k, lo, hi, v): w[k] = max(w[k], far(lo, hi, v)); n[k] += 1
    while n['main 1'] < 3000:
        c = n['main 1'] % 3; v = rng.random(3) * [(1, 1, 1.75), (1 / 16, 1, 1.75), (1, 1 / 16, 1.75)][c]; A, B = (v[0] * v[1], v[1]) if c == 0 else (v[0], 1 - v[0] * v[1]) if c == 1 else (v[0] * v[1], 1 - v[1]); q = v[2]; C = side(A, B, q)
        if not (B <= C <= 2 - B) or A * q < 1e-4: continue
        g = float(G(Z, np.float64(A), np.float64(B), np.float64(q))) / (A * q); m.dll.evalpt(c, ptr(v), ptr(o)); note('main 1', o[0], o[1], g)
        if L2.vmain(c, P2.p(v), 1 if C <= 1 else -1, 0, P2.p(o)) == 0: note('main 2', o[0], o[1], g)
    while n['frame 1'] < 2000 or n['tube 1'] < 2000:
        sg = 1 if rng.random() < .5 else -1; a, b, g = sorted(rng.random(3) / 16)[::-1]; q2 = (np.sin(pi / 2 * a) * np.sin(pi / 2 * b), np.sin(pi / 2 * g)); val = corner(Z, 1 - a, 1 - b, 1 - g, sg); tau = 1 if q2[1] - sg * q2[0] >= 0 else -1; v = np.array([a, b, g])   # tau = sign of sg cos psi_z
        if tau > 0: l.dll.framept(ptr(v), ct.c_double(sg), ptr(o)); note('frame 1', o[0], o[1], val)
        L2.vframe(P2.p(np.r_[v, v]), sg, sg * tau, P2.p(o)); note('frame 2', o[0], o[1], val)
        A = 1 / 32 + rng.random() * (1 - 1 / 16); b = min(A, 1 - A, 1 / 8) * rng.random() / 4; t = rng.random(); sa, ca, sb, sc = np.sin(pi / 2 * A), np.cos(pi / 2 * A), np.sin(pi / 2 * b), np.sin(pi / 2 * b * t)
        cz = (sg * sc - ca * sb) / (sa * np.cos(pi / 2 * b)); cx = (sg * sb - ca * sc) / (sa * np.cos(pi / 2 * b * t))
        if abs(cz) >= 1 or abs(cx) >= 1: continue
        val = corner(Z, A, 1 - b, 1 - b * t, sg); l.dll.tubeSpt(ptr(np.array([A, b, t])), ct.c_double(sg), ptr(o)); note('tube 1', o[0], o[1], val); v = np.array([A, b / A, t]); tau = 1 if cz >= 0 else -1
        if L2.vtube(P2.p(np.r_[v, v]), sg, tau, P2.p(o)) == 0: note('tube 2', o[0] * A, o[1] * A, val)
    for i in range(1000):
        A, b = rng.random(2) / 16; q = float(np.sqrt(np.sin(pi / 2 * (1 - b) + pi / 4 * A) * np.sin(pi / 4 * A) / (np.sin(pi / 2 * (1 - b) - pi / 4 * A) * np.sin(pi / 4 * A)))); val = corner(Z, A, 1 - b, 1 - b, 1)
        l.dll.isopt(ptr(np.array([A, b])), ptr(o)); k = np.zeros(4); l.dll.isokink(ptr(np.array([A, A, b, b])), ptr(k)); note('isosceles 1', o[0] + A * k[0], o[1] + A * k[1], val); L2.viso(P2.p(np.array([A, b, A, b])), 1, P2.p(o)); note('isosceles 2', o[0], o[1], val)
    print('   %-4s' % name, '  '.join('%s: %.0e (%d)' % (k, w[k], n[k]) for k in w), flush=True)
print('3. positivity in floating point')
for d, Z in [(4, SETS[0][1]), (8, SETS[1][1]), (8, SETS[2][1]), (52, SETS[3][1])]:
    Z = floats(Z); t = rng.random(200); P, S = np.meshgrid(t, t, indexing='ij'); C = coefficients(Z, d, P, S); e = [np.linalg.eigvalsh((c + c.T) / 2)[0] for c in C[:4]]; mn = 9.
    for i in range(300):
        n = rng.integers(2, 40); z = unit(rng.normal(size=d)); x = unit(rng.normal(size=(n, d)) * rng.random(d) ** 4 + z * rng.normal() * 2); p = rng.random(n) ** 3; p /= p.sum(); X, Y = np.repeat(x, n, 0), np.tile(x, (n, 1)); mn = min(mn, (K(Z, d, np.broadcast_to(z, X.shape), X, Y).reshape(n, n) * np.outer(p, p)).sum())
    print('   d=%2d  smallest eigenvalues of C0..C3: %s   smallest value of M: %.1e   smallest double integral of K_z: %.1e' % (d, ' '.join('%.0e' % v for v in e), C[4].min(), mn), flush=True)

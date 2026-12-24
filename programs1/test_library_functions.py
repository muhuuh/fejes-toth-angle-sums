"""Samples the errors of the C library functions that both box programs trust: the enclosures of the elementary functions are compared with 40 digit values (mpmath).
'ratio' = largest distance of the true value from the middle of the enclosure, divided by half of its width; it must be < 1.
(If an end point is 1 or -1, which is an exact bound of the function, only 'inside or not' is tested.)
usage: python test_library_functions.py"""
import os, ctypes as ct, numpy as np
from mpmath import mp, mpf
mp.dps = 40; HERE = os.path.dirname(os.path.abspath(__file__)); rng = np.random.default_rng(1); worst = {}; count = {}
def note(name, lo, hi, v):
    lo, hi = mpf(float(lo)), mpf(float(hi)); inside = lo <= v <= hi; x = mpf(9) if not inside else mpf(0) if abs(lo) == 1 or abs(hi) == 1 or hi == lo else abs(v - (lo + hi) / 2) / ((hi - lo) / 2); worst[name] = max(worst.get(name, 0), float(x)); count[name] = count.get(name, 0) + 1
def draw(hi): return float(rng.choice([rng.uniform(0, hi), hi * 10 ** rng.uniform(-9, 0)]))
N = 20000
# program 1: sin, cos, sin(x)/x, asin(u)/u, atan(e)/e, asin and their derivatives
L = ct.CDLL(os.path.join(HERE, 'program_1', 'local_regions.dll')); o = np.zeros(6); p = o.ctypes.data_as(ct.c_void_p)
def one(f, x): L.enclose(ct.c_int(f), ct.c_double(x), ct.c_double(x), p); return mpf(x)
sinc1 = lambda x: (mp.cos(x) - mp.sin(x) / x) / x
asinc1 = lambda u: (1 / mp.sqrt(1 - u * u) - mp.asin(u) / u) / u
atanc1 = lambda e: (1 / (1 + e * e) - mp.atan(e) / e) / e
for i in range(N):
    x = one(0, draw(6.6)); note('1 sin', o[0], o[1], mp.sin(x)); note('1 cos', o[2], o[3], mp.cos(x))
    x = one(1, draw(3.09)); note('1 sin(x)/x', o[0], o[1], mp.sin(x) / x); note('1 derivative', o[2], o[3], sinc1(x))
    x = one(2, draw(.95)); note('1 asin(x)/x', o[0], o[1], mp.asin(x) / x); note('1 derivative ', o[2], o[3], asinc1(x))
    x = one(3, draw(10)); note('1 atan(x)/x', o[0], o[1], mp.atan(x) / x); note('1 derivative  ', o[2], o[3], atanc1(x))
    x = one(4, float(rng.uniform(-1, 1))); note('1 asin', o[0], o[1], mp.asin(x))
# program 2: S(y)=sin(sqrt y)/sqrt y, atan(sqrt y)/sqrt y, asin(sqrt y)/sqrt y and derivatives, sin, cos
L = ct.CDLL(os.path.join(HERE, 'program_2', 'boxes.dll')); mp.dps = 50
def two(f, y): L.vfun(ct.c_int(f), ct.c_double(y), p); return mpf(y)
S = lambda y: mp.sin(mp.sqrt(y)) / mp.sqrt(y); S1 = lambda y: (mp.cos(mp.sqrt(y)) - S(y)) / (2 * y); S2 = lambda y: (-S(y) / 2 - 3 * S1(y)) / (2 * y)
T = lambda y: mp.atan(mp.sqrt(y)) / mp.sqrt(y); T1 = lambda y: (1 / (1 + y) - T(y)) / (2 * y)
U = lambda y: mp.asin(mp.sqrt(y)) / mp.sqrt(y); U1 = lambda y: (1 / mp.sqrt(1 - y) - U(y)) / (2 * y); U2 = lambda y: ((1 - y) ** mpf(-1.5) / 2 - 3 * U1(y)) / (2 * y)
for i in range(N):
    for f, hi, fs in ((0, 20., (S, S1, S2)), (1, 1e3, (T, T1)), (2, .9, (U, U1, U2))):
        y = two(f, draw(hi)); [note('2 ' + 'sin atan asin'.split()[f] + " '" * k, o[2 * k], o[2 * k + 1], g(y)) for k, g in enumerate(fs)]
    y = two(3, float(rng.uniform(-7, 7))); note('2 sin(x)', o[0], o[1], mp.sin(y)); note('2 cos(x)', o[2], o[3], mp.cos(y))
for k in worst: print('program %-18s %6d points  ratio %.3f' % (k.strip(), count[k], worst[k]))
print('ALL TRUE VALUES INSIDE' if max(worst.values()) < 1 else 'A TRUE VALUE LIES OUTSIDE')

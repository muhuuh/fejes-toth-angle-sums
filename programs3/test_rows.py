"""Test in floating point, NOT part of the proof: are the rows and the logic clauses of check_certificates.py true for real sets?

usage:  python test_rows.py [number of sets, default 3000] [seed]        (needs numpy; about one minute per 1000 sets)

A set is five pairwise acute free lines of R^4 and a vector u with |u| = 1. For every set the program computes all t, H, Y, E and all
switches from their definitions. It then evaluates every row that occurs in the certificates, after every renaming, and every logic
clause, and at the end the claims of the two certificates themselves. This guards against typing errors in the list of rows.
"""
import json, sys, itertools as I
import numpy as np
import check_certificates as K

def cone(a, G):
    """max over b >= 0 of 2 a.b - b'Gb, by trying all supports"""
    best = 0.0
    for k in range(1, len(a) + 1):
        for S in I.combinations(range(len(a)), k):
            S = list(S)
            try: b = np.linalg.solve(G[np.ix_(S, S)], a[S])
            except np.linalg.LinAlgError: continue
            if (b >= 0).all(): best = max(best, float(a[S] @ b))
    return best

def random_set(rng):
    while True:
        u = np.array([0, 0, 0, 1.0]); s = rng.choice([.3, .6, 1, 1.5, 2.5], size=(5, 1))
        X = rng.normal(size=(5, 4)) * s * [1, 1, 1, rng.choice([0, .3, 1])] + rng.choice([.3, .6, 1, 1.5]) * u
        if rng.random() < .5: X = np.abs(rng.normal(size=(5, 4))) * rng.choice([.1, .4, 1], size=(5, 4)); u = np.abs(rng.normal(size=4)); u /= np.linalg.norm(u)
        X /= np.linalg.norm(X, axis=1)[:, None]; a = X @ u; X[a < 0] *= -1; a = abs(a); G = X @ X.T
        off = [(i, j) for i in range(5) for j in range(5) if i != j]
        if all(G[i, j] > 1e-3 and a[i] - G[i, j] * a[j] > 1e-3 for i, j in off): return a, G

def values(a, G):
    n = K.name; V = {'1': 1.0, 'eps': 0.0}
    for i in range(5): V['t%d' % i] = a[i] ** 2
    for i, j in I.permutations(range(5), 2): V['Y%d%d' % (i, j)] = a[i] * G[i, j] * (a[j] - G[i, j] * a[i]) / (1 - G[i, j] ** 2)
    for i, j in I.combinations(range(5), 2):
        p = max(0, min(a[i], (a[i] - G[i, j] * a[j]) / (1 - G[i, j] ** 2))); q = a[j] - G[i, j] * p
        V['H' + n((i, j))] = (a[i] - p) ** 2 + (a[j] - q) ** 2 + 2 * G[i, j] * p * q
    for k in (3, 4, 5):
        for S in I.combinations(range(5), k):
            S = list(S); V['E' + n(S)] = 0.0
            V['E' + n(S)] = cone(a[S], G[np.ix_(S, S)]) - value(K.F1(S), V)
    return V

value = lambda e, V: float(sum(float(c) * V[k] for k, c in e.items()))

def switch(z, V, G):
    """truth value of a switch, from its definition"""
    if z[0] == 'b': p, r, s = int(z[1]), int(z[3]), int(z[4]); return G[r, s] <= G[p, r] * G[p, s]
    if z[0] in 'xy': p = z[1]; return sum(V['Y' + p + r] for r in z[3:]) > V['t' + p]
    if z[0] == 'o': return V['t' + z[1]] >= V['t' + z[3]]
    if z[0] == 'm': rest = [k for k in z[4:] if k not in z[1:3]]; return value(K.row('A', 'merge %s %s' % (z[1:3], ''.join(rest)))[0], V) >= -1e-12
    if z[0] == 's': return value(K.row('A', 'single ' + z[1:])[0], V) >= -1e-12

def main(number, seed):
    rng = np.random.default_rng(seed); rows, clauses, low, active = {}, {}, {}, {}
    for mode in 'AB':
        fixed = {'A': (0,), 'B': (3, 4)}[mode]; G5 = [g for g in I.permutations(range(5)) if all(g[i] == i for i in fixed)]
        names = {r for it in json.load(open('certificate_%s.json' % mode, encoding='utf-8'))['items'] for c, r in it}
        rows[mode] = [(r, *K.row(mode, r)) for r in sorted({K.rename(r, g) for r in names for g in G5}) if r.split()[0] not in ('part', 'cells1', 'cells2')]
        clauses[mode] = K.logic(mode)
    seen, wrong, claim, bad = {'A': 0, 'B': 0}, 0, {'A': 9.0, 'B': 9.0}, 0
    for _ in range(number):
        a, G = random_set(rng); order = sorted(range(5), key=lambda i: -a[i]); l = order[0]
        pairs = lambda p: [e for e in I.combinations([i for i in range(5) if i != p], 2)]
        beaten = [e for e in pairs(l) if G[e] <= G[l, e[0]] * G[l, e[1]]]
        for mode in 'AB':
            if mode == 'A':
                if not beaten: continue
                g = [l] + [i for i in range(5) if i != l and i not in beaten[0]] + list(beaten[0])
            else:
                if beaten: continue
                busy = lambda p: any(G[e] <= G[p, e[0]] * G[p, e[1]] or sum(G[p, r] * (a[r] - G[p, r] * a[p]) / (1 - G[p, r] ** 2) for r in e) > a[p] for e in pairs(p))
                rest = [i for i in order[1:]]; four = [q for q in rest if all(busy(p) for p in rest if p != q)]
                if not four: continue
                q = four[rng.integers(len(four))]; r3 = [i for i in rest if i != q]; g = [r3[0], r3[1], r3[2], l, q]
            aa, GG = a[g], G[np.ix_(g, g)]; V = values(aa, GG); seen[mode] += 1; sw = {}
            true = lambda lit: sw.setdefault(lit[1:], switch(lit[1:], V, GG)) == (lit[0] == '+')
            for r, e, cond in rows[mode]:
                if all(true(z) for z in cond):
                    k = r.split()[0]; v = value(e, V); low[k] = min(low.get(k, 9), v); active[k] = active.get(k, 0) + 1; bad += v < -1e-9
            wrong += sum(not any(true(z) for z in c) for c in clauses[mode])
            if mode == 'A':
                def partitions(S):
                    if not S: yield []; return
                    for p in partitions(S[1:]):
                        yield [[S[0]]] + p
                        for k in range(len(p)): yield p[:k] + [[S[0]] + p[k]] + p[k + 1:]
                names = ['part ' + ' '.join(K.name(c) for c in p) for p in partitions([0, 1, 2, 3, 4]) if len(p) >= 3]
            else: names = ['cells1', 'cells2']
            claim[mode] = min(claim[mode], max(-value(K.row(mode, r)[0], V) for r in names))
    print('sets: %d, in case A: %d, in case B: %d' % (number, seen['A'], seen['B']))
    print('smallest value of each kind of row (times active):', ', '.join('%s %.1e (%d)' % (k, low[k], active[k]) for k in sorted(low)))
    print('rows below -1e-9: %d, false logic clauses: %d, smallest best slack of the claims: A %.2e, B %.2e' % (bad, wrong, claim['A'], claim['B']))

if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3000, int(sys.argv[2]) if len(sys.argv) > 2 else 1)

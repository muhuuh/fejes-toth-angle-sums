"""Exact check of the two certificates for five pairwise acute free lines (Section 3.9 of the text).

usage:  python check_certificates.py            (needs certificate_A.json and certificate_B.json in the same folder)

Only integers and fractions are used, no floating point, no other package, no search. Lines are 0,1,2,3,4. Unknowns (all >= 0):
  '1' = |u|^2,  't0' = t_0,  'H01' = H_01,  'Y01' = Y^0_1 (pivot first),  'E012' = E_{0,1,2},  'eps' = smallest failure of a scheme.
Switches, each 1 (true) or 0 (false), written '+name' or '-name':
  b0:12  line 0 beats the pair {1,2};            x0:12, y0:123  the X-sum of the pair (triple) at the pivot 0 is > 1;
  m12:0123  merging {1,2} works in {0,1,2,3};    s0123  the four single classes work in {0,1,2,3};
  o0:1  line 0 stands before line 1 in the order of lengths (longest first); only in certificate B.
"""
import json, sys, itertools as I
from fractions import Fraction as Q

name = lambda S: ''.join(map(str, sorted(S)))
R = {0, 1, 2, 3, 4}

# ---- linear expressions are dictionaries {unknown: coefficient} ----
def add(*parts):
    """add((c1, e1), (c2, e2), ...) = c1 e1 + c2 e2 + ..."""
    d = {}
    for c, e in parts:
        for k, v in e.items(): d[k] = d.get(k, 0) + Q(c) * v
    return {k: v for k, v in d.items() if v}
ONE, EPS = {'1': 1}, {'eps': 1}
t = lambda i: {'t%d' % i: 1}
H = lambda i, j: {'H' + name((i, j)): 1}
Y = lambda p, r: {'Y%d%d' % (p, r): 1}
E = lambda *S: {'E' + name(S): 1} if len(S) > 2 else {}                  # E = 0 for one or two lines
F1 = lambda S: add(*[(1, t(i)) for i in S], *[(-1, H(i, j)) for i, j in I.combinations(S, 2)])
F2 = lambda S: add((1, F1(S)), *[(1, t(i)) for i in S])
L = lambda S: add((1, F1(S)), (1, E(*S)))

# ---- switches; v is '+' (true) or '-' (false) ----
b = lambda v, p, r, s: '%sb%d:%s' % (v, p, name((r, s)))
x = lambda v, p, *T: '%s%s%d:%s' % (v, 'x' if len(T) == 2 else 'y', p, name(T))
flip = lambda lit: ('-' if lit[0] == '+' else '+') + lit[1:]

def before(mode, p, r):
    """condition 'p is before r in the order of lengths'; [] if this is known. A: 0 is the longest line. B: 3 is."""
    if p == {'A': 0, 'B': 3}[mode]: return []
    assert mode == 'B' and r != 3 and p != r
    return ['+o%d:%d' % (p, r)] if p < r else ['-o%d:%d' % (r, p)]

PATTERN = ('C2', 'glue', 'triple')                                            # in these rows the last word is a 0/1 pattern

def row(mode, text):
    """A row is a name with numbers. Result: (expression, conditions). Meaning: if the conditions hold, then expression >= 0."""
    w = text.split(); n = w[0]; a = [[int(c) for c in z] for z in w[1:]]      # digits, so '012' is the list 0,1,2
    lines = sum(a[:-1] if n in PATTERN else a, []); assert len(set(lines)) == len(lines) and set(lines) <= R   # all lines different
    if n == 'H<t':    (p, r), = a; return add((1, t(p)), (-1, H(p, r))), []                              # (R1)
    if n == 'Y<t':    (p, r), = a; return add((1, t(p)), (-1, Y(p, r))), []                              # (R1)
    if n == 'H>YY':   (p, r), = a; return add((1, H(p, r)), (-1, Y(p, r)), (-1, Y(r, p))), []            # (R1)
    if n == 'H<YY':   (p, r), = a; return add((-1, H(p, r)), (1, Y(p, r)), (1, Y(r, p))), []             # (R1)
    if n == 'L<1':    S, = a; return add((1, ONE), (-1, L(S))), []                                       # (R2)
    if n == 'Lup':    S, (r,) = a; assert r not in S; return add((1, L(S + [r])), (-1, L(S))), []        # (R2)
    if n == 'Eup':    S, (r,) = a; assert r not in S; return add((1, E(*S, r)), (-1, E(*S))), []         # (R2)
    if n == 'long1':  (p, r), = a; return add((1, t(p)), (-1, t(r))), before(mode, p, r)                 # (R3)
    if n == 'long2':  (p, r), = a; return add((1, Y(r, p)), (-1, Y(p, r))), before(mode, p, r)           # (R3)
    if n == 'long3':  (p, r), = a; return add((Q(1, 2), t(p)), (-1, Y(p, r))), before(mode, p, r)        # (R3)
    if n == 'sum>1':  # (R4): X-sum of the pair or triple T at the pivot p
        (p,), T = a; assert p not in T; return add((-1, t(p)), *[(1, Y(p, r)) for r in T]), [x('+', p, *T)]
    if n == 'sum<1':  # (R4)
        (p,), T = a; assert p not in T; return add((1, t(p)), *[(-1, Y(p, r)) for r in T]), [x('-', p, *T)]
    if n == 'S1':     # (R5)
        (p,), (r, s) = a; return add((1, E(p, r, s)), (-1, H(r, s))), [b('+', p, r, s), x('-', p, r, s)]
    if n == 'merge':  # (R6): the classes {r,s}, {m}, {k}
        (r, s), (m, k) = a
        return add((1, E(r, s, m)), (1, E(r, s, k)), (-1, H(r, s))), ['+m%s:%s' % (name((r, s)), name((r, s, m, k)))]
    if n == 'single': # (R6): four single classes
        S, = a; assert len(set(S)) == 4
        return add((-1, ONE), (1, F1(S)), *[(1, E(*T)) for T in I.combinations(S, 3)]), ['+s' + name(S)]
    if n == 'C2':     # (R7): pivot p, X-sum of {r,s} > 1; i, j say why {r,q} and {s,q} are harmless (0: not beaten, 1: X-sum > 1)
        (p, q), (r, s), (i, j) = a
        why = lambda z, k: x('+', p, z, q) if k else b('-', p, z, q)
        return add((1, E(p, q, r)), (1, E(p, q, s)), (-1, H(p, q))), [x('+', p, r, s), why(r, i), why(s, j)]
    if n == 'glue':   # (R8): base X,Z; added lines v,l; i, j choose one false statement of each of the two patterns
        (X, Z), (v, l), (i, j) = a
        return (add((1, E(X, Z, v, l)), (-1, E(X, Z, v)), (-1, E(X, Z, l))),
                [b('-', Z, l, X) if i else b('-', X, v, Z), b('-', X, l, Z) if j else b('-', Z, v, X)])
    if n == 'path':   # (R9): X beats {v,Z}, Z beats {l,X}
        (X, Z), (v, l) = a
        return (add((1, E(X, Z, v, l)), (-1, H(v, Z)), (-1, H(l, X))),
                [b('+', X, v, Z), b('+', Z, l, X), x('-', X, Z, v), x('-', Z, X, l)])
    if n == 'triple': # (R10): for the pairs {T0,T1}, {T0,T2}, {T1,T2}: 1 = beaten by p, 0 = not beaten
        (p,), T, pat = a; pairs = list(I.combinations(T, 2)); assert p not in T and len(T) == len(pat) == 3
        return (add((1, E(p, *T)), *[(-1, H(*e) if k else E(p, *e)) for k, e in zip(pat, pairs)]),
                [x('-', p, *T)] + [b('+' if k else '-', p, *e) for k, e in zip(pat, pairs)])
    if n == 'XH':     # (R11)
        (p, q), T = a; assert len({p, q, *T}) == 5
        return add((-1, H(p, q)), *[(1, E(p, q, r)) for r in T]), [x('+', p, *T)] + [b('-', p, q, r) for r in T]
    everything = [0, 1, 2, 3, 4]
    if n == 'part':   # certificate A: the partition of the five lines into the given classes fails by at least eps
        assert mode == 'A' and len(a) >= 3 and sorted(sum(a, [])) == everything
        return add((1, F2(everything)), (len(a) - 3, ONE), (-1, EPS), *[(-1, L(sorted(R - set(c)))) for c in a]), []
    if n == 'cells1': # certificate B: F_2(R) <= L_R + L_{R-3} + L_{R-4} fails by at least eps
        assert mode == 'B'
        return add((1, F2(everything)), (-1, L(everything)), (-1, L([0, 1, 2, 4])), (-1, L([0, 1, 2, 3])), (-1, EPS)), []
    if n == 'cells2': # certificate B: F_2(R) <= 2 L_R + L_{R-3-4} fails by at least eps
        assert mode == 'B'
        return add((1, F2(everything)), (-2, L(everything)), (-1, L([0, 1, 2])), (-1, EPS)), []
    raise ValueError(text)

def rename(text, g):
    """apply a renaming g of the lines to the numbers of a row; the 0/1 choices at the end of C2, glue, triple stay"""
    w = text.split(); keep = w[-1:] if w[0] in PATTERN else []
    return ' '.join(w[:1] + [''.join(str(g[int(c)]) for c in z) for z in w[1:len(w) - len(keep)]] + keep)

def check_item(mode, item):
    """item = [[multiplier, row], ...]. The sum must have no positive coefficient and a negative one at eps.
    As the sum is >= 0 and all unknowns are >= 0, the conditions of its rows cannot hold together with eps > 0.
    Result: the clause 'one of the conditions is false'."""
    total, conditions = [], set()
    for c, text in item:
        c = Q(c); assert c > 0
        e, cond = row(mode, text); total.append((c, e)); conditions |= set(cond)
    total = add(*total)
    assert total.get('eps', 0) < 0 and all(v < 0 for v in total.values()), item
    return [flip(z) for z in sorted(conditions)]

def logic(mode):
    """Clauses that hold for every real set (Section 3.9), and the choice of names."""
    out = []
    for T in I.combinations(sorted(R), 3):                            # two lines of a triple cannot both beat the other two
        for p, r in I.combinations(T, 2):
            s, = set(T) - {p, r}; out.append([b('-', p, r, s), b('-', r, p, s)])
    for p in sorted(R):                                               # a pair with X-sum > 1 lies only in triples with X-sum > 1
        for T in I.combinations(sorted(R - {p}), 3):
            for e in I.combinations(T, 2): out.append([x('-', p, *e), x('+', p, *T)])
    for S in I.combinations(sorted(R), 4):                            # the proposition on four lines, for every four of the five
        out.append(['+s' + name(S)] + ['+m%s:%s' % (name(e), name(S)) for e in I.combinations(S, 2)])
    longest = {'A': 0, 'B': 3}[mode]
    for e in I.combinations(sorted(R - {longest}), 2):
        out.append([x('-', longest, *e)])                             # (R3): at a longest line no X-sum of a pair is > 1
        if mode == 'B': out.append([b('-', longest, *e)])             # B: the longest line beats no pair
    if mode == 'A': out.append([b('+', 0, 3, 4)])                     # A: line 0 beats a pair, and we call it {3,4}
    if mode == 'B':
        for p in (0, 1, 2):                                           # B: the proposition on a good pivot does not apply to p
            out.append([f('+', p, *e) for f in (b, x) for e in I.combinations(sorted(R - {p}), 2)])
        o = lambda v, p, r: v + 'o%d:%d' % (p, r) if p < r else flip(v + 'o%d:%d' % (r, p))
        for p, r, s in I.permutations((0, 1, 2, 4), 3): out.append([o('-', p, r), o('-', r, s), o('+', p, s)])   # an order
        out += [['+o0:1'], ['+o1:2']]                                 # names: 0, 1, 2 in the order of lengths
    return out

def follows(clause, hints, known):
    """If all literals of the clause are false, the hinted clauses, read in this order, force one literal after the other
    and end in a contradiction. Then the clause follows from the known ones."""
    true = {flip(z) for z in clause}
    for h in hints:
        rest = [z for z in known[h] if flip(z) not in true]
        if not rest: return True
        if len(rest) > 1: return False
        true.add(rest[0])
    return False

def check(mode, file):
    data = json.load(open(file, encoding='utf-8'))
    fixed = {'A': (0,), 'B': (3, 4)}[mode]                            # these lines keep their names
    G = [g for g in I.permutations(range(5)) if all(g[i] == i for i in fixed)]
    known = logic(mode); n0 = len(known)
    for item in data['items']:                                        # every item is checked again after every renaming
        for g in G: known.append(check_item(mode, [[c, rename(r, g)] for c, r in item]))
    n1 = len(known)
    for clause, hints in data['refutation']:
        assert follows(clause, hints, known), clause
        known.append(clause)
    assert known[-1] == []                                            # the empty clause: no assignment of the switches is left
    den = max(Q(c).denominator for item in data['items'] for c, r in item)
    print('certificate %s: %d items, %d renamings, %d checked combinations, largest denominator %d, %d logic clauses, '
          'refutation with %d steps: CORRECT' % (mode, len(data['items']), len(G), n1 - n0, den, n0, len(data['refutation'])))

if __name__ == '__main__':
    if not __debug__: sys.exit('run this program without the option -O: it uses assert')
    check('A', 'certificate_A.json'); check('B', 'certificate_B.json')

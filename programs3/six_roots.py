"""Cross-check of the list of cases in Section 3.10 (six lines). The text also derives this list by hand.

usage:  python six_roots.py        (a few seconds, integers only, no other package)

The program lists all graphs with 6 vertices (edge = acute pair) up to renaming, keeps those that cannot be colored with three
colors, and says for each which of the four arguments of Section 3.10 closes it:
  (a) a line z with at most two acute partners; the five others are pairwise acute except for one pair;
  (b) four pairwise acute lines Q; each of the two others has at most two acute partners in Q, and in each of the seven
      partitions of Q both find two cells, with at most one cell in common if the two lines are acute;
  (c) a line z with at most one acute partner (impossible at a maximum);
  (d) three colorings with 3 colors, each class with at most one acute pair; the three sets of acute pairs of equal color are
      disjoint, and none of their pairs lies in one connected component of the graph of non-acute pairs.
"""
import itertools as I
from collections import Counter

V = range(6)
PAIRS = list(I.combinations(V, 2)); NUM = {e: i for i, e in enumerate(PAIRS)}
RENAME = [[NUM[tuple(sorted((g[a], g[b])))] for a, b in PAIRS] for g in I.permutations(V)]
COLORINGS = list(I.product(range(3), repeat=6))

def representatives():
    seen, out = bytearray(1 << 15), []
    for m in range(1 << 15):
        if seen[m]: continue
        out.append([e for i, e in enumerate(PAIRS) if m >> i & 1]); bits = [i for i in range(15) if m >> i & 1]
        for g in RENAME: seen[sum(1 << g[i] for i in bits)] = 1
    return out

def rule_abc(E):
    acute = lambda i, j: (min(i, j), max(i, j)) in E
    for z in V:
        others = [v for v in V if v != z]; missing = sum(not acute(*e) for e in I.combinations(others, 2)); deg = sum(acute(z, v) for v in others)
        if missing == 1 and deg <= 2: return '(a) z = %d' % z
    for S in I.combinations(V, 4):
        if not all(acute(*e) for e in I.combinations(S, 2)): continue
        y, z = [v for v in V if v not in S]
        partitions = [[{r} for r in S]] + [[set(e)] + [{r} for r in S if r not in e] for e in I.combinations(S, 2)]
        def fits(classes):
            choice = [[c for c in I.combinations(range(len(classes)), 2)      # cell number k is S minus classes[k]
                       if all(not acute(w, q) or any(q in classes[k] for k in c) for q in S)] for w in (y, z)]
            return any(not acute(y, z) or len(set(c) & set(d)) < 2 for c in choice[0] for d in choice[1])
        if all(fits(p) for p in partitions): return '(b) Q = ' + ''.join(map(str, S))
    for z in V:
        if sum(acute(z, v) for v in V if v != z) <= 1: return '(c) z = %d' % z

def rule_d(E):
    comp = list(V)
    for _ in V:
        for a, b in PAIRS:
            if (a, b) not in E: comp[a] = comp[b] = min(comp[a], comp[b])
    good = {}
    for c in COLORINGS:
        M = [e for e in E if c[e[0]] == c[e[1]]]
        if len({c[e[0]] for e in M}) == len(M) and all(comp[a] != comp[b] for a, b in M): good.setdefault(frozenset(M), c)
    for T in I.combinations(sorted(good, key=lambda M: (len(M), sorted(M))), 3):
        if len(T[0] | T[1] | T[2]) == sum(map(len, T)):
            return '(d) ' + ' ; '.join(' '.join('%d%d' % e for e in sorted(M)) + ' from ' + '|'.join(''.join(str(v) for v in V if good[M][v] == k) for k in range(3)) for M in T)

graphs = representatives(); count = Counter(); total = 0
for E in sorted(graphs, key=len):
    if any(all(c[a] != c[b] for a, b in E) for c in COLORINGS): continue
    total += 1; reason = rule_abc(E) or rule_d(E) or 'OPEN'; count[reason[:3]] += 1
    print('%2d acute pairs, non-acute: %-32s %s' % (len(E), ' '.join('%d%d' % e for e in PAIRS if e not in E) or 'none', reason))
print('graphs with 6 vertices: %d, not 3-colorable: %d, closed by (a) %d, (b) %d, (c) %d, (d) %d, open %d'
      % (len(graphs), total, count['(a)'], count['(b)'], count['(c)'], count['(d)'], count['OPE']))

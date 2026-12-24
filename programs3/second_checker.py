"""Second check of the two certificates for five pairwise acute free lines (Section 3.9 of the text).

usage (in this folder, plain Python 3, no other package; the program only reads the two certificate files):
    python second_checker.py             checks both certificates step by step                        (3 seconds)
    python second_checker.py solve       ignores the refutation in the files; a small solver decides
                                         by itself whether the clauses contradict each other         (5 seconds)
    python second_checker.py controls    leaves out parts of the clauses; most of these weaker lists
                                         must have a solution, otherwise the result of the solver says nothing   (10 seconds)

What it does. It builds the inequalities (R1) to (R11) from the general formulas F_k(S) = k sum t_i - sum H_ij and
L_S = F_1(S) + E_S, adds up every item of a certificate with fractions, and gets one clause for every item and every renaming
of the lines. Together with the logic clauses of Section 3.9 these clauses contradict each other. The first mode follows the
refutation in the file, the second mode finds the contradiction by its own search (conflict-driven clause learning).

Relation to check_certificates.py. This program shares no code with it: unknowns and switches are tuples and sets here, not
strings, and a renaming acts on them, not on the text of a row. But the author of this program had read check_certificates.py,
and the following conventions of the certificate files are taken from it:
  * the order of the numbers in a row, for example 'merge 34 12' for the classes {3,4}, {1}, {2};
  * the meaning of the 0/1 digits at the end of the rows 'C2', 'glue' and 'triple';
  * the names of the switches in the files (b0:12, x0:12, y0:123, m12:0123, s0123, o0:1);
  * the order of the logic clauses, because the refutation refers to clauses by their numbers.
The mode 'solve' does not use the last convention.
The program does not check the proofs of (R1) to (R11) and of the logic clauses. They are in the text.
"""
import sys, os, json
from fractions import Fraction
from itertools import combinations, permutations

HERE = os.path.dirname(os.path.abspath(__file__))
ALL = frozenset(range(5))
fs = frozenset


class Reject(Exception):
    pass


def need(cond, msg='rejected'):
    if not cond: raise Reject(msg)


# ---------- linear forms: {unknown: coefficient} ---------------------------------------------------------------------
class Lin(dict):
    def plus(self, other, c=1):
        for k, v in other.items():
            w = self.get(k, Fraction(0)) + Fraction(c) * v
            if w == 0: self.pop(k, None)
            else: self[k] = w
        return self


def unit(k): return Lin({k: Fraction(1)})
def T(i): return unit(('t', i))
def ONE(): return unit(('one',))                              # |u|^2
def EPS(): return unit(('eps',))                              # smallest failure
def HH(i, j):
    need(i != j); return unit(('H', fs((i, j))))
def YY(p, r):                                                 # Y^p_r, pivot p
    need(p != r); return unit(('Y', p, r))
def EE(S):                                                    # E_S = 0 for one or two lines
    return unit(('E', fs(S))) if len(fs(S)) >= 3 else Lin()


def Fk(k, S):
    out = Lin()
    for i in S: out.plus(T(i), k)
    for i, j in combinations(sorted(S), 2): out.plus(HH(i, j), -1)
    return out


def LL(S): return Fk(1, S).plus(EE(S))


# ---------- literals: (truth value, switch) --------------------------------------------------------------------------
def beats(p, r, s, val=True):                                 # p beats {r,s}
    need(len({p, r, s}) == 3); return (val, ('b', p, fs((r, s))))
def big(p, S, val=True):                                      # the X-sum of S at p is > 1
    S = fs(S); need(p not in S and len(S) in (2, 3)); return (val, ('x', p, S))
def merged(k, l, Q, val=True):                                # (3.14) holds for the classes {k,l} and two single lines of Q
    Q = fs(Q); need(k != l and {k, l} <= Q and len(Q) == 4); return (val, ('m', fs((k, l)), Q))
def singles(Q, val=True):                                     # (3.15) holds for Q
    need(len(fs(Q)) == 4); return (val, ('s', fs(Q)))
def stands_before(p, r, val=True):                            # a strict order, so 'r before p' is the negation
    need(p != r); return (val, ('o', p, r)) if p < r else (not val, ('o', r, p))
def neg(z): return (not z[0], z[1])
def sort_key(z): return (z[0], [sorted(x) if isinstance(x, frozenset) else [x] for x in z[1][1:]], z[1][0])


def longer(mode, p, r):
    """conditions that give t_p >= t_r; the longest line is 0 in A and 3 in B"""
    need(p != r); top = 0 if mode == 'A' else 3
    if p == top: return []
    need(mode == 'B' and r != top, 'no reason for t_p >= t_r')
    return [stands_before(p, r)]


# ---------- the rows of the table ------------------------------------------------------------------------------------
def digits(w):
    need(w.isdigit() and all(c in '01234' for c in w), 'bad number'); return [int(c) for c in w]


def distinct(*lists):
    L = [x for l in lists for x in l]; need(len(set(L)) == len(L), 'lines not different')


def numbers(a, *lengths):
    """the numbers of a row, with the prescribed lengths (None: any), all lines different"""
    need(len(a) == len(lengths)); out = [digits(z) for z in a]
    need(all(n is None or len(z) == n for z, n in zip(out, lengths))); distinct(*out)
    return out


def bits(w, n):
    need(len(w) == n and set(w) <= {'0', '1'}); return [c == '1' for c in w]


def inequality(mode, text):
    """returns (linear form, conditions); meaning: if the conditions hold, the form is >= 0"""
    w = text.split(); need(w); n, a = w[0], w[1:]
    if n in ('H<t', 'Y<t', 'H>YY', 'H<YY', 'long1', 'long2', 'long3'):
        (p, r), = numbers(a, 2)
        if n == 'H<t': return T(p).plus(HH(p, r), -1), []                                            # (R1)
        if n == 'Y<t': return T(p).plus(YY(p, r), -1), []                                            # (R1)
        if n == 'H>YY': return HH(p, r).plus(YY(p, r), -1).plus(YY(r, p), -1), []                    # (R1)
        if n == 'H<YY': return YY(p, r).plus(YY(r, p)).plus(HH(p, r), -1), []                        # (R1)
        cond = longer(mode, p, r)                                                                    # (R3)
        if n == 'long1': return T(p).plus(T(r), -1), cond
        if n == 'long2': return YY(r, p).plus(YY(p, r), -1), cond
        return Lin().plus(T(p), Fraction(1, 2)).plus(YY(p, r), -1), cond
    if n == 'L<1':                                                                                   # (R2)
        S, = numbers(a, None); return ONE().plus(LL(S), -1), []
    if n in ('Lup', 'Eup'):                                                                          # (R2)
        S, r = numbers(a, None, 1); f = LL if n == 'Lup' else EE
        return Lin().plus(f(S + r)).plus(f(S), -1), []
    if n in ('sum>1', 'sum<1'):                                                                      # (R4)
        (p,), S = numbers(a, 1, None); s = Lin()
        for r in S: s.plus(YY(p, r))
        if n == 'sum>1': return s.plus(T(p), -1), [big(p, S)]
        return T(p).plus(s, -1), [big(p, S, False)]
    if n == 'S1':                                                                                    # (R5)
        (p,), (r, s) = numbers(a, 1, 2)
        return EE((p, r, s)).plus(HH(r, s), -1), [beats(p, r, s), big(p, (r, s), False)]
    if n == 'merge':                                                                                 # (R6), (3.14)
        (k, l), (i, j) = numbers(a, 2, 2)
        return EE((i, k, l)).plus(EE((j, k, l))).plus(HH(k, l), -1), [merged(k, l, (i, j, k, l))]
    if n == 'single':                                                                                # (R6), (3.15)
        Q, = numbers(a, 4); s = Lin()
        for r in Q: s.plus(EE([z for z in Q if z != r]))
        return s.plus(ONE(), -1).plus(Fk(1, Q)), [singles(Q)]
    if n == 'C2':                                                  # (R7): pivot p, X-sum of r and s > 1
        need(len(a) == 3); (p, q), (r, s) = numbers(a[:2], 2, 2); cond = [big(p, (r, s))]
        for z, bit in zip((r, s), bits(a[2], 2)):                  # why {z,q} is harmless; 0: p does not beat it, 1: its X-sum is > 1
            cond.append(big(p, (z, q)) if bit else beats(p, z, q, False))
        return EE((p, q, r)).plus(EE((p, q, s))).plus(HH(p, q), -1), cond
    if n == 'glue':                                                # (R8): one statement of each of the two patterns is false
        need(len(a) == 3); (x, y), (v, l) = numbers(a[:2], 2, 2); i, j = bits(a[2], 2)
        first = beats(y, l, x, False) if i else beats(x, v, y, False)                # pattern: x beats {v,y} and y beats {l,x}
        second = beats(x, l, y, False) if j else beats(y, v, x, False)               # pattern: y beats {v,x} and x beats {l,y}
        return EE((v, l, x, y)).plus(EE((v, x, y)), -1).plus(EE((l, x, y)), -1), [first, second]
    if n == 'path':                                                                                  # (R9)
        (x, y), (v, l) = numbers(a, 2, 2)
        return (EE((v, l, x, y)).plus(HH(v, y), -1).plus(HH(l, x), -1),
                [beats(x, v, y), beats(y, l, x), big(x, (y, v), False), big(y, (x, l), False)])
    if n == 'triple':                                              # (R10): 1 = p beats the pair, 0 = p does not beat it
        need(len(a) == 3); (p,), S = numbers(a[:2], 1, 3); out, cond = EE([p] + S), [big(p, S, False)]
        for bit, (i, j) in zip(bits(a[2], 3), combinations(S, 2)):
            out.plus(HH(i, j) if bit else EE((p, i, j)), -1); cond.append(beats(p, i, j, bit))
        return out, cond
    if n == 'XH':                                                                                    # (R11)
        (p, q), S = numbers(a, 2, 3); out, cond = Lin().plus(HH(p, q), -1), [big(p, S)]
        for r in S: out.plus(EE((p, q, r))); cond.append(beats(p, q, r, False))
        return out, cond
    if n == 'part':                                                # A: F_2(R) - sum L_{R-K_j} + (m-3)|u|^2 - eps >= 0
        need(mode == 'A' and len(a) >= 3); K = numbers(a, *[None] * len(a)); need(fs(sum(K, [])) == ALL)
        out = Fk(2, ALL).plus(ONE(), len(K) - 3).plus(EPS(), -1)
        for c in K: out.plus(LL(ALL - set(c)), -1)
        return out, []
    if n == 'cells1':                                              # B: F_2(R) - L_R - L_{R-3} - L_{R-4} - eps >= 0
        need(mode == 'B' and not a)
        return Fk(2, ALL).plus(LL(ALL), -1).plus(LL(ALL - {3}), -1).plus(LL(ALL - {4}), -1).plus(EPS(), -1), []
    if n == 'cells2':                                              # B: F_2(R) - 2 L_R - L_{R-3-4} - eps >= 0
        need(mode == 'B' and not a)
        return Fk(2, ALL).plus(LL(ALL), -2).plus(LL(ALL - {3, 4}), -1).plus(EPS(), -1), []
    raise Reject('unknown inequality ' + text)


# ---------- renaming -------------------------------------------------------------------------------------------------
def rename_unknown(k, g):
    if k[0] in ('one', 'eps'): return k
    if k[0] == 't': return ('t', g[k[1]])
    if k[0] == 'Y': return ('Y', g[k[1]], g[k[2]])
    return (k[0], fs(g[i] for i in k[1]))


def rename_literal(z, g):
    val, k = z; img = lambda S: fs(g[i] for i in S)
    if k[0] in ('b', 'x'): return (val, (k[0], g[k[1]], img(k[2])))
    if k[0] == 'm': return (val, ('m', img(k[1]), img(k[2])))
    if k[0] == 's': return (val, ('s', img(k[1])))
    return stands_before(g[k[1]], g[k[2]], val)


def renamings(mode):
    fixed = (0,) if mode == 'A' else (3, 4)
    return [g for g in permutations(range(5)) if all(g[i] == i for i in fixed)]


def item_clauses(mode, item):
    """one clause for every renaming: 'one of the conditions of the rows is false'"""
    need(isinstance(item, list) and item, 'empty item'); rows = []
    for c, text in item:
        c = Fraction(c); need(c > 0, 'multiplier not positive'); rows.append((c,) + inequality(mode, text))
    out = []
    for g in renamings(mode):
        total, conditions = Lin(), set()
        for c, form, cond in rows:
            total.plus({rename_unknown(k, g): v for k, v in form.items()}, c); conditions |= {rename_literal(z, g) for z in cond}
        need(total.get(('eps',), 0) < 0, 'eps does not have a negative coefficient')
        need(all(v <= 0 for v in total.values()), 'positive coefficient in a sum')
        out.append(sorted((neg(z) for z in conditions), key=sort_key))
    return out


# ---------- the logic clauses ----------------------------------------------------------------------------------------
GROUPS = {'two': 'two lines of a triple', 'mono': 'a pair in a triple', 'four': 'the seven switches', 'longsum': 'no X-sum of a pair > 1 at a longest line',
          'beat': 'line 0 beats {3,4}', 'nobeat': 'line 3 beats nobody', 'busy': 'a switch for each of 0, 1, 2', 'order': 'o is an order', 'names': 'the names 0, 1, 2'}


def logic_clauses(mode, skip=None):
    """The list of Section 3.9. skip: a group of clauses that is left out (only for the controls)."""
    out = []; put = lambda group, clause: out.append(clause) if group != skip else None
    for S in combinations(range(5), 3):
        for s in reversed(S):
            p, r = [z for z in S if z != s]; put('two', [beats(p, r, s, False), beats(r, p, s, False)])
    for p in range(5):
        for S in combinations(sorted(ALL - {p}), 3):
            for e in combinations(S, 2): put('mono', [big(p, e, False), big(p, S)])
    for Q in combinations(range(5), 4): put('four', [singles(Q)] + [merged(k, l, Q) for k, l in combinations(Q, 2)])
    top = 0 if mode == 'A' else 3
    for e in combinations(sorted(ALL - {top}), 2):
        put('longsum', [big(top, e, False)])
        if mode == 'B': put('nobeat', [beats(top, *e, False)])
    if mode == 'A': put('beat', [beats(0, 3, 4)])
    else:
        for p in (0, 1, 2):
            pairs = list(combinations(sorted(ALL - {p}), 2)); put('busy', [beats(p, *e) for e in pairs] + [big(p, e) for e in pairs])
        for p, r, s in permutations((0, 1, 2, 4), 3): put('order', [stands_before(p, r, False), stands_before(r, s, False), stands_before(p, s)])
        put('names', [stands_before(0, 1)]); put('names', [stands_before(1, 2)])
    return out


# ---------- the refutation in the file -------------------------------------------------------------------------------
def literal(z):
    """reads a literal of the file: a sign, then b0:12, x0:12, y0:123, m12:0123, s0123 or o0:1"""
    need(isinstance(z, str) and len(z) > 2 and z[0] in '+-', 'literal'); val, k = z[0] == '+', z[1:]
    if k[0] == 's': Q = digits(k[1:]); distinct(Q); return singles(Q, val)
    h, _, rest = k[1:].partition(':'); h, rest = digits(h), digits(rest); distinct(rest); size = (k[0], len(h), len(rest))
    if size == ('b', 1, 2): return beats(h[0], *rest, val)
    if size in (('x', 1, 2), ('y', 1, 3)): return big(h[0], rest, val)
    if size == ('m', 2, 4): return merged(*h, rest, val)
    if size == ('o', 1, 1): return stands_before(h[0], rest[0], val)
    raise Reject('literal ' + z)


def contradiction(clause, used):
    """Assume that all literals of the clause are false and read the clauses 'used' again and again, in any order. A clause with
    one literal left forces it. True if some clause has no literal left; then the clause follows from the clauses 'used'."""
    true = {neg(z) for z in clause}
    if any(neg(z) in true for z in true): return True                               # the clause contains a switch and its negation
    changed = True
    while changed:
        changed = False
        for c in used:
            if any(z in true for z in c): continue
            rest = {z for z in c if neg(z) not in true}
            if not rest: return True
            if len(rest) == 1: true |= rest; changed = True
    return False


def all_clauses(mode, data):
    return logic_clauses(mode) + [c for item in data['items'] for c in item_clauses(mode, item)]


def check(mode, data):
    """follows the refutation in the file; raises Reject if anything is wrong; returns a sentence"""
    known = all_clauses(mode, data); n = len(known); steps = data['refutation']; need(steps, 'no refutation')
    for clause, hints in steps:
        clause = [literal(z) for z in clause]
        need(all(type(h) is int and 0 <= h < len(known) for h in hints), 'number of a clause out of range')
        need(contradiction(clause, [known[h] for h in hints]), 'a step does not follow'); known.append(clause)
    need(known[-1] == [], 'the last clause is not empty')
    return '%d items, %d renamings, %d clauses, %d steps' % (len(data['items']), len(renamings(mode)), n, len(steps))


# ---------- a small solver (conflict-driven clause learning, two watched literals) -------------------------------------
def solve(clauses):
    """returns (None, conflicts) if no assignment satisfies all clauses, otherwise (assignment, conflicts)"""
    var = {}
    for c in clauses:
        for _, k in c: var.setdefault(k, len(var) + 1)
    names = {i: k for k, i in var.items()}; n = len(var); db = []
    for c in clauses:
        s = {(var[k] if v else -var[k]) for v, k in c}
        if not any(-l in s for l in s): db.append(sorted(s))
    val = [0] * (n + 1); level = [0] * (n + 1); reason = [None] * (n + 1); act = [0.0] * (n + 1); phase = [-1] * (n + 1)
    watch = {l: [] for i in range(1, n + 1) for l in (i, -i)}; trail, starts, head, inc, conflicts = [], [], 0, 1.0, 0
    value = lambda l: val[l] if l > 0 else -val[-l]

    def put(l, why):
        v = abs(l); val[v] = 1 if l > 0 else -1; level[v] = len(starts); reason[v] = why; trail.append(l)

    def undo(to):
        m = starts[to]
        for l in trail[m:]: v = abs(l); phase[v] = val[v]; val[v] = 0; reason[v] = None
        del trail[m:]; del starts[to:]

    for c in db:
        if not c: return None, 0
        if len(c) == 1:
            if value(c[0]) < 0: return None, 0
            if value(c[0]) == 0: put(c[0], None)
        else: watch[c[0]].append(c); watch[c[1]].append(c)
    budget, since = 100, 0
    while True:
        conflict = None
        while head < len(trail) and conflict is None:                               # forced literals
            f = -trail[head]; head += 1; ws = watch[f]; keep = []; i = 0
            while i < len(ws):
                c = ws[i]; i += 1
                if c[0] == f: c[0], c[1] = c[1], c[0]
                if value(c[0]) > 0: keep.append(c); continue
                for j in range(2, len(c)):
                    if value(c[j]) >= 0: c[1], c[j] = c[j], c[1]; watch[c[1]].append(c); break
                else:
                    keep.append(c)
                    if value(c[0]) < 0: conflict = c; keep.extend(ws[i:]); break
                    put(c[0], c)
            watch[f] = keep
        if conflict is not None:
            conflicts += 1; since += 1
            if not starts: return None, conflicts                                   # a contradiction without any free choice
            seen, learnt, open_, p, idx, c = set(), [], 0, None, len(trail) - 1, conflict
            while True:                                                             # resolve back to one literal of this level
                for q in c:
                    v = abs(q)
                    if q == p or v in seen or level[v] == 0: continue
                    seen.add(v); act[v] += inc
                    if level[v] == len(starts): open_ += 1
                    else: learnt.append(q)
                while abs(trail[idx]) not in seen: idx -= 1
                p = trail[idx]; idx -= 1; open_ -= 1
                if open_ == 0: break
                c = reason[abs(p)]
            learnt = [-p] + learnt; inc *= 1.05
            if inc > 1e100: act = [x * 1e-100 for x in act]; inc *= 1e-100
            back = max([level[abs(q)] for q in learnt[1:]], default=0)
            undo(back); head = len(trail)
            if len(learnt) > 1:
                j = max(range(1, len(learnt)), key=lambda j: level[abs(learnt[j])]); learnt[1], learnt[j] = learnt[j], learnt[1]
                watch[learnt[0]].append(learnt); watch[learnt[1]].append(learnt); put(learnt[0], learnt)
            else: put(learnt[0], None)
            if since > budget and starts: since = 0; budget = int(budget * 1.1); undo(0); head = len(trail)          # restart
        else:
            free = [v for v in range(1, n + 1) if val[v] == 0]
            if not free:
                found = {names[v]: val[v] > 0 for v in range(1, n + 1)}
                if not all(any(found[k] == s for s, k in c) for c in clauses): raise RuntimeError('error in the solver')
                return found, conflicts
            v = max(free, key=lambda v: act[v]); starts.append(len(trail)); put(v * phase[v], None)


# ---------- the three modes ------------------------------------------------------------------------------------------
def load(mode):
    with open(os.path.join(HERE, 'certificate_%s.json' % mode), encoding='utf-8') as f: return json.load(f)


def controls(mode, data):
    """result without one part; the text says for which parts a solution must exist"""
    logic = logic_clauses(mode); items = all_clauses(mode, data)[len(logic):]; result = {}
    lists = [('only the logic clauses', logic), ('only the clauses of the items', items)]
    for group, words in GROUPS.items():
        rest = logic_clauses(mode, group)
        if len(rest) < len(logic): lists.append(('without "%s"' % words, rest + items))
    for words, clauses in lists:
        found, k = solve(clauses); result[words] = found is not None
        print('  %s, %-52s %s' % (mode, words, 'solution found' if found else 'still a contradiction (%d conflicts), so this part is not needed' % k), flush=True)
    return result


def main():
    task = sys.argv[1] if len(sys.argv) > 1 else 'check'
    if task not in ('check', 'solve', 'controls') or len(sys.argv) > 2: sys.exit(__doc__)
    for mode in 'AB':
        data = load(mode)
        try:
            if task == 'check': print('second checker, certificate %s: %s: CORRECT' % (mode, check(mode, data)), flush=True)
            if task == 'solve':
                clauses = all_clauses(mode, data); found, k = solve(clauses); need(found is None, 'the clauses have a solution')
                print('solver, certificate %s: %d clauses, refutation of the file not used: CONTRADICTION FOUND after %d conflicts' % (mode, len(clauses), k), flush=True)
            if task == 'controls':
                r = controls(mode, data); need(r['only the logic clauses'] and r['only the clauses of the items'], 'a control failed')
                print('controls, certificate %s: a solution in %d of %d weaker lists' % (mode, sum(r.values()), len(r)), flush=True)
        except Reject as e: sys.exit('certificate %s: REJECTED (%s)' % (mode, e))


if __name__ == '__main__': main()

"""Comparison of the two checkers check_certificates.py and second_checker.py, and a test with damaged certificates.

usage (in this folder, plain Python 3, no other package; no file of the folder is changed):
    python compare_and_damage.py compare        (15 seconds)
    python compare_and_damage.py damage A       (3 minutes)
    python compare_and_damage.py damage B       (15 minutes)
    python compare_and_damage.py                all three, one after the other
    python compare_and_damage.py damage B 40 7  40 damages instead of 80, random seed 7 instead of 1

compare: goes through the names of rows with all possible line numbers, also those that the certificates do not use and those that
are not allowed (for example a line that occurs twice). For every name both programs must give the same inequality with the same
conditions, or both must refuse it. Then the logic clauses and the clauses of all items after all renamings are compared.

damage: changes a certificate at one random place and gives it to both checkers. There are 16 kinds of changes (list KINDS), used
in turn. If a change leaves the file as it was, the program draws again, so every counted change is a real one. A change can be
harmless: 'merge 40 12' means the same as 'merge 04 12'. Such a certificate is still correct and must be accepted. The program
says for every accepted change whether the inequalities and the refutation stayed the same.

This is a test of the two programs, not a part of the proof. It cannot find an error that both programs have in common; which
conventions second_checker.py took from check_certificates.py is said at its beginning.
"""
import sys, os, json, copy, random, tempfile, io, contextlib
from itertools import permutations, product
from fractions import Fraction
sys.dont_write_bytecode = True
import check_certificates as K
import second_checker as O

DEFAULT = {'A': 160, 'B': 80}


# ---------- compare ----------------------------------------------------------------------------------------------------
def unknown(k):
    """the unknowns of check_certificates.py (strings) in the form used by second_checker.py"""
    if k in ('1', 'eps'): return ('one',) if k == '1' else ('eps',)
    d = [int(c) for c in k[1:]]
    if k[0] == 't' and len(d) == 1: return ('t', d[0])
    if k[0] == 'Y' and len(d) == 2: return ('Y', d[0], d[1])
    if len(set(d)) == len(d) and (k[0] == 'H' and len(d) == 2 or k[0] == 'E' and len(d) >= 3): return (k[0], frozenset(d))
    raise RuntimeError('unknown ' + k)


def first(mode, text):
    try: e, c = K.row(mode, text)
    except (AssertionError, ValueError): return None
    return {unknown(k): Fraction(v) for k, v in e.items()}, {O.literal(z) for z in c}


def second(mode, text):
    try: e, c = O.inequality(mode, text)
    except O.Reject: return None
    return dict(e), set(c)


def all_names():
    R = range(5); n = lambda t: ''.join(map(str, t))
    for w in ('H<t', 'Y<t', 'H>YY', 'H<YY', 'long1', 'long2', 'long3'):
        for p in product(R, repeat=2): yield '%s %s' % (w, n(p))
    for k in range(1, 6):
        for S in permutations(R, k):
            yield 'L<1 ' + n(S)
            if k == 4: yield 'single ' + n(S)
            for r in R:
                for w in ('Lup', 'Eup'): yield '%s %s %d' % (w, n(S), r)
                if k in (2, 3):
                    for w in ('sum>1', 'sum<1'): yield '%s %d %s' % (w, r, n(S))
                if k == 2: yield 'S1 %d %s' % (r, n(S))
                if k == 3:
                    for b in product('01', repeat=3): yield 'triple %d %s %s' % (r, n(S), n(b))
    for a in product(R, repeat=2):
        for b in product(R, repeat=2):
            yield 'merge %s %s' % (n(a), n(b)); yield 'path %s %s' % (n(a), n(b))
            for c in product('01', repeat=2): yield 'C2 %s %s %s' % (n(a), n(b), n(c)); yield 'glue %s %s %s' % (n(a), n(b), n(c))
        for S in product(R, repeat=3): yield 'XH %s %s' % (n(a), n(S))

    def partitions(S):
        if not S: yield []; return
        for p in partitions(S[1:]):
            yield [[S[0]]] + p
            for k in range(len(p)): yield p[:k] + [[S[0]] + p[k]] + p[k + 1:]
    for p in partitions([0, 1, 2, 3, 4]): yield 'part ' + ' '.join(n(c) for c in p)
    yield 'cells1'; yield 'cells2'


def compare():
    same = refused = different = 0
    for mode in 'AB':
        for text in all_names():
            a, b = first(mode, text), second(mode, text)
            if a is None and b is None: refused += 1
            elif a == b: same += 1
            else: different += 1; print('DIFFERENT', mode, text, a, b)
    print('names of rows (A and B): same inequality and conditions %d, refused by both %d, different %d' % (same, refused, different), flush=True)
    good = different == 0
    for mode in 'AB':
        logic = [frozenset(O.literal(z) for z in c) for c in K.logic(mode)]; same_logic = logic == [frozenset(c) for c in O.logic_clauses(mode)]
        items = O.load(mode)['items']; G = O.renamings(mode); count = 0; same_items = True
        for item in items:
            for g, clause in zip(G, O.item_clauses(mode, item)):
                count += 1; other = K.check_item(mode, [[c, K.rename(r, g)] for c, r in item]); same_items &= frozenset(map(O.literal, other)) == frozenset(clause)
        print('certificate %s: %d logic clauses equal and in the same order: %s; %d clauses of items equal: %s' % (mode, len(logic), same_logic, count, same_items), flush=True)
        good &= same_logic and same_items
    print('compare:', 'NO DIFFERENCE' if good else 'DIFFERENCE FOUND', flush=True); return good


# ---------- damage -----------------------------------------------------------------------------------------------------
KINDS = ['multiplier times 2', 'multiplier divided by 3', 'multiplier negative', 'row left out', 'line number changed', '0/1 digit changed', 'name of a row changed',
         'row replaced by another row of the item', 'literal left out', 'literal negated', 'step left out', 'hint left out', 'hint changed', 'item left out',
         'last clause not empty', 'two lines exchanged in one row']
SWAP = {'H>YY': 'H<YY', 'long1': 'long2', 'long2': 'long1', 'Lup': 'Eup', 'Eup': 'Lup', 'sum>1': 'sum<1', 'sum<1': 'sum>1', 'merge': 'path', 'path': 'merge',
        'S1': 'sum<1', 'L<1': 'single', 'single': 'L<1', 'cells1': 'cells2', 'cells2': 'cells1', 'glue': 'C2', 'C2': 'glue'}


def damage(data, kind, rng):
    """returns (changed copy, description), or None if this kind does not fit the random place"""
    d = copy.deepcopy(data); items, steps = d['items'], d['refutation']
    if kind == '0/1 digit changed': item, i = rng.choice([(x, j) for x in items for j, y in enumerate(x) if y[1].split()[0] in K.PATTERN])
    else: item = rng.choice(items); i = rng.randrange(len(item))
    c, r = item[i]; w = r.split(); k = rng.randrange(len(steps)); clause, hints = steps[k]
    if kind.startswith('multiplier'):
        item[i][0] = str(Fraction(c) * {'multiplier times 2': Fraction(2), 'multiplier divided by 3': Fraction(1, 3), 'multiplier negative': Fraction(-1)}[kind]); return d, r
    if kind == 'row left out': del item[i]; return d, r
    if kind in ('line number changed', '0/1 digit changed'):
        if len(w) < 2: return None
        j = len(w) - 1 if kind == '0/1 digit changed' else rng.randrange(1, len(w)); z = list(w[j]); q = rng.randrange(len(z))
        z[q] = {'0': '1', '1': '0'}[z[q]] if kind == '0/1 digit changed' else rng.choice('01234'); w[j] = ''.join(z); item[i][1] = ' '.join(w)
    elif kind == 'name of a row changed':
        if w[0] not in SWAP: return None
        item[i][1] = ' '.join([SWAP[w[0]]] + w[1:])
    elif kind == 'row replaced by another row of the item': item[i][1] = rng.choice(item)[1]
    elif kind == 'two lines exchanged in one row': g = list(range(5)); a, b = rng.sample(range(5), 2); g[a], g[b] = b, a; item[i][1] = K.rename(r, g)
    elif kind == 'item left out': q = rng.randrange(len(items)); del items[q]; return d, 'item %d' % q
    elif kind == 'last clause not empty': steps[-1][0] = [rng.choice(['+b0:12', '-s0123', '+x1:02'])]; return d, steps[-1][0][0]
    elif kind == 'step left out': del steps[k]; return d, 'step %d' % k
    elif kind.startswith('literal'):
        if not clause: return None
        q = rng.randrange(len(clause)); z = clause[q]
        if kind == 'literal left out': del clause[q]
        else: clause[q] = K.flip(z)
        return d, 'step %d, %s' % (k, z)
    elif kind.startswith('hint'):
        q = rng.randrange(len(hints)); z = hints[q]
        if kind == 'hint left out': del hints[q]
        else: hints[q] = max(0, z + rng.choice([-1, 1, 7]))
        return d, 'step %d, hint %d' % (k, z)
    return d, '%s -> %s' % (r, item[i][1])


def meaning(mode, data):
    """the inequalities with their conditions and multipliers, and the refutation; None if some row is not allowed"""
    rows = [[(Fraction(c), second(mode, r)) for c, r in item] for item in data['items']]
    return None if any(x is None for item in rows for _, x in item) else (rows, data['refutation'])


def answer_first(mode, data):
    handle, name = tempfile.mkstemp(suffix='.json'); os.close(handle)
    try:
        with open(name, 'w', encoding='utf-8') as f: json.dump(data, f)
        with contextlib.redirect_stdout(io.StringIO()): K.check(mode, name)
        return True
    except (AssertionError, ValueError, KeyError, IndexError): return False
    finally: os.remove(name)


def answer_second(mode, data):
    try: O.check(mode, data); return True
    except (O.Reject, ValueError): return False


def damages(mode, number, seed):
    rng = random.Random(seed); data = O.load(mode); table = {k: [0, 0, 0] for k in KINDS}; done = agree_yes = agree_no = other = harmless = 0
    if not (answer_first(mode, data) and answer_second(mode, data)): print('certificate %s itself is not accepted' % mode); return False
    original = meaning(mode, data)
    while done < number:
        kind = KINDS[done % len(KINDS)]; result = damage(data, kind, rng)
        if result is None or result[0] == data: continue                              # nothing was changed: draw again
        d, words = result; same = meaning(mode, d) == original; a, b = answer_first(mode, d), answer_second(mode, d); done += 1
        table[kind][0] += 1; table[kind][1] += not a; table[kind][2] += not b
        if a != b: other += 1; print('THE CHECKERS DISAGREE', kind, '|', words, '| first', a, '| second', b, flush=True)
        elif a: agree_yes += 1; harmless += same; print('accepted by both:', kind, '|', words, '|', 'same meaning' if same else 'OTHER MEANING', flush=True)
        else: agree_no += 1
    for kind, (n, a, b) in table.items(): print('  %-40s tried %3d, refused by the first checker %3d, by the second %3d' % (kind, n, a, b))
    print('damage, certificate %s, seed %d: %d real changes, refused by both %d, accepted by both %d (same meaning: %d), disagreements %d'
          % (mode, seed, number, agree_no, agree_yes, harmless, other), flush=True)
    return other == 0 and harmless == agree_yes


def main():
    if not __debug__: sys.exit('run this program without the option -O: check_certificates.py uses assert')
    a = sys.argv[1:]
    if not a: good = [compare()] + [damages(m, DEFAULT[m], 1) for m in 'AB']
    elif a == ['compare']: good = [compare()]
    elif a[0] == 'damage' and len(a) in (2, 3, 4) and a[1] in DEFAULT: good = [damages(a[1], int(a[2]) if len(a) > 2 else DEFAULT[a[1]], int(a[3]) if len(a) > 3 else 1)]
    else: sys.exit(__doc__)
    print('result:', 'AS EXPECTED' if all(good) else 'PROBLEM, SEE ABOVE'); sys.exit(0 if all(good) else 1)


if __name__ == '__main__': main()

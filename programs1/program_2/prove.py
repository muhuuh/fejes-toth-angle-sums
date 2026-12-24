"""Second box program for G <= 0.  usage (file = one of ../data/X4.json, X8.json, Y8.json, Y52.json):
  python prove.py file local [processes]                isosceles triples, frame, tube, crossing region (about 1 to 3 minutes)
  python prove.py file main [processes] [record.csv]    main chart, all 28,672 root boxes, one line per root box; can be stopped and resumed (long)
  python prove.py file sample k [processes] [record]    main chart, every k-th root box; compares with a record if one is given
  python prove.py file verify record.csv[.gz]           checks that a record is complete and that no box is open
Regions (b = 1-B): frame 1-A <= 1/32;  tube 1/16 <= A <= 31/32, b <= A/32 (A <= 7/8), b <= A/128 (A >= 7/8);  crossing A <= 1/16, b <= 1/16;  main chart: the rest.
Record columns: index of the root box, boxes used, open boxes, boxes without a point of the domain, boxes in a region treated elsewhere, largest proved bound of R."""
import sys, os, time, json, math, csv, gzip, hashlib, ctypes as ct, numpy as np
from fractions import Fraction as Fr
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); DP = ct.POINTER(ct.c_double); BETA, A0 = 1 / 32, 1 / 32; NOLIMIT = 10**9

def enclose(x):
    d = float(x); lo = d if Fr(d) <= x else math.nextafter(d, -math.inf); hi = d if Fr(d) >= x else math.nextafter(d, math.inf)
    assert Fr(lo) <= x <= Fr(hi); return [lo, hi]
def constants(f):
    j = json.load(open(f)); assert [Fr(x) for x in j['nodes']] == [0, Fr(1, 8), Fr(1, 4), Fr(1, 2)]
    v = [j['eta'], j['m']] + [x for k in ('N2', 'N3', 'NM') for r in j[k] for x in r] + j['t2'] + j['t3'] + j['tM']
    return np.array([z for x in v for z in enclose(Fr(x))])
def p(a): return a.ctypes.data_as(DP)
def library():
    L = ct.CDLL(os.path.join(HERE, 'boxes.dll')); L.setX.argtypes = [DP]; L.setpar.argtypes = [ct.c_double] * 3 + [ct.c_int] * 2
    L.isobound.argtypes = [ct.c_int, ct.c_double]; L.isobound.restype = ct.c_double; L.dfs.argtypes = [ct.c_int] * 3 + [DP, ct.c_longlong, DP, DP]; return L
def init(c): global LB; LB = library(); LB.setX(p(c)); LB.setpar(BETA, A0, 1e-7, 8, 8)
def job(a):
    kind, sg, tau, root, maxn = a; o = np.zeros(5); left = np.zeros(30); r = np.array(root, float); LB.dfs(kind, sg, tau, p(r), maxn, p(o), p(left)); return o
def numbered(a): return a[0], job(a[1])
def grid(lo, hi, n):
    E = [[lo[d] + (hi[d] - lo[d]) * i / n[d] for i in range(n[d])] + [hi[d]] for d in range(3)]
    return [(E[0][i], E[1][j], E[2][k], E[0][i + 1], E[1][j + 1], E[2][k + 1]) for i in range(n[0]) for j in range(n[1]) for k in range(n[2])]
def main_roots(): return grid((0, 0, 0), (1, 1, 1.75), (32, 32, 28))
def local_parts():
    P = []
    for sg, tau in ((1, 1), (1, -1), (-1, -1)): P.append((f'frame type {sg} branch {tau}', 4, sg, tau, grid((0, 0, 0), (1, 1, 1), (1, 16, 16 if sg == tau else 64))))
    E = [.0625, .125, .25, .5, .75, .875, 1 - A0]
    for sg, tau in ((1, 1), (1, -1), (-1, -1)):
        r = []; [r.extend(grid((E[i], 0, 0), (E[i + 1], BETA if E[i + 1] <= .875 else BETA / 4, 1), (4, 2, 8))) for i in range(6)]
        P.append((f'tube type {sg} branch {tau}', 3, sg, tau, r))
    P.append(('crossing 1 (A,(1-B)/A,q)', 1, 0, 0, grid((0, 0, 0), (1 / 16, 1, 1.75), (4, 8, 28)))); P.append(('crossing 2 (A/(1-B),1-B,q)', 2, 0, 0, grid((0, 0, 0), (1, 1 / 16, 1.75), (8, 4, 28)))); return P

def run_local(f, procs):
    c = constants(f); ok = True; t0 = time.time(); L = library(); L.setX(p(c)); b = L.isobound(256, 1 / 16); ok &= b < 0; print('isosceles C=B: G/(A b) <= %.6f' % b, flush=True)
    with Pool(procs, init, (c,)) as pool:
        for nm, kind, sg, tau, roots in local_parts():
            S = np.array(pool.map(job, [(kind, sg, tau, r, 3 * 10**7) for r in roots], chunksize=max(1, len(roots) // (procs * 40)))); op = int(S[:, 1].sum()); ok &= op == 0
            print('%-28s boxes %8d open %d  worst bound %.3g  %.0fs' % (nm, S[:, 0].sum(), op, S[:, 4].max(), time.time() - t0), flush=True)
    print('ALL LOCAL PARTS CLOSED' if ok else 'OPEN BOXES LEFT')

def read_record(fn):
    with (gzip.open(fn, 'rt') if fn.endswith('.gz') else open(fn)) as g: return [(int(r[0]), int(r[1]), int(r[2]), int(r[3]), int(r[4]), float(r[5])) for r in csv.reader(g) if r and r[0].isdigit()]
def verify(fn):
    R = read_record(fn); N = len(main_roots()); once = sorted(r[0] for r in R) == list(range(N)); op = sum(r[2] for r in R); w = max(r[5] for r in R)
    print(os.path.basename(fn), 'root boxes', len(R), 'of', N, 'every index exactly once' if once else 'INCOMPLETE', 'boxes', sum(r[1] for r in R), 'open', op, 'largest bound %.5g' % w); print('MAIN CHART CLOSED' if once and op == 0 and w < -1e-9 else 'NOT CLOSED')

def run_main(f, procs, fn):
    R = main_roots(); done = {r[0] for r in read_record(fn)} if os.path.exists(fn) else set(); todo = [i for i in range(len(R)) if i not in done]; print('to do', len(todo), 'done', len(done), flush=True)
    todo.sort(key=lambda i: i not in (26867, 27763, 27764, 28659, 28660))      # the five heaviest root boxes first
    with Pool(procs, init, (constants(f),)) as pool, open(fn, 'a', newline='') as g:
        for i, o in pool.imap_unordered(numbered, [(i, (0, 0, 0, R[i], NOLIMIT)) for i in todo], chunksize=1): g.write('%d,%d,%d,%d,%d,%r\n' % (i, o[0], o[1], o[2], o[3], float(o[4]))); g.flush()
    verify(fn)
def run_sample(f, k, procs, fn):
    R = main_roots(); idx = list(range(0, len(R), k)); rec = {r[0]: r for r in read_record(fn)} if fn else None; t0 = time.time(); n = op = dif = 0; w = -9e9
    with Pool(procs, init, (constants(f),)) as pool:
        for i, o in pool.imap_unordered(numbered, [(i, (0, 0, 0, R[i], NOLIMIT)) for i in idx], chunksize=4):
            n += int(o[0]); op += int(o[1]); w = max(w, o[4])
            if rec: dif += rec[i][1:] != (int(o[0]), int(o[1]), int(o[2]), int(o[3]), float(o[4]))
    print('sample: root boxes', len(idx), 'boxes', n, 'open', op, 'largest bound %.5g' % w, 'lines that differ from the record: %d' % dif if rec else '', '%.0fs' % (time.time() - t0))

if __name__ == '__main__':
    f, what = sys.argv[1], sys.argv[2]; a = sys.argv[3:]; sha = lambda x: hashlib.sha256(open(x, 'rb').read()).hexdigest()[:16]
    print(time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime()), what, 'input', os.path.basename(f), sha(f), {x: sha(os.path.join(HERE, x)) for x in ('intervals_and_jets.h', 'boxes.cpp', 'prove.py')}, flush=True)
    if what == 'local': run_local(f, int(a[0]) if a else 4)
    elif what == 'main': run_main(f, int(a[0]) if a else 4, a[1] if len(a) > 1 else 'record.csv')
    elif what == 'sample': run_sample(f, int(a[0]), int(a[1]) if len(a) > 1 else 4, a[2] if len(a) > 2 else None)
    elif what == 'verify': verify(a[0])

"""Degree-seven denominators that are semi-invariant under the diagonal symmetry group of F: for each character
class of a system saved by e2_char.py, restrict the quadrics to that class (all other variables zero) and decide
with msolve whether the projective zero locus is empty.
usage: python3 pure_char.py system.npz [threads=N] [lin=2|44] [timeout=SECONDS]"""
import sys, re, subprocess, time
import numpy as np
from flint import nmod_mat
d = np.load(sys.argv[1]); Q = d['Q'].astype(np.int64); P = int(d['P']); names = [str(x) for x in d['names']]
pairs = [tuple(x) for x in d['pairs']]; cls = [int(x) for x in d['cls']]; n = len(names)
opt = dict(a.split('=') for a in sys.argv[2:]); tag = sys.argv[1].replace('.npz', '')
res = []
for c in sorted(set(cls), key=lambda c: cls.count(c)):
    T = [i for i in range(n) if cls[i] == c]; Ts = set(T)
    cols = [k for k, (a, b) in enumerate(pairs) if a in Ts and b in Ts]
    rr, rk = nmod_mat(Q.shape[0], len(cols), [int(x) for x in Q[:, cols].flatten()], P).rref()
    nj = sum(1 for i in T if names[i].startswith('a'))
    if rk < len(T):
        print(f'class {c}: {len(T)} variables ({nj} non-Jacobian), only {rk} quadrics: NOT empty (positive dimension)', flush=True); res.append(False); continue
    body = ',\n'.join('+'.join((f'{int(rr[r, j])}*{names[pairs[k][0]]}^2' if pairs[k][0] == pairs[k][1] else f'{int(rr[r, j])}*{names[pairs[k][0]]}*{names[pairs[k][1]]}')
                                for j, k in enumerate(cols) if int(rr[r, j])) for r in range(rk))
    fin, fout = f'{tag}_class{c}.ms', f'{tag}_class{c}.out'
    open(fin, 'w').write(','.join(names[i] for i in T) + f'\n{P}\n' + body + '\n')
    t0 = time.time()
    try: subprocess.run(['msolve', '-f', fin, '-o', fout, '-g', '1', '-t', opt.get('threads', '2'), '-l', opt.get('lin', '2')], check=True, timeout=int(opt.get('timeout', 900)))
    except Exception as e:
        print(f'class {c}: {len(T)} variables ({nj} non-Jacobian), {rk} quadrics: msolve did not finish ({type(e).__name__})', flush=True); res.append(None); continue
    s = open(fout).read()
    lead = {v for v, e in re.findall(r'^\[?([A-Za-z]\w*)\^(\d+),?\]?:?$', s, re.M)}
    ok = lead >= {names[i] for i in T}; res.append(ok)
    print(f'class {c}: {len(T)} variables ({nj} non-Jacobian), {rk} independent quadrics: {"EMPTY" if ok else "NOT shown empty"} ({time.time() - t0:.0f}s)', flush=True)
print(f'summary: {res.count(True)} classes empty, {res.count(False)} not empty, {res.count(None)} undecided, of {len(res)}')

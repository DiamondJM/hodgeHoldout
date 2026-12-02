"""Degree-seven denominators lying in a single character of the diagonal symmetry group of F:
for each character class of the variables of an e2_full.py system, restrict the quadrics to that class (all other
variables zero) and decide with msolve whether the projective zero locus is empty.
Options: pre=REGEX (a block to eliminate first inside each class, by its pure quadrics; may be repeated),
lin=2|44 (msolve linear algebra: exact, or probabilistic and lighter), threads=N.
usage: python3 pure_classes.py <instance.rec> <system.npz> [pre=REGEX ...] [lin=44] [threads=N]"""
import sys, re, itertools, subprocess, os, time
import numpy as np, sympy as sp
from flint import nmod_mat
rec = open(sys.argv[1]).read()
opt = dict(a.split('=', 1) for a in sys.argv[3:] if '=' in a and not a.startswith('pre='))
pre = [a[4:] for a in sys.argv[3:] if a.startswith('pre=')]
thr = opt.get('threads', '2'); lin = opt.get('lin', '2')
_argv = sys.argv; sys.argv = sys.argv[:1] + [sys.argv[2]]
_src = open(__file__.replace('pure_classes.py', 'cascade.py')).read(); exec(_src[:_src.index('for step in sys.argv[2:]:')])
sys.argv = _argv
def field(name):
    m = re.search(rf'^{name}:(.*?)(?=^\w+:)', rec, re.S | re.M); return ' '.join(m.group(1).split())
names6 = ('X0', 'X1', 'X2', 'Y0', 'Y1', 'Y2'); syms = sp.symbols(names6)
mon = [e for e, c in sp.Poly(sp.sympify(field('F'), locals=dict(zip(names6, syms))), *syms).terms()]
grp = [a for a in itertools.product(range(6), repeat=6) if len({sum(x*y for x, y in zip(a, e)) % 6 for e in mon}) == 1]
gens = sorted({tuple((x - a[0]) % 6 for x in a) for a in grp})
key = lambda e: tuple(sum(x*y for x, y in zip(a, e)) % 6 for a in gens)
cls = {}
for i, nm in enumerate(names):
    m = re.match(r'w(\d)_(\d{6})$', nm)
    if not m: continue
    c = int(m.group(1)); e = [int(x) for x in m.group(2)]; e[c] -= 1
    cls.setdefault(key(e), []).append(i)
iid = field('id'); print(iid, ': projective diagonal group of order', len(gens), flush=True)
for n_, (k, v) in enumerate(sorted(cls.items(), key=lambda kv: len(kv[1]))):
    T = set(v); alive = set(T); note = ''
    for rx in pre:
        Bk = {i for i in T if re.search(rx, names[i])}
        if not Bk or Bk == T: continue
        ins, R = pure(Bk)
        if R.shape[0] >= len(Bk) and singular_dim(Bk, ins, R)[0] == 0:
            T -= Bk; alive = set(T); note += f' [block /{rx}/ of {len(Bk)} variables eliminated first by {R.shape[0]} pure quadrics]'
    ins, R = pure(T); rk = R.shape[0]
    body = ',\n'.join('+'.join((f'{x}*{names[pairs[c][0]]}^2' if pairs[c][0] == pairs[c][1] else f'{x}*{names[pairs[c][0]]}*{names[pairs[c][1]]}')
                                for c, x in zip(ins, row) if x) for row in R)
    fin, fout = f'{iid}_class{n_}_{P}.ms', f'{iid}_class{n_}_{P}.out'
    open(fin, 'w').write(','.join(names[i] for i in sorted(T)) + f'\n{P}\n' + body + '\n')
    t0 = time.time()
    try: subprocess.run(['msolve', '-f', fin, '-o', fout, '-g', '1', '-t', thr, '-l', lin], check=True, timeout=int(opt.get('timeout', 2400)))
    except Exception as e: print(f'  class {n_}: {len(T)} variables, {rk} quadrics: msolve failed ({type(e).__name__}){note}', flush=True); continue
    s = open(fout).read()
    lead = re.findall(r'^\[?([A-Za-z]\w*)\^(\d+),?\]?:?$', s, re.M)
    ok = {v_ for v_, e in lead} >= {names[i] for i in T}
    nel = re.search(r'length of basis:\s+(\d+)', s)
    print(f'  class {n_} (e.g. {names[v[0]]}): {len(T)} variables, {rk} independent quadrics, basis of {nel.group(1) if nel else "?"} elements, '
          f'{"EMPTY projective locus" if ok else "NOT shown empty"} ({time.time() - t0:.0f}s, msolve -l {lin}){note}', flush=True)

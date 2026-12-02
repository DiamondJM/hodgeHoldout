"""Diagonal symmetries of F (weights mod 6 with all monomials of equal weight) and the induced classes of the
variables of an e2_full.py system.  usage: python3 symm.py <instance.rec> <system.npz>"""
import sys, re, itertools
import numpy as np, sympy as sp
from flint import nmod_mat
rec = open(sys.argv[1]).read()
def field(name):
    m = re.search(rf'^{name}:(.*?)(?=^\w+:)', rec, re.S | re.M); return ' '.join(m.group(1).split())
names6 = ('X0', 'X1', 'X2', 'Y0', 'Y1', 'Y2'); syms = sp.symbols(names6)
mon = [e for e, c in sp.Poly(sp.sympify(field('F'), locals=dict(zip(names6, syms))), *syms).terms()]
grp = [a for a in itertools.product(range(6), repeat=6) if len({sum(x*y for x, y in zip(a, e)) % 6 for e in mon}) == 1]
proj = {tuple((x - a[0]) % 6 for x in a) for a in grp}            # modulo scalars
print('diagonal symmetry group: order', len(grp), 'with scalars,', len(proj), 'projectively')
gens = sorted(proj)
key = lambda e: tuple(sum(x*y for x, y in zip(a, e)) % 6 for a in gens)
d = np.load(sys.argv[2]); names = [str(x) for x in d['names']]; Q = d['Q'].astype(np.int64); P = int(d['P']); pairs = [tuple(x) for x in d['pairs']]
cls = {}
for i, nm in enumerate(names):
    m = re.match(r'w(\d)_(\d{6})$', nm)
    if not m: cls.setdefault('nonJ', []).append(i); continue
    c = int(m.group(1)); e = [int(x) for x in m.group(2)]; e[c] -= 1        # character of x^m F_c = F * x^m / x_c
    cls.setdefault(key(e), []).append(i)
print('classes of variables:', sorted(len(v) for v in cls.values()))
for k, v in sorted(cls.items(), key=lambda kv: len(kv[1])):
    T = set(v); cols = [c for c, (a, b) in enumerate(pairs) if a in T and b in T]
    rk = nmod_mat(Q.shape[0], len(cols), [int(x) for x in Q[:, cols].flatten()], P).rank()
    print(f'  class of {len(v):3d} variables: {rk:4d} independent quadrics on it alone;  e.g. {names[v[0]]}')

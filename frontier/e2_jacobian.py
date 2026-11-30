"""Second-order (E2) quadrics on Jacobian denominators D = w(F), for a q = 1 instance of the sextics challenge.

For D = sum_i w_i F_i (w a vector field with quadratic coefficients) the lift of A*D is N = A*w and
    D div N - N(D) = -A * Hess_F(w, w)   mod J(F),
so a necessary condition for a degree-seven certificate with this denominator is  A * Hess_F(w, w) in J(F)_14.
This script builds those quadrics on a chosen family of w and writes an msolve input file.

usage: python3 e2_jacobian.py <instance.rec> <family> [prime]
  family 'pureX' : w_i in C[X]_2 for i in X, w_i = 0 for i in Y   (18 parameters)
  family 'odd'   : all D = w(F) that are odd under Y -> -Y, modulo the Euler gauge (60 parameters)
"""
import sys, re, itertools
import sympy as sp
from flint import nmod_mpoly_ctx, nmod_mat, Ordering
rec = open(sys.argv[1]).read(); family = sys.argv[2]
P = int(sys.argv[3]) if len(sys.argv) > 3 else 1009
def field(name):
    m = re.search(rf'^{name}:(.*?)(?=^\w+:)', rec, re.S | re.M)
    return ' '.join(m.group(1).split())
names = ('X0', 'X1', 'X2', 'Y0', 'Y1', 'Y2'); syms = sp.symbols(names)
ctx = nmod_mpoly_ctx.get(names, modulus=P, ordering=Ordering.degrevlex)
def conv(s):
    poly = sp.Poly(sp.sympify(s, locals=dict(zip(names, syms))), *syms)
    return ctx.from_dict({tuple(e): int(c.p) * pow(int(c.q), -1, P) % P for e, c in poly.terms()})
F = conv(field('F')); A = conv(field('A')); assert int(field('q')) == 1
Fi = [F.derivative(i) for i in range(6)]
Fik = [[Fi[i].derivative(k) for k in range(6)] for i in range(6)]
par = lambda e: (e[3] + e[4] + e[5]) % 2
def monos(d, nv=6):
    out = []
    for e in itertools.product(range(d + 1), repeat=nv - 1):
        if sum(e) <= d: out.append(e + (d - sum(e),))
    return out
mono = lambda e: ctx.from_dict({tuple(e): 1})
pA = par(list(A.to_dict())[0])
S14 = [m for m in monos(14) if par(m) == pA]; i14 = {m: k for k, m in enumerate(S14)}
print(f'p = {P}; S_14 part of parity {pA}: {len(S14)} monomials')
# products A * x^a * x^b * F_ik for the family
X2 = [m + (0, 0, 0) for m in monos(2, 3)]; Y2 = [(0, 0, 0) + m for m in monos(2, 3)]
XY = [tuple(1 if j in (a, 3 + b) else 0 for j in range(6)) for a in range(3) for b in range(3)]
if family == 'pureX':
    params = [(i, m) for i in range(3) for m in X2]
elif family == 'odd':
    # D = w(F) odd under Y -> -Y: w_X of bidegree (1,1), w_Y of bidegree (2,0) or (0,2).  The Euler gauge
    # D -> D + 6 Y_k F (w -> w + Y_k * Euler) is fixed by dropping the coefficient of Y_k^2 in w_{Y_k}.
    params = [(i, m) for i in range(3) for m in XY] + \
             [(i, m) for i in range(3, 6) for m in X2 + Y2 if m != tuple(2 if j == i else 0 for j in range(6))]
else: raise SystemExit('unknown family')
npar = len(params)
pairs = [(a, b) for a in range(npar) for b in range(a, npar)]
vecs = []
for a, b in pairs:
    (i, m1), (k, m2) = params[a], params[b]
    pol = A*mono(m1)*mono(m2)*Fik[i][k]*(1 if a == b else 2)
    vecs.append({i14[tuple(e)]: int(c) for e, c in pol.to_dict().items()})
# reduce modulo J_14: Gaussian elimination of the generators m*F_i (sparse rows -> dense matrix)
gen = [(m, i) for i in range(6) for m in monos(9) if (par(m) + (1 if i >= 3 else 0)) % 2 == pA]
print('generators of J_14 (this parity):', len(gen))
G = nmod_mat(len(gen), len(S14), [0]*(len(gen)*len(S14)), P)
for r, (m, i) in enumerate(gen):
    for e, c in (mono(m)*Fi[i]).to_dict().items(): G[r, i14[tuple(e)]] = int(c)
L, nl = G.nullspace()
print('dim R_14 (this parity):', nl)
# quadric r = sum over pairs of <lambda_r, vec>
import numpy as np
Ln = np.array([[int(L[j, r]) for r in range(nl)] for j in range(len(S14))], dtype=np.int64)
cols = []
for v in vecs:
    idx = np.fromiter(v.keys(), dtype=np.int64); val = np.fromiter(v.values(), dtype=np.int64)
    cols.append((val[:, None] * Ln[idx, :] % P).sum(0) % P)
Qn = np.array(cols).T
Q = nmod_mat(nl, len(pairs), [int(x) for x in Qn.flatten()], P)
R, rk = Q.rref()
print('parameters:', npar, ' independent quadrics:', rk)
vn = [f'w{i}_{"".join(map(str, m))}' for i, m in params]
polys = []
for r in range(rk):
    t = []
    for c, (a, b) in enumerate(pairs):
        x = int(R[r, c])
        if x: t.append(f'{x}*{vn[a]}^2' if a == b else f'{x}*{vn[a]}*{vn[b]}')
    polys.append('+'.join(t))
out = f'{family}_{P}.ms'
open(out, 'w').write(','.join(vn) + '\n' + str(P) + '\n' + ',\n'.join(polys) + '\n')
print('wrote', out)

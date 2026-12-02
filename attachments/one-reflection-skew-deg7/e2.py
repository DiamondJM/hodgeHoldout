"""one-reflection-skew, degree-seven denominators: the second-order (E2) quadrics on one character.

F = f(x) + t^6, x = (X0,X1,X2,Y0,Y1), t = Y2, A = X0^3 Y0^3, q = 1.  After the reductions on the thread (fqlx,
benediamond) a degree-seven denominator has a representative D = h + t*sum a_i x_i f_i with h in (J_f : A)_7,
h not in f*S_1, and a necessary condition is

    Q(h) := h div(u) - u(h) = 0  in  R_f,14 = S_14 / J_f,       where A h = u(f).

Q is independent of the lift u and of h -> h + f L.  Characters: (tau, s1) = (Y-degree mod 2, deg in (X1,Y1) mod 2).
This script builds Q on the character (0,0) ("1110" on the thread): E1 has dimension 28 = 2 (f S_1) + 19
(Jacobian part W_J) + 7, and Q gives 44 quadrics in 26 variables.  Output: msolve input files.

usage: python3 e2.py [prime]      (default 32003, the prime used on the thread)
"""
import sys, itertools
from flint import nmod_mpoly_ctx, nmod_mat, Ordering
P = int(sys.argv[1]) if len(sys.argv) > 1 else 32003
names = ('X0', 'X1', 'X2', 'Y0', 'Y1')
ctx = nmod_mpoly_ctx.get(names, modulus=P, ordering=Ordering.degrevlex)
X0, X1, X2, Y0, Y1 = ctx.gens()
i7 = pow(7, -1, P)
f = X0**6 + X1**6 + X2**6 + Y0**6 + Y1**6 + X0**3*X1*Y0*Y1 + i7*X0*X1*Y0**3*Y1 - i7*X0*X1*Y0*Y1**3 + X1**3*X2*Y0*Y1
A = X0**3*Y0**3
fi = [f.derivative(k) for k in range(5)]
gens = [X0, X1, X2, Y0, Y1]

def char(e): return ((e[3] + e[4]) % 2, (e[1] + e[4]) % 2)
CH = [char(tuple(1 if j == i else 0 for j in range(5))) for i in range(5)]
def sub(a, b): return ((a[0] - b[0]) % 2, (a[1] - b[1]) % 2)
def monos(d, ch=None):
    out = []
    for e in itertools.product(range(d + 1), repeat=4):
        if sum(e) <= d:
            m = e + (d - sum(e),)
            if ch is None or char(m) == ch: out.append(m)
    return out
def mono(e): return ctx.from_dict({tuple(e): 1})
def vec(poly, index, n):
    v = [0]*n
    for e, c in poly.to_dict().items(): v[index[tuple(e)]] = int(c)
    return v

chA = char((3, 0, 0, 3, 0))                                   # (1, 0)
H7 = monos(7, (0, 0)); nH = len(H7)
U8 = [monos(8, sub(chA, CH[i])) for i in range(5)]             # u_i has the character of A h / x_i
S13 = monos(13, chA); i13 = {m: k for k, m in enumerate(S13)}
# kernel of (h, u) -> A h - u(f)
cols = [A*mono(m) for m in H7] + [-mono(m)*fi[i] for i in range(5) for m in U8[i]]
M = nmod_mat(len(S13), len(cols), [0]*(len(S13)*len(cols)), P)
for c, poly in enumerate(cols):
    for e, a in poly.to_dict().items(): M[i13[tuple(e)], c] = int(a)
K, nullity = M.nullspace()
Kt = nmod_mat(nullity, len(cols), [int(K[r, c]) for c in range(nullity) for r in range(len(cols))], P)
Kt.rref() if not hasattr(Kt, 'rref_inplace') else None
Kr, rk = Kt.rref()
rows = [[int(Kr[r, c]) for c in range(len(cols))] for r in range(rk)]
E1 = [r for r in rows if any(r[:nH])]
print(f'p = {P}: S_7 character (0,0): {nH} monomials; dim E1 = (J_f : A)_7^(0,0) = {len(E1)}; Koszul part {rk - len(E1)}')

def unpack(r):
    h = ctx.from_dict({H7[k]: r[k] for k in range(nH) if r[k]})
    u = []; off = nH
    for i in range(5):
        u.append(ctx.from_dict({U8[i][k]: r[off + k] for k in range(len(U8[i])) if r[off + k]})); off += len(U8[i])
    return h, u
# adapted basis: f*S_1, then Jacobian elements m*f_i, then the rest
iH = {m: k for k, m in enumerate(H7)}
basis = []          # (h, u, kind)
def euler_u(L): return [A*L*gens[i]*pow(6, -1, P) for i in range(5)]
cands = [(f*L, euler_u(L), 'fS1') for L in (X0, X2)]
for i in range(5):
    for m in monos(2, CH[i]):
        cands.append((mono(m)*fi[i], [A*mono(m) if j == i else ctx.from_dict({}) for j in range(5)], 'J'))
for r in E1:
    h, u = unpack(r); cands.append((h, u, 'other'))
R = nmod_mat(0, nH, [], P) if False else None
chosen = []
vecs = []
for h, u, kind in cands:
    assert A*h == sum(u[i]*fi[i] for i in range(5))
    v = vec(h, iH, nH)
    T = nmod_mat(len(vecs) + 1, nH, [x for w in vecs for x in w] + v, P)
    if T.rank() == len(vecs) + 1:
        vecs.append(v); chosen.append((h, u, kind))
kinds = [k for _, _, k in chosen]
print('adapted basis:', {k: kinds.count(k) for k in ('fS1', 'J', 'other')})
n = len(chosen)

# functionals on S_14^(1,0) vanishing on J_14
S14 = monos(14, chA); i14 = {m: k for k, m in enumerate(S14)}
G = [mono(m)*fi[i] for i in range(5) for m in monos(9, sub(chA, CH[i]))]
GM = nmod_mat(len(G), len(S14), [0]*(len(G)*len(S14)), P)
for r, poly in enumerate(G):
    for e, a in poly.to_dict().items(): GM[r, i14[tuple(e)]] = int(a)
L, nl = GM.nullspace()
lam = [[int(L[r, c]) for r in range(len(S14))] for c in range(nl)]
print(f'dim R_14^(1,0) = {nl}')

def Bil(k, l):
    hk = chosen[k][0]; ul = chosen[l][1]
    return hk*sum(ul[i].derivative(i) for i in range(5)) - sum(ul[i]*hk.derivative(i) for i in range(5))
quad = [dict() for _ in range(nl)]
for k in range(n):
    for l in range(k, n):
        b = Bil(k, l) + (Bil(l, k) if l != k else 0)
        d = b.to_dict()
        if not d: continue
        idx = [(i14[tuple(e)], int(a)) for e, a in d.items()]
        for r in range(nl):
            s = sum(lam[r][j]*a for j, a in idx) % P
            if s: quad[r][(k, l)] = s
# independence of the f*S_1 coordinates
bad = [kl for q in quad for kl in q if kinds[kl[0]] == 'fS1' or kinds[kl[1]] == 'fS1']
print('quadrics involve the f*S_1 coordinates:', bool(bad))
keep = [k for k in range(n) if kinds[k] != 'fS1']
var = {k: (f'j{keep.index(k)}' if kinds[k] == 'J' else f'n{keep.index(k) - kinds.count("J")}') for k in keep}
QM = nmod_mat(nl, n*n, [0]*(nl*n*n), P)
for r, q in enumerate(quad):
    for (k, l), s in q.items(): QM[r, k*n + l] = s
print('number of quadrics:', nl, 'independent:', QM.rank(), 'variables:', len(keep))

def write(fn, ks):
    vs = [var[k] for k in ks]
    polys = []
    for q in quad:
        t = [(f'{s}*{var[k]}^2' if k == l else f'{s}*{var[k]}*{var[l]}') for (k, l), s in sorted(q.items()) if k in ks and l in ks]
        if t: polys.append('+'.join(t))
    open(fn, 'w').write(','.join(vs) + '\n' + str(P) + '\n' + ',\n'.join(polys) + '\n')
    print('wrote', fn, len(vs), 'variables', len(polys), 'polynomials')
J = [k for k in keep if kinds[k] == 'J']; O = [k for k in keep if kinds[k] == 'other']
write(f'WJ_{P}.ms', J)                 # the Jacobian subspace (benediamond: empty, 1438 Groebner elements)
write(f'full_{P}.ms', J + O)           # n-variables last
import pickle
pickle.dump({'P': P, 'quad': quad, 'kinds': kinds, 'var': var, 'keep': keep}, open(f'quad_{P}.pkl', 'wb'))

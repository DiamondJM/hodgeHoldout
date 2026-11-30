"""All second-order (E2) quadrics on degree-seven denominators of a q = 1 instance with the involution Y -> -Y.

E1: D in (J(F) : A)_7, with a lift N, N(F) = A D.  Basis: the Jacobian elements x^a F_i (lift A x^a d_i), minus
the Euler gauge D -> D + 6 l F (six coefficients are dropped, see below), plus the non-Jacobian
classes found by linear algebra (names a0, a1, ...).  E2: Q(D) = D div N - N(D) = 0 in S_14 / J(F)_14.
Output: <id>_deg7_<p>.npz with the matrix of the quadrics (rows) on the pairs of variables (columns).

usage: python3 e2_full.py <instance.rec> [prime] [S=<form>]
"""
import sys, re, itertools
import numpy as np, sympy as sp
from flint import nmod_mpoly_ctx, nmod_mat, Ordering
rec = open(sys.argv[1]).read(); P = int(sys.argv[2]) if len(sys.argv) > 2 else 1009
SARG = [x[2:] for x in sys.argv[3:] if x.startswith('S=')]
def field(name):
    m = re.search(rf'^{name}:(.*?)(?=^\w+:)', rec, re.S | re.M); return ' '.join(m.group(1).split())
names = ('X0', 'X1', 'X2', 'Y0', 'Y1', 'Y2'); syms = sp.symbols(names)
ctx = nmod_mpoly_ctx.get(names, modulus=P, ordering=Ordering.degrevlex)
def conv(s):
    poly = sp.Poly(sp.sympify(s, locals=dict(zip(names, syms))), *syms)
    return ctx.from_dict({tuple(e): int(c.p) * pow(int(c.q), -1, P) % P for e, c in poly.terms()})
F = conv(field('F')); A = conv(field('A')); assert int(field('q')) == 1
Fi = [F.derivative(i) for i in range(6)]
zero = ctx.from_dict({})
SFORM = conv(SARG[0]) if SARG else None
par = lambda e: (e[3] + e[4] + e[5]) % 2
pxi = [0, 0, 0, 1, 1, 1]
assert all(par(e) == 0 for e in F.to_dict()), 'F is not even in Y'
pA = par(list(A.to_dict())[0])
def monos(d):
    return [e + (d - sum(e),) for e in itertools.product(range(d + 1), repeat=5) if sum(e) <= d]
M = {d: monos(d) for d in (2, 7, 8, 9, 13, 14)}
mono = lambda e: ctx.from_dict({tuple(e): 1})
def mat_rows(polys, index):
    m = nmod_mat(len(polys), len(index), [0]*(len(polys)*len(index)), P)
    for r, pol in enumerate(polys):
        for e, c in pol.to_dict().items(): m[r, index[tuple(e)]] = int(c)
    return m

# ---- E1 basis -------------------------------------------------------------------------------------------
var = []          # (name, parity, h, u)
# Euler gauge: for l = X_k drop the coefficient of X_k Y_0 in w_{Y_0}; for l = Y_k drop that of X_0 Y_k in w_{X_0}
# (each gauge direction l * Euler has coefficient 1 there, and the dropped variables lie inside the small blocks
# used by cascade.py, so the blocks do not keep a gauge point).
def e2(a, b): return tuple((1 if j == a else 0) + (1 if j == b else 0) for j in range(6))
gauge = {(3, e2(k, 3)) for k in range(3)} | {(0, e2(0, 3 + k)) for k in range(3)}
for i in range(6):
    for m in M[2]:
        if (i, m) in gauge: continue
        u = [zero]*6; u[i] = A*mono(m)
        var.append((f'w{i}_{"".join(map(str, m))}', (par(m) + pxi[i]) % 2, mono(m)*Fi[i], u))
for pi in (0, 1):                                  # non-Jacobian classes of parity pi
    H7 = [m for m in M[7] if par(m) == pi]; iH = {m: k for k, m in enumerate(H7)}
    U8 = [[m for m in M[8] if (par(m) + pxi[i]) % 2 == (pi + pA) % 2] for i in range(6)]
    S13 = [m for m in M[13] if par(m) == (pi + pA) % 2]; i13 = {m: k for k, m in enumerate(S13)}
    # candidates for h: all of S_7 of this parity, or (option S=<form>) only C[X]_7 + C[X]_5 * S, which fixes the
    # non-Jacobian representatives up to Jacobian elements with pure-X quadratic fields
    Hpol = [mono(m) for m in H7]
    if SFORM is not None:
        if pi == 1: Hpol = []
        else: Hpol = [mono(m) for m in H7 if sum(m[3:]) == 0] + [mono(m)*SFORM for m in monos(5) if sum(m[3:]) == 0]
    cols = [A*hp for hp in Hpol] + [-mono(m)*Fi[i] for i in range(6) for m in U8[i]]
    K, nul = mat_rows(cols, i13).transpose().nullspace()
    Kt = nmod_mat(nul, len(cols), [int(K[r, c]) for c in range(nul) for r in range(len(cols))], P)
    Kr, rk = Kt.rref()
    nh = len(Hpol)
    E1 = [[int(Kr[r, c]) for c in range(len(cols))] for r in range(rk) if any(int(Kr[r, c]) for c in range(nh))]
    Jv = [[0]*len(H7) for _ in range(0)]
    Jpol = [mono(m)*Fi[i] for i in range(6) for m in M[2] if (par(m) + pxi[i]) % 2 == pi]
    base = [[int(x) for x in row] for row in mat_rows(Jpol, iH).tolist()]
    rk0 = nmod_mat(len(base), len(H7), [x for r in base for x in r], P).rank()
    extra = 0
    for r in E1:
        h = sum((r[k]*Hpol[k] for k in range(nh) if r[k]), zero)
        hv = [0]*len(H7)
        for e, c in h.to_dict().items(): hv[iH[tuple(e)]] = int(c)
        T = nmod_mat(len(base) + 1, len(H7), [x for b in base for x in b] + hv, P)
        if T.rank() > rk0 + extra:
            base.append(hv)
            u = []; off = nh
            for i in range(6):
                u.append(ctx.from_dict({U8[i][k]: r[off + k] for k in range(len(U8[i])) if r[off + k]})); off += len(U8[i])
            assert A*h == sum(u[i]*Fi[i] for i in range(6))
            var.append((f'a{pi}{extra}', pi, h, u)); extra += 1
    print(f'parity {pi}: candidates with a lift {len(E1)}, Jacobian part of S_7 {rk0}, non-Jacobian classes {extra}', flush=True)
n = len(var); print('variables after the Euler gauge:', n, flush=True)

# ---- functionals on S_14 / J_14, by parity ---------------------------------------------------------------
Lam = {}; I14 = {}
for pi in (0, 1):
    S14 = [m for m in M[14] if par(m) == pi]; I14[pi] = {m: k for k, m in enumerate(S14)}
    gen = [mono(m)*Fi[i] for i in range(6) for m in M[9] if (par(m) + pxi[i]) % 2 == pi]
    L, nl = mat_rows(gen, I14[pi]).nullspace()
    Lam[pi] = np.array([[int(L[j, r]) for r in range(nl)] for j in range(len(S14))], dtype=np.int64)
    print(f'dim R_14 of parity {pi}: {nl}', flush=True)
off = {0: 0, 1: Lam[0].shape[1]}; nq = Lam[0].shape[1] + Lam[1].shape[1]

# ---- quadrics ---------------------------------------------------------------------------------------------
def B(k, l):
    h = var[k][2]; u = var[l][3]
    return h*sum(u[i].derivative(i) for i in range(6) if u[i] != zero) - sum(u[i]*h.derivative(i) for i in range(6) if u[i] != zero)
pairs = [(k, l) for k in range(n) for l in range(k, n)]
Q = np.zeros((nq, len(pairs)), dtype=np.int32)
for c, (k, l) in enumerate(pairs):
    pol = B(k, k) if k == l else B(k, l) + B(l, k)
    d = pol.to_dict()
    if not d: continue
    pi = (pA + var[k][1] + var[l][1]) % 2
    idx = np.array([I14[pi][tuple(e)] for e in d], dtype=np.int64); val = np.array([int(x) for x in d.values()], dtype=np.int64)
    Q[off[pi]:off[pi] + Lam[pi].shape[1], c] = (val[:, None] * Lam[pi][idx, :] % P).sum(0) % P
iid = field('id')
np.savez_compressed(f'{iid}_deg7_{P}.npz', Q=Q, P=P, names=np.array([v[0] for v in var]), parity=np.array([v[1] for v in var]), pairs=np.array(pairs))
print('saved', f'{iid}_deg7_{P}.npz', Q.shape, flush=True)

"""All second-order (E2) quadrics on degree-seven denominators of a q = 1 instance, split by the characters of
the diagonal symmetry group of F (weights modulo 6 and modulo 7).  Same construction as e2_full.py, but every
space is decomposed by character instead of by the parity Y -> -Y, and the non-Jacobian classes of (J:A)_7 are
found character by character.  Output: <id>_deg7c_<p>.npz (quadrics, variable names, class of each variable).

usage: python3 e2_char.py <instance.rec> [prime]
"""
import sys, re, itertools
import numpy as np, sympy as sp
from flint import nmod_mpoly_ctx, nmod_mat, Ordering
rec = open(sys.argv[1]).read(); P = int(sys.argv[2]) if len(sys.argv) > 2 else 1009
def field(name):
    m = re.search(rf'^{name}:(.*?)(?=^\w+:)', rec, re.S | re.M); return ' '.join(m.group(1).split())
names = ('X0', 'X1', 'X2', 'Y0', 'Y1', 'Y2'); syms = sp.symbols(names)
ctx = nmod_mpoly_ctx.get(names, modulus=P, ordering=Ordering.degrevlex)
def conv(s):
    poly = sp.Poly(sp.sympify(s, locals=dict(zip(names, syms))), *syms)
    return ctx.from_dict({tuple(e): int(c.p) * pow(int(c.q), -1, P) % P for e, c in poly.terms()})
F = conv(field('F')); A = conv(field('A')); assert int(field('q')) == 1
Fi = [F.derivative(i) for i in range(6)]; zero = ctx.from_dict({})
monF = [tuple(e) for e in F.to_dict()]
W = []                                   # (modulus, weight vector) for all projective diagonal symmetries
for m in (6, 7):
    for a in itertools.product(range(m), repeat=5):
        a = (0,) + a
        if any(a) and len({sum(x*y for x, y in zip(a, e)) % m for e in monF}) == 1: W.append((m, a))
key = lambda e: tuple(sum(x*y for x, y in zip(a, e)) % m for m, a in W)
add = lambda k1, k2: tuple((x + y) % m for (m, a), x, y in zip(W, k1, k2))
sub = lambda k1, k2: tuple((x - y) % m for (m, a), x, y in zip(W, k1, k2))
kF = key(monF[0]); kA = {key(tuple(e)) for e in A.to_dict()}; assert len(kA) == 1, 'A is not a semi-invariant'; kA = kA.pop()
kx = [key(tuple(1 if j == i else 0 for j in range(6))) for i in range(6)]
kFi = [sub(kF, kx[i]) for i in range(6)]
print('projective diagonal symmetry group: order', len(W) + 1, flush=True)
def monos(d): return [e + (d - sum(e),) for e in itertools.product(range(d + 1), repeat=5) if sum(e) <= d]
M = {d: monos(d) for d in (2, 7, 8, 9, 13, 14)}
by = {d: {} for d in M}
for d in M:
    for m in M[d]: by[d].setdefault(key(m), []).append(m)
mono = lambda e: ctx.from_dict({tuple(e): 1})
def mat_rows(polys, index):
    m = nmod_mat(len(polys), len(index), [0]*(len(polys)*len(index)), P)
    for r, pol in enumerate(polys):
        for e, c in pol.to_dict().items(): m[r, index[tuple(e)]] = int(c)
    return m
def e2(a, b): return tuple((1 if j == a else 0) + (1 if j == b else 0) for j in range(6))
gauge = {(3, e2(k, 3)) for k in range(3)} | {(0, e2(0, 3 + k)) for k in range(3)}
var = []                                 # (name, class key of h, h, u)
for i in range(6):
    for m in M[2]:
        if (i, m) in gauge: continue
        u = [zero]*6; u[i] = A*mono(m)
        var.append((f'w{i}_{"".join(map(str, m))}', add(key(m), kFi[i]), mono(m)*Fi[i], u))
nj = 0
for kh, H7 in sorted(by[7].items()):     # non-Jacobian classes, character by character
    iH = {m: k for k, m in enumerate(H7)}
    U8 = [by[8].get(sub(add(kA, kh), kFi[i]), []) for i in range(6)]
    S13 = by[13].get(add(kA, kh), []); i13 = {m: k for k, m in enumerate(S13)}
    cols = [A*mono(m) for m in H7] + [-mono(m)*Fi[i] for i in range(6) for m in U8[i]]
    K, nul = mat_rows(cols, i13).transpose().nullspace()
    if nul == 0: continue
    Kt = nmod_mat(nul, len(cols), [int(K[r, c]) for c in range(nul) for r in range(len(cols))], P)
    Kr, rk = Kt.rref()
    E1 = [[int(Kr[r, c]) for c in range(len(cols))] for r in range(rk) if any(int(Kr[r, c]) for c in range(len(H7)))]
    Jpol = [mono(m)*Fi[i] for i in range(6) for m in by[2].get(sub(kh, kFi[i]), [])]
    base = mat_rows(Jpol, iH).tolist() if Jpol else []
    base = [[int(x) for x in r] for r in base]
    rk0 = nmod_mat(len(base), len(H7), [x for r in base for x in r], P).rank() if base else 0
    extra = 0
    for r in E1:
        T = nmod_mat(len(base) + 1, len(H7), [x for b in base for x in b] + r[:len(H7)], P)
        if T.rank() > rk0 + extra:
            base.append(r[:len(H7)])
            h = ctx.from_dict({H7[k]: r[k] for k in range(len(H7)) if r[k]})
            u = []; off = len(H7)
            for i in range(6):
                u.append(ctx.from_dict({U8[i][k]: r[off + k] for k in range(len(U8[i])) if r[off + k]})); off += len(U8[i])
            assert A*h == sum(u[i]*Fi[i] for i in range(6))
            var.append((f'a{nj}', kh, h, u)); nj += 1; extra += 1
    assert len(E1) == rk0 + extra
n = len(var); classes = sorted({v[1] for v in var}); cid = {k: c for c, k in enumerate(classes)}
print(f'variables after the Euler gauge: {n} ({nj} non-Jacobian), in {len(classes)} character classes of sizes',
      sorted(sum(1 for v in var if v[1] == k) for k in classes), flush=True)
# functionals on S_14 / J_14 for the classes that occur
need = sorted({sub(add(add(kA, var[k][1]), var[l][1]), kF) for k in range(n) for l in range(k, n)})
Lam = {}; I14 = {}; off = {}; nq = 0
for c in need:
    S14 = by[14].get(c, []); I14[c] = {m: k for k, m in enumerate(S14)}
    gen = [mono(m)*Fi[i] for i in range(6) for m in by[9].get(sub(c, kFi[i]), [])]
    if gen:
        L, nl = mat_rows(gen, I14[c]).nullspace()
        Lam[c] = np.array([[int(L[j, r]) for r in range(nl)] for j in range(len(S14))], dtype=np.int64).reshape(len(S14), nl)
    else: Lam[c] = np.eye(len(S14), dtype=np.int64)
    off[c] = nq; nq += Lam[c].shape[1]
print('sectors of R_14 used:', len(need), ' total dimension', nq, flush=True)
def B(k, l):
    h = var[k][2]; u = var[l][3]
    return h*sum(u[i].derivative(i) for i in range(6) if u[i] != zero) - sum(u[i]*h.derivative(i) for i in range(6) if u[i] != zero)
pairs = [(k, l) for k in range(n) for l in range(k, n)]
Q = np.zeros((nq, len(pairs)), dtype=np.int32)
for c, (k, l) in enumerate(pairs):
    pol = B(k, k) if k == l else B(k, l) + B(l, k)
    d = pol.to_dict()
    if not d: continue
    sec = sub(add(add(kA, var[k][1]), var[l][1]), kF)
    idx = np.array([I14[sec][tuple(e)] for e in d], dtype=np.int64); val = np.array([int(x) for x in d.values()], dtype=np.int64)
    Q[off[sec]:off[sec] + Lam[sec].shape[1], c] = (val[:, None] * Lam[sec][idx, :] % P).sum(0) % P
iid = field('id')
np.savez_compressed(f'{iid}_deg7c_{P}.npz', Q=Q, P=P, names=np.array([v[0] for v in var]), cls=np.array([cid[v[1]] for v in var]), pairs=np.array(pairs))
print('saved', f'{iid}_deg7c_{P}.npz', Q.shape, flush=True)

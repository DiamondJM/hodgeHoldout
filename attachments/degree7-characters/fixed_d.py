"""Complete fixed-denominator test for a q = 1 instance, in one character of the diagonal symmetry group.

For a homogeneous semi-invariant D of degree d the certificate identity
    A D^2 - D N(F) + F (D div N - N(D)) = F^2 Q,      deg N_i = d + 1, deg Q = 2d - 6,
is linear in (N, Q); by equivariance N and Q may be taken in the characters forced by A, D, F.
`solvable(A, D)` returns (consistent?, unknowns, equations, rank).  Modular; a positive answer is evidence only.
"""
import sys, re, itertools
import sympy as sp
from flint import nmod_mpoly_ctx, nmod_mat, Ordering
names = ('X0', 'X1', 'X2', 'Y0', 'Y1', 'Y2'); syms = sp.symbols(names)
def setup(recfile, P):
    g = globals()
    rec = open(recfile).read()
    def field(name):
        m = re.search(rf'^{name}:(.*?)(?=^\w+:)', rec, re.S | re.M); return ' '.join(m.group(1).split())
    ctx = nmod_mpoly_ctx.get(names, modulus=P, ordering=Ordering.degrevlex)
    def conv(s):
        poly = sp.Poly(sp.sympify(s, locals=dict(zip(names, syms))), *syms)
        return ctx.from_dict({tuple(e): int(c.p) * pow(int(c.q), -1, P) % P for e, c in poly.terms()})
    F = conv(field('F')); A = conv(field('A')); assert int(field('q')) == 1
    monF = [tuple(e) for e in F.to_dict()]
    W = [(m, (0,) + a) for m in (6, 7) for a in itertools.product(range(m), repeat=5)
         if any(a) and len({sum(x*y for x, y in zip((0,) + a, e)) % m for e in monF}) == 1]
    g.update(ctx=ctx, conv=conv, F=F, A=A, P=P, W=W, Fi=[F.derivative(i) for i in range(6)], X=list(ctx.gens()), cache={})
key = lambda e: tuple(sum(x*y for x, y in zip(a, e)) % m for m, a in W)
add = lambda k1, k2: tuple((x + y) % m for (m, a), x, y in zip(W, k1, k2))
sub = lambda k1, k2: tuple((x - y) % m for (m, a), x, y in zip(W, k1, k2))
def pkey(pol):
    ks = {key(tuple(e)) for e in pol.to_dict()}; assert len(ks) == 1, 'not a semi-invariant'; return ks.pop()
def monos(d, k):
    if (d, k) not in cache:
        cache[(d, k)] = [e + (d - sum(e),) for e in itertools.product(range(d + 1), repeat=5) if sum(e) <= d and key(e + (d - sum(e),)) == k]
    return cache[(d, k)]
mono = lambda e: ctx.from_dict({tuple(e): 1})
def solvable(Atest, D):
    d = D.total_degree(); kA, kD, kF = pkey(Atest), pkey(D), pkey(F)
    kx = [key(tuple(1 if j == i else 0 for j in range(6))) for i in range(6)]
    Di = [D.derivative(i) for i in range(6)]
    cols = []
    for i in range(6):                                   # N = m d_i
        for m in monos(d + 1, add(sub(add(kA, kD), kF), kx[i])):
            mm = mono(m); cols.append(-D*mm*Fi[i] + F*(D*mm.derivative(i) - mm*Di[i]))
    FF = F*F
    for m in monos(2*d - 6, sub(sub(add(kA, add(kD, kD)), kF), kF)): cols.append(-FF*mono(m))
    rhs = -Atest*D*D
    rows = monos(2*d + 6, add(kA, add(kD, kD))); ix = {m: r for r, m in enumerate(rows)}
    M = nmod_mat(len(rows), len(cols) + 1, [0]*(len(rows)*(len(cols) + 1)), P)
    for c, pol in enumerate(cols + [rhs]):
        for e, x in pol.to_dict().items(): M[ix[tuple(e)], c] = int(x)
    M0 = nmod_mat(len(rows), len(cols), [int(M[r, c]) for r in range(len(rows)) for c in range(len(cols))], P)
    r0 = M0.rank(); r1 = M.rank()
    return r0 == r1, len(cols), len(rows), r0

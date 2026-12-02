"""klein-coupled-character: degree-seven denominators D = X0 * delta(F), delta = sum c_i x_i d_i a diagonal field.
The E2 quadrics cut out a curve of degree 8 in the c-space P^4 (gauge c_3 = 0); this script finds F_p-points on
it and runs the complete fixed-denominator test at each of them, with controls.
usage: python3 klein_curve.py <instance.rec> <class1.ms> [points]"""
import sys, random, re
import fixed_d as fd
from flint import nmod_poly
ms = open(sys.argv[2]).read().split('\n'); vs = ms[0].split(','); P = int(ms[1]); want = int(sys.argv[3]) if len(sys.argv) > 3 else 4
fd.setup(sys.argv[1], P)
live = ['w0_200000', 'w1_110000', 'w2_101000', 'w4_100010', 'w5_100001']           # c0, c1, c2, c4, c5
quads = []
for line in ms[2:]:
    line = line.rstrip(',')
    if not line.strip(): continue
    q = {}
    for t in line.split('+'):
        f = t.split('*'); c = int(f[0]); a, b = (f[1][:-2], f[1][:-2]) if len(f) == 2 else (f[1], f[2])
        if a in live and b in live: q[tuple(sorted((live.index(a), live.index(b))))] = c
    if q: quads.append(q)
ev = lambda q, c: sum(x*c[a]*c[b] for (a, b), x in q.items()) % P
random.seed(1); pts = []
while len(pts) < want:                                   # c5 = 1, c4 = t, c2 = s random; solve for (c0, c1) by search on c1
    c4, c2 = random.randrange(P), random.randrange(P)
    for c1 in range(P):
        # the quadrics are quadratic in c0: collect and intersect roots
        cand = None
        for q in quads[:3]:
            co = [0, 0, 0]
            for (a, b), x in q.items():
                va = [None, c1, c2, c4, 1]
                if a == 0 and b == 0: co[2] += x
                elif a == 0: co[1] += x*va[b]
                else: co[0] += x*va[a]*va[b]
            pol = nmod_poly([c % P for c in co], P)
            if pol.degree() < 1: roots = set(range(P)) if pol.degree() < 0 else set()
            else: roots = {int(r) for r, m in pol.roots()}
            cand = roots if cand is None else cand & roots
            if not cand: break
        for c0 in (cand or ()):
            c = [c0, c1, c2, c4, 1]
            if all(ev(q, c) == 0 for q in quads): pts.append(c)
    print('searched one random (c2, c4): points so far', len(pts), flush=True)
X = fd.X; F = fd.F; Fi = fd.Fi; A = fd.A
def Dof(c): cc = [c[0], c[1], c[2], 0, c[3], c[4]]; return X[0]*sum(cc[i]*X[i]*Fi[i] for i in range(6))
g = X[1]*Fi[0]                                           # control source: g = X1 d/dX0 is divergence-free, A' = g(F)
D0 = Dof(pts[0])
print('control, source X1*F_X0 (must be solvable):', fd.solvable(g, D0))
rnd = [random.randrange(1, P) for _ in range(5)]
print('control, target A with a random diagonal field (off the curve):', fd.solvable(A, Dof(rnd)))
for c in pts[:want]:
    print('point', c, '-> target A:', fd.solvable(A, Dof(c)), flush=True)

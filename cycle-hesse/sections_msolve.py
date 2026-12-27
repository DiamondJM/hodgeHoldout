# Same system as sections.py, written for msolve; prints the degree of the zero-dimensional ideal.
import random, subprocess, sys, time, sympy as sp
import picard as pc
p = int(sys.argv[1]) if len(sys.argv) > 1 else 32003; seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
t = 1; random.seed(seed)
while True:
    c1, c2 = random.randrange(2, p), random.randrange(2, p)
    G2, G3 = pc.tpolys(p, c1, c2, t)
    if pc.good(p, G2, G3): break
b = sp.Symbol('b'); A = sp.symbols('a0:7'); Yv = sp.symbols('y0:10')
X = sum(A[i]*b**i for i in range(7)); Y = sum(Yv[i]*b**i for i in range(10))
g2 = sum(c*b**(3*i) for i, c in enumerate(G2)); g3 = sum(c*b**(3*i) for i, c in enumerate(G3))
E = sp.Poly(sp.expand(Y**2 - (4*X**3 - g2*X - g3)), b)
polys = []
for cf in E.all_coeffs():
    q = sp.Poly(cf, *A, *Yv)
    polys.append(sp.Poly({m: int(c) % p for m, c in q.terms()}, *A, *Yv).as_expr())
fn = f'/tmp/claude-0/s/032066970963/scratchpad/sec_{p}_{seed}.ms'
with open(fn, 'w') as f:
    f.write(",".join(map(str, A + Yv)) + "\n" + str(p) + "\n" + ",\n".join(str(q).replace('**', '^') for q in polys if q != 0) + "\n")
print(f"p={p} c=({c1},{c2}) wrote {fn}", flush=True)
t0 = time.time()
r = subprocess.run(['msolve', '-v', '2', '-t', '3', '-f', fn, '-o', fn + '.out'], capture_output=True, text=True)
lines = [l for l in r.stdout.splitlines() if any(k in l.lower() for k in ('degree', 'dimension', 'dim', 'nb sols', 'solutions'))]
print("\n".join(lines[-15:]), r.stderr[-400:], f"[{time.time()-t0:.0f}s]")

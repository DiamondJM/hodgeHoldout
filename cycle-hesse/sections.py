"""Count sections P of J_c: y^2 = 4x^3 - g2(b^3) x - g3(b^3) with P.O = 0 (x deg <= 6, y deg <= 9 in b)
at a random c over a large prime: the degree of the zero-dimensional ideal = generic number of such
sections (with -P counted). The 240 E8 roots of the rational elliptic surface over T = b^3 always occur
(x in F[b^3]); anything beyond them is a section not pulled back from J_c/sigma."""
import sys, random, subprocess, argparse, time
import picard as pc
ap = argparse.ArgumentParser(); ap.add_argument('--p', type=int, default=32003); ap.add_argument('--t', type=int, default=1)
ap.add_argument('--seed', type=int, default=1); ap.add_argument('--invariant', action='store_true')
a = ap.parse_args(); random.seed(a.seed); p = a.p
while True:
    c1, c2 = random.randrange(2, p), random.randrange(2, p)
    G2, G3 = pc.tpolys(p, c1, c2, a.t % p)
    if pc.good(p, G2, G3): break
xs = [f"a{i}" for i in range(7)]; ys = [f"y{i}" for i in range(10)]
X = "+".join(f"a{i}*b^{i}" for i in range(7)); Y = "+".join(f"y{i}*b^{i}" for i in range(10))
g2 = "+".join(f"({c})*b^{3*i}" for i, c in enumerate(G2)); g3 = "+".join(f"({c})*b^{3*i}" for i, c in enumerate(G3))
extra = "a1,a2,a4,a5," if a.invariant else ""
code = f'''ring R0 = {p}, (b,{",".join(xs + ys)}), dp;
poly X = {X}; poly Y = {Y};
poly E = Y^2 - (4*X^3 - ({g2})*X - ({g3}));
matrix M = coeffs(E, b);
ideal I = {extra}M[1..nrows(M),1];
ring R = {p}, ({",".join(xs + ys)}), dp;
ideal I = imap(R0, I);
option(redSB);
int t0 = timer;
ideal G = std(I);
print("dim " + string(dim(G)) + "  vdim " + string(vdim(G)));
quit;
'''
print(f"p={p} t={a.t} c=({c1},{c2}) invariant-only={a.invariant}", flush=True)
t0 = time.time()
out = subprocess.run(['Singular', '-q'], input=code, capture_output=True, text=True)
print(out.stdout.strip(), out.stderr.strip()[-500:], f"[{time.time()-t0:.0f}s]")

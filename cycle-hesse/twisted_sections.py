"""Purely twisted sections of J_c (P + sigma P + sigma^2 P = O), via collinearity on the T = b^3 fibre.

P(b) = (x(b), y(b)), x = x0(T) + b x1(T) + b^2 x2(T). The three points P(b), P(eps b), P(eps^2 b) lie on the
fibre over T and on the line y = lam X + mu, lam, mu in F(T). Hence
    4X^3 - g2 X - g3 - (lam X + mu)^2 = 4 (X - x(b)) (X - x(eps b)) (X - x(eps^2 b)),
i.e.  lam^2 = 12 x0,  g2 + 2 lam mu = -4 s2,  g3 + mu^2 = 4 s3, with
    s2 = 3 x0^2 - 3 T x1 x2,   s3 = x0^3 + T x1^3 + T^2 x2^3 - 3 T x0 x1 x2.
Polynomial case (P.O = 0): deg lam <= 1, deg mu <= 3, deg x1, x2 <= 1 (x has b-degree <= 6).
With --den d: allow a common denominator q(T) of degree d (P meets O over the roots of q):
lam = L/q, mu = M/q^3 * ... handled by clearing: x_i = X_i/q^2, lam = L/q, mu = M/q^3 with bounded degrees.
"""
import random, subprocess, argparse, time
import picard as pc
ap = argparse.ArgumentParser(); ap.add_argument('--p', type=int, default=32003); ap.add_argument('--t', type=int, default=1)
ap.add_argument('--seed', type=int, default=1); ap.add_argument('--c', type=int, nargs=2)
ap.add_argument('--emit', default=None)
ap.add_argument('--control', action='store_true', help='build g2, g3 that contain a twisted section')
ap.add_argument('--den', type=int, default=0, help='degree of a common denominator q(T) (monic), 0 = polynomial')
a = ap.parse_args(); random.seed(a.seed); p = a.p
while True:
    c1, c2 = a.c if a.c else (random.randrange(2, p), random.randrange(2, p))
    G2, G3 = pc.tpolys(p, c1, c2, a.t % p)
    if pc.good(p, G2, G3): break
    assert not a.c
d = a.den
if a.control:   # random lam, mu, x1, x2 (polynomial case) -> g2 = -4 s2 - 2 lam mu, g3 = 4 s3 - mu^2
    import sympy as sp
    T = sp.Symbol('T'); R = lambda n: sum(random.randrange(p)*T**i for i in range(n + 1))
    lam, mu, x1, x2 = R(1), R(3), R(1), R(1); x0 = lam**2*sp.Rational(1, 12)
    s2 = 3*x0**2 - 3*T*x1*x2; s3 = x0**3 + T*x1**3 + T**2*x2**3 - 3*T*x0*x1*x2
    def cl(e):
        P_ = sp.Poly(sp.expand(e), T); return [int(sp.Rational(P_.coeff_monomial(T**i)).p * pow(int(sp.Rational(P_.coeff_monomial(T**i)).q), -1, p)) % p for i in range(P_.degree() + 1)]
    G2, G3 = cl(-4*s2 - 2*lam*mu), cl(4*s3 - mu**2)
    c1 = c2 = 'control'
# weights: x ~ T^{2} (x has b-degree 6 = T-weight 2 in the k=3 model), with denominator q^2 of degree 2d:
# X0 deg <= 2 + 2d, X1 deg <= 1 + 2d (b X1/q^2 has b-degree <= 6 + 6d), X2 deg <= 1 + 2d,
# lam = L/q with deg L <= 1 + d, mu = M/q^3 with deg M <= 3 + 3d.
def vars_(name, n): return [f"{name}{i}" for i in range(n + 1)]
L = vars_('l', 1 + d); M = vars_('m', 3 + 3*d); X1 = vars_('u', 1 + 2*d); X2 = vars_('v', 1 + 2*d)
Q = vars_('q', d - 1) if d > 0 else []
allv = L + M + X1 + X2 + Q
def poly(vs): return "(" + "+".join(f"{v}*T^{i}" for i, v in enumerate(vs)) + ")"
qs = "(" + "+".join([f"{v}*T^{i}" for i, v in enumerate(Q)] + [f"T^{d}"]) + ")" if d > 0 else "1"
g2 = "(" + "+".join(f"({c})*T^{i}" for i, c in enumerate(G2)) + ")"; g3 = "(" + "+".join(f"({c})*T^{i}" for i, c in enumerate(G3)) + ")"
code = f'''ring R0 = {p}, (T,{",".join(allv)}), dp;
poly q = {qs}; poly Lp = {poly(L)}; poly Mp = {poly(M)}; poly U1 = {poly(X1)}; poly U2 = {poly(X2)};
// x0 = lam^2/12 = Lp^2/(12 q^2); write everything over q^6:  X0 = Lp^2/12 (numerator over q^2)
poly X0 = (Lp^2)/12;
poly S2 = 3*X0^2 - 3*T*U1*U2;                                   // s2 * q^4
poly S3 = X0^3 + T*U1^3 + T^2*U2^3 - 3*T*X0*U1*U2;              // s3 * q^6
poly E2 = {g2}*q^4 + 2*Lp*Mp + 4*S2;                            // (g2 + 2 lam mu + 4 s2) q^4
poly E3 = {g3}*q^6 + Mp^2 - 4*S3;                               // (g3 + mu^2 - 4 s3) q^6
matrix C2 = coeffs(E2, T); matrix C3 = coeffs(E3, T);
ideal I = C2[1..nrows(C2),1], C3[1..nrows(C3),1];
ring R = {p}, ({",".join(allv)}), dp;
ideal I = imap(R0, I);
ideal G = std(I);
print("dim " + string(dim(G)) + "  vdim " + string(vdim(G)));
// exclude the trivial branch x1 = x2 = 0 (invariant x): count solutions with (u, v) != 0
ideal Z = {",".join(X1 + X2)};
ideal Gs = std(sat(G, Z));
print("after removing x1 = x2 = 0:  dim " + string(dim(Gs)) + "  vdim " + string(vdim(Gs)));
quit;
'''
print(f"p={p} t={a.t} c=({c1},{c2}) denominator degree {d}: {len(allv)} unknowns", flush=True)
if a.emit:
    open(a.emit, 'w').write('LIB "elim.lib";\n' + code); raise SystemExit
t0 = time.time()
r = subprocess.run(['Singular', '-q'], input='LIB "elim.lib";\n' + code, capture_output=True, text=True)
print(r.stdout.strip(), r.stderr.strip()[-600:], f"[{time.time()-t0:.0f}s]", flush=True)

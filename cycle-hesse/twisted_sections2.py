"""Purely twisted sections meeting the zero section over the sigma-fixed fibres b = 0 or b = infinity.

Same collinearity equations as twisted_sections.py:
    lam^2 = 12 x0,  g2 + 2 lam mu + 4 s2 = 0,  g3 + mu^2 - 4 s3 = 0,
with x = x0(T) + b x1(T) + b^2 x2(T) and lam, mu, x_i Laurent polynomials in T = b^3.
  --at inf --k n : x of b-degree <= 6 + 2n (P.O = n at b = inf):
        x0 deg <= 2 + floor(2n/3), x1 deg <= floor((5+2n)/3), x2 deg <= floor((4+2n)/3), lam deg <= 1 + floor(n/3)... (from x0)
        mu deg <= floor((9+3n)/3) = 3 + n
  --at zero --k n : x has a pole of order 2n at b = 0 (P.O = n there), b-degree <= 6 at infinity.
Exponent ranges are derived from b-exponent bounds; the exponent of a b-monomial b^j goes to x_{j mod 3}
with T-exponent floor(j/3).
"""
import random, subprocess, argparse, time
import picard as pc
ap = argparse.ArgumentParser(); ap.add_argument('--p', type=int, default=32003); ap.add_argument('--t', type=int, default=1)
ap.add_argument('--seed', type=int, default=1); ap.add_argument('--at', choices=['inf', 'zero'], default='inf')
ap.add_argument('--k', type=int, default=1); ap.add_argument('--emit', default=None, help='write the Singular script here instead of running it')
a = ap.parse_args(); random.seed(a.seed); p = a.p
while True:
    c1, c2 = random.randrange(2, p), random.randrange(2, p)
    G2, G3 = pc.tpolys(p, c1, c2, a.t % p)
    if pc.good(p, G2, G3): break
n = a.k
if a.at == 'inf': xlo, xhi, ylo, yhi = 0, 6 + 2*n, 0, 9 + 3*n
else:             xlo, xhi, ylo, yhi = -2*n, 6, -3*n, 9
def trange(lo, hi, r):    # T-exponents e with b^(3e + r) in [lo, hi]
    return [e for e in range(-20, 20) if lo <= 3*e + r <= hi]
ex0, ex1, ex2 = trange(xlo, xhi, 0), trange(xlo, xhi, 1), trange(xlo, xhi, 2)
emu = trange(ylo, yhi, 0)                          # mu collects the T-part of the line (y-weight)
elam = [e for e in range(-10, 10) if 2*e in [i + j for i in ex0 for j in ex0] and 2*e >= 2*min(ex0) and 2*e <= max(ex0)]
elam = [e for e in range(min(ex0)//2 if min(ex0) >= 0 else -((-min(ex0)+1)//2), max(ex0)//2 + 1)]
names = {}
def lp(name, exps):
    vs = [f"{name}{i}" for i in range(len(exps))]; names[name] = vs
    return "(" + "+".join(f"{v}*T^{e - min(exps)}" for v, e in zip(vs, exps)) + f")", min(exps)   # value = poly * T^min
Lp, sl = lp('l', elam); Mp, sm = lp('m', emu); U1, s1 = lp('u', ex1); U2, s2_ = lp('v', ex2)
allv = names['l'] + names['m'] + names['u'] + names['v']
g2 = "(" + "+".join(f"({c})*T^{i}" for i, c in enumerate(G2)) + ")"; g3 = "(" + "+".join(f"({c})*T^{i}" for i, c in enumerate(G3)) + ")"
# Track every term as poly * T^shift; multiply each equation by T^N with N = -(min shift) to clear.
code = f'''LIB "elim.lib";
ring R0 = {p}, (T,{",".join(allv)}), dp;
poly L = {Lp}; poly M = {Mp}; poly U1 = {U1}; poly U2 = {U2};
int sl = {sl}; int sm = {sm}; int s1 = {s1}; int s2 = {s2_};
// x0 = lam^2/12 has shift 2 sl
poly X0 = (L^2)/12; int s0 = 2*sl;
// shifts: s2-term: x0^2 -> 2 s0 ; T x1 x2 -> 1 + s1 + s2 ; lam mu -> sl + sm ; g2 -> 0
int a2 = 2*s0; if (1 + s1 + s2 < a2) {{ a2 = 1 + s1 + s2; }} if (sl + sm < a2) {{ a2 = sl + sm; }} if (0 < a2) {{ a2 = 0; }}
poly E2 = {g2}*T^(0 - a2) + 2*L*M*T^(sl + sm - a2) + 12*X0^2*T^(2*s0 - a2) - 12*U1*U2*T^(1 + s1 + s2 - a2);
// s3 = x0^3 + T x1^3 + T^2 x2^3 - 3 T x0 x1 x2 ; equation g3 + mu^2 - 4 s3
int a3 = 0; if (2*sm < a3) {{ a3 = 2*sm; }} if (3*s0 < a3) {{ a3 = 3*s0; }} if (1 + 3*s1 < a3) {{ a3 = 1 + 3*s1; }}
if (2 + 3*s2 < a3) {{ a3 = 2 + 3*s2; }} if (1 + s0 + s1 + s2 < a3) {{ a3 = 1 + s0 + s1 + s2; }}
poly E3 = {g3}*T^(0 - a3) + M^2*T^(2*sm - a3) - 4*X0^3*T^(3*s0 - a3) - 4*U1^3*T^(1 + 3*s1 - a3)
          - 4*U2^3*T^(2 + 3*s2 - a3) + 12*X0*U1*U2*T^(1 + s0 + s1 + s2 - a3);
matrix C2 = coeffs(E2, T); matrix C3 = coeffs(E3, T);
ideal I = C2[1..nrows(C2),1], C3[1..nrows(C3),1];
ring R = {p}, ({",".join(allv)}), dp;
ideal I = imap(R0, I);
ideal G = std(I);
print("dim " + string(dim(G)) + "  vdim " + string(vdim(G)));
ideal Z = {",".join(names['u'] + names['v'])};
ideal Gs = std(sat(G, Z));
print("nontrivial (x1, x2) != 0:  dim " + string(dim(Gs)) + "  vdim " + string(vdim(Gs)));
quit;
'''
print(f"p={p} t={a.t} c=({c1},{c2}) P.O = {n} at b = {a.at}: x0 T^{ex0}, x1 T^{ex1}, x2 T^{ex2}, lam T^{elam}, mu T^{emu}; {len(allv)} unknowns", flush=True)
if a.emit:
    open(a.emit, 'w').write(code); raise SystemExit
t0 = time.time()
r = subprocess.run(['Singular', '-q'], input=code, capture_output=True, text=True)
print(r.stdout.strip(), r.stderr.strip()[-600:], f"[{time.time()-t0:.0f}s]", flush=True)

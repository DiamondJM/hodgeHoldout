"""Sections of height 4 (P.O = 0) on the elliptic K3 surfaces K_{v0,v1}: eta^2 = xi^3 + Aw xi + Bw over the
v2-line (Aw, Bw from weierstrass_v.pkl; degrees 7, 12 in v2: 24 I1 fibres and a smooth j = 0 fibre at
v2 = infinity). A section with P.O = 0 has xi of degree <= 4 and eta of degree <= 6 in v2.
Counts them (msolve, over the algebraic closure of F_p) at a random (v0, v1), t = 1."""
import pickle, sympy as sp, random, subprocess, sys, time
p = int(sys.argv[1]) if len(sys.argv) > 1 else 32003; random.seed(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
dx = int(sys.argv[3]) if len(sys.argv) > 3 else 4   # degree bound for xi (<= 4 for P.O = 0)
w = pickle.load(open('weierstrass_v.pkl', 'rb'))
t, v0, v1, v2 = sp.symbols('t v0 v1 v2')
a0, a1 = random.randrange(1, p), random.randrange(1, p)
def red(e):
    P = sp.Poly(sp.expand(e.subs({t: 1, v0: a0, v1: a1})), v2)
    return [int(sp.Rational(P.coeff_monomial(v2**i)).p * pow(int(sp.Rational(P.coeff_monomial(v2**i)).q), -1, p)) % p for i in range(P.degree() + 1)]
A, B = red(w['Aw']), red(w['Bw'])
X = [f"x{i}" for i in range(dx + 1)]; Y = [f"y{i}" for i in range(7)]
pol = lambda cs, s: "+".join(f"({c})*{s}^{i}" for i, c in enumerate(cs))
S = '/tmp/claude-0/s/032066970963/scratchpad'
code = f'''ring R0 = {p}, (s,{",".join(X + Y)}), dp;
poly xi = {pol(X, 's')}; poly eta = {pol(Y, 's')};
poly E = eta^2 - xi^3 - ({pol(A, 's')})*xi - ({pol(B, 's')});
matrix C = coeffs(E, s); ideal I = C[1..nrows(C),1];
write(":w {S}/k3.polys", "{",".join(X + Y)}"); write(":a {S}/k3.polys", string(I)); quit;'''
subprocess.run(['Singular', '-q'], input=code, capture_output=True, text=True)
vs, polys = open(f'{S}/k3.polys').read().split('\n', 1)
ps = [q for q in polys.replace('\n', '').split(',') if q.strip() and q.strip() != '0']
open(f'{S}/k3.ms', 'w').write(vs.strip() + f"\n{p}\n" + ",\n".join(ps) + "\n")
t0 = time.time()
subprocess.run(['msolve', '-t', '1', '-f', f'{S}/k3.ms', '-o', f'{S}/k3.msout'], capture_output=True, text=True)
out = open(f'{S}/k3.msout').read().strip()
if out.startswith('[-1]'): verdict = 'no sections of height 4'
elif out.startswith('[1'): verdict = 'positive-dimensional (?)'
else:
    import re
    m = re.match(r'\[0, \[\d+,\s*(\d+),\s*(\d+)', out.replace('\n', ' '))
    verdict = f'zero-dimensional: {m.group(2) if m else out[:120]} solutions (degree of the eliminant)'
print(f"p={p} (v0,v1)=({a0},{a1}) t=1: {len(ps)} equations, {len(X) + len(Y)} unknowns (deg xi <= {dx}) -> {verdict} [{time.time()-t0:.0f}s]")

# (1) Fix g2 = al*S, g3 = be*T so that Delta = g2^3 - 27 g3^2 vanishes on singular cubics.
# (2) Check that the residue omega = [Omega/U] of a general plane cubic satisfies the pulled-back
#     Weierstrass Gauss-Manin system, by an independent Griffiths-Dwork computation mod p:
#     d/du_alpha omega = -div(l) omega - lam [Hess Omega/U^2]  where  u^alpha = sum l_k dU/dx_k + lam Hess.
import sympy as sp, pickle, random
from flint import nmod_mat, nmod
inv = pickle.load(open('invariants.pkl', 'rb')); S, T = inv['S'], inv['T']
G = pickle.load(open('gm_weierstrass.pkl', 'rb')); G2, G3 = G['G2'], G['G3']
x, y, z, g2, g3 = sp.symbols('x y z g2 g3')
mons = [(i, j, 3-i-j) for i in range(4) for j in range(4-i)]
usym = {m: sp.Symbol('u%d%d%d' % m) for m in mons}
random.seed(1)
# (1) singular cubics: node at [0:0:1] <=> coefficients of z^3, x z^2, y z^2 vanish
ratios = set()
for _ in range(3):
    val = {usym[m]: (0 if m in [(0,0,3), (1,0,2), (0,1,2)] else random.randint(-9, 9)) for m in mons}
    ratios.add(sp.nsimplify(T.subs(val)**2 / S.subs(val)**3))
print('T^2/S^3 on singular cubics:', ratios)
r = ratios.pop(); al = be = 27*r                      # al^3/(27 be^2) = r
print('normalization: g2 = %s * S, g3 = %s * T' % (al, be))
# (2) Griffiths-Dwork vs pullback, mod p
p = 2**31 - 1
gS = {m: sp.diff(S, usym[m]) for m in mons}; gT = {m: sp.diff(T, usym[m]) for m in mons}
def ev(e, val): return int(sp.Integer(sp.Rational(e.subs(val)).p) * pow(int(sp.Rational(e.subs(val)).q), -1, p)) % p
for trial in range(2):
    val = {usym[m]: random.randint(1, 10**6) for m in mons}
    U = sum(val[usym[m]]*x**m[0]*y**m[1]*z**m[2] for m in mons)
    X = (x, y, z); dU = [sp.diff(U, v) for v in X]
    Hs = sp.Matrix(3, 3, lambda i, j: sp.diff(U, X[i], X[j])).det()
    cols = [sp.expand(X[j]*dU[k]) for j in range(3) for k in range(3)] + [sp.expand(Hs)]
    def vec(P): pp = sp.Poly(P, x, y, z); return [pp.coeff_monomial(x**m[0]*y**m[1]*z**m[2]) for m in mons]
    M = nmod_mat([[int(vec(c)[i]) % p for c in cols] for i in range(10)], p)
    Minv = M.inv()
    s, t_ = ev(S, val), ev(T, val)
    G2v = G2.subs({g2: al*s, g3: be*t_}); G3v = G3.subs({g2: al*s, g3: be*t_})
    G2v = [[int(sp.Rational(G2v[i, j]).p * pow(int(sp.Rational(G2v[i, j]).q), -1, p)) % p for j in range(2)] for i in range(2)] if False else None
    # evaluate G's mod p directly
    def evG(Gm):
        out = [[0, 0], [0, 0]]
        for i in range(2):
            for j in range(2):
                num, den = sp.fraction(sp.together(Gm[i, j]))
                nv = sp.Poly(num, g2, g3); dv = sp.Poly(den, g2, g3)
                f = lambda P: sum(int(c % p if c.q == 1 else c.p*pow(int(c.q), -1, p)) * pow(al*s % p if False else (int(al.p*pow(int(al.q), -1, p))*s) % p, e[0], p) * pow((int(be.p*pow(int(be.q), -1, p))*t_) % p, e[1], p) for e, c in zip(P.monoms(), P.coeffs())) % p
                out[i][j] = f(nv) * pow(f(dv), -1, p) % p
        return out
    G2m, G3m = evG(G2), evG(G3)
    alp = int(al.p*pow(int(al.q), -1, p)) % p; bep = int(be.p*pow(int(be.q), -1, p)) % p
    rows = []
    for m in mons:
        sol = Minv * nmod_mat([[int(v) % p] for v in vec(x**m[0]*y**m[1]*z**m[2])], p)
        l = [int(sol[i, 0]) for i in range(10)]       # l[3j+k]: coefficient of x_j dU/dx_k
        div = (l[0] + l[4] + l[8]) % p                # sum_k d/dx_k (sum_j l_jk x_j)
        A, B = -div % p, -l[9] % p
        d2, d3 = alp*ev(gS[m], val) % p, bep*ev(gT[m], val) % p
        Ap = (d2*G2m[0][0] + d3*G3m[0][0]) % p; Bp = (d2*G2m[0][1] + d3*G3m[0][1]) % p
        rows.append((Bp*pow(B, -1, p) % p, (Ap - A)*pow(B, -1, p) % p))
    print('trial', trial, ': B\'/B constant:', len({r_[0] for r_ in rows}) == 1, ' (A\'-A)/B constant:', len({r_[1] for r_ in rows}) == 1)

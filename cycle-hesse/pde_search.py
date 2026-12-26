"""Bounded search for a Gauss-Manin primitive on the cycle-hesse cubic fibration.

Base W = A^3 with coordinates (b, c1, c2) = (v0^2, v1/v0, v2/v0), v_i = Y_i/X_i (quotient by v -> -v).
Fibre: the plane cubic  U = (1+b^3) x^3 + (1+c1^6 b^3) y^3 + (1+c2^6 b^3) z^3
                            + (c1 b/2) x^2 y + (c1 c2 b/2) y^2 z + (c2 b/2) z^2 x + t xyz.
E = rank-2 Gauss-Manin bundle, basis e1 = omega = [Omega/U] (= const * dx/y), e2 = [x dx/y] on the
Jacobian  y^2 = 4x^3 - g2 x - g3,  g2 = 27 S, g3 = 27 T  (S, T = Aronhold invariants; validate_gm.py).

Target (fourfold residue of A Omega/F^2, up to a constant):  b (1+c1+c2) nabla_t(e1) db dc1 dc2.
It is supported on pi^{-1}(Sigma) if  target = sum_i nabla_{d_i} beta_i  with beta_i in E over W - Sigma.
Ansatz: beta_i = sum_j sum_{mono, h} x * mono * h * e_j  (Laurent monomials in b, c1, c2 times
optional extra factors h in {1, 1/Delta, 1/(1+c1+c2), ...}).  The identity of rational functions is
tested at random points mod p (Schwartz-Zippel); consistency = rank(A) == rank([A | tau]).
"""
import argparse, pickle, random, time, itertools
import numpy as np
import sympy as sp
from flint import nmod_mat

P = 2**31 - 1
inv = pickle.load(open('invariants.pkl', 'rb'))
G = pickle.load(open('gm_weierstrass.pkl', 'rb'))
CO = sp.symbols('a b c d e f m')
K2, K3 = 27*inv['l4'], 27*inv['l6']                 # g2 = 27 S = 27*(-48) s4, g3 = 27*(-216) s6

def poly_ev(expr):
    """compile a polynomial in a..m to (monomials, coeffs mod P) plus its gradient."""
    def comp(e):
        pp = sp.Poly(sp.expand(e), *CO)
        return [(mon, int(sp.Rational(c).p * pow(int(sp.Rational(c).q), -1, P)) % P) for mon, c in zip(pp.monoms(), pp.coeffs())]
    return comp(expr), [comp(sp.diff(expr, s)) for s in CO]
S4, dS4 = poly_ev(inv['s4']); S6, dS6 = poly_ev(inv['s6'])
def run(terms, vals):
    tot = 0
    for mon, c in terms:
        v = c
        for k, ex in enumerate(mon):
            if ex: v = v * pow(vals[k], ex, P) % P
        tot += v
    return tot % P
g2s, g3s = sp.symbols('g2 g3')
def gm_terms(Gm):
    out = []
    for i in range(2):
        row = []
        for j in range(2):
            num, den = sp.fraction(sp.together(Gm[i, j]))
            # every entry has denominator a constant times Delta = g2^3 - 27 g3^2
            q = sp.cancel(den / (g2s**3 - 27*g3s**2)); assert q.is_number
            pn = sp.Poly(num / q, g2s, g3s)
            row.append([(mon, int(sp.Rational(c).p * pow(int(sp.Rational(c).q), -1, P)) % P) for mon, c in zip(pn.monoms(), pn.coeffs())])
        out.append(row)
    return out
G2T, G3T = gm_terms(G['G2']), gm_terms(G['G3'])
def evg(terms, g2, g3): return sum(c * pow(g2, m[0], P) * pow(g3, m[1], P) for m, c in terms) % P

def point_data(b, c1, c2, t):
    """coefficients, Gamma_i (i = b, c1, c2, t), Delta and its gradient at a point."""
    i2 = pow(2, -1, P)
    co = [(1 + b**3) % P, (1 + pow(c1, 6, P)*b**3) % P, (1 + pow(c2, 6, P)*b**3) % P,
          c1*b*i2 % P, c1*c2 % P*b % P*i2 % P, c2*b*i2 % P, t % P]
    # Jacobian d co / d(b, c1, c2, t): 7 x 4
    J = [[3*b*b % P, 0, 0, 0],
         [3*pow(c1, 6, P)*b*b % P, 6*pow(c1, 5, P)*pow(b, 3, P) % P, 0, 0],
         [3*pow(c2, 6, P)*b*b % P, 0, 6*pow(c2, 5, P)*pow(b, 3, P) % P, 0],
         [c1*i2 % P, b*i2 % P, 0, 0],
         [c1*c2*i2 % P, c2*b*i2 % P, c1*b*i2 % P, 0],
         [c2*i2 % P, 0, b*i2 % P, 0],
         [0, 0, 0, 1]]
    s4, s6 = run(S4, co), run(S6, co)
    gs4 = [run(t_, co) for t_ in dS4]; gs6 = [run(t_, co) for t_ in dS6]
    g2, g3 = K2*s4 % P, K3*s6 % P
    dg2 = [K2*sum(gs4[k]*J[k][i] for k in range(7)) % P for i in range(4)]
    dg3 = [K3*sum(gs6[k]*J[k][i] for k in range(7)) % P for i in range(4)]
    D = (pow(g2, 3, P) - 27*g3*g3) % P
    dD = [(3*g2*g2 % P * dg2[i] - 54*g3*dg3[i]) % P for i in range(4)]
    Dinv = pow(D, -1, P)
    G2v = [[evg(G2T[i][j], g2, g3)*Dinv % P for j in range(2)] for i in range(2)]
    G3v = [[evg(G3T[i][j], g2, g3)*Dinv % P for j in range(2)] for i in range(2)]
    Gam = [[[(dg2[k]*G2v[i][j] + dg3[k]*G3v[i][j]) % P for j in range(2)] for i in range(2)] for k in range(4)]
    return Gam, D, dD

FACTORS = {   # name -> (value, gradient in b, c1, c2) at a point; used as extra multiplicative factor h
    'one':  lambda b, c1, c2, D, dD: (1, [0, 0, 0]),
    'iDelta': lambda b, c1, c2, D, dD: (pow(D, -1, P), [(-dD[i]*pow(D, -2, P)) % P for i in range(3)]),
    'iL':   lambda b, c1, c2, D, dD: (pow(1+c1+c2, -1, P), [0] + [(-pow(1+c1+c2, -2, P)) % P]*2),
}

def build_unknowns(args, r):
    """slot b: b-exponents == r+1 mod 3, slots c: == r mod 3 (mu_3 character of a source b^r)."""
    unk = []
    for slot in range(3):
        cong = (r + 1) % 3 if slot == 0 else r % 3
        for comp in range(2):
            for k in range(args.bmin, args.bmax + 1):
                if k % 3 != cong: continue
                for l in range(args.cmin, args.cmax + 1):
                    for n in range(args.cmin, args.cmax + 1):
                        if l + n > args.ctot: continue
                        for h in args.factors:
                            unk.append((slot, comp, k, l, n, h))
    return unk

def rows_at(pt, t, unk, target):
    b, c1, c2 = pt
    Gam, D, dD = point_data(b, c1, c2, t)
    E = np.array([u[2:5] for u in unk], dtype=np.int64)
    slot = np.array([u[0] for u in unk]); comp = np.array([u[1] for u in unk])
    base = np.array([b, c1, c2], dtype=object)
    vals = np.ones(len(unk), dtype=np.int64)
    for v in range(3):
        x = int(base[v]); xi = pow(x, -1, P)
        lo, hi = int(E[:, v].min()), int(E[:, v].max())
        tab = {e: (pow(x, e, P) if e >= 0 else pow(xi, -e, P)) for e in range(lo, hi + 1)}
        vals = vals * np.array([tab[e] for e in E[:, v]], dtype=np.int64) % P
    hv = {}; 
    for h in set(u[5] for u in unk): hv[h] = FACTORS[h](b, c1, c2, D, dD)
    hval = np.array([hv[u[5]][0] for u in unk], dtype=np.int64)
    hgrad = np.array([hv[u[5]][1][u[0]] for u in unk], dtype=np.int64)
    # d/d slot of (mono * h) = (e_slot / x_slot) mono h + mono dh
    xs = np.array([b, c1, c2], dtype=np.int64)[slot]
    xsi = np.array([pow(int(v), -1, P) for v in xs], dtype=np.int64)
    es = E[np.arange(len(unk)), slot] % P
    phi = vals * hval % P
    dphi = (es * vals % P * xsi % P * hval + vals * hgrad) % P
    g = np.array([[[Gam[s][i][j] for j in range(2)] for i in range(2)] for s in range(3)], dtype=np.int64)
    # row for e1 coefficient: comp 0 -> dphi + phi*G[s][0][0]; comp 1 -> phi*G[s][1][0]
    r1 = np.where(comp == 0, (dphi + phi * g[slot, 0, 0]) % P, phi * g[slot, 1, 0] % P)
    r2 = np.where(comp == 1, (dphi + phi * g[slot, 1, 1]) % P, phi * g[slot, 0, 1] % P)
    L = (1 + c1 + c2) % P
    if target == 'T':
        tau = (b*L % P * Gam[3][0][0] % P, b*L % P * Gam[3][0][1] % P)
    elif target == 's':
        tau = (b*L % P, 0)
    elif target == 'inv':
        tau = (b*b % P, 0)
    else:
        tau = None
    return r1, r2, tau

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--target', default='T', choices=['T', 's', 'inv', 'control'])
    ap.add_argument('--t', default='1', help="value of t, or 'rand'")
    ap.add_argument('--bmin', type=int, default=0); ap.add_argument('--bmax', type=int, default=6)
    ap.add_argument('--cmin', type=int, default=0); ap.add_argument('--cmax', type=int, default=6)
    ap.add_argument('--ctot', type=int, default=8)
    ap.add_argument('--factors', default='one')
    ap.add_argument("--seed", type=int, default=0); ap.add_argument("--oversample", type=float, default=1.0)
    args = ap.parse_args(); args.factors = args.factors.split(',')
    random.seed(args.seed)
    t = random.randrange(2, P) if args.t == 'rand' else int(args.t)
    r = {'T': 1, 's': 1, 'inv': 2, 'control': 1}[args.target]
    unk = build_unknowns(args, r); n = len(unk)
    npts = int(n * args.oversample) // 2 + 40
    t0 = time.time(); R = []; tau = []
    for _ in range(npts):
        pt = [random.randrange(2, P) for _ in range(3)]
        r1, r2, tv = rows_at(pt, t, unk, args.target)
        R.append(r1); R.append(r2); tau.extend(tv if tv else [0, 0])
    A = np.array(R, dtype=np.int64)
    if args.target == 'control':   # tau = A x for a random x: must be consistent
        xr = np.array([random.randrange(P) for _ in range(n)], dtype=object)
        tau = list((A.astype(object).dot(xr)) % P)
    t1 = time.time()
    M = nmod_mat(A.tolist(), P)
    rA = M.rank()
    Mb = nmod_mat(np.hstack([A, np.array(tau, dtype=np.int64).reshape(-1, 1)]).tolist(), P)
    rB = Mb.rank()
    t2 = time.time()
    print(f"target={args.target} t={args.t} unknowns={n} rows={len(R)} rank(A)={rA} rank(A|tau)={rB} "
          f"-> {'PRIMITIVE FOUND (consistent)' if rA == rB else 'no primitive in this ansatz'}  "
          f"[build {t1-t0:.0f}s, rank {t2-t1:.0f}s]", flush=True)

if __name__ == '__main__':
    main()

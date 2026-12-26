"""Two-variable reduction of the cycle-hesse support PDE.

Question (pde_search.py):  tau = nabla_b beta_b + nabla_c1 beta_1 + nabla_c2 beta_2  on W - Sigma.
Here beta_1, beta_2 are a bounded ansatz (polynomial in b, Laurent in c, optionally divided by
Delta_W), and beta_b is left completely free (any poles along Delta_W and at b = infinity):
the remainder rho = tau - nabla_c1 beta_1 - nabla_c2 beta_2 must vanish in
V_c = H^1(A^1_b - Delta_c, E), the Gauss-Manin system of the elliptic surface S_c over the b-line.
That is a 1-variable condition, imposed at random numeric points c = (c1, c2) mod p: at each point
we compute the left kernel P_c of the space of b-exact forms, and require P_c rho = 0.
Pole orders: E has unipotent local monodromy at Delta_c (residue N nilpotent), so a form with
pole order <= L along Delta_c is b-exact iff it is nabla_b of something with pole order <= L-1.
"""
import argparse, random, time, sys, pickle
import numpy as np, sympy as sp
from flint import nmod_poly, nmod_mat
import pde_search as ps
P = ps.P

b_, c1_, c2_, t_ = sp.symbols('b c1 c2 t')
_inv = pickle.load(open('invariants.pkl', 'rb'))
_a, _bb, _c, _d, _e, _f, _m = sp.symbols('a b c d e f m')
_co = {_a: 1+b_**3, _bb: 1+c1_**6*b_**3, _c: 1+c2_**6*b_**3, _d: c1_*b_/2, _e: c1_*c2_*b_/2, _f: c2_*b_/2, _m: t_}
def _terms(e):
    pp = sp.Poly(sp.expand(e.subs(_co, simultaneous=True)), b_, c1_, c2_, t_)
    return [(mon, int(sp.Rational(c).p * pow(int(sp.Rational(c).q), -1, P)) % P) for mon, c in zip(pp.monoms(), pp.coeffs())]
S4T, S6T = _terms(_inv['s4']), _terms(_inv['s6'])
# derivative in the x^3 coefficient a (cycle-three's first-variation direction)
S4aT, S6aT = _terms(sp.diff(_inv['s4'], _a)), _terms(sp.diff(_inv['s6'], _a))

def bpolys(terms, c1, c2, t):
    """b-polynomials of the function and of its c1, c2, t derivatives at the point."""
    out = [dict() for _ in range(4)]
    for (i, j, k, l), cf in terms:
        base = cf
        vals = [base * pow(c1, j, P) % P * pow(c2, k, P) % P * pow(t, l, P) % P,
                base * j * pow(c1, j-1, P) % P * pow(c2, k, P) % P * pow(t, l, P) % P if j else 0,
                base * k * pow(c1, j, P) % P * pow(c2, k-1, P) % P * pow(t, l, P) % P if k else 0,
                base * l * pow(c1, j, P) % P * pow(c2, k, P) % P * pow(t, l-1, P) % P if l else 0]
        for r in range(4): out[r][i] = (out[r].get(i, 0) + vals[r]) % P
    return [nmod_poly([d.get(i, 0) for i in range(max(d) + 1)] if d else [0], P) for d in out]

def gnum(terms, g2, g3):
    tot = nmod_poly([0], P)
    for (a, bb), cf in terms: tot += cf * g2**a * g3**bb
    return tot

class Point:
    def __init__(self, c1, c2, t):
        s4 = bpolys(S4T, c1, c2, t); s6 = bpolys(S6T, c1, c2, t)
        g2 = [int(ps.K2) % P * q for q in s4]; g3 = [int(ps.K3) % P * q for q in s6]   # value, d/dc1, d/dc2, d/dt
        self.D = g2[0]**3 - 27*g3[0]**2
        self.dD = [3*g2[0]**2*g2[r] - 54*g3[0]*g3[r] for r in (1, 2, 3)]
        G2n = [[gnum(ps.G2T[i][j], g2[0], g3[0]) for j in range(2)] for i in range(2)]
        G3n = [[gnum(ps.G3T[i][j], g2[0], g3[0]) for j in range(2)] for i in range(2)]
        def A(dg2, dg3): return [[dg2*G2n[i][j] + dg3*G3n[i][j] for j in range(2)] for i in range(2)]
        self.Ab = A(g2[0].derivative(), g3[0].derivative())
        self.Ac = [A(g2[1], g3[1]), A(g2[2], g3[2])]
        self.At = A(g2[3], g3[3])
        ga2 = int(ps.K2) % P * bpolys(S4aT, c1, c2, t)[0]; ga3 = int(ps.K3) % P * bpolys(S6aT, c1, c2, t)[0]
        self.Aa = A(ga2, ga3)

def vec(pair, M):
    v = np.zeros(2*(M+1), dtype=np.int64)
    for j in range(2):
        cf = [int(x) for x in pair[j].coeffs()]
        assert len(cf) <= M+1, (len(cf), M)
        v[j*(M+1): j*(M+1)+len(cf)] = cf
    return v

def shift(n): return nmod_poly([0]*n + [1], P)
ZERO = nmod_poly([0], P)

def exact_kernel(pt, L, H, M):
    """rows annihilating all nabla_b(b^n e_j / Delta^(L-1)), n <= H, in level-L numerator space."""
    D, Dp = pt.D, pt.D.derivative()
    cols = []
    for j in range(2):
        for n in range(H+1):
            bn = shift(n); dbn = n*shift(n-1) if n else ZERO
            pair = [ZERO, ZERO]
            pair[j] = pair[j] + dbn*D - (L-1)*bn*Dp
            for k in range(2): pair[k] = pair[k] + bn*pt.Ab[j][k]
            cols.append(vec(pair, M))
    C = nmod_mat(np.array(cols).tolist(), P)          # rows = generators
    X, nul = C.nullspace()                            # C v = 0  <=>  v annihilates every generator
    K = np.array(X.tolist(), dtype=np.int64)[:, :nul].T
    return K

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--target', default='T', choices=['T', 's', 'inv', 'control', 'c3'])
    ap.add_argument('--t', default='1')
    ap.add_argument('--bmax', type=int, default=12)
    ap.add_argument('--cmin', type=int, default=0); ap.add_argument('--cmax', type=int, default=4)
    ap.add_argument('--ctot', type=int, default=4)
    ap.add_argument('--factors', default='one')           # one, iDelta, iL
    ap.add_argument('--margin', type=int, default=12)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--oversample', type=float, default=1.3)
    args = ap.parse_args(); facs = args.factors.split(',')
    random.seed(args.seed)
    t = random.randrange(2, P) if args.t == 'rand' else int(args.t) % P
    r = {'T': 1, 's': 1, 'inv': 2, 'control': 1, 'c3': 2}[args.target]
    L = 2 if 'iDelta' in facs else 1
    cmons = [(l, k) for l in range(args.cmin, args.cmax+1) for k in range(args.cmin, args.cmax+1) if l + k <= args.ctot]
    # unknown = (slot i in {0:c1, 1:c2}, comp j, b-exponent n, c-monomial, factor)
    blocks = [(i, j, n, f) for i in range(2) for j in range(2) for n in range(args.bmax+1) if n % 3 == r % 3 for f in facs]
    nunk = len(blocks)*len(cmons)
    Mtest = args.bmax + 36*L + 1
    H = Mtest - 35 + args.margin; M = H + 36*(L-1) + 36
    print(f"target={args.target} t={args.t} level={L} unknowns={nunk} (blocks {len(blocks)} x c-monomials {len(cmons)}), "
          f"form degree <= {Mtest}, generators deg <= {H}", flush=True)
    rows, rhs = [], []
    t0 = time.time(); npt = 0
    xr = None
    while len(rows) < args.oversample*nunk + 40:
        c1, c2 = random.randrange(2, P), random.randrange(2, P)
        pt = Point(c1, c2, t); K = exact_kernel(pt, L, H, M); npt += 1
        D = pt.D
        Lc = (1 + c1 + c2) % P
        # target numerator at level L
        DL1 = D**(L-1)
        if args.target == 'T':   tp = [shift(1)*Lc*pt.At[0][k]*DL1 for k in range(2)]
        elif args.target == 's': tp = [shift(1)*Lc*D**L, ZERO]
        elif args.target == 'inv': tp = [shift(2)*D**L, ZERO]
        elif args.target == 'c3': tp = [shift(2)*pt.Aa[0][k]*DL1 for k in range(2)]   # cycle-three: b^2 nabla_a e1
        else: tp = [ZERO, ZERO]
        tv = K.dot(vec(tp, M)) % P
        cols = []
        for (i, j, n, f) in blocks:
            bn = shift(n)
            Ai = pt.Ac[i]
            # nabla_ci (m(c) b^n e_j h) at level L, as  dm * X + m * Y
            if f in ('one', 'iL'):
                Xp = [ZERO, ZERO]; Xp[j] = bn*D**L
                Yp = [bn*Ai[j][k]*DL1 for k in range(2)]
            else:   # iDelta: m b^n e_j / Delta
                Xp = [ZERO, ZERO]; Xp[j] = bn*D
                Yp = [bn*Ai[j][k] for k in range(2)]; Yp[j] = Yp[j] - bn*pt.dD[i]
            X = K.dot(vec(Xp, M)) % P; Y = K.dot(vec(Yp, M)) % P
            for (l, k) in cmons:
                m = pow(c1, l, P) * pow(c2, k, P) % P if l >= 0 and k >= 0 else pow(c1, l % (P-1), P) * pow(c2, k % (P-1), P) % P
                ex = (l, k)[i]; ci = (c1, c2)[i]
                dm = ex * m % P * pow(ci, P-2, P) % P
                if f == 'iL':     # m / (1+c1+c2)
                    iLc = pow(Lc, P-2, P); dm = (dm*iLc - m*iLc*iLc) % P; m = m*iLc % P
                cols.append((dm*X + m*Y) % P)
        Bm = np.array(cols).T                         # rows x nunk
        keep = np.any(Bm != 0, axis=1) | (tv != 0)
        rows.extend(Bm[keep].tolist()); rhs.extend(tv[keep].tolist())
        if npt == 1:
            print(f"  point 1: dim of level-{L} quotient = {K.shape[0]}, rows in this character = {int(keep.sum())}, "
                  f"target nonzero in V_c: {bool(np.any(tv != 0))}", flush=True)
    A = np.array(rows, dtype=np.int64)
    if args.target == 'control':
        xr = np.array([random.randrange(P) for _ in range(nunk)], dtype=object)
        rhs = list(A.astype(object).dot(xr) % P)
    t1 = time.time()
    rA = nmod_mat(A.tolist(), P).rank()
    rB = nmod_mat(np.hstack([A, np.array(rhs, dtype=np.int64).reshape(-1, 1)]).tolist(), P).rank()
    print(f"  points={npt} rows={len(rows)} rank(A)={rA} rank(A|tau)={rB} -> "
          f"{'PRIMITIVE FOUND (consistent)' if rA == rB else 'no primitive in this ansatz'}  [build {t1-t0:.0f}s, rank {time.time()-t1:.0f}s]", flush=True)

if __name__ == '__main__':
    main()

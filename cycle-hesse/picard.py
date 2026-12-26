"""Upper bound for the Picard number of the surface fibres S_c in the target's character.

J_c : y^2 = 4x^3 - g2(T) x - g3(T),  T = b^3  (Jacobian of the cubic fibration of S_c over the b-line;
same H^2 and same Picard number as S_c). The symmetry sigma: b -> eps b (x, y fixed) splits
H^2 = V_1 (10-dim; from the rational elliptic surface J_c/sigma) + V_eps (12) + V_eps^2 (12).

Lefschetz for Frob^k o sigma^j on the smooth surface J_c over F_p (p = 1 mod 3) gives
Tr(F^k sigma^j | H^2) = #Fix - 1 - p^{2k}, with
#Fix = N(T=0) + N(T=inf) + 3 * sum_{tau in F_q^*, chi3(tau) = eps^{-j}} N(tau)
(the 3 cube roots b of tau all have b^{q-1} = chi3(tau)). Eigen-traces follow by averaging over j.
Normalized eigenvalues beta = alpha/p on V_eps give Q(T) in Q(eps)[T] (degree 12) from the traces
for k = 1..6 and the functional equation  conj(q_m) = q_{12-m} / q_0  (|beta| = 1), q_0 = q_6/conj(q_6).
rho(V_eps over F_p-bar) <= number of roots of unity among the beta (unconditional), and
rho_chi(general c, char 0) <= that bound (specialization), for any c with good reduction.
"""
import sys, random, argparse
import sympy as sp
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
import reduce2 as r2

GP = r'''
cnt(A, B, q) = {
  my(D = 4*A^3 + 27*B^2);
  if (D != 0, return(ellcard(ellinit([A, B]))));
  if (A == 0, return(q + 1));                 \\ cusp
  my(x0 = -3*B/(2*A));                        \\ node at x0, other root -2 x0
  return(q + 1 - if(issquare(3*x0), 1, -1));
}
fibre(c2, c3, tau, q) = cnt(-subst(c2, 'T, tau)/4, -subst(c3, 'T, tau)/4, q);
sums(p, k, c2, c3, epsp) = {
  my(q = p^k, g = ffprimroot(ffgen(p^k, 'a)), e, mul, S = [0, 0, 0], tau, one, g2, g3);
  one = g^0; g2 = c2*one; g3 = c3*one;
  e = g^((q-1)/3); mul = if(e == epsp*one, 1, if(e == epsp^2*one, 2, error("eps")));
  my(o, j, m, ok);
  for (i = 0, q - 2,
    j = i; o = 1; ok = 1;
    for (r = 1, k - 1, j = (j*p) % (q - 1); if (j < i, ok = 0; break); if (j == i, break); o++);
    if (ok, S[(mul*i) % 3 + 1] += o * fibre(g2, g3, g^i, q)));
  my(N0 = fibre(g2, g3, 0*one, q),
     Ninf = cnt(-polcoef(c2, 4, 'T)*one/4, -polcoef(c3, 6, 'T)*one/4, q));
  return([N0, Ninf, S[1], S[2], S[3]]);
}
'''
import os, tempfile
_gpf = os.path.join(tempfile.mkdtemp(), 'picard.gp'); open(_gpf, 'w').write(GP); pari(f'read("{_gpf}")')

def tpolys(p, c1, c2, t):
    r2.P = p; r2.ps.P = p
    S4T, S6T = r2._terms(r2._inv['s4']), r2._terms(r2._inv['s6'])
    s4 = r2.bpolys(S4T, c1, c2, t)[0]; s6 = r2.bpolys(S6T, c1, c2, t)[0]
    g2 = [int(x) for x in ((-1296) % p * s4).coeffs()]; g3 = [int(x) for x in ((-5832) % p * s6).coeffs()]
    assert all(v == 0 for i, v in enumerate(g2) if i % 3) and all(v == 0 for i, v in enumerate(g3) if i % 3)
    return [g2[i] for i in range(0, len(g2), 3)], [g3[i] for i in range(0, len(g3), 3)]

def good(p, G2, G3):
    T = sp.Symbol('T')
    g2 = sp.Poly(list(reversed(G2)), T, modulus=p); g3 = sp.Poly(list(reversed(G3)), T, modulus=p)
    D = sp.Poly(g2.as_expr()**3 - 27*g3.as_expr()**2, T, modulus=p)
    ok = (len(G3) == 7 and G3[6] % p != 0 and D.degree() == 12 and D.eval(0) % p != 0
          and sp.gcd(D, D.diff(T)).degree() == 0 and sp.gcd(g2, g3).degree() == 0)
    return ok

w = sp.Symbol('w')   # eps, w^2 + w + 1 = 0
def red(e): return sp.rem(sp.expand(e), w**2 + w + 1, w)
def conj(e): return red(sp.expand(e).subs(w, w**2))
def inv(e):
    e = red(e); n = red(e*conj(e)); assert n.is_number; return red(conj(e)/n)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--p', type=int, default=7); ap.add_argument('--t', type=int, default=1)
    ap.add_argument('--c', type=int, nargs=2, default=None); ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--kmax', type=int, default=6)
    a = ap.parse_args(); p = a.p; assert p % 3 == 1
    random.seed(a.seed)
    while True:
        c1, c2 = a.c if a.c else (random.randrange(1, p), random.randrange(1, p))
        G2, G3 = tpolys(p, c1, c2, a.t % p)
        if good(p, G2, G3): break
        assert not a.c, 'bad reduction at the given c'
    epsp = next(x for x in range(2, p) if pow(x, 3, p) == 1)
    print(f"p={p} t={a.t} c=({c1},{c2}) g2={G2} g3={G3} eps_p={epsp}", flush=True)
    c2p = pari(f"Mod(1,{p})*Pol({list(reversed(G2))}, 'T)"); c3p = pari(f"Mod(1,{p})*Pol({list(reversed(G3))}, 'T)")
    s = {lam: [] for lam in (0, 1, 2)}
    for k in range(1, a.kmax + 1):
        N0, Ninf, S0, S1, S2 = [int(v) for v in pari("sums")(p, k, c2p, c3p, pari(f"Mod({epsp},{p})"))]
        q = p**k; Sm = [S0, S1, S2]
        Tj = [N0 + Ninf + 3*Sm[(-j) % 3] - 1 - q*q for j in range(3)]
        for lam in (0, 1, 2):     # eigenvalue eps^lam of sigma
            tr = sp.Rational(1, 3)*sum(w**((-lam*j) % 3) * Tj[j] for j in range(3))
            s[lam].append(red(tr / q))
        print(f"  k={k}: N0={N0} Ninf={Ninf} S={Sm}  Tr(F^k|V_1)/p^k={s[0][-1]}  Tr(F^k|V_eps)/p^k={s[1][-1]}", flush=True)
    # invariant part: 10 normalized eigenvalues, all roots of unity expected (rational elliptic surface)
    for lam, dim in ((0, 10), (1, 12)):
        e = [sp.Integer(1)]
        for k in range(1, a.kmax + 1):       # Newton: k e_k = sum_{i=1}^k (-1)^{i-1} e_{k-i} s_i
            e.append(red(sum((-1)**(i-1) * e[k-i] * s[lam][i-1] for i in range(1, k+1)) / k))
        # Q(T) = sum_m q_m T^m, q_{dim-k} = (-1)^k e_k
        qd = {dim - k: red((-1)**k * e[k]) for k in range(len(e))}
        half = dim // 2
        if a.kmax < half: print('  need more k'); continue
        q0 = red(qd[half] * inv(conj(qd[half]))) if red(qd[half]) != 0 else None
        if q0 is None: print(f'  V_{lam}: middle coefficient vanishes; need k up to {dim}'); continue
        for m in range(half):
            qd[m] = red(conj(qd[dim - m]) * q0)
        T = sp.Symbol('T')
        Q = sum(qd[m] * T**m for m in range(dim + 1))
        R = sp.Poly(red(sp.expand(Q * conj(Q))).as_expr() if False else sp.expand(sp.expand(Q)*sp.expand(Q.subs(w, w**2))), T)
        R = sp.Poly(sp.rem(sp.expand(R.as_expr()), w**2 + w + 1, w), T)
        assert all(cf.is_rational for cf in R.all_coeffs()), 'R not rational: inconsistent data'
        fl = sp.factor_list(R.as_expr())
        cyc = sum(sp.degree(f, T)*mult for f, mult in fl[1]
                  if all(sp.Abs(r) == 1 for r in [1]) and sp.Poly(f, T).is_cyclotomic)
        print(f"  V_{lam} (+ conjugate): degree {R.degree()}, factors: "
              f"{[(sp.factor(f) if sp.degree(f, T) <= 4 else 'deg %d' % sp.degree(f, T), m_) for f, m_ in fl[1]]}")
        print(f"  => roots of unity among normalized eigenvalues on V_{lam} + conj: {cyc}"
              + (f"  ->  rho_chi(F_p-bar) <= {cyc//2}" if lam == 1 else ""), flush=True)

if __name__ == '__main__':
    main()

"""Artin-Tate: #Br * |disc NS(J_c / F_Q)| = Q^2 * prod_{transcendental beta} (1 - beta^N),  Q = p^N,
when N makes every algebraic class F_Q-rational (alpha(J_c) = chi(O) - 1 + dim Pic^0 = 3 - 1 + 0 = 2).
The transcendental beta are the non-root-of-unity normalized eigenvalues on V_eps + V_eps^2 (22 of them
when rho_chi(F_p-bar) = 1); V_1 is entirely algebraic. Uses the traces logged by picard.py."""
import sys, re, sympy as sp
sys.argv, files = sys.argv[:1], sys.argv[1:]
w, T = sp.symbols('w T')
def red(e): return sp.rem(sp.expand(e), w**2 + w + 1, w)
def conj(e): return red(sp.expand(e).subs(w, w**2))
def inv(e): e = red(e); n = red(e*conj(e)); return red(conj(e)/n)
def Rpoly(txt):
    s = [red(sp.sympify(m)) for m in re.findall(r'Tr\(F\^k\|V_eps\)/p\^k=(.*)$', txt, re.M)][:6]
    e = [sp.Integer(1)]
    for k in range(1, 7): e.append(red(sum((-1)**(i-1)*e[k-i]*s[i-1] for i in range(1, k+1))/k))
    q = {12-k: red((-1)**k*e[k]) for k in range(7)}; q0 = red(q[6]*inv(conj(q[6])))
    for m in range(6): q[m] = red(conj(q[12-m])*q0)
    Q = sum(q[m]*T**m for m in range(13))
    return sp.Poly(sp.rem(sp.expand(Q*Q.subs(w, w**2)), w**2+w+1, w), T)
for fn_N in files:
    fn, Ns = fn_N.split(':'); Ns = [int(x) for x in Ns.split(',')]
    txt = open(fn).read(); head = re.search(r'^p=\d+ t=\d+ c=\([^)]*\)', txt, re.M).group(0)
    p = int(re.search(r'p=(\d+)', head).group(1))
    R = Rpoly(txt)
    fl = sp.factor_list(R.as_expr())
    tr = sp.Integer(1); cyc = []
    for f, m in fl[1]:
        if sp.Poly(f, T).is_cyclotomic: cyc.append((sp.factor(f), m))
        else: tr *= f**m
    tr = sp.Poly(tr, T); tr = tr.monic()
    print(f"{head}: algebraic (cyclotomic) part {cyc}; transcendental degree {tr.degree()}")
    for N in Ns:
        val = sp.resultant(tr.as_expr(), 1 - T**N, T)          # = prod over roots beta of (1 - beta^N), tr monic
        tot = sp.Rational(val) * sp.Integer(p)**(2*N)
        assert tot.q == 1, tot
        print(f"   N={N}: #Br * |disc NS| = {sp.factorint(tot.p)}")

# Re-analyse picard.py logs: read Tr(F^k|V_eps)/p^k for k = 1..6 and rebuild Q, R = Q conj(Q).
import sys, re, sympy as sp
w, T = sp.symbols('w T')
def red(e): return sp.rem(sp.expand(e), w**2 + w + 1, w)
def conj(e): return red(sp.expand(e).subs(w, w**2))
def inv(e):
    e = red(e); n = red(e*conj(e)); return red(conj(e)/n)
for fn in sys.argv[1:]:
    txt = open(fn).read()
    head = re.search(r'^p=.*?(?= g2=)', txt, re.M).group(0)
    s = [red(sp.sympify(m)) for m in re.findall(r'Tr\(F\^k\|V_eps\)/p\^k=(.*)$', txt, re.M)]
    if len(s) < 6: print(head, ': incomplete'); continue
    e = [sp.Integer(1)]
    for k in range(1, 7): e.append(red(sum((-1)**(i-1)*e[k-i]*s[i-1] for i in range(1, k+1))/k))
    q = {12-k: red((-1)**k*e[k]) for k in range(7)}
    q0 = red(q[6]*inv(conj(q[6])))
    for m in range(6): q[m] = red(conj(q[12-m])*q0)
    Q = sum(q[m]*T**m for m in range(13))
    R = sp.Poly(sp.rem(sp.expand(Q*Q.subs(w, w**2)), w**2+w+1, w), T)
    assert all(c.is_rational for c in R.all_coeffs())
    fl = sp.factor_list(R.as_expr())
    cyc = sum(sp.degree(f, T)*m for f, m in fl[1] if sp.Poly(f, T).is_cyclotomic)
    # numerical sanity: all roots on the unit circle
    import mpmath; mpmath.mp.dps = 60
    rts = []
    for f, m in fl[1]:
        rts += [r for r in mpmath.polyroots([float(c) if False else mpmath.mpf(sp.Rational(c).p)/sp.Rational(c).q for c in sp.Poly(f, T).all_coeffs()], maxsteps=500, extraprec=200)]
    dev = max(abs(abs(r) - 1) for r in rts)
    print(f"{head}: factors {[(sp.factor(f) if sp.degree(f,T) <= 4 else 'deg %d' % sp.degree(f,T), m) for f, m in fl[1]]}; "
          f"|root|-1 <= {mpmath.nstr(dev, 3)}; roots of unity in V_eps: {cyc//2}  =>  rho_chi(F_13-bar) <= {cyc//2}")

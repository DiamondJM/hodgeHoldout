# Shape of g2, g3, Delta on the base (b, c1, c2); they lie in Q[b^3, c1, c2] (mu_3-invariance).
import pickle, sympy as sp
inv = pickle.load(open('invariants.pkl', 'rb'))
b, c1, c2, t, T = sp.symbols('b c1 c2 t T')
a_, b_, c_, d_, e_, f_, m_ = sp.symbols('a b c d e f m')
co = {a_: 1+b**3, b_: 1+c1**6*b**3, c_: 1+c2**6*b**3, d_: c1*b/2, e_: c1*c2*b/2, f_: c2*b/2, m_: t}
s4 = sp.expand(inv['s4'].subs(co, simultaneous=True)); s6 = sp.expand(inv['s6'].subs(co, simultaneous=True))
D = sp.expand(-(27*48)**3*s4**3 - 27*(27*216)**2*s6**2)          # g2^3 - 27 g3^2 with g2 = -1296 s4, g3 = -5832 s6
out = {}
for tv in (0, 1):
    for name, e in (('s4', s4), ('s6', s6), ('Delta', D)):
        E = sp.Poly(e.subs(t, tv), b, c1, c2)
        assert all(mon[0] % 3 == 0 for mon in E.monoms())
        ET = sp.Poly(sp.expand(e.subs(t, tv)).subs(b, T**sp.Rational(1, 3)), T, c1, c2)
        print(f"t={tv} {name}: deg_T={ET.degree(T)} deg_c1={ET.degree(c1)} deg_(c1,c2)={max(m[1]+m[2] for m in ET.monoms())} total(T,c)={ET.total_degree()} terms={len(ET.terms())}")
        out[(tv, name)] = ET.as_expr()
    fl = sp.factor_list(out[(tv, 'Delta')])
    print('   Delta factors:', [(sp.Poly(f, T, c1, c2).total_degree(), k) for f, k in fl[1]])
pickle.dump(out, open('disc_shape.pkl', 'wb'))

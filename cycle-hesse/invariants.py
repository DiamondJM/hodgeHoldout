# Degree-4 and degree-6 SL3 invariants of the general ternary cubic, by linear algebra,
# normalized to agree with cycle-three's s4 and s6 on its cubic shape.
import sympy as sp, itertools, pickle
x,y,z = sp.symbols('x y z')
exps = [(i,j,3-i-j) for i in range(4) for j in range(4-i)]
C = {e: sp.Symbol('u%d%d%d'%e) for e in exps}
Ugen = sum(C[e]*x**e[0]*y**e[1]*z**e[2] for e in exps)
V = [x,y,z]
def coeff_map(sub):
    P = sp.Poly(sp.expand(Ugen.subs(sub, simultaneous=True)), x,y,z)
    return {e: P.coeff_monomial(x**e[0]*y**e[1]*z**e[2]) for e in exps}
eps = sp.Symbol('eps')
# derivations of the coefficient ring induced by x_p -> x_p + eps x_q (p != q) and torus
ders = []
for p in range(3):
    for q in range(3):
        if p == q: continue
        sub = {V[p]: V[p] + eps*V[q]}
        cm = coeff_map(sub)
        ders.append({e: sp.expand(sp.diff(cm[e], eps).subs(eps,0)) for e in exps})
def invariants(deg):
    # weight-zero monomials (torus invariance: equal total exponents of x,y,z)
    mons = []
    for combo in itertools.combinations_with_replacement(exps, deg):
        w = [sum(e[k] for e in combo) for k in range(3)]
        if w[0]==w[1]==w[2]: mons.append(combo)
    syms = [sp.Mul(*[C[e] for e in m]) for m in mons]
    cs = sp.symbols('k0:%d'%len(syms))
    Pinv = sum(ci*s for ci,s in zip(cs,syms))
    eqs = []
    for D in ders[:2]+ders[2:]:
        img = sp.expand(sum(sp.diff(Pinv, C[e])*D[e] for e in exps))
        eqs += sp.Poly(img, *C.values()).coeffs()
    sol = sp.solve(eqs, cs, dict=True)[0]
    I = sp.expand(Pinv.subs(sol))
    free = sorted(I.free_symbols & set(cs), key=str)
    assert len(free)==1, free
    return sp.expand(I.subs(free[0],1)), len(mons)
S, n4 = invariants(4); print('deg4 weight-0 monomials', n4, 'terms', len(S.args))
T, n6 = invariants(6); print('deg6 weight-0 monomials', n6, 'terms', len(T.args))
# cycle-three shape
a,b,c,d,e,f,m = sp.symbols('a b c d e f m')
shape = {e_: 0 for e_ in exps}
shape.update({(3,0,0):a,(0,3,0):b,(0,0,3):c,(2,1,0):d,(0,2,1):e,(1,0,2):f,(1,1,1):m})
Ss = sp.expand(S.subs({C[k]:v for k,v in shape.items()})); Ts = sp.expand(T.subs({C[k]:v for k,v in shape.items()}))
s4 = a*e**2*f+b*d*f**2+c*d**2*e
s6 = 27*a**2*b**2*c**2+4*a**2*c*e**3+4*a*b**2*f**3+6*a*b*c*d*e*f+4*b*c**2*d**3-d**2*e**2*f**2
l4 = sp.simplify(Ss.subs(m,0)/s4); print('S|m=0 / s4 =', l4)
# T is determined up to adding multiples of S^... none in degree 6 except S*(deg2) which is not invariant; fix scale
l6 = sp.simplify(Ts.subs(m,0)/s6); print('T|m=0 / s6 =', l6)
S4 = sp.expand(Ss/l4); S6 = sp.expand(Ts/l6)
print('s4(m) =', S4); print('s6(m) =', sp.factor(S6 - s6))
pickle.dump({'S':S,'T':T,'s4':S4,'s6':S6,'l4':l4,'l6':l6}, open('invariants.pkl','wb'))

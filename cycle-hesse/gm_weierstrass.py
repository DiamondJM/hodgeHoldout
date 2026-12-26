# Gauss-Manin connection of y^2 = f(x) = 4x^3 - g2 x - g3 on the basis e1 = [dx/y], e2 = [x dx/y].
# Convention: d/dg_k e_j = sum_l G_k[j,l] e_l.  Saved to gm_weierstrass.pkl.
import sympy as sp, pickle
x, g2, g3 = sp.symbols('x g2 g3')
f = 4*x**3 - g2*x - g3
fp = sp.diff(f, x)

def red1(P):
    """class of P(x) dx/y in basis (1, x): kill degree >= 2 via d(x^m y) = (m x^{m-1} f + x^m f'/2) dx/y."""
    P = sp.Poly(sp.expand(P), x); out = [0, 0]
    while P.degree() >= 2:
        n = P.degree(); m = n - 2                     # d(x^m y) has leading term (4m + 6) x^{m+2}
        E = sp.Poly(sp.expand(m*x**(m-1)*f + x**m*fp/2) if m > 0 else sp.expand(fp/2), x)
        P = sp.Poly(sp.expand(P.as_expr() - P.LC()/E.LC()*E.as_expr()), x)
    c = P.all_coeffs()[::-1] + [0, 0]
    return [sp.simplify(c[0]), sp.simplify(c[1])]

def red3(R):
    """class of R(x) dx/y^3: write R = A f + B f'; then R dx/y^3 = (A + 2B') dx/y."""
    s, t, h = sp.gcdex(sp.Poly(f, x), sp.Poly(fp, x))  # s f + t f' = h (constant)
    A = sp.expand(R*s.as_expr()/h.as_expr()); B = sp.expand(R*t.as_expr()/h.as_expr())
    return red1(sp.expand(A + 2*sp.diff(B, x)))

# d/dg2 (x^j dx/y) = x^{j+1}/2 dx/y^3,  d/dg3 (x^j dx/y) = x^j/2 dx/y^3
G2 = sp.Matrix([red3(x**(j+1)/2) for j in (0, 1)]).applyfunc(sp.factor)
G3 = sp.Matrix([red3(x**j/2) for j in (0, 1)]).applyfunc(sp.factor)
print('G2 =', G2); print('G3 =', G3)
# flatness: d2 G3 - d3 G2 + [G3?]: with e' = G e, d3(d2 e) = d3(G2 e) = (d3 G2 + G2 G3) e
flat = (sp.diff(G3, g2) + G3*G2 - sp.diff(G2, g3) - G2*G3).applyfunc(sp.simplify)
print('flatness defect =', flat)
# Euler: (4 g2 d2 + 6 g3 d3) e1 = -e1
print('Euler on e1 =', sp.simplify((4*g2*G2 + 6*g3*G3)[0, :]))
pickle.dump({'G2': G2, 'G3': G3}, open('gm_weierstrass.pkl', 'wb'))

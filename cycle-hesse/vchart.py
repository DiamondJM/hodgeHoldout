# Base coordinates v_i = Y_i/X_i, fibre u = (X0^2 : X1^2 : X2^2).  Check: on X2 = 1 the map
# (X0,X1,Y0,Y1,Y2) -> (x,y,v0,v1,v2) has constant Jacobian 4, F = U(x,y,1;v), A = x y (v0+v1+v2).
import sympy as sp, pickle
X0,X1,Y0,Y1,Y2,x,y,z,t = sp.symbols('X0 X1 Y0 Y1 Y2 x y z t')
v = sp.symbols('v0 v1 v2'); u = (x,y,z)
half = sp.Rational(1,2)
F = (X0**6 + X0**3*X1*Y0*Y1*half + t*X0**2*X1**2 + X0*Y0*Y2*half + X1**6
     + X1**3*Y1*Y2*half + 1 + Y0**6 + Y1**6 + Y2**6)          # X2 = 1
A = X0**2*X1**2*Y2 + X0**2*X1*Y1 + X0*X1**2*Y0
U = sum((1+v[i]**6)*u[i]**3 for i in range(3)) + half*sum(v[i]*v[(i+1)%3]*u[i]**2*u[(i+1)%3] for i in range(3)) + t*x*y*z
phi = {x: X0**2, y: X1**2, v[0]: Y0/X0, v[1]: Y1/X1, v[2]: Y2}
J = sp.Matrix([[sp.diff(phi[w], s) for s in (X0,X1,Y0,Y1,Y2)] for w in (x,y,v[0],v[1],v[2])]).det()
print('Jacobian =', sp.simplify(J))
print('F - U =', sp.simplify(F - U.subs(z,1).subs(phi)))
print('A - xy(v0+v1+v2) =', sp.simplify(A - (x*y*sum(v)).subs(phi)))
inv = pickle.load(open('invariants.pkl','rb'))
a_,b_,c_,d_,e_,f_,m_ = sp.symbols('a b c d e f m')
coef = {a_:1+v[0]**6, b_:1+v[1]**6, c_:1+v[2]**6, d_:v[0]*v[1]/2, e_:v[1]*v[2]/2, f_:v[2]*v[0]/2, m_:t}
s4 = sp.expand(inv['s4'].subs(coef)); s6 = sp.expand(inv['s6'].subs(coef))
Aw, Bw = s4, -s6/4                       # Jacobian: eta^2 = xi^3 + Aw xi + Bw
Dw = sp.expand(4*Aw**3 + 27*Bw**2)
for tv in (0, 1):
    P = sp.Poly(Dw.subs(t,tv), *v)
    print(f't={tv}: deg Aw={sp.Poly(Aw.subs(t,tv),*v).total_degree()} deg Bw={sp.Poly(Bw.subs(t,tv),*v).total_degree()} deg Disc={P.total_degree()} terms={len(P.terms())}')
    fl = sp.factor_list(P.as_expr())
    print('   factors (degree, multiplicity):', [(sp.Poly(f,*v).total_degree(), k) for f,k in fl[1]], 'const', fl[0])
pickle.dump({'Aw':Aw,'Bw':Bw,'Dw':Dw}, open('weierstrass_v.pkl','wb'))

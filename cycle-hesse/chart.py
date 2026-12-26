# Verify the cycle-three chart for cycle-hesse: F = R^3 * U_t(x,y,1) and A = (X0X1X2)^2 * (Y0/X0+Y1/X1+Y2/X2).
import sympy as sp
X0,X1,X2,Y0,Y1,Y2 = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
half = sp.Rational(1,2)
F = (X0**6 + X0**3*X1*Y0*Y1*half + X0**2*X1**2*X2**2 + X0*X2**3*Y0*Y2*half + X1**6
     + X1**3*X2*Y1*Y2*half + X2**6 + Y0**6 + Y1**6 + Y2**6)
A = X0**2*X1**2*X2*Y2 + X0**2*X1*X2**2*Y1 + X0*X1**2*X2**2*Y0
print('A - (X0X1X2)^2 * sum Yi/Xi =', sp.simplify(A - (X0*X1*X2)**2*(Y0/X0+Y1/X1+Y2/X2)))
R,v,c1,c2,x,y,t = sp.symbols('R v c1 c2 x y t')
sub = {X0: sp.sqrt(x*R), X1: sp.sqrt(y*R), X2: sp.sqrt(R)}
sub.update({Y0: v*sub[X0], Y1: c1*v*sub[X1], Y2: c2*v*sub[X2]})
Fc = sp.expand(F.subs(sub))
a,b,c = 1+v**6, 1+c1**6*v**6, 1+c2**6*v**6
d,e,f = v**2*c1/2, v**2*c1*c2/2, v**2*c2/2
U = a*x**3+b*y**3+c+d*x**2*y+e*y**2+f*x + t*x*y
print('F - R^3 U_{t=1} =', sp.expand(Fc - R**3*U.subs(t,1)))
print('A in chart / (R^3 x y v (1+c1+c2)) =', sp.simplify(A.subs(sub)/(R**3*x*y*v*(1+c1+c2))))

# At random F_p-points of the discriminant surface Delta_W (t = 1 and t = 0), count the singular
# points of the fibre cubic (with multiplicity, via Singular's vdim of the Jacobian ideal).
# One reduced singular point and g2 != 0  <=>  irreducible nodal cubic (Kodaira I1).
import random, subprocess, sys
sys.path.insert(0, '.')
import reduce2 as r2
from flint import nmod_poly
P = 32003; random.seed(7)
r2.P = P; r2.ps.P = P
r2.S4T = r2._terms(r2._inv['s4']); r2.S6T = r2._terms(r2._inv['s6'])   # recompile mod 32003
found = []
for tv in (1, 0):
    n = 0
    while n < 4:
        c1, c2 = random.randrange(2, P), random.randrange(2, P)
        s4 = r2.bpolys(r2.S4T, c1, c2, tv)[0]; s6 = r2.bpolys(r2.S6T, c1, c2, tv)[0]
        g2 = (-1296 % P) * s4; g3 = (-5832 % P) * s6
        D = g2**3 - 27*g3**2
        roots = [int(rt) for rt, m in D.roots()] if hasattr(D, 'roots') else []
        if not roots: continue
        b = roots[0]
        h = pow(2, -1, P); co = [(1+b**3) % P, (1+c1**6*b**3) % P, (1+c2**6*b**3) % P, c1*b*h % P, c1*c2*b*h % P, c2*b*h % P, tv]
        U = (f"{co[0]}*x^3+{co[1]}*y^3+{co[2]}*z^3+{co[3]}*x^2*y+{co[4]}*y^2*z+{co[5]}*z^2*x+{co[6]}*x*y*z")
        code = f"LIB \"elim.lib\"; ring R=32003,(x,y,z),dp; poly U={U}; ideal J=jacob(U); ideal Js=std(sat(J,maxideal(1))); print(mult(Js)); print(dim(Js)); quit;"
        out = subprocess.run(['Singular', '-q'], input=code, capture_output=True, text=True).stdout.split()
        print(f"t={tv} c=({c1},{c2}) b={b}: singular points (with multiplicity) = {out[-2] if len(out) > 1 else out}, affine-cone dim = {out[-1] if out else '?'}, g2 != 0: {g2(b) != 0}")
        n += 1

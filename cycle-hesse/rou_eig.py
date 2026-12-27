"""Which roots of unity are eigenvalues of normalized Frobenius on V_eps itself (not V_eps + conj)?
Rebuild Q(T) in Q(w)[T] (w = primitive cube root of 1, as in picard.py) and find its multiplicity at
each zeta^j, zeta = -w^2 = exp(2 pi i/6), j = 0..5; also at 4th, 8th, 12th roots via the cyclotomic part."""
import sys, re, sympy as sp
w, T = sp.symbols('w T')
def red(e): return sp.rem(sp.expand(e), w**2 + w + 1, w)
def conj(e): return red(sp.expand(e).subs(w, w**2))
def inv(e): e = red(e); n = red(e*conj(e)); return red(conj(e)/n)
W = sp.Rational(-1, 2) + sp.sqrt(3)*sp.I/2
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
    Qw = sp.Poly(sum(q[m]*T**m for m in range(13)), T)
    Qc = sp.Poly(sp.expand(Qw.as_expr().subs(w, W)), T)
    det = sp.nsimplify(sp.expand(q[0].subs(w, W)))
    found = []
    for n in (1, 2, 3, 4, 6, 8, 12):
        for j in range(n):
            if sp.gcd(j, n) != 1 and not (n == 1 and j == 0): continue
            z = sp.exp(2*sp.pi*sp.I*j/n)
            mult = 0; P = Qc
            while True:
                val = sp.N(P.as_expr().subs(T, z), 40)
                if abs(val) > 1e-25: break
                mult += 1; P = P.diff(T)
            if mult: found.append((f"e^(2pi i {j}/{n})", mult))
    print(f"{head}: det(F|V_eps)/p^12 = {sp.N(det, 6)} ; root-of-unity eigenvalues on V_eps: {found}")

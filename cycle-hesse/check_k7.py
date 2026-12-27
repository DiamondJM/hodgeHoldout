"""Consistency check of the reconstructed Q(T) (char poly of Frob/p on V_eps, from k <= 6 plus the functional
equation): predict Tr(F^7 | V_eps)/p^7 by Newton's identities and compare with the counted value (picard.py --kmax 7)."""
import sys, re, sympy as sp
w = sp.Symbol('w')
def red(e): return sp.rem(sp.expand(e), w**2 + w + 1, w)
def conj(e): return red(sp.expand(e).subs(w, w**2))
def inv(e): e = red(e); n = red(e*conj(e)); return red(conj(e)/n)
txt = open(sys.argv[1]).read()
s = [red(sp.sympify(m)) for m in re.findall(r'Tr\(F\^k\|V_eps\)/p\^k=(.*)$', txt, re.M)]
assert len(s) >= 7, len(s)
e = [sp.Integer(1)]
for k in range(1, 7): e.append(red(sum((-1)**(i-1)*e[k-i]*s[i-1] for i in range(1, k+1))/k))
q = {12-k: red((-1)**k*e[k]) for k in range(7)}
q0 = red(q[6]*inv(conj(q[6])))
for m in range(6): q[m] = red(conj(q[12-m])*q0)
e7 = red(-q[5])
pred = red(sum((-1)**(i-1)*e[7-i]*s[i-1] if i < 7 else 0 for i in range(1, 7)) + (-1)**6*7*e7)
# careful: Newton p_7 = sum_{i=1}^{6} (-1)^{i-1} e_i p_{7-i} + (-1)^{6} 7 e_7
pred = red(sum((-1)**(i-1)*e[i]*s[7-i-1] for i in range(1, 7)) + 7*e7)
print("predicted Tr(F^7|V_eps)/p^7 =", pred)
print("counted   Tr(F^7|V_eps)/p^7 =", s[6])
print("MATCH" if red(pred - s[6]) == 0 else "MISMATCH")

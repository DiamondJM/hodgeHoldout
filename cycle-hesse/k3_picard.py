"""Picard-number upper bound for the elliptic K3 surfaces K_{v0,v1}: eta^2 = xi^3 + Aw xi + Bw over the
v2-line (t = 1), at a point (v0, v1) in F_p^2 with good reduction (24 I1 fibres, smooth j = 0 fibre at
v2 = infinity). Point counts over F_{p^k}, k = 1..10, one fibre per Frobenius orbit, give
Tr(F^k | H^2) = N_k - 1 - q^2; removing U = <O, F> (eigenvalue q, twice) leaves the 20-dim part.
Newton + the functional equation Q(T) = sign * T^20 Q(1/T) give its characteristic polynomial Q of
Frob/q; rho(F_p-bar) = 2 + (number of roots of unity), an upper bound for rho in characteristic 0
(and hence for the generic member of the family).
Usage: k3_picard.py p v0 v1 outdir [workers] [kmax]. Resumable: work is cut into chunks saved on disk."""
import sys, os, subprocess, pickle
p, a0, a1, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
workers = int(sys.argv[5]) if len(sys.argv) > 5 else 4; kmax = int(sys.argv[6]) if len(sys.argv) > 6 else 10
NCH = 16
os.makedirs(out, exist_ok=True)
d = pickle.load(open('/tmp/claude-0/s/032066970963/scratchpad/k3_mod5.pkl', 'rb')) if p == 5 else None
def spec(dd, deg):
    cs = [0]*(deg+1)
    for (i, j, k), c in dd.items(): cs[k] = (cs[k] + c*pow(a0, i, p)*pow(a1, j, p)) % p
    return cs
A, B = spec(d['A'], 8), spec(d['B'], 12)
GP = r'''
cnt(a, b, q) = {
  my(D = 4*a^3 + 27*b^2);
  if (D != 0, return(ellcard(ellinit([a, b]))));
  if (a == 0, return(q + 1));
  my(x0 = -3*b/(2*a));
  return(q + 1 - if(issquare(3*x0), 1, -1));
}
chunk(p, k, A, B, i0, i1) = {
  my(q = p^k, g = ffprimroot(ffgen(p^k, 'a)), one = g^0, S = 0, jj, o, ok, x);
  my(Ag = A*one, Bg = B*one);
  for (i = i0, i1 - 1,
    jj = i; o = 1; ok = 1;
    for (r = 1, k - 1, jj = (jj*p) % (q - 1); if (jj < i, ok = 0; break); if (jj == i, break); o++);
    if (ok, x = g^i; S += o * cnt(subst(Ag, 'T, x), subst(Bg, 'T, x), q)));
  return(S);
}
ends(p, k, A, B) = {
  my(q = p^k, one = ffgen(p^k, 'a)^0);
  return(cnt(polcoef(A, 0, 'T)*one, polcoef(B, 0, 'T)*one, q) + cnt(polcoef(A, 8, 'T)*one, polcoef(B, 12, 'T)*one, q));
}
'''
if len(sys.argv) > 7:      # worker: one (k, chunk)
    import cypari2
    pari = cypari2.Pari(); pari.allocatemem(10**9)
    import tempfile
    f = os.path.join(tempfile.mkdtemp(), 'k3.gp'); open(f, 'w').write(GP); pari(f'read("{f}")')
    k, j = int(sys.argv[8]), int(sys.argv[9]); q = p**k; nch = NCH if q > 2000 else 1
    Ap = pari(f"Mod(1,{p})*Pol({list(reversed(A))}, 'T)"); Bp = pari(f"Mod(1,{p})*Pol({list(reversed(B))}, 'T)")
    if j < 0: val = int(pari("ends")(p, k, Ap, Bp))
    else:
        i0, i1 = (q - 1) * j // nch, (q - 1) * (j + 1) // nch
        val = int(pari("chunk")(p, k, Ap, Bp, i0, i1))
    open(f"{out}/k{k}_{j}.tmp", 'w').write(str(val)); os.replace(f"{out}/k{k}_{j}.tmp", f"{out}/k{k}_{j}.txt")
    raise SystemExit
jobs = [(k, j) for k in range(kmax, 0, -1) for j in ([-1] + list(range(NCH if p**k > 2000 else 1)))]
todo = [(k, j) for (k, j) in jobs if not os.path.exists(f"{out}/k{k}_{j}.txt")]
procs = []
while todo or procs:
    while todo and len(procs) < workers:
        k, j = todo.pop(0)
        procs.append(subprocess.Popen([sys.executable, sys.argv[0], str(p), str(a0), str(a1), out, str(workers), str(kmax), 'w', str(k), str(j)]))
    procs[0].wait(); procs = [pr for pr in procs if pr.poll() is None]

import sympy as sp, mpmath
T = sp.Symbol('T'); s_ = []
print(f"p={p} (v0,v1)=({a0},{a1}) t=1: A={A} B={B}")
for k in range(1, kmax + 1):
    q = p**k
    N = sum(int(open(f"{out}/k{k}_{j}.txt").read()) for j in [-1] + list(range(NCH if q > 2000 else 1)))
    tr = sp.Rational(N - 1 - q*q - 2*q, q)
    s_.append(tr); print(f"  k={k}: N={N}  Tr(F^k | H^2 / U)/q = {tr}", flush=True)
D = 20
e = [sp.Integer(1)]
for k in range(1, kmax + 1): e.append(sum((-1)**(i-1)*e[k-i]*s_[i-1] for i in range(1, k+1)) / k)
for sign in (1, -1):
    c = {D - k: (-1)**k*e[k] for k in range(kmax + 1)}           # coefficient of T^(D-k)
    if kmax < D // 2: break
    if sign == -1 and c[D // 2] != 0: print("  sign -1 impossible (middle coefficient nonzero)"); continue
    for m in range(D // 2): c[m] = sign*c[D - m]
    Q = sp.Poly(sum(c[m]*T**m for m in range(D + 1)), T)
    fl = sp.factor_list(Q.as_expr())
    mpmath.mp.dps = 50
    rts = []
    for f, mlt in fl[1]:
        cf = [mpmath.mpf(sp.Rational(x).p)/sp.Rational(x).q for x in sp.Poly(f, T).all_coeffs()]
        rts += list(mpmath.polyroots(cf, maxsteps=400, extraprec=200)) if sp.degree(f, T) > 0 else []
    dev = max(abs(abs(r) - 1) for r in rts)
    cyc = sum(sp.degree(f, T)*mlt for f, mlt in fl[1] if sp.Poly(f, T).is_cyclotomic)
    print(f"  sign {sign:+d}: factors {[(sp.factor(f) if sp.degree(f, T) <= 4 else 'deg %d' % sp.degree(f, T), mlt) for f, mlt in fl[1]]}; "
          f"max ||root|-1| = {mpmath.nstr(dev, 3)}; roots of unity: {cyc}  =>  rho(F_p-bar) <= {2 + cyc}", flush=True)

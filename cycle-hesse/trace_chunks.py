"""Resumable, parallel version of picard.py's twisted fibre sums for one k (used for the k = 7 check).
Usage: trace_chunks.py p c1 c2 k nchunks outdir [workers]. Each chunk of exponents i (tau = g^i, one tau per
Frobenius orbit, weighted by orbit length) is written to outdir/chunk_<n>.txt; finished chunks are skipped,
so the run survives restarts. When all chunks exist it prints the same 'k=' line as picard.py."""
import sys, os, subprocess
p, c1, c2, k, n, out = [int(x) for x in sys.argv[1:6]] + [sys.argv[6]]
workers = int(sys.argv[7]) if len(sys.argv) > 7 else 4
os.makedirs(out, exist_ok=True)
if len(sys.argv) > 8:            # worker mode: compute one chunk
    import picard as pc, sympy as sp
    j = int(sys.argv[8]); q = p**k
    G2, G3 = pc.tpolys(p, c1, c2, 1)
    pc.pari(r'''sums_chunk(p, k, c2, c3, epsp, i0, i1) = {
  my(q = p^k, g = ffprimroot(ffgen(p^k, 'a)), e, mul, S = [0, 0, 0], one, g2, g3, o, jj, ok);
  one = g^0; g2 = c2*one; g3 = c3*one;
  e = g^((q-1)/3); mul = if(e == epsp*one, 1, if(e == epsp^2*one, 2, error("eps")));
  for (i = i0, i1 - 1,
    jj = i; o = 1; ok = 1;
    for (r = 1, k - 1, jj = (jj*p) % (q - 1); if (jj < i, ok = 0; break); if (jj == i, break); o++);
    if (ok, S[(mul*i) % 3 + 1] += o * fibre(g2, g3, g^i, q)));
  return(S);
}''')
    c2p = pc.pari(f"Mod(1,{p})*Pol({list(reversed(G2))}, 'T)"); c3p = pc.pari(f"Mod(1,{p})*Pol({list(reversed(G3))}, 'T)")
    epsp = next(x for x in range(2, p) if pow(x, 3, p) == 1)
    i0, i1 = (q - 1) * j // n, (q - 1) * (j + 1) // n
    S = [int(v) for v in pc.pari("sums_chunk")(p, k, c2p, c3p, pc.pari(f"Mod({epsp},{p})"), i0, i1)]
    open(f"{out}/chunk_{j}.tmp", 'w').write(" ".join(map(str, S))); os.replace(f"{out}/chunk_{j}.tmp", f"{out}/chunk_{j}.txt")
    raise SystemExit
todo = [j for j in range(n) if not os.path.exists(f"{out}/chunk_{j}.txt")]
procs = []
while todo or procs:
    while todo and len(procs) < workers:
        j = todo.pop(0); procs.append(subprocess.Popen([sys.executable, sys.argv[0]] + sys.argv[1:7] + [str(workers), str(j)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL))
    procs[0].wait(); procs = [pr for pr in procs if pr.poll() is None]
S = [0, 0, 0]
for j in range(n):
    S = [a + int(b) for a, b in zip(S, open(f"{out}/chunk_{j}.txt").read().split())]
import picard as pc, sympy as sp
G2, G3 = pc.tpolys(p, c1, c2, 1); q = p**k
c2p = pc.pari(f"Mod(1,{p})*Pol({list(reversed(G2))}, 'T)"); c3p = pc.pari(f"Mod(1,{p})*Pol({list(reversed(G3))}, 'T)")
one = pc.pari(f"ffgen({p}^{k}, 'a)^0")
N0 = int(pc.pari("fibre")(c2p*one, c3p*one, 0*one, q))
Ninf = int(pc.pari("cnt")(-pc.pari("polcoef")(c2p, 4, 'T')*one/4, -pc.pari("polcoef")(c3p, 6, 'T')*one/4, q))
w = pc.w
Tj = [N0 + Ninf + 3*S[(-j) % 3] - 1 - q*q for j in range(3)]
tr = [pc.red(sp.Rational(1, 3)*sum(w**((-lam*j) % 3) * Tj[j] for j in range(3)) / q) for lam in (0, 1)]
print(f"  k={k}: N0={N0} Ninf={Ninf} S={S}  Tr(F^k|V_1)/p^k={tr[0]}  Tr(F^k|V_eps)/p^k={tr[1]}", flush=True)

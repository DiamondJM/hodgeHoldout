"""Hilbert function of the monomial ideal of leading terms in an msolve -g 1/2 output."""
import re, sys, itertools
s = open(sys.argv[1]).read()
hdr = [l for l in s.split('\n') if l.startswith('#variable order')][0]
vs = [v.strip() for v in hdr.split(':')[1].split(',')]; ix = {v: i for i, v in enumerate(vs)}; n = len(vs)
body = s[s.index('['):].strip().rstrip(':').strip()[1:-1]
lead = []
for p in body.split(',\n'):
    t = re.match(r'[+-]?[^+-]+', p.strip()).group(0)
    e = [0]*n
    for m in re.finditer(r'([A-Za-z]\w*)\^(\d+)', t): e[ix[m.group(1)]] = int(m.group(2))
    lead.append(tuple(e))
bydeg = {}
for e in lead: bydeg.setdefault(sum(e), []).append(e)
std = {0: {tuple([0]*n)}}; d = 0; hf = [1]
while std[d] and d < int(sys.argv[2]) if len(sys.argv) > 2 else std[d]:
    d += 1; cand = set()
    for m in std[d-1]:
        for i in range(n):
            c = list(m); c[i] += 1; cand.add(tuple(c))
    L = [l for k in range(2, d + 1) for l in bydeg.get(k, [])]
    # a candidate is standard iff no leading monomial divides it; all its proper divisors need not be checked again
    out = set()
    for c in cand:
        sup = [i for i in range(n) if c[i]]
        if not any(all(l[i] <= c[i] for i in range(n)) for l in bydeg.get(d, [])) and \
           all(tuple(c[j] - (1 if j == i else 0) for j in range(n)) in std[d-1] for i in sup):
            out.add(c)
    std[d] = out; hf.append(len(out))
print('Hilbert function:', hf, 'total', sum(hf))

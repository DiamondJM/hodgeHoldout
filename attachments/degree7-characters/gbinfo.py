"""Summary of an msolve -g 1/2 output: number of elements, degrees, pure powers among the leading monomials."""
import re, sys, collections
s = open(sys.argv[1]).read()
hdr = [l for l in s.split('\n') if l.startswith('#variable order')][0]
vs = [v.strip() for v in hdr.split(':')[1].split(',')]
body = s[s.index('['):].strip().rstrip(':').strip()[1:-1]
polys = [p.strip() for p in body.split(',\n')]
def lead(p):
    t = re.match(r'[+-]?[^+-]+', p).group(0)
    return {m.group(1): int(m.group(2)) for m in re.finditer(r'([A-Za-z]\w*)\^(\d+)', t)}
L = [lead(p) for p in polys]
deg = collections.Counter(sum(l.values()) for l in L)
pure = {list(l)[0]: list(l.values())[0] for l in L if len(l) == 1}
print('elements:', len(polys), 'by degree of leading monomial:', dict(sorted(deg.items())))
print('variables:', len(vs), 'with a pure power among leading monomials:', len(pure), 'exponents', sorted(pure.values()))
print('EMPTY projective locus' if len(pure) == len(vs) else 'NOT zero-dimensional at the origin: missing ' + ' '.join(v for v in vs if v not in pure))

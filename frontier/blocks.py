"""Block cascade for a homogeneous quadratic system (msolve input file).

A block T of variables is 'eliminated' if the linear combinations of the quadrics that involve only the
variables of T ("pure" quadrics) already have no common zero in P(T): then every solution has T = 0.
usage: python3 blocks.py system.ms 'regex1' 'regex2' ...   (blocks = variables matching each regex, in order;
       after a block is eliminated its variables are set to zero and the next block is tried)
"""
import sys, re, subprocess, os, tempfile
from flint import nmod_mat
lines = open(sys.argv[1]).read().split('\n'); vs = lines[0].split(','); P = int(lines[1])
polys = [p.rstrip(',') for p in lines[2:] if p.strip()]
ix = {v: i for i, v in enumerate(vs)}
quad = []
for p in polys:
    q = {}
    for t in p.split('+'):
        f = t.split('*'); c = int(f[0])
        if len(f) == 2: a = b = ix[f[1][:-2]]
        else: a, b = sorted((ix[f[1]], ix[f[2]]))
        q[(a, b)] = c
    quad.append(q)
alive = set(range(len(vs)))
def pure(T):
    """basis of the combinations of the quadrics (restricted to alive variables) supported on T x T"""
    out = sorted({ab for q in quad for ab in q if ab[0] in alive and ab[1] in alive and not (ab[0] in T and ab[1] in T)})
    M = nmod_mat(len(out), len(quad), [q.get(ab, 0) for ab in out for q in quad], P)
    K, nul = M.nullspace()
    res = []
    for c in range(nul):
        comb = {}
        for r, q in enumerate(quad):
            k = int(K[r, c])
            if k:
                for ab, x in q.items():
                    if ab[0] in T and ab[1] in T: comb[ab] = (comb.get(ab, 0) + k*x) % P
        comb = {ab: x for ab, x in comb.items() if x}
        if comb: res.append(comb)
    return res
def empty(T, qs):
    """True if the quadrics qs have only the zero solution in the variables T (Singular: affine dimension 0)."""
    Tl = sorted(T)
    body = ',\n'.join('+'.join((f'{x}*{vs[a]}^2' if a == b else f'{x}*{vs[a]}*{vs[b]}') for (a, b), x in sorted(q.items())) for q in qs)
    prog = f'ring r = {P}, ({",".join(vs[i] for i in Tl)}), dp;\nideal I = {body};\nideal G = slimgb(I);\nprint(dim(G)); print(vdim(G));\nquit;\n'
    out = subprocess.run(['Singular', '-q'], input=prog, capture_output=True, text=True, timeout=3000).stdout.split()
    print(f'    Singular: dim {out[0]}, multiplicity {out[1]}', flush=True)
    return out[0] == '0'
for rx in sys.argv[2:]:
    if rx.startswith('zero:'):          # variables already shown to vanish in an earlier run
        alive -= {i for i in alive if re.search(rx[5:], vs[i])}; print('set to zero:', rx[5:], flush=True); continue
    T = {i for i in alive if re.search(rx, vs[i])}
    if not T: print(f'block /{rx}/: no variables left'); continue
    qs = pure(T)
    if len(qs) < len(T):
        print(f'block /{rx}/: {len(T)} variables, only {len(qs)} pure quadrics: not decided'); continue
    ok = empty(T, qs)
    print(f'block /{rx}/: {len(T)} variables, {len(qs)} pure quadrics ->', 'ELIMINATED' if ok else 'not empty / not decided', flush=True)
    if ok: alive -= T
print('variables left:', len(alive), ' '.join(vs[i] for i in sorted(alive))[:300])

"""Block cascade on the quadrics saved by e2_full.py.

A block T of variables is eliminated when the linear combinations of the quadrics that involve only the variables
of T (after the earlier eliminations) have no common zero in P(T) (Singular: affine dimension 0); then every
solution of the whole system has T = 0, and the block is set to zero for the next steps.

usage: python3 cascade.py system.npz step step ...
  step = REGEX        try to eliminate the variables whose name matches REGEX
         count:REGEX  only report the number of independent pure quadrics on that block
         zero:REGEX   set the block to zero without proof (use only for blocks eliminated in an earlier run)
"""
import sys, re, subprocess
import numpy as np
from flint import nmod_mat
d = np.load(sys.argv[1]); Q = d['Q'].astype(np.int64); P = int(d['P']); names = [str(x) for x in d['names']]
pairs = [tuple(x) for x in d['pairs']]; n = len(names)
alive = set(range(n))
def pure(T):
    """independent quadrics supported on T x T among the combinations of the rows of Q (restricted to alive)"""
    out = [c for c, (a, b) in enumerate(pairs) if a in alive and b in alive and not (a in T and b in T)]
    ins = [c for c, (a, b) in enumerate(pairs) if a in T and b in T]
    if out:
        M = nmod_mat(len(out), Q.shape[0], [int(x) for x in Q[:, out].T.flatten()], P)
        K, nul = M.nullspace()
        Kn = np.array([[int(K[r, c]) for r in range(Q.shape[0])] for c in range(nul)], dtype=np.int64).reshape(nul, Q.shape[0])
        R = Kn @ Q[:, ins] % P if nul else np.zeros((0, len(ins)), dtype=np.int64)
    else:
        R = Q[:, ins] % P
    if R.shape[0] == 0: return ins, R
    m = nmod_mat(R.shape[0], R.shape[1], [int(x) for x in R.flatten()], P)
    rr, rk = m.rref()
    return ins, np.array([[int(rr[r, c]) for c in range(len(ins))] for r in range(rk)], dtype=np.int64).reshape(rk, len(ins))
def singular_dim(T, ins, R):
    Tl = sorted(T)
    body = ',\n'.join('+'.join((f'{x}*{names[pairs[c][0]]}^2' if pairs[c][0] == pairs[c][1] else f'{x}*{names[pairs[c][0]]}*{names[pairs[c][1]]}')
                                for c, x in zip(ins, row) if x) for row in R)
    prog = f'ring r = {P}, ({",".join(names[i] for i in Tl)}), dp;\nideal I = {body};\nideal G = slimgb(I);\nprint(dim(G)); print(vdim(G));\nquit;\n'
    out = subprocess.run(["Singular", "-q"], input=prog, capture_output=True, text=True, timeout=globals().get("opts", {}).get("timeout", 6000)).stdout.split()
    return int(out[0]), int(out[1])
for step in sys.argv[2:]:
    mode, _, rx = step.rpartition(':')
    T = {i for i in alive if re.search(rx, names[i])}
    if mode == 'zero':
        alive -= T; print(f'set to zero without proof: /{rx}/ ({len(T)} variables)', flush=True); continue
    if not T: print(f'/{rx}/: no variables left', flush=True); continue
    ins, R = pure(T)
    if mode == 'count' or R.shape[0] < len(T):
        print(f'/{rx}/: {len(T)} variables, {R.shape[0]} independent pure quadrics' + ('' if mode == 'count' else ': too few, skipped'), flush=True); continue
    dim, mult = singular_dim(T, ins, R)
    print(f'/{rx}/: {len(T)} variables, {R.shape[0]} independent pure quadrics, Singular dim {dim} mult {mult} ->',
          'ELIMINATED' if dim == 0 else 'not eliminated', flush=True)
    if dim == 0: alive -= T
print('variables left:', len(alive), ' '.join(names[i] for i in sorted(alive))[:400])

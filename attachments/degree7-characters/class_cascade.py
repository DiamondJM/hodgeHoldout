"""Cascade over the character classes of a system saved by e2_char.py.

A class (or a union of classes) is eliminated when the combinations of the quadrics supported on it alone, in the
presence of all classes not yet eliminated, have only the zero solution.  If every class is eliminated, the
instance has no degree-seven denominator at all (no assumption on the character of D).
usage: python3 class_cascade.py system.npz [timeout=SECONDS] [maxvars=N] [pairs=1]
"""
import sys, re, subprocess, time, itertools
import numpy as np
from flint import nmod_mat
_argv = sys.argv; sys.argv = sys.argv[:2]
_src = open(__file__.replace('class_cascade.py', 'cascade.py')).read(); exec(_src[:_src.index('for step in sys.argv[2:]:')])
opts = dict(timeout=300, maxvars=45, pairs=0)
for a in _argv[2:]:
    k, v = a.split('='); opts[k] = int(v)
cls = [int(x) for x in d['cls']]; ncl = max(cls) + 1
members = {c: {i for i in range(n) if cls[i] == c} for c in range(ncl)}
print(f'{n} variables in {ncl} classes, {Q.shape[0]} functionals', flush=True)
def attempt(label, T):
    ins, R = pure(T)
    if R.shape[0] < len(T): return R.shape[0], None
    t0 = time.time()
    try: dim, mult = singular_dim(T, ins, R)
    except Exception as e: dim, mult = -9, -9
    print(f'  {label}: {len(T)} variables, {R.shape[0]} pure quadrics, dim {dim} mult {mult} ({time.time() - t0:.0f}s)', flush=True)
    return R.shape[0], dim
rnd = 0
while alive:
    rnd += 1; progress = False; status = {}
    for c in sorted(members, key=lambda c: len(members[c])):
        T = members[c] & alive
        if not T or len(T) > opts['maxvars']: continue
        cnt, dim = attempt(f'round {rnd}, class {c}', T); status[c] = (len(T), cnt, dim)
        if dim == 0: alive -= T; progress = True
    if not progress and opts['pairs']:
        live = [c for c in members if members[c] & alive]
        for c1, c2 in itertools.combinations(sorted(live, key=lambda c: len(members[c])), 2):
            T = (members[c1] | members[c2]) & alive
            if len(T) > opts['maxvars']: continue
            cnt, dim = attempt(f'round {rnd}, classes {c1}+{c2}', T)
            if dim == 0: alive -= T; progress = True; break
    if not progress: break
print('variables left:', len(alive))
if alive:
    print('remaining classes (class: variables, pure quadrics, dim):', {c: s for c, s in status.items() if members[c] & alive})
    ins, R = pure(set(alive)); print('all remaining together:', len(alive), 'variables,', R.shape[0], 'independent quadrics')

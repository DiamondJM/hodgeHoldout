"""Search for eliminable blocks in a system saved by e2_full.py, and run the cascade greedily.

Candidate blocks (names w{i}_{exponents}: coefficient of that monomial in the component i of w; a.. = non-Jacobian):
  fixed variable x_k in the monomial, component i in a group, cofactor in a group;  fixed monomial, i in a group;
  fixed component, monomial of a given type.  Groups: X = {0,1,2}, Y = {3,4,5}, all.
A candidate is eliminated when its pure quadrics (see cascade.py) have only the zero solution.
usage: python3 explore.py system.npz [zero:REGEX ...] [keep:FILE.ms] [maxvars=N] [timeout=SECONDS]
"""
import sys, re, itertools, subprocess, time
import numpy as np
from flint import nmod_mat
src = open(__file__.replace('explore.py', 'cascade.py')).read()
sys_argv = sys.argv; sys.argv = sys.argv[:2]
exec(src[:src.index('for step in sys.argv[2:]:')])
opts = dict(maxvars=40, timeout=600)
for a in sys_argv[2:]:
    if a.startswith('zero:'):
        T = {i for i in alive if re.search(a[5:], names[i])}; alive -= T; print('set to zero:', a[5:], len(T), flush=True)
    elif a.startswith('keep:'):        # keep only the variables listed on the first line of an .ms file
        kp = set(open(a[5:]).readline().strip().split(',')); T = {i for i in alive if names[i] not in kp}; alive -= T; print('kept', len(alive), 'variables', flush=True)
    elif '=' in a: k, v = a.split('='); opts[k] = int(v)
def parse(nm):
    m = re.match(r'w(\d)_(\d{6})$', nm)
    return (int(m.group(1)), tuple(int(c) for c in m.group(2))) if m else None
info = {i: parse(names[i]) for i in range(n)}
G = {'X': (0, 1, 2), 'Y': (3, 4, 5), 'all': tuple(range(6))}
cands = {}
for k in range(6):
    for gi, I in G.items():
        for gl, Ls in G.items():
            cands[f'x{k}*[{gl}] in w[{gi}]'] = {i for i, p in info.items() if p and p[0] in I and p[1][k] >= 1 and any((p[1][l] - (l == k)) >= 1 for l in Ls)}
for m in {p[1] for p in info.values() if p}:
    for gi, I in G.items():
        cands[f'mono {"".join(map(str, m))} in w[{gi}]'] = {i for i, p in info.items() if p and p[1] == m and p[0] in I}
typ = lambda m: 'XX' if sum(m[3:]) == 0 else ('YY' if sum(m[:3]) == 0 else 'XY')
for c in range(6):
    for t in ('XX', 'XY', 'YY'):
        cands[f'w{c} type {t}'] = {i for i, p in info.items() if p and p[0] == c and typ(p[1]) == t}
for gi, I in G.items():
    for t in ('XX', 'XY', 'YY'):
        cands[f'w[{gi}] type {t}'] = {i for i, p in info.items() if p and p[0] in I and typ(p[1]) == t}
nonjac = {i for i in range(n) if info[i] is None}
if nonjac: cands['non-Jacobian'] = set(nonjac)
def sdim(T, ins, R):
    try: return singular_dim(T, ins, R)
    except Exception as e: return (-9, -9)
rounds = 0
while True:
    rounds += 1; progress = False; seen = set(); table = []
    for name, T0 in sorted(cands.items(), key=lambda kv: len(kv[1])):
        T = T0 & alive; key = frozenset(T)
        if not T or key in seen or len(T) > opts['maxvars']: continue
        seen.add(key)
        ins, R = pure(T)
        table.append((name, len(T), R.shape[0]))
        if R.shape[0] >= len(T):
            t0 = time.time(); dim, mult = sdim(T, ins, R)
            print(f'round {rounds}: {name}: {len(T)} variables, {R.shape[0]} pure quadrics, dim {dim} mult {mult} ({time.time() - t0:.0f}s)', flush=True)
            if dim == 0:
                alive -= T; progress = True; print(f'   ELIMINATED; {len(alive)} variables left', flush=True)
    if not progress or not alive: break
print('final: variables left', len(alive))
if alive:
    best = sorted(table, key=lambda t: t[1] - t[2])[:12]
    print('closest candidates (name, variables, pure quadrics):'); [print('   ', b) for b in best]
    ins, R = pure(set(alive)); print('all remaining together:', len(alive), 'variables,', R.shape[0], 'independent quadrics')

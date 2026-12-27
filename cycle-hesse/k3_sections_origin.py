"""Are the generic height-4 sections of K_{v0,v1} (6 of them, deg xi <= 2) the differences of the three
points of the fibre cubics on the line u2 = 0 (roots of (1+v0^6) r^3 + 1/2 v0 v1 r^2 + (1+v1^6), constant in v2)?
Test: over F_p at random (v0, v1), the factorization pattern of msolve's degree-6 eliminant must match the
splitting type of that binary cubic (split: 1^6; one root: 2^3; irreducible: 3^2)."""
import subprocess, sys, re, random
from flint import nmod_poly
S = '/tmp/claude-0/s/032066970963/scratchpad'
random.seed(5); out = []
for trial in range(8):
    p = random.choice([10007, 10009, 10037, 10039, 10061, 10067, 10069, 10079])
    seed = random.randrange(1000)
    r = subprocess.run(['python3', 'sections_k3.py', str(p), str(seed), '2'], capture_output=True, text=True).stdout
    m = re.search(r'\((\d+),(\d+)\)', r); a0, a1 = int(m.group(1)), int(m.group(2))
    ms = open(f'{S}/k3.msout').read().replace('\n', ' ')
    # rerun msolve with -P 1 to get the eliminant
    subprocess.run(['msolve', '-P', '1', '-f', f'{S}/k3.ms', '-o', f'{S}/k3p.msout'], capture_output=True)
    txt = open(f'{S}/k3p.msout').read().replace('\n', ' ')
    em = re.search(r'\[1,\s*\[\[(\d+),\s*\[([^\]]*)\]\]', txt)
    deg, cs = int(em.group(1)), [int(x) for x in em.group(2).split(',')]
    elim = nmod_poly(cs, p)
    ef = sorted(int(g.degree()) for g, e in elim.factor()[1] for _ in range(e))
    h = pow(2, -1, p)
    bc = nmod_poly([(1 + pow(a1, 6, p)) % p, 0, h * a0 * a1 % p, (1 + pow(a0, 6, p)) % p], p)
    bf = sorted(int(g.degree()) for g, e in bc.factor()[1] for _ in range(e))
    expect = {(1, 1, 1): [1]*6, (1, 2): [2, 2, 2], (3,): [3, 3]}[tuple(bf)]
    print(f"p={p} (v0,v1)=({a0},{a1}): binary cubic {bf}, eliminant (deg {deg}) {ef}  -> {'consistent' if ef == expect else 'MISMATCH'}", flush=True)

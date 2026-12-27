"""Run a Singular script built by twisted_sections*.py through msolve: dump the ideal I, then solve.
Usage: to_msolve.py script.sing tag  -> prints msolve's verdict (No solution / number of solutions)."""
import sys, subprocess, re, time
src, tag = sys.argv[1], sys.argv[2]
S = '/tmp/claude-0/s/032066970963/scratchpad'
code = open(src).read()
code = re.sub(r'ring R = .*', '', code, flags=re.S)  # stop before the second ring
code += f'\nstring vs = varstr(basering); write(":w {S}/{tag}.polys", vs); write(":a {S}/{tag}.polys", string(I)); quit;\n'
subprocess.run(['Singular', '-q'], input=code, capture_output=True, text=True)
vs, polys = open(f'{S}/{tag}.polys').read().split('\n', 1)
vs = [v for v in vs.strip().split(',') if v != 'T']
ps = [q for q in polys.replace('\n', '').split(',') if q.strip() and q.strip() != '0']
p = re.search(r'ring R0 = (\d+)', open(src).read()).group(1)
open(f'{S}/{tag}.ms', 'w').write(",".join(vs) + f"\n{p}\n" + ",\n".join(ps) + "\n")
t0 = time.time()
r = subprocess.run(['msolve', '-v', '1', '-t', '3', '-P', '1', '-f', f'{S}/{tag}.ms', '-o', f'{S}/{tag}.msout'], capture_output=True, text=True)
out = open(f'{S}/{tag}.msout').read()
verdict = 'NO SOLUTION' if out.strip().startswith('[-1]') else out[:300]
dims = [l for l in r.stdout.splitlines() if 'dimension' in l.lower() or 'degree' in l.lower()][-4:]
print(f"{tag}: {len(vs)} unknowns, {len(ps)} equations -> {verdict}  {dims} [{time.time()-t0:.0f}s]", flush=True)

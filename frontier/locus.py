"""Dimension, degree and (if small) minimal primes of the zero locus of an msolve input file, with Singular."""
import sys, subprocess
lines = open(sys.argv[1]).read().split('\n'); vs = lines[0]; p = lines[1]; polys = ''.join(lines[2:])
prog = f'LIB "primdec.lib";\nring r = {p}, ({vs}), dp;\noption(redSB);\nideal I = {polys};\nideal G = std(I);\nprint("DIM"); print(dim(G)); print("DEG"); print(mult(G));\n'
if len(sys.argv) > 2:
    prog += 'list L = minAssGTZ(I);\nprint("COMPONENTS"); print(size(L));\nint i;\nfor (i = 1; i <= size(L); i++) { print("--- component, dim, degree:"); print(dim(std(L[i]))); print(mult(std(L[i]))); print(std(L[i])); }\n'
prog += 'quit;\n'
print(subprocess.run(['Singular', '-q'], input=prog, capture_output=True, text=True, timeout=1200).stdout[:int(sys.argv[3]) if len(sys.argv) > 3 else 3000])

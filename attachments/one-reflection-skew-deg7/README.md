# one-reflection-skew, degree seven, character (tau, s1) = (0,0) ("1110"): the E2 quadrics

Prepared with Claude Code assistance on behalf of DiamondJM.  Modular (p = 32003); no certificate or Lean proof.

- `e2.py`          builds the system from f and A in one second (python-flint 0.9): E1 of dimension 28 = 2 + 19 + 7,
                   44 quadrics Q(h) = h div u - u(h) mod J_f (A h = u(f)), independent of the f*S_1 coordinates.
- `full_32003.ms`  the 44 quadrics in 26 variables as an msolve input (j0..j18 Jacobian part, n0..n6 the rest).
- `WJ_32003.ms`    the restriction to the 19-dimensional Jacobian subspace (empty; 2 seconds).
- `run_big.sh`     runs msolve on `full_32003.ms` and writes `summary.txt` (Linux or macOS; about 100 GB expected).
- `gbinfo.py`      reads an msolve -g 1/2 output: elements by degree, pure powers among the leading monomials.
- `hf.py`          Hilbert function of the leading ideal (small cases only).

    python3 e2.py 32003
    msolve -f WJ_32003.ms -o WJ.out -g 2 -t 4 && python3 gbinfo.py WJ.out && python3 hf.py WJ.out
    bash run_big.sh            # the full system

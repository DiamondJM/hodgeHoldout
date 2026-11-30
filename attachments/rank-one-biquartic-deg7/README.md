# rank-one-biquartic, degree seven: E2 quadrics and block cascade

Prepared with Claude Code assistance on behalf of DiamondJM.  Modular computations; no certificate or Lean proof.

Needs python-flint 0.9, NumPy, SymPy, Singular; msolve for the last two commands.
`instance.rec` is `data/rank-one-biquartic/instance.rec` of the main repository.

    # all E2 quadrics on (J:A)_7 modulo the Euler gauge: 123 variables, 1506 functionals (90 s)
    python3 e2_full.py instance.rec 1009 'S=Y0**2+Y0*Y1+2*Y1*Y2+3*Y2**2'

    # Y-even case: odd variables set to zero, then the blocks (5 min)
    python3 cascade.py rank-one-biquartic_deg7_1009.npz \
        'zero:^(w[012]_...(100|010|001)|w[345]_(...000|000))' \
        '^w[345]_100' '^w[345]_010' '^w[345]_001' '^w[012]_000020' '^w[012]_000' '^(a|w[012]_...000)'

    # purely Y-odd case: even variables set to zero, then the blocks (90 s)
    python3 cascade.py rank-one-biquartic_deg7_1009.npz \
        'zero:^(a|w[012]_(...000|000)|w[345]_(100|010|001))' \
        '^w[012]_...100' '^w[012]_...010' '^w[012]_...001' '^w[345]_'

    # item 1 alone: the 34 quadrics on the pure-X Jacobian subspace, with msolve
    python3 e2_jacobian.py instance.rec pureX 1009
    msolve -f pureX_1009.ms -o pureX_1009.out -g 2 && python3 gbinfo.py pureX_1009.out && python3 hf.py pureX_1009.out

Variable names: `w{i}_{exponents}` is the coefficient of the monomial with those exponents (X0 X1 X2 Y0 Y1 Y2) in
the component i of w (0-2 = X, 3-5 = Y), for D = w(F); `a0k` are the three non-Jacobian classes of K_7.
The option `S=` takes those classes in C[X]_7 + C[X]_5 * S; without it the blocks are not pure.
Replace 1009 by 32003 for the second prime.  Expected output: every block "ELIMINATED", "variables left: 0".

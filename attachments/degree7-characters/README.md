# Degree-seven denominators in one character of the diagonal symmetry group

Prepared with Claude Code assistance on behalf of DiamondJM.  Modular computations (p = 1009 and 32003);
no certificate or Lean proof.  Needs python-flint 0.9, NumPy, SymPy, msolve, Singular.
`instance.rec` is `data/<id>/instance.rec` of the main repository.

Second-order condition: for D in (J:A)_7 with a lift N of A*D, Q(D) = D div N - N(D) = 0 in S_14 / J_14.

    # cyclic-triple-residual, klein-coupled-character, off-paired: all characters (about 2 minutes each)
    python3 e2_char.py instance.rec 1009          # quadrics, split by character; writes <id>_deg7c_1009.npz
    python3 pure_char.py <id>_deg7c_1009.npz      # one line per character class: EMPTY / NOT shown empty
    python3 class_cascade.py <id>_deg7c_1009.npz  # mixed characters: no class has pure quadrics (nothing eliminated)

    # reflection-coupled-residual: four characters; the invariant one needs a 3-variable block removed first
    python3 e2_full.py instance.rec 1009
    python3 pure_classes.py instance.rec reflection-coupled-residual_deg7_1009.npz 'pre=^w[012]_000002$'

    # klein-coupled-character: the non-empty classes (curves of degree 8) and the complete fixed-denominator test
    python3 locus.py klein-coupled-character_deg7c_1009_class1.ms comps
    python3 klein_curve.py instance.rec klein-coupled-character_deg7c_1009_class1.ms 4

Variables: `w{i}_{exponents}` = coefficient of that monomial (X0 X1 X2 Y0 Y1 Y2) in the component i of w, for
D = w(F); `a..` = non-Jacobian classes of (J:A)_7.  The Euler gauge D -> D + 6 l F is fixed by dropping six
coefficients.  Replace 1009 by 32003 for the second prime.

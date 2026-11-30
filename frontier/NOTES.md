# Frontier check, 2026-11-30

## What changed upstream since 2026-11-24
No new solves (67 of 82; `main` unchanged since 11-24). One open pull request: fqlx's incomplete draft for
cycle-q2 (245); 221 was closed unmerged.  All new discussion activity is benediamond's (11-24 and 11-29): an
obstruction sweep over all fifteen open instances.
 * four-plus-two-residual (120): he re-derived our Frobenius data with his own controlled-reduction engine and a
   truncation proof at p = 37, 67.  His traces on the two pieces mod p^3 (44178, 6068 at 37; 187533, 113364 at
   67) equal ours exactly, as do the factor degrees.  With a strengthened geometric bound he now states
   deg D >= 7 for the instance and deg D_c >= 8 for the core problem, unconditionally.  His reproduction zip
   was not attached to the comment at the time of reading.
 * cycle-q2 (61): deg D >= 7 unconditionally (Clairaut tower Q_2, Q_3 and Nullstellensatz identities mod 109).
 * quadric-contact-residual (125): deg D >= 10 for denominators invariant under the target-fixing group.
 * The other notes record Hodge numbers, Higgs irreducibility and scans; no instance was closed.

## Unfinished computations named in those notes
 1. one-reflection-skew (127): degree 7, pure character "1110" = (tau, s1) = (0,0): 26 parameters, 44 quadrics
    (fqlx: "interrupted"; benediamond closed the 19-dimensional Jacobian subspace), and mixtures of even characters.
 2. rank-one-biquartic (118): after his steps 1-3 every Y-even degree-7 denominator lies in the 18-dimensional
    pure-X Jacobian subspace, "constrained by 34 remaining quadrics"; mixed parity is open.
 3. reflection-coupled-residual (154) and diagonal-permutation (177): the shifted families K_8 + J_8 at degree 8
    (112 parameters and 274 equations in the first case).  Too large for a direct Groebner computation.
 4. dense-rational (59): 951 quadrics in 120 variables; short-power-presentation (174): the family D = w(F).

## Done here
### rank-one-biquartic, item 2: CLOSED (modulo his steps 1-3)
`e2_jacobian.py <instance.rec> pureX <p>`: for D = w(F) the lift of A D is A w and the second-order condition is
A Hess_F(w, w) in J(F)_14.  For w_i in C[X]_2 (i in X) this gives exactly 34 independent quadrics in 18
variables (dim R_14^- = 744), matching his count.  msolve: the reduced Groebner basis has 1806 elements and
contains a pure power of every variable, at p = 1009 and at p = 32003 (15 s each); Singular slimgb agrees
(dim 0, multiplicity 1416).  Hilbert function (1, 18, 137, 528, 732, 0): the system is semi-regular.
So the projective locus is empty: with his steps 1-3, no Y-even degree-7 denominator exists for this instance.
Purely Y-odd denominators (`odd` family, 60 parameters after the Euler gauge): 447 independent quadrics;
a direct msolve run ran out of memory (regularity 4 in 60 variables).  `blocks.py` tries his block cascade.

### one-reflection-skew, item 1: reproduced and sized, NOT finished
`skew/deg7/e2.py`: E1 on the character (0,0) has dimension 28 = 2 (f S_1) + 19 (Jacobian) + 7; the quadrics
Q(h) = h div u - u(h) mod J_f (A h = u(f)) are 44 independent quadrics, independent of the f S_1 coordinates:
26 variables, as on the thread.  Built in one second.
 * Jacobian subspace (19 variables): empty, reduced basis 1420 elements, Hilbert function (1,19,146,494,46,3).
   This reproduces benediamond's result (his basis: 1438 elements in other coordinates).
 * Full system: no quadric descends to the 7-dimensional quotient, none is supported on a complement, all
   have rank 26: no block structure.  If semi-regular its Hilbert function is
   (1, 26, 307, 2132, 9253, 22958, 10039, 0), i.e. regularity 7.  msolve (4 threads) spent over 20 minutes in
   the degree-5 step (matrix 95630 x 103170) and was stopped; the degree-6 and degree-7 steps have about
   0.7 and 3.4 million columns and do not fit in 15 GB.  As a k[n]-module on the 709 standard monomials of the
   Jacobian part the degree-7 problem still has about 194 000 columns with dense fill.
   Needs a machine with roughly 100 GB or more, or further necessary conditions (the cubic Q_3 of the Clairaut
   tower lowers the regularity only to 6).

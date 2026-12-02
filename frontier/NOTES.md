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

### rank-one-biquartic, purely Y-odd degree-7 denominators: EXCLUDED
An odd D lies in J_7 (kejace: K_7^- = 0), so D = w(F) with w_X of bidegree (1,1) and w_Y of bidegree (2,0) or
(0,2); the Euler gauge D -> D + 6 Y_k F is fixed by dropping the coefficient of X_0 Y_k in w_{X_0}: 60 parameters,
447 independent quadrics (`e2_jacobian.py ... odd`).  A direct msolve run ran out of memory, so `blocks.py` uses
the block cascade of benediamond's even case: a block of variables is eliminated when the combinations of the
quadrics supported on that block alone already have no common zero.
 * the coefficients of X_a Y_k in (w_X0, w_X1, w_X2), k = 0, 1, 2: three blocks of 8 variables with 13 pure
   quadrics each, Singular: dimension 0, multiplicity 61.  So w_X = 0.
 * the remaining 36 variables (w_Y) with all quadrics restricted: dimension 0.
(With the gauge fixed outside the block the 9-variable blocks keep the gauge point w_i = X_i Y_k; the blocks
"w_{Y_b} of bidegree (2,0)" alone keep the spurious point w = L(X) d/dY_b, which the other equations kill.)
Remaining for degree 7 on this instance: denominators with both parities nonzero.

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

### rank-one-biquartic: the whole Y-even case re-derived; mixed parity sized
`e2_full.py <instance.rec> <p> 'S=Y0**2+Y0*Y1+2*Y1*Y2+3*Y2**2'` builds all E2 quadrics on (J:A)_7 modulo the Euler
gauge: 123 variables (63 even, 60 odd; K_7^+ = 3, K_7^- = 0 recomputed), 1506 functionals, 924 independent
quadrics.  The option S= takes the K_7 representatives in C[X]_7 + C[X]_5 * M(Y) (21 candidates = 18 pure-X
Jacobian + 3), which is what makes benediamond's blocks pure.  `cascade.py` then reproduces his even steps
exactly (three 8-variable blocks: 13 pure quadrics, multiplicity 48; w_X[Y_1^2]: 6, multiplicity 4; the other
15 of w_{X,Y}: 71, multiplicity 91) and finishes with the last 21 variables (a and w_{X,X}): 40 independent
quadrics, dimension 0, multiplicity 3468.  The odd case through the same pipeline: 13 / 61 three times, then
36 variables with 265 quadrics, dimension 0, multiplicity 2929.
With arbitrary K_7 representatives the third block has only 5 pure quadrics and the cascade stalls; the direct
47-variable system (340 quadrics, regularity 4) was too heavy for Singular and msolve here.
Both cascades give identical counts and multiplicities at p = 32003.
Mixed parity: q^+(e) + q^-(o) = 0 with images of dimensions 432 and 447 spanning 465, and 459 independent
bilinear equations; no pure quadrics on any small block (18 on all even, 33 on all odd variables).  Open.
Draft note for discussion 118: `comment-rankone-deg7.md` (not posted).


## Degree seven by character on the instances with diagonal symmetry (2026-12-02)
Tools: `e2_char.py` (E2 quadrics split by the characters of the diagonal group, weights mod 6 and mod 7;
non-Jacobian classes of (J:A)_7 found character by character), `pure_char.py` (each class alone, msolve),
`class_cascade.py` (classes in the full system), `fixed_d.py` (complete fixed-denominator test in one character),
`explore.py` (search for coordinate blocks), `symm.py`, `locus.py`.

Diagonal groups (projective order): cyclic-triple-residual 18, klein-coupled-character 14, off-paired 36,
reflection-coupled-residual 4, one-reflection-skew / four-plus-two / quadric-contact 24; order 2 (only tau) for
rank-one-biquartic, diagonal-permutation, short-power-presentation, dense-rational, eight-plane,
quadratic-cubic-pullback, polarized-k3.

Single-character (semi-invariant) degree-7 denominators, second-order condition, p = 1009:
 * cyclic-triple-residual: (J:A)_7 = J_7; 120 variables in 18 classes; ALL 18 EMPTY (also at p = 32003).
 * reflection-coupled-residual: (J:A)_7 = J_7; classes 18 / 22 / 38 / 42 with 117 / 132 / 281 / 274 quadrics;
   the first three empty directly; the invariant class after removing the block "coefficient of Y2^2 in w_X"
   (3 variables, 5 pure quadrics, dim 0): 39 variables, 239 quadrics, basis 5183 elements, EMPTY with exact and
   with probabilistic linear algebra.  Same at p = 32003.  (The direct 42-variable run reached 12 GB.)
 * klein-coupled-character: (J:A)_7 = J_7; 14 classes; 10 empty; NOT empty: three classes of 11 variables
   (irreducible curve of degree 8 each, the same three quadrics) and the class of 24 (projective dimension 3,
   degree 72).  Reason: D = l * delta(F) with delta diagonal; F has nine monomials, the nine classes
   [A l^2 x^m] satisfy six relations, so three quadrics remain on P^4.  Complete fixed-denominator test for
   D = X0 delta(F) at four F_1009-points of the curve: inconsistent (630 unknowns, 3783 equations, rank 571 vs
   572); control source X1 F_X0 solvable.
 * off-paired: 171 variables (51 non-Jacobian classes in (J:A)_7!) in 32 classes; 26 empty, 6 a curve of degree 8.
Mixed characters: in every full system no class has a quadric supported on it alone (class_cascade eliminates
nothing): 921 (cyclic-triple), 909 (klein), 1025 (off-paired), 948 (reflection-coupled) independent quadrics.
Coordinate-block search (`explore.py`) on reflection-coupled, diagonal-permutation, short-power: nothing usable
(short-power: the two non-Jacobian classes go at once: 2 variables, 3 pure quadrics).
Order-2 instances have two classes of 60 variables: too large here (regularity 4 or 5).

Drafts (not posted): `comment-cyclic-triple-deg7.md` (155), `comment-reflection-coupled-deg7.md` (154),
`comment-klein-deg7.md` (116), `comment-skew-deg7.md` (127, sizing note; a 128 GB run was started by the user
on 2026-12-01 with `skew/deg7/run_big.sh`).  Zips: `attachments/degree7-characters.zip`,
`attachments/one-reflection-skew-deg7.zip`.

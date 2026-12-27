# cycle-hesse: working notes (DiamondJM, Claude Code assistance)

Target: hodge-computer/sextics `data/cycle-hesse`, q = 1,
F_t = sum_i (X_i^6 + Y_i^6 + 1/2 X_i^3 X_{i+1} Y_i Y_{i+1}) + t (X0 X1 X2)^2 at t = 1,
A = X0^2 X1^2 X2 Y2 + X0^2 X1 X2^2 Y1 + X0 X1^2 X2^2 Y0.
Nothing here is a certificate or a Lean proof. Status labels: **checked** (script in this folder),
**sketch** (argument written down, not independently checked), **plan**.

## 1. The cycle-three chart applies verbatim (checked: `chart.py`)

With R = X2^2, x = X0^2/R, y = X1^2/R, v = Y0/X0, c1 = (Y1/X1)/v, c2 = (Y2/X2)/v:

- F_t = R^3 U_t(x, y, 1), where U_t is cycle-three's cubic plus t*x*y*z:
  a = 1+v^6, b = 1+c1^6 v^6, c = 1+c2^6 v^6, d = v^2 c1/2, e = v^2 c1 c2/2, f = v^2 c2/2, m = t.
- A = (X0 X1 X2)^2 * (Y0/X0 + Y1/X1 + Y2/X2) = R^3 x y v (1 + c1 + c2).

Since d/dt (1/U_t) = -xy/U_t^2, the target is (1+c1+c2) v times the t-variation of the basic residue
1/U_t: the same "first variation" shape that cycle-three used for its coefficient a, with a -> t.
This matches why.md's surface-fibre description (target = -(1+c1+c2) d/dt of b*Omega/H_t).

## 2. Ternary-cubic invariants with the Hesse term (checked: `invariants.py`)

Normalized to cycle-three's s4, s6 (the degree-4 and degree-6 SL3 invariants are -48 s4 and -216 s6):

    s4(m) = s4 + 9/2 abc m - def m/2 - m^4/48
    s6(m) = s6 - m (540 abc m^2 + 864 abe f^2 + 864 acd e^2 - 72 ae^2 f m + 864 bcd^2 f
                    - 72 bd f^2 m - 72 cd^2 e m + 36 def m^2 + m^5) / 216

With the physical coefficients both depend on v only through w = v^6, of degrees 3 and 6 in w.
So on the h-quotient (coordinates R, T = R v^6, c1, c2) the Jacobian model keeps cycle-three's
weights (4, 6), and cycle-three's WeierstrassJacobian argument (degree-(2,4,6) conic family,
13x13 seed) is available for **h-invariant** sources at every t.

## 3. Why that does not reach the target

The target's residue has character zeta_6^4 under h (why.md), nontrivial on h^2. In the chart, h
acts by v -> zeta v. On the triple cover where the target lives (base coordinate b = v^2), the
Weierstrass coefficients have weights (12, 18): the surface fibres are elliptic with chi = 3,
p_g = 2, Kodaira dimension one (book 4.6). Moving rational curves of the kind cycle-three needs
become sections, which are rigid. Equivalently, the Jacobian-side source is
v (1+c1+c2) (d_t a_W xi + d_t b_W) / eta^2, a *twisted* source for the local system v = (T/R)^(1/6)
on the h-quotient Jacobian. Every untwisted polynomial source there is exact; the twisted ones
are the open question.

## 4. Reduction to one seed (sketch)

benediamond (discussion 340, 2026-12-21) proved the rank-76 variation of the target sector on the
t-pencil is irreducible even after dominant base change. By the argument of book 4.4 ("From
variation to support"), it suffices to find **one** family of divisors over (a cover of) the
t-line whose Gysin image has nonzero projection to the sector. Specialization to t = 1 then
gives support, and the generic residue criterion gives a certificate. A single component must
then satisfy h^{2,0} >= 12 (6 per character).

**Restriction (sketch).** Use the rational map X -> P^2, (Y0/X0 : Y1/X1 : Y2/X2), whose fibres
are the (6,6) surfaces in P^2 x P^1 (the (3,3) surfaces S of book 4.2 after the paired-sign and
tau quotients). A divisor lying over a curve G of this plane has, by the theorem of the fixed
part, (2,0) image of dimension at most p_g(S)_omega = 1 in each character after projection
(h fixes the plane pointwise). So **no divisor over a curve of the r-plane can seed**; this
includes Y_i = 0 and the discriminant preimages. (The coordinate divisors X_i = 0 are hyperplane
sections and contribute only h^2.) A horizontal divisor (fibres = curves on S) is not excluded:
its sector image can come through the extension data of the Leray filtration, not only through
curve classes.

## 5. Remaining mechanisms (plan)

Work with the genus-one fibration X/P -> W = (b, c1, c2), fibre = the cubic U_t.

- (I) *Vertical over a surface Sigma in W* = a rational twisted primitive with poles along Sigma.
  After the first-variation identity of cycle-three, the problem becomes a rank-2, twisted,
  3-variable rational PDE on W (the Gauss-Manin system of the cubic's H^1). Setting this up
  explicitly and running bounded-denominator searches is the concrete next computation.
  Partial simplification: the t-direction is realized on fibres by base vector fields plus
  gl3 (j has one-dimensional level structure), leaving a two-function freedom (f1, f2) along
  the j-level surfaces.
- (II) *Multisections* ("moving points"), in the spirit of fqlx's moving-point criterion for
  one-reflection-skew (discussion 127, 2026-12-22).

## 6. The PDE, set up and validated (2026-12-26)

**Base and bundle (checked: `vchart.py`, `gm_weierstrass.py`, `validate_gm.py`).**
Use base W = A^3 with (b, c1, c2) = (v0^2, v1/v0, v2/v0), v_i = Y_i/X_i (the quotient by v -> -v, under
which the target is invariant). The fibre is the plane cubic with coefficients
a = 1+b^3, b' = 1+c1^6 b^3, c = 1+c2^6 b^3, d = c1 b/2, e = c1 c2 b/2, f = c2 b/2, m = t.
The fibre residue omega = [Omega/U] is a *constant* multiple of dx/y on the Jacobian
y^2 = 4x^3 - g2 x - g3 with g2 = 27 S, g3 = 27 T (Aronhold S, T; then Delta = 27^3 (S^3 - T^2)).
`validate_gm.py` checks this against a direct Griffiths-Dwork reduction on the general cubic, in all
10 coefficient directions at two random points mod p. The rank-2 Gauss-Manin system E on the basis
(e1, e2) = ([dx/y], [x dx/y]) is the pull-back of the flat (g2, g3) system (matrices in
`gm_weierstrass.pkl`, denominators g2^3 - 27 g3^2).

**The equation.** In these coordinates the fourfold target is, up to a constant,

    tau = b (1 + c1 + c2) nabla_t(e1) db dc1 dc2        (twist-free: v0 = sqrt(b) cancels).

It is supported on pi^{-1}(Sigma) (plus the coordinate divisors at infinity) iff
tau = nabla_b beta_b + nabla_c1 beta_1 + nabla_c2 beta_2 with beta in E over W - (Sigma u Delta_W).
The mu_3 = <h^2> character fixes the b-exponents mod 3 of each beta (`pde_search.py`).

**Discriminant (checked: `disc_shape.py`).** g2, g3 and Delta_W lie in Q[T, c1, c2] with T = b^3.
Delta_W is irreducible of total degree 60 (deg_T 12, deg_c 48) at both t = 0 and t = 1.

**First searches (checked: `pde_search.py`, `search_log.txt`).** The ansatz is beta_i = Laurent
polynomial in (b, c1, c2), optionally divided by 1+c1+c2, so poles are only along b = 0, c_i = 0 and
1+c1+c2 = 0. The identity is tested at random points mod 2^31-1. Up to 6400 unknowns:
**no primitive**, for

- the target tau at t = 1;
- the first-variation source s = b(1+c1+c2) e1 db dc at random t;
- the calibration source b^2 e1 db dc at t = 0.

This source is h-invariant, so cycle-three's theorem says it is exact.

The calibration failure is the informative part: exactness needs poles along Delta_W. That is
consistent with cycle-three's mechanism, where along each moving rational curve the primitive has
poles at the singular fibres. With Delta_W of degree 60, a dense ansatz N/Delta_W would need about
10^5 unknowns, so the 3-variable dense search stops here.

**Why the c-directions must mix in (sketch).** For fixed (c1, c2), the b-line part of the
fibration is the elliptic surface S_c (book 4.2) with Weierstrass degrees (9, 18) <= (12, 18) in b.
So chi = 3, and the holomorphic 2-forms are e1 db and b e1 db. The source s restricted to S_c is
(1+c1+c2) b e1 db: a nonzero holomorphic 2-form, never exact along a single b-line. Any primitive,
for s or for tau = nabla_t s, has to use beta_1 and beta_2 essentially.

## 7. Two-variable reduction (checked: `reduce2.py`, `reduce2_log.txt`)

**Method.** Keep beta_1 and beta_2 (the c-directions) as a bounded ansatz: polynomial in b, Laurent
in c, optionally divided by Delta_W. Leave beta_b completely free. Then
tau - nabla_c1 beta_1 - nabla_c2 beta_2 must vanish in V_c = H^1(A^1_b - Delta_c, E), the
Gauss-Manin system of the elliptic surface over the b-line. That is a one-variable condition,
imposed at random numeric points (c1, c2) mod p. Because E has unipotent local monodromy along
Delta, a form with pole order <= L is b-exact iff it is nabla_b of something with pole order <= L-1.
So each point needs one linear-algebra problem of size about 300.

- The discriminant's degree no longer matters, since beta_b may have any poles along Delta_W.
- Each point gives 22-24 equations in the target's character (of 72 = 2 x 36 punctures).
- Results do not change as the generator margin grows. The positive control is consistent.

**Results.** Up to 9504 unknowns: **no primitive** for

- the cycle-hesse target at t = 1;
- the calibration b^2 e1 db dc at t = 0;
- the **cycle-three target itself**, tau_c3 = b^2 nabla_a e1 db dc at t = 0. This is A = X0^3 Y0^3
  transported to this chart, and it is proved supported (merged solution).

Every run has full column rank, so the c-ansatz injects into V and never reaches the target.

**Conclusion.** Bounded ansaetze of this shape miss a primitive that is known to exist. This
matches cycle-three's solution.md: `rbajaj5`'s bounded-denominator exclusion, and a primitive
built by polynomial integration along a curve family plus a finite trace, which "may have other
poles". The beta_1, beta_2 it produces evidently need c-denominators beyond monomials and
Delta_W (e.g. the collision locus of singular fibres, or norms from the trace). So negative
results from bounded searches say nothing about cycle-hesse, and this route will not produce a
certificate unless the ansatz is informed by an existence argument.

## 8. The discriminant divisor cannot seed (sketch; one input checked: `disc_fibre.py`)

**Checked.** At random F_32003-points of Delta_W, for t = 1 and t = 0, the fibre cubic has exactly one
singular point, of multiplicity 1, and g2 != 0. So the general fibre over Delta_W is an irreducible
nodal cubic (Kodaira I1). Reducible cubics have >= 2 singular points; Singular's count gives
node 1, cusp 2, conic+line or triangle 3.

**Argument.** Let D = pi^{-1}(Delta_W), an irreducible threefold, with resolution D~.

- D~ is birational to a conic bundle over a resolution of Delta_W (it normalizes the nodal fibres).
  Holomorphic forms are birational invariants and pull back along rationally connected
  fibrations, so H^{2,0}(D~) = rho^* H^{2,0}(Delta~).
- For beta = rho^* alpha and any gamma in H^{1,3}(Z):

      int_Z i_* beta ^ gamma  =  int_{Delta~} alpha ^ j^* pi_*(gamma).

  Here pi_* gamma is in H^{0,2}(W-bar) = 0, because W-bar is rational. Use compatible models; the
  correction terms live over curves in W, and pi is flat with 1-dimensional fibres there.
- So D contributes no (3,1) class, and in particular no seed.

The vanishing-cycle picture (residue in H^2(Delta', L) on the double cover that resolves the
sign of the vanishing cycle) concerns weight -2 classes of H_4^BM(D). These die in the pure
H^4(Z). The same argument kills every divisor whose general fibre over its image in W is rational.

## 9. What the PDE framework misses (sketch)

The searches of sections 6-7 take beta in E = H^1 of the *complete* fibre cubics. So they only
detect support on divisors that are **vertical** for Z -> W, i.e. pi^{-1}(Sigma) for a surface Sigma.

A **horizontal** divisor (a multisection, mapping finitely onto W) becomes, on the generic fibre, a
finite set of points P. Exactness then has to be tested in the larger system
E_P = H^1(C - P) (0 -> E -> E_P -> Q^P_0(-1) -> 0); E itself never sees it.

cycle-three's support is of this kind. The surface corollary makes the invariant part of H^2(S_c)
algebraic, and curves on S_c other than fibres are multisections of the elliptic fibration. This,
more than ansatz size, explains why the calibration on the cycle-three target failed.

For cycle-hesse, the candidate seeds are now:

1. **Vertical over a surface Sigma not inside Delta_W.** Through H^1(Sigma, E)^{2,0}, a base 1-form
   times the fibre form, in character chi.
2. **Horizontal (multisections).** For example the flex 9-section (Hessian ∩ U), or the 3-sections
   u_i = 0 (hyperplane sections, so they contribute only h^2). Via Leray over the c-plane, a
   horizontal D meets S_c in curves Gamma_c. Its (3,1) image comes either from the chi-component of
   [Gamma_c] in NS(S_c) (needs NS(S_c)_chi != 0), or from an Abel-Jacobi / normal-function
   extension term.

## 10. Next steps (plan)

1. *Picard number of S_c in character chi.* Count points on S_c and its mu_3-twists over
   F_{p^k} (p = 1 mod 3), get the Frobenius characteristic polynomial on the 12-dimensional
   chi-part, and bound rho_chi (Tate plus van Luijk with two primes). If NS(S_c)_chi != 0 for
   general c, those curves are the natural seed; if it is 0, horizontal seeds must work through
   normal functions.
2. *Extend `reduce2.py` to E_P* for an explicit multisection (start with flexes). Re-run the
   cycle-three calibration there first.

## 11. Picard number of S_c in the target's character (checked: `picard.py`, `picard_post.py`, `picard_log.txt`)

**Method.** Count points on the Jacobian surface J_c: y^2 = 4x^3 - g2(T)x - g3(T), T = b^3. It has
the same H^2 and the same rho as S_c, and it is smooth: for good c all singular fibres are I1 and
the fibre at b = infinity is smooth. The symmetry sigma: b -> eps b splits H^2 = V_1 (10) +
V_eps (12) + V_eps^2 (12). Lefschetz for Frob^k o sigma^j gives the eigen-traces from twisted
fibre sums, using PARI's ellcard over F_{13^k}, k <= 6, one fibre per Frobenius orbit.

Newton's identities plus the functional equation conj(q_m) = q_{12-m}/q_0, with
q_0 = q_6/conj(q_6), give Q(T) = char poly of Frob/p on V_eps. The roots of unity among its roots
bound rho_chi over F_p-bar (unconditional), hence rho_chi in characteristic 0 for any lift of c,
hence for general c.

**Checks.**
- Tr(F^k | V_1)/p^k = 2 for all k <= 6 and every c, as it must be: V_1 is the H^2 of the
  rational elliptic surface J_c/sigma, so every eigenvalue is p times a root of unity.
- All 24 roots of R = Q conj(Q) lie on the unit circle (deviation < 1e-61).
- p = 7 is bad for t = 1: the b = 0 fibre, the Hesse cubic with m = 1, is singular mod 7.

**Results at p = 13, t = 1:**

| c       | roots of unity in V_eps (factors of R)            | bound on rho_chi |
|---------|---------------------------------------------------|------------------|
| (7, 7)  | (T-1)^2 (T+1)^2  [one +1 and one -1 in V_eps]     | <= 2 |
| (4, 10) | (T+1)^2 (T^2-T+1)^2                               | <= 3 |
| (10, 5) | (T^2-T+1)  [one primitive 6th root]               | <= 1 |
| (6, 5)  | (T^2-T+1)                                         | <= 1 |

**Conclusion (rigorous).** rho_chi(S_c) <= 1 for general c. So NS(S_c) contributes at most one
Z[eps]-rank in the target's character, and rho(S_c) <= 10 + 2 = 12 (MW rank of J_c <= 10).

**Open, with suggestive evidence.** Every sample has at least one root of unity in V_eps, and which
sixth root of unity occurs varies with c. Frobenius on a unitary (Hermitian) eigenspace has no
parity constraint forcing such a root, unlike the orthogonal case behind "rho(K3/F_p-bar) is even".
That suggests a genuine algebraic class in V_chi for every c: a rank-1 Z[eps]-local system of
curve classes over the c-plane with mu_6 monodromy, i.e. a mu_6-twisted section of J_c not
pulled back from J_c/sigma. Unproved.

**If it exists, what it gives.** The curves are defined over a cyclic cover B' of the c-plane that
trivializes the monodromy. A horizontal divisor swept by them contributes (3,1) classes through
H^{2,0}(B') in the matching isotypic part. That is a concrete, checkable seed criterion: branch
data of B' -> B.

**Next.**
- (a) Find the class: search for a section of J_c over F_{13^k}(b) with x(b) of degree <= 6
  containing b-exponents not divisible by 3.
- (b) Or a second prime (p = 19, about an hour per c) to see whether some c gives 0. That would
  give rho_chi = 0 generically and rule out NS seeds.

## 12. Hunting the twisted section (checked: `sections.py`, `twisted_sections.py`, `twisted_sections2.py`, `to_msolve.py`, `sections_log.txt`)

**Purely twisted sections.** NS(S_c)_chi != 0 iff the Mordell-Weil group of J_c has a nonzero element
P with P + sigma P + sigma^2 P = O. Equivalently, the twisted abelian surface
A = ker(Res_{F(b)/F(T)} E -> E) has a rational point. Such sections form the lattice L_chi, a
rank-2 lattice with an order-3 isometry, i.e. A2(m). Its minimal height is m = 6 + 2 P.O for the
minimal vector.

**Collinearity.** For such P the three points P(b), P(eps b), P(eps^2 b) on the fibre over T lie on
one line y = lam X + mu. So the cubic 4X^3 - g2 X - g3 - (lam X + mu)^2 has the b-conjugates of
x(b) = x0 + b x1 + b^2 x2 as its roots. This gives
lam^2 = 12 x0, g2 + 2 lam mu + 4 s2 = 0, g3 + mu^2 = 4 s3: 10 unknowns instead of 17.

**Checks.**
- The positive control (g2, g3 built from a random twisted section) yields exactly 6 solutions,
  through both Singular and the msolve bridge.
- The invariant-only P.O = 0 count is exactly 240, the E8 roots of J_c/sigma pulled back.

**Results at a random c, p = 32003.** Empty at a random (c, p) implies empty for generic c in
characteristic 0, with high probability: a generic solution would specialize.

- **No purely twisted section with P.O = 0.** So m >= 8.
- **No purely twisted section with P.O = 1 meeting O over b = 0 or b = infinity** (the
  sigma-fixed fibres).
- **Not completed:** poles over a general T-value (P.O = 1..3, 19 unknowns, msolve out of
  memory), and the full count of all P.O = 0 sections (17 unknowns).

**Status of rho_chi.** Still open: <= 1 rigorously (section 11). If L_chi exists, its minimal
sections meet O at least once, and not only over the sigma-fixed fibres.

**Next options.**
1. *Predict m before searching.* Over F_{13^6}, at c = (10, 5), the Artin-Tate formula gives
   |disc NS| * #Br from the Frobenius data already computed. With NS = U + MW and
   MW ⊇ E8(3) + A2(m), that pins m up to squares and index. Caveat: the result describes the
   F_13-bar lattice; if the class there is a reduction artifact, m will look large or erratic in c.
2. *Shrink the general-pole system.* Fix the pole's T-value by enumerating it over a small prime
   field, giving 18 unknowns with a cheaper Groebner basis per value. Or eliminate mu by hand
   (lam divides g2 q^4 + 12 X0^2 - 12 T X1 X2).

## 13. Artin-Tate (sketch; `artin_tate.py`, `artin_tate_log.txt`). Superseded by section 14

Over F_Q, Q = p^N, the formula #Br * |disc NS(F_Q)| = Q^alpha * prod_{beta != 1} (1 - beta), with
alpha(J_c) = 2, needs N such that *every* root-of-unity eigenvalue becomes 1. Two conditions follow:

- In V_eps the root of unity has order 6.
- In V_1 (the E8 part) Frobenius has order up to 15-30 at p = 13. For example, (8, 9) has a
  degree-8 cyclotomic factor and (2, 10) has Phi_3^2 Phi_5^2.

So N = 6 or 12, as first tried, is not admissible. At admissible N (for example 48 at (10, 5)),
large new square factors appear (Br grows), and the identity
|disc| = 3^9 m^2 / (4 i^2) for MW ⊇ E8(3) + A2(m) leaves m unconstrained. Artin-Tate does not
decide rho_chi or m. Section 14 makes the question moot.

## 14. rho_chi = 0 for general (t, c): no twisted classes, no twisted sections (checked: `picard.py`, `picard_post.py`, `rou_eig.py`, `picard_log.txt`)

More samples at p = 13, t = 1 (`rou_eig.py` reads off which roots of unity are eigenvalues of
Frob/p on V_eps itself):

| c        | det(F/p on V_eps) | root-of-unity eigenvalues on V_eps   |
|----------|-------------------|--------------------------------------|
| (10, 5)  | 1                 | e^(i pi/3)                           |
| (6, 5)   | 1                 | e^(i pi/3)                           |
| (8, 9)   | 1                 | e^(i pi/3)                           |
| (2, 10)  | 1                 | -1                                   |
| (8, 5)   | -1                | 1, -1 (x3)                           |
| (11, 11) | -1                | -1 (x3), e^(5 i pi/3)                |
| (6, 8)   | -1                | -1 (x2), e^(5 i pi/3)                |
| **(4, 1)** | 1               | **none**: R = Q conj(Q) is irreducible of degree 24, all roots on the unit circle (1e-61) |
| (9, 7)   | -1                | -1, e^(5 i pi/3) (x3)                |
| (3, 2)   | -1                | -1                                   |

**Independent check at c = (4, 1)** (`trace_chunks.py`, `check_k7.py`). Q was rebuilt from
k <= 6 plus the functional equation. Its prediction for Tr(F^7 | V_eps)/13^7 is
-(381693752 w + 364569349)/62748517. A separate count over F_{13^7} (63 million fibres, in 48
resumable chunks) gives exactly this value.

**Consequence (rigorous, unconditional).**
- At c = (4, 1), every class in NS(J_c over F_13-bar) has Frobenius eigenvalue p times a root of
  unity, so NS(J_c over F_13-bar)_chi = 0.
- Specialization NS(char 0) -> NS(F_13-bar) is injective and sigma-equivariant, and p = 13 splits
  in Q(eps). So rho_chi(J_(4,1) over Q-bar) = 0.
- The Picard number of a general member is at most that of any member, so rho_chi = 0 for general
  (t, c).
- Hence **NS(S_c)_chi = 0**: J_c has no purely twisted sections at all. This is consistent with
  every search in section 12 coming back empty.

The earlier always-a-root-of-unity pattern was coincidental. 7 of 8 samples have one, and the
eigenvalue varies with c. Hodge theory predicted this: an algebraic class in the Q(eps)-rank-12
part V_eps with Hodge numbers (1, 10, 1) must be orthogonal to two independent periods, so it
imposes two conditions on the two-dimensional c-plane. Twisted classes occur only at isolated c.

**What this rules out.** Seeds through curve classes: a horizontal divisor D whose fibres Gamma_c
have nonzero chi-component in NS(S_c), with or without monodromy (the "H^{2,0}(B')" mechanism of
section 11). Hence also cycle-three's mechanism.

**What remains** (section 9): a horizontal D must work through the Abel-Jacobi / extension term.
In the language of E_P = H^1(C - P):
- a holomorphic 2-form beta on the multisection D;
- pushed through the extension class of E_P, which is the infinitesimal invariant of the normal
  functions P_i - O of the multisection points;
- must give tau modulo exact forms.

Since H^{2,0}(W-bar) = 0, beta is never a pullback from W. Only the individual sheets' normal
functions matter, not their trace, and the trace is all that NS(S_c) sees. Multisections whose
point differences are torsion (the flex 9-section) contribute tr(beta) ^ nabla nu = 0. Hyperplane
sections contribute only h^2.

## 15. Where the seed can still come from (plan; two inputs checked)

**Checked.**
- In v-coordinates the target is
  tau = 2 (v0 + v1 + v2) nabla_t e1 dv0 dv1 dv2, matching A = xy(v0 + v1 + v2) in `vchart.py`.
  To verify: b = v0^2 and c_i = v_i/v0 give db dc1 dc2 = (2/v0) dv0 dv1 dv2.
- In v-coordinates, Aw, Bw and Disc have degrees 7, 12, 24 in each v_i separately. So the
  surfaces over the v_i-lines (the other two v's fixed) are **elliptic K3 surfaces**.
  At random points mod 32003 (t = 1) they have 24 I1 fibres and a smooth j = 0 fibre at
  v_i = infinity (the coefficient of v_i^8 in Aw vanishes identically). Trivial lattice U, so
  rho = 2 + MW rank.

**Candidate mechanisms, in order of how concrete they are.**

1. *Abel-Jacobi horizontal seeds* (sections 9 and 14). Data needed: a multisection D of Z -> W
   whose sheet differences are non-torsion, with h^{2,0}(D~) >= 6 per character, and a beta in
   H^{2,0}(D~) satisfying pi_*(beta ^ nabla nu) = tau mod exact, where nu is the normal function
   3P - H|_C. This is section 10.2 (E_P = H^1(C - P)). Its first test case is cycle-three, but
   there the multisections are the E8 sections over a W(E8) monodromy cover, so the calibration
   itself is heavy.
2. *NS seeds for other fibrations of W.* The b-line (radial) fibration is now excluded. The three
   coordinate K3 fibrations remain: a sub-local system of MW(K_{v_j, v_k}) over the (v_j, v_k)-plane,
   with finite monodromy cover B', seeds if H^{2,0}(B') has a part in the target's h-character.
   First measurement: the generic MW rank of K_{v0,v1}. `sections_k3.py` counts height-4
   sections; a K3 point count would need k up to about 11 and is out of reach at p = 13. The one
   run so far, msolve at p = 32003 with 12 unknowns and 1.9 GB, was still going after 60 min
   when the machine restarted. No result yet.
3. *Vertical over a surface Sigma not inside Delta_W.* Bounded searches (sections 6 and 7) are
   uninformative by nature.

## 16. The coordinate K3 fibrations: NS = U + A2(2), all from u_i = 0 (checked: `k3_picard.py`, `k3sec.gp`, `sections_k3.py`, `k3_sections_origin.py`, `k3_log.txt`)

K_{v0,v1} is the elliptic K3 eta^2 = xi^3 + Aw xi + Bw over the v2-line (section 15).

**Upper bound (rigorous).**
- Setup: point counts over F_{5^k}, k <= 10, at the six good points of F_5^2. The functional
  equation's sign is fixed by consistency: the wrong sign puts roots off the unit circle by 0.17.
- Result: at (2, 1) and (3, 4) the 20-dim part has characteristic polynomial
  (T-1)(T+1) * (irreducible of degree 18), so rho(F_5-bar) = 4. The other good points are special
  (6 or 8).
- Hence rho(K_{v0,v1}) <= 4 for general (v0, v1, t).

**Artin-Tate at (2, 1).**
- Over F_25 every root of unity becomes 1, and #Br * |disc NS| = 12.
- Br has square order and MW is even with minimum norm >= 4, which forces NS = U + A2(2) and Br = 0.
- A brute-force search over F_25 then finds exactly the six height-4 sections. The control with a
  planted section passes.

**Characteristic 0.** At a random point mod 32003, sections with deg xi <= 2 form a zero-dimensional
set of exactly 6 points. So the generic MW contains six height-4 sections, giving rank 2,
rho = 4 and MW = A2(2).

**Their origin.**
- The line u2 = 0 meets every fibre cubic of K_{v0,v1} in three points P_1, P_2, P_3, independent
  of v2: the roots of (1+v0^6) r^3 + 1/2 v0 v1 r^2 + (1+v1^6), with r = u0/u1.
- Their differences d_ij are non-torsion: a K3 with only I1 fibres has torsion-free MW and no
  height-0 sections. They sum to zero and are permuted by the cubic's Galois group, so they span
  rank 2. With rho <= 4, **NS(K_{v0,v1}) ⊗ Q = U + <d_ij> rigorously** for general (v0, v1, t).
- The six sections found are the d_ij. Their field of definition matches the binary cubic's
  splitting type at 8 of 8 random points (types 1^3, 1+2 and 3 all occur).

**Consequence (sketch).**
- Curves on K_{v0,v1} have classes in span(F, P_1, P_2, P_3). So the NS-route (E_2^{2,2})
  contribution of any horizontal divisor for this fibration equals that of a combination of
  vertical divisors and the divisor {u2 = 0}, weighted by forms on the S3-cover B' = {cubic's root}.
- {u2 = 0} is the exceptional divisor over the surface Sigma = {X2 = Y2 = 0} ∩ X (v2 = Y2/X2 blows
  up X2 = Y2 = 0). B' is the image of Sigma.
- The Gysin map of a P^1-bundle E -> Sigma factors through H^0(Sigma): pi_* j_* = i_* rho_*. So it
  gives only [Sigma] = h^2. Hence **no seed through NS of the coordinate K3 fibrations**, by the
  cyclic symmetry for all three.

**Status of the seed question.**
- Closed:
  - NS-routes for the radial fibration (sections 11 and 14) and for the three coordinate K3
    fibrations (this section);
  - the discriminant divisor (section 8);
  - divisors over curves of the r-plane (section 4).
- Open:
  - Abel-Jacobi / extension terms of horizontal divisors (section 14);
  - vertical divisors over surfaces Sigma ⊂ W outside Delta_W (section 9.1).

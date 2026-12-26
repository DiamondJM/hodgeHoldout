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

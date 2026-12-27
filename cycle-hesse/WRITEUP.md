### No seed from curve classes: what fails for `cycle-hesse`, and what is left

*Prepared with the assistance of an AI agent (Claude Code); computations and arguments by the agent, reviewed by me. Labels: **rigorous** (complete argument plus computation), **sketch** (argument written out, not independently checked), **evidence** (computational, not proved). Nothing here is a certificate or a Lean proof.*

#### Summary

Following the reduction to one seed (benediamond's first comment above: the rank-$`76`$ variation is irreducible, so one family of divisors with nonzero Gysin projection suffices), we looked for that divisor among the mechanisms that worked for `cycle-three`. All of them fail for `cycle-hesse`:

1. **The radial surfaces $`S_c`$ carry no algebraic classes in the target's character** (rigorous). $`\rho_\chi(S_c)=0`$ for general $`(t,c)`$. So `cycle-three`'s mechanism, curve classes on the surface fibres, has nothing to work with.
2. **The coordinate K3 fibrations have $`\mathrm{NS}=U\oplus A_2(2)`$, and all of it comes from the exceptional divisors $`u_i=0`$** (rigorous, plus a sketch for the consequence). These divisors lie over $`X_i=Y_i=0`$ and contribute only $`h^2`$.
3. **The discriminant divisor contributes no $`(3,1)`$ class** (sketch).
4. **Bounded-denominator searches for a primitive are uninformative** (evidence). The same searches fail on `cycle-three`'s own target, which is proved supported.

What is left is the Abel–Jacobi (extension) term of a horizontal divisor and vertical divisors over surfaces outside the discriminant. Details follow.

This is complementary to benediamond's moving-cubic reduction above: that comment isolates an integration problem in cone coordinates, while the results here concern which divisors can carry the support at all.

#### Setup

Chart: $`v_i=Y_i/X_i`$, $`u=(X_0^2:X_1^2:X_2^2)`$, base $`W=(b,c_1,c_2)=(v_0^2,\,v_1/v_0,\,v_2/v_0)`$. The fourfold fibres over $`W`$ in plane cubics

$$
U=\sum_i (1+v_i^6)\,u_i^3+\tfrac12\sum_i v_iv_{i+1}\,u_i^2u_{i+1}+t\,u_0u_1u_2 ,
$$

with Jacobian $`y^2=4x^3-g_2x-g_3`$, where $`g_2,g_3`$ are Aronhold invariants in $`\mathbb Q[T=b^3,c_1,c_2]`$. The fibre residue is a constant multiple of $`dx/y`$; we checked this against a direct Griffiths–Dwork reduction. The target is, up to a constant,

$$
\tau=b\,(1+c_1+c_2)\,\nabla_t e_1\,db\wedge dc_1\wedge dc_2=2\,(v_0+v_1+v_2)\,\nabla_t e_1\,dv_0\wedge dv_1\wedge dv_2 ,
$$

matching $`A=(X_0X_1X_2)^2\,(Y_0/X_0+Y_1/X_1+Y_2/X_2)`$. The discriminant $`\Delta_W`$ is irreducible of degree $`60`$ ($`\deg_T 12`$, $`\deg_c 48`$), and its general fibre is $`I_1`$.

For fixed $`c`$, the $`b`$-line part is the elliptic surface $`S_c`$, with Weierstrass degrees $`(9,18)`$ in $`b`$, $`\chi=3`$ and $`p_g=2`$. Its Jacobian $`J_c`$ is the cyclic base change $`T=b^3`$ of a rational elliptic surface. The symmetry $`\sigma\colon b\mapsto\varepsilon b`$ splits $`H^2=V_1\,(10)\oplus V_\varepsilon\,(12)\oplus V_{\varepsilon^2}\,(12)`$. The target's character is the $`\varepsilon`$-part: $`b\,e_1\,db`$ is the holomorphic form in $`V_\varepsilon`$.

#### 1. $`\rho_\chi(S_c)=0`$ for general $`(t,c)`$ (rigorous)

**Method.**
- Count points on $`J_c`$ over $`\mathbb F_{13^k}`$ for $`k\le 6`$, one fibre per Frobenius orbit, with PARI's `ellcard`.
- Lefschetz for $`\mathrm{Frob}^k\circ\sigma^j`$ gives the traces on $`V_\varepsilon`$.
- Newton's identities and the functional equation give $`Q(T)\in\mathbb Q(\varepsilon)[T]`$, the characteristic polynomial of $`\mathrm{Frob}/p`$ on $`V_\varepsilon`$.
- Every class in $`\mathrm{NS}`$ over $`\overline{\mathbb F}_p`$ has eigenvalue $`p`$ times a root of unity. So the number of roots of unity among the roots of $`Q`$ bounds $`\rho_\chi`$ over $`\overline{\mathbb F}_p`$, unconditionally.

**The decisive sample.** At $`c=(4,1)`$, $`p=13`$, $`t=1`$, $`Q`$ has **no** root of unity among its roots: $`R=Q\cdot\overline Q`$ is irreducible of degree $`24`$, and all its roots lie on the unit circle to $`10^{-61}`$.

- **Independent check.** $`Q`$, built from $`k\le 6`$, predicts $`\mathrm{Tr}(F^7\mid V_\varepsilon)/13^7=-(381693752\,\varepsilon+364569349)/62748517`$. A separate count over $`\mathbb F_{13^7}`$ (63 million fibres) gives exactly this value.
- **Conclusion.** Specialization of $`\mathrm{NS}`$ is injective and $`\sigma`$-equivariant, and $`13`$ splits in $`\mathbb Q(\varepsilon)`$. So $`\rho_\chi(J_{(4,1)}/\overline{\mathbb Q})=0`$, hence $`\rho_\chi=0`$ for general $`(t,c)`$.

**Other samples.** The other 9 values of $`c`$ at $`p=13`$ do have roots of unity in $`V_\varepsilon`$, and which ones varies with $`c`$ ($`e^{i\pi/3}`$, $`-1`$, $`1`$, …). We first took this as a hint of a genuine class, but it is a reduction effect. Hodge theory predicts it: an algebraic class in $`V_\varepsilon`$, a $`\mathbb Q(\varepsilon)`$-structure of rank $`12`$ with Hodge numbers $`(1,10,1)`$, must be orthogonal to two independent periods. That is two conditions on a two-parameter family, so such classes occur only at isolated $`c`$.

**Consistent with direct searches.** There are no purely twisted sections ($`P+\sigma P+\sigma^2P=O`$) of height $`6`$, and none of height $`8`$ that meet $`O`$ over the $`\sigma`$-fixed fibres $`b=0,\infty`$. This comes from Gröbner bases of a collinearity system mod $`32003`$, with positive and negative controls.

**Consequence.** A horizontal divisor $`D`$ whose curves $`\Gamma_c\subset S_c`$ have nonzero $`\chi`$-component in $`\mathrm{NS}(S_c)`$ does not exist, with or without monodromy over the $`c`$-plane. This is the mechanism behind `cycle-three`'s support.

#### 2. The coordinate K3 fibrations (rigorous plus a sketch)

In $`v`$-coordinates the Weierstrass coefficients have degrees $`(7,12)`$ in each $`v_i`$ separately. So the surfaces $`K`$ over the $`v_i`$-lines, the other two $`v`$'s fixed, are **elliptic K3 surfaces**. At random points they have $`24`$ fibres of type $`I_1`$ and a smooth $`j=0`$ fibre at $`v_i=\infty`$. These give fibrations of $`W`$ not covered by section 1.

- **$`\rho(K)\le 4`$ for general $`(v_0,v_1,t)`$** (rigorous). Point counts over $`\mathbb F_{5^k}`$, $`k\le 10`$, at $`(v_0,v_1)=(2,1)`$ and $`(3,4)`$ give $`(T-1)(T+1)`$ times an irreducible factor of degree $`18`$. The other sign of the functional equation is ruled out by roots off the unit circle.
- **$`\mathrm{NS}\otimes\mathbb Q=U\oplus A_2(2)`$ generically** (rigorous).
  - The line $`u_2=0`$ meets every fibre cubic in the same three points, independently of $`v_2`$: the roots of $`(1+v_0^6)\,r^3+\tfrac12 v_0v_1\,r^2+(1+v_1^6)`$, with $`r=u_0/u_1`$.
  - Their differences are non-torsion: a K3 with only $`I_1`$ fibres has torsion-free Mordell–Weil group and no height-$`0`$ sections.
  - The differences are permuted by the cubic's Galois group, so they span rank $`2`$, which is all of $`\mathrm{NS}`$ by the bound.
- **Cross-checks** (evidence).
  - Artin–Tate over $`\mathbb F_{25}`$ at $`(2,1)`$ gives $`\#\mathrm{Br}\cdot|\mathrm{disc}\,\mathrm{NS}|=12`$, which forces $`U\oplus A_2(2)`$ with $`\mathrm{Br}=0`$.
  - Over $`\mathbb F_{25}`$, exactly six height-$`4`$ sections exist.
  - In characteristic $`0`$, at random points mod $`32003`$, the six sections of height $`4`$ have a field of definition that matches the binary cubic's splitting type at 8 of 8 points.
- **Consequence** (sketch).
  - The NS-route contribution of any horizontal divisor for this fibration equals that of vertical divisors plus the divisor $`\{u_2=0\}`$, weighted by forms on the $`S_3`$-cover given by the cubic's roots.
  - $`\{u_2=0\}`$ is the exceptional divisor over the surface $`X_2=Y_2=0`$ of the fourfold.
  - The Gysin map of a $`\mathbb P^1`$-bundle over a surface factors through $`H^0`$ of the surface, so it gives only $`h^2`$.
  - By cyclic symmetry the same holds for all three coordinate fibrations.

#### 3. The discriminant divisor (sketch)

$`D=\pi^{-1}(\Delta_W)`$ is irreducible, and its general fibre is an irreducible nodal cubic (checked at random points, for $`t=0`$ and $`t=1`$). Its resolution is birational to a conic bundle over $`\Delta_W`$, so $`H^{2,0}(\tilde D)`$ is pulled back from the resolution of $`\Delta_W`$. Pushing forward through $`\pi`$ lands in $`H^{0,2}(\overline W)=0`$. So $`D`$ gives no $`(3,1)`$ class. The same argument kills any divisor whose general fibre over its image in $`W`$ is rational.

#### 4. Bounded searches are uninformative (evidence)

We set up the Gauss–Manin form of the support criterion: $`\tau=\nabla\beta`$ with $`\beta`$ in the rank-$`2`$ system $`E`$ of the fibre cubics, poles allowed on a surface $`\Sigma\subset W`$. We validated it in all $`10`$ coefficient directions.

- **The searches.**
  - A three-variable search used up to $`6400`$ unknowns.
  - A two-variable reduction used up to $`9504`$ unknowns. It keeps $`\beta_b`$ free and imposes $`b`$-exactness in $`H^1(\mathbb A^1_b\setminus\Delta_c,E)`$ at random $`c`$.
- **Result.** Both find no primitive for the target, and none for **`cycle-three`'s own target** transported to this chart. That target is proved supported.
- **Why.** These searches only see vertical divisors. `cycle-three`'s support is horizontal, through curve classes on $`S_c`$. So a negative result says nothing, and section 1 shows that the horizontal mechanism that rescued `cycle-three` is absent here.

#### What remains open

- **The Abel–Jacobi / extension term of a horizontal divisor.**
  - Data: a multisection $`D`$ of the cubic fibration whose sheets differ by non-torsion points, with $`h^{2,0}(\tilde D)\ge 6`$ per character, and $`\beta\in H^{2,0}(\tilde D)`$ with $`\pi_*(\beta\wedge\nabla\nu)=\tau`$ modulo exact forms. Here $`\nu`$ is the normal function of $`3P-H`$ on the fibre cubics.
  - Since $`H^{2,0}(\overline W)=0`$, $`\beta`$ is never pulled back from $`W`$. So this term is invisible to $`\mathrm{NS}`$ of any surface fibre.
  - Two natural candidates are excluded:
    - the flex 9-section, whose sheets differ by $`3`$-torsion;
    - hyperplane sections, which contribute only $`h^2`$.
- **Vertical divisors over a surface $`\Sigma\subset W`$ outside $`\Delta_W`$**, through $`H^1(\Sigma,E)^{2,0}`$. Bounded searches cannot rule these out (section 4).

Ideas for a multisection with non-torsion sheet differences, or for a different fibration of the fourfold where the target becomes untwisted, would be the most useful input.

#### Reproducing

Scripts and logs are in [`cycle-hesse/`](https://github.com/DiamondJM/hodgeHoldout/tree/claude/quirky-brown-awoyeo/cycle-hesse) (`NOTES.md` sections 6–16):

- section 1: `picard.py`, `picard_post.py`, `rou_eig.py`, `trace_chunks.py`, `check_k7.py`, `picard_log.txt`;
- section 1 searches: `twisted_sections*.py`, `sections_log.txt`;
- section 2: `k3_picard.py`, `k3sec.gp`, `sections_k3.py`, `k3_sections_origin.py`, `k3_log.txt`;
- section 3: `disc_fibre.py`;
- section 4: `pde_search.py`, `reduce2.py`, with logs.

Tools: PARI (cypari2), python-flint, Singular, msolve.

---
_Generated by [Claude Code](https://claude.ai/code)_

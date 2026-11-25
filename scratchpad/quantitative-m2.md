# Quantitative M2 and far-zone pockets of the 2D soft one-wave problem

**Continuation:** [the completed-square trace bound](quantitative-trace.md)
now proves one-wave uniqueness for **\(kR<0.92\)** with an exact rational
certificate. It supersedes this note's exploratory \(0.37\) calculation.
Review found that `quantitative_m2_bound.py` omitted the infinite tail of
\(G^2\) and assumed a tail-weight lower bound without proof. Its numerical
tables below remain diagnostics, not certified upper bounds. The new
certificate includes all tails and avoids Robin-root calculations.

**Question.** Target claim (T): for every sound-soft obstacle \(D\subset B_R\subset\mathbb R^2\), the total
field \(u=e^{ikx\cdot d}+u^s\) has no pocket (a bounded \(W\) with \(u=0\) on \(\partial W\)) inside
\(\{|x|\ge\rho\}\), for some explicit \(\rho=\rho(R,k)\). The proposed route: truncate the outgoing
expansion, prove an effective form of Theorem M2 ([theorem-m2d.md](theorem-m2d.md)), and compare
rates.

**Labels.** [P] proved here. [P mod X] proved with X as the only outside input.
[P+F] an analytic estimate evaluated experimentally in 20-digit mpmath floating point;
the old implementation has the tail gaps noted above, so this label does not
certify a numerical inequality.
[H] heuristic. [N] numerical.

Scripts: `quantitative_m2_bound.py` (about 12 min) and `quantitative_m2_check.py` (output `quantitative_m2_check.txt`). Run with python -I and mpmath. Results are in §3.4.

## Verdict at a glance

| Statement | Status |
|---|---|
| BKKP (arXiv:2610.28477) is **non-effective**; no effective Bessel Ax–Schanuel or zero count usable here exists in the literature I checked | literature, §1 |
| The truncation + effective-M2 route is **circular**. The needed lower bound \(\varepsilon(N)\gg(R/\rho)^N\), uniform in the coefficients, is *equivalent* to (T) itself | [P] (precise form in §2) |
| **Uniform energy bound** for all soft \(D\subset B_R\) whenever \(kR<j_{0,1}=2.4048\): \(\|u\|_{H^1(B_{R_1}\setminus D)}\) and all \(\beta_n\) bounded independently of \(D\), with explicit constants | **[P]** (§3); numerical evaluations exploratory |
| **(T) for \(kR<j_{0,1}\)**, in the strong form \(u\neq0\) outside some uniform radius | **[P]** from (B) and decay; radii in table §3.4 exploratory |
| Corollary: one-wave uniqueness for every soft reference with \(kR<0.37\) | Exploratory here; superseded by the [exact 0.92 certificate](quantitative-trace.md) |
| For \(kR>j_{0,1}\) the \(H^1\) bound fails: near-resonant cavities | [H], standard physics |
| Uniform bound on \(\sup_{|x|=R_1}|u^s|\) (or on \(\beta_n\)) for \(kR>j_{0,1}\) | **open**. This is the precise block for (T) at large \(kR\) (§4) |

---

## 1. Literature (Task 1)

* **BKKP itself.** Verified from the PDF. The paper proves (i) o-minimal definability of the
  Hankel functions with their oscillation removed, in \(\mathbb R_{\mathcal G,\exp}\) (van den
  Dries–Speissegger); (ii) a Pila–Wilkie-type count \(C(V,\kappa,\epsilon)H^\epsilon\) of Bessel
  special points (Thm 1.2); (iii) Ax–Schanuel (Thm 1.4), via Blázquez-Sanz–Casale–Freitag–Nagloo.
  The authors say explicitly: *"Our argument does not render effective constants"* (after Thm 1.2,
  and again after Thm 1.5). Thm 1.4 is a transcendence-degree statement, qualitative by nature.
  **Nothing in BKKP gives a zero count or a lower bound for \(u_N\).**
* **Effective zero counting for Noetherian/Pfaffian functions.** These are Khovanskii (fewnomials,
  Pfaffian chains), Gabrielov (multiplicity on trajectories of polynomial vector fields), Gabrielov–
  Vorobjov, and Binyamini–Novikov (multiplicity of Noetherian intersections; polynomial in degree for
  fixed ambient dimension).
  * The restriction \(u_N|_\gamma=A\,H_0(kr)+B\,H_1(kr)+e^{ikx\cdot d}\) to an **algebraic** arc lies
    in a fixed Noetherian ring (generators \(z,r,e,H_0,H_1\)) with degree \(O(N)\) in \(A,B\).
  * So these results give a zero count \(Z(N)\le C\,N^{c}\) in a fixed complex neighbourhood of a
    **fixed algebraic** arc, with **non-uniform** dependence on the curve. They say nothing on
    transcendental arcs, and pocket boundaries are in general transcendental.
  * In any case \(Z(N)\ge2N\) for typical members (a trigonometric polynomial of degree \(N\) on a
    circle arc), so Remez-type inequalities lose at least a geometric factor \(c(\gamma)^{N}\).
* **Remez/Bernstein for functions of bounded valency** (Yomdin, Roytwarf–Yomdin Bernstein classes;
  Nazarov–Sodin–Volberg for exponential sums). These give
  \(\sup_\gamma|f|\ge(c\,\ell/\mathrm{diam}\,U)^{Z}\sup_U|f|\). They need a normalization
  \(\sup_U|f|\gtrsim1\) on a complex neighbourhood \(U\). §2 shows that this normalization is
  exactly what is unavailable.
* **Nesterenko/Shidlovskii measures of algebraic independence** (E-functions, Bessel at algebraic
  points). These need algebraic arguments and algebraic coefficients, with a height. Our \(\beta_n\)
  are arbitrary complex numbers with no height, so they do not apply.
* **Is (T) in the literature?** I found no statement of (T). Colton–Kress (*Inverse acoustic and
  electromagnetic scattering theory*, §5.1) and the Colton–Sleeman / Gintides / Stefanov–Uhlmann
  small-ball results need **both** obstacles in a known ball. They use the Faber–Krahn argument of
  §3.5 below, not a far-zone zero-free region. The "non-scattering" literature (Blåsten–Päivärinta–
  Sylvester corners, Salo–Shahgholian free boundaries, Cakoni–Vogelius) concerns penetrable media,
  not Dirichlet pockets.
  * The uniform energy bound of §3 is elementary, but I did not find it stated. It is in the spirit
    of the "uniform in the domain" Dirichlet bounds of Šverák / Bucur–Buttazzo, with a DtN boundary
    term.

## 2. Why the truncation + effective-M2 route cannot work (Task 2)

Fix \(D\) and suppose \(u=0\) on an analytic arc \(\gamma\subset\{|x|\ge\rho\}\). Write
\(u_N=e^{ikx\cdot d}+\sum_{|n|\le N}\beta_nH_n e^{in\theta}\).

**(a) The normalization problem [P].**

* On \(\gamma\), and on a complex neighbourhood \(U\) of it, \(u_N=-(u-u_N)\). So
  \(\sup_U|u_N|\le\delta_N\sim C(R'/\rho)^N\).
* So any Remez/Bernstein/zero-counting inequality of the form
  \(\sup_\gamma|u_N|\ge e^{-c(N)}\sup_U|u_N|\) is **vacuous**: both sides are \(O(\delta_N)\).
* A useful statement must be normalized by the plane-wave coefficient. It must be a lower bound for
  the **best approximation error**
  \[
  e_N(\gamma;\mathcal B)=\inf_{\beta\in\mathcal B}\ \sup_\gamma\Big|e^{ikx\cdot d}+\sum_{|n|\le N}\beta_nH_n(kr)e^{in\theta}\Big|,
  \]
  where \(\mathcal B\) is the set of admissible coefficient vectors.

**(b) Unconstrained coefficients: \(e_N\to0\) geometrically [P, Runge].**

* Take \(K=\gamma\), or \(K=\overline W\) for a closed curve \(\partial W\) not surrounding
  \(B_R\). Then \(\mathbb R^2\setminus K\) is connected and \(K\cap\overline B_R=\emptyset\).
* Runge's theorem for Helmholtz then says that the radiating multipoles at \(0\) are dense in the
  Helmholtz solutions near \(K\).
* So \(e_N(\gamma;\mathbb C^{2N+1})\to0\), and at a geometric rate \(q(\gamma)^N\) (Walsh). This is
  seen numerically in theorem-m2d.md T7: a residual of \(10^{-9}\) at \(N=5\).
* Theorem M2 gives \(e_N>0\) for each fixed \(N\). By compactness on bounded coefficient sets it is
  positive with a non-explicit constant. It **cannot** give a rate slower than geometric.

**(c) The rate comparison is a tautology [P].**

* By the Bernstein–Walsh mechanism (best approximants \(p_N\), with \(p_N-p_{N-1}\) small on \(K\),
  summed outward), a geometric rate \(q\) on \(K\) is equivalent to analytic continuation of the
  approximated function (a Helmholtz extension of \(-e^{ikx\cdot d}|_\gamma\)) as a radiating field to
  the corresponding "level region".
* For a genuine nodal arc, that extension **is** \(u^s\), which is radiating on \(|x|>R\). This
  gives exactly the rate \(R/\rho\) of the truncation tail.
* Hence "\(\varepsilon(N)\gg(R/\rho)^N\) for all \(\beta\in\mathcal B\)" holds **iff** no
  \(\beta\in\mathcal B\) produces a nodal arc, which is (T) itself.
* The heuristic polynomial analogue (\(H_ne^{in\theta}\approx c_n\bar z^{-n}\)) makes this vivid. A
  disk pocket of radius \(a\) at distance \(\rho\) has Walsh rate \(a/\rho\), against the tail
  \(R/\rho\). That "excludes pockets larger than \(D\)", but only because the disk eigenfunction is
  entire. For a general pocket, the rate is set by the singularities of the continued eigenfunction:
  lead 7 of [unconditional-leads.md](unconditional-leads.md), which is unsolved.

**(d) Coefficient constraints do not rescue it.**

* Nothing distinguishes admissible \(\beta\) except norm bounds. There is no height and no
  algebraicity.
* With a norm bound, \(e_N(\gamma;\mathcal B)\) decreases to
  \(e_\infty=\inf_{D}\sup_\gamma|u_D|\). Whether that is positive is again (T).
* Moreover, the norm bound itself is only available for \(kR<j_{0,1}\) (§3). There the zero-free
  argument already gives (T) directly, without M2.

**Conclusion of §2.** An effective M2 can only help at intermediate distances
\(R<\rho<\rho_{\rm triv}\). Even there it would need a lower bound on best approximation that
encodes the full non-existence statement. No known effective transcendence result gives anything
uniform over the coefficient vector. **The proposed route fails, for structural reasons, not for
lack of constants.**

## 3. The direct route: a uniform bound for \(kR<j_{0,1}\) (Task 3)

### 3.1 Set-up

* Let \(D\) be a soft obstacle (\(C^2\) boundary) with \(\overline D\subset B_{R_1}\). Put
  \(x_1=kR_1\) and \(\Gamma=\{|x|=R_1\}\).
* Extend \(u\) by \(0\) in \(D\). Then \(u\in H^1(B_{R_1})\).
* Fourier modes on \(\Gamma\): \(u_n=\frac1{2\pi}\int u(R_1,\theta)e^{-in\theta}d\theta\). The
  incident coefficients are \(a_n=i^ne^{-in\alpha}\), so \(|a_n|=1\).
* Outgoing DtN on \(\Gamma\): \(\Lambda_n=kH_n'(x_1)/H_n(x_1)\). Write
  \[
  h_n:=-x_1\operatorname{Re}\frac{H_n'}{H_n}(x_1)=-\frac{x_1}{2}\frac{(|H_n|^2)'}{|H_n|^2}>0,\qquad
  t_n:=R_1\operatorname{Im}\Lambda_n=\frac{2}{\pi|H_n(x_1)|^2}>0 .
  \]
  Positivity of \(h_n\) is Nicholson's monotonicity (N) of [soft-disk-2d.md](soft-disk-2d.md).
  The formula for \(t_n\) is the Wronskian.
* On \(\Gamma\), \(\partial_ru=\Lambda u+g\) with \(g=\partial_rP-\Lambda P\), and
  \(R_1g_n=-2ia_n/(\pi H_n(x_1))\).
* Green's identity (with \(u=0\) on \(\partial D\)) gives, for
  \(a(w,w):=\int_{B_{R_1}}(|\nabla w|^2-k^2|w|^2)-\int_\Gamma\bar w\,\Lambda w\),
  \[
  a(u,u)=\int_\Gamma \bar u\, g\,ds. \tag{E}
  \]
* For \(\lambda\ge0\), \(\operatorname{Re}a-\lambda\operatorname{Im}a=\sum_nL_n(u_n)\), with
  \[
  L_n(f)=2\pi\Big[\int_0^{R_1}\big(|f'|^2+\tfrac{n^2}{r^2}|f|^2-k^2|f|^2\big)r\,dr+\tilde h_n|f(R_1)|^2\Big],\qquad
  \tilde h_n=h_n+\lambda t_n .
  \]

### 3.2 Coercivity lemma [P]

Let \(s_n(\tilde h)\) be the first eigenvalue (in units \(1/R_1\)) of the mode-\(n\) radial Robin
problem \(f'(R_1)+\frac{\tilde h}{R_1}f(R_1)=0\) on the disk. Then
\(L_n\ge\theta_n\,\mathrm{Num}_n\), where \(\theta_n=1-x_1^2/s_n^2\) and \(\mathrm{Num}_n\) is
\(L_n\) without the \(-k^2\) term.

* \(s_n\) increases with \(\tilde h\), from \(j'_{n,1}\) (Neumann; \(j'_{0,1}:=0\)) to \(j_{n,1}\)
  (Dirichlet).
* Hence \(\theta_n>0\) iff \(\tilde h_n>-x_1J_n'(x_1)/J_n(x_1)\). This requires \(x_1<j_{n,1}\).
* For \(n\ge2\) one has \(\theta_n\ge1-x_1^2/j'^2_{2,1}>0\) whenever \(x_1<j_{0,1}<j'_{2,1}=3.054\).
* **With \(\lambda=0\):** the mode-0 condition reduces exactly to \(Y_0(x_1)<0\), i.e.
  \(x_1<y_{0,1}=0.8936\). Verified by the identity \(J_1Y_0-J_0Y_1=2/(\pi x)\). The script checks
  the sign change.
* **With \(\lambda\to\infty\):** \(\tilde h_0\to\infty\), and the condition becomes
  \(x_1<j_{0,1}\).

So **for every \(x_1<j_{0,1}\) there is a \(\lambda\) with \(\theta:=\min_n\theta_n>0\)**,
independently of \(D\).

### 3.3 Theorem U (uniform bound) [P]

Let \(kR_1<j_{0,1}\), and choose \(\lambda\) with \(\theta>0\). For every soft \(D\) with
\(\overline D\subset B_{R_1}\),
\[
\Big(\sum_n2\pi\tilde h_n|u_n|^2\Big)^{1/2}\le E:=\frac{\sqrt{1+\lambda^2}}{\theta}\,G,\qquad
G^2=\sum_{n\in\mathbb Z}\frac{8}{\pi|H_n(x_1)|^2\tilde h_n}.
\]
Moreover:

* \(\theta\,\|\nabla u\|^2_{L^2(B_{R_1}\setminus D)}\le E^2\);
* \(\beta_n=(u_n-a_nJ_n(x_1))/H_n(x_1)\);
* for \(|x|\ge\rho\), \(P=k\rho\ge x_1\),
\[
|u^s(x)|\le E\Big(\sum_n\frac{c_n^2}{2\pi\tilde h_n}\Big)^{1/2}+\sum_n|J_n(x_1)|c_n,\qquad
c_n=\frac{|H_n(P)|}{|H_n(x_1)|}. \tag{B}
\]

*Proof.*

1. Apply \(\operatorname{Re}-\lambda\operatorname{Im}\) to (E). The left side is
   \(\ge\theta\sum2\pi\tilde h_n|u_n|^2\) by §3.2.
2. The right side is at most \(\sqrt{1+\lambda^2}\,|\int_\Gamma\bar ug|\le\sqrt{1+\lambda^2}\,G\,
   (\sum2\pi\tilde h_n|u_n|^2)^{1/2}\), by Cauchy–Schwarz.
3. For (B): \(u^s=\sum\beta_nH_n(kr)e^{in\theta}\) on \(|x|>R_1\), and \(|H_n(kr)|\) decreases in
   \(r\) by (N). Apply Cauchy–Schwarz to the \(u_n\)-part. \(\square\)

**Non-constructive companion [P].** The same conclusion (finite but unspecified bounds) follows by
compactness.

* Suppose \(\|u_j\|_{H^1}\to\infty\), and normalize \(w_j=u_j/\|u_j\|\).
* The imaginary part of (E) forces the trace of the weak limit \(w\) to vanish, so
  \(w\in H^1_0(B_{R_1})\).
* The real part gives \(\|\nabla w\|^2\le k^2\|w\|^2\) and \(\|w\|^2\ge1/(1+k^2)\). This contradicts
  \(\lambda_1(B_{R_1})=(j_{0,1}/R_1)^2>k^2\).
* This shows that **\(j_{0,1}\) is the natural threshold** of the method. Only a closed Dirichlet
  cavity with \(\lambda_1\le k^2\) can break the bound, and Faber–Krahn forbids one inside
  \(B_R\) when \(kR<j_{0,1}\).

### 3.4 Numbers [P+F]

For each \(t=kR\), the script optimizes over \(x_1\in(t,j_{0,1})\) (an 8-point grid) and
\(\lambda\in\{0,1,4,16,64,256\}\). It then finds the smallest \(P=k\rho\) with (B) \(<1\). Modes
\(|n|\le40\) are summed explicitly. The tail uses \(c_{n+1}/c_n\le(2n/P+1)/(2n/x_1-1)\) and
\(|J_n(x_1)|\) monotone. **Audit correction:** the script omitted the
\(G^2\) tail and did not justify its lower bound on the tail weights.
These evaluations are exploratory even though the observed tails are small.

| \(kR\) | \(P=k\rho\) (zero-free radius) | best \(x_1=kR_1\) | \(\lambda\) | \(\theta\) | \(E\) |
|---:|---:|---:|---:|---:|---:|
| 0.05 | 2.846 | 0.312 | 1 | 0.925 | 2.70 |
| 0.1 | 3.499 | 0.356 | 1 | 0.907 | 2.90 |
| 0.2 | 5.116 | 0.445 | 1 | 0.868 | 3.31 |
| 0.3 | 7.229 | 0.534 | 1 | 0.824 | 3.77 |
| 0.5 | 13.56 | 0.712 | 1 | 0.725 | 4.84 |
| 0.8 | 28.02 | 0.978 | 4 | 0.752 | 9.99 |
| 1.0 | 42.53 | 1.156 | 4 | 0.670 | 11.9 |
| 1.5 | 139.7 | 1.601 | 16 | 0.523 | 37.9 |
| 2.0 | 768.3 | 2.045 | 16 | 0.233 | 92.5 |
| 2.3 | 13058 | 2.312 | 256 | 0.073 | 1399 |
| 2.38 | (coarse grid found none; Theorem U still applies with larger \(\lambda\), \(x_1\) closer to \(t\)) | | | | |

* Sanity check: \(\lambda=0\) gives \(\theta_0=+0.090\) at \(x_1=0.85\) (where \(Y_0<0\)) and
  \(\theta_0=-0.078\) at \(x_1=0.93\) (where \(Y_0>0\)). This matches the criterion of §3.2.
* Growth: \(P\) grows about like \(E^2\), from 3.5 at \(kR=0.1\) to 43 at \(kR=1\). It blows up as
  \(kR\to j_{0,1}\), where \(\theta\to0\). The bound is crude; it controls only the triangle inequality over modes.
* **The table is not optimal.** The \(x_1\)-grid is coarse. `quantitative_m2_check.py` (output
  `quantitative_m2_check.txt`) gives, as a function of \(x_1\) alone (\(\lambda=1\)):

  | \(x_1=kR_1\) | 0.28 | 0.31 | 0.34 | 0.37 | 0.40 |
  |---|---:|---:|---:|---:|---:|
  | \(P\) | 2.437 | 2.824 | 3.252 | **3.723** | 4.242 |

  The bound holds for every \(D\) with \(\overline D\subset B_{R_1}\). So for a given \(kR\)
  one should take \(x_1\downarrow kR\). The main table's \(P\) values are candidate
  radii from a coarse grid, subject to the tail and rounding caveats above.
* **Consistency check against the exact soft disk** of radius \(R\). The quantity
  \((\sum2\pi\tilde h_n|u_n|^2)^{1/2}\) is
  * 3.32 against \(E=18.2\) at \(ka=0.3\);
  * 9.06 against \(E=43.7\) at \(ka=1\);
  * 3.18 against \(E=194\) at \(ka=2\).

  So the bound holds, and is loose by a factor of 2–60.

**Consequence: existence of a uniform zero-free radius [P].** For every soft
\(D\subset B_R\) with \(kR<j_{0,1}\), the right side of (B) tends to zero
as \(P\to\infty\): each mode decays, and the sums are dominated by their
convergent values at any fixed \(P_0>x_1\). Thus \(|u^s|<1\) on
\(|x|\ge\rho\) for some uniform \(\rho\). The tabulated values of this
radius are exploratory. The total field \(u\)
has **no zeros at all** there. In particular there is no pocket, no closed nodal curve and no nodal
arc meeting \(\{|x|\ge\rho\}\).

* \(P\) blows up as \(kR\uparrow j_{0,1}\), since \(\theta\to0\) forces \(\lambda\to\infty\).
* This is no accident. Just above \(j_{0,1}\), interior cavity fields are unbounded (§4).

### 3.5 The exploratory 0.37 threshold, now superseded

Step 8 of [soft-small-2d.md](soft-small-2d.md) applies verbatim:

* \(u\ne0\) on \(|x|\ge\rho\) puts every soft rival inside \(B_\rho\).
* A discrepancy component carries the independent eigenfunctions \(\operatorname{Re}u\) and
  \(\operatorname{Im}u\), so \(k\rho\ge j_{1,1}=3.8317\).

The bound (B) depends only on \((x_1,\lambda,P)\), not on \(R\). It applies to every \(D\) with
\(\overline D\subset B_{R_1}\), \(x_1=kR_1\). The exploratory evaluation
\(x_1=0.37\), \(\lambda=1\) gives \(P\approx3.723<j_{1,1}\approx3.832\).

This calculation suggested the threshold \(t_*=0.37\). That conclusion
now follows rigorously from the stronger [\(kR<0.92\) result](quantitative-trace.md),
whose certificate does not rely on these floating-point calculations.

Compare \(t_*=0.08\) in
soft-small-2d.md, which used a cruder capacity–energy bound.

* The replacement certificate reuses `disk_exterior.py`'s rational Hankel
  enclosures, but improves the energy argument so that derivatives and
  Robin roots are unnecessary. All infinite tails are bounded explicitly.

## 4. What happens for \(kR\ge j_{0,1}\), and what blocks (T) there

**The \(H^1\) bound fails [H, standard].**

* Take a soft ring \(\{r_0<|x|<R\}\) with a slit of width \(\delta\), and \(kr_0\) near \(j_{0,1}\).
* It has a resonance of width \(\Gamma(\delta)\to0\). At the tuned frequency, the interior amplitude
  is \(\sim\Gamma^{-1/2}\to\infty\) (energy balance for a lossless resonator).
* So \(\sup_D\|u\|_{H^1(B_R\setminus D)}=\infty\) once \(kR>j_{0,1}\). This matches the
  threshold of §3.3.

**The trace / \(\beta_n\) bound is open.**

* The exterior field of a resonator need not blow up. Unitarity of the scattering matrix gives
  \(|S_{nm}|\le1\), and a single slit radiates mainly in channels \(|n|\lesssim kR\), with
  \(O(1)\) coefficients.
* A blow-up of \(\sup_{|x|=\rho}|u^s|\) would need **superscattering**: a high-\(Q\) resonance that
  leaks only through channels \(|n|\gg k\rho\). Then \(T_{nn}\approx-2\), \(\beta_n=O(1)\), and
  \(|u^s|\sim|H_n(k\rho)|\gg1\).
  * Physically this needs cancellation of all lower multipoles of the aperture sources.
  * For Dirichlet walls the available degrees of freedom are limited. Li–Yau bounds the number of
    cavity modes at frequency \(\le k\) inside \(B_R\) by \(C(kR)^2\). This suggests
    \(|n|\lesssim C(kR)^2\), and hence a uniform bound, but with constants growing in \(kR\).
  * I could neither prove nor refute this. **[H] both ways.**
* **The precise missing statement** is
  \[
  K(R,R_1,k):=\sup_{D\subset B_R\ \text{soft}}\ \sup_{|x|=R_1}|u^s_D(x)|<\infty .
  \]
  Given \(K\), (T) follows as in (B), with \(\rho\) explicit in \(K\): Parseval gives
  \(|\beta_n|\le K/|H_n(x_1)|\).
  * If \(K=\infty\), no route based on uniform estimates (truncation, effective M2 or otherwise) can
    prove (T) with \(\rho\) depending only on \((R,k)\).
  * (T) could then still hold, but it would be a genuinely structural statement, as hard as
    Schiffer's problem.
* Compare barrier 4 / experiment 41 in unconditional-leads.md. Those near-pockets live **inside**
  the medium. For far-zone pockets the relevant question is \(K\), not the residual.

## 5. Summary of status

* **Proved [P]:** the uniform energy/coefficient bound (Theorem U) for all soft \(D\subset B_R\)
  with \(kR<j_{0,1}\); the coercivity criterion; the structural circularity of the effective-M2
  route.
* **Proved [P]:** existence of a uniform zero-free radius for \(kR<j_{0,1}\).
  The numerical radii here are exploratory. The continuation proves
  one-wave uniqueness for \(kR<0.92\) with an [exact certificate](quantitative-trace.md).
* **Not provable by the proposed route:** BKKP is non-effective, and any effective version would
  have to be uniform over coefficient vectors, which is equivalent to (T).
* **Open block:** a uniform bound \(K(R,R_1,k)\) for \(kR\ge j_{0,1}\) (trapping and cavity
  resonances).

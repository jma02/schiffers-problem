# Theorem M in 2D: plane wave plus finitely many Hankel multipoles vanishes on no arc

This is the 2D analogue of Theorem M in [pocket-shapes.md](pocket-shapes.md) §2. The 3D proof
uses Ax's theorem because every \(h_l\) there is an exponential times a Laurent polynomial. In 2D,
\(H_n^{(1)}\) is not elementary, so Ax's theorem is not enough. The replacement is a **Bessel
Ax–Schanuel theorem** that appeared recently in the literature (§1).

**Labels.**

* **[P]** proved here.
* **[P mod X]** proved, with X the only outside input; X's hypotheses are checked against our
  situation.
* **[N]** numerical.

Script: `theorem_m2d_checks.py`. Its output is reproduced in §6.

## Results at a glance

| Statement | Status |
|---|---|
| **Theorem M2**: no exact vanishing on any real-analytic (or \(C^2\)) arc, for any \(m\), \(N\), \(k\), \(d\) | **[P mod BKKP Thm 1.4]** |
| M2 for **algebraic arcs** (lines, circles, conics, …), any \(m\) | [P mod BKKP Thm 3.2 + Kolchin 1968], with no BCFN/o-minimal input |
| M2 for algebraic arcs whose \(r_j\) take **one value class** (for example \(m=1\)) | [P mod Kolchin 1968 / Siegel 1929]: Bessel's group is \(\mathrm{SL}_2\) |
| M2 when \(\gamma\) lies on a circle about a centre and no other centre contributes | [P], elementary |
| M2 for \(m=1\) on a **transcendental** arc | [P mod BKKP Thm 1.4]. I found **no** elementary proof (§4) |
| Corollary M2′: no soft obstacle in \(\mathbb R^2\) has scattered field \(=\) a finite multipole sum at finitely many points | [P mod BKKP Thm 1.4] |
| Corollary B2: no 2D pocket eigenfunction continues single-valued with finitely many finite-order point singularities | [P mod BKKP Thm 1.4] |

There is nothing conditional on an unproved conjecture. The one outside input is a **new arXiv
preprint, which has not yet been refereed** (§1.1). If one prefers to rely only on refereed
results, the status drops to the algebraic-arc rows.

---

## 1. Literature (Step 1)

### 1.1 The theorem that applies: Binyamini–Kiro–Kozma–Pila (BKKP)

G. Binyamini, A. Kiro, G. Kozma, J. Pila, *Counting Bessel zeros and applications*,
arXiv:2610.28477v1 [math.CA], 20 Oct 2026. Verified from the PDF. It is a preprint and has not
been refereed.

**Definition (BKKP 1.3, set-up).**

* \(K\) is a differential field with derivation \(D\) and field of constants \(\mathbb C\).
* Bessel's equation of order \(\kappa\) is \(x^2z''+xz'+(x^2-\kappa^2)z=0\).
* The order is **generic** if \(\kappa\notin\mathbb Z+\tfrac12\). Then the differential Galois
  group is \(\mathrm{SL}_2(\mathbb C)\) (Kolchin), and \(\operatorname{td}_{\mathbb C(x)}\mathbb C(x,W)=3\)
  for a fundamental matrix \(W=\begin{pmatrix}z_1&z_2\\ z_1'&z_2'\end{pmatrix}\).

**BKKP Theorem 1.4 (verbatim content).** Assume the following, with all functions in \(K\):

* \(x_1,\dots,x_n\in K\setminus\mathbb C\), and each \(W_i\) is a fundamental matrix of Bessel's
  equation of generic order \(\kappa_i\), taken with respect to \(x_i\);
* \(y_1,\dots,y_m\in K\setminus\mathbb C\), with \(Y_j\) fundamental matrices for non-generic
  orders \(\nu_j\);
* \(e_1,\dots,e_\ell,t_1,\dots,t_\ell\in K\setminus\mathbb C\) with \(Dt_k=De_k/e_k\).

Then
\[
\operatorname{td}_{\mathbb C}\mathbb C(t,e,y,Y,x,W)\ \ge\ \ell+m+3n+1
\]
unless one of the following holds:

* **(A)** \(t_1,\dots,t_\ell,iy_1,\dots,iy_m\) are \(\mathbb Q\)-linearly dependent modulo \(\mathbb C\);
* **(B)** there are \(i\ne j\) with \(x_i=\pm x_j\) (and \(\kappa_i\pm\kappa_j\in\mathbb Z\)).

The weakly special subvarieties are listed in their Prop. 4.2:

* \(\prod e_i^{k_i}=c\);
* \(x_i=c\);
* \(x_j=\pm x_k\) with \(\kappa_j\pm\kappa_k\in\mathbb Z\).

**How it is proved.**

* Their Thm 3.1 is the two-argument Ax–Lindemann statement. It combines Kolchin's relation
  \(W_y=\alpha AW_xC\) with the exponential torus and the Stokes/monodromy matrices of the Hankel
  functions at the irregular point \(\infty\).
* Their Thm 3.2 extends this to many arguments. It is an Ax–Lindemann statement over the function
  field of an algebraic curve.
* Thm 1.4 then follows from Blázquez-Sanz–Casale–Freitag–Nagloo, Theorem A, applied with
  \(G=\mathbb G_a^\ell\times\mathrm{SL}_2^n\). This group is sparse. \(\mathbb G_m\) is not, which is
  why the exponential enters through its logarithm.

**Hypotheses checked for our use.** All are satisfied.

| Hypothesis | Our situation |
|---|---|
| \(K\) a differential field with constants \(\mathbb C\) | \(K=\) germs of meromorphic functions of \(s\) at \(s_0\) on the complexified arc, with \(D=d/ds\) |
| Order generic | \(\kappa=0\notin\mathbb Z+\frac12\). All orders are equal, so "\(\kappa_i\pm\kappa_j\in\mathbb Z\)" always holds and (B) reduces to \(x_i=\pm x_j\) |
| \(W_i\) a fundamental matrix **with respect to \(x_i\)** | \(x_i=kr_i(s)\) and \(W_i=\begin{pmatrix}H^{(1)}_0&H^{(2)}_0\\-H^{(1)}_1&-H^{(2)}_1\end{pmatrix}(kr_i)\), since \(\frac{d}{dx}H_0=-H_1\). We have \(\det W_i=-4i/(\pi kr_i)\) [N: T3] |
| \(x_i,t,e\) non-constant | Arranged by the case split in §3: constant \(r_j\) is the circle case, constant \(x\cdot d\) is the line case |
| Irregular singularity at \(\infty\) | Covered. BCFN Theorem A is stated for a "(possibly irregular) \(G\)-principal flat connection", and BKKP treat the Stokes phenomenon of Bessel's equation explicitly |
| Arguments are arbitrary analytic functions on a curve, not polynomials in a coordinate | Allowed. Theorem 1.4 is a differential-field statement with arbitrary \(x_i\in K\), including \(x_i=k\sqrt{q_i(z(s))}\) on a transcendental curve |
| Number of variables | One derivation. BKKP remark that a version with several commuting derivations is also possible; we do not need it |

**Two consequences worth noting.**

* Exceptional case (B) is **rigid**. A shift \(r_i=r_j+c\) (a hyperbola) or
  \(r_j=x\cdot d+c\) (a parabola) is **not** exceptional. Contrast Ax's theorem in 3D, where
  these gave Case I of Theorem M.
* \(r_i=-r_j\) is impossible on real points, since both are positive.

### 1.2 Underlying and related results

* **J. Ax**, *On Schanuel's conjectures*, Ann. of Math. 93 (1971) 252–268, Thm 3. Exponentials
  only. On its own it does not cover \(H_n\) in 2D. It is the \(n=0\) case of BKKP 1.4.
* **D. Blázquez-Sanz, G. Casale, J. Freitag, J. Nagloo**, *A differential approach to the
  Ax–Schanuel, I*, arXiv:2102.03384 (v5, June 2026: "authors' version to appear in Annals of
  Mathematics").
  * Theorem A: let \(\nabla\) be a (possibly irregular) \(G\)-principal flat connection on
    \(P\to Y\) with sparse Galois group \(\mathrm{Gal}(\nabla)=G\). Let \(V\subset P\) be
    irreducible algebraic, \(L\) a horizontal leaf, and \(\mathcal A\subset V\cap L\) irreducible
    analytic. If \(\dim V<\dim\mathcal A+\dim G\), then the projection of \(\mathcal A\) to \(Y\)
    lies in a \(\nabla\)-special subvariety.
  * "Sparse" (Def. 3.4): every proper Lie subalgebra has a proper algebraic envelope.
    Semisimple groups are sparse; tori are not.
  * **Theorem A alone does not give an explicit statement for Bessel.** One must identify the
    special subvarieties, and that is what BKKP do.
* **G. Casale, J. Freitag, J. Nagloo**, *Ax–Lindemann–Weierstrass with derivatives and the genus 0
  Fuchsian groups*, Ann. of Math. 192 (2020). This concerns uniformizers of Fuchsian groups
  (Schwarzian equations). **It does not apply** to Bessel.
* **V. Aslanyan**, *Ax–Schanuel for linear differential equations*, Arch. Math. Logic 57 (2018)
  629–648 (arXiv:1603.04712). It covers linear ODEs **with constant coefficients**. Bessel's
  equation has non-constant coefficients, so this **does not apply**.
* **E. Kolchin**, *Algebraic groups and algebraic dependence*, Amer. J. Math. 90 (1968)
  1151–1164.
  * The Galois group of Bessel's equation of order \(\nu\notin\mathbb Z+\frac12\) over
    \(\mathbb C(x)\) is \(\mathrm{SL}_2\).
  * It gives a criterion for algebraic dependence between solutions of several equations
    (Ostrowski-type).
* **C. L. Siegel** (1929, Satz 9) and Shidlovskii (*Transcendental numbers*, 1989) give the
  algebraic independence of \(J_\nu,J_\nu'\) over \(\mathbb C(x)\) for a single argument. That is
  the Ax–Lindemann statement for one argument only.

---

## 2. Set-up

Fix the following.

* \(k>0\) and \(d=(\cos\alpha,\sin\alpha)\).
* Distinct centres \(c_1,\dots,c_m\), with \(r_j=|x-c_j|\).
* \(H_n=H^{(1)}_n\).

Define
\[
U(x)=e^{ikx\cdot d}+\sum_{j=1}^m M_j,\qquad M_j=\sum_{|n|\le N}a_{jn}H_n(kr_j)e^{in\theta_j}.
\]

**Theorem M2.** If some \(a_{jn}\ne0\), then \(U\) does not vanish identically on any
real-analytic arc \(\gamma\subset\mathbb R^2\setminus\{c_j\}\). By the \(C^2\) clause below, it
also does not vanish on any \(C^2\) arc. If all \(a_{jn}=0\), then \(|U|=1\).

**\(C^2\) clause [P].**

* Suppose \(U=0\) on a \(C^2\) arc and \(\nabla U\equiv0\) on a sub-arc. Then \(U\) has zero Cauchy
  data there. Gluing \(U\) to \(0\) and applying unique continuation gives \(U\equiv0\) on the
  connected set \(\mathbb R^2\setminus\{c_j\}\). This contradicts
  \(U=e^{ikx\cdot d}+O(|x|^{-1/2})\).
* So \(\nabla U(p)\ne0\) at some point \(p\) of the arc. Near \(p\) the arc lies in the analytic
  curve \(\{\operatorname{Re}U=0\}\) or \(\{\operatorname{Im}U=0\}\), so it is analytic there.

**Algebraic form of the multipoles [P].**

* Complexify with \(\zeta=z_1+iz_2\), \(\eta=z_1-iz_2\), \(\zeta_j=\) the \(\zeta\)-coordinate of
  \(c_j\), and \(r_j=\sqrt{(\zeta-\zeta_j)(\eta-\eta_j)}\). Then
  \(e^{i\theta_j}=(\zeta-\zeta_j)/r_j\) and \(e^{-i\theta_j}=(\eta-\eta_j)/r_j\).
* Lommel reduction: \(H_n=p_n(1/x)H_0+q_n(1/x)H_1\) with polynomials \(p_n,q_n\), and
  \(H_{-n}=(-1)^nH_n\) [N: T1].
* Hence
  \[
  M_j=A_jH_0(kr_j)+B_jH_1(kr_j)=L_j(\text{col}_1W_j),\qquad L_j(u)=A_ju_1-B_ju_2,
  \]
  with \(A_j,B_j\in\mathbb C(z,r_j)\).
* The holomorphic extension of \(\bar U\) is
  \[
  U^*=e^{-ikx\cdot d}+\sum_jM_j^*,\qquad M_j^*=\sum\bar a_{jn}H^{(2)}_n(kr_j)e^{-in\theta_j}=L_j^*(\text{col}_2W_j).
  \]
  Here \(L_j^*\) has the \(\sigma\)-conjugate coefficients \(A^*(z,r)=\overline{A(\bar z,\bar r)}\)
  [N: T2].
* On the real arc, \(A_j^*=\overline{A_j}\). So \(L_j|_\gamma\equiv0\) if and only if
  \(L_j^*|_\gamma\equiv0\).

**Restriction to the arc.**

* Let \(C\) be the complexification of \(\gamma\): a germ of a smooth complex curve with parameter
  \(s\). \(U\) and \(U^*\) are holomorphic near \(C\) (\(r_j>0\) on \(\gamma\)) and vanish on
  \(\gamma\), hence on \(C\).
* Let \(K_0=\mathbb C(z,r_1,\dots,r_m)|_C\), inside the field \(K\) of meromorphic germs. Then
  \(\operatorname{td}_{\mathbb C}K_0\in\{1,2\}\), with value 1 exactly when \(\gamma\) is algebraic.

**Value classes.**

* Group the centres by the function \(r_j|_C\). Two centres share a class exactly when
  \(r_i=r_j\) on \(\gamma\). That happens only when \(\gamma\) lies on the perpendicular bisector
  of \(c_ic_j\).
* On a class \(\mathcal K\) with common function \(\rho\), the contributions combine:
  \(\sum_{j\in\mathcal K}M_j=L_{\mathcal K}(\text{col}_1W(k\rho))\), with
  \(L_{\mathcal K}=\sum_{j\in\mathcal K}L_j\in K_0^2\).
* **Discard every class with \(L_{\mathcal K}|_C=0\).** This can genuinely happen: an
  antisymmetric mirror pair cancels exactly on its bisector [N: T4]. It does no harm, because
  discarded classes contribute \(0\) to both \(U\) and \(U^*\) on \(C\).
* At most one remaining class has constant \(\rho\), since circles about distinct centres share no
  arc. Its contribution is a constant-coefficient combination \(c\in K_0\), and \(c^*\in K_0\)
  likewise.
* Let \(n\) be the number of remaining classes with non-constant \(\rho\), and \(W_1,\dots,W_n\)
  their matrices. Distinct classes satisfy \(\rho_i\ne\pm\rho_j\). So **BKKP exception (B) never
  occurs** for these classes.

On \(C\), with \(e_0=e^{ikx\cdot d}\):
\[
U|_C=e_0+\sum_{i\le n}L_i(\text{col}_1W_i)+c=0,\qquad
U^*|_C=e_0^{-1}+\sum_{i\le n}L_i^*(\text{col}_2W_i)+c^*=0. \tag{R}
\]

## 3. Proof of Theorem M2 [P mod BKKP Thm 1.4]

Let \(\Phi=(e_0,W_1,\dots,W_n)\). Let
\(T=\mathbb G_m\times\prod_iS_i\), where \(S_i=\{h:\det h=-4i/(\pi k\rho_i)\}\) is an
\(\mathrm{SL}_2\)-torsor over \(K_0\). \(T\) is geometrically irreducible of dimension \(1+3n\).
Let \(\mathcal A\) be the \(K_0\)-locus of \(\Phi\), so
\(\dim\mathcal A=\operatorname{td}_{K_0}K_0(\Phi)\). By (R), \(\mathcal A\subset T\cap Z(\hat U)\cap Z(\hat U^*)\).

**Lemma (two relations cut two dimensions) [P].** If \(n\ge1\), then \(\dim\mathcal A\le3n-1\).

*Proof.*

1. **The zero set of \(\hat U\) is irreducible of dimension \(3n\).** Solving \(\hat U=0\) for \(e\)
   gives
   \[
   Z:=T\cap Z(\hat U)\cong\Big\{h\in\textstyle\prod S_i:\ S+c\ne0\Big\},\qquad S=\sum L_i(\text{col}_1h_i).
   \]
   This is a non-empty open subset of an irreducible \(3n\)-fold (non-empty because \(L_1\ne0\)).
2. **If the dimension is \(3n\), then \(\hat U^*\) vanishes on all of \(Z\).** If
   \(\dim\mathcal A=3n\), then \(\mathcal A=Z\), because \(\mathcal A\) is closed and irreducible
   over \(K_0\), so every \(\bar K_0\)-component has full dimension. Substituting
   \(e=-(S+c)\) into \(\hat U^*\) gives \((S+c)(S^*+c^*)\equiv1\) on \(\prod S_i\).
3. **The identity forces \(R=R^*=0\).** Freeze \(h_2,\dots,h_n\), and let \(R,R^*\) collect the
   frozen terms. For \(h_1=(u\,|\,v)\), the substitution \((\lambda u\,|\,\lambda^{-1}v)\) preserves
   the determinant. The coefficients of \(\lambda^{\pm1}\) give \(L_1(u)R^*=0\) and
   \(RL_1^*(v)=0\). Hence \(R=R^*=0\).
4. **The identity then forces \(L_1L_1^*=0\).** With \(R=R^*=0\), the shear \(v\mapsto v+\mu u\)
   also preserves the determinant. Its \(\mu\)-coefficient gives \(L_1(u)L_1^*(u)\equiv0\). But
   this is a product of two non-zero linear forms, a contradiction [N: T5, symbolic].
   \(\square\)

**Main count.** The generators \(t_0=ikx\cdot d\) and \(x_i=k\rho_i\) lie in \(K_0\). Therefore
\[
\operatorname{td}_{\mathbb C}\mathbb C(t_0,e_0,x,W)\le\operatorname{td}_{\mathbb C}K_0+\dim\mathcal A. \tag{U}
\]

*Case 1: \(x\cdot d\) is not constant on \(\gamma\), and \(n\ge1\).*

* BKKP 1.4 applies with \(\ell=1\) and no (A) or (B). It gives \(\ge3n+2\).
* If \(\gamma\) is transcendental, the Lemma and (U) give \(\le2+(3n-1)=3n+1\). Contradiction.
  **Both \(U=0\) and \(U^*=0\) are needed here**, as in 3D.
* If \(\gamma\) is algebraic, the single relation \(\hat U\) (whose \(e\)-coefficient is 1) already
  gives \(\dim\mathcal A\le3n\). So the bound is \(\le1+3n\). Contradiction.

*Case 2: \(x\cdot d\) is not constant, and \(n=0\).*

* Then \(\gamma\) lies on a circle about one centre, or every class was discarded.
* So \(e_0=-c\in K_0\) with \(\operatorname{td}K_0=1\). But \(e^{t}\) is transcendental over any
  field algebraic over \(\mathbb C(t)\). Contradiction [P, elementary].
* If every class was discarded, \(U|_\gamma=e^{ikx\cdot d}\ne0\) directly.

*Case 3: \(x\cdot d\) is constant, so \(\gamma\) lies on a line \(\perp d\).*

* No \(\rho\) is constant on a line, and \(e_0\) is a non-zero constant.
* If \(n=0\), then \(U|_\gamma=e_0\ne0\).
* Otherwise apply BKKP 1.4 with \(\ell=0\): \(\ge3n+1\).
* The relation \(e_0+\sum L_i(\text{col}_1h_i)=0\) is non-trivial on \(\prod S_i\), so
  \(\dim\mathcal A\le3n-1\), and (U) gives \(\le1+3n-1\). Contradiction.
* This covers segments **between two centres on the line**. In 3D such cases were handled by
  continuation along the plane to infinity. That fails in 2D, because a line minus the centres is
  disconnected.

All cases lead to a contradiction. \(\blacksquare\)

**Degenerate configurations, checked against the case split.**

* Arcs on circles about \(c_j\): \(\rho\) is constant, the arc is algebraic, so Case 1 (algebraic
  branch) or Case 2.
* Coincident distances \(r_i=r_j\): only on bisector lines. Classes are merged, possibly cancel,
  and then Case 1 or Case 3 applies.
* Hyperbolas \(r_i-r_j=\) const and parabolas \(r_j-x\cdot d=\) const: not exceptional for
  BKKP, so they are generic within Case 1.
* Lines through centres: Case 3, or Case 1 if the line is not \(\perp d\).

---

## 4. The case \(m=1\), and what is classical

**Algebraic arcs, one value class (including \(m=1\)) [P mod Kolchin 1968].**

* Take the derivation \(d/d\tau\) for some non-constant \(\tau\in K_0\). Then \(K_0=\mathbb C(X)\)
  is a differential field. (\(d/ds\) would not work, since \(z'(s)\notin K_0\) in general.)
* The Galois group of Bessel's equation of order 0, pulled back along \(k\rho\in K_0\), is a
  finite-index subgroup of \(\mathrm{SL}_2\), hence all of \(\mathrm{SL}_2\).
* \(e_0\) is transcendental over \(K_0\), so its group is \(\mathbb G_m\).
* Goursat's lemma: \(\mathrm{SL}_2\) is perfect and \(\mathbb G_m\) is abelian, so the joint group is
  \(\mathbb G_m\times\mathrm{SL}_2\). Hence \(\operatorname{td}_{K_0}K_0(e_0,W)=4\), or 3 on a line.
* The single relation \(U=0\) gives \(\le3\) (or \(\le2\)). Contradiction.

**Algebraic arcs, several classes [P mod BKKP Thm 3.2].**

* BKKP Theorem 3.2 is the Ax–Lindemann part. Its proof uses Kolchin plus an explicit
  Stokes-matrix argument, with no o-minimality or BCFN input.
* It gives \(\operatorname{td}=3n\) for \(W_1,\dots,W_n\) over \(\mathbb C(X)\) when
  \(\rho_i\ne\pm\rho_j\).
* Goursat adds \(e_0\).

**Transcendental arcs with \(m=1\): no elementary proof found.** I tried three routes; each fails.

* *Finite-Fourier-mode argument* (complex-nodal-curves.md §7). It needs a **global** identity: the
  pocket field equals a finite Fourier sum on an open set, which gives \(J_n\propto H_n\) for
  \(|n|>N\). Vanishing on an arc gives no global information about \(U\). Applied to an obstacle,
  Green's identity only shows that the far-field Fourier coefficients
  \(\int_{\partial D}\partial_\nu u\,J_n(kr)e^{-in\theta}\) vanish for \(|n|>N\). That is a
  restatement, not a contradiction.
* *Kolchin's method directly.* \(K_0=\mathbb C(z(s),r(s))\) is not closed under \(d/ds\) on a
  transcendental arc, so Picard–Vessiot theory over \(K_0\) is unavailable. Exactly this gap is
  what Ax–Schanuel (as opposed to Ax–Lindemann) closes.
* *The 3D "rational \(|P|^2=1\)" trick* (finite-multipoles.md). It needs \(H_n\) to be elementary,
  which fails in even dimension.

So for \(m=1\) the statement **does not follow elementarily** by any route I found. It is
[P mod BKKP 1.4] on transcendental arcs and [P mod Kolchin] on algebraic arcs.

---

## 5. Corollaries

**Corollary M2′ (scattered field) [P mod BKKP 1.4].** No non-empty soft obstacle
\(D\subset\mathbb R^2\), for any \(k\) and \(d\), has a scattered field that equals on \(E_D\) a
finite sum \(\sum_jM_j\) of finite-order outgoing multipoles at finitely many points.

*Proof.*

* A centre \(c_j\in E_D\) with \(M_j\ne0\) is impossible: \(u^s\) is smooth there, but
  \(\sum_nb_nY_ne^{in\theta}\) is singular unless all \(b_n=0\), because the leading terms
  \(r^{-|n|}e^{in\theta}\) and \(\log r\) are distinct.
* \(\partial D\) is \(C^2\) and meets the finite centre set in finitely many points. So it contains
  a \(C^2\) arc avoiding the centres, on which \(U=u=0\).
* Apply the \(C^2\) clause and Theorem M2. \(\square\)

**Corollary B2 (pockets) [P mod BKKP 1.4].** Let \(W\) be a pocket of a soft
\(D\subset\mathbb R^2\), and \(P\) a finite set. Suppose \(\varphi=u|_W\) continues analytically
along every path in \(\mathbb R^2\setminus P\), and every branch, near every \(p\in P\), has the form
\[
\text{regular}+\sum_{|n|\le N}b_nY_n(kr_p)e^{in\theta_p}.
\]
Then we reach a contradiction.

*Proof.*

1. **Single-valuedness.** \(\mathbb R^2\setminus P\) is not simply connected, so this needs an
   argument (it was automatic in 3D). The local form is single-valued on punctured discs, so
   small loops have trivial monodromy. \(\pi_1\) is generated by conjugates of such loops, so the
   continuation is a single-valued \(U\).
2. **\(U\) agrees with \(u\).** \(E_D\setminus P\) is connected and contains \(W\), so \(U=u\) there.
   Points of \(P\cap E_D\) are removable.
3. **\(U-P-\sum_pM_p\) vanishes.** Use \(Y_n=(H_n-J_n)/i\). Then \(U-P-\sum_pM_p\) is entire. On
   \(E_D\) it equals \(u^s-\sum M_p\), which is radiating, so it vanishes by Rellich.
4. Corollary M2′ now gives the contradiction. \(\square\)

**Scope.**

* Disks, annuli, annular sectors, and every pocket with finitely many Fourier modes about **one**
  centre were already excluded unconditionally by complex-nodal-curves.md §7.
* What is new here is **several centres**, and vanishing on a **single arc** rather than an open
  set.
* I have no explicit natural 2D pocket family whose eigenfunctions are multi-centre finite-order
  multipole sums. The corollary is a structural exclusion.
* Corner-type singularities of non-integer order are not covered: \(e^{i\nu\theta}\) is not
  algebraic.

---

## 6. Numerical sanity checks [N] (`theorem_m2d_checks.py`, mpmath at 40–90 digits)

```
T1 Lommel reduction, max rel err = 4.76e-16
T2 U* = conj U on R^2: 1.39e-16;  U*(z) = conj U(conj z): 0.00e+00
T3 det W + 4i/(pi x), max = 2.30e-41
T4 mirror pair on bisector: |M - M o R| = 0.0e+00 (off the line: 12.44)
T5 lambda^1 coeff: Rs*(A*u1 - B*u2) | lambda^-1 coeff: R*(As*v1 - Bs*v2) | mu^1 coeff: (A*u1 - B*u2)*(As*u1 - Bs*u2)
T6 (dps=60) t,r,e,H0,H1: sigma_min/sigma_max = 3.69e-46 ; Wronskian control: 5.71e-62
T6 (dps=90) t,r,e,H0,H1: sigma_min/sigma_max = 3.69e-46 ; Wronskian control: 1.10e-91
T7 two centres, N=0..5: best-fit relative residual on an arc
   1.5e-01, 2.5e-03, 2.7e-05, 6.8e-07, 5.2e-08, 1.2e-09
```

* **T1–T3** confirm the identities used in §2: Lommel reduction, \(\sigma\)-conjugation and the
  Wronskian.
* **T4** shows that class cancellation on bisectors is real, so the "discard" step in §2 is
  necessary.
* **T5** is the symbolic core of the Lemma.
* **T6** looks for low-degree polynomial relations among
  \(t,r,e^{it},H_0(r),H_1(r)\), with \(t=x_1\) and \(r=\sqrt{t^2+0.49}\), on a line arc.
  * A genuine relation (the Wronskian control) drives \(\sigma_{\min}\) to the working precision
    \(10^{-\mathrm{dps}}\).
  * The test matrix stays at \(3.7\cdot10^{-46}\) regardless of precision. That is
    ill-conditioning, not a relation. This is consistent with BKKP, but it is not evidence of
    exact independence.
* **T7** is the standard caveat, as in 3D. Least-squares two-centre fits nearly vanish on an
  analytic arc: the residual falls to \(10^{-9}\) at \(N=5\). Theorem M2 concerns **exact**
  vanishing at fixed finite order, so **numerics cannot confirm or refute it.**

## 7. Remarks

* BKKP 1.4 with non-generic orders (\(y_j\), Hankel functions of half-integer order) reproduces
  the 3D Theorem M input. Its exception (A) is exactly Ax's \(\mathbb Q\)-linear condition. So the
  3D and 2D proofs are the same argument with different special loci.
* The 2D special locus is much smaller: only \(\rho_i=\rho_j\), and no shifts. That is why the 2D
  proof needs no paraboloid or axisymmetric reduction.
* **Risk statement.** Everything beyond the algebraic-arc rows rests on BKKP Thm 1.4, an
  unrefereed preprint (v1, Oct 2026). Its own AI-disclosure notes a corrected error in Thm 3.1 for
  rational **non-integer** parameters. Our order \(\kappa=0\) is an integer, and for integer
  \(\lambda\) the relevant step is that \(S_{\lambda,m}\) is diagonal only for \(m=0\). I checked
  this from the explicit matrix: its off-diagonal entries are \(\propto m\).
* BKKP's deduction of 1.4 from BCFN Theorem A (§4.3), and their Prop. 4.2 on maximal weakly
  special subvarieties, are brief. I read them but did not re-derive them in full.

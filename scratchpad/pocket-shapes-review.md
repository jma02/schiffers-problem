# Referee report: pocket-shapes.md, Theorem M, Corollaries M′/B, and a skim of Theorem A

Reviewer stance: adversarial. I checked every step without assuming the claims. I did not edit
`pocket-shapes.md`. The numerical probes are in the session scratch directory
(`m_probe.py`, `m_probe2.py`). Their results are summarised in §5.

## Overall verdict

**Theorem M: correct.** Every step checks. The gaps I found are presentational or one-line
omissions, all fixable. None needs a new idea. **Corollary M′ and Corollary B: correct**, with
one wording fix. **Theorem A (A1–A4): correct**. A4(c) (ellipses) is a sketch but is sound. A5 is
honestly labelled as conditional.

I did not find a counterexample. Numerics cannot find one either: see the caveat in §5, test 3.

---

## 1. The version of Ax's theorem and its hypotheses

**Version invoked.** This is Ax, *On Schanuel's conjectures*, Ann. of Math. 93 (1971), Theorem 3:

> If \(y_1,\dots,y_s\in\mathbb C[[t_1,\dots,t_m]]\) are \(\mathbb Q\)-linearly independent
> modulo \(\mathbb C\), then
> \(\operatorname{trdeg}_{\mathbb C}\mathbb C(y,e^y)\ge s+\operatorname{rank}(\partial y_i/\partial t_j)\).

The note quotes this correctly. Constant terms cause no trouble, because \(e^{c+y'}=e^c e^{y'}\)
and \(\mathbb C(y,e^y)=\mathbb C(y',e^{y'})\).

**Checks of the hypotheses.**

* **Variables.** \(\Gamma\) is a real-analytic embedded surface, so \(\Gamma_{\mathbb C}\) is a
  smooth 2-dimensional complex germ. \(\Sigma\) is the graph over \(\Gamma_{\mathbb C}\) of
  \(\rho_j=\sqrt{q_j}\), and this is holomorphic near \(\Gamma\) because \(q_j>0\) there. So
  \(\Sigma\) is smooth with local coordinates \(t\in\mathbb C^2\), and the \(y\)'s are convergent
  power series in \(t\). Correct.
* **\(\mathbb Q\)-linear independence modulo \(\mathbb C\).** \(\Lambda\) is a finitely generated
  subgroup of \(\mathcal O_{\Sigma}/\mathbb C\), which is torsion-free, so \(\Lambda\) is free. A
  \(\mathbb Z\)-basis \(w\) is \(\mathbb Q\)-independent modulo \(\mathbb C\). Correct.
* **Field over which trdeg is measured.** Both sides use \(\mathbb C\). The upper bounds go
  through \(K_\Sigma(e^w)\supseteq\mathbb C(w,e^w)\), which holds because every \(w_i\) is a
  \(\mathbb Z\)-combination of \(ikz\cdot d\) and the \(ik\rho_j\) plus constants, so
  \(w_i\in K_\Sigma\). Correct.
* **Rank.** The \(\mathbb Q\)-spans of \(w\) and of \(y\) agree modulo constants, so the
  Jacobians have the same generic rank, namely \(\mathrm{rk}\). Correct.

**Reduction from "vanishes on a surface" to an algebraic identity.** There is no restriction to a
curve. The two identities \(U=0\) and \(U^*=0\) are used on the 2-dimensional complexification
\(\Sigma\). \(U^*\), built from \(e^{-y_j}\) and the conjugated coefficients, is the holomorphic
extension of \(\bar U|_\Gamma\). Both vanish on \(\Gamma\), which is totally real of maximal
dimension in \(\Sigma\), so both vanish on \(\Sigma\) by the identity theorem. Correct. This
overdetermined use of \(U=\bar U=0\) is the heart of the argument, and it is legitimate.

## 2. Line-by-line verdicts

| Step | Verdict | Comment / fix |
|---|---|---|
| Form \(M_p=e^{ikr_p}P_p(x,1/r_p)\), with \(P_p=O(1/r_p)\) | correct | \(h_l(z)=e^{iz}z^{-1}\sum_{m\le l}c_m z^{-m}\), and \(r^lY_{lm}((x-p)/r)\) is a polynomial in \(x\). |
| C² clause (\(\nabla U\not\equiv0\), so the patch is a level set) | correct | Gluing \(U\) to \(0\) across a \(C^2\) hypersurface with zero Cauchy data gives an \(H^1_{loc}\) weak solution. Unique continuation then gives \(U\equiv0\), which contradicts \(\lvert U\rvert\to1\). Where \(\nabla U\neq0\), either \(\nabla\Re U\) or \(\nabla\Im U\) is nonzero, so \(\Gamma\) is an open piece of an analytic level surface. |
| Plane case | correct | \(U\) is real-analytic on the connected set plane\(\setminus P\), and \(U\to e^{ikc}\neq0\) along the plane. |
| Kummer: \([\mathbb C(z)(\rho):\mathbb C(z)]=2^n\), so \(1,\rho_j\) are independent | correct | The \(q_j\) are irreducible rank-3 quadrics (cones with distinct vertices), so no product of distinct \(q_j\) is a square. *Minor:* "\(V\) irreducible" also needs the fact that \(V\to\mathbb C^3\) is finite and flat, so every component dominates \(\mathbb C^3\). Since only \(V^\circ=\{\rho_j\ne0\}\) is used, say "\(V^\circ\) is irreducible". **Fixable, one line.** |
| Case I: a relation forces \(\operatorname{trdeg}K_\Sigma=2\) | correct | The relation is a nonzero element of \(\mathbb C(V)\), so \(\Sigma\) lies in a proper subvariety of the irreducible 3-fold. The lower bound 2 holds because \(z\) restricted to \(\Sigma\) already has trdeg 2. |
| Case I: \(\tilde U\neq0\) via the coefficient of \(X^{a_0}\) | correct, small gaps | (i) "Two paraboloids with different foci meet in a curve" needs a short argument. Each set \(\{r_j-x\cdot d=c_j\}\) is an open part of an irreducible quadric \((x\cdot d+c_j)^2=r_j^2\). Two such quadrics sharing a real 2-dimensional open set are equal, and a paraboloid of revolution determines its focus. (ii) The degenerate value \(c_j=-p_j\cdot d\) gives a ray, not a surface; mention it. (iii) "vanishes on the whole paraboloid": the function is algebraic in \((x,r_j)\), and the paraboloid is a connected analytic surface, so use the identity theorem. Then use \(P_j\to0\) along the paraboloid. **Fixable.** |
| Case I bound \(s+\mathrm{rk}\le s+1\) | correct | A nonzero Laurent polynomial over \(K_\Sigma\) kills \(e^w\), so \(\operatorname{trdeg}\le2+(s-1)\). |
| Case II, \(\operatorname{trdeg}K_\Sigma=2\) | correct | The monomials \(X_0,X_j\) are distinct, so \(\tilde U\neq0\) trivially. Note that trdeg 2 can occur here without a relation (for example \(\Gamma\) on an algebraic surface). The argument covers that. |
| Case II, \(\operatorname{trdeg}=3\): \(A\), \(Z(\hat U)\), \(Q\) | correct, one omission | **Omission:** "\(\dim A=n+3\Rightarrow A=Z(\hat U)\)" needs \(A\) irreducible. It is: the ideal of polynomials vanishing on the image of a connected (irreducible) analytic germ is prime. Add this sentence. I re-derived \(Q\): substituting \(X_0=-\sum P_lX_l\) into \(\hat U^*\) and clearing denominators gives exactly \(Q\). The monomial \(X_l^2\prod_{i\ne j,l}X_i\) determines \((l,j)\) uniquely, so its coefficient is \(-P_lP_j^*\). It is nonzero because \(P_j\) and \(P_j^*\) are nonzero on the Zariski-dense set of real points of \(V\). State this density explicitly. For \(n=1\), \(1-P_1P_1^*\neq0\) is correct. **Fixable.** |
| Step 2 (rank ≤ 1, so the centres are coaxial) | correct | Real rank on \(\Gamma\) equals complex generic rank, by the identity theorem applied to the minors. Constant-rank fibres are curves in an intersection of non-concentric circles, which has at most 2 points. For \(n=1\) the step is vacuous. |
| Step 3 (axisymmetric reduction) | correct | Fibres are arcs of circles about \(\ell\). \((s,t)\) is constant on fibres and has rank exactly 1, so \(\gamma\) is an analytic arc. \(U\) is analytic in \(\phi\) on full circles that miss \(P\subset\ell\). Taking the \(m=0\) mean is legitimate because \(e^{iks}\) is axisymmetric and each \(M_j\) is centred on \(\ell\). Drop the \(j\) with \(M_j^{(0)}=0\). |
| Step 3: the 2D rerun | correct | For \(q_j=(s-s_j+it)(s-s_j-it)\), the linear factors for different \(j\) are distinct, so Kummer still holds. Parabolas: I checked \(t^2=2(c_j+s_j)s+c_j^2-s_j^2\). The case \(c_j+s_j=0\) degenerates to the axis \(t=0\), which is excluded. Otherwise the coefficients recover \(s_j\), so distinct foci give distinct parabolas. Bounds: \(1+(s'-1)=s'\) and \(\dim A\le n+1=s'\). *Cosmetic:* \(\mathrm{rk}'=0\) makes \(s\) **and** all \(r_j\) constant on \(\gamma\), so \(\gamma\) is a point, which is already a contradiction. The detour through the "plane case" is unnecessary but harmless. |
| Corollary M′ | correct, wording | \(\partial D\) is only \(C^2\), so say "apply the \(C^2\) clause of Theorem M to a patch of \(\partial D\setminus P\)". Also note that \(P\cap E_D=\emptyset\) is forced, since \(u^s\) is smooth in \(E_D\). Only \(\Gamma\subset\mathbb R^3\setminus P\) is needed. **Fixable.** |
| Corollary B | correct | \(\mathbb R^3\setminus P\) is simply connected, and the monodromy theorem holds for real-analytic continuation. \(E_D\setminus P\) is connected. \(y_l=(h_l-j_l)/i\) is correct. \(U-e^{ikx\cdot d}-\sum M_p\) has removable singularities, so it is entire, and it is radiating, so it vanishes by the Lemma 1 argument. Then Corollary M′ applies. |
| Shell example | correct | The radial ODE on \((a,b)\) gives \(\alpha j_l+\beta y_l\). Finitely many \((l,m)\) appear because the eigenspace is finite-dimensional and the nonzero modes are independent eigenfunctions. Chambers of shells follow from A4(b) with mirrors through \(c\). |

## 3. Case splits: is anything missing?

* **Phases coinciding** (\(r_j-x\cdot d\) or \(r_j-r_l\) constant on \(\Gamma\)). These are covered
  by Case I and Kummer. For \(\tilde U\neq0\), only coincidences with \(y_0\) matter, and they are
  handled.
* **Centres collinear with \(d\).** This is exactly Step 3.
* **Planes.** Handled by the plane case.
* **Spheres centred at a source.** Here \(\mathrm{rk}=1\) (\(r_j\) is constant), so Step 1 alone
  does not exclude it. Step 2 forces all centres onto one axis, and Step 3 then excludes it.
  Correct.
* **Paraboloids with focus \(p_j\)** (\(y_j-y_0\) constant). Handled in Case I.
* **Points of \(\Gamma\) on the axis \(\ell\)** (\(t=0\)). The proof restricts to an open subset
  with \(t>0\). Correct.
* **Some \(M_j^{(0)}=0\) after averaging.** Handled.
* **Radial functions behaving specially.** In 3D, \(h_l\) is exactly exponential times a
  Laurent polynomial, with no special values to worry about. (In 2D this fails, as §4.3 of the
  note says.)

I found no missing case.

## 4. Theorem A (A1–A4), skim

| Item | Verdict | Note |
|---|---|---|
| Lemma 0 | correct | The truncation argument is valid for arbitrary bounded open \(W\). Continuity up to \(\partial D\) comes from the \(C^2\) boundary. |
| Lemma 1 | correct | Standard. |
| A1 balls | correct | \(j_{\nu,1}>\nu\) gives finiteness. Each term is entire. |
| A2 spheroids | correct | I checked the \(F\)-equation, the exponents \(0,-\lvert m\rvert\), and that \(F\) is entire (it is holomorphic on a simply connected neighbourhood of \([-1,1]\) containing both singular points, so the monodromy is trivial). The \(B_m\) and \(A_m\) operators coincide. The identities \(\xi\eta=x_3/f\) and \(\xi^2+\eta^2=1+\lvert x\rvert^2/f^2\) hold. The invariant theory is for the group \(A_1\times A_1\) with basic invariants \(t_1t_2\) and \(t_1^2+t_2^2\). The oblate case is fine: \(g\) is smooth across \(\xi=0\) and the ODE is regular there. |
| A3 Coxeter | correct | Note that \(\Psi\) is Lipschitz and vanishes on \(\partial W\). |
| A4(a) | correct | |
| A4(b) | correct | Lemma 0's truncation argument gives \(\Psi\rvert_W\in H^1_0(W)\) for any shape. \(\tilde\varphi\in H^1_0(\hat W)\) because \(G\) preserves \(\hat W\). |
| A4(c) ellipses | correct but sketched | Expand "the other parity classes" (\(ce_{2n+1}=\cos t\,F(\cos2t)\), and so on). The identities for \(\cos^2\) and \(x/c\), \(iy/c\) check out. |

## 5. Numerical attempts at counterexamples

1. **Transversality of the zero set** (`m_probe2.py`). I took random configurations with
   \(n=1,2,3\) centres and orders \(L\le2\), found zeros of \(U\) on random planes by
   \(2\times2\) Newton (about 300 zeros in total), and computed
   \(\sigma_2/\sigma_1\) of \([\nabla\Re U;\nabla\Im U]\). The minimum was \(2.8\cdot10^{-2}\)
   and the median about \(0.3\). The zero sets are transversal curves. A surface zero set would
   need \(\sigma_2=0\) along a 2D set.
2. **Single monopole.** The exact zero set of \(e^{ikz}+be^{ikr}/r\) is the circle(s)
   \(r=\lvert b\rvert\), \(k(z-r)\equiv\arg(-b)\). It is verified to \(10^{-16}\). It is a
   curve, as Theorem M predicts.
3. **Caveat: approximate counterexamples exist.** I fitted \(U=0\) by least squares on a
   spherical cap \(\lvert x\rvert=1.3\), with 3 fixed interior centres. The relative \(L^2\)
   residual falls as \(5\cdot10^{-2}\), \(2\cdot10^{-3}\), \(4\cdot10^{-5}\), \(5\cdot10^{-7}\),
   \(5\cdot10^{-9}\), \(7\cdot10^{-11}\) for \(L=0,1,2,3,4,6\). This is expected: outgoing
   multipoles from interior points are dense on a cap. It is not a counterexample, because
   Theorem M concerns exact vanishing at fixed finite order. But it shows that **no numerical
   test can confirm or refute Theorem M**, and that its content is purely algebraic
   (finite order plus exactness). The note would benefit from a sentence on this. It also
   explains why Corollary B needs *finite*-order singularities. With infinite order, the
   approximation becomes exact (§4.2 of the note).

## 6. Recommended edits (all minor)

1. Cite Ax precisely: Theorem 3, power-series form, with "modulo \(\mathbb C\)". Add a remark on
   constant terms.
2. Add the irreducibility of \(A\) (Zariski closure of an irreducible germ) in Case II.
3. Justify that \(P_j,P_j^*\neq0\) in \(\mathbb C(V)\) by the Zariski density of real points.
   Replace "\(V\) irreducible" by "\(V^\circ\) irreducible", or add the finite-flat remark.
4. Spell out the paraboloid and parabola uniqueness, including the degenerate ray and axis
   cases.
5. In Corollary M′, say "the \(C^2\) clause, on a patch of \(\partial D\setminus P\)".
6. At the end of Step 3: \(\mathrm{rk}'=0\) already makes \(\gamma\) a point.
7. Optional: the caveat on approximate vanishing (§5, test 3).

**Most serious issue:** the unstated irreducibility of \(A\) in Case II. It is used in
"\(\dim A=n+3\Rightarrow A=Z(\hat U)\)", and it is true by a standard one-line argument. No
serious gap was found.

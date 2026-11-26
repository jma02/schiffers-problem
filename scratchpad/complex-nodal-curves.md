# Complex nodal curves of the soft one-wave field (2D): the lead tested

**Question.** Complexify the pocket boundary. Does the resulting common
component \(C\) of \(Z(u)\cap Z(u^*)\) carry a *shape-independent*
constraint? Specifically: (2) \(C\) cannot run to complex infinity in the
Hankel-expansion region, so (3) \(C\) "terminates in the singular locus",
perhaps forcing \(C\) to be the complexification of \(\partial D\).

**Verdict.**

* Step 2 holds rigorously only in a cone on the principal sheet
  (Theorem 3). Everywhere else it fails or stays heuristic, and §4 says
  exactly where.
* Step 3 is **vacuous as a shape-independent constraint** (§5). The
  conclusion "C ends on the singular locus, or at infinity along a
  characteristic direction" is already satisfied by
  \(C_{\partial D}=\{\zeta\eta=a^2\}\) of the soft disk. It is satisfied
  just as well by the distinct components \(\{\zeta\eta=j_{0,n}^2\}\) of the
  \(J_0\) model, which really has pockets. So it cannot force
  \(C=C_{\partial D}\), or anything else about \(W\).
* **The lead is dead in this form.** What survives:
  * the exact identity \(u^su^{s*}=1\) on \(C\) (Lemma 2);
  * the cone theorem (Theorem 3);
  * the monodromy observation (Lemma 4): on every non-principal sheet the
    problem becomes the same problem with a **non-plane** entire incident
    field \(P-2mV\). That is exactly the class where pockets exist.
* **Side result** (§7, proved, outside the lead): in 2D, no soft
  obstacle has an **annulus** pocket, or any pocket whose eigenfunction
  has finitely many Fourier modes about some centre. This corrects
  [pocket-shapes.md](pocket-shapes.md) §4 item 3.

Labels: **[P]** proved, **[P mod X]** proved modulo X, **[H]** heuristic,
**[N]** numerical.

Scripts: `complex_nodal_disk.py` (output in `complex_nodal_disk.txt`) and `complex_nodal_bound.py`.

## 1. Set-up

Scale to \(k=1\). Write \(\zeta=z_1+iz_2\), \(\eta=z_1-iz_2\) on \(\mathbb C^2\); the real
plane is \(\{\eta=\bar\zeta\}\). Helmholtz becomes \(4u_{\zeta\eta}+u=0\). The
characteristic lines are \(\zeta=\)const and \(\eta=\)const. Let
\(\sigma(\zeta,\eta)=(\bar\eta,\bar\zeta)\) (the real structure), and define
\(u^*=\overline{u\circ\sigma}\), the holomorphic extension of \(\bar u\). Then
\(Z(u^*)=\sigma Z(u)\). With \(d=(\cos\alpha,\sin\alpha)\) and \(w_0=e^{i\alpha}\),
\[
P=e^{ix\cdot d}=\exp\tfrac i2(\zeta/w_0+\eta w_0),\qquad P^*=1/P .
\]
\(\Omega\) denotes the (Riemann) domain of joint holomorphy of
\(u,u^*\), spread over \(\mathbb C^2\).

**Lemma 1 [P].**

* (a) If \(u=0\) on a real-analytic arc \(\gamma\subset E_D\), then the
  complexification \(\gamma_{\mathbb C}\) lies in \(Z(u)\cap Z(u^*)\), and so does
  its whole continuation in \(\Omega\). The irreducible component of
  \(Z(u)\) through \(\gamma_{\mathbb C}\) is a common component.
* (b) If \(\partial D\) is analytic, \(u\) extends across it (Helmholtz
  reflection), so \(C_{\partial D}\) is also a common component.

*Proof.* \(u|_{\gamma_{\mathbb C}}\) is a holomorphic function of one complex
parameter that vanishes on a real interval. The same holds for \(u^*\),
since \(u^*=\bar u=0\) on \(\gamma\). \(\square\)

**Lemma 2 (the only plane-wave input) [P].** On any common component \(C\),
at points where the splitting \(u=P+u^s\) is defined,
\[
u^s=-P,\qquad u^{s*}=-1/P,\qquad \Pi:=u^s\,u^{s*}=1 .
\]
For an entire incident field \(v\) in place of \(P\), the identity reads
\(\Pi=vv^*\). On real points this is the trivial fact \(|u^s|=1\) on
\(\partial W\cup\partial D\). \(\square\)

## 2. Expansion region and sheets

Let \(u^s=\sum_n\beta_nH_n(r)e^{in\theta}\) for \(r>R_0\), where
\(R_0=\limsup(|\beta_n|(|n|-1)!\,2^{|n|})^{1/|n|}\) is the convergence radius of
the Hankel series.

**Lemma 3 [P].** Put \(r=\sqrt{\zeta\eta}\), \(w=e^{i\varphi}=\zeta/r\), and
\(U_R=\{|\zeta|>R,\ |\eta|>R\}\) with \(R>R_0\). Then
\(u^s=\sum\beta_nH_n(r)w^n\) converges locally uniformly on the
logarithmic cover of \(U_R\) branched over \(\zeta\eta=0\). It equals
\(A+B\log(\zeta\eta)\), where \(A\) and \(B\) are single-valued on \(U_R\) and
\(B\) is entire.

*Proof.* Use the ascending series of \(Y_n\). The term
\(\beta_nY_n(r)w^n\) splits into three parts:

* a polynomial \(\sum_{k<n}c_{nk}\zeta^k\eta^{k-n}\) with
  \(|c_{nk}|=(n-k-1)!\,2^{n-2k}/(\pi k!)\);
* \(\frac1\pi\log(\zeta\eta/4)\,\beta_nJ_n(r)w^n\), where
  \(J_n(r)w^n=(\zeta/2)^n\times\)(an entire function of \(\zeta\eta\));
* an entire remainder.

The first part summed over \(n\) is bounded by
\(\sum_n|\beta_n|(n-1)!\,2^n|\eta|^{-n}e^{|\zeta\eta|/4}\), which converges for
\(|\eta|>R_0\). Negative \(n\) need \(|\zeta|>R_0\). The other parts converge
everywhere, because \(|\beta_n|\lesssim R_1^n/((n-1)!\,2^n)\). \(\square\)

The real domain lies on one sheet: on it \(\zeta\eta=|x|^2>0\), and real
loops around \(D\) do not wind \(\zeta\eta\). Call this sheet the
*principal sheet*, \(\operatorname{Re}r>0\).

**Lemma 4 (monodromy) [P].** Continue once around \(\zeta\eta=0\), say
\(\zeta\mapsto\zeta e^{2\pi i}\). Then \(r\mapsto re^{i\pi}\) and \(w\mapsto-w\).
Using DLMF 10.11, \(Y_n(re^{i\pi})=(-1)^n(Y_n+2iJ_n)\), so after \(m\) turns
\[
u^s_m=u^s-2mV,\qquad u^{s*}_m=u^{s*}+2mV^*,\qquad V=\sum_n\beta_nJ_n(r)w^n\ \text{(entire)} .
\]
Hence on sheet \(m\), \(u_m=(P-2mV)+u^s\) and \(u^*_m=(P-2mV)^*+u^{s*}\). The
sheet-\(m\) problem is the principal-sheet problem with the **entire,
non-plane-wave incident field** \(v_m=P-2mV\). Lemma 2 becomes
\(\Pi=v_mv_m^*\ne1\). \(\square\)

## 3. What step 2 gives rigorously: the principal-sheet cone

**Theorem 3 [P].** Fix \(T\ge0\), \(\delta\in(0,\pi/2)\) and \(R_1>R_0\). Choose
\(K_1\) with \(|\beta_n|(|n|-1)!\,2^{|n|}\le K_1R_1^{|n|}\) for \(n\ne0\). On the
principal sheet, let
\[
\mathcal K_T=\Big\{|\operatorname{Im}\varphi|\le T,\ |\arg r|\le\tfrac\pi2-\delta,\ |r|\ge\max\big(4R_1e^T,\ \tfrac2\pi\mathfrak M_T^2\big)\Big\},
\]
\[
\mathfrak M_T=\frac{|\beta_0|}{\sqrt{\sin\delta}}+\frac1{\sqrt2}\sum_{n\ne0}|\beta_n|(2e^T)^{|n|}+2K_1\sqrt{R_1e^T/\pi}.
\]
Then **no common component meets \(\mathcal K_T\)**. Since
\(\log\mathfrak M_T\le R_1e^T+O(T)\), the excluded region contains
\(\{|\operatorname{Im}\varphi|\le\log\log|r|-c\}\) for large \(|r|\). In
\((\zeta,\eta)\): on the principal sheet, away from \(\arg\zeta\eta=\pm\pi\),
\(C\) reaches infinity only inside the characteristic cusps
\[
|\zeta/\eta|^{\pm1}\ \ge\ c'(\log|\zeta\eta|)^2 .
\]

*Proof.* The proof bounds \(H_n\) and \(H_n^{(2)}\), then multiplies.

1. **Hankel's integral** (Watson §6.12; DLMF §10.9). For integer
   \(n\ge0\) and \(-\pi/2<\arg z<3\pi/2\),
   \[
   H_n(z)=\sqrt{\tfrac{2}{\pi z}}\;\frac{e^{i(z-n\pi/2-\pi/4)}}{\Gamma(n+\frac12)}
   \int_0^\infty e^{-t}\,t^{n-1/2}\Big(1+\tfrac{it}{2z}\Big)^{n-1/2}dt .
   \]
2. **The \(n=0\) term.** For \(|\arg z|\le\pi/2-\delta\), the ray \(it/(2z)\)
   stays at distance \(\ge\min(1,\cos\arg z)\ge\sin\delta\) from \(-1\).
   This bounds the \(n=0\) integrand.
3. **The terms \(n\ge1\).** Use
   \((1+s)^{p}\le2^p(1+s^p)\) and the duplication formula. This gives
   \(|H_n(z)|\le\sqrt{2/(\pi|z|)}\,e^{-\operatorname{Im}z}\,2^{n-1/2}\big[1+2^{2n-1}(n-1)!/(\sqrt\pi(2|z|)^{n-1/2})\big]\).
4. **Summing for \(u^s\).** Multiply by \(|w^n|\le e^{|n|T}\) and sum. The
   second bracket contributes at most \(2K_1\sqrt{R_1e^T/\pi}\) once
   \(|r|\ge4R_1e^T\). Hence
   \(|u^s|\le\sqrt{2/(\pi|r|)}\,e^{-\operatorname{Im}r}\,\mathfrak M_T\).
5. **The same for \(u^{s*}\).** We have
   \(u^{s*}=\sum\bar\beta_nH^{(2)}_n(r)w^{-n}\) and
   \(H^{(2)}_n(z)=\overline{H_n(\bar z)}\). So
   \(|u^{s*}|\le\sqrt{2/(\pi|r|)}\,e^{+\operatorname{Im}r}\,\mathfrak M_T\).
6. **Product.** The exponentials cancel, so
   \(|\Pi|\le2\mathfrak M_T^2/(\pi|r|)<1\) on \(\mathcal K_T\). This contradicts
   Lemma 2. \(\square\)

This is the rigorous core of the user's heuristic. In the regime it
covers, \(u^su^{s*}\approx FF^*(\varphi)/r\), with the \(e^{\pm ir}\) cancelling
[N: table T3 below].

## 4. Where step 2 fails or stays open

**(a) The far-field band \(|\operatorname{Im}\varphi|\approx\log\log|r|\)
[P mod K; H].** Here \(\Pi=1\) reads \(r=g\,g^*(r,\varphi)\). This is solvable
because \(|FF^*(\varphi)|\) grows doubly exponentially in \(|\operatorname{Im}\varphi|\).

* The user's argument works in the following form. Where
  \(|\partial_r(gg^*)|\le\frac12\), Rouché gives a unique root
  \(r=\rho(\varphi)\). On that set \(C\) is a graph over \(\varphi\), and
  \(\Phi_2(\varphi)=u(\rho(\varphi),\varphi)\) is holomorphic in **one** variable.
  So \(C\) meets a component \(G\) of the \(\varphi\)-domain only if
  \(\Phi_2\equiv0\) on \(G\).
* Two inputs are missing (**K**):
  * Karp-type uniform asymptotics of \(g\) at complex angles, with
    *relative* error. The available bounds are relative to the majorant
    \(\sum|f_n|e^{|n|T}\), not to \(|F|\). They lose control near the zeros
    of \(F\) and \(F^*\), which at large \(|\operatorname{Im}\varphi|\) lie along
    rays of density \(\sim e^{|\operatorname{Im}\varphi|}\).
  * For **each** component \(G\), one point where \(\Phi_2\ne0\). Equivalently,
    \(\operatorname{Im}[\rho(\varphi)(\cos(\varphi-\alpha)-1)]\not\equiv-\log|cg/\sqrt\rho|\).
    That is surely true but depends on the pattern \(F\), and I have no
    \(F\)-free proof.
* So even this regime gives a non-degeneracy condition on \(F\), not a
  free theorem.

**(b) Characteristic regime \(|\zeta|\gtrsim|\eta|^3\) (or the reverse)
inside \(U_R\) [P that the method breaks down].**

* The effective order in the far-field sum is
  \(n_{\rm eff}\sim\frac{R_0}{2}|\zeta/\eta|^{1/2}\). The Hankel asymptotics
  need \(n_{\rm eff}^2\ll|r|\), which fails here.
* On a characteristic line \(\eta=\eta_0\), \(u^s(\cdot,\eta_0)\) has order
  \(\frac12\) in \(\zeta\) (Lemma 3), while \(P\) has order 1. So \(u=u^*=0\)
  forces only \(|\operatorname{Im}(\zeta/w_0)|\le C\sqrt{|\zeta|}\), a parabolic
  region.
* That is **not** a contradiction. The analytic curve
  \(\eta=\eta_0+\epsilon\cos\sqrt{\zeta}\) stays in \(|\eta-\eta_0|<1\) exactly
  over such a parabolic region. Growth counting cannot exclude escape
  here, and the pattern \(F\) no longer describes \(u^s\).

**(c) Non-principal sheets [P (structure); N].**

* By Lemma 4, \(\Pi_m=(u^s-2mV)(u^{s*}+2mV^*)\) contains
  \(e^{\pm2ir}\) cross terms, so it does not decay in the cone.
* The equations on sheet \(m\) are those of an incident field
  \(v_m=P-2mV\) that is **not a plane wave**. Its product \(v_mv_m^*\) is not
  1, so the one plane-wave input (Lemma 2) is gone.
* The general-Herglotz counterexample shows that entire non-plane
  incident fields can have pockets. Nothing in the method excludes
  common components that wander onto other sheets.
* Numerically \(|\Pi_1|\) grows in the cone (T5).

**(d) Outside \(U_R\) (\(|\zeta|\le R\) or \(|\eta|\le R\)) [P by example].**
Lemma 3 does not apply here. This is exactly where \(C_{\partial D}\) of the
soft disk escapes (§5).

## 5. Step 3: why "C terminates in the singular locus" carries no shape information

1. **It is automatic.** In \(\mathbb C^2\) (Stein) there are no compact curves,
   so a closed curve in \(\Omega\) either leaves through \(\partial\Omega\) or
   goes to infinity. Classically (Zerner-type continuation across
   non-characteristic boundary), the singular boundary of \(\Omega\) is
   swept by characteristic lines \(\{\zeta=s\}\) and \(\{\eta=\bar s\}\), with
   \(s\) in a singular set \(S\) inside \(D\) [H: classical, not re-proved].
   A curve meets \(\{\zeta=s\}\) whenever its \(\zeta\)-projection reaches \(s\).
   For a complexified closed real curve this projection is open and
   generically large, so the conclusion costs nothing.

2. **Disk test [P].** For the soft disk (\(R_0=0\)):
   * \(C_{\partial D}=\{\zeta\eta=a^2\}\) is a common component with
     \(\Pi\equiv1\) (T2, to \(10^{-30}\)).
   * It lies on the principal sheet and leaves every \(U_R\). It escapes to
     \((\infty,0)\) and \((0,\infty)\), asymptotic to the singular
     characteristic lines \(\eta=0\) and \(\zeta=0\).
   * A hypothetical concentric annular pocket would contribute
     \(\{\zeta\eta=b^2\}\). That curve is disjoint from \(C_{\partial D}\) and
     escapes in **exactly the same way**.
   * Annuli are excluded, but by Fourier modes (§7), not by this
     geometry.

3. **\(J_0\) model [P].** Take incident \(v=J_0(r)\) and the soft disk of
   radius \(j_{0,1}\). Then \(u^s=0\) and \(u=J_0(\sqrt{\zeta\eta})\) is entire.
   * The pockets \(j_{0,n}<r<j_{0,n+1}\) give the components
     \(\{\zeta\eta=j_{0,n}^2\}\). These are pairwise distinct and distinct from
     \(C_{\partial D}\).
   * They have the same escape geometry. They never enter any far cone,
     since \(|r|\) is bounded on them, so Theorem 3 holds vacuously.
   * Lemma 2 reads \(\Pi=vv^*=J_0^2=0\), consistently (T7).
   * So the information "C avoids the far cone and ends at
     \(\partial\Omega\) or at characteristic infinity" holds in a world with
     genuine pockets whose curves differ from \(C_{\partial D}\). That
     information **cannot** imply \(C=C_{\partial D}\).
   * The plane wave enters only through \(\Pi=1\) versus \(\Pi=vv^*\). In
     the region where the escaping curves live (\(\eta\to\) singular set),
     using it needs the essential singularity of \(u^s\) there, which
     depends on the shape.

4. **Attached pockets, analytic \(\partial D\) [P].** At a junction \(p\) of the
   free wall \(\Gamma\) with \(\partial D\), the extended \(u\) has leading term
   \(A(\zeta-\zeta_p)^m+B(\eta-\eta_p)^m\).
   * Vanishing on two real lines forces \(AB\ne0\), \(|A|=|B|\), and an angle
     in \((\pi/m)\mathbb Z\). The leading term is then a constant times a
     real harmonic polynomial.
   * \(Z(u)\) near \(p\) consists of \(m\) smooth branches tangent to its real
     nodal lines. \(C_\Gamma\) and \(C_{\partial D}\) are **different local
     branches**.
   * Whether they are globally one irreducible curve is not forced by
     anything above. Even if they were, there is no contradiction: one
     irreducible curve can have several real ovals.

5. **Non-analytic \(\partial D\) [P given incidence-continuation.md].**
   \(C_{\partial D}\) does not exist. For generic \(d\), the field does not
   extend through non-analytic boundary points, so those real points lie
   on \(\partial\Omega\). \(C_\Gamma\) then ends at real junction points on
   \(\partial\Omega\), and the "terminates in the singular locus" conclusion
   holds trivially.

## 6. Numerics (`complex_nodal_disk.py`, mpmath plus scipy; soft disk \(a=1\), \(d=e_1\)) [N]

* **T1** (consistency). \(u^*=\bar u\) at real points, and the series for
  \(u^*\) equals \(\overline{u\circ\sigma}\) at complex points. Error
  \(\le3\cdot10^{-30}\).
* **T2** (boundary curve). On \(\zeta\eta=1\), at
  \(\zeta=3+2i,\ -0.5+7i,\ 20-i,\ 0.05+0.02i\):
  * \(|u|,|u^*|,|\Pi-1|\le10^{-29}\) at the first two points;
  * \(\le4\cdot10^{-12}\) at the last two (cancellation at 30 digits);
  * \(|u^s|\) ranges from 0.03 to 31, growing as \(\eta\to0\) or
    \(\zeta\to0\).
* **T3** (far cone, \(\arg r=0.3\), \(\operatorname{Re}\varphi=0.4\)). The table
  compares \(|\Pi r|\) with \(\frac2\pi|FF^*(\varphi)|\). This confirms the
  cancellation of \(e^{\pm ir}\) at complex angles. \(\Pi=1\) becomes possible
  once \(|FF^*|\gtrsim|r|\) (for example \(T=3\), \(|r|\approx3\cdot10^3\)), the
  band of §4(a). The \(|r|=2000\) rows of the raw output read 0.0 because
  of cancellation (\(e^{\pm591}\) needs more than 160 digits). They are not
  data.

  | \(T=\lvert\operatorname{Im}\varphi\rvert\) | \(\lvert r\rvert\) | \(\lvert\Pi\rvert\) | \(\lvert\Pi r\rvert\) | \(\frac2\pi\lvert FF^*\rvert\) |
  | ---: | ---: | ---: | ---: | ---: |
  | 0 | 20 / 200 | 0.083 / 0.0085 | 1.65 / 1.69 | 1.70 |
  | 1 | 20 / 200 | 0.17 / 0.017 | 3.31 / 3.46 | 3.47 |
  | 2 | 20 / 200 | 2.14 / 0.22 | 42.8 / 44.9 | 45.2 |
  | 3 | 20 / 200 | 163 / 17.0 | 3266 / 3400 | 3410 |
* **T4 / T6** (slice \(\eta=2+i\), Newton from a grid, \(|\zeta|<25\); this
  is not an exhaustive root count).
  * On the principal sheet, the only zero of \(u\) where \(u^*\) also
    vanishes is \(\zeta=a^2/\eta_0=0.4-0.2i\) (relative \(|u^*|=4\cdot10^{-16}\)).
    The other zeros have relative \(|u^*|\ge0.12\).
  * On sheet 1 no zero of \(u_1\) is a zero of \(u_1^*\) (minimum relative
    value 0.15).
  * This is consistent with \(C_{\partial D}\) being the only common
    component of the disk, and with \(C_{\partial D}\) staying on one sheet.
* **T5** (sheet 1, \(\arg r=0.05\)). For \(|r|=20,60,200\):
  * \(|\Pi_0|=0.083,\,0.028,\,0.0085\) (decays like \(1/r\));
  * \(|\Pi_1|=0.71,\,13.5,\,4.9\cdot10^6\) (grows).
  * So the product bound of Theorem 3 does not transfer to other sheets.
* **T7** (\(J_0\) model). \(v=v^*=0\) to \(10^{-31}\) on \(\zeta\eta=j_{0,1}^2\) and on
  \(\zeta\eta=j_{0,2}^2\). These are two distinct components, with the
  same escape pattern as the disk's \(C_{\partial D}\).
* **Bound check** (`complex_nodal_bound.py`). The Hankel bound in the
  proof of Theorem 3 holds on a grid of \(|z|\in[0.3,40]\),
  \(|\arg z|<\pi/2\), \(n<40\). The maximum ratio is 0.99996, attained at
  \(n=0\), \(\arg z=0\), where the bound is asymptotically sharp.

## 7. Side result: no annulus pockets in 2D [P]

**Proposition.** Let \(D\subset\mathbb R^2\) be any soft obstacle. Let \(W\subset E_D\) be
a pocket whose eigenfunction \(\varphi=u|_W\) is a finite sum
\(\sum_{|n|\le N}R_n(|x-c|)e^{in\theta}\) about some point \(c\). This
includes every annulus or disk about \(c\), and every rotationally
symmetric \(W\). Then we reach a contradiction.

*Proof.*

* Each \(R_n\) solves Bessel's equation, so \(R_n=A_nJ_n+B_nY_n\), and
  \(\varphi\) continues single-valued to \(\mathbb R^2\setminus\{c\}\).
* \(E_D\setminus\{c\}\) is connected and contains \(W\), so \(u=\varphi\) there.
* On large circles about \(c\), the \(n\)-th Fourier mode of \(u-P\) must be
  \(\gamma_nH_n\), while that of \(P\) is \(e^{ic\cdot d}i^ne^{-in\alpha}J_n\).
* For \(|n|>N\) this gives \(J_n=\text{const}\cdot H_n\), which is impossible
  because the Wronskian is nonzero. \(\square\)

This is an explicit instance of Lead 7(ii) (incoming density must be
\(\delta_d\)). It removes the "annulus pockets in 2D are not excluded"
entry of [pocket-shapes.md](pocket-shapes.md) §4.3. The 3D shell case
follows the same way, without Theorem M.

## 8. Assessment

* **Does not work as stated.**
  * The complex-geometric conclusion of step 3 is satisfied by pocket
    configurations that really exist (the \(J_0\) model) and by
    \(C_{\partial D}\) itself.
  * Step 2's plane-wave input (\(\Pi=1\)) is effective only in a log-log
    cone on one sheet (Theorem 3).
  * Monodromy turns the other sheets into non-plane-wave problems.
* **What a revived version would need.** A quantitative use of
  \(\Pi=1\) along the characteristic escape regime \(\eta\to S^*\),
  \(\zeta\to\infty\). That regime is governed by the essential singularity of
  \(u^s\) on the singular characteristic lines, which is shape-dependent.
  I see no shape-independent handle there.

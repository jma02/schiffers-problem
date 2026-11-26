# Pocket curves: closing the triaxial ellipsoid (A5) and what remains

Context: [pocket-shapes.md](pocket-shapes.md) (Theorem A, class \(\mathcal E_N\),
§A5), [unconditional-leads.md](unconditional-leads.md) (lead 5),
[finite-multipoles.md](finite-multipoles.md). Of the three open items (2D analogue
of Theorem M; triaxial ellipsoids; singularities on curves) this note takes the
**triaxial ellipsoid**. It turned out to be the one that could be finished. The
missing separation lemma (S) of §A5 is now **proved**. Its algebraic core is an
exact computer-algebra identity (`pocket_curves_ellipsoid.py`), and an
independent floating-point check runs end to end
(`pocket_curves_ellipsoid_check.py`, output in `pocket_curves_ellipsoid_check.txt`).

## Results at a glance

| # | Statement | Status |
|---|---|---|
| E1 | The Stäckel operators \(A_1,A_2\) of ellipsoidal coordinates equal the explicit polynomial operators (1) below. They commute with each other and with \(\Delta\) | **proved** (exact symbolic identity of rational functions, sympy) |
| E2 | Every triaxial ellipsoid lies in \(\mathcal E_3\): every Dirichlet eigenfunction is a finite sum of products \(x_1^{\epsilon_1}x_2^{\epsilon_2}x_3^{\epsilon_3}F(\lambda_1)F(\lambda_2)F(\lambda_3)\), each of which is an entire Helmholtz solution | **proved** (uses E1) |
| E3 | No soft obstacle in \(\mathbb R^3\) has a pocket (disjoint or attached) congruent to an ellipsoid, or to a half-, quarter- or octant-ellipsoid cut by its symmetry planes | **proved** (E2 + Theorem A + A4(b)) |
| E4 | Numerical check: genuine triaxial-ellipsoid eigenfunctions, built as in E2, are smooth Helmholtz solutions across the focal ellipse, the coordinate planes and outside the ellipsoid | numerical evidence (residuals \(\le4\cdot10^{-6}\), boundary values \(\le3\cdot10^{-15}\)) |
| — | 2D analogue of Theorem M; singularities on curves (confocal shells, quadrature domains) | **not attempted here**, see §4 |

So the "conditional" line A5 of pocket-shapes.md can now be read as **proved**. I
did not edit that file.

---

## 1. Set-up

Let \(\alpha_i=a_i^2\) with \(\alpha_1>\alpha_2>\alpha_3>0\), and
\(E=\{\sum x_i^2/\alpha_i<1\}\) after shifting by \(\rho_0\) (see below). The
ellipsoidal coordinates \(\lambda_1>-\alpha_3>\lambda_2>-\alpha_2>\lambda_3>-\alpha_1\) of
\(x\) are the three roots of \(\sum_i x_i^2/(\alpha_i+\lambda)=1\), that is, the roots of
the monic cubic
\[
g_x(\lambda)=\prod_i(\lambda+\alpha_i)-\sum_i x_i^2\prod_{l\ne i}(\lambda+\alpha_l).
\]
Then
\[
x_i^2=\frac{\prod_j(\lambda_j+\alpha_i)}{\prod_{l\ne i}(\alpha_l-\alpha_i)} .
\]
The level sets \(\{\lambda_1=\rho\}\) are the confocal ellipsoids with semi-axes
\(\sqrt{\rho+\alpha_i}\). Every triaxial ellipsoid is \(\{\lambda_1<\rho_0\}\) for a
suitable \(\alpha\) and \(\rho_0>-\alpha_3\), so we may take
\(E=\{\lambda_1<\rho_0\}\). On each open octant, \(x\mapsto\lambda\) is a real-analytic
diffeomorphism onto the open box \(B\).

Put \(f(t)=\prod_i(t+\alpha_i)\), \(D_j=4f(\lambda_j)\partial_{\lambda_j}^2+2f'(\lambda_j)\partial_{\lambda_j}\)
(that is, \(4\sqrt f\,\partial\sqrt f\,\partial\) in the variable \(\lambda_j\)), and
\(\Pi_j=\prod_{l\neq j}(\lambda_j-\lambda_l)\). Define
\[
A_0=\sum_j\frac{D_j}{\Pi_j},\qquad A_1=\sum_j\frac{(\lambda_l+\lambda_m)D_j}{\Pi_j},\qquad
A_2=\sum_j\frac{\lambda_l\lambda_m D_j}{\Pi_j}\qquad(\{j,l,m\}=\{1,2,3\}).
\]

**Lemma E1 (proved, exact computer algebra).** On the open octants,
\[
A_0=\Delta,\quad
A_1=\sum_iL_i^2-\sum_i(\alpha_l+\alpha_m)P_i^2,\quad
A_2=-\sum_i\alpha_iL_i^2+\sum_i\alpha_l\alpha_mP_i^2,\tag{1}
\]
where \(P_i=\partial_i\), \(L_1=x_2\partial_3-x_3\partial_2\) and so on cyclically,
and \(\{i,l,m\}=\{1,2,3\}\). Moreover \([A_1,A_2]=0\) and \([A_p,\Delta]=0\)
identically, as operators on smooth functions of \(x\).

*Proof.* A second-order operator with no zeroth-order term is determined by its
values on \(x_a\) and \(x_ax_b\). For a monomial \(x^n\), the quotient
\(A_p(x^n)/x^n\) is a rational function of \((\alpha,\lambda)\), because
\(\partial_{\lambda_j}x_i=x_i/(2(\lambda_j+\alpha_i))\). The same quotient for the
right side of (1) is rational in \(x_i^2\), hence in \((\alpha,\lambda)\). The script
`pocket_curves_ellipsoid.py` does three things.

1. It checks the formula for \(x_i^2\).
2. It solves for the constants in the ansatz \(\sum c_iL_i^2+d_iP_i^2\) by
   requiring that the numerators of the differences vanish identically in
   \(\lambda\), with symbolic \(\alpha\). The solution is unique and is exactly (1).
3. It checks \([A_1,A_2]F=0\) and \([A_p,\Delta]F=0\) for an undefined
   function \(F(x_1,x_2,x_3)\).

All of this is exact symbolic arithmetic; there is no floating point. \(\square\)

Two remarks. The operators in (1) are the classical ones (Kalnins–Miller); the
point here is only that they have been checked. The commutation with \(\Delta\)
is in any case automatic, since \(L_i\) and \(P_i\) commute with \(\Delta\).

**Lemma E1′ (separated eigenvalues; proved, exact).** Let
\(R(t)=r_2t^2+r_1t+r_0\). The identities
\(\sum_j\lambda_j^p/\Pi_j=0,0,1,e_1,e_1^2-e_2\) for \(p=0,\dots,4\) give
\[
\sum_j\frac{R(\lambda_j)}{\Pi_j}=r_2,\qquad
\sum_j\frac{(\lambda_l+\lambda_m)R(\lambda_j)}{\Pi_j}=-r_1,\qquad
\sum_j\frac{\lambda_l\lambda_mR(\lambda_j)}{\Pi_j}=r_0 .
\]
The matrix \(M_{pj}=w_p(\lambda)_j/\Pi_j\) of the system has determinant
\(-1/\prod_{j<l}(\lambda_j-\lambda_l)\neq0\) on \(B\). (Both facts are also checked
in the script.)

## 2. Proof that triaxial ellipsoids lie in \(\mathcal E_3\)

Let \(V\) be the space of weak Dirichlet eigenfunctions of \(E\) for \(k^2\). It is
finite-dimensional, and because \(\partial E\) is analytic,
\(V\subset C^\infty(\overline E)\) (elliptic regularity up to the boundary).

**Step 1: \(A_1,A_2\) and the reflections act on \(V\) and are simultaneously
diagonalisable.**

* *They preserve \(V\).* Let \(\varphi\in V\). Then \(A_p\varphi\in C^\infty(\overline E)\),
  and \((\Delta+k^2)A_p\varphi=A_p(\Delta+k^2)\varphi=0\) by E1. At points of
  \(\partial E=\{\lambda_1=\rho_0\}\) inside an open octant, \(\varphi(\rho_0,\cdot,\cdot)\equiv0\).
  So \(D_2\varphi=D_3\varphi=0\), since these involve only derivatives tangent
  to \(\partial E\). From \(0=(\Delta+k^2)\varphi=D_1\varphi/\Pi_1\) there, also
  \(D_1\varphi=0\). Hence \(A_p\varphi=\sum_jM_{pj}D_j\varphi=0\) on a dense subset of
  \(\partial E\), so on all of \(\partial E\) by continuity. A function in
  \(C^1(\overline E)\) that vanishes on \(\partial E\) is in \(H^1_0(E)\), so
  \(A_p\varphi\in V\).
* *They are Hermitian on \(V\).* \(L_i\) is a divergence-free vector field \(X\), so
  \(L_i^2u=\partial_a(X_aX_b\partial_bu)\). Hence each \(A_p\) has the form
  \(\partial_a(G^{ab}\partial_b\,\cdot)\) with \(G\) a real symmetric polynomial
  matrix. Green's formula gives
  \(\langle A_p\varphi,\psi\rangle-\langle\varphi,A_p\psi\rangle=\int_{\partial E}\nu_aG^{ab}(\partial_b\varphi\,\bar\psi-\varphi\,\partial_b\bar\psi)=0\)
  for \(\varphi,\psi\in V\).
* *They commute with each other and with the reflections.* The reflections
  \(R_i:x_i\mapsto-x_i\) preserve \(E\) and \(V\), and they commute with every
  \(L_l^2\) and \(P_l^2\), hence with \(A_p\). Also \([A_1,A_2]=0\) by E1.

So \(V\) has a basis of joint eigenfunctions of \(A_1,A_2,R_1,R_2,R_3\). Fix one:
\(A_1\varphi=\sigma_1\varphi\), \(A_2\varphi=\sigma_2\varphi\), \(R_i\varphi=(-1)^{\epsilon_i}\varphi\).

**Step 2: separation.** Put \(R(t)=-k^2t^2-\sigma_1t+\sigma_2\). By E1′,
\(\sum_jM_{pj}\big(D_j\varphi-R(\lambda_j)\varphi\big)=0\) for \(p=0,1,2\), and
\(M\) is invertible, so
\[
D_j\varphi=R(\lambda_j)\varphi\quad\text{on }B,\ j=1,2,3. \tag{2}
\]
So in each variable \(\lambda_j\), with the other two frozen, \(\varphi\) solves
the single ODE
\[
4f(t)E''+2f'(t)E'-R(t)E=0 .\tag{3}
\]
Its finite singular points are \(t=-\alpha_i\), each regular singular with
exponents \(0\) and \(\tfrac12\). Since \(\tfrac12\notin\mathbb Z\) there are no
logarithms. Hence near \(-\alpha_i\) every solution is uniquely
\(a(t)+|t+\alpha_i|^{1/2}b(t)\) with \(a,b\) analytic. Let
\(\mathcal S_i^{\epsilon}\) be the one-dimensional space of local solutions of the
form \(|t+\alpha_i|^{\epsilon/2}\times\)(analytic).

*Boundary behaviour of \(\varphi\) in each variable.* Parity gives
\(\varphi=x_i^{\epsilon_i}\times H\) near any point of \(\{x_i=0\}\cap E\), with \(H\)
analytic in \((x_i^2,\text{other }x)\). Moreover \(x_i^2\) is a polynomial in
\(\lambda\) that vanishes to first order exactly when one of the \(\lambda_j\) reaches
\(-\alpha_i\). These coordinate faces are \(\lambda_3=-\alpha_1\) and
\(\lambda_3=-\alpha_2\) (\(x_1=0\) and \(x_2=0\)), \(\lambda_2=-\alpha_2\) and
\(\lambda_2=-\alpha_3\) (\(x_2=0\) and \(x_3=0\) outside the focal ellipse), and
\(\lambda_1=-\alpha_3\) (\(x_3=0\) inside the focal ellipse). All of them lie in the
interior of \(E\), because \(\lambda_1<\rho_0\) there. Hence, with the other two
variables fixed in their open intervals:

* in \(\lambda_3\), \(\varphi\in\mathcal S_1^{\epsilon_1}\cap\mathcal S_2^{\epsilon_2}\);
* in \(\lambda_2\), \(\varphi\in\mathcal S_2^{\epsilon_2}\cap\mathcal S_3^{\epsilon_3}\);
* in \(\lambda_1\), \(\varphi\in\mathcal S_3^{\epsilon_3}\).

The other factors \(|\lambda_j+\alpha_l|\) are analytic and nonzero on the closed
intervals involved.

*Factorisation.* Pick \(\lambda^*\in B\) with \(\varphi(\lambda^*)\ne0\), and set
\(E_3(t)=\varphi(\lambda_1^*,\lambda_2^*,t)\). Every slice
\(\varphi(\lambda_1,\lambda_2,\cdot)\) lies in the one-dimensional space spanned by
\(E_3\), so \(\varphi=c(\lambda_1,\lambda_2)E_3(\lambda_3)\), with \(c\) analytic. By
(2), \(c\) solves (3) in \(\lambda_2\), with the boundary behaviour above.
Repeating twice gives
\[
\varphi=C\,E_1(\lambda_1)E_2(\lambda_2)E_3(\lambda_3).
\]

**Step 3: one entire function.** Put
\(F_j=E_j/\prod_i|t+\alpha_i|^{\epsilon_i/2}\). The ODE for \(F\) obtained from (3)
has the same singular points. By the above, \(F_3\) is analytic at \(-\alpha_1\) and
\(-\alpha_2\), \(F_2\) at \(-\alpha_2\) and \(-\alpha_3\), and \(F_1\) at \(-\alpha_3\). At
each \(-\alpha_i\), the solutions of the \(F\)-equation that are analytic there form
a one-dimensional space: they correspond to \(\mathcal S_i^{\epsilon_i}\). So,
after rescaling, \(F_1,F_2,F_3\) are restrictions of **one** function \(F\),
analytic on a neighbourhood \(N\) of the real segment \([-\alpha_1,\rho_0]\).

Every loop in \(\mathbb C\setminus\{-\alpha_i\}\) based on that segment is
homotopic to a product of loops inside \(N\), so the monodromy of \(F\) is
trivial. Hence \(F\) is holomorphic on \(\mathbb C\setminus\{-\alpha_i\}\) and
analytic at each \(-\alpha_i\), so **\(F\) is entire**. (This is the same argument
as for spheroids, A2 Step 1.) Since
\(\prod_j|\lambda_j+\alpha_i|\propto x_i^2\) on \(B\),
\[
\varphi=C'\,x_1^{\epsilon_1}x_2^{\epsilon_2}x_3^{\epsilon_3}\,F(\lambda_1)F(\lambda_2)F(\lambda_3)
\quad\text{on the positive octant.}
\]

**Step 4: the product is entire in \(x\).** \(G(\lambda)=\prod_jF(\lambda_j)\) is a
symmetric entire function on \(\mathbb C^3\). It is therefore an entire function
\(\tilde G(e_1,e_2,e_3)\) of the elementary symmetric functions: holomorphic
\(S_3\)-invariant functions descend to \(\mathbb C^3/S_3\cong\mathbb C^3\). The
\(e_p(\lambda)\) are, up to sign, the coefficients of the monic cubic \(g_x\), which
are polynomials in \(x_1^2,x_2^2,x_3^2\). So
\(\Phi(x):=C'x^\epsilon\tilde G(e(x))\) is entire on \(\mathbb R^3\) (indeed on
\(\mathbb C^3\)).

\(\Phi\) and \(\varphi\) have the same parities and agree on the positive octant,
so they agree on \(E\). Then \((\Delta+k^2)\Phi=0\) on \(E\), hence everywhere by
analyticity. Every element of \(V\) is a finite combination of such joint
eigenfunctions. \(\blacksquare\)

**Corollary E3 (proved).** Combine E2 with Theorem A and with A4(b), applied to
the reflection group \(\mathbb Z_2^3\) of the ellipsoid. No admissible soft
obstacle in \(\mathbb R^3\), at any \(k\) or \(d\), has a pocket (disjoint or attached)
congruent to a triaxial ellipsoid, or to its half, quarter or octant cut by
symmetry planes. With A1 and A2 this covers **all ellipsoids**.

## 3. Numerical sanity check (floating point; evidence only)

`pocket_curves_ellipsoid_check.py`, with \(\alpha=(4,2,1)\):

* *Two-parameter problem.* Find \((r_1,r_0)\) so that (3), with
  \(R=-k^2t^2+r_1t+r_0\), has a solution analytic or of the right parity at all
  three \(-\alpha_i\). This uses Frobenius series at each singular point, DOP853
  integration in between, two Wronskian conditions, and continuation in \(k\)
  from the \(k=0\) Lamé solutions \(E=1\) and \(E=\sqrt{t+\alpha_1}\).
* *Pocket ellipsoid.* Take the first zero \(\rho_0\) of \(F\) on \((-\alpha_3,\infty)\).
* *Tests.* Evaluate \(\psi=x^\epsilon\prod_jF(\lambda_j(x))\) at random points
  inside and outside the ellipsoid, next to the focal ellipse, at the origin, and
  on coordinate planes. Measure the finite-difference residual of
  \((\Delta+k^2)\psi\) with \(h=10^{-3}\), and \(\max|\psi|\) on the ellipsoid.

| parity | \(k\) | semi-axes of the pocket ellipsoid | Helmholtz residual (relative) | \(\max\lvert\psi\rvert\) on the ellipsoid |
|---|---|---|---|---|
| \((0,0,0)\) | 3.0 | 2.225, 1.717, 1.396 | \(3\cdot10^{-7}\)–\(4\cdot10^{-6}\) | \(2.0\cdot10^{-15}\) (interior scale \(\sim2\)) |
| \((1,0,0)\) | 2.5 | 2.180, 1.659, 1.323 | \(2\cdot10^{-8}\)–\(3\cdot10^{-7}\) | \(2.5\cdot10^{-15}\) (interior scale \(\sim2\cdot10^{-2}\)) |

These are genuine Dirichlet eigenfunctions of clearly triaxial ellipsoids. They
extend smoothly through the focal ellipse and to the exterior, as E2 predicts.
One remark on the method: at \(k=3\), continuation of the odd class failed
because the branch jumped, so the odd case was run at \(k=2.5\). This is a
limitation of the numerics, not of the theorem.

## 4. What this does and does not settle

**Proved here:** lemma (S) of A5, so ellipsoids of every shape are excluded as
pockets. The Stäckel structure was the only gap. Once \(A_1,A_2\) are known to be
the global polynomial operators (1), the regularity and finiteness argument is
elementary. It uses only Frobenius exponents \(\{0,\tfrac12\}\) and the trivial
monodromy of a function analytic at every finite singular point.

**Plausible but not checked:** the same proof works for ellipsoids in
\(\mathbb R^N\) (Stäckel operators \(\sum_j\sigma_p(\hat\lambda_j)D_j/\Pi_j\), built from
\(L_{ij}^2\) and \(P_i^2\)). I verified (1) only for \(N=3\).

**Not attempted (still open):**

* *(a) The 2D analogue of Theorem M.* A remark for whoever takes it up. In
  null coordinates \(\zeta=z_1+iz_2\), \(\eta=z_1-iz_2\), each 2D finite multipole
  is
  \[
  \mathcal A_j(\zeta,\eta)+\log\big((\zeta-c_j)(\eta-\bar c_j)\big)\,\mathcal B_j(\zeta,\eta),
  \]
  where \(\mathcal B_j\) is an *entire* regular wave (a finite \(J_n\)-sum) and
  \(\mathcal A_j\) is meromorphic with poles on the two lines
  \(\zeta=c_j\), \(\eta=\bar c_j\). Complex monodromy around \(\zeta=c_j\) alone adds
  \(2\pi i\mathcal B_j\). The obstacle to an Ax-type argument is that a zero arc
  only gives a *germ* of the complex curve, and nothing obvious controls its
  global continuation inside \(Z(U)\cap Z(U^*)\). On a soft arc one only gets
  \(|M|=1\) with \(M\) non-algebraic. There is no proof here.
* *(c) Singularities on curves.* The natural next test case is the confocal
  ellipsoidal shell \(\{\rho_1<\lambda_1<\rho_0\}\). By the same Steps 1 and 2 (now
  only \(\lambda_2,\lambda_3\) are constrained at singular points), its
  eigenfunctions are finite sums of \(x^\epsilon F(\lambda_2)F(\lambda_3)\,Y(\lambda_1)\),
  where \(Y\) is any solution of (3). The non-entire part has \(Y\) of exponent
  \(\tfrac12-\epsilon_3/2\) at \(-\alpha_3\). Its continuation is therefore
  **two-valued, branched along the focal ellipse**. This is exactly the
  "singularity on a curve" case that needs a new idea. Step 1 above does
  extend to the shell: \(A_p\) preserves its Dirichlet space by the same
  boundary computation on both walls. So the reduction to separated products
  is available as a starting point. Not pursued.

## 5. What worked and what failed

* **Worked:** guessing the global form of the Stäckel operators by an
  ansatz in \(L_i^2,P_i^2\) and *solving* for the constants exactly, instead of
  looking up Niven, Arscott or Miller. Dirichlet invariance came from a
  one-line boundary computation (tangential \(D_2,D_3\), and Helmholtz for
  \(D_1\)). Hermitian symmetry came from the divergence form of \(L^2\). The
  separation step needs only the invertible \(3\times3\) Stäckel matrix.
* **Failed or limited:** the first numerical continuation in \(k\) (odd class
  at \(k=3\)) jumped branches. The computer-algebra step takes about 50 s; it is
  exact but is a machine verification, not a hand proof. A hand proof would
  just expand \(L_i^2\) and \(P_i^2\) in ellipsoidal coordinates.

**Files.** `pocket-curves.md` (this note), `pocket_curves_ellipsoid.py`
(exact symbolic verification of E1 and E1′; requires sympy),
`pocket_curves_ellipsoid_check.py` and `pocket_curves_ellipsoid_check.txt`
(numerical end-to-end check).

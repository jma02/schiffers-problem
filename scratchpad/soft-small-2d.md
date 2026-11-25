# One soft plane wave identifies every small planar obstacle (explicit threshold)

**Theorem.** Let \(D\subset\mathbb R^2\) be an admissible sound-soft obstacle
contained in a closed disk of radius \(R\), with
\[
                         kR\le \tfrac{2}{25}=0.08 .
\]
Then for **every** incident direction, the single far field of \(D\)
determines \(D\) among **all** admissible sound-soft obstacles. The rival
may have any size, position, number of components, or topology; nothing
is assumed about it. In particular, every fixed soft obstacle in the
plane is identified by one wave at all \(k\le 0.08/R\).

Classical small-ball uniqueness (Colton–Sleeman type, and
[finite-waves.md](finite-waves.md)) needs **both** obstacles inside a known
ball. Here only the reference is small. This is the 2D analogue of the
3D enclosure certificate in [first-pattern.md](first-pattern.md), and of
[capacity-control.md](capacity-control.md) in the bounded-diameter form;
see the limits section for why the diameter cannot simply be dropped in
2D. The logarithmic capacity enters through
\(\Lambda=\log(\rho_0/\operatorname{cap}\overline D)\), \(\rho_0=2e^{-\gamma}/k\).

## Notation

* \(t=kR\). Put \(c=2e^{-\gamma}\approx1.1229\), so \(\rho_0=c/k\), and
  \(\Gamma_0(x)=\frac1{2\pi}\log(\rho_0/|x|)\).
* \(G_k=\frac i4H^{(1)}_0(k|x|)=\Gamma_0+\frac i4+L\). Writing \(s=kr\),
  \[
  L=\tfrac1{2\pi}\log\tfrac{c}{s}\,(J_0(s)-1)-\tfrac{1}{2\pi}S(s)+\tfrac i4(J_0(s)-1),
  \]
  where \(S(s)=\sum_{m\ge1}(-1)^{m+1}H_m(s^2/4)^m/(m!)^2\).
* Extend the scattered field by \(s=-I\) inside \(D\), with
  \(I=e^{ikx\cdot d}\). Then \(\mu=(-\Delta-k^2)s\) is the physical single
  layer on \(\partial D\), with bounded density, and \(s=G_k*\mu\).
* \(Q=\mu(\mathbb R^2)\). Let \(\mu_{\rm eq}\) be the equilibrium measure,
  \(g\) the Green function of \(E_D\) with pole at \(\infty\) (set \(g=0\) on
  \(\overline D\)), and \(\Lambda=\log(\rho_0/\operatorname{cap})\ge\log(c/t)>0\).
* Split \(\mu=\mu_0+Q\mu_{\rm eq}\), so \(\mu_0\) has zero mass, and put
  \(v_0=\Gamma_0*\mu_0\). Then
  \(\Gamma_0*\mu_{\rm eq}=(\Lambda-g)/2\pi\), and \(\nabla v_0\in L^2\).

## Proof

**Step 1: energy and the dual bound.** Put
\(M^2=\|\nabla v_0\|_2^2+|Q|^2\Lambda/2\pi\). The cross terms vanish
because \(\Gamma_0*\mu_{\rm eq}\) is constant on \(\partial D\) and \(\mu_0\)
has zero mass. For \(f\) on \(\partial D\) with a compactly supported
\(H^1\) extension \(F\),
\[
 \Big|\int\bar f\,d\mu\Big|\le\|\nabla v_0\|\,\|\nabla F\|+|Q|\,\|f\|_\infty
   \le M\,N(f),\qquad
 N(f)^2=\|\nabla F\|^2+\tfrac{2\pi}{\Lambda}\|f\|_\infty^2 .
\]

**Step 2: the cutoff.** Take \(\eta=(1-g/\tau)_+\). By the coarea formula
(the flux of \(g\) through every level line is \(2\pi\)),
\(\|\nabla\eta\|_2^2=2\pi/\tau\). Since \(g_D\ge g_{B_R}=\log(|x|/R)\),
\(\operatorname{supp}\eta\subset\overline B_{\rho_1}\) with
\(\rho_1=Re^\tau\) and \(T:=k\rho_1\).

As in 3D, \(\mu_0=q_0-\operatorname{div}F_0\) with
\(q_0=\nabla\eta\cdot\nabla v_0\) and \(F_0=\eta\nabla v_0\), so
\(\|q_0\|_1\le\sqrt{2\pi/\tau}\,\|\nabla v_0\|\),
\(\|F_0\|_2\le\|\nabla v_0\|\), and
\(\|F_0\|_1\le\sqrt\pi\rho_1\|\nabla v_0\|\).

**Step 3: kernel bounds, for \(s=kr\le2T\le\frac12\).** These use
\(|J_0-1|\le s^2/4\), \(J_1\le s/2\), \(0\le S\le s^2/4\), \(S'\le s/2\),
\(S''\le\frac12\), and \(|J_0-J_1/s|\le\frac12\):
\[
\begin{split}
 |L|&\le\ell_0(s)=\tfrac{s^2}{4}\Big[\tfrac{\log(c/s)+1}{2\pi}+\tfrac14\Big],\\
 |\nabla L|&\le k\,\lambda_1(s),\quad
   \lambda_1(s)=s\Big[\tfrac{\log(c/s)+3/2}{4\pi}+\tfrac18\Big],\\
 \|\nabla^2L\|&\le k^2\Big[\tfrac{7/4+\frac12\log(c/s)}{2\pi}+\tfrac18\Big].
\end{split}
\]
The Hessian bound covers both the radial eigenvalue \(L''\) and the
tangential one \(L'/r\). There is no point mass, since \(L'\) is bounded.
Rearrangement over a set of area at most \(\pi\rho_1^2\) gives the Schur
bound
\(\mathcal S=\pi T^2a_0+\frac{T^2}{4}(\log\frac cT+\frac12)\), with
\(a_0=\frac{7/4}{2\pi}+\frac18\).

**Step 4: controlling \(L*\mu\).** Write
\(L*\mu=L*q_0+\nabla L*F_0+Q\,L*\mu_{\rm eq}\). Then
\[
\sup_{\operatorname{supp}\eta}|L*\mu|\le\sigma_0M,\qquad
\|\eta\nabla(L*\mu)\|_2\le\sigma_1M,
\]
\[
\sigma_0^2=\big(\ell_0\sqrt{2\pi/\tau}+\lambda_1\sqrt\pi T\big)^2+\tfrac{2\pi}{\Lambda}\ell_0^2,
\qquad
\sigma_1^2=\big(\sqrt\pi T\lambda_1\sqrt{2\pi/\tau}+\mathcal S\big)^2+\tfrac{2\pi}{\Lambda}(\sqrt\pi T\lambda_1)^2,
\]
where \(\ell_0=\ell_0(2T)\) and \(\lambda_1=\lambda_1(2T)\). With the
extension \(\eta\,L*\mu\),
\[
|\langle\mu,L*\mu\rangle|\le\theta M^2,\qquad
\theta^2=\big(\sqrt{2\pi/\tau}\,\sigma_0+\sigma_1\big)^2+\tfrac{2\pi}{\Lambda}\sigma_0^2 .
\]

**Step 5: the energy bound.** On \(\partial D\), \(s=-I\). Pairing,
\[
\langle\mu,s\rangle=M^2-\tfrac i4|Q|^2+\langle\mu,L*\mu\rangle,
\]
and the middle term is purely imaginary. Taking real parts and using
the extension \(\eta I\), with
\(\|\nabla(\eta I)\|^2=\|\nabla\eta\|^2+k^2\|\eta\|_2^2\),
\[
M\le\frac{N_I}{1-\theta},\qquad N_I^2=\tfrac{2\pi}{\tau}+\pi T^2+\tfrac{2\pi}{\Lambda}.
\]

**Step 6: the exact monopole.** We have \(\int v_0\,d\mu_{\rm eq}=0\). On
\(\partial D\), \(v_0=-I-\frac{iQ}4-L*\mu-Q\Lambda/2\pi\). Hence
\(Q(\Lambda/2\pi+i/4)=-\int I\,d\mu_{\rm eq}-\int L*\mu\,d\mu_{\rm eq}\), and
\[
|Q|\le\frac{2\pi(1+\sigma_0M)}{\sqrt{\Lambda^2+\pi^2/4}} .
\]

**Step 7: the certificate radius.** By Graf's addition theorem, for
\(|x|>R\),
\[
u^s(x)=\sum_n\beta_nH_n(k|x|)e^{in\theta},\qquad
\beta_n=\tfrac i4\int J_n(k|y|)e^{-in\theta_y}\,d\mu(y).
\]
* For \(n=0\): \(|\beta_0|\le\frac14\big(|Q|+M N(J_0-1)\big)\).
* For \(|n|\ge1\): \(|\beta_n|\le\frac M4N(J_ne^{in\theta})\). Here
  \(|J_n|\le(s/2)^n/n!\), and
  \(|\nabla(J_n e^{in\theta})|=k\sqrt{(J_{n-1}^2+J_{n+1}^2)/2}\le k(s/2)^{n-1}/(n-1)!\).

Since \(|H_n(kr)|\) decreases in \(r\),
\(\sup_{|x|\ge\rho}|u^s|\le\Sigma:=\sum_n|\beta_n||H_n(k\rho)|\).

**Step 8: conclusion.** If \(\Sigma<1\), the total field has no zeros on
\(|x|\ge\rho\). Suppose a soft rival reached \(|x|\ge\rho\). At its
farthest point, which is approached along a ray in the common exterior,
the reference field would vanish. So every rival, and hence the filled
hull, lies in \(B_\rho\). A discrepancy component \(\Omega\subset B_\rho\)
carries the two independent real Dirichlet eigenfunctions
\(\Re u,\Im u\) at \(k^2\) (independent by unique continuation to the
plane wave). So \(k^2\ge\lambda_2(\Omega)\ge\lambda_2(B_\rho)=(j_{1,1}/\rho)^2\).
If \(k\rho<j_{1,1}=3.8317\), this is impossible.

**Monotonicity.** At fixed \(\tau\) and \(P=k\rho\), every bound above is
increasing in \(t\). The functions \(x^2(\log\frac cx+1)\),
\(x(\log\frac cx+\frac32)\) and \(\mathcal S\) increase for \(x<c\), and
\(1/\Lambda\) increases with \(t\). So one evaluation at \(t=t_0\) covers
all \(0<t\le t_0\).

## Certificate

`soft_small_2d_cert.py` evaluates every bound at \(t=2/25\),
\(\tau=47/100\), \(P=19/5<j_{1,1}\) in exact rational interval arithmetic,
with outward rounding at \(10^{-24}\):

* logarithms, exponentials, \(\pi\) and \(\gamma\) are enclosed by series
  with remainders;
* \(|H_n(19/5)|\) for \(n\le8\) comes from the rational Hankel enclosures
  of `disk_exterior.py`;
* orders \(n\ge9\) are bounded by a geometric tail using
  \(|H_{n+1}|\le(2n/P+1)|H_n|\).

\[
\theta\le0.35249,\quad M\le6.13841,\quad \Lambda\ge2.64166,\quad
\Sigma\le0.92777<1 ,
\]
with the tail contributing \(2.4\cdot10^{-12}\). A floating-point search
over \((\tau,P)\), in `soft_small_2d.py`, gives the best threshold of this
method as \(t_0\approx0.0837\).

## What worked and what failed

**Worked:**

* The log-energy is positive definite as soon as \(\operatorname{cap}<\rho_0\).
* The split \(\mu=\mu_0+Q\mu_{\rm eq}\) separates the logarithmically
  growing monopole from a finite-energy part.
* The \(\frac i4|Q|^2\) term is purely imaginary, so it drops out of the
  real-part energy identity.
* The monopole is computed *exactly* through the equilibrium measure.
  Its contribution to the certificate, about
  \((\pi/2)|H_0(k\rho)|/\Lambda\), is what makes a margin possible at all.

**What failed / limits:**

* **Diameter cannot be traded for capacity alone in this method.** In 3D,
  \(|G_k-G_0|\le k/4\pi\) uniformly. In 2D, \(L\) grows like
  \(\frac1{2\pi}\log(kr)\) for \(kr\gg1\). Take two tiny far-apart components
  with opposite incident phases. The harmonic-measure average of \(I\)
  near one component is then about \(1\), while the equilibrium average
  is about \(0\), and the global static comparison loses its margin. A
  capacity-only planar theorem would need a cluster analysis like
  [experiment 36](cluster-enclosure.md), with the true decaying kernel
  between distant groups.
* The constant \(0.08\) is far from sharp. The energy bounds are crude
  (\(M\le6.1\)), and the enclosure ball reaches \(k\rho=3.8\), just under
  \(j_{1,1}\).
* Only soft rivals are covered.

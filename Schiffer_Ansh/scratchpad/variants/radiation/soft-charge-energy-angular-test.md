# A diameter-free positive-energy inequality for a whole soft far-field column

Let \(K\) be a smooth compact sound-soft solid in three dimensions, \(\Gamma=\partial K\), \(a=\operatorname{cap}(K)/(4\pi)\), and \(I_d=e^{ikd\cdot x}\). Normalize the scattered field by \(u^s=e^{ikr}F(\omega,d)/r+O(r^{-2})\). Fix this single incidence and write \(F(\omega)=F(\omega,d)\). Let \(m>0\) be a freely chosen screening parameter, \(t=\sqrt{k^2+m^2}\), and set
\[
 L(z)=1+z+z^2/3,\qquad M(z)\log M(z)=zL(z),\quad M(z)\ge1,\qquad
 \delta=(1+k^2/m^2)[M(ma)-1].
\]
Suppose \(\delta<1\). Put \(b=-\operatorname{Re}F(d)\), \(c=\operatorname{Im}F(d)\). Then \(b>0,\ c>0\), and
\[
 |c|\le\delta |F(d)|,\qquad
 X_+=\frac{b+\sqrt{\delta^2 b^2-(1-\delta^2)c^2}}{1-\delta^2}.
\]
Every finite angular measure \(g\), with receiver \(H_g(x)=\int_{\mathbb S^2}e^{ik\omega\cdot x}\,dg(\omega)\), satisfies
\[
 \boxed{\quad\left|\int_{\mathbb S^2}F(\omega)\,d\bar g(\omega)\right|^2
 \le a L(ta) X_+\,\sup_{x\in\mathbb R^3}|H_g(x)|^2 .\quad} \tag{1}
\]
A single point direction gives a bound for each far-field amplitude. Several receivers can use interference in their synthetic test field even though the true incident illumination stays fixed. No ball encloses the obstacle in this test.

## 1. Audit of the layer coercivity

Let \(G=e^{ikr}/(4\pi r),\ N=1/(4\pi r),\ Y_m=e^{-mr}N\); use \(S_k,N,B\) for the surface traces of their layer operators. The positive Yukawa form \(E_m(q)=\langle q,Bq\rangle\) defines a Hilbert norm on \(H^{-1/2}(\Gamma)\). The dual trace energy of a given \(f\) is the minimum whole-space \(H^1_m\) norm squared of fields with trace \(f\).

Write \(V_m[f]\) for the minimizing lift, i.e. the two-sided homogeneous Yukawa solution with decay and specified trace. The positive surface charge \(\rho_m\) of \(v_m=V_m[1]\) satisfies \(v_m=Y_m*\rho_m\) and \(|V_m[f]|\le v_m\|f\|_\infty\). The capacity comparison
\[
 \rho_m(\Gamma)\le 4\pi a L(ma),\qquad
 \sup_\Gamma N*\rho_m\le M(ma)
\]
follows by the equilibrium-level trial \(p\exp[-ma(1/p-1)]\), constant one on the solid, and Jensen's inequality applied to \(N(x-y)d\rho_m(y)/(N*\rho_m)(x)\) on the wall. In particular \(M(z)<e^z\) for \(z>0\), since \(L(z)<e^z\). [Coarea and Jensen proof](../../soft-yukawa-two-masses.md)

For \(\theta\in\mathbb R\) define \(A_\theta=\operatorname{Re}[e^{i\theta}(S_k-B)]\), with real part taken in the Hermitian sense. The complex kernel is symmetric in its variables. Consequently the kernel of \(A_\theta\) is its scalar real part, and, for a real smooth trace \(f\),
\[
 A_\theta B^{-1}f=(m^2+k^2)\,[N\cos(kr+\theta)]* V_m[f]\big|_{\Gamma}.
\]
This is the free resolvent difference, evaluated on a charge whose Yukawa field is \(V_m[f]\). The identity extends complex linearly. Since \(m^2N*Y_m=N-Y_m\), its operator norm on \(C(\Gamma)\) is at most \((1+k^2/m^2)\sup_\Gamma(N*\rho_m-1)\le\delta\).

This estimate transfers to the selfadjoint operator in the Hilbert space of traces with norm \(f\mapsto\|B^{-1/2}f\|_2\). The relative difference is compact there. In detail the kernel difference has no leading layer singularity, and on each compact ambient region the outgoing-minus-screened potentials of a surface charge in \(H^{-1}\) gain two further local derivatives by the resolvent identity. Hence \(A_\theta B^{-1}\) maps trace \(H^{1/2}\) boundedly into \(C(\Gamma)\) and compactly back to \(H^{1/2}\). Every nonzero Hilbert eigenvalue has a continuous eigenfunction, so its absolute value is at most the continuous-trace operator bound. This justification works for a fixed compact \(C^2\) wall, with no uniform wall regularity constants required. Applying the Hilbert bound for all \(\theta\) gives
\[
 |\langle q,(S_k-B)q\rangle|\le\delta E_m(q).
\]
The Newton comparison \(N\le M(ma)B\) follows identically from \((N-B)B^{-1}f=m^2N*V_m[f]\). The inequalities with \(e^{ma}\) instead of \(M(ma)\) follow as weaker bounds.

For the actual physical charge \(q=\partial_\nu U\), the total field is \(I_d-G*q\). Therefore \(S_k q=I_d\), and \(-4\pi F(\omega)=\langle I_\omega,q\rangle\) with conjugation in the first slot. With \(x=E_m(q)/(4\pi)\) we obtain the measured circle
\[
 (x-b)^2+c^2\le\delta^2 x^2 .
\]
The smaller and larger quadratic roots bracket \(x\); its upper root is \(X_+\). In particular \(X_+\le b/(1-\delta)\). Positivity of \(c\) follows from the optical theorem and the impossibility of a nonempty soft solid with a zero scattered column. The proof of this last fact is simply Rellich's lemma followed by the nonvanishing of the incident plane on the wall.

## 2. Interfering receivers and an equivalent finite source measure

Take the real two-sided \(v_t=V_t[1]\) with trace one, and let \(w=|\nabla v_t|^2+t^2v_t^2\in L^1(\mathbb R^3)\). Then \(\int w=\rho_t(\Gamma)\le4\pi a L(ta)\). For every \(H_g\) we have the exact identity
\[
 \|v_t H_g\|_{H^1_m(\mathbb R^3)}^2=\int_{\mathbb R^3} w|H_g|^2 .
\]
Indeed \(2|\nabla H_g|^2=\Delta|H_g|^2+2k^2|H_g|^2\). The term \(\tfrac12\int v_t^2\Delta|H_g|^2\) cancels the cross derivative \(\tfrac12\int\nabla(v_t^2)\cdot\nabla|H_g|^2\). This uses one whole-space integration by parts; the continuous \(v_t\) and its weak gradient introduce no interior interface term. A cutoff at infinity can be removed by exponential decay. The test field \(v_tH_g\) equals \(H_g\) on \(\Gamma\). Yukawa energy duality yields
\[
 (4\pi)^2\left|\int F\,d\bar g\right|^2
 \le E_m(q)\int w |H_g|^2 .
\]
This proves (1). For finitely many directions, polarization amounts to a positive semidefinite matrix upper bound using the Gram matrix of the plane exponentials in \(L^2(w\,dx)\). A plane receiver has exactly the energy \(\rho_t(\Gamma)\), so the parent's simpler pointwise test follows with gap \(1-(1+k^2/m^2)(e^{ma}-1)\) and numerator \(a e^{ta}\) as stated.

The map \(H_g\mapsto-4\pi\int \overline F\,dg\) is a bounded linear functional on the subspace of \(L^2(w\,dx)\) spanned by these waves, with norm at most \(\sqrt{E_m(q)}\). Hilbert space representation gives a complex function \(f\in L^2(w\,dx)\) with that same norm bound and \(-4\pi F(\omega)=\int e^{-ik\omega\cdot x} f(x)w(x)\,dx\). Thus a volume density matching the entire measured Fourier shell has total variation at most \(4\pi\sqrt{a L(ta)X_+}\). This energy construction controls one equivalent source; it gives no support condition beyond the integrable weight.

## 3. A quadratic one-sided forward error without a diameter restriction

Let \(\kappa=ka,\ j=\min\{\delta,\kappa L(ta)\},\ \lambda=j/(1-\delta)\). Uniformly for all these shapes,
\[
              -\operatorname{Re}F(d)\ \ge\ a/\sqrt{1+\lambda^2}.
              \tag{2}
\]
In particular take \(m=k\) and let \(\kappa\downarrow0\). Then
\[
          -\operatorname{Re}F(d)\ \ge\
                     a\left[1-\tfrac12\kappa^2+O(\kappa^3)\right].
\]
An absolute complex forward error divided by \(a\) of order \(\kappa\) is already attained by the imaginary part for a sphere. Here only the possible shortfall of the real part against the static capacity is second order. The bound does not assert that a positive excess is second order. [Complex-column comparison](../../soft-equilibrium-column-sharp.md)

To prove (2), in the Hilbert space whitened by \(B\) write \(R,J\) for the Hermitian real and imaginary parts of the relative layer. Then \(R\ge(1-\delta)I\), \(0\le J\le jI\). The imaginary kernel equals \(k/(16\pi^2)\int_{\mathbb S^2}e^{ik\omega\cdot(x-y)}\,d\omega\), proving positivity. Cauchy–Schwarz against the modulated trial \(v_tI_\omega\) and integration over \(\omega\) give the sharper norm bound \(\kappa L(ta)\). Normalizing the forward trace \(f=B^{-1/2}I_d|_\Gamma\), one finds
\[
 4\pi b=\langle f,\operatorname{Re}[(R+iJ)^{-1}]f\rangle
       =\langle f,(R+JR^{-1}J)^{-1}f\rangle.
\]
The identity follows by conjugating with \(R^{1/2}\) and applying \(\operatorname{Re}(I+iT)^{-1}=(I+T^2)^{-1}\) for selfadjoint \(T\). Moreover \(JR^{-1}J\le\lambda J\).

Let \(\mu\) be the positive Newtonian equilibrium measure, \(C=\mu(\Gamma)=4\pi a,\ p=I_d\mu\), and use \(B^{1/2}p\) as a test vector in the variational formula for the positive inverse. Its pairing with \(f\) is \(C\). Writing \(A+iD=\langle p,S_kp\rangle/C\), we have \(D\ge0\) and
\[
 A+iD=\iint e^{ik|x-y|}\cos(kd\cdot(x-y))\,
          \frac{N(x-y)\,d\mu(x)d\mu(y)}{C},\qquad A^2+D^2\le1 .
\]
Indeed the last integration measure is a probability and the sine of the odd directional phase cancels by exchange of \(x,y\). Consequently the energy denominator of this test is at most \(C(A+\lambda D)\le C\sqrt{1+\lambda^2}\). The lower bound is (2).

## 4. Physical examples separate the upper and lower error orders

**Positive excess of first order.** Take two balls of radius \(r\) separated by fixed center distance \(\ell=\pi/k\), with incidence perpendicular to the center line. Their static capacitary radius and observed forward value satisfy
\[
 a=2r-2r^2/\ell+O(r^3),\qquad
 b=2r+2r^2/\ell+O(r^3),\qquad
 (b-a)/a=\kappa/\pi+O(\kappa^2).
\]
To check the expansions, pull each charge back to the unit sphere as \(r\,\rho_j(\eta)dS_\eta\). The diagonal trace block becomes \(N_{\mathbb S^2}+ikr\int(\cdot)/(4\pi)+O(r^2)\), and the other block is \(r e^{ik\ell}\int(\cdot)/(4\pi\ell)+O(r^2)\), as bounded maps from \(H^{-1/2}\) to \(H^{1/2}\). The two leading static blocks are invertible. Thus \(\rho_j=I_d(c_j)+O(r)\). Average the boundary equation over \(\eta\): the unit-sphere static layer average equals the input average, and the \(r\)-linear incident dipole has zero mean. This gives
\[
 \tfrac1{4\pi}\int \rho_j=I_d(c_j)(1-ikr)
          -r e^{ik\ell} I_d(c_{3-j})/\ell+O(r^2).
\]
The outgoing forward Fourier test has first dipole term of zero average to this same order. Taking the real part yields the formula, with \(e^{ik\ell}=-1\) and equal incident phases on both centers. Setting \(k=0\) yields the static formula.

The positive-excess examples can also be connected. For each fixed \(r\), join the balls by a smooth slender tube along their center segment, shrinking to that line. The segment has zero Newtonian capacity in three dimensions by a logarithmic cylindrical cutoff. Thus the Dirichlet energy spaces with zero trace on the shrinking solids converge in the Mosco sense to the space for the two balls. Indeed weak limits vanish on both balls, and smooth recovery tests away from the balls can be cut off around the segment at vanishing \(H^1\) cost. The same cutoffs imply convergence of Newtonian capacity. On a fixed encompassing ball, normalize any putative unbounded outgoing solution sequence in \(H^1\); compact embedding, the exact outgoing DtN condition, and the recovery tests give the zero incident homogeneous limit for the balls. The Gårding inequality then contradicts normalization. This gives boundedness and convergence to the physical exterior wave by uniqueness, hence far convergence. Choose the thickness for each \(r\) to change both \(a\) and \(F(d)\) by at most \(r^3\).

**Negative shortfall of second order.** For one fixed smooth obstacle let \(P=d\cdot x,\ \nu=\mu/C\), and \(E(P,P)=\langle P,N^{-1}P\rangle\) be the static two-sided trace energy. At \(k\to0\),
\[
 \frac b a=1+k^2\left[
  \frac{E(P,P)}C-\int P^2\,d\nu
     +\frac a2\iint |x-y|\,d\nu(x)d\nu(y)-a^2\right]+O_K(k^3).
 \tag{3}
\]
Indeed the operator expansion is \(S_k=N+ik\,{\bf1}\otimes{\bf1}/(4\pi)-k^2|x-y|/(8\pi)+O_K(k^3)\). Expand its inverse, paired with the two traces \(e^{ikP}\). The two incident derivatives produce the first two terms of (3). The real kernel correction contributes the mean distance term. The twice-applied constant kernel contributes \(-a^2\). The cross term from the first derivative of the two incident factors in the rank-one quadratic form vanishes because it is the derivative of \(|\int I_d\,d\mu|^2\) at zero.

For an oblate spheroid of semiaxes \(R,R,h\), take incidence along its short axis. Then \(\nu\) is the image of uniform probability on the unit sphere under \(\operatorname{diag}(R,R,h)\), and \(a=f/\arctan(f/h)\) with \(f=\sqrt{R^2-h^2}\). One direct check uses confocal coordinates \(x_\perp=f\sqrt{1+\xi^2}\sin\theta\,e_\varphi,\ x_3=f\xi\cos\theta\). The exterior potential \(\arctan(1/\xi)/\arctan(f/h)\) is harmonic, equals one on \(\xi=h/f\), and has uniform flux in the spherical measure since \(h_\theta h_\varphi/h_\xi=f(1+\xi^2)\sin\theta\). Its far coefficient is \(a\).

As \(h\downarrow0\), \(a\to2R/\pi,\ \int P^2\,d\nu=h^2/3\), and \(E(P,P)\to0\). For \(R=1\), a trial \(z\eta(z/h)\chi(|x_\perp|)\), with each Lipschitz cutoff one through 1, decreasing linearly to zero at 2, has Dirichlet energy at most \(16\pi h(9+4h^2)\). When \(h=0\), the distribution of \(x-y\) is the plane projection of the difference of two independent uniform sphere points times \(R\). The sphere chord has mean length \(4/3\), and its independent uniform direction has mean projected length \(\pi/4\). Hence the limiting mean distance is \(\pi R/3\), with error at most \(4h/3\) for positive \(h\) by coupling the chording directions. The resulting coefficient of \(\kappa^2\) in (3) tends to \(\pi^2/12-1<-0.1775\).

For an explicit positive-volume smooth witness take \(R=1,\ h=10^{-5}\). The elementary bounds \(a>0.6366\), mean chord \(<\pi/3+4h/3\), and the displayed trial give the coefficient of \(\kappa^2\) at most
\[
 4h(9+4h^2)/(0.6366)^3+(\pi/3+4h/3)/(2\cdot0.6366)-1<-0.175 .
\]
Thus a uniform improvement to \(o(\kappa^2)\) in the negative shortfall is impossible even for smooth, connected, convex obstacles. The use of uniform sphere probability in evaluating the equilibrium integrals is a deterministic surface-integration identity; the conclusions hold for the specified obstacles.

## 5. Arbitrarily large total capacity under a local condition

The proof actually uses \(\beta_m=\sup_\Gamma(N*\rho_m-1)\). Take \(\delta=(1+k^2/m^2)\beta_m<1\), \(j=\min\{\delta,k\rho_t(\Gamma)/(4\pi)\}\), and \(\lambda=j/(1-\delta)\). Then (2) and
\[
 \frac1{\sqrt{1+\lambda^2}}\ \le\ \frac{-\operatorname{Re}F(d)}a
             \ \le\ \frac{1+\beta_t}{1-\delta}
\]
follow for any total capacitary radius. In fact \(\rho_t(\Gamma)=\int(N*\rho_t)d\mu\le(1+\beta_t)C\), and the upper bound follows from (1) at the forward angle before inserting the total-radius estimates. The lower shortfall is quadratic in \(\delta\) as \(\delta\to0\), regardless of total capacity.

For disjoint balls of radii \(r_i\) and centers \(c_i\), the two-sided screened charge of the union on each ball is at most the charge of that ball alone: the interior lifts coincide, and the exterior maximum principle gives the normal derivative inequality. The single-ball surface charge has total mass \(4\pi r_i L_i\) with \(L_i=mr_i(1+\coth(mr_i))\), obtained from the radial solutions on both sides. Newton's shell theorem gives on the \(i\)th wall
\[
 N*\rho_m\le L_i+\sum_{j\ne i}\frac{r_j L_j}{|c_i-c_j|-r_i}.
\]
Uniform smallness of \(k\max_i r_i\) and of the analogous row without \(L_j\) therefore makes \(\beta_k,\beta_{\sqrt2 k}\) small independently of the number of sites. Their total capacitary radius can grow without bound: the sum of the individual static measures has potential at most \(1+\sup_i\sum_{j\ne i}r_j/(|c_i-c_j|-r_i)\) on every wall and hence everywhere by the maximum principle. Scaling this trial measure gives a lower bound for \(a\) by \(\sum_i r_i\) divided by that same factor.

For explicit thresholds assume \(k\max_i r_i\le1/100\) and \(\sup_i\sum_{j\ne i}r_j/(|c_i-c_j|-r_i)\le1/100\). Use \(m=k\), \(L_i\le1+mr_i+(mr_i)^2/3\) from the trial in §1. Then \(\delta\le0.040268\) and direct substitution yields
\[
                  0.99912\,a\ \le\ -\operatorname{Re}F(d)\ \le\ 1.06734\,a .
\]
For \(N\) equal sites of radius \(r\) equally spaced along a line, spacing at least \(r[1+200(1+\log N)]\) suffices for the row test by the harmonic sum bound. Their capacitary radii satisfy \(a\ge Nr/1.01\). The constants above are sufficient ones. The quadratic lower-shortfall order is sharp for the general local theorem: on each fixed scaled spheroid, \(N*\rho_m=1+ma+O_K((ma)^2)\) uniformly on the wall by the screened layer expansion, and the flat physical witness of §4 has a strictly negative second coefficient. The positive first-order example also consists of two balls with small local rows. The optimal lower coefficient for collections consisting only of balls is not inferred by the spheroid example.

The same data necessarily have a large directional peak. The optical theorem gives \(c=k\int|F|^2/(4\pi)\), while the relative imaginary layer is at most \(j\), so \(c\le j x\le j b/(1-\delta)\). Therefore the normalized forward directivity obeys
\[
 \frac{4\pi |F(d)|^2}{\int_{\mathbb S^2}|F(\omega)|^2\,d\omega}
 \ \ge\ \frac{ka(1-\delta)}{j\sqrt{1+\lambda^2}} .
\]
By Chebyshev's inequality, the area fraction on which \(|F|\ge\alpha |F(d)|\) is at most the reciprocal of this bound times \(\alpha^{-2}\). This permits several peaks. Linear growth of directivity with the number of sites can occur: for fixed \(N\) identical balls, send their pairwise separations to infinity. The finite coupled boundary integral system tends to its invertible diagonal blocks, so the far pattern approaches the sum of translated single-ball patterns. Forward phases coincide; each distinct pair's integrated cross term tends to zero by the decay of the Fourier transform of a smooth spherical density. Thus the directivity tends to \(N\) times the single-ball directivity. Choosing the separations large enough for each \(N\) provides the asserted family.

**What worked.** Rotating the relative Hermitian form uses the measured imaginary forward amplitude. Using the screened surface equilibrium with the equilibrium-level trial improves both scalar constants for any electrical diameter. The exact modulation identity admits arbitrary finite receiver combinations at their true interference cost.

**What failed.** A bound on the complex operator on continuous traces does not by itself give a Hilbert operator norm for a nonnormal operator. The rotated selfadjoint comparison resolves numerical range only. Testing each angle separately and applying the triangle inequality loses phase constraints. For directions \(\pm e_1,\pm e_2\), the weights \((1,1,1,-1)\) yield \(H=2\cos(kx_1)+2i\sin(kx_2)\), with supremum \(2\sqrt2\) versus weight variation \(4\). For many other collections their true supremum does equal total variation, so multiple receivers need structured directions to improve this shape-independent bound.

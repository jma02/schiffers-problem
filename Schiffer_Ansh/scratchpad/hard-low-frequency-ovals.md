# A fixed hard ellipse and a fixed smooth nonanalytic oval at low frequency

In the plane fix a sound-hard obstacle \(D\) with connected exterior. For each of the following two choices there is \(k_0(D)>0\) such that, for \(0<k<k_0(D)\), the full complex far field of **one prescribed plane wave** identifies \(D\) among all admissible \(C^2\) competitors, including disconnected competitors of arbitrary initial size. The threshold is uniform in the incident direction.

* \(D\) is a fixed noncircular ellipse.
* \(D\) is a fixed \(C^\infty\) Jordan domain with at least one point where its boundary is not a real-analytic embedded curve.

The arguments give qualitative thresholds. The [ellipse continuation](phase-ellipses.md) and [planar Neumann contact lemma](hard.md) are used below.

## Experiment 1. A smallness criterion without star-shapedness

For a fixed bounded \(C^2\) obstacle, write the outgoing field as the single-layer potential \(w=S_k\sigma\) with fundamental solution \(\Phi_k(r)=iH_0^{(1)}(kr)/4\). The exterior normal trace is \(L_k\sigma=(-I/2+K'_k)\sigma=-\partial_\nu e^{ikx\cdot d}\), with normal pointing away from \(D\). The static operator \(L_0\) on continuous densities is invertible. Its integral kernel apart from \(-I/2\) is compact for \(C^2\) curves (the normal component of the chord vanishes quadratically, and its divided difference extends continuously to the diagonal). If the exterior derivative of the static single layer vanishes then its density has total integral zero, by flux at infinity and the logarithmic asymptotic. The potential consequently decays, and the exterior harmonic energy identity gives zero throughout the connected exterior. Interior Dirichlet uniqueness and the normal jump give zero density. Invertibility follows by the Fredholm alternative.

For bounded \(r\) the Hankel expansion gives \(\Phi_k(r)=-(2\pi)^{-1}\log r+c(k)+O(k^2r^2(1+|\log(kr)|))\), where \(c(k)=O(1+|\log k|)\), with differentiated error \(O(k^2r(1+|\log(kr)|))\). Thus \(L_k=L_0+O_D(k^2(1+|\log k|))\) in continuous-density operator norm. For small \(k\) the density is \(O_D(k)\) uniformly in \(d\). Furthermore \(\sup_{x\in\overline E_D}\int_{\partial D}|\Phi_k(|x-y|)|\,ds_y\le C_D(1+|\log k|)\). For \(k|x-y|\ge1\) the kernel is bounded; for smaller arguments its modulus is bounded by a constant times \(1+|\log k|+\log_+(1/|x-y|)\). The last term has uniformly bounded boundary integral by the uniform \(O_D(r)\) length of intersection with a small radius-\(r\) ball in a finite smooth atlas. Hence \(\sup_{\overline E_D}|w|\le C_D k(1+|\log k|)<1\) for \(k\) sufficiently small. [Small-argument series](https://dlmf.nist.gov/10.8) · [Large-argument Hankel estimate](https://dlmf.nist.gov/10.17)

The total field \(u=e^{ikx\cdot d}+w\) has a smooth single-valued phase \(\varphi=kx\cdot d+\operatorname{Im}\log(1+e^{-ikx\cdot d}w)\), with the principal logarithm. Write \(J=\operatorname{Im}(\bar u\nabla u)=|u|^2\nabla\varphi\). Then \(\operatorname{div}J=0\) and \(\operatorname{div}(\varphi J)=|u|^2|\nabla\varphi|^2\). If \(D'\) gives equal data, let \(G\) be the unbounded joint exterior. Rellich's lemma and continuation identify the two physical fields there. The normal component of \(J\) vanishes on the boundary of each obstacle accessible from \(G\), using its physical Neumann field. Integrating \(\operatorname{div}(\varphi J)\) on \(E_D\) and on \(G\) with the same outer cutoff equal to one on a ball containing both obstacles gives
\[
\int_{E_D\setminus G}|u|^2|\nabla\varphi|^2=0 .
\]
For the possibly irregular \(G\), insert an inner cutoff zero within distance \(\epsilon\) of the two closed obstacles, rising linearly to one by \(2\epsilon\). The layer has volume \(O(\epsilon)\). In it, the distance gradient is almost everywhere the nearest surface's normal at the projection. By continuity of that obstacle's physical gradient up to its boundary and its Neumann trace, the current's component in this direction is \(o(1)\), uniformly for the fixed pair. The phase is bounded on the compact cutoff region. This makes the cutoff error \(o(1)\). The same argument is simpler for \(E_D\). The outer cutoff errors cancel.

Every protrusion of \(D'\) beyond \(D\) gives an open subset in \(E_D\setminus G\). On it the phase would be constant. A nonzero real projection of \(u\) would then vanish throughout \(E_D\) by continuation. Along the incident axis at infinity this contradicts the traveling plane wave. Thus \(D'\subseteq D\).

**What worked.** A single-layer norm estimate on the *fixed* shape gives a global phase and one-sided inclusion against unrestricted rivals. Cavities in the true obstacle only affect the threshold.

**Where it stops.** An inner rival with a narrowing neck need not obey the same estimate uniformly over its shape. The inclusion alone leaves strictly nested rivals.

## Experiment 2. A single nonanalytic point on a smooth wall

Suppose the true \(C^\infty\) Jordan curve has a nonanalytic point. After Experiment 1, a rival touching this boundary agrees globally with the true domain. Indeed, by nesting the contact is from the same side, and the region outside the larger obstacle is the connected common exterior. The planar contact lemma propagates equality along the true connected boundary, identifying it with a rival boundary component even when other components were initially allowed. Its presence separates any remaining interior exterior point from infinity. Connectedness of the rival exterior and regular openness give equality.

A remaining rival therefore has closure strictly inside \(D\). Its total field \(u'\) is analytic in a neighborhood of the whole true wall, and has zero normal trace on that wall. Consequently the true curve is contained in the zero set of the analytic function \(W=\det(\nabla\Re u',\nabla\Im u')\). This function is nontrivial in the rival's connected exterior: the nonzero scattered far field in a direction not parallel to incidence gives a sequence where the two gradients have nonzero determinant. [Far-field determinant calculation](exposed-patches.md)

A \(C^\infty\) embedded planar graph contained in a nonzero analytic zero set is real analytic locally. To see this, take coordinates with the tangent horizontal, choosing the vertical axis transverse to the graph and also generic for Weierstrass preparation of \(W\). The plane curve germ has finitely many convergent Puiseux branches over each half of the horizontal axis. Distinct branches have no crossings in a sufficiently short punctured half-interval. The smooth graph must coincide with one on each side. A first noninteger power would obstruct differentiability to the next integer order. Thus both half-branches have ordinary convergent Taylor series, and all their coefficients agree by smoothness at the center. This contradicts the chosen nonanalytic point. [Puiseux decomposition for analytic curve germs](https://ghomi.math.gatech.edu/Papers/tc.pdf)

**What worked.** Strict nesting exposes the *entire* larger boundary to one analytic exterior field. This lets one nonanalytic point eliminate every strictly smaller rival for a fixed smooth oval.

The same conclusion holds for a fixed finite union of disjoint smooth Jordan obstacles when each boundary component contains such a point. For each component separately, failure of any contact would expose the entire component to the rival's analytic determinant. A contact instead propagates around that same component. When all of the boundary components are identified, any missed interior exterior point would be separated from infinity.

**Where it stops.** The ellipse is analytic everywhere. An arbitrary \(C^2\) curve can also join analytic branches with finite-order contact. Smoothness is used in the Puiseux step.

## Experiment 3. Compute the continued hard ellipse field to second order

Consider a noncircular ellipse with semiaxes \(a>b>0\), major axis horizontal, \(f=(a^2-b^2)^{1/2}\). Use \(z=x+iy=f\cosh(\mu+i\theta)\). Its wall has \(\mu=\mu_0>0\), \(a=f\cosh\mu_0,\ b=f\sinh\mu_0\). Let \(A=\cos\alpha,\ B=\sin\alpha\) for incidence \(d=(A,B)\), and \(L=Ax+By\). Denote by \(U\) the continued total field on the coordinate cylinder. The metric factor is \(h^2=f^2(\cosh 2\mu-\cos2\theta)/2\), and \((\partial_\mu^2+\partial_\theta^2+k^2 h^2)U=0\). On \(-\mu_0\le\mu\le\mu_0\) we claim
\[
U=1+C(k,d)+ikX+k^2Y+R,\qquad \|R\|_{C^2}=o(k^2)
\]
uniformly in \(d\), with \(C=O_D(k^2(1+|\log k|))\) independent of position. Set
\[
\begin{split}
X&=f e^{\mu_0}\cosh(\mu-\mu_0)(A\cos\theta+B\sin\theta),\\
B_0&=ab/2,\quad B_c=(ab/2)(A^2-B^2),\quad B_s=(f^2/2)AB\cosh(2\mu_0),\\
Y&=-L^2/2+B_0\mu-\tfrac12 e^{-2(\mu-\mu_0)}(B_c\cos2\theta+B_s\sin2\theta).
\end{split}
\]
These functions are real. Both have zero \(\mu\)-derivative on the wall. The first is harmonic and differs from \(L\) by a decaying exterior harmonic function. For the second, \(Y+L^2/2\) is harmonic and its prescribed \(\mu\)-derivative is \(LL_\mu=B_0+B_c\cos2\theta+B_s\sin2\theta\) at \(\mu_0\). Its growth is logarithmic at infinity.

Here are details of the error estimate through the physical wall. The single-layer calculation of Experiment 1 gives real fixed densities \(\sigma_1=L_0^{-1}(-\partial_\nu L)\), \(\sigma_2=L_0^{-1}(L\partial_\nu L)\) and
\[
\sigma=ik\sigma_1+k^2\sigma_2+O_D(k^3(1+|\log k|)).
\]
The first density integrates to zero by the exterior flux and \(\int_{\partial D}\partial_\nu L=0\). On the boundary use \(S_k=S_0+c(k)\int_{\partial D}(\cdot)\,ds+O_D(k^2(1+|\log k|))\) in the uniform norm. This yields \(L+S_0\sigma_1=X\), \(-L^2/2+S_0\sigma_2=Y+\text{constant}\) on the physical sheet, by static exterior Neumann uniqueness for harmonic differences bounded at infinity. The coefficients of the logarithms in the second identity match by the boundary flux. Hence the trace remainder, after absorbing constants in \(C\), is \(O_D(k^3(1+|\log k|)^2)\) in supremum norm. Its normal-coordinate derivative vanishes exactly on the wall.

Small physical trace error alone does not control inward continuation. For that step use the real orthonormal angular eigenbasis \(\phi_j\) of \(A_k=-\partial_\theta^2+(k^2 f^2/2)\cos2\theta\) from the ellipse continuation proof, with eigenvalues \(\lambda_j\), and set \(n_j=\sqrt{1+\max(\lambda_j,0)}\). The high eigenvalues grow quadratically in \(j\), with uniform comparison for \(k\le1\). Every fixed real derivative of \(\phi_j\) is bounded by a polynomial in \(n_j\) uniformly, by its ODE and one-dimensional Sobolev embedding.

For every \(b_*>0\), the total field trace at \(\mu_0\) has angular coefficients bounded by \(C_{b_*,D}(1+|\log k|)\exp(-b_* n_j)\). Indeed, the incident trace and derivative are entire in \(\theta\); strip norms of fixed width are uniformly bounded for \(k\le1\) and all \(d\). The repeated angular-operator Cauchy estimate in the [ellipse continuation proof](phase-ellipses.md) gives decay at any specified exponential rate uniformly, since the angular potential's strip norms are uniformly bounded. The outgoing Neumann-to-Dirichlet map taking the scattered \(\mu\)-derivative to its trace is diagonal in this basis as proved there. Its multiplier on \(\phi_j\) is at most \(C_D(1+|\log k|)\operatorname{poly}(n_j)\): feed in \(\phi_j/h\) as physical Neumann data, solve for the single-layer density using the uniformly bounded inverse \(L_k^{-1}\) in the sup norm, and use the trace bound for \(S_k\) from Experiment 1. Absorb the polynomial by increasing the starting exponential rate. The comparison trace \(1+C+ikX+k^2Y\) obeys the same bounds directly from its trigonometric coefficients and the strip argument.

Interpolate the resulting coefficient bound for \(R\) at the wall with the \(O(k^3(1+|\log k|)^2)\) bound there. For example, use the geometric mean with weights \(9/10\) on the small bound and \(1/10\) on the rapid-decay bound. Taking \(b_*\) arbitrarily large gives every fixed exponential rate times \(O_D(k^{2.7}(1+|\log k|)^2)=o(k^2)\), with constants depending on the rate. The equation for \(R\) has forcing \(-k^2 h^2(C+ikX+k^2Y)\), since \(\Delta_{\rm cyl}Y=-h^2\). This forcing and its fixed derivatives in \(\mu\) have arbitrarily fast angular exponential decay times \(O_D(k^3(1+k|\log k|))\) on the compact strip, by the same strip estimate. For each angular mode the forced ODE is
\[
R_j''=(\lambda_j-(k^2f^2/2)\cosh2\mu)R_j+F_j .
\]
Grönwall for \((R_j,R_j'/n_j)\) over this fixed interval amplifies by at most \(e^{C_D n_j}\), with constants uniform in small \(k\). Recover \(R_j''\) from the equation. Summing the remaining exponential tail with the polynomial angular derivative bounds proves the claimed \(C^2\) error. The continuation here is the cylinder solution whose physical exterior germ is the measured field.

**What worked.** The boundary data and the explicit coefficients have angular decay at any prescribed exponential rate. Combining that decay with the low-frequency accuracy leaves enough control to continue through the complete fixed strip.

**Where it stops.** Mere \(C^\infty\) Cauchy data have no such exponential estimate. An outer trace measured with a small error in sup norm alone cannot be continued by this proof.

## Experiment 4. Follow one curve between the foci

Take \(\theta_*=\alpha+\pi/2\). On the entire coordinate line at \(\theta_*\),
\[
X_\mu=0,\qquad X_\theta=-f e^{\mu_0}\cosh(\mu-\mu_0),\qquad
Y_\mu=B_0(1-e^{-2(\mu-\mu_0)}).
\]
For the last formula, \(L=-fABe^{-\mu}\) on the line. On the wall the identity for \(LL_\mu\) gives \(B_c\cos2\theta_*+B_s\sin2\theta_*=-B_0-f^2 A^2B^2e^{-2\mu_0}\). The two terms depending on \(A^2B^2\) cancel when differentiating \(Y\). On \(-\mu_0\le\mu<\mu_0\), \(-Y_\mu\ge 2 B_0(\mu_0-\mu)\), and \(-X_\theta\ge f e^{\mu_0}\). The wall condition \(R_\mu(\mu_0,\theta)=0\) and the \(C^2\) estimate give \(R_\mu=o(k^2)(\mu_0-\mu)\). Consequently
\[
\det\begin{pmatrix}
 \partial_\mu\Re U&\partial_\theta\Re U\\
 \partial_\mu\Im U&\partial_\theta\Im U
\end{pmatrix}
=k^3Y_\mu X_\theta+o(k^3)(\mu_0-\mu)>0
\]
throughout this half-open interval once \(k\) is small enough, uniformly over \(d\). At every regular point of the coordinate map this forbids a hard wall for the chosen continuation, because its normal would annihilate both independent real gradients.

By Experiment 1, any equal-data rival \(D'\) lies in the true ellipse. The [focal-monodromy lemma](phase-ellipses.md) puts the two foci in the closure of a single connected component of \(D'\). For \(\sin\theta_*\ne0\), the curve
\[
\mu\longmapsto (f\cosh\mu\cos\theta_*,\,f\sinh\mu\sin\theta_*)\qquad(-\infty<\mu<\infty)
\]
is a proper embedded graph over the vertical coordinate. Its horizontal coordinate at height zero lies strictly between the foci, so it separates them. The same rival component contains points on each of the two open sides, even if a focus is on its boundary. Hence it meets the graph. Starting from \(\mu=+\infty\), the first rival contact lies in \([-\mu_0,\mu_0]\) by inclusion. Before contact, analytic continuation along this single path identifies the rival's physical field with the cylinder branch followed along the path. The graph avoids both branch points, even where it crosses the open focal segment; no global choice of branch inside the ellipse is needed. The determinant rules out a first contact in \([-\mu_0,\mu_0)\). Thus the rival touches the true ellipse at \(\mu_0\).

If \(\sin\theta_*=0\), the ray from \(+\infty\) in \(\mu\) runs along the major axis into a focus at \(\mu=0\). This focus belongs to the rival's closure. The determinant rules out all first contacts for \(0<\mu<\mu_0\). If the rival touched only at the focus along this ray, its physical gradient would be bounded up to that point by \(C^2\) boundary regularity, or the ray would already have entered its interior. But \(|\partial_\theta\Im U|\ge k f e^{\mu_0}/2\) there for small \(k\), whereas \(h=f\sinh\mu\to0\); the physical gradient is unbounded. Thus in this case too there is contact with the true wall. The nested-contact argument of Experiment 2 gives \(D'=D\).

**What worked.** The chosen coordinate ray makes the first-order potential stationary in its radial direction, and the second-order radial derivative has an incidence-independent sign. The two foci force one connected rival component across a curve where both real gradients are independent. This excludes arbitrary smaller competitors of a noncircular analytic ellipse.

**Where it stops.** The estimates have a fixed positive margin in the limit \(k\downarrow0\) for each fixed ellipse. They do not bound \(k_0(D)\) numerically, propagate the sign to large frequencies, or construct two foci and a separating continuation curve for a general analytic oval.

## Experiment 5. Independent forward check of the second-order coefficient

The [determinant test](ellipse_small_k_test.py) uses the outgoing point-source solver from [the earlier ellipse test](ellipse_test.py). On the ellipse with semiaxes \(1.5,0.9\) it imposes the physical hard condition at 64 or 88 points. At \(\mu=0.92\mu_0,\theta=\theta_*\), the computation evaluates the two derivatives of the resulting field and divides their real determinant by the analytic leading term \(k^3Y_\mu X_\theta\). The sources lie on \(\mu=0.56\mu_0\); consequently the sample is in a source-free collar connected to the physical exterior. With 88 nodes the results were

| Incidence angle | \(k=0.1\) | \(k=0.04\) | \(k=0.016\) | \(k=0.0064\) |
|---|---:|---:|---:|---:|
| \(0\) | 1.023803 | 1.005630 | 1.001190 | 1.000237 |
| \(0.37\) | 0.991118 | 0.992857 | 0.996087 | 0.998191 |
| \(\pi/2\) | 1.034013 | 1.007753 | 1.001612 | 1.000317 |

**What worked.** All twelve computed determinants have the predicted sign. The ratio approaches one and changes by less than \(4\times10^{-6}\) under refinement from 64 to 88 source points. The maximum halfway-between-nodes Neumann residual divided by \(k\) was below \(2.4\times10^{-11}\) at 88 nodes.

**Where it stops.** This discretization introduces interior point singularities and does not represent the continuation onto the other sheet. Sampling a source-free collar tests the coefficients there. It cannot verify the full-strip determinant or certify the range of \(k\).

# Finite fixed angular receiver banks and calibrated optical receivers

Fix a positive frequency, one incident plane wave in direction \(d\), and three-dimensional sound-soft scattering. Choose any finite bank of bounded linear functionals on angular \(L^2(\mathbb S^2)\), and any finite list of point readings of the complex far field, including the forward observation if desired. There is a strictly increasing local family of bounded, connected, real-analytic obstacles having **exactly the same complex receiver readings and point readings**. Every individual wall and exterior is connected. All sufficiently close distinct members have different complete columns. This includes arbitrary finite smooth prolate or Slepian banks as well as sharp aperture restrictions of their weights. The obstacles may depend on the prescribed bank.

Conversely, for any *specified* candidate there is one candidate-calibrated real scalar, combining a forward reading and a smooth angular receiver, whose equality is equivalent to equality of its entire angular column. These two conclusions have different quantifiers.

## Positive spanning by free plane and Herglotz products

Represent each complex receiver by its Riesz density. Its reciprocal incident field, after absorbing conjugation and the antipodal change of angle into the density \(g\), is
\[
      H_g(x)=\int_{\mathbb S^2} g(e)e^{ik e\cdot x}\,dS(e).
\]
Discard complex-linear dependencies among these densities. For independent \(g_1,\ldots,g_J\in L^2\), the vectors
\[
    \left(e^{ik d\cdot x}H_{g_j}(x)\right)_{j=1}^J
\]
at finitely many sites \(x\) positively span \(\mathbb C^J\) as a real vector space. In fact the sites can all be selected within one sufficiently distant annulus.

Here is a signed asymptotic which proves the claim. For \(u_g=\operatorname{Re}(e^{ikd\cdot x}H_g(x))\) and either positive or negative part, the ordinary (unnormalized) surface measure convention gives
\[
  \lim_{R\to\infty}\frac1R\int_{R<|x|<2R}(u_g(x)_\pm)^2\,dx
       =\frac12\left(\frac{2\pi}{k}\right)^2\|g\|_{L^2(dS)}^2.       \tag{1}
\]
For smooth \(g\), spherical stationary phase, or integration by parts in the polar variable about \(p\), gives uniformly in \(p\)
\[
  r e^{ikd\cdot rp}H_g(rp)=\frac{2\pi}{ik}
    \left(g(p)e^{ikr(d\cdot p+1)}
                   -g(-p)e^{ikr(d\cdot p-1)}\right)+O_g(r^{-1}).
\]
For surface-almost every \(p\), the two real frequencies have irrational ratio: the omitted points are a countable union of deterministic latitude circles and poles. The radial interval mean of any continuous function of the two angles then converges to its torus mean, by trigonometric polynomial approximation and elementary integration of nonconstant exponentials. The torus mean of the squared negative part of \(\operatorname{Re}(a e^{it}+b e^{is})\) is \((|a|^2+|b|^2)/4\). Translation of *both* phases by \(\pi\) exchanges both signs; orthogonality computes the full squared norm. Integrate in \(p\) to obtain (1). This deterministic surface integration places no genericity or probabilistic restriction on the input, receivers or obstacles.

For general \(L^2\) densities, the annular map \(g\mapsto H_g\) has uniformly bounded norm into \(L^2(R^{-1}\,dx)\) for \(R\ge1\). Indeed the indicator of the annulus is bounded by a constant times \(e^{-|x|^2/(4R^2)}\). Gaussian Fourier transformation gives an integral kernel bounded, after the factor \(1/R\), by \(CR^2e^{-k^2 R^2|e-e'|^2}\). Its two surface row integrals are uniformly bounded by direct polar integration. The squared-norm estimate follows from Schur. The positive- and negative-part operations are Lipschitz for the real \(L^2\) norm, so density extends (1). The convergence of the square roots in (1) is uniform for unit coefficient combinations in a fixed finite-dimensional receiver space by the same norm bound and finite compactness. Every real nonzero functional on the displayed product vectors is the real part for one nonzero combined density. It has both signs on the annulus, uniformly over all unit combinations for large \(R\). Separation and compactness give a finite set of sites whose vectors positively span.

## Separating the point channels from the angular bank

First build the connected analytic shield \(D\) given by [Finite far-field samples](finite-far-samples-strict-nesting.md), §2, for the prescribed point angles. At finitely many marks on its wall, its shape derivative vectors \(P=(q_dq_{-\theta_j})_j\) positively span the space of independent complex point entries. Write \(q\) for the total conormal; for an angular receiver its derivative row is \(q_dq_{g}\), where \(q_g\) is the total conormal under incoming \(H_g\). This follows from the same unconjugated Green identity by integration in incidence direction. If the point list is empty the shield can be omitted entirely.

In a fixed separate cluster centered at the origin, put tiny solid balls of common radius \(\rho\) at the finitely many sites obtained from (1). With the shield absent, the normalized total derivatives on these balls converge uniformly on their rescaled walls, as \(\rho\to0\), to the incident values at their centers: \(\rho q_e\to e^{ike\cdot x_i}\) and \(\rho q_g\to H_g(x_i)\). The small-ball single-layer proof of this fact works for any smooth Helmholtz incident field and is given in the preceding note. Thus choose a fixed positive \(\rho\) at which the *angular blocks* of the ball shape derivative products, multiplied by the common positive factor \(\rho^2\), already positively span. The point blocks on the balls need only be finite, and can be arbitrary.

Translate \(D\) by vectors \(T\) of length tending to infinity, leaving those balls fixed. On its translated wall the isolated plane-illuminated fields equal the original translated ones times \(e^{ik e\cdot T}\), so its point product blocks rotate by the invertible diagonal phases \(e^{ik(d-\theta_j)\cdot T}\). Its angular-receiver conormals go to zero uniformly. Indeed \(H_g\) and every fixed finite set of its derivatives tend uniformly to zero at spatial infinity for \(g\in L^2(\mathbb S^2)\): this holds for smooth densities by the stationary phase formula and for all others by approximation in \(L^1\), also after multiplying the densities by the bounded angular derivative multipliers. The fixed isolated shield's exterior Dirichlet solution operator carries this local smooth smallness on its wall to small conormal there.

At large separation the true fields of the two-cluster union have these same limits. In body-fixed coordinates write outgoing combined layers on the two boundaries. Each self block is the fixed invertible exterior Dirichlet combined-field operator. The two off-diagonal kernels and any fixed finite number of their derivatives are \(O(1/|T|)\) on the fixed compact boundaries. The block equations hence invert by a Neumann series for sufficiently large separation, with the difference from the isolated layer solutions tending to zero in any fixed boundary Sobolev norm needed for pointwise conormals. The incident traces are uniformly bounded in those norms. One may use the union of the fixed balls as a single cluster with its own fixed invertible self block.

Take a sequence of translations on which the finitely many diagonal phases converge. The limiting derivative vectors have two classes
\[
                 (P_i,0),\qquad (P'_j,H_j)
\]
where the \(P_i\) positively span the point blocks and the \(H_j\) positively span the angular blocks. Their joint vectors positively span the full space: represent any desired angular vector by a nonnegative combination of the second set, then correct its point block arbitrarily using the first set. Positive spanning of a finite family is stable under sufficiently small perturbations (the convex hull contains a small ball). This gives exact positive spanning for a union of actual obstacles at one finite separation. Multiplying a particular sensor vector by the positive factor \(\rho^2\) does not affect this conclusion.

Connect these compact material components by thin solid tubes along an embedded tree avoiding a patch about each chosen wall mark. Vanishing tube radii give the original exterior limit by the zero \(H^1\) capacity of smooth arcs in three dimensions. On the fixed wall patches boundary regularity preserves the strict interior convex-hull property. Choose positive tube radii and a nearby real-analytic approximating wall as in the preceding note. If there were no point channels, connect only the selected balls. The connected solid, wall and exterior keep this positive-spanning condition. Choose positive analytic velocity peaks near those marks, add the constant velocity one, and cancel its finite observations by a nonnegative combination of the peaks. This gives an everywhere strictly positive normal speed in the simultaneous derivative kernel. The full-rank minor and finite-dimensional implicit function theorem give the strictly increasing one-parameter family with all complex observations fixed exactly. The full columns of close members differ, since the thin smooth domain between nested walls has first Dirichlet eigenvalue greater than \(k^2\).

## Candidate-calibrated readout and the exact remaining norm

Use the convention \(\operatorname{Im} F(d)=(k/(4\pi))\|F\|^2_{L^2(dS)}\) and \(\langle F,G\rangle=\int F\overline G\,dS\). For any reference physical column \(F_*\), the optical theorem gives the exact identity for all physical single-plane columns at this frequency and incidence
\[
 \|F-F_*\|^2=\frac{4\pi}{k}\operatorname{Im}[F(d)-F_*(d)]
                         -2\operatorname{Re}\langle F-F_*,F_*\rangle.       \tag{2}
\]
Thus a **single real linear functional**, using the forward scalar and the candidate column itself as receiver, exposes the complete-column fiber at that candidate. The receiver is smooth because physical far fields are real analytic. Once a candidate model is specified, its forward solve suffices to specify the receiver. The squared full-column error is exactly its scalar discrepancy, including when the discrepancy is positive. This tests full-column agreement; identifying the solid from that full column is an additional inverse problem.

More generally let \(G\) be the span of any fixed finite angular bank in the measurement Hilbert space, \(P_G\) its orthogonal projection. If \(F\) and \(F_*\) agree on all bank readings and on the imaginary part of the forward amplitude, then
\[
  P_GF=P_GF_*,\qquad
  \|(1-P_G)F\|=\|(1-P_G)F_*\|,\qquad
  \|F-F_*\|\le 2\|(1-P_G)F_*\| .
\]
The last bound is the exact diameter allowed by just these Hilbert-space constraints. There is no assertion that its extremizers are all physical. In particular, complete agreement follows if the candidate lies in the span of the fixed prolate receivers. An omitted-tail estimate for a candidate gives a uniform upper bound on full-column error for every rival passing the same tests.

**What worked.** The native incident plane remains fixed. A translated shield retains all its plane-channel sensitivity but is weakly illuminated by any fixed angular \(L^2\) receiver. Fixed small spheres at signed Herglotz sample sites recover independent angular sensitivities. These two physical limits preserve a strict positive convex-hull margin, which supports an exact finite-parameter construction.

**What limits this.** The coincidence theorem constructs a generator after the fixed bank is supplied. A bank tailored to a specified candidate can already expose its complete-column fiber by (2). The proof with arbitrary forward and angular channels uses nonconvex connected obstacles, and gives no convex-pair assertion for those combined measurements.

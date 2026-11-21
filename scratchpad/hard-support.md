# A single hard pattern bounds size, but size does not bound Neumann multiplicity

These are two different tests of the Dirichlet finite-prefix strategy.
The first step (one pattern confines all competitors) survives for
Neumann. The second (small discrepancy precludes a multiple eigenvalue)
fails even for strictly nested, strictly convex, real-analytic candidates.

## 1. Tilt the supporting plane

Fix a physical Neumann far field \(A\) for direction \(d\). Suppose its
outgoing field germ from infinity extends to \(|x|>R\) with
\(|\nabla s(x)|\le k\delta\), \(0\le\delta<1\). Such an \(R\) always
exists: take a ball beyond one realization and use the differentiated
uniform far-field expansion (or the exterior Green representation).

Let \(D'\) be **any** admissible hard realization. For a unit vector \(e\)
with \(|d\cdot e|>\delta\), its support value
\(h(e)=\max_{\overline{D'}}x\cdot e\) must be \(\le R\). Otherwise the
halfspace \(x\cdot e>h(e)>R\) is in the exterior of \(D'\), the two
scattered fields agree there by Rellich and continuation, and they agree
in exterior gradient trace at a maximizing point. Its normal is \(e\).
The incident normal derivative has modulus \(k|d\cdot e|>k\delta\);
the scattered derivative cannot cancel it. This does not require \(D'\)
to be convex. The empty realization case needs no bound.

Using only \(e=d,-d\) would give just a slab. Instead, the tested normals
are dense in the two closed caps \(|e\cdot d|\ge\delta\); support bounds
pass to their limits. Every direction \(\omega\) is within angle
\(\arcsin\delta\) of one of these caps (the equator is worst). At
\(x=|x|\omega\in\overline{D'}\), choose such an \(e\). Then
\[
       |x|\sqrt{1-\delta^2}\le x\cdot e\le R.
\]
Thus **every competitor lies in the same ball of radius
\(R/\sqrt{1-\delta^2}\)**. No multiple incidences and no Neumann
domain-monotonicity assumption enter this proof.

## 2. A data-only test in 3D

Use the notation of [the soft enclosure certificate](first-pattern.md):
\(b_\ell=\sqrt{(2\ell+1)/(4\pi)}\,\|A_{\ell,\cdot}\|_2\) and
\(h_\ell=h_\ell^{(1)}\). A sufficient choice of \(\delta\) is
\[
 \delta_A(R)=k\sum_{\ell\ge0} b_\ell
  \left[|h_{\ell+1}(kR)|+
    \frac{\ell+\sqrt{\ell(\ell+1)}}{kR}|h_\ell(kR)|\right].
\]
In the outgoing harmonic expansion, bound the radial derivative using
\(h'_\ell(z)=\ell h_\ell(z)/z-h_{\ell+1}(z)\). For the angular derivative
use \(\sum_m|\nabla_S Y_{\ell m}|^2=\ell(\ell+1)(2\ell+1)/(4\pi)\),
by rotational invariance and integration on the sphere. Cauchy-Schwarz
and monotonicity of \(z|h_\ell(z)|\) give
\(|\nabla s(r\omega)|/k\le (R/r)\delta_A(R)\) for \(r>R\).
If the sum is finite, the outgoing series itself provides the extension:
it and its first derivatives converge uniformly on compact annuli there
(the degree-zero value term is harmless); the distributional Helmholtz
equation passes to the limit. For physical \(A\) the sum is finite at a
sufficiently large \(R_0\): the trace on a sphere beyond the obstacle is
smooth, and \(|h_{\ell+1}(z)|/|h_\ell(z)|\le 1+(2\ell+1)/z\) below
costs only one power of \(\ell\). Enlarging \(R\) then makes
\(\delta_A(R)\le R_0\delta_A(R_0)/R<1\).

**Tail check for the numerical hard sphere.** Set \(k=1\), generating
radius \(a\le R\). Then \(b_\ell=(2\ell+1)|j'_\ell(a)/h'_\ell(a)|\).
The positive sum for \(z^2|h_\ell(z)|^2\) in `first-pattern.md` gives
\(\Re(h'_\ell/h_\ell)\le-1/z\) and \(|h_{\ell-1}|\le|h_\ell|\).
The three-term recurrence gives the ratio bound just used (for order zero
use the explicit \(h_1/h_0\)). With the Poisson bound for \(j_\ell\) and
its derivative recurrence, the \(\ell\)-th summand is at most
\[
 \frac{a^2}{R}\frac{a^\ell}{(2\ell-1)!!}
  \left(\frac{\ell}{a}+\frac{a}{2\ell+3}\right)
  \left(1+\frac{4\ell+2}{R}\right)
 \le C(\ell+1)^2\frac{a^\ell}{(2\ell-1)!!},
 \quad C=\frac{a^2}{R}(a^{-1}+a)(1+4/R).
\]
Beyond degree \(L\) the majorant has successive ratios at most
\(((L+3)/(L+2))^2 a/(2L+3)\). `hard_support.py` sums the low degrees and
bounds the rest geometrically; sampling a finite set of normal directions
alone would not be a certificate.

## 3. A spectral counterexample to the next proof step

Fix \(k>0\). In 2D start with an outer unit disk and a strictly nested
inner obstacle of polar radius
\[
  r_i(\theta)=1-g(\theta),\qquad
  g(\theta)=\epsilon+\alpha(1-\cos 3\theta),\quad \alpha=1/20.
\]
For \(0<\epsilon<1/20\) both boundaries are analytic and strictly convex:
\(r_i>9\alpha\ge r_i''\), so the polar curvature numerator
\(r_i^2+2(r_i')^2-r_i r_i''\) is positive. In the annular discrepancy
there are three chambers joined by narrow necks. Put
\(\zeta=e^{2\pi i/3}\) and minimize the Neumann Rayleigh quotient in the
character space \(v(r,\theta+2\pi/3)=\zeta v(r,\theta)\). Its bottom
\(\lambda_\epsilon>0\) is attained: the annulus is smooth and connected,
the constants are excluded, and the Neumann form commutes with rotation.
It is an eigenvalue of the *full* Neumann Laplacian. Conjugation supplies
the distinct character \(\bar\zeta\) at the same eigenvalue, hence real
multiplicity at least two.

For an angular-only test \(v\), radial integration gives
\[
 Q(v)=
 \frac{\int |v'|^2[-\log(1-g)]\,d\theta}
      {\int |v|^2g(1-g/2)\,d\theta}.
\]
Take \(v=1,\zeta,\zeta^2\) in successive chambers and interpolate linearly
between those constants across each neck of angular half-width
\(\sqrt\epsilon\). This is an admissible \(H^1\) test; it need not satisfy
a pointwise Neumann condition. On a transition, \(g=O(\epsilon)\),
\(|v'|^2=3/(4\epsilon)\), and its length is \(2\sqrt\epsilon\).
The numerator is \(O(\sqrt\epsilon)\); the denominator is bounded below
on fixed middle arcs of the chambers. Thus
\(\lambda_\epsilon\le Q(v)\le C_\alpha\sqrt\epsilon\).

**Scale both obstacles** by \(s_\epsilon=\sqrt{\lambda_\epsilon}/k\).
The new discrepancy has *exactly* \(k^2\) as an eigenvalue of multiplicity
at least two, even though its outer radius \(s_\epsilon\) tends to zero.
One must scale by the eigenvalue, not by the computed trial quotient;
the latter only bounds the required radius. This is a genuine discrepancy
geometry from the class in the PDF, **not** an example of identical
plane-wave scattering.

The same obstruction is available in any \(N\ge2\). Take three unit
vectors \(v_i\) spaced by \(120^\circ\) in a coordinate plane. On the
unit sphere use the gap
\(g(\omega)=\epsilon+\alpha\prod_{i=1}^3(\omega\cdot v_i-0.8)^2\);
choose \(\alpha>0\) small enough that the inner radial graph is a small
\(C^2\) perturbation of the sphere and strictly convex. Take disjoint cap
cutoffs at the three latitudes \(\omega\cdot v_i=0.8\), equal to one on
the cap side and zero outside, with transitions of width \(2\sqrt\epsilon\)
in the scalar latitude. Combine them with weights \(1,\zeta,\zeta^2\),
in the ordering giving character \(\zeta\). On each transition the gap
is \(O(\epsilon)\), the squared tangential gradient is \(O(1/\epsilon)\),
and the spherical area is \(O(\sqrt\epsilon)\) since the latitude is
regular. Radial weights stay comparable to one. Each cap core has positive
mass uniformly in \(\epsilon\). The same variational and scaling proof
applies, with analytic, strictly convex obstacles in every dimension.

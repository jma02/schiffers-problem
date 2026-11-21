# What a thin Neumann discrepancy can carry in two dimensions

Fix \(k>0\) and two distinct planar directions \(d_0,d_1\). No smallness,
convexity, analyticity or connectedness of the obstacles is assumed.
**Necessary condition for non-isolation:** if a realization is the limit
of distinct nearby realizations of its same two full Neumann patterns,
the normalized gap volumes must concentrate at finitely many common
boundary points where the measured fields and their gradients vanish.
If there are no such points, the realization is isolated. This is a local
obstruction, not unconditional countability or global uniqueness. It uses
the topology of curves and does not directly apply in 3D.

**Follow-up:** the [fixed-field crossing and parallel-line argument](three-hard-waves.md)
does obtain countability for two Neumann patterns in the plane. It does
not need to preclude inward concentration in the strip calculation below.

## A thin strip has room for at most two independent real traces

Suppose distinct realizations \(D_n\) converge to a realization \(D\) in
a common boundary chart as \(C^2\) embedded parametrized curves, with
interior on the same side. Write each component of \(\partial D\) in
arclength \(s\), position \(x(s)\), exterior normal \(\nu(s)\).
For large \(n\) the boundaries of \(D_n\) are normal graphs at heights
\(h_n(s)\to0\) in \(C^1\); all obstacles agree as sets away from these
collars. In fact \(C^2\) convergence of the embeddings suffices; no more
than \(C^1\) regularity of the *normal graph coordinates* is used. Let
\(U_j\) be the two reference total fields, and include their real and
imaginary parts separately in what follows.

The unbounded exterior of the union is the whole exterior of its upper
graph: in each collar take the upper of \(0,h_n\), a Lipschitz graph
ambiently isotopic to the reference via a change of normal coordinate.
In particular no sealed pocket is being treated as observable. On the
strip between the graphs use the field \(v_n\) of the *locally inner*
obstacle. Both graphs have zero Neumann data for it. On \(h_n>0\) this
is the reference field, on \(h_n<0\) the field of \(D_n\). Comparing the
exterior fields on and above the upper graph justifies the condition
on that graph.

For clarity, the uniform estimates used below are only along this one
sequence, near this fixed \(D\). Scattering fields and their gradients
converge uniformly up to the original boundary after pullback. One
justification: use a \(C^2\)-convergent family of parametrizing embeddings
to extend their boundary displacements to \(C^2\)-small ambient
diffeomorphisms, using a collar transverse to the boundary made with a
*smooth transverse vector field* (not necessarily its unit normal).
On a fixed enclosing disk with its exact outgoing boundary operator,
the pulled-back coefficients converge in \(W^{1,\infty}\). Invertibility
of the reference variational problem gives \(H^1\)-convergence. Local
boundary \(W^{2,p}\) estimates on the uniformly \(C^{1,1}\) charts, first
at \(p=2\) and then at finite \(p>2\) by embedding in 2D, give uniform
\(C^{1,\alpha}\) bounds on smaller charts; compactness identifies the
only possible \(C^1\) limit. Thus on the shrinking strips \(v_n,\partial_s v_n\)
approach \(U_j(s),U'_j(s)\), respectively, uniformly, on *either* sign
of \(h_n\). Constants need not be uniform over the class of all domains.

Put \(J(s,t)=1+t\kappa(s)\), with the sign convention giving this
arclength factor for \(x(s)+t\nu(s)\). For each real field write the
integrated tangential flux and mass as
\[
 p_n(s)=\int_{\min(0,h_n)}^{\max(0,h_n)} J^{-1}\partial_s v_n\,dt,\qquad
 m_n(s)=\int_{\min(0,h_n)}^{\max(0,h_n)} J v_n\,dt .
\]
Set both to zero at every zero of \(h_n\). Testing Helmholtz on each
sign interval with a function of \(s\) only, or integrating the divergence
equation and using zero normal flux at each graph, gives exactly
\[
                          p_n'=-k^2m_n . \tag{1}
\]
This is also a distributional identity on the whole circle: the flux
goes continuously to zero at every endpoint, and its derivative on
each sign interval is bounded by \(C|h_n|\). Summing over countably
many intervals contributes no endpoint atoms.

Use the normalization \(H_n=\int_{\partial D}|h_n|\,ds>0\), not the
maximum height. The normalized \(|h_n|ds/H_n\) have a subsequence tending
weakly to a probability measure \(\mu\) on the boundary circles. From
(1) and the uniform bounds, \(p_n/H_n\) have bounded \(BV\) norm (both
\(L^1\) norm and variation). On each circle they are precompact in
\(L^1\). Taking limits, for **all** the real fields \(U\) one obtains
\[
       U'\,\mu=p_U\,ds,\qquad
       p_U'=-k^2 U\,\mu,\qquad p_U\in BV . \tag{2}
\]
For instance, the error replacing \(p_n\) by \(|h_n|U'\) is
\(o(1)|h_n|\) uniformly. We have not assumed a positive limiting gap
width, a bounded logarithmic derivative, or even an absolutely
continuous limiting measure.

## Why atoms cannot produce the missing dimension

We need the planar boundary fact that, for any nontrivial **real**
Neumann Helmholtz solution, its trace \(U\) and arclength derivative \(U'\)
have only finitely many simultaneous zeros on these compact \(C^2\)
boundary circles. Here are details to handle the nonanalytic boundary:

* Near a boundary point flatten conformally to a half disk. One may close
  off a small patch by a smooth arc away from the point and use the
  [Kellogg-Warschawski theorem](https://encyclopediaofmath.org/wiki/Kellogg_theorem):
  the chart and its inverse are \(C^{1,\alpha}\) up to the boundary, with
  nonvanishing derivative. A conformal change from a disk to a half-plane
  chart makes the local boundary straight. The pulled-back equation is
  \(\Delta v+Vv=0\) with bounded \(V=k^2|\Phi'|^2\). Even reflection of
  \(v,V\) across the line is a weak solution on a full disk, by the
  homogeneous Neumann condition.
* On a smaller disk take a positive solution \(b\) of the same reflected
  equation, even across the line. For example solve with boundary value
  one: the inverse Dirichlet Laplacian has \(L^\infty\)-to-\(L^\infty\)
  norm \(O(r^2)\) on a disk of radius \(r\); for small \(r\) the fixed
  point is within \(1/2\) of one, and is even by uniqueness. Interior
  \(W^{2,p}\) regularity gives \(b,v\in C^{1,\alpha}\) locally.
* \(w=v/b\) solves \(\Delta w=-2\nabla\log b\cdot\nabla w\).
  For \(g=w_x-iw_y\), \(|\partial_{\bar z}g|\le C|g|\).
  Put \(\beta=(\partial_{\bar z}g)/g\) where \(g\ne0\), zero elsewhere;
  \(\beta\) is bounded. Locally a Cauchy transform of a cut-off \(\beta\)
  gives continuous \(\sigma\in W^{1,p}\), \(p>2\), with
  \(\partial_{\bar z}\sigma=\beta\). Then \(e^{-\sigma}g\) is holomorphic
  by the weak product rule and Weyl's lemma. Either \(g\) vanishes
  identically locally or its zeros are isolated. In the former case
  \(v/b\) is constant, so \(v\) cannot have a zero there unless the
  original solution was zero. In the latter case every boundary zero
  with \(U'=0\) gives \(g=0\) (use also Neumann). Such common zeros
  cannot accumulate locally. Compactness proves the fact.

Choose a circle \(\Gamma\) of positive \(\mu\)-mass. If the support there
were contained in the simultaneous stationary set
\(Z=\{s:U'_j(s)=0\text{ for all real fields}\}\), then (2) gives all
\(p_U=0\), hence also \(U\mu=0\). Thus the support consists of common
zero-Cauchy-jet points and is finite by the boundary fact. Pick one
atom with mass \(m>0\), at \(s_0\). Take a small fixed interval \(I\)
about it, with no other support points, leaving a little room on both
sides. Choose one nontrivial real field \(U\). Equation (1) and uniform
convergence of the fields imply for \(s,s'\in I\)
\[
 \frac{|p_n(s)-p_n(s')|}{H_n}\le
 k^2\int_I |m_n|\,ds/H_n\ \longrightarrow\ 0
 \quad\text{as an upper bound},
\]
since \(|m_n|\le |h_n|(|U|+o(1))\) up to the uniformly \(1+o(1)\)
metric factor, and \(U(s_0)=0\). Also \(p_n/H_n\to0\) in \(L^1(\Gamma)\).
Together these give \(p_n/H_n=o(1)\) uniformly on \(I\).

This alone does **not** contradict concentration of \(|h_n|\) at \(s_0\).
To exclude it, choose fixed small side intervals on either side inside
\(I\), on each of which \(U'\ne0\) throughout. Such intervals exist on
both sides arbitrarily close: if \(U'\) vanished on a whole one-sided
neighborhood, \(U\) would be constant there, equal to \(U(s_0)=0\),
contradicting boundary Cauchy uniqueness. On the side intervals the
flux estimate and \(p_n=|h_n|(U'+o(1))\) imply
\(\sup |h_n|/H_n\to0\). In particular the lateral cross sections in
those side intervals carry \(o(H_n)\) volume. **This is still not enough:**
the energy of the original field at a zero-Cauchy-jet point can itself
be \(o(H_n)\). A relative estimate (compared to field mass or energy,
not just gap volume) would be needed here.

## The valid conclusion and the gap

If some \(U'_j\ne0\) at a support point, on a smaller arc \(I\) equation
(2) writes \(\mu=\rho\,ds\), \(\rho=p_{U_j}/U'_j\). There \(p_{U_j}\)
is absolutely continuous by (2), and \(\rho\) is continuous. On some
subarc \(\rho>0\). Every restricted trace then satisfies
\(U'=p_U/\rho,\ p_U'=-k^2\rho U\) on this subarc. A common scalar
second-order ODE supplies at most two real independent traces by uniqueness
of the first-order system with continuous coefficients. Boundary Cauchy
uniqueness extends any real relation to the exterior. But the two
distinct incidences supply at least three independent real fields even
if they are antipodes, as discussed below. Thus this regular-support
alternative is impossible.

For antipodal incidences, any dependence
\(\Re(c_+u_++c_-u_-)=0\) forces \(c_-=-\bar c_+\), by averaging at
infinity as in `finite-waves.md`. The scattered combination is then
purely imaginary and outgoing, hence zero. If \(c_+\ne0\), a single
nonconstant real standing wave in the \(d\) direction would satisfy
Neumann on the entire obstacle. At points of the boundary with
\(\nu\cdot d\ne0\), this requires \(\nabla\sin(kx\cdot d+\alpha)=0\),
so \(x\cdot d\) belongs to a discrete set and the boundary is locally
flat perpendicular to \(d\). The set of points with \(\nu\cdot d\ne0\)
is therefore both open and closed in each boundary component (there
the normals are \(\pm d\)). A component reaching the maximum of \(x\cdot d\)
cannot be a bounded closed hypersurface contained in such a plane.
Hence there is no such dependence. For nonantipodal directions independence
of all four real fields follows already from the incident frequencies.

**Worked:** for any confluent sequence of distinct two-pattern realizations,
the normalized gap measure must concentrate on the finite set where *all*
of their real traces and tangential derivatives vanish. In particular, if
for a given \(D\) this common set is empty, that \(D\) is isolated in its
two-pattern fiber. **What failed:** (2) by itself permits an atom at a
common zero-Cauchy-jet point. The calculations above do not rule one out.
In particular they do not prove unconditional countability of the
two-pattern Neumann fiber or generic three-wave uniqueness. The
concentration obstruction, not the proposed theorem, is the result.

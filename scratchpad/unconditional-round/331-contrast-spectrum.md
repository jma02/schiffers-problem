# Attractive and repulsive material between two matching walls

Fix the wavenumber and one incident traveling plane in dimension \(n\ge2\).
Use the probability-measure angular normalization \(p=(S-I)\delta_d\) and
\(c_k=|S^{n-1}|k^{n-2}/[2(2\pi)^{n-1}]\). Let \(K\subsetneq W\) be compact
regular closed hard obstacles with connected exteriors and one-sided Lipschitz
walls. Keep \(K\) hard and put the constant potential \(z\) on
\(V=W^\circ\setminus K\), using the operator \(-\Delta+z1_V-k^2\).
Write \(p_z\) for the resulting column, \(p_0\) for the original column of
\(K\), and \(p_H\) for the hard column of \(W\). These are forward problems
for the proposed geometry, all at the original frequency and incidence.
The boundaries may touch.

Set \(D(s)=\|p_s-p_0\|_2^2\). At a hard match \(p_H=p_0\) the two signs of the
material contrast satisfy
\[
 0<\int_0^\infty D(-s)\,\frac{ds}{s}
  =\int_0^\infty D(s)\,\frac{ds}{s}<\infty .                    \tag{1}
\]
The response at large strengths has quite different laws on the two sides.
If \(q=\partial_\nu U_W\) is the exterior normal derivative in the normal
pointing out of the solid, then
\[
 \int_0^T D(-s)\,ds
     \sim 4c_k\sqrt T\int_{\partial W\setminus K}|q|^2\,dS,
 \qquad
 \int_0^T D(s)\,ds=O(\log(2+T)).                               \tag{2}
\]
The coefficient is strictly positive. Thus \(D(-s)>D(s)\) at arbitrarily
large positive strengths and \(D(s)>D(-s)\) somewhere. Showing either
ordering for every strength excludes a proposed match. These conditions
apply at every size. In particular the filled union of two crossing
one-sided \(C^{1,\mathrm{Dini}}\) candidates has the required Lipschitz frontier. For a crossing pair apply them once with each candidate as
the hard inner obstacle. The two integrals of \(|q|^2\) then run over
disjoint exposed portions of the same outer wall, since the frontier of
the filled union belongs to the union of the two original solids.
[Matching joins and Lipschitz frontiers](../../finite-list/finite_list.tex#L3958)

## The hard endpoint and the analytic scalar overlap

Let the reference pattern \(p_R\) be any fixed lossless pattern for the same
plane. Put
\[
 h_R(z)=\frac{i}{c_k}
 \big[(p_z-p_R)(d)+\langle p_R,p_z-p_R\rangle\big],\qquad
 D_R(s)=\|p_s-p_R\|_2^2 .
\]
The inner product is conjugate-linear in its first slot. \(h_R\) is analytic
in the lower half-plane. Green's flux identity, first for smooth angular
inputs and then by approximation of the incident point mass, gives
\[
 -\Im h_R(z)=\frac{\|p_z-p_R\|_2^2}{2c_k}
                     + |\Im z|\int_V |U_z|^2,\qquad \Im z\le0.  \tag{3}
\]
Indeed for a smooth input \(g\), expand
\(2\Re\langle S_Rg,(S_z-S_R)g\rangle=
 \|S_zg\|^2-\|g\|^2-\|(S_z-S_R)g\|^2\).
The incoming and outgoing flux difference in these units is
\(2c_k\Im z\int_V |U_z|^2\). In the plane limit only smooth kernels
and total fields on bounded sets remain in the expanded identity.
Analytic Fredholm theory applies at finite contrast to the compact
compressed outgoing volume resolvent. Real strengths have unique outgoing
solutions by flux, Rellich and unique continuation in the connected exterior.
Consequently \(h_R\) extends holomorphically across every finite real
strength. [Volume resolvent and flux normalization](327-nested-barrier.md)

For \(z=Y\) and \(z=-iY\), \(Y\to+\infty\), the columns tend to \(p_H\),
including uniformly in angle. On a fixed enclosing ball use the exact
outgoing boundary form \(a_0\). For bounded incident loads, an unbounded
sequence of local \(H^1\) norms could be normalized to unit norm with
vanishing loads. The real identity for \(z=Y\), or the imaginary identity
for \(z=-iY\), bounds \(Y\|U_z\|_{L^2(V)}^2\) after normalization.
The weak limit vanishes in \(W\), using the zero extension through \(K\).
Testing against functions with zero trace on \(W\) gives the homogeneous
hard exterior problem. Its unique solution is zero. Compactness in
\(L^2\) and the real Gårding inequality contradict the normalization.
For the original loads this argument identifies the limit with the
zero-extended hard total. Interior estimates on a free reporting collar
imply convergence of far fields. The same argument gives a uniform
local \(H^1\) solution bound for an inhomogeneous bounded-volume residual
in \(L^2\) along these two rays, with zero incidence and the outgoing
condition.

The lower-half-plane Herglotz representation now has spectral density
\(D_R(s)/(2\pi c_k)\) on the full real axis by (3) and Stieltjes inversion.
There is no singular part on any bounded interval, by analytic continuation
across that interval. Boundedness at \(-iY\) removes the linear term.
In particular
\[
 2\pi c_k[-\Im h_R(-iY)]
      =\int_{\mathbb R}\frac{Y}{s^2+Y^2}\,D_R(s)\,ds.             \tag{4}
\]
With \(R=H\) its left side tends to zero. Positivity on \([-Y,0]\) gives
\(Y^{-1}\int_0^Y D_H(-s)\,ds\to0\). Expanding the square and using
Cauchy–Schwarz therefore gives an identity even for *distinguishable*
endpoints with Lipschitz walls, namely
\[
 \lim_{T\to\infty}\frac1T\int_0^T\|p_{-s}-p_0\|^2\,ds
                      =\|p_H-p_0\|^2.                             \tag{5}
\]
For \(R=0\), \(h_0(0)=0\), \(D(s)=O(s^2)\) near zero. Taking real parts
of the subtracted representation gives
\[
 2\pi c_k\Re h_0(-iY)=\int_0^\infty
 \frac{Y^2}{s^2+Y^2}\,[D(-s)-D(s)]\,\frac{ds}{s}.               \tag{6}
\]
Convergence below follows by monotone convergence on each nonnegative term.
The scalar representation is the standard passive-system sum-rule argument,
here with contrast as the variable. [Herglotz representation and inversion](https://bpb-us-w2.wpmucdn.com/sites.udel.edu/dist/f/12544/files/2023/11/OU_Pub_7.pdf#page=5)
· [Bernland, Luger and Gustafsson](https://doi.org/10.1088/1751-8113/44/14/145205)

## What the wave sees at a wall shared only in part

Write \(\Gamma=\partial W\). For a boundary source \(b\,dS\), let \(v_z\)
be its outgoing field with \(K\) hard, and let \(T_z b=\gamma_\Gamma v_z\).
Thus the variational load is \(\int_\Gamma b\bar v\). The jump in normal
derivative is the interior derivative minus the exterior derivative.
The total \(U_z\) minus the zero-extended \(U_W\) is precisely \(v_z\)
with \(b=q\), by Green's formula in the hard exterior. A smooth cutoff of
each hard receiver total on the bounded Lipschitz region between \(W\)
and a reporting sphere has zero Dirichlet trace and \(L^2\) Laplacian.
The Rellich–Nečas boundary estimate gives \(L^2(\Gamma)\) norms of the
receiver conormals bounded uniformly in angle. Green representation
therefore extends the map \(P:b\mapsto\) normalized outgoing far field
of exterior Dirichlet data \(b\) continuously from \(L^2(\Gamma)\) to
\(C(S^{n-1})\). Continuity in the receiver direction follows from the same
estimate applied to differences of receiver totals.
[Rellich–Nečas estimate, Theorem B.1](https://link.springer.com/article/10.1007/s00211-024-01424-9#appendices)

For \(z=Y,-iY\) put
\[
 X^2=\|v_z\|_{H^1(B)}^2+Y\|v_z\|_{L^2(W^\circ)}^2,
\]
using the extension by zero into \(K\). The Gårding inequality gives
\(X^2\lesssim |\langle b,T_zb\rangle|+\|v_z\|_{L^2(B)}^2\), using also
the negative imaginary part of the equation on the imaginary ray. The
last term is \(o(X^2)\) uniformly over the boundary sources as \(Y\to\infty\).
Indeed, normalize \(X=1\). Every weak limit vanishes in \(W\), satisfies
the homogeneous outgoing exterior equation when tested with zero hard
trace, and hence is zero, independently of the normalized boundary load.
The compact volume embedding proves the assertion. On the Lipschitz solid,
the multiplicative trace estimate gives
\(\|T_z b\|_2\lesssim \|v_z\|_{L^2(W^\circ)}^{1/2}
\|v_z\|_{H^1(W^\circ)}^{1/2}\lesssim Y^{-1/4}X\). Consequently
\[
 X\lesssim Y^{-1/4}\|b\|_2,\qquad
 \|T_z b\|_2\lesssim Y^{-1/2}\|b\|_2 .                          \tag{7}
\]
In particular \(D_H(s)=O(s^{-1})\) for real positive strengths. At a match,
(6), \(h_0(-iY)\to0\), and this integrable upper bound give (1).
Strict positivity follows from
\(h'_0(0)=\int_V|U_0|^2>0\), by the first volume variation. The set \(V\)
contains an open ball and \(U_0\) continues to the prescribed plane at infinity.

Let \(q_f=q1_{\Gamma\setminus K}\). A boundary source on \(\Gamma\cap K\) pairs to zero with every admissible
test. Indeed localized tests can be approximated in \(H^1\) by smooth tests
supported off \(K\), so their traces vanish surface-almost-everywhere there. Thus \(T_zq=T_zq_f\).
Under a hard match, throughout \(E_W\) the analytic \(K\)-field equals \(U_W\).
It vanishes on \(\Gamma\setminus K\) by zero trace and continuity in a
\(K\)-free neighborhood. Wherever its gradient there is nonzero, a real
quadrature has nonzero gradient and its zero set is a smooth analytic
hypersurface. The local Lipschitz wall is an open patch of that surface,
by invariance of domain. Where its gradient is zero, \(q_f=0\) almost
everywhere. Hence \(q_f\) can be approximated in \(L^2(\Gamma)\) by
smooth densities compactly supported on these free smooth patches.
Moreover \(q_f\ne0\). The connected exterior of \(K\) supplies a path
from a point of \(W^\circ\setminus K\) to infinity, so some relatively
open piece of \(\Gamma\) lies away from \(K\). Vanishing conormal on that
whole piece, together with its zero trace, would extend the exterior hard
field by zero through the piece as a Helmholtz solution, contradicting
unique continuation.

Put \(\tau=\sqrt{z-k^2}\) with positive real part. On either ray,
\(\Re\tau\gtrsim|\tau|\asymp\sqrt Y\). For a smooth density \(b\) compactly
supported on one free patch, use the following trial field. Outside \(W\)
take \(\tau^{-1}Z_b\), where \(Z_b\) has exterior Dirichlet trace \(b\) and
is outgoing. In inward normal coordinates \((y,r)\) on the patch take
\[
           \tau^{-1}\chi(r)e^{-\tau r}J(y,r)^{-1/2}b(y).
\]
Here \(J\) is the volume Jacobian relative to surface measure at \(r=0\),
with \(J(y,0)=1\). The cutoff equals one at zero and has support in a
\(K\)-free collar. Extend by zero elsewhere inside \(W\).
The trial field has continuous trace. The terms with one radial
derivative on the amplitude cancel since
\(2\partial_r(J^{-1/2})+(\partial_r\log J)J^{-1/2}=0\).
Its volume residual in \(L^2\) is \(O_b(|\tau|^{-3/2})\).
Its normal jump is \(b+O_b(|\tau|^{-1})\) in \(L^2(\Gamma)\), and
this uses the Rellich–Nečas estimate for \(Z_b\) on the rest of the wall.
By the uniform volume solution bound and (7) the trace error is
\(O_b(|\tau|^{-3/2})+O_b(|\tau|^{-2})\).
Uniform boundedness in (7) and approximation of \(q_f\) therefore give
\[
          \tau T_zq\longrightarrow q_f\quad\text{in }L^2(\Gamma),
 \qquad \tau(p_z-p_H)\longrightarrow Pq_f\quad\text{in }C(S^{n-1}).
                                                                    \tag{8}
\]
This argument also gives (8) without assuming a match whenever \(q_f\) is
approximable on such patches, in particular for a smooth, strictly buried pair.

For exterior Dirichlet trace \(b\), Green's identity with the conjugate hard
total gives
\[
 (Pb)(d)+\langle p_H,Pb\rangle=i c_k\int_\Gamma\bar q b\,dS.
\]
The inner normal of the exterior is \(-\nu\). The outer Wronskian
pairs the outgoing amplitude with the hard outgoing component \(S_H\delta_d\);
smooth incidence approximation gives the displayed evaluation and integral.
The identity extends from smooth traces by the two \(L^2\) bounds above.
In particular, with \(M=\|q_f\|^2>0\),
\[
 h_H(z)=-M/\tau+o(|\tau|^{-1}),\qquad
 D_H(s)=\|Pq_f\|^2/s+o(s^{-1})\quad(s\to+\infty).              \tag{9}
\]
The overlap identity implies \(Pq_f\ne0\). Thus the positive-strength
integral in (2) in fact has leading term \(\|Pq_f\|^2\log T\).

## A test on the volume resolvent of the inner candidate

The sign of the overlap itself gives a test that uses only the proposed
inner geometry and its one native field on \(V\). Let \(G\) be its outgoing
resolvent at \(k\), compressed to \(L^2(V)\), and let \(A=(G+G^*)/2\).
Set \(u=\Re U_K|_V,\ v=\Im U_K|_V\). A match requires **at least two
negative directions** for the Hermitian form of \(A\) on the particular
closed subspace
\[
 {\cal M}=\overline{\operatorname{span}}\{G^j u,G^jv:j=0,1,\ldots\}.
\]
Thus an upper bound of one for the negative index on this subspace excludes
the pair, even when the full shell has a repeated Dirichlet eigenvalue.
This is a condition on the waves that this incident plane can produce
through repeated application of the inner resolvent. A nonnegative truncated
matrix alone gives no upper bound on the full index.

Indeed the two fixed incoming distributions
\((\delta_d+JS_K\delta_d)/2\) and \((\delta_d-JS_K\delta_d)/(2i)\)
generate the respective real fields, with \(Jg(\omega)=\overline{g(-\omega)}\).
At a match the same distributions give the same two exterior fields for
\(W\). For any complex linear combination of these inputs let \(f\) be
its native total in \(V\) and \(q^{(f)}\) its hard exterior conormal.
The two functions \(u,v\) are independent by continuation to the
traveling plane at infinity. On an exposed patch both the hard value and
the conormal of a vanishing combination would be zero. Cauchy uniqueness
therefore makes \(\|1_{\Gamma\setminus K}q^{(f)}\|^2\) positive definite
as a form in the two coefficients.

For the overlap at real strength \(s>0\), with the same input at both
endpoints, Green's identity against the unperturbed total and the volume
resolvent formula give
\[
 h^{(f)}_0(s)=\langle f,g_s\rangle,\qquad
 g_s=(G+s^{-1}I)^{-1}f,\qquad
 \Re h^{(f)}_0(s)=\langle g_s,(A+s^{-1}I)g_s\rangle .
\]
The first identity is the two-potential Green identity: the outgoing
difference has volume source minus \(s\) times its perturbed total and
the boundary flux pairs this source with the unperturbed total. The sign
and normalization give \(h_0^{(f)\prime}(0)=\|f\|^2\).
All these \(g_s\) lie in \({\cal M}\). This holds first by Neumann expansion
near zero strength and then by analytic continuation along the positive
real axis in the quotient by \({\cal M}\). By (8) and the polarized flux
formula, \(\sqrt{s}\Re h^{(f)}_0(s)\to-\|1_{\Gamma\setminus K}q^{(f)}\|^2\).
Convergence is uniform on the unit coefficient sphere by polarization in
this two-dimensional space. For every sufficiently large \(s\) the
two-dimensional image of \(f\mapsto g_s\) is therefore strictly negative
even for \(A+s^{-1}I\). Approximation of its basis proves strict negativity
on a two-plane in some finite span of the indicated powers of \(G\).
[Time-reversal construction](331-incoming-trace.md) ·
[Volume perturbation identity](327-nested-barrier.md)

## Which part of the outer wall contributes

One can localize the coefficient in (2) without changing the incident wave.
Replace the constant potential by \(z w(x)1_V\), with \(w\) smooth and strictly
positive on a neighborhood of \(W\). All the preceding conclusions hold with
\[
 M_w=\int_{\Gamma\setminus K}w^{-1/2}|q|^2\,dS,\qquad
       \sqrt z\,(p_{z,w}-p_H)\longrightarrow P(w^{-1/2}q_f)
\]
along both \(z=Y\) and \(z=-iY\), as \(Y\to\infty\). The inverse-square
contrast sum has right side \(2\pi c_k\int_V w|U_0|^2\). Equation (1)
holds for every such profile at a match.

For detail, (7) is unaffected up to a constant since \(w\) is bounded
above and below. If the boundary-source problem also has a volume load
\(r\in L^2(V)\), testing with the solution bounds
\[
 X\lesssim Y^{-1/4}\|b\|_2+Y^{-1/2}\|r\|_2,\qquad
 \|\gamma v_z\|_2\lesssim Y^{-1/2}\|b\|_2+Y^{-3/4}\|r\|_2 .
\]
The normalized compactness argument still applies because the volume
load vanishes on all hard-wall exterior tests. On a free smooth patch
put \(\sigma=\sqrt z\), \(m(y)=\sqrt{w(y,0)}\), \(g(y)=b(y)/m(y)\).
Use exterior trial \(\sigma^{-1} Z_g\) and inner trial
\(\sigma^{-1}\chi(r)e^{-\sigma m(y)r}g(y)\). The derivative jump
is \(b+O_b(|\sigma|^{-1})\). The volume residual has \(L^2\) norm
\(O_b(|\sigma|^{-1/2})\). Indeed the zeroth-order mismatch contains
\(\sigma[w(y,r)-w(y,0)]=O(|\sigma|r)\), normal curvature terms are bounded
before exponential decay, and the first two tangential derivatives of the
exponential introduce only powers of \(|\sigma|r\). The last trace estimate
makes the trace error \(O_b(|\sigma|^{-2})\). Density on free patches and
the uniform trace bound give the claimed strong limit for \(q_f\). The same
flux formula and scalar Tauberian argument now give \(4c_k M_w\).

In an inclusion-minimal two-candidate enclosure \(W=K_1\vee K_2\), the
finite measures \(1_{\Gamma\setminus K_i}|q|^2\,dS\) are different.
If \(W\) is one candidate, its measure is zero and the other's is
positive. If the candidates cross, both measures are nonzero and are carried by
disjoint portions of the outer wall.
Consequently weights arbitrarily close to one in the smooth topology
can give different \(M_w\) for the pair. If the unweighted masses are
equal, vary \(w=1+\epsilon\psi\) on a free patch belonging to just one
of the two measures. A nonnegative smooth bump \(\psi\) with nonzero
mass splits them for every sufficiently small nonzero \(\epsilon\).
If the masses already differ the constant weight works.

In particular, the *same* applied potential \(s w1_{W^\circ}\), ignored
inside hard material, separates the two candidates at **all sufficiently
large positive** strengths. One receiver functional suffices: for the
difference of predicted normalized columns \(\Delta p_s=p_{s,w}^{(1)}
-p_{s,w}^{(2)}\),
\[
 \sqrt s\,\big[\Delta p_s(d)+\langle p_H,\Delta p_s\rangle\big]
       \longrightarrow i c_k\,[M_w(K_1)-M_w(K_2)]\ne0 .
\]
Its coefficients come from the original measured hard pattern. Testing
this prediction in an experiment would require applying the added material.
In the exact unmodified one-wave problem the two candidates already agree
at zero strength.
[Minimal two-candidate enclosure](../../finite-list/finite_list.tex#L9386)

## The attractive contrasts and the finite-list reduction

At \(z=-iY\), (9) gives
\(-\Im h_H(-iY)\sim M/\sqrt{2Y}\). In (4) the positive half-axis contributes
\(O(\log(2+Y)/Y)\), by (7). Push \(D_H(-s)ds\) for \(s>0\) forward by
\(r=s^2\), calling its positive measure \(\mu\). Then
\[
 \int_0^\infty\frac{d\mu(r)}{r+x}
       \sim \sqrt2\,\pi c_k M\,x^{-3/4}\quad(x=Y^2\to\infty).
\]
Karamata's Stieltjes Tauberian theorem at index \(1/4\) identifies
\(\mu([0,x])\sim4c_kM x^{1/4}\), proving (2) including its constant.
The conversion factor from the cumulative mass to the transform is
\(\pi(1/4)/\sin(\pi/4)=\pi/(2\sqrt2)\).
[Stieltjes form of Karamata's theorem](https://www2.math.ethz.ch/EMIS/journals/Annals/149_3/bercovici.pdf#page=18)

In particular, on each interval \([T,2T]\) for sufficiently large \(T\),
the integral of \(D(-s)-D(s)\) is positive. Equality of the logarithmic
integrals in (1) forces the opposite strict ordering on a nonempty open
interval at a finite strength. A second finite sum rule follows by dividing
(4) by \(Y\) for \(R=0\) and taking \(Y\downarrow0\):
\[
  \int_{\mathbb R} \frac{\|p_s-p_0\|^2}{s^2}\,ds
                   =2\pi c_k\int_V |U_0|^2 .
\]
Here \(h_0(0)=0\) and \(h_0'(0)=\|U_0\|^2_{L^2(V)}\). This last identity
holds even at distinguishable endpoints.

A list with \(L\ge2\) members gives a nested chain of at least
\(\lceil\log_2 L\rceil\) strict matching steps. Each step obeys (1) and
(2) for the same plane. Their attractive coefficients add when the
integrals for the successive comparisons are summed. They concern
separate auxiliary shells. The original experiment supplies neither
contrast curve. We have not shown that either strict ordering persists
for all strengths for a matching candidate, nor ruled out the required
reversal for a traveling plane. The radial comparison realizes
the balance at an exact standing-wave match. A separate full traveling-plane
calculation verifies both strict orderings on two distinguishable hard balls.
[Finite-list chain](329-list-chain.md) · [Exact radial control](331-contrast-control.md)

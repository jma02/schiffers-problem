# One physical sound-soft column cannot be carried by finitely many point multipoles

Fix odd \(n\ge3\), \(k>0\), and one prescribed incident plane
\(e^{ikd\cdot x}\). No nonempty bounded admissible sound-soft obstacle
has a scattered field equal near infinity to that of a distribution
supported on a finite set of real points. The points, complex
coefficients and finite derivative orders can all be arbitrary.
In particular the full angular column cannot have the form
\(\sum_j e^{-ik\omega\cdot p_j}Q_j(\omega)\) with finitely many
polynomials \(Q_j\). Factors and signs in the far-field convention can
be absorbed into those polynomials. This concerns the full complex
column; a single real projection of its source can have point poles.

## Continue both radiation conditions on a finite cover

Use \(t=d\cdot x\) and transverse coordinates \(y\in\mathbb C^{n-1}\).
A distribution supported on finitely many points is a finite sum of
derivatives of point masses. Off the sites its outgoing potential is a
finite sum of constant-coefficient derivatives of the outgoing radial
fundamental solution \(\Phi^+(r)\). Conversely any claimed far-field
polynomial expansion has such a potential, which agrees with the
physical scattered wave near infinity by Rellich uniqueness.

Group terms at each distinct site \(p_j=(s_j,\tau_j)\) and use the
harmonic decomposition of homogeneous polynomials into terms
\(|\xi|^{2a}P_\ell(\xi)\) with homogeneous harmonic \(P_\ell\).
In the exterior \(\Delta=-k^2\) on every potential. Thus the site
operator reduces to \(\sum_{\ell=0}^{L_j}P_{j,\ell}(\nabla)\) with
nonzero highest harmonic \(P_{j,L_j}\). Drop any sites whose exterior
operator vanishes. If no sites remain, the incident plane cannot
vanish on a soft wall. For \(z=x-p_j\), \(r^2=z\cdot z\), the radial
differentiation formula is
\[
 P_\ell(\nabla)\Phi^\pm(r)=P_\ell(z)
               (r^{-1}\partial_r)^\ell\Phi^\pm(r).
\]
Indeed differentiating a function of \(z\cdot z\) gives its pure
product term and pair contractions; all contractions disappear
against the trace-free symmetric tensor of \(P_\ell\). Here
\(\Phi^-(r)=\overline{\Phi^+(\bar r)}\) is the incoming fundamental
solution. In odd dimension the half-integer Hankel formula makes
\(\Phi^\pm(r)\) the corresponding exponential \(e^{\pm ikr}\)
times a finite inverse-power polynomial, with leading power
\(r^{-(n-1)/2}\) at infinity. Near zero both have the same nonzero
Newtonian leading term. In particular for either sheet, away from zero,
\[
 \begin{split}
 |(r^{-1}\partial_r)^\ell\Phi^\pm(r)|
       &\le C_\ell |r|^{-(n-1)/2-\ell}
                          e^{k|\operatorname{Im}r|}\quad (|r|\ge1),\\
 (r^{-1}\partial_r)^\ell\Phi^\pm(r)
       &=c_{n,\ell}r^{2-n-2\ell}(1+O(|r|)),\quad
         c_{n,\ell}\ne0\qquad(r\to0).
 \end{split}                                                    \tag{1}
\]
[Finite spherical Hankel formulas](https://dlmf.nist.gov/10.49)

On the finite square-root cover
\[
 r_j^2=D_j(y,t)=(t-\tau_j)^2+(y-s_j)\cdot(y-s_j)
\]
form the two functions \(U^+,U^-\) from the incident factors
\(e^{ikt},e^{-ikt}\) and the outgoing and incoming sums, respectively.
In the incoming sum conjugate the coefficients of each \(P_{j,\ell}\).
These functions are holomorphic where no \(r_j\) is zero. Their values
on the real positive-distance sheet are complex conjugates.

Discard a transverse algebraic set \(\Delta\) consisting of the
discriminants and pairwise resultants of the \(D_j\) in \(t\), and
the resultants of each \(D_j\) with \(P_{j,L_j}(y-s_j,t-\tau_j)\)
and its coefficient conjugate. Its complement \(Y\) is nonempty, as
the real ray constructed below verifies, and connected as the
complement of a proper complex algebraic hypersurface.

The joint zero set of \(U^+,U^-\) projects properly to \(Y\).
To see this take \(y\) in a compact subset of \(Y\). At a finite
characteristic \(r_j=0\) every other distance is nonzero and the
top coefficient of the singular term is nonzero by construction;
(1) precludes accumulation of zeros there. If \(|t|\to\infty\), each
sheet has \(r_j=\pm(t-\tau_j)+O(1/|t|)\), uniformly on the compact
set. Formula (1) bounds the scattered sum of each field by
\(C|t|^{-(n-1)/2}e^{k|\operatorname{Im}t|}\). One incident factor
has modulus \(e^{k|\operatorname{Im}t|}\), which precludes a joint
zero. Bounded \(y,t\) also bounds every \(r_j\). This proves
properness, so the projected image is a complex analytic subset of
\(Y\) by Remmert's proper mapping theorem. [Proof, Chapter II, Theorem 8.8](https://www-fourier.ujf-grenoble.fr/~demailly/source_files/analgeom/agbook.pdf)

## A real transverse fiber with no joint zeros on any sheet

Choose a real unit transverse \(e\) such that \(e\cdot(s_i-s_j)\ne0\)
for every pair with \(\tau_i=\tau_j\), and such that
\[
 P_{j,L_j}(e,\pm i)\ne0
\]
for every \(j\), including the coefficient conjugates. To verify the
latter choice, suppose a nonzero homogeneous harmonic \(P\) vanished
at every \((e,i)\) with \(e\) in the real transverse unit sphere.
This sphere is maximal totally real in the connected smooth affine
quadric \(y\cdot y=1\) in \(\mathbb C^{n-1}\). Hence the polynomial
would vanish at every \((y,i)\) in that complex slice. Homogeneity
extends vanishing to a dense open set of the complex null cone in
\(\mathbb C^n\). Its irreducible quadratic polynomial would divide
\(P\), impossible by the direct harmonic decomposition. The same
argument works with \(-i\) and with conjugate coefficients. The
finitely many proper real analytic exceptional sets do not exhaust
the sphere.

Put \(y=Re\). The roots of \(D_j(y,t)\) are
\(\tau_j\pm i|Re-s_j|\). Their pairwise separations have a positive
uniform lower bound for large \(R\): roots of opposite signs separate
by order \(R\), and for equal signs use
\(|Re-s_j|=R-e\cdot s_j+O(1/R)\) and the choice of \(e\).
At such a root the top polynomial equals
\(R^{L_j}(P_{j,L_j}(e,\pm i)+O(1/R))\). These fibers lie in \(Y\).
For real \(y\), and on either square-root sheet,
\[
 |\operatorname{Im}r_j|\le|\operatorname{Im}t|.
 \tag{2}
\]
Indeed for \(t-\tau_j=b+ih\) and \(a=|y-s_j|\), the bound
\(|a^2+(b+ih)^2|\le a^2+b^2+h^2\), together with the formula
for the imaginary part squared of a square root, gives (2).

Suppose a sequence of joint zeros existed there as \(R\to\infty\).
If \(|t|>3R\), every \(|r_j|\) is comparable to \(R+|t|\), by
the reverse triangle inequality in \(D_j\). If \(|t|\le3R\) and
every \(|r_j|\ge R/10\), those same comparisons hold with constants
independent of \(R\). In either case \(|P_{j,\ell}(x-p_j)|\le
C(R+|t|)^\ell\), so (1) and (2) make both scattered sums
\(O(R^{-(n-1)/2}e^{k|\operatorname{Im}t|})\), contradicting
the stronger incident factor.

It remains that \(|t|\le3R\) and some \(|r_j|<R/10\). Then
\(t=\tau_j\pm i|Re-s_j|(1+O(1/100))\), by the square-root expansion
of \(1-r_j^2/|Re-s_j|^2\); in particular
\(|\operatorname{Im}t|> 0.9R\) for large \(R\).
Since \(D_l-D_j=O(R)\) in this region, all \(|r_l|\le R/5\) for
large \(R\). If they were all at least one, every scattered term
would be bounded by a fixed polynomial in \(R\) times
\(\exp(kR/5)\), again insufficient. Thus some \(|r_j|<1\).

Now \(t\) is within \(O(1/R)\) of a root
\(\tau_j\pm i|Re-s_j|\) and \(|\operatorname{Im}t|=R+O(1)\).
For each \(l\ne j\) the difference to its same-sign root is bounded
above and bounded below away from zero, and the opposite-sign root
is at distance comparable to \(R\). Consequently
\(|r_l|\asymp\sqrt R\). In either field the sum of all terms at
other sites is at most \(\exp(C\sqrt R)\), after absorbing fixed
polynomial factors. The strong incident factor forces the magnitude
of the \(j\)-th site's contribution to be
\((1+o(1))e^{k|\operatorname{Im}t|}\). In particular \(r_j\to0\),
since any positive lower bound would leave at most polynomial growth.
As \(r_j\to0\), (1) and \(P_{j,L_j}(e,\pm i)\ne0\) show that in
*both* fields the magnitude of the \(j\)-th site's contribution is
bounded above and below by positive constants times
\[
 R^{L_j}|r_j|^{2-n-2L_j}.
\]
Indeed \(P_{j,L_j}(x-p_j)=R^{L_j}(P_{j,L_j}(e,\pm i)+O(1/R))\),
and the lower harmonic orders contribute smaller powers of \(R\)
and weaker singularities in \(r_j\). Thus the same site is
exponentially large also in the other field. Its weak incident
factor and the other sites of magnitude at most \(\exp(C\sqrt R)\)
cannot cancel it. This contradiction proves that \(Re\) has an
empty joint-zero fiber for all sufficiently large \(R\).

The projected analytic subset is therefore proper. If the proposed
potential represented a physical column, the two fields would vanish
on the real soft wall away from the sites. Equality with the physical
field follows by Rellich and continuation in the connected exterior
with the finite sites removed. The transverse projection of the wall
contains an open real set, since every transverse line through the
projection of the bounded open solid meets its boundary. Removing
the finitely many projected sites and the proper algebraic exceptional
set still leaves a real open patch in \(Y\). A proper complex analytic
subset of connected \(Y\) cannot contain such a patch of its real
form, by the holomorphic identity theorem. This proves the exclusion.

## Consequences for continued physical fields

Suppose a physical scattered field continues as a single-valued real-space
Helmholtz solution off a finite set of isolated points. At least one point
\(p\) has, for every \(M>0\),
\[
 \limsup_{x\to p}|x-p|^M |u^s(x)|=\infty .
\]
Otherwise all punctures would have a local power bound. The continued
field would extend to a distribution on all of \(\mathbb R^n\):
near each puncture subtract from a test function its Taylor polynomial
of sufficiently high degree times a cutoff equal to one there before
integrating against \(u^s\). Applying Helmholtz to the extension gives
a distribution supported on the finite set. Subtract its fundamental
solution potential with the appropriate sign. The residual is an entire
homogeneous solution outgoing near infinity and is therefore zero.
This would give exactly the point-multipole representation just excluded.
Thus even a singularity with arbitrarily high but finite pole order
cannot be the only type of singularity on such a carrier.

The zero-set argument also works for the incident plane supplemented
by any Herglotz wave \(H_g(x)=\int g(\theta)e^{ik\theta\cdot x}dS\)
with \(g\in L^1(S^{n-1})\). On the real transverse fibers with
\(|\operatorname{Im}t|\to\infty\), the extra terms in either field
are \(o(e^{k|\operatorname{Im}t|})\) uniformly in all real coordinates.
After division the absolute integrands are bounded by \(|g|\) and
tend to zero almost everywhere, since the exceptional pole of the
angular sphere has zero surface measure. Compact imaginary transverse
translations cost a bounded factor. On sequences with bounded imaginary
parts and unbounded real coordinates these Herglotz terms tend uniformly
to zero, by smooth approximation, real spherical stationary phase and
compactness of the imaginary translations. These bounds preserve
properness at infinity and the far-fiber contradiction on both the
strong and weak sides. With the sites omitted altogether, this proves
the same exclusion for a single traveling atom plus an \(L^1\) density
in every dimension \(n\ge2\).

For fields with the stated finite multipoles in odd dimension there
is even no smooth *open* wall patch in the real zero set. If its
transverse projection has full rank somewhere the projected analytic
subset argument applies. If the projection is everywhere rank
deficient then \(d\) is tangent throughout, and the patch contains
an open segment of an affine line parallel to \(d\). Since the patch
has dimension \(n-1\ge2\), such a line can be selected avoiding
all the sites. Restriction to that line continues the zero interval
to infinity, contradicting the plane of unit modulus plus decaying
corrections. With no sites, this same reasoning includes dimension two.

## An entire real phase rules out every carrier of zero length, in all dimensions

Assume now \(n\ge2\), and suppose one real phase of the *physical*
total field extends to an entire Helmholtz solution. In coordinates
as above, its complexification is
\[
 v(y,t)=\cos(kt+\phi)+H_g(y,t),\qquad g(-\theta)=\overline{g(\theta)},
\]
where \(g\) is the smooth density determined in the
[real-phase test](entire-phase-glancing-test.md).
Then the full scattered field has **no** single-valued real-space
Helmholtz continuation off a compact set \(S\) with
\(\mathcal H^1(S)=0\) that agrees with it near infinity. In particular
a rank-one physical column cannot be carried by any finite or countable
compact set of points, including points with essential singularities.

For complex \(y\) in any bounded set, every complex root of
\(v(y,t)=0\) lies in a common strip \(|\operatorname{Im}t|\le H\).
At imaginary infinity the normalized Herglotz term is
\(o(e^{k|\operatorname{Im}t|})\), as proved above, whereas
one of the two atomic terms of the cosine grows at that rate.
For real \(y\), the strip bound is uniform over all transverse
locations, since only \(\operatorname{Im}y\) enters the estimate.
On bounded imaginary tubes \(H_g\) tends to zero uniformly at real
infinity. Thus for all sufficiently large real \(|y|\) *every*
complex root in \(t\) is real and simple. Indeed on fixed disjoint
disks of radius \(\pi/(4k)\) about the successive real cosine zeros,
Rouché gives exactly one root per disk, which must be real by conjugation.
On the complement of these disks in the fixed strip the cosine is
bounded away from zero.

Suppose such \(S\) existed. Choose a regular real patch of \(v=0\)
on the physical wall having submersive transverse projection and
avoiding \(S\). To obtain it start near a maximizer of \(d\cdot x\)
on the whole solid, where the wall projects submersively onto
\(d^\perp\). The gradient of \(v\) cannot vanish on an open patch
by zero Cauchy uniqueness. The closed set \(S\) of zero length cannot
contain an open wall patch. The real-space continuation agrees with
the physical field there from the exterior, by unique continuation
in the physical exterior with \(S\) removed. This set stays path
connected: any local polygonal path can be perturbed inside its
open path tube to avoid a closed set of zero \((n-1)\)-measure.
Hence the full continued total field vanishes on the complexification
of that local wall patch, by the identity theorem on its real form.

Fix a distant real transverse point \(y_*\), beyond both the root
threshold and a ball enclosing \(S\). Take a bounded connected
complex \(y\)-ball containing the seed projection and \(y_*\).
Restrict \(v=0\) to this ball and to \(T_-<\operatorname{Re}t<T_+\).
Choose the two endpoints at cosine extrema sufficiently far from
the seed. There are no roots on either end face: on the uniformly
bounded imaginary tube, \(H_g\) is small there and the modulus of
the cosine is at least one for \(kT_\pm+\phi\in\pi\mathbb Z\).
With the strip bound, this cut zero set projects properly to the
whole ball. Its irreducible component \(X\) through the regular
seed is also proper over the ball. The analytic image contains a
complex open set by the submersion at the seed, so by Remmert's
theorem it contains the entire ball. Choose a point over \(y_*\).
It is a regular real point because the corresponding root is simple
and real.

Join the seed to this point along the regular complex locus of \(X\),
avoiding all the complex characteristics \(q(x-s)=0\), \(s\in S\),
where \(q(z)=z\cdot z\). For finite \(S\) this is immediate: each
characteristic cuts out a proper analytic subset, since \(X\)
contains an open real wall patch where \(q(x-s)>0\) except possibly
at a single point. For the zero-length version use the following
dimension argument. On each compact coordinate chart of the regular
locus, of real dimension \(m=2n-2\), stratify the real analytic incidence
\(\{(x,s):q(x-s)=0,\ s\in\mathbb R^n\}\) so its projection to \(s\)
has constant rank on each stratum. Every fiber has real dimension at
most \(m-2\) by the same proper analytic intersection on \(X\).
The constant-rank charts therefore parametrize locally over their
projected \(s\)-manifolds with at most \(m-2\) extra coordinates.
On countably many smaller chart pieces these parametrizations and the
base coordinates are Lipschitz. Restricting the base to \(S\) produces
zero \(\mathcal H^{m-1}\) in \(x\): a zero-length set times a bounded
\((m-2)\)-cube has zero \((m-1)\)-measure by covering the base by
balls of arbitrarily small sum of radii and subdividing the cube at
each radius. Such a set does not disconnect the connected regular
locus of an irreducible component, by the two-segment path argument in
local coordinate balls. The endpoints are real and avoid \(S\), hence
avoid these characteristics. [Zero-length characteristic avoidance](../Schiffer_Ansh/scratchpad/algebraic-wall-point-carrier.md)

Along the selected compact path, \(|q(x-s)|\) has positive minimum
for \(s\in S\). Enclose \(S\) by a sufficiently thin bounded smooth
neighborhood \(O\) so the same bound holds for layer points on its
boundary and the real seed remains accessible from infinity outside
\(\overline O\). The latter is possible by including a real access
path avoiding \(S\) before choosing the neighborhood. Start with the
exterior Green representation on \(\partial O\) of the hypothesized
continuation. The complex source distances and logarithms continue
along the compact path, with uniformly bounded winding numbers as the
layer point varies on the compact smooth surface. The continued germ
of the total field on \(X\) remains zero throughout this path, since
it started identically zero on the regular wall sheet.

From the endpoint take \(y=r\,y_*/|y_*|\) to real infinity. The
simple real root \(t(r)\) stays in its one fixed cosine disk, so it
continues along the entire ray. The full field still vanishes on
this lifted branch locally and hence along the ray. Source distances
there are real up to the fixed sheets reached on the compact path,
with magnitudes \(r+O(1)\) uniformly on \(\partial O\). On each such
sheet the continued outgoing Hankel function is a fixed linear
combination of the ordinary incoming and outgoing Hankel functions
on positive radii, both of size \(O(r^{-(n-1)/2})\) including the
radial prefactor. The same bound holds for their source normal
derivatives since the real distance gradient is bounded. The finitely
many allowed sheet indices therefore give a decaying scattered layer
field along this real ray, while the incident plane has modulus one.
This contradiction proves the carrier assertion.

As an even-dimensional consequence, a finite collection of point
multipoles all obtained from one real distribution by a common
complex scalar cannot represent a physical column. A phase rotating
that scalar to pure imaginary makes the scattered real quadrature a
real multiple of the regular imaginary fundamental solution acting
on the real distribution, hence an entire Herglotz wave. The
finite support would contradict the zero-length exclusion. In even
dimensions, multipoles of arbitrary unrelated phases still present
logarithmic monodromy on the complex characteristic cover; the first
argument does not establish their exclusion.

A separate radial continuation argument handles arbitrary finite-order
multipoles at one site and arbitrary monopole strengths at two distinct
sites in every even dimension. It also gives strict distance of a physical
column from the unconstrained two-monopole model in angular \(L^2\).
[Radial proof and data-distance bound](planar-two-monopole-exclusion.md)

## Strict distance from any fixed finite point-source model in odd dimensions

Fix \(m\ge1,\ L\ge0,\ k>0\). On \(S^{n-1}\) let \({\cal P}_L\) be the restrictions of polynomials of degree at most \(L\), and let \(\psi_p(\theta)=e^{-ik\theta\cdot p}\). For any odd \(n\ge3\) the one-plane physical far column \(A\) of any nonempty admissible soft obstacle satisfies
\[
 \inf_{\substack{p_j\in\mathbb R^n,\ P_j\in{\cal P}_L\\1\le j\le m}}
    \left\|A-\sum_{j=1}^m\psi_{p_j}P_j\right\|_{L^2(S^{n-1})}>0 .
\]
All coefficients and sites vary without restrictions, including collisions, divergent strengths and translation to infinity. The bound depends on \(A,m,L\); allowing unbounded degree already gives density at a single site. The compactness argument below is valid in every dimension \(n\ge2\).

**Bounded tuples.** Fix a basis \(Y_b\) of \({\cal P}_L\) consisting of spherical harmonics. At \(s\) distinct sites the \(s\dim{\cal P}_L\) functions \(\psi_{p_j}Y_b\) are independent. Indeed a zero combination would be the vanishing far field of outgoing point multipoles. Rellich and continuation force the field to vanish off all sites. At each site its largest nonzero harmonic singular degree cannot cancel against the analytic fields from the other sites. Equivalently a single site's polynomial on the sphere must be zero, giving all coefficients zero. This uses only the elementary point-source expansion in real space.

Put \(\mathcal H=L^2(S^{n-1})\) and write \(B(\mathbf p):\mathbb C^{s\dim{\cal P}_L}\to\mathcal H\) for synthesis in these functions at the ordered tuple \(\mathbf p\). Both \(B\) and its Hilbert adjoint are real analytic in the real Euclidean site coordinates, since exponentials on the sphere have normally convergent power series in their shifts. The Gram matrix \(G=B^*B\) has real analytic scalar determinant \(g\). Away from the diagonals, \(g>0\) and
\[
  \Pi=B G^{-1}B^*=\mathcal N/g,\qquad
  \mathcal N=B\operatorname{adj}(G)B^*
\]
is the orthogonal projection on the mixture space; its numerator is real analytic in the Hilbert–Schmidt norm. The Hilbert–Schmidt norm of \(\Pi\) equals \(\sqrt{s\dim{\cal P}_L}\).

Consider a sequence of distinct-site tuples in a compact set. Pass to a convergent subsequence. Locally above the limiting tuple take an embedded resolution of the scalar real analytic \(g\). This is a proper map, an isomorphism where \(g\ne0\), on whose finite local charts the pullback of \(g\) is a nonvanishing real analytic unit times a coordinate monomial. Lift the sequence and take a subsequence tending to a point of one chart by properness. Center coordinates there, absorbing nonvanishing coordinate factors into the unit, so this monomial is \(x^\alpha\). Boundedness of the projection on \(g\ne0\) gives \(\|\mathcal N(x)\|_{\mathrm{HS}}\le C|x^\alpha|\) locally for the pulled-back numerator, extended by continuity. Thus every Taylor term of \(\mathcal N\) is divisible by \(x^\alpha\): on each coordinate hyperplane the normal coefficients below its required exponent vanish by the one-variable bound on parallel lines. Division in the convergent Hilbert–Schmidt series defines a real analytic quotient. Hence \(\Pi\) converges in norm to a finite-rank orthogonal projector at the lifted point. [Bierstone and Milman, resolution for real analytic functions](https://library.slmath.org/books/Book37/files/bierstone.pdf)

At \(x=0\) this limit is the coefficient of \(x^\alpha\) in \(\mathcal N\), divided by the unit's value. By the product rule its range is contained in the finite span of derivatives of the columns of \(B(\mathbf p(x))\) up to \(|\alpha|\) at that point. These are of the form \(\psi_{p_j^*}\) times polynomials in \(\theta\) at the limiting sites \(p_j^*\), since each derivative of a moved probe contributes polynomial factors. In particular any sequence of bounded-norm vectors in these ranges has a strongly convergent subsequence, and its limit is a finite-order multipole mixture. Indeed the moving projections converge in operator norm to a fixed finite-rank projection, whose bounded sets are precompact.

**Escaping tuples.** In a strongly convergent sequence of \(m\)-site mixtures, combine coincident sites first and pass to a subsequence of fixed site count. Refine so every pairwise site difference is either bounded or diverges in norm. Bounded difference is an equivalence relation; choose a reference site \(q_i\) in each class. After factoring out \(\psi_{q_i}\), the within-class tuples are bounded. The preceding projector result gives, simultaneously for the finitely many classes, norm-convergent finite-rank projectors for their relative spaces. Consequently their unit vectors lie in precompact sets in \(\mathcal H\), along the chosen subsequence. For different classes \(i,j\) the supremum of the absolute pairings after modulation tends to zero. Indeed \(|q_i-q_j|\to\infty\), the products of the relative unit vectors lie in a precompact subset of \(L^1(S^{n-1})\) by Hölder, and the spherical Fourier transform of an \(L^1\) density tends to zero uniformly on such compact sets, by finite nets and smooth approximation.

The squared norm of the sum therefore bounds below \((1-o(1))\) times the sum of squared norms of the class contributions, by the finite Gram estimate. Every relative class contribution is bounded and can be taken to converge strongly. If \(q_i\) escapes, its modulated contribution tends weakly to zero by the same spherical Fourier decay. If \(q_i\) stays bounded, take a finite limit; its modulated contribution converges to a finite mixture of point multipoles. Thus any strong limit of the original sequence is the far field of a finite collection of real-site, finite-order multipoles. In odd dimensions the exclusion above rules out \(A\) as that limit and proves the asserted strict distance.

For one site and any fixed \(L\), the same separation holds in every dimension by the arbitrary-phase one-site theorem. For two sites and \(L=0\), the stronger classification of possible limits by at most two monopoles or one monopole plus a directional dipole gives separation in all dimensions as well. [One-site, two-site and two-probe confluence proof](planar-two-monopole-exclusion.md)

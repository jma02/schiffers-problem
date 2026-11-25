# Two nonantipodal traveling atoms and an analytic angular density

In the plane let \(d_1,d_2\) be distinct and nonantipodal unit vectors,
\(k>0\), and \(c_1,c_2\ne0\). For any complex real-analytic density
\(g\) on the circle, the entire field
\[
 U(x)=c_1 e^{ikd_1\cdot x}+c_2e^{ikd_2\cdot x}
          +H(x),\qquad
 H(x)=\int_{S^1}g(\theta)e^{ik\theta\cdot x}\,d\sigma(\theta),
\]
cannot vanish on a nonflat \(C^2\) arc. In particular it cannot
vanish on the boundary of any bounded \(C^2\) sound-soft obstacle.
The [dominant-atom theorem](traveling-atom-range.md) already handles
unequal magnitudes with an \(L^1\) density. Assume below
\(|c_1|=|c_2|>0\). For balanced *antipodal* atoms plus an analytic
density, a real radial Bessel function perturbed by a small cosine
does have compact curved zero ovals.

## The complex zero curve reaches the far real region

Put \(d=d_1\), take a real unit \(e\perp d\), and use coordinates
\(Z=ye+td\) in \(\mathbb C^2\). Set \(U^\#(Z)=\overline{U(\bar Z)}\)
and \(X=\{U=U^\#=0\}\). A nonflat \(C^2\) real arc in \(X\)
has a smaller arc with nonzero curvature and nonconstant \(y\).
It lies locally in a complex curve component of \(X\): a
zero-dimensional analytic set is locally discrete, and the singular
points and intersections of distinct branches of a reduced complex
curve are isolated. Take a nonflat subarc away from these points and
let \(Y\) be its global irreducible component of \(X\). Thus \(Y\)
is a closed complex analytic curve, its projection to the \(y\)-plane
is nonconstant, and \(Y\) is not an affine complex line. A real arc
on a complex affine line lies on a real affine line.

For \(|\Im y|\le M\), the whole common zero set has bounded
\(|\Im t|\), uniformly in the real parts. When \(\Im t\to-\infty\),
in \(U\) the \(d_1\) atom grows like \(e^{k|\Im t|}\).
The \(d_2\) atom divided by that factor tends to zero since
\(d_2\cdot d_1<1\), and the normalized Herglotz integral tends to
zero by dominated convergence away from the one maximizing pole.
Use \(U^\#\) for the opposite sign. In any resulting bounded
imaginary tube \(H=o(1)\) at real spatial infinity, uniformly by
stationary phase (also for its first derivatives).

The atom sum alone has simple zero lines
\[
 t=\tau y+\beta_j,\qquad j\in\mathbb Z.
\]
Here \(\tau=(d_2\cdot e)/(1-d_2\cdot d)\) is real, and the \(\beta_j\)
form a real arithmetic progression of spacing
\(L=2\pi/[k(1-d_2\cdot d)]\). This follows by factoring out the
second exponential and using the balanced coefficient magnitudes.
On \(X\) in \(|\Im y|\le M\) the distance of \(w=t-\tau y\) to
\(\{\beta_j\}\) tends uniformly to zero when \(|\Re Z|\to\infty\).
Indeed the second exponential has modulus bounded below there,
so the periodic exponential factor of the atom sum tends to zero;
its simple zeros are uniformly separated.

Fix any large disk \(|y|<R\) containing the initial arc projection.
Above this disk, \(X\) misses the vertical boundaries
\(\Re w=(\beta_j+\beta_{j+1})/2\) for all sufficiently large
\(|j|\), since \(|\Re Z|\) is uniformly large there. Choose two
such cuts on either side of the initial germ and retain the part of
\(Y\) strictly between them over the disk. It is relatively closed
and complex analytic over that disk, since the cuts are free of
\(X\). Its \(t\) values are bounded by the cuts, the bounded
\(y\)-disk and the bound on \(\Im t\). Its projection to the disk
is therefore proper. The image is analytic by Remmert's theorem and
contains an interval from the real arc, so it is the whole disk.
Varying \(R\) proves that \(Y\) has a point above *every* large real
\(y\). This reasoning allows infinitely many other common zeros
above the same projection.

For one fixed small width \(0<\epsilon<L/4\) and large \(R_0\),
over the strip \(\Re y>R_0,\ |\Im y|<1\), \(U=0\) has precisely one
root in each disk \(|t-\tau y-\beta_j|<\epsilon\). The atomic sum
has a uniform positive minimum modulus on these disk boundaries:
after factoring the bounded-below second exponential the remaining
factor depends only on \(w-\beta_j\). The Herglotz correction tends
uniformly to zero there, because \(\Im Z\) stays bounded and
\(|\Re Z|\ge|\Re y|\). Rouché's theorem gives one root counted with
multiplicity, hence a simple root and a holomorphic graph \(t_j(y)\).
At every common zero on the real base far enough out, the earlier
distance bound places \(t\) in one of these disks. Choose one such
point of \(Y\). The unique simple-root graph there is the germ of
\(Y\), since \(Y\) is a complex curve. The inverse image of \(Y\)
under this holomorphic graph is a closed analytic subset of the
connected strip containing an open set, hence the whole strip.
In particular \(U^\#=0\) along the graph. Its restriction to
real \(y\) is real: the conjugate of its root is also a zero of \(U\),
in the same disk with real center, so it must be the same root.
Also \(t_j(y)-\tau y-\beta_j\to0\) on this ray. Differentiating by
Cauchy's estimate on smaller strips gives derivative tending to zero,
since the same uniform convergence holds on the complex strip
by the factored zero equation.

## The far real branch is exactly straight

Use the orthonormal vectors \(m=(d_1+d_2)/|d_1+d_2|\) (tangent to
the zero lines) and \(n=(d_1-d_2)/|d_1-d_2|\) (normal). Write
\(x=rm+sn\), \(a=|d_1+d_2|/2\in(0,1)\) and
\(b=|d_1-d_2|/2>0\). Choose the sign of the transverse coordinate
\(e\) above so \(m\cdot e>0\), possible because \(d_1\ne d_2\).
The real branch just obtained becomes \(s=s_0+f(r)\) for every
sufficiently large \(r\), where \(s_0\) is constant and \(f(r)\to0\).
Indeed \(e+\tau d\) is a positive multiple of \(m\), and
\(t_j'(y)-\tau\to0\), giving a strictly increasing coordinate \(r\)
on the far branch. The atom sum has the form
\(C e^{ikar}\cos(kbs+\phi)\) with \(C\ne0\) complex, \(\phi\) real,
and a simple cosine zero at \(s_0\). Divide by \(C\) and absorb it
in \(H\).

Let \(h_0(r)=H(rm+s_0 n)\). Uniform stationary phase for the first
derivative of \(H\) in bounded \(s\)-intervals gives
\[
 |H(rm+(s_0+f)n)-h_0(r)|\le C r^{-1/2}|f|.
\]
The zero equation and simplicity of the cosine zero yield
\(|f(r)|\le C|h_0(r)|\) after absorption. Since the cosine is real
along this graph,
\[
 |\Im(e^{-ikar}h_0(r))|\le C r^{-1/2}|h_0(r)|.
\]
We show this forces \(h_0=0\). Project the angular integral onto
\(u=m\cdot\theta\), including \(e^{iks_0 n\cdot\theta}\) in the
analytic density. This gives
\[
 h_0(r)=\int_{-1}^1 e^{ikru}(1-u^2)^{-1/2}A(u)\,du .
\]
Here \(A\) is the sum of the two density values above \(u\), and
is real analytic even up to each endpoint: the two signs of
\(\sqrt{1-u^2}\) cancel the odd powers in the local analytic
parametrization. If \(A\) is nonzero, each endpoint has a finite
vanishing order. Endpoint stationary phase yields, at the first
surviving order,
\[
 h_0(r)=r^{-p}(a_+e^{ikr}+a_-e^{-ikr})+o(r^{-p}),
 \qquad (a_+,a_-)\ne(0,0).
\]
For an endpoint zero of order \(l\), the order is \(p=l+1/2\)
with nonzero coefficient proportional to \(\Gamma(l+1/2)\);
take the smaller of the two endpoint orders. This also follows by
ordinary one-dimensional stationary phase in the circle variable.
But the imaginary-part inequality would force
\(\Im(a_+e^{ik(1-a)r}+a_-e^{-ik(1+a)r})\to0\).
The two frequencies have distinct nonzero absolute values because
\(0<a<1\). Mean-square orthogonality forces both coefficients
to vanish. Hence \(A=0\), so \(h_0\) vanishes identically. Only the
projected angular density has been shown to vanish.

The bound on \(f\) gives \(f=0\) on the far ray. The analytic
curve \(Y\) therefore shares an open germ with a complex line.
By irreducibility it is that line. This contradicts its nonflat
initial arc and proves the assertion.

## Scattering consequence

For any nonempty admissible planar soft obstacle at any \(k>0\),
the normalized far-field operator \(F=S-I\) satisfies the following.
For two distinct nonantipodal incidences, the smooth vectors
\[
     \{F^j\delta_{d_i}:i=1,2,\ j=1,2,\ldots\}
\]
are jointly linearly independent. To see this, a polynomial relation
can first have its common lowest powers of \(F\) canceled while
keeping at least one \(F\) on every term: all positive-power vectors
lie in \((\ker F)^\perp\), where the compact normal \(F\) is injective.
The resulting relation is \(F(c_1\delta_{d_1}+c_2\delta_{d_2}+g)=0\)
for some coefficients not both zero and a real-analytic density \(g\).
Indeed each positive power of \(F\) on those point masses is analytic
in the observation angle by the compact-source representation, also
for analytic or smooth Herglotz incidence in higher powers. Rellich
would make this entire incident wave vanish on the wall, contrary
to this two-atom result or, for one surviving coefficient, the
single-atom theorem. This concerns polynomial relations at fixed
frequency; equality of just two measured columns of two obstacles
does not provide the higher powers.

## Extension from a planar slice of a closed wall

The closed-wall exclusion and the operator consequence hold for
\(n\ge3\) as well. This extension uses a compact wall, whereas
the planar statement also covers any nonflat local arc. Slice by
affine planes parallel to \(P=\operatorname{span}(d_1,d_2)\).
The orthogonal projection of an open obstacle onto \(P^\perp\) is
open. Choose a point of that projection which is a regular value
of the projection restricted to the whole boundary, using Sard's
theorem for a \(C^2\) map from dimension \(n-1\) to \(n-2\).
The chosen plane cuts out nonempty bounded material and its boundary
is a compact smooth one-dimensional manifold. It contains a curved
\(C^2\) arc, since a closed regular curve cannot have everywhere
zero curvature.

On the translated two-plane both atoms are unchanged, since their
frequencies lie in \(P\); the real offset multiplies the smooth
spherical density by a real-analytic phase. The analytic zero-curve
and vertical-strip proof uses the two complex coordinates in this
plane exactly as before. The transverse derivative estimate now has
the stronger error \(O(r^{-(n-1)/2})\). On the far straight tangent
line use
\[
 h_0(r)=\int_{-1}^1 e^{ikru}(1-u^2)^{(n-3)/2}A(u)\,du .
\]
To see that \(A\) is analytic up to both endpoints, write the angular
variable as \(u m+\sqrt{1-u^2}\eta\), \(\eta\in S^{n-2}\) orthogonal
to \(m\), incorporating the fixed normal displacement in the density.
Integrate the locally convergent real-analytic series in \(\eta\).
Only even degrees of \(\sqrt{1-u^2}\) survive by symmetry in \(\eta\).
At an endpoint with vanishing order \(l\), the first oscillatory term
now has order \(r^{-l-(n-1)/2}\), still with nonzero coefficient.
The same two distinct absolute frequencies in the imaginary-part
test force \(A=0\). The planar curved slice contradiction follows.

## Opposite incidences cannot both have a deficient real radiation signature

For every admissible sound-soft obstacle in every \(n\ge2\), let
\(p=F\delta_d,\ q=F\delta_{-d}\), where \(F=S-I\) as above.
Use the anti-linear involution \(Jp(\omega)=\overline{p(-\omega)}\).
Both columns are nonzero. A column has deficient real radiation rank
precisely when it is proportional to its \(J\)-image, a property
independent of the scalar normalizing its measured far field.
Then **at least one of \(p,q\) always has full rank**, with no
restriction at interior Dirichlet resonances.

Indeed unitarity and reciprocity give \(SJS=J\). Apply this
identity to each atom and subtract the singular terms to obtain
\[
 q=-SJp,\qquad p=-SJq .
\]
If \(Jp=\alpha p\) and \(Jq=\beta q\), both scalars have modulus
one and \(S\) preserves the complex span of \(p,q\). Thus \(F\)
preserves it as well, in contradiction with the infinite linearly
independent sequence \(p,Fp,\ldots\) from the
[single-atom range theorem](traveling-atom-range.md).
In fact the combined real radiation rank from the two columns is
at least three: \(p,q\) are complex-linearly independent, since a
transparent nonzero sum of the two planes alone has zeros contained
in parallel planes or no zeros. The real rank is the complex
dimension of the span of \(p,q,Jp,Jq\), by complexifying the real
and imaginary parts with respect to \(J\). If it were only two,
the span of \(p,q\) would already be \(J\)-invariant and the two
displayed identities would again make it \(S\)-invariant.

In particular every centrally symmetric obstacle has full real
radiation rank at every individual \(k,d\). If its center is \(c\),
inversion symmetry and translation covariance give
\[
 q(\omega)=e^{-2ik(d+\omega)\cdot c}\,p(-\omega).
\]
Angular inversion commutes with \(J\), as does multiplication by
\(e^{-2ik\omega\cdot c}\). The remaining constant phase preserves
proportionality to one's \(J\)-image. Therefore a defect of one
column would give a defect of the opposite one, already excluded.

## All smooth corrections at an obstacle with a deficient direction

Suppose a nonempty bounded admissible obstacle has one deficient
column at \(d\). Its wall then lies in the real zeros of
\[
 V(x)=P(d\cdot x)+H_0(x),\qquad P(t)=\cos(kt+\phi),
\]
where \(V\) is real on real space and \(H_0\) is a Herglotz integral
with **real-analytic** angular density. Indeed the source representation
of the entire quadrature uses the Fourier transform of a compactly
supported distribution restricted to the sphere, which is real analytic.
[Entire phase from the measured radiation signature](algebraic-quadrature.md)

Consider any entirely transparent illumination consisting of finitely
many atoms and a smooth angular Herglotz density. Equivalently its
entire field
\[
 T(x)=\sum_{\theta\in\mathcal A} c_\theta e^{ik\theta\cdot x}+H_1(x)
\]
vanishes on the same wall, with all \(c_\theta\ne0\) and \(H_1\)
arising from a smooth density. Then **every atom belongs to
\(\{d,-d\}\)**. If atoms occur, both orientations must occur with
one fixed ratio of coefficients. This statement uses only one
deficient direction of the physical obstacle.

Write \(p_\theta=\theta-(\theta\cdot d)d\). Choose a real unit
vector \(e\perp d\) such that the distinct \(p_\theta\) have distinct
scalar products \(p_\theta\cdot e\), which are nonzero whenever
\(p_\theta\ne0\). There are only finitely many hyperplanes to avoid.
Take a regular affine slice \(x=y_0+re+td\) of the bounded wall
parallel to \(\operatorname{span}(e,d)\), as above, with
\(y_0\perp e,d\). In dimension two use \(y_0=0\). This guarantees
a curved closed section for *each* choice of \(e\), even if some
individual support patches are flat. Pick a nonflat germ with
nonconstant \(r\) on this section. Its component \(Y\) in the complex
zero set of \(V\) on the slice is an irreducible curve, not a line.
The restriction of \(T\) vanishes on \(Y\) by the identity theorem.

The strip construction used for the balanced pair applies now to
\(V=P(t)+H_0\), with \(\tau=0\) and the \(\beta_j\) equal to the
real simple zeros of \(P\). On bounded \(\Im r\) the two opposite
atoms bound \(|\Im t|\) on the zeros of \(V\). Above each bounded
\(r\)-disk choose distant cuts in the real part of \(t\) between
the zeros of \(P\). The part of \(Y\) between those cuts that
contains the germ projects properly and surjectively to the disk.
Consequently at large real \(r\) one reaches a simple-root branch
\(t=t_0+f(r)\) in \(Y\) with one fixed zero \(P(t_0)=0\),
\(f(r)\to0\) and \(f\) real on the real ray by conjugation.
The same branch lies in the zero set of \(T\).

Put \(h_0(r)=H_0(y_0+re+t_0d)\), and let
\(\sigma=(n-1)/2>0\). As above the transverse derivative of \(H_0\)
is \(O(r^{-\sigma})\) in a bounded tube about this line, so
\(|f|\le C|h_0|\). If \(h_0\) were superalgebraically small on the
ray, the endpoint expansion of its analytic projected density, proved
above in every dimension, would give \(h_0=0\) identically. The bound on
\(f\) would place an open germ of \(Y\) on a straight line, impossible.
Thus for some finite \(l\ge0\) and \(\gamma=\sigma+l\),
\[
 h_0(r)=r^{-\gamma}(a e^{ikr}+\bar a e^{-ikr})+o(r^{-\gamma}),
 \qquad a\ne0 .
\]
The two coefficients are conjugate since \(h_0\) is real.
Taylor expansion of the equation for \(V\) yields the same
formula for \(f\) after multiplication of its leading coefficients by
\(-1/P'(t_0)\), since \(O(f^2)+O(r^{-\sigma}|f|)=o(r^{-\gamma})\).

At order one the equation for \(T\) on the graph reduces to a finite
sum of exponentials \(e^{ik(p_\theta\cdot e)r}\) tending to zero.
Mean-square orthogonality forces cancellation in each group of fixed
\(p_\theta=p\), by the choice of \(e\). Each nonempty group therefore
contains exactly two atoms \(p\pm b_pd\) with \(b_p>0\). In particular
\(|p|<1\). Their constant coefficients on \(t=t_0\) cancel, hence
their normal derivative coefficient
\[
 D_p=ik b_p e^{ikp\cdot y_0}
 \left(c_{p+b_pd} e^{ikb_p t_0}
       -c_{p-b_pd} e^{-ikb_p t_0}\right)
\]
is nonzero. Expanding \(T=0\) one order further gives
\[
 H_1(y_0+re+t_0d)+ f(r)\sum_p D_p e^{ik(p\cdot e)r}
          =o(r^{-\gamma}).
\]
Here the atomic remainder is \(O(f^2)\) and the smooth Herglotz
derivative costs \(O(r^{-\sigma}|f|)\).
Stationary phase on the fixed line for \(H_1\) has only frequencies
\(\pm k\) to every finite order. Any terms of order preceding
\(\gamma\) must vanish by mean-square orthogonality. At order
\(\gamma\) the nonzero contributions of each \(D_p\) have frequencies
\(k(1+p\cdot e)\) and \(k(-1+p\cdot e)\). The positive frequencies
are distinct from one another, and likewise the negative frequencies.
They can coincide with \(\pm k\) only if \(p\cdot e=0\), since
\(|p|<1\). Orthogonality therefore excludes every nonzero \(p\).
For the surviving pair the already established cancellation gives
\(c_{-d}/c_d=-e^{2ikt_0}=-e^{2ik\beta_0}\), where \(\beta_0\)
is any zero of \(P\), since consecutive zeros differ by \(\pi/k\).

For \(m\) measured incidences on distinct unoriented axes this proves
the following rank statement in all dimensions. If the obstacle has
any deficient individual direction \(d\), the joint measured real
radiation rank is at least \(2m-1\). It equals \(2m\) if none of the
axes is \(\mathbb R d\). In fact any real-linear relation in the
radiation map yields an entire real physical quadrature, with its
own smooth Herglotz correction and all its nonzero incident atoms
retained because the measured axes are distinct. Only the single
axis \(\mathbb R d\) can survive and the prescribed ratio leaves at
most one real coefficient degree of freedom there. The opposite
incidence \(-d\) has full individual rank by the antipodal argument,
so a relation supported there is impossible. Thus the joint rank
is exactly \(2m-1\) when the prescribed list includes \(d\), and
exactly \(2m\) otherwise.

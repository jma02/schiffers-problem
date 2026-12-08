# Fixed pockets detected or missed by Schwarz-reflection capacity

Use the [positive-capacity theorem](soft-pocket-schwarz-capacity.md)
at any fixed \(k>0\) in the plane. All exclusions concern a region of
the fluid, not a quadrature-domain assumption on the unknown physical
obstacle.

## 1. Quadrature pockets, and a derivation for rational disk maps

A bounded planar **area quadrature domain for analytic functions**
with regular analytic boundary has a single-valued meromorphic
Schwarz function throughout its interior: it equals \(\bar y\) on
all boundary curves, not just on one component. See
[Bell, Theorem 1.4](https://www.math.purdue.edu/~bell/papers/berg.pdf).
Consequently its Schwarz carrier may be empty and \(b(W)=0\).
**No such fixed domain can be a soft discrepancy pocket for a single
traveling plane wave at any frequency or direction**, including
multiply connected quadrature domains. Attachments are allowed. In fact
every incident *measure* returning to its wall must have no atoms.
This last assertion does not prohibit a smooth incoming density.
For example the unit circle is a quadrature wall and \(J_0(k|x|)\)
vanishes there at its radial roots: its incoming density is uniform.
Two such concentric soft disks really are transparent to that same
coherent field. They are not transparent to a single traveling plane.

For \(W=F(\mathbb D)\) with \(F\) rational and conformal on a
neighbourhood of the closed unit disk, one need not use the general
quadrature-domain theorem. The formula
\[
        S(F(w))=F^*(1/w),\qquad F^*(u)=\overline{F(\bar u)}
                                                               \tag{1}
\]
is meromorphic throughout \(W\), including the centre. For example
\(F(w)=w+\epsilon w^m\), \(m\ge2,\ 0<|\epsilon|<1/m\), is injective
and regular near the closed disk by the chord estimate. Nonelliptical
high-degree polynomial images are covered without determining *any*
of their interior eigenfunctions. This includes resonances of
arbitrary multiplicity, not only the doublets in earlier work.
This is different from a statement about a quadrature *outer
obstacle* with arbitrary strictly buried rivals: their material can
intersect the reflected paths, since the filled outer obstacle is
not a fluid pocket in that case.

There is a direct geometric explanation in this rational example.
Lift an escaping \(z\)-path outside the filled pocket by the inverse
of \(F\) from the real wall, avoiding the finitely many critical values
and going to infinity on the incident growth ray. The escaping lift
satisfies \(|w|>1\), hence its physical mirror \(F(1/\bar w)\) is
inside the pocket. At infinity \(w\) tends to an exterior pole of
\(F\), possibly infinity; the mirror tends to a *fluid* point.
Locally the inverse is a finite Puiseux branch at the pole. On the
tail both logs of the two characteristic source factors have bounded
imaginary parts after continuation, uniformly over sources (the
bounded factor stays in a small source-free disk). The layer is at
most \(C(1+\log|z|)e^{C\sqrt{|z|}}\), whereas the plane grows
exponentially in \(|z|\). The strip proof handles much more than this
elementary finite-branch picture, without presupposing a far sheet.

## 2. Transcendental walls and isolated essential singularities

If \(F\) as above is instead meromorphic on the entire finite plane,
(1) gives a meromorphic \(S\) on \(W\setminus\{F(0)\}\), even if
infinity is an essential singularity or poles accumulate there.
A point has zero planar capacity: a radial cutoff from radii
\(\eta^2\) to \(\eta\), linear in \(\log r\), has energy
\(2\pi/\log(1/\eta)\) and squared \(L^2\) norm \(O(\eta^2)\).
Approximate by smooth cutoffs with slightly wider collars. Thus
these *fixed transcendental* pocket shapes are likewise impossible.
In this application the meromorphic map need not have only finitely
many singular values of its inverse or lift any specific infinite
ray. The same conclusion follows directly whenever a Schwarz
function is meromorphic off any compact set of zero planar capacity.

For instance \(F(w)=w\exp(\epsilon w^3)\), for small nonzero real
\(\epsilon\), embeds the closed disk regularly by \(C^1\) closeness
to the identity there and on a slightly larger disk. Its Schwarz
function has an isolated essential singularity at zero. The wall is
not even an algebraic arc: a polynomial relation would make \(S(y)\)
algebraic locally and, by (1), on the punctured domain, which cannot
have an isolated essential singularity (Puiseux's theorem). These
analytic strictly convex shapes can carry a genuinely double
eigenvalue: the small perturbation commutes with rotation by \(2\pi/3\),
and the isolated two-dimensional real disk dipole cluster keeps its
irreducible rotation action by continuity of the spectral projection.
It cannot split into invariant real lines. Dilation places this
resonance at any requested \(k\). The obstruction here is not the
[full one-sided natural boundary](soft-pocket-shadow.md).

## 3. An exact doublet with positive carrier size and a physical coherent return

Positive \(b(W)\) is **not sufficient** for a physical one-plane-wave
pocket, even at an exact double eigenvalue. In fact there are analytic
strictly convex \(W\) with an exactly double eigenvalue at \(k^2\) and
\(b(W)>0\) for which a finite coherent sum of planes *really is* a
physical pocket field, but **no** single plane at that \(k\) can be.

Set \(k=1\) by dilation and \(q=j_{1,1}\). Start with the two real
entire fields
\[
       B_1=J_1(r)\cos\theta,\qquad B_3=J_3(r)\cos3\theta .
\]
The zero curve of \((B_1+\eta B_3)/\cos\theta\) near \(r=q\) has
radial speed
\(-J_3(q)(-1+2\cos2\theta)/J_1'(q)\); here both constants are nonzero
by the Bessel recurrence and simplicity of the zero. The starting
dipole eigenvalue one is simple in the subspace even in \(x_1\) and
odd in \(x_2\), with mode \(J_1(r)\sin\theta\). Its derivative on
the new domain is nonzero by the Dirichlet Hadamard formula:
\(\int_0^{2\pi}(-1+2\cos2\theta)\sin^2\theta\,d\theta=-2\pi\).
Fix a small \(\eta_0>0\) with the companion eigenvalue on opposite
sides of one at \(\pm\eta_0\); keep the two-dimensional cluster
separated throughout. This is the crossing used in the
[known analytic doublet construction](../Schiffer_Ansh/scratchpad/soft-entire-chamber-doublet.md).

Now approximate **both** \(B_1,B_3\) by finite *periodic* plane sums
\(P_1,P_3\) in arbitrarily high fixed \(C^r\) norms on the closed
disk and a collar of radius \(q\). Use the circle integrals of
\(\cos\alpha\,\sin(x\cdot d_\alpha)\) and
\(-\cos3\alpha\,\sin(x\cdot d_\alpha)\) with probability angular
measure. Use a common sufficiently fine positive Riemann quadrature
with unit vectors having rational Cartesian coordinates, available
densely by the rational parametrisation of the circle. Reflect
first-quadrant nodes in both axes with equal weights. This ensures
odd \(x_1\), even \(x_2\) parity of both sums; their joint periods
include \(2\pi L\mathbb Z^2\) for a common integer denominator \(L\).
The approximants and their angular derivatives converge uniformly on
the collar by quadrature of the differentiated integrals. Select
nodes in at least two nonparallel directions with \(\cos\alpha>1/2\)
in the first quadrant. For \(|\eta|\le\eta_0<1/4\) their combined
angular coefficients cannot cancel, including after collecting the
opposite sine terms.

On the collar, division by \(\cos\theta\) is regular for the finite
sums too: parity supplies a factor \(x_1=r\cos\theta\), and division
preserves convergence with one extra derivative by the integral
Taylor formula. For all \(|\eta|\le\eta_0\) the divided equation
for \(P_1+\eta P_3\) therefore has a strict convex analytic zero
graph close to the corresponding original one. Its undivided mode
keeps one eigenvalue exactly one. Spectral continuity of the simple
companion in its fixed reflection sector preserves the opposite
signs at the endpoints. The intermediate value theorem pins the
other eigenvalue at one for some \(\eta_*\); the full cluster still
has dimension two. This is an exact existence proof; no collocation
residual is taken as an exact eigenvalue.

Let \(P=P_1+\eta_*P_3\). Put the true soft obstacle at a distant
periodic translate of this wall and its filled interior. The entire
incident field \(P\) has zero trace there, so its physical scattered
field is exactly zero. The original \(W\) is a detached pocket for
that actual coherent experiment. The positive-capacity theorem now
gives \(b(W)>0\). If the physical total of a *single* plane for any
background had zero trace on that same \(W\) at \(k=1\), its two
real phases would be independent there by continuation and the
traveling asymptotic. They would span the exact doublet, hence
\(P=\Re(cU_d)\) on \(W\) and throughout the connected exterior.
At infinity this would make a trigonometric polynomial with at least
two distinct incidence axes equal to one sinusoid plus \(o(1)\).
The mean square over expanding disks of a nonzero finite plane sum
tends to the sum of its squared collected coefficients, excluding
that identity.

**A discontinuity relevant to uniqueness:** this last analytic Jordan
wall with \(b(W)>0\) is a limit, in every fixed finite smooth norm,
of walls with \(b=0\). Its interior Riemann map extends conformally
to a slightly larger closed disk by analytic boundary reflection and
compactness. Taylor polynomials converge with all fixed derivatives
and remain injective on a slightly smaller enlarged disk (positive
lower chord bound). Their images have empty carriers by (1). Thus
positivity of this necessary condition is not open in these wall
topologies. The approximants need not preserve the double eigenvalue.
The coherent example does not match any individual plane-wave column.

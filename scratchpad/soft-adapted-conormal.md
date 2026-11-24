# A nonelliptic doublet with an exact conormal-rank certificate

Work in the plane, with sound-soft boundary conditions and a fixed
prescribed \(k>0\). Use \(k=1\) in the example; dilation recovers every
other \(k\). For a proposed smooth Jordan pocket with wall \(X(\alpha)\)
write \(d\mu=d\alpha/(2\pi)\), \(H_f(x)=\int e^{ix\cdot\omega}f\,d\mu\),
\(T_Xf=H_f\circ X\), and
\(\rho_v^X=2\pi|X'|\,\partial_\nu v\circ X\). Let \(E\) be the
complex Dirichlet eigenspace at one, of dimension \(m\).
The [boundary test](soft-pocket-trace-rigidity.md) requires the map
\(v\mapsto T_X\rho_v^X\) to have rank at least two if the traveling
wave of a physical obstacle vanishes on the pocket wall. It must pass
for *every* parametrisation. No second illumination is measured.

## 1. Make a chart that detects the known forbidden mode

Let \(q=j_{1,1}\). Use the [pinned doublet construction of Ansh Desai,
section 2](../Schiffer_Ansh/scratchpad/soft-entire-chamber-doublet.md)
with radial speed \(h(\theta)=\cos4\theta\), in length units for which
the original disk has radius \(q\). Explicitly put
\[
 V=J_1(r)\cos\theta+tH+\eta J_3(r)\cos3\theta,\qquad
 H=-\tfrac12 J_1'(q)
       \left[\frac{J_3(r)}{J_3(q)}\cos3\theta+
             \frac{J_5(r)}{J_5(q)}\cos5\theta\right].
\]
The real analytic zero graph \(r=R(\theta)\) is obtained by dividing
by \(\cos\theta\) near \(r=q\), including at its two zeros. The
nonzero radial derivative of the divided equation gives a strictly
convex curve close to the circle. The other disk dipole
\(J_1(r)\sin\theta\) is simple in its opposite reflection sector.
The \(\eta\)-normal speed is
\(-J_3(q)(-1+2\cos2\theta)/J_1'(q)\), whose pairing with
\(\sin^2\theta\) is nonzero; the \(t\)-speed \(h\) has zero pairing.
Hadamard's formula and the implicit function theorem thus pin this
second eigenvalue at one with \(\eta(t)=O(t^2)\). Spectral continuity
of the isolated dipole cluster excludes a third mode. The graph
\(R=q+t\cos4\theta+O(t^2)\) has both coordinate mirrors and centre
zero. It is not an ellipse for small nonzero \(t\): \(R^{-2}\) has a
nonzero fourth harmonic, impossible on a centred ellipse. This is an
existing radiatively excluded geometry; the new issue is whether
the **conormal matrix itself** certifies the exclusion.

Write \(V=\sum_{n=1,3,5} a_n J_n(r)\cos n\theta\). Its smooth,
real, signed angular density
\[
                  f(\alpha)=\sum_n (-1)^{(n-1)/2}a_n\cos n\alpha
\]
has \(H_f=iV\). Here
\(\int e^{ir\cos(\theta-\alpha)}\cos(n\alpha)d\mu
=i^nJ_n(r)\cos n\theta\). Let \(X_0=R(\theta)(\cos\theta,\sin\theta)\)
and \(c=-\rho_V^{X_0}\). At small \(t\), both \(c\) and \(f\) are
positive on the right semicircle and negative on the left, with
simple zeros at its endpoints. Indeed both have the reflection
parities of \(\cos\theta\); division by \(\cos\theta\) leaves functions
uniformly close to positive constants (at the disk \(J_1'(q)<0\)).
Both are antipodally odd, so the two signed lobe masses sum to zero.

Choose the positive constant \(b=\int_{\rm right}c/\int_{\rm right}f\).
There is a unique increasing parametrisation \(\theta=\phi(\alpha)\)
fixing the two endpoints and satisfying
\[
                        c(\phi(\alpha))\phi'(\alpha)=b f(\alpha).
                                                                    \tag{1}
\]
Integrate from a common endpoint on each lobe and invert the strictly
monotone primitives. Their critical values agree there by the mass
choice and oddness. At a joining endpoint both primitives, after
subtracting their common extremal value and choosing the sign, have
double zeros with positive quadratic coefficients. Their **signed**
analytic square roots are local coordinates with nonzero derivative.
Equating them gives the same analytic orientation-preserving graph
on both sides; hence the resulting circle map is an analytic
diffeomorphism, not a singular transport. For \(X=X_0\circ\phi\),
\(\rho_V^X=-bf\). Consequently \(T_X\rho_V^X=-biV\circ X=0\)
exactly. The conormal map has rank **at most one** on this exact
nonelliptic doublet, so one prescribed plane wave cannot carry it as
a pocket. [Full operator normality](soft-pocket-trace-rigidity.md) is
not involved and is impossible on this curve. We do not infer that the
other mode fails to extend.

## 2. On the same wall a generic parametrisation conceals the certificate

This holds for every smooth sphere-parametrised Dirichlet pocket in
\(N\ge2\). For fixed origin let \(K=\{f\in L^2:H_f|_{\partial W}=0\}\).
It is independent of the chart and \(\dim K\le m\): the restriction
\(f\mapsto H_f|_W\) is injective by continuation and Fourier uniqueness.
Let \(F\) be the \(m\)-dimensional span of the conormal densities in
a fixed chart. They are smooth, and independent by boundary Cauchy
uniqueness. Under a change of chart \(\phi\), \(F\) is pulled back as
densities, \(P_\phi f=(f\circ\phi)J_\phi\). Rank defect equals
\(\dim(P_\phi F\cap K)\), where ``defect'' means nullity. In particular
changing the chart cannot manufacture a returning \(L^2\) density
when \(K=0\).

Full conormal rank \(m\) is **open and dense** among smooth charts
(open for \(C^1\) convergence of diffeomorphisms). To prove density
start at any chart. Replace \(K\) in the intersection by
\(K_s=K\cap C^\infty\), of dimension \(h_s\). Choose \(h_s\) points
with nonsingular evaluation matrix for a basis of \(K_s\), then \(m\)
*other* points with nonsingular evaluation matrix for a basis of \(F\).
Linear independence of continuous functions permits this choice:
evaluation functionals span the dual even after finitely many points
are omitted. Use a small flow fixing all marks with Jacobian \(e^u\)
at the \(F\)-marks and 1 at the \(K_s\)-marks. For example a vector
field supported near the \(F\)-marks, zero there with divergence one,
has this flow. It can alternatively be chosen real analytic on the
sphere: at each \(F\)-mark \(p\), multiply the spherical gradient of
\(1-\omega\cdot p\) by \(\prod_{z\ne p}(1-\omega\cdot z)^2\) over the
other marks, normalise its divergence at \(p\) to one and sum.
The combined evaluation determinant of \(P_\phi F,K_s\) is a polynomial
in \(e^u\), of degree \(m\) with nonzero top coefficient (the two
nonsingular diagonal blocks). Arbitrarily small \(u\) make it
nonzero. Openness follows by continuity of the pullbacks of a
finite basis in \(L^2\) and closedness of the actual finite-dimensional
\(K\). Thus analytic charts arbitrarily close to (1) give full rank
on the *same* forbidden doublet.

## 3. A fixed chart has at most \(m\dim K\) bad origins, counting nullities

Changing the origin to \(y\) instead multiplies incident densities by
\(\chi_{-y}(\omega)=e^{-ik y\cdot\omega}\) before the fixed trace map.
The conormal span \(F\) is unchanged. In every dimension \(N\ge2\),
\[
             \sum_{y\in\mathbb R^N}\dim(\chi_{-y} F\cap K)
                        \ \le\ (\dim F)(\dim K).                    \tag{2}
\]
This bound requires no angular analyticity of \(F\) or \(K\). It
also applies to any two finite-dimensional subspaces of angular
\(L^2\), independently of scattering. It is sharp for abstract spaces:
choose character bases at two finite sets of points with all pairwise
differences distinct. Those differences give one-dimensional overlaps.

Proof: take any finite list of shifts and let \(\Gamma\subset\mathbb R^N\)
be the additive group they generate. Finite sums of its characters have
unique coefficients. Indeed a vanishing sum on an open sphere patch
is zero everywhere by analyticity; it is the far field (up to a common
constant and choice of sign) of outgoing monopoles at distinct real
points. Rellich, continuation in punctured space and the nonremovable
singularities force each coefficient to be zero. A nonzero sum thus
vanishes only on a measure-zero subset of the sphere. The character
polynomial algebra has a fraction field acting by multiplication on
measurable functions modulo almost-everywhere equality. It need not
preserve \(L^2\); pass to the measurable space **before** dividing.

Choose a basis of the span of \(F+K\) *over this fraction field* and
clear one common denominator in the coordinate vectors of fixed
complex bases for \(F,K\). They are now vectors of finite character
polynomials. Order their exponents by a real linear functional
injective on the countable \(\Gamma\) (avoid countably many hyperplanes),
breaking ties by vector coordinate. The last nonzero
(exponent, coordinate) of a vector is its pivot. In any finite complex
span here the set of possible pivots has cardinality its complex
dimension, by ordinary row reduction on the finite union of supports.
Multiplication by \(\chi_{-y}\) subtracts \(y\) from the exponent of
the pivot, without changing its coordinate. The denominator used in
both representations is the same. Each pivot in \(\chi_{-y}F\cap K\)
therefore pairs a pivot of \(F\) with one of \(K\), and that pair
specifies \(y\) uniquely. Summing gives (2) on the finite list and
hence on all shifts. At a doublet there are at most four defective
origins for any one chart. This is not a bound on the number of
physical rivals or on the number of different parametrisations.

**Worked:** transporting the signed conormal, not merely the arclength,
gives an exact nonconfocal null vector. **What failed:** random chart
or origin searches cannot be expected to find it: full rank is generic
in the chart and all but finitely many origins have full rank in
each fixed chart. Rank two is not evidence that a pocket is physical.

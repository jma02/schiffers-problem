# Keeping whole hard boundary components, not just their rough points

Fix any nonempty sound-hard reference \(D\), \(k>0\), \(N\ge2\).
For almost every choice of its first \(N-1\) directions and then almost
every choice of the last direction, every admissible hard obstacle
matching the \(N\) full patterns is contained in \(D\) and has **every
boundary component of \(D\) that contains even one nonanalytic point
as an entire boundary component of its own**. In particular:

- If **no boundary component of \(D\) is globally real analytic**,
  these \(N\) plane waves identify \(D\) against **all** admissible
  hard rivals. An otherwise analytic component may have just one
  nonanalytic point. No bound on size, number of components or topology
  and no open set of roughness are assumed.
- For **any** \(D\), a surviving strict rival must change a globally
  analytic component of \(D\) and have a non-globally-analytic
  component not equal to any component of \(D\). The latter conclusion
  uses an additional countable exclusion in the choice of the **same**
  last direction, not another wave.

This is a fixed-reference statement, not a residual subset of a shape
space. The direction exceptions may depend on the reference. It need
not decide a prescribed tuple or inward alternatives for an analytic ball.

A concrete example at *any* size and frequency: let the radial graph
of a connected hard obstacle have radius
\[
 a\{1+\epsilon(2+\textstyle\sum_{j=1}^{N-1}2^{-j}\omega_j^2)
                  h(1-\omega_N)\},\qquad
 h(t)=e^{-1/t}\ (t>0),\quad h(0)=0,\quad a,\epsilon>0 .
\]
It is smooth and analytic away from the north pole. At the north pole
the perturbation is flat but not locally zero; radial projection is an
analytic coordinate change there if the wall is analytic, so the wall
really is nonanalytic at that point. Thus almost every \(N\)-wave
experiment identifies this particular obstacle against every hard
competitor. A theorem requiring no open analytic patch would say
nothing about it.

## 1. The rank failure set is too small to separate the wall

Write \(\Gamma=\partial D\). By the [boundary point probe](incidence-continuation.md),
for every \((p,e)\) in the unit tangent bundle of \(\Gamma\),
\[
            f(p,e,d)= e\cdot\nabla u_D(p,d)
\]
is analytic and **not identically zero** on the incident sphere. Angular
derivatives of every fixed order are locally \(C^{0,\alpha}\) in
\((p,e)\), for each \(\alpha<1\), uniformly over compact angular
charts. Indeed they are total fields with differentiated incident data;
use the fixed Neumann solver and local \(W^{2,s}\) estimates up to the
\(C^2\) boundary for finite \(s>N/(1-\alpha)\). The unit tangent
bundle has \(C^1\) charts of real dimension \(b=2N-3\).

For \(m\) directions look at the simultaneous zeros over this bundle
of the \(m\) copies of \(f\). At a zero of each copy at least one
real or imaginary angular derivative of finite order is nonzero.
Stratify by the first such order and choices of components,
multiindices and coordinate directions. On each stratum a derivative
of one lower order vanishes and has nonzero derivative in a selected
angle coordinate. A countable cover by small product charts suffices.
In each chart the zero stratum lies in a graph of that selected
coordinate over all the other coordinates and \((p,e)\): monotonicity
and opposite end signs give a unique local implicit root. The graph
function is Lipschitz in the other angles and \(C^{0,\alpha}\) in
\((p,e)\), by the derivative lower bound and the preceding uniform
estimates. Only the *stratum*, not all nearby zeros of \(f\), must
belong to this lower-derivative graph. Each copy uses its own angles.
Thus the simultaneous set has Hausdorff dimension at most
\((b+m(N-2))/\alpha\), hence at most \(b+m(N-2)\) by taking
\(\alpha\uparrow1\).

Slice by the \(m(N-1)\) direction variables and project the slice to
\(\Gamma\). For almost every tuple the closed set \(S\subset\Gamma\)
where the measured real and imaginary tangential gradients fail to
span \(T_p\Gamma\) has
\[
                         \dim_H S\le 2N-3-m .
\]
If the right side is negative the slice is empty almost surely.
For the usual slicing upper bound, cover the simultaneous set by balls
of radii \(\delta_i\to0\) with sum of \(\delta_i^{s+m(N-1)}\) tending
to zero for \(s>2N-3-m,\ s>0\). The projected direction volume of
each ball is \(O(\delta_i^{m(N-1)})\); integration bounds the expected
\(s\)-dimensional slice cover and a summable subsequence gives the
claim. In the negative case the projection itself is null. These
incidence sets are measurable; in particular the simultaneous zero
set in the compact unit tangent bundle times the product of spheres
is closed. For \(m=N\), \(S\) is empty in the plane and in higher
dimensions has dimension at most \(N-3<N-2\).

On each component with a nonanalytic point fix one such point **in
advance**. It may be the only one, and the dimension estimate alone
does not put it outside \(S\). The all-angle probe at this fixed point
supplies \(N-1\) independent real tangent gradients for some directions
and choices of real/imaginary part. The determinant of those components
is not identically zero in the direction tuple. Thus each chosen point
is outside \(S\) almost surely, simultaneously for this finite list.

## 2. Contact propagates where the measured gradients span

Take the preceding almost-everywhere properties in sections (Fubini).
The first \(N-1\) directions are linearly independent almost surely.
For each such fixed prefix also avoid the null set of last directions
in [outer recovery](outer-recovery.md). Its role is essential:
\(\bar D'\subset\bar D\) for **every** matching \(D'\), so \(E_D\) is
the whole common exterior; the fields agree there and their gradients
agree on \(\partial D\) from that side. In stating the result in iterated
form we need no measurable choice of a list of probes over the prefix.

At a chosen nonanalytic point \(p\notin S\), if \(p\in E_{D'}\) the
rival supplies analytic extensions of the measured fields through
\(p\). Their real gradients are tangent to \(\Gamma\) by comparison
and span at \(p\). Successive analytic local flows on \(\Gamma\) give
an analytic patch through \(p\), impossible. Thus \(p\in\partial D'\);
it cannot be interior to the smaller body. No generic extra assumption
on the incidence for the [single-wave barrier](incidence-continuation.md)
is needed in this multi-wave argument.

On the component in question, the contact set \(\Gamma\cap\partial D'\)
is closed. It is **relatively open off \(S\)**. To see this at a
contact \(x\notin S\), choose \(N-1\) measured real gradients forming
a tangent basis on a wall patch about \(x\). Use fields of the *smaller*
obstacle, extended with the uniqueness modulus in step 3. They have
the same values on the larger wall from \(E_D\) and are tangent to
the smaller wall by its own Neumann condition. Nesting makes the
two smooth walls tangent at contact. A short smooth path in the
larger patch starting at \(x\) is an integral curve of a time-dependent
linear combination of these fields: express its velocity in this basis
along the path, with continuous bounded coefficients. With those **same**
time functions, the ODE has a local solution on the smaller wall by
Peano existence in a wall chart. Ambient ODE uniqueness forces the two
paths to coincide. Continuing at each later contact (and using closedness)
keeps the whole short path on the smaller wall. This shows openness.

The complement of \(S\) in the component is dense and path connected.
In a convex boundary coordinate ball of dimension \(a=N-1\), the
directions from a point outside \(S\) towards \(S\) have zero
\((a-1)\)-area: project radially on countably many annuli and use
\(\dim_H S<a-1\). For any two points off \(S\) a third point in the
ball can therefore be chosen so neither joining segment hits \(S\).
Connect overlapping charts through their dense complements. For
\(N=2\) simply use \(S=\varnothing\). The relatively open-and-closed
contact set off \(S\) contains the anchor, so it fills the component
off \(S\), then all of it by closure. A compact connected embedded wall
contained in another embedded wall of the same dimension is open and
closed in that component, hence **equals** it. The bounded side of
each preserved component cannot harbor an inward difference: the
connected exterior of the smaller obstacle cannot cross this complete
wall from infinity (Jordan-Brouwer separation). If all reference
components are preserved, \(\partial D\subset\bar D'\); the connected
exterior of \(D'\) cannot reach any interior point of \(D\) from
infinity. Regular openness and containment now give \(D'=D\).

## 3. The regularity needed for uniqueness of the boundary flows

Merely \(C^{0,\alpha}\) gradients would **not** justify ODE uniqueness.
Here the gradients of a homogeneous Neumann Helmholtz solution on a
\(C^2\) wall have local ambient extensions with modulus
\(C\delta(1+|\log\delta|)\). The following local proof keeps the PDF's
regularity instead of imposing \(C^{2,\alpha}\) on all the rivals.

Write the wall as \(x_N=g(y)\) and let \(n(y)\) be its unit normal
pointing into the exterior, locally Lipschitz. The chart
\[
 \Phi(y,t)=(y,g(y))+t(\eta_{|t|}*n)(y)
\]
for a smooth scaled mollifier is \(C^{1,1}\) and locally invertible
on a smaller two-sided neighborhood. Indeed first derivatives of the
mollified normal in \(y,t\) are bounded by its Lipschitz norm and
second derivatives are \(O(1/|t|)\) by cancellation. Multiplication by
\(t\) gives bounded second derivatives of \(\Phi\) and its first
derivatives converge to the tangent columns and the **actual** normal
on the interface. The pullback solution has \(\partial_t v=0\) there.
Extend \(v\) evenly: it is locally \(W^{2,s}\) for all finite \(s\)
on each side by Neumann regularity and composition, and across the
interface since the first traces match. The transformed divergence
matrix \(A=|\det D\Phi|(D\Phi)^{-1}(D\Phi)^{-T}\) is Lipschitz;
its mixed terminal entries are zero at \(t=0\) by the orthogonality
just proved. Reflect those entries oddly and the others evenly. The
result is a Lipschitz uniformly elliptic matrix; the bounded mass term
is reflected evenly. The weak equation persists by the zero flux.

For a compact cutoff \(V\) of the reflected solution it follows that
\(A:D^2 V=f\) with bounded compactly supported \(f\); the first
derivatives of \(V\) are bounded. Freeze \(A_0=A(x)\) at one of two
nearby points \(x,x'\), \(|x-x'|=\delta\), and use the
constant-coefficient fundamental solution on
\(A_0:D^2V=f+(A_0-A):D^2V\). The difference of its gradient kernels
at \(x,x'\) is \(O(\delta |z-x|^{-N})\) for \(|z-x|>2\delta\);
each kernel itself is \(O(|z-x|^{1-N})\) or its translate. For \(f\)
the near and far integrals give \(O(\delta(1+|\log\delta|))\). The
second source has the extra factor \(O(|z-x|)\). Using
\(D^2V\in L^s,\ s>N\), its near contribution is \(O(\delta^{2-N/s})\)
and its far contribution is \(O(\delta)\), since
\(|z-x|^{1-N}\in L^{s/(s-1)}\) on the bounded support. This proves
the modulus, also after the inverse \(C^{1,1}\) chart. Because
\(\int_{0+}d\delta/[\delta(1+|\log\delta|)]=\infty\), Osgood
uniqueness applies to the time-dependent combinations in step 2.

## 4. Counting globally analytic walls without counting all hard obstacles

For any fixed set of \(N-1\) linearly independent first directions and
attainable hard data, there are **at most countably many entire globally
analytic boundary components**, across *all* their realizations. The
tuple of exterior germs at infinity is common. The analytic determinant
\(H=\det(\Re Z_1,\ldots,\Re Z_{N-1},\Im Z_1)\) from
[outer recovery](outer-recovery.md) is nonidentically zero by its
outgoing asymptotic (\(Z_j=\nabla u_j/(ik e^{ikx\cdot d_j})\)).
Continue the tuple on all successful rational ball chains from beyond
an enclosing sphere of a reference, allowing arbitrarily distant starts.
There are only countably many resulting ball germs, and \(H\) cannot
continue to an identically zero germ by the identity theorem backwards.

Every globally analytic boundary component of any realizing obstacle
has a patch across which its own fields extend by analytic boundary
regularity. On that patch \(H=0\). On a terminal ball for such an
extension list a countable graph atlas of regular zeros of all Cartesian
derivatives of \(H\), with a countable basis of smaller graph patches.
At a point of minimum vanishing order on the wall a derivative one
short is regular and vanishes on the wall patch, so the component
contains a listed subpatch. **Two compact connected embedded real
analytic hypersurfaces containing the same open subpatch coincide.**
The local agreement set is open; at any limit of that set compactness
gives a common point and continuity gives a common tangent plane.
Both surfaces are analytic graphs there over that plane; the identity
theorem gives agreement across the limit point. Connectedness and
compactness finish the argument on both surfaces. No claim about
continuing a *merely* \(C^2\) wall from a subpatch is made.

For a fixed prefix and fixed reference, consider the candidates all of
whose non-globally-analytic boundary components are among the finitely
many components of \(\partial D\). This is a countable list: all other
components belong to the countable analytic list and each candidate
uses a finite subset. Even before requiring connected exterior, a
specified finite set of embedded separating compact hypersurfaces gives
only finitely many possible choices of interior sides (equivalently,
membership toggles at each smooth wall starting from outside).
For each distinct listed candidate, some observation angle gives a
nonidentically zero analytic far-field difference in incidence, by
the all-incidence uniqueness theorem. Avoid these countably many
null sets in the last direction. This excludes every listed candidate
other than \(D\) without having to count candidates having **new**
non-globally-analytic walls. Together with step 2 this proves both
assertions at the start.

**Worked:** at a fixed arbitrary reference the rank-drop set for \(N\)
waves cannot separate a boundary component. A single protected point
then preserves a whole component. The [sphere control](incidence_barriers.py)
uses the true hard-sphere partial-wave trace, whose gradient is a scalar
times the tangential projection of \(d\). At \(ka=0.8\), two coordinate
incidences lose tangent rank on the whole equator; three coordinate
incidences give a sampled second singular value at least 1.2026.
**What failed:** mere continuity with a sub-Lipschitz power modulus
does not give flow uniqueness, and a countable list of analytic
components does not count all \(C^2\) rivals. A globally analytic
reference component may be replaced by a non-globally-analytic inward
wall. That possibility is not excluded.

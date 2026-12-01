# A sign-change bound on the number of connected candidates

Fix one three-dimensional sound-soft experiment with incident plane \(e^{iks}\), \(k>0\). Suppose its **full complex** far field has a line-measure representation along the incident axis. Use coordinates \(x=o+sd+y\), \(y\perp d\), dividing the whole field by the incident phase at \(o\). In these coordinates the scattered determination and its far field are
\[
 w(x)=\int_{[a,b]}\frac{e^{ik|x-o-td|}}{|x-o-td|}\,d\sigma(t),
 \qquad F(\theta)=\int_{[a,b]} e^{-ikt\,\theta\cdot d}\,d\sigma(t).
\]
Here \(F\) uses the origin \(o\) and the same incident normalization. Any Green kernel constant is absorbed into the finite complex measure \(\sigma\); take \(a,b\) to be its actual support extrema. The prescribed angular pattern determines this measure uniquely on a specified line by the one-variable Fourier transform and analyticity. The [line-carrier result](../../Schiffer_Ansh/scratchpad/focal-line-measured-solid-core.md) also treats recovery of the line and exhibits genuine examples with a complex focal density.

Form the real signed measure
\[
                       d\nu(t)=\Im(e^{-ikt}\,d\sigma(t)).
\]
For any real polynomial \(q\) of degree \(r\) such that \(q\,d\nu\) is nonnegative and nonzero, **there are at most \(r\) distinct downstream wall components among all candidates and at most \(r\) connected candidates**. Here the downstream wall component of \(K\) means the whole material component at its last occupied point on the directed axis. With \(r\) ordinary changes of sign one can take the polynomial with roots at the transition points and choose its overall sign, provided it leaves nonzero mass. The statement makes no restriction on the number of components of the other candidates.

In particular, if \(\nu\) changes sign once in this sense, all candidates share the downstream material component. A connected reference with these data has **no strictly buried rival**, at any frequency. Any remaining rival consists of that reference together with additional disjoint components. If the reference has no bounded chamber of nonzero total field in its exterior, the [exterior containment argument](128-wall-clearance.md) excludes those additions and the complete one-wave list has length one.

The same one-component result holds if *any* constant real projection of \(e^{-ikt}d\sigma\) is nonnegative and nonzero. Its imaginary projection may change sign arbitrarily often. More generally, if such a projection changes sign \(r\) times, at most \(r+1\) connected candidates are possible. All these bounds can be tested on the same measured column.

## Why a sign change counts a whole wall

The support of \(\sigma\) is contained in every candidate. Indeed the represented potential is locally integrable through the line, agrees with the physical scattered field in the candidate exterior off the line by continuation, and a line has volume zero. On a free ball the two therefore agree as distributions, forcing the measure there to vanish. In particular the axial point at \(b\) belongs to every candidate. All candidates are invariant under rotations about the axis: rotating a candidate preserves both the incidence and its computed angular pattern, and a connected rotation group acts continuously on the finite list. The last occupied axial point \(s_K\ge b\) is a wall point, its outward normal is \(d\), and its outgoing open axial half-ray is fluid.

For \(s>s_K\), the exact outgoing kernel simplifies on that ray to give
\[
               e^{-iks}U(o+sd)=1+\int_{[a,b]}
                                    \frac{e^{-ikt}\,d\sigma(t)}{s-t}.
\]
The imaginary part is the Stieltjes transform \(T(s)=\int d\nu(t)/(s-t)\). Thus \(T(s_K)=0\) for \(s_K>b\), and \(T(b+)=0\) when \(s_K=b\). This endpoint is relevant for a density tapering to zero at the wall. When a polynomial \(q\) as above exists, \(\nu\) has fixed sign on some interval \((b-\epsilon,b)\). A finite right limit gives \(\nu(\{b\})=0\), by multiplying \(T(s)\) by \(s-b\) and using dominated convergence. Monotone convergence for that fixed-sign tail then gives \(\int |d\nu|/(b-t)<\infty\), so the endpoint is an ordinary integral constraint too.

Suppose there were \(r+1\) distinct possible positions \(s_1,\dots,s_{r+1}\). The real rational function
\[
                         \frac{q(t)}{\prod_{j=1}^{r+1}(s_j-t)}
\]
has a partial fraction expansion in \(1/(s_j-t)\). Its integral against \(d\nu\) vanishes by the preceding constraints, whereas it is strictly positive by the choice of \(q\) and positivity of the denominator for \(t<b\). When no \(s_j=b\), the denominator is also positive at \(b\). When one \(s_j=b\), the endpoint argument justifies every integral. This proves the count of positions.

If two candidates have the same position, the region just above both tangent walls belongs to their unbounded common exterior: it connects locally to the shared downstream free ray. The same-side [wall contact theorem](../../Schiffer_Ansh/scratchpad/cusp.md) identifies their entire connected wall components, including at a critical zero or a nonanalytic endpoint. With connected exterior each such outer wall fixes its whole material component by separation. A connected candidate is determined by that component.

For the general projection put \(d\nu_c=\Re(c e^{-ikt}d\sigma)\), \(|c|=1\). Its transform equals the same constant \(-\Re c\) at every possible downstream position. If \(q\,d\nu_c\) is nonnegative and nonzero with \(\deg q=r\), take \(r+2\) purported positions. The partial fractions of \(q(t)/\prod_{j=1}^{r+2}(s_j-t)\) now have coefficients summing to zero, by decay at infinity of order at least two. Thus their integral again vanishes, contradicting strict positivity. The endpoint treatment is unchanged. For \(r=0\) this is simply strict monotonicity of the transform of a positive measure on the downstream ray. More sharply, for degree \(r\) with leading coefficient \(q_r\), the \(r+1\)-position test has coefficient sum \((-1)^r q_r\). If \(-(\Re c)(-1)^r q_r\le0\), even \(r+1\) positions are impossible. The purely imaginary projection is a case of this refinement.

There is a quantitative bound even without counting sign changes. In the stated outgoing convention the optical theorem gives \(\nu([a,b])=\Im F(d)=k\|F\|_2^2/(4\pi)>0\). For \(s_K>b\), bounding \(1/(s_K-t)\) above and below in the equality of its positive and negative integrals gives
\[
                 0\le s_K-b\le(b-a)\frac{\nu^-([a,b])}{\Im F(d)}.
\]
The same bound is immediate at \(s_K=b\). For one sign change the positive mass has to be upstream of the negative mass. In the reverse ordering the increasing weight \(1/(s_K-t)\) would leave a strictly positive integral. A sign-definite \(\nu\) is already impossible: its total mass is strictly positive and along the whole downstream ray its transform is bounded below by \(\nu([a,b])/(s-a)\), in contradiction with the boundary limit. This applies to arbitrary finite measures without a nonzero lower bound on their density.

## A further exclusion for a constant demodulated source phase

No genuine column as above can have \(e^{-ikt}d\sigma(t)\) equal to a constant complex multiple of a real signed measure. This allows arbitrary sign changes in that real measure. Indeed on the downstream fluid ray the numbers \(e^{-iks}w(o+sd)\) would all lie on one fixed real line through zero in \(\mathbb C\). Their limit at the wall is \(-1\), so that line has to be real. Its total demodulated imaginary mass would then vanish, contrary to the strictly positive optical theorem. In three dimensions the same argument rules out a constant-phase demodulated downstream scattered trace for any axially symmetric candidate hitting the axis: the forward far-field value is the limit of \(s e^{-iks}w(o+sd)\), hence real if this line is real. In particular this excludes the coherent single-segment scalar-source control of [the axial derivative test](136-forced-segments.md) for axial incidence in three dimensions. A pure outgoing source model can satisfy the local differential test without being a sound-soft wall.

The positive optical mass alone cannot bound the number of possible wall positions. For a check on the interpolation step, the signed masses \(6,-6,1\) at \(0,1,2\) have transform \((s-3)(s-4)/(s(s-1)(s-2))\), with two changes of sign and two downstream roots. This is a transform test; a candidate also needs the full complex zero trace on a closed wall. For general measured patterns a line representation need not exist. Even for a true line carrier, a density with many changes of sign or additional disconnected components can leave more than one candidate.

## A physical column with exactly one sign change

Take a fixed prolate spheroid of focal length \(f>0\), polar axis \(d\), and prolate coordinate \(\xi=\xi_0>1\). Use the centered normalization above. Its outgoing scattered field has a complex focal-line density \(\sigma_k(t)\), \(-f\le t\le f\), for an actual axial traveling plane. At sufficiently small positive \(k\), the density of \(\nu\) is strictly decreasing and has exactly one zero. Thus the single-change bound is attained as a list bound on actual data. Low-frequency uniqueness for this example is already known.

Write \(Q_0=\tfrac12\log((\xi_0+1)/(\xi_0-1))\) and \(Q_1=\xi_0 Q_0-1\). The modal construction gives holomorphic dependence of \(\sigma_k\) near zero in \(C^1[-f,f]\). To check the strengthening from the recorded \(C^0\) version, its exponentially bounded radial transfer multiplies wall coefficients decaying faster than any fixed exponential in the angular degree. One \(\eta=t/f\) derivative of a regular angular eigenfunction has at most polynomial growth in that degree. Indeed uniform higher spherical Sobolev bounds follow from the spherical elliptic eigenvalue equation with uniformly bounded smooth perturbation. Near either pole the polar angular derivative vanishes there by symmetry, so division by \(\sin\vartheta\) to form \(\partial_\eta\) is bounded by a constant times the second angular derivative. The same locally normally convergent series thus works in \(C^1\). [Focal-line construction and small-frequency estimates](../../Schiffer_Ansh/scratchpad/focal-line-measured-solid-core.md)

On the spheroid set \(s=f\xi_0\eta\). The Newtonian potentials of line densities \(1,t\) on \([-f,f]\) have wall values \(2Q_0,\,2f\eta Q_1\), respectively. For the second identity, integrate \((t-s)/|x-td|=\partial_t |x-td|\). Expanding the incident wave and the three-dimensional outgoing kernel through first order therefore gives
\[
 \sigma_k(t)=A+ik(C+Dt)+O_{C^1}(k^2),\qquad
 A=-\frac1{2Q_0},\quad C=\frac{f}{2Q_0^2},\quad D=-\frac{\xi_0}{2Q_1}.
\]
These coefficients cancel the two orders of the trace on the entire wall. Uniqueness of the static line density follows from exterior Dirichlet uniqueness, continuation off the segment, local integrability and the distributional source. Multiplication by \(e^{-ikt}\) now gives
\[
      k^{-1}\Im(e^{-ikt}\sigma_k(t))
        =\frac{f}{2Q_0^2}-\frac{t}{2Q_0Q_1}+O_{C^1}(k).
\]
The limiting affine function has negative slope and a simple zero at \(t=fQ_1/Q_0\), strictly between \(0\) and \(f\). Here \(1/\xi_0<Q_0<1/(\xi_0-1)\), by its integral as the average of \(1/(\xi_0-\eta)\) on \([-1,1]\). The asserted single sign change follows on the whole closed focal segment.

As a numerical check take \(f=1,\ \xi_0=1.3\). Fit a complex Legendre density to cancel the axial incidence at 82 Gauss–Legendre wall coordinates, using 240-point Gauss–Legendre quadrature on the line. At degrees 18 and 26, sampling the demodulated imaginary density on 1001 equally spaced points gave one transition at \(k=0.05\) in \(0.318\le t\le0.320\), and one at \(k=1\) in \(0.230\le t\le0.232\). At \(k=2\) both fits gave two transitions. At \(k=8\) the two fits disagreed on their number even though the degree-26 residual on 141 independent wall nodes was below \(4\times10^{-11}\). A small wall residual alone does not certify signs of the inferred line density. The small-frequency statement above uses the analytic calculation.

## What can be counted along a ray without a line source or symmetry?

In any dimension take a point \(z\) and an oriented straight ray from the far exterior toward \(z\). Restrict the **total** measured exterior germ to that ray and continue the one-variable real analytic function inward until \(z\) or its first failure of analytic continuation. Count distinct positions at which both real phases vanish. Include the last point once if the trace tends to zero there from the known side. Call the count \(N(z,e)\), allowing infinity. A nonzero incident modulus at infinity precludes an identically zero initial ray trace. Only a one-variable continuation is required.

If there is a strictly nested chain \(K_1\Subset K_2^\circ\Subset\cdots\Subset K_m^\circ\) of matching solids with \(z\in K_1\), then \(N(z,e)\ge m\) on **every** such ray. Indeed the exterior of \(K_1\) supplies the incoming ray trace up to its first contact. The respective first contacts with all the larger solids occur in strict order beforehand. Up to each contact the corresponding native trace agrees with the same measured one-variable germ, and at that contact its limit is zero. For a verified connected host \(W\) this gives a data-only necessary enclosure for every strictly buried rival:
\[
 K\ \subset\ \{z\in W^\circ:\ N(z,e)\ge2\text{ for every unit }e\}.
\]
Each ray with fewer than two zeros excludes its endpoint \(z\) for *all* such rivals. Any computable covering region for the remaining set may be used, for example, in the [small-capacity test](../../Schiffer_Ansh/scratchpad/capacitary-far-pattern.md). Extra axial zeros in a continued field are possible and can be tested individually.

There is also a bound for **incomparable connected candidates** containing a specified common interior point \(z\). For almost every direction of the mathematical ray, all their first contacts are transverse, with nonzero derivative of a fixed ordinary real phase along the ray. Hence their number is at most the number of *distinct simple complex zeros* on that continuation, with one additional terminal position only if the trace has zero limit and nonzero limiting first derivative there. In particular, a single qualifying position forces one common exposed wall component for every candidate containing \(z\), including disconnected ones. The incident plane is fixed throughout.

For transversality, project each candidate wall radially from \(z\); grazing rays are critical values. The points where a given nontrivial real phase has zero conormal also project to an angular null set. Indeed apply the [Kenig–Zhao boundary singular set estimate](https://doi.org/10.1007/s00205-022-01771-7) to its harmonic lift \(e^{k\tau}u(x)\). The singular set in \(n+1\) dimensions contains the product of the critical wall set with an interval, so the latter has zero \((n-1)\)-dimensional measure, also after radial projection from the interior point. The real phase is nontrivial by the traveling incidence. A finite union over the physical list still has measure zero. At a common first contact on a remaining ray there is an open fluid cone about the outward ray in the unbounded joint exterior. The two gradients agree there up to the contact and are nonzero, forcing equal tangent planes; the outward ray fixes their orientation. Wall contact propagation identifies the whole material component. This last count only applies to solids which contain the point. Neither the existence of a common interior point for the entire list nor a universal one-zero ray is asserted.

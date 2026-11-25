# Squeezed spheres with a segment of star centers in three dimensions

Let \(n\ge2\) and \(0<b<R\). Let \(K\subset\overline B_b(0)\) be a smooth compact sound-soft solid. Suppose either of the following holds.

* The star kernel of \(K\) contains an \((n-2)\)-dimensional Euclidean disk of radius \(s>0\). Its affine plane and center may vary. In dimension two this requires just one star center and \(s\) is immaterial.
* For \(n\ge3\), \(K\) is star-shaped and is a solid of revolution about a line. The line may vary and the incidence may have any angle to it.

There exists \(0<\epsilon<R-b\) such that every bounded \(C^2\) sound-soft solid \(O\) with connected exterior satisfying
\[
 \overline B_{R-\epsilon}(0)\subset O\subset\overline B_{R+\epsilon}(0)
\]
has different full complex far field from \(K\) at each \(k>0\) for each prescribed traveling plane wave. The width depends only on \(n,b,R\) and, in the first case, \(s\). On any fixed compact positive frequency band there are a squeeze width and a strictly positive uniform \(L^2(S^{n-1})\) gap in the far fields. Both assertions allow arbitrarily many thin radial protrusions. In three dimensions the first condition requires a segment of star centers of fixed positive length. The meridian in the second condition may oscillate arbitrarily rapidly.

## Vanishing on a Hausdorff limit

Scale to \(R=1\) and suppose \(K_j\to K_*\) in Hausdorff distance. In either class the limit is star-shaped, by taking a subsequential limit of star centers. Its open exterior is connected by radial escape. Let \(u_j\) be the physical totals extended by zero across \(K_j\) for a sequence of positive frequencies tending to \(k>0\). The star-shaped multiplier gives a common local \(H^1\) bound. After taking a subsequence \(u_j\rightharpoonup u\) weakly in \(H^1_{\rm loc}\) and strongly in \(L^2_{\rm loc}\). Extract a weak-* local limit \(m\) of the measures \(|\nabla u_j|^2dx\). [Multiplier and compactness](convex-silhouettes-without-curvature-bounds.md)

Suppose that at Lebesgue almost every \(p\in K_*\), for all sufficiently small \(h>0\) and all sufficiently large \(j\) depending on \(p,h\), the portion of \(K_j\) in \(B_h(p)\) contains a hypersurface disk of radius \(c_p h\). A disk can also be a graph with a common Lipschitz bound over such a flat disk. The zero trace gives
\[
 \int_{B_h(p)}|u_j|^2\le C_p h^2\int_{B_{2h}(p)}|\nabla u_j|^2.                  \tag{1}
\]
For a proof rescale to the ball of radius two and subtract the mean on that ball. Poincaré bounds the resulting \(H^1\) norm by the gradient. A hypersurface disk in the unit ball admits a uniform trace estimate there. In coordinates on its base integrate the one-dimensional trace inequality along normal-coordinate segments of a fixed length contained in the doubled ball. The trace of the subtracted function on the graph is the opposite of the mean, so its surface norm controls the mean by the lower bound on base area. This proves (1) with constants independent of the disk orientation.

Pass to the limit using strong local \(L^2\) convergence and upper semicontinuity of the measure on the closed doubled ball. At Lebesgue almost every \(p\), the ratios \(m(\overline B_{2h}(p))/h^n\) stay bounded as \(h\downarrow0\), by differentiation of a Radon measure with respect to volume. Inequality (1) and differentiation of \(|u|^2\) therefore give
\[
                            u=0\quad\text{a.e. on }K_* .                   \tag{2}
\]

## A necessary local capacity bound for unrestricted star-shaped rivals

The argument gives more information about a sequence of arbitrary star-shaped rivals with vanishing far-field error. There must be a positive-volume set of \(p\in K_*\) such that
\[
 \limsup_{h\downarrow0}\ \limsup_{j\to\infty}
       \frac{\operatorname{cap}_{B_{2h}(p)}(K_j\cap\overline B_h(p))}{h^n}
       <\infty .                                                          \tag{3}
\]
Here the relative capacity minimizes the Dirichlet energy in \(H^1_0(B_{2h}(p))\). The denominator is the volume scale even in dimension two.

Indeed the identification argument below shows that (2) is impossible for a matching limit. Hence \(u\ne0\) on a positive-volume part of \(K_*\). Take any Lebesgue point \(p\) there at which \(m\) has finite upper volume density. For fixed small \(h\), write \(a_j\) for the average of \(u_j\) on \(B_{2h}(p)\). Its limit is the average of \(u\), of modulus at least \(|u(p)|/2\) for all sufficiently small \(h\). Let \(\chi\) be a real cutoff supported in the doubled ball, equal to one on the smaller closed ball and with gradient bounded by \(C/h\). The real part of \(\chi(1-u_j/a_j)\) is a capacity test since \(u_j=0\) quasi-everywhere on \(K_j\). Poincaré after subtraction of the mean gives
\[
 \operatorname{cap}_{B_{2h}(p)}(K_j\cap\overline B_h(p))
 \le \frac{C}{|a_j|^2}\int_{B_{2h}(p)}|\nabla u_j|^2 .
\]
Taking the upper limit first in \(j\) bounds the right side by \(C m(\overline B_{2h}(p))/|u(p)|^2\). This proves (3). Consequently the theorem also applies to every family of star-shaped solids for which, along every Hausdorff-convergent sequence, the left side of (3) is infinite at almost every point of the Hausdorff limit. This criterion accommodates capacitary thickness weaker than a uniform lower bound at scale \(h^{n-2}\).

## The disks furnished by the two geometries

For the first class take subsequential limits \(D_j\to D\) of radius-\(s\) disks of star centers. Their centers and tangent subspaces converge, using boundedness and compactness of the Grassmannian. Choose \(p\in K_*\setminus\operatorname{aff}D\) and \(p_j\in K_j\) tending to \(p\). The whole convex pyramid \(\operatorname{conv}(p_j,D_j)\) lies in \(K_j\), since every base point is a star center. Its dimension is \(n-1\) eventually. It contains a relative ball of some radius \(a_p>0\) independent of large \(j\). Indeed the height of its apex over the base stays bounded below and its diameter is bounded above. Alternatively a fixed nondegenerate simplex in the limiting pyramid can be obtained as a limit of corresponding simplices in the moving ones. Contract the relative ball about \(p_j\) by a factor \(h/(4L)\), with \(L\) a fixed upper bound on the diameters. Its image lies inside \(B_h(p)\) once \(|p-p_j|<h/2\), and has radius \(a_p h/(4L)\). The excluded affine plane has zero volume. In the planar case the pyramid is the segment from \(p_j\) to the single center, giving (2) without any planar domain convergence theorem.

For the second class the star kernel is convex and compact. If \(c_1,c_2\) are centers, the triangle with vertices \(c_1,c_2,x\) lies in the solid for every \(x\in K_j\), which proves convexity. Rotations preserving the solid preserve its kernel, so averaging a star center over the rotations gives a star center \(c_j\) on the rotation axis. Pass to convergent centers and axis directions, and work in moving orthonormal coordinates about \(c_j\) with last coordinate on the axis. For almost every \(p\in K_*\) its distance to the limiting axis is positive. Choose \(p_j\to p\) in \(K_j\) and write its cylindrical radius and axial height as \(a_j,t_j\). Then \(a_j\to a>0\). The ruled surface
\[
             (\lambda,\omega)\longmapsto (\lambda a_j\omega,\lambda t_j),
         \qquad 0<\lambda\le1,\quad\omega\in S^{n-2},
\]
lies in \(K_j\), since the full orbit of \(p_j\) is present and \(c_j\) is a star center. In base coordinates \(y=\lambda a_j\omega\in\mathbb R^{n-1}\) this is the graph \(x_n=(t_j/a_j)|y|\) over \(0<|y|\le a_j\), with bounded slope near \(p\). The base contains a disk of radius \(c_p h\) just radially inward from the projection of \(p_j\) whose graph lies in \(B_h(p)\) for all large \(j\). This verifies (1) away from the volume-null axis.

## Identification of the weak limit

For an exact matching sequence with outer squeeze widths tending to zero, the limiting total equals the unit ball's physical total \(G\) on the exterior of the unit ball. Indeed the moving outer wall supplies zeros tending to every point of the sphere in a common free annulus, where interior estimates give smooth convergence. For a sequence with far-field distances tending to zero on a compact positive band the same identification follows from the convergence of the squeezed outer fields, outgoing exterior representation and Rellich uniqueness. Analytic continuation gives \(u=G\) off \(K_*\cup\{0\}\) in either case. The angular-fiber theorem for the ball gives a continuation of \(G\) to punctured space whose real zero set in \(0<|x|<1\) has zero \((n-1)\)-dimensional Hausdorff measure. [Exact and approximate identification and the spherical zero set](squeezed-spheres-and-buried-convex-solids.md)

The set \(W=\{0<|x|<1:G(x)\ne0\}\) is path-connected. To see this directly, for each of two given endpoints in \(W\), the directions from that point hitting the removed set have zero sphere area. The radial projection is Lipschitz on each closed subannulus centered at the endpoint, and the removed set has zero \((n-1)\)-measure. Almost every intermediate point in the ball therefore joins both endpoints by segments avoiding the removed set. On \(W\), the local \(H^1\) quotient \(u/G\) takes only the values zero and one almost everywhere by (2) and exterior continuation. Its gradient is zero by the Sobolev chain rule, so it is constant and equals one from the free annulus \(b<|x|<1\). We obtain \(u=G\) almost everywhere in the punctured ball and then on all of punctured space. The zero extension \(u\in H^1_{\rm loc}\) solves free Helmholtz there, and the center is \(H^1\)-polar. Removal of that point and outgoing uniqueness give the incident plane wave on all space, in contradiction with the zero on the unit sphere.

The small-frequency exclusion uses the first Dirichlet eigenvalue of a fixed containing ball for the chamber between the walls. The high-frequency exclusion uses the star-shaped multiplier and the free cap between \(B_b\) and the squeezed sphere. Both estimates hold for arbitrary moving star centers. The preceding argument covers all remaining convergent frequency subsequences and proves both assertions. [Chamber and high-frequency cap argument](squeezed-spheres-and-buried-convex-solids.md)

## Compact positive bands with no star-center assumption

Let \(\mathcal K\) be any class of smooth sound-soft solids in \(\overline B_b\) with connected exteriors. Suppose each Hausdorff limit \(K_*\) of a sequence in the class has connected complement, and for each such sequence the left side of (3) is infinite for almost every \(p\in K_*\). Then the uniform compact-band far-field gap holds for this class. The assumptions involve only the geometry, and apply even when individual exterior ray trajectories are trapped.

To obtain the field bound previously supplied by the star center, truncate on a fixed sphere containing \(\overline B_1\) in its interior. If a sequence of total fields had unbounded \(H^1\) norms there, normalize to unit norm and take a weakly convergent subsequence with frequencies tending to a positive limit. The normalized incident waves tend to zero. In the common outer collar the limit solves the homogeneous outgoing problem exterior to the truncating sphere. More precisely the trace there satisfies the outgoing Dirichlet-to-Neumann condition in the limit, since its incident forcing tends to zero. Testing the variational equation with the normalized total and taking imaginary parts shows that the limiting exterior has zero radiated power. One can pass this flux identity on a slightly smaller common free sphere, where the normalized Cauchy traces converge smoothly and the incident amplitude vanishes. The flux is zero for the full normalized total on each such sphere because the inner wall is Dirichlet. Rellich uniqueness gives a zero exterior limit, and continuation gives zero on the connected complement of \(K_*\). Inside \(K_*\), exactly the cutoff and differentiation argument for (3) shows that the limit vanishes almost everywhere. Thus the normalized totals converge strongly to zero in volume \(L^2\) on the truncation ball. Testing their variational equations against themselves and applying the fixed-sphere Gårding estimate gives convergence to zero in \(H^1\), contrary to unit norm. [Variational estimate and outgoing flux](full-screen-limit-at-the-ball-dipole.md)

The physical fields are therefore uniformly bounded on each compact positive band. The argument identifying the nonzero physical limit with \(G\) on the punctured exterior, the failure of (2), and the capacity test (3) now apply without modification. In particular the same theorem holds if every Hausdorff limit in the class has zero volume and connected complement. The capacity assumption is then vacuous for that sequence; this observation applies directly to sequences collapsing to curved screens of zero volume. For a class of ordinary nonempty solids, constant sequences have positive volume, so it is the preceding general capacity condition that gives a uniform class statement.

## Why a point of star centers does not furnish these disks in higher dimensions

For \(n\ge3\) fix a finite \(1/j\)-net of the unit sphere and let \(T_j\) consist of the segments of length \(b\) in these directions from zero. For each fixed \(j\), this finite tree has zero \(H^1\) capacity. In dimension three the tubular cutoff in the two normal variables has logarithmically vanishing energy, and higher codimensions give the same conclusion. Consequently each \(T_j\) has an open neighborhood of capacity below \(1/j\). Inside it choose a smooth positive radial graph, bounded by \(b\) and attaining \(b\) at the chosen directions, with very small baseline radius and sufficiently narrow angular bumps there. Its filled solid contains \(T_j\), is star-shaped about zero, and has capacity at most \(1/j\). The solids converge in Hausdorff distance to the whole closed \(b\)-ball. Yet capacity tests equal to one near the solids have \(H^1\) norm tending to zero. Subtracting these tests from a fixed cutoff equal to one on the ball produces zero-trace functions converging strongly in \(H^1\) to that cutoff. Thus Hausdorff convergence and star-shapedness alone cannot imply (2) for bounded-energy zero-trace sequences. This construction is an obstruction to that compactness step. It does not produce equal scattering data.

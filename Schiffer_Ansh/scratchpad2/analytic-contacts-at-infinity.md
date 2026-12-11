# Any finite contact must include a point without an analytic wall neighborhood

Use the notation and hypotheses of the [complex infinity theorem](complex-infinity-all-dimensions.md). Let $X/\lambda\to h\ne0$ on an escaping joint hypersurface path, with $d\cdot h\ne0$. Suppose $X^2/\lambda\to c$ is finite. Define
\[
                        C=\{y\in\partial K:2h\cdot y=c\}.
\]

**Theorem.** At least one point of $C$ has no real analytic wall neighborhood. In particular if the true obstacle has real analytic boundary there is no such end, in any dimension. The analytic hypothesis can be weakened to continuation of the physical field across every point of $C$.

Indeed the general theorem gives $h^2=0$, $C\ne\varnothing$, and the affine fiber misses $K^\circ$. Its proof in §5 also gives
\[
                (X-y)^2\ne0\quad(y\in K)
\]
on the **entire physical continuation component** used for the path.

Suppose the physical total continues through the whole contact set. This holds if every point has a real analytic wall neighborhood, by analytic Dirichlet boundary regularity and analytic extension of the zero-boundary solution. The local continuations agree in a collar by uniqueness from the exterior. By compactness choose a smooth ambient nonnegative cutoff supported in these neighborhoods and positive on $C$. Deform the original boundary slightly into the solid wherever this cutoff is positive, leaving the rest fixed. For example multiply the cutoff by a smooth ambient vector field pointing strictly inward on its support along the boundary, constructed by local constant inward vectors and a partition of unity, and flow for a sufficiently small positive time. This gives a $C^2$ surface $\Sigma'$ contained in $K$ with no point of the affine fiber. The physical scattered field solves the equation on and outside this new surface and remains outgoing.

Green's formula on $\Sigma'$ represents the same exterior scattered wave by a sum of single and double layers, with the analogous incoming representation for its reflected conjugate. Their kernels continue along the entire original access because $\Sigma'\subset K$. Equality of the initial germs and uniqueness of continuation identify these with the original determinations. In the coordinates of §2 of the general theorem the leading coefficient of $\xi$ in $(X-y)^2$ is now uniformly separated from zero on $\Sigma'$ near the limiting companion. Source differentiation retains all the estimates required in §§2–4 there. More explicitly, the argument square is affine in $\xi$, its source derivatives have at most linear growth, and its reciprocal is $O(1/|\xi|)$. Differentiating the kernel adds at most polynomial factors to the exponential bounds. In even dimension the coefficient of $\log\xi$ remains entire in $X$ since it is obtained by differentiating the regular Bessel series. The odd-dimensional layer still has period two in the turns. The same divisor and strip proof gives a contradiction. Thus the stated continuation cannot hold on all of $C$.

### Consequences in odd dimensions

For odd $n\ge3$ the [divergent ratio theorem](odd-null-infinity.md) also excludes $X^2/\lambda\to\infty$ on the Riemann sphere. Consequently if $K$ is real analytic, every escaping path as above must have **nonconvergent** second ratio even on the Riemann sphere.

In particular an analytic true obstacle in odd dimension excludes any accessible meromorphic parametrized end of a joint hypersurface with pole leading vector $h$ satisfying $d\cdot h\ne0$. If the pole order is $m$, take $\lambda=t^{-m}$ for the local parameter $t$ going to zero. Then the normalized direction tends to $h$ and $t^m X(t)^2$ is meromorphic, hence has a spherical limit. The access need only follow a path toward the pole. The whole punctured parameter disk need not be accessible.

This is a restriction on actual continuations. The argument does not supply an escaping path from an arbitrary real rival patch, or rule out singularities reached at finite complex points.

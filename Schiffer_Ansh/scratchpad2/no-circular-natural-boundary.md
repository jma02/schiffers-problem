# A matching exterior chart has no circular natural boundary

Suppose a regular finite Laurent exterior chart with negative degree \(p\ge2\) gives a planar sound-soft host. Use the same fixed frequency and single traveling wave as in [the small-companion test](small-companion-annuli.md). Write \(g\) for the normalized exterior conformal map of any analytic Jordan component of a matching rival. Let \(0<R_0<1\) and suppose \(g\) is single-valued and holomorphic on \(|t|>R_0\) apart from its simple pole at infinity. The normalization puts its physical rim at \(|t|=1\).

The following hold at \(|t|=R_0\).

1. A finite cluster value along **any** sequence from the annulus forces a unique finite limit along every approach. The map has a convergent local Puiseux expansion there. In particular there is no simultaneous tangential blow-up.
2. The boundary points with no finite cluster form a closed set of arclength measure zero. At them \(g\) diverges to infinity for every approach from the annulus. At all other points the only possible failures of analytic extension are locally isolated finite branch points.
3. The maximum modulus of \(g\) grows at most polynomially in \(1/(|t|-R_0)\) as \(|t|\downarrow R_0\). This is a qualitative bound. It includes the case of a nonisolated singularity.

In particular every such circle has ordinary continuation arcs. This rules out a circular natural boundary, including for proposals with a very rough natural boundary. It does not yet give global meromorphic continuation through the singular set.

## Finite clusters force local algebraic branching

Use the [entire determinant for the rival walls](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/entire-equation-for-rival-walls.md). It is a nonzero entire function \(N(Z,W)\) of the two independent physical coordinates, vanishing on the proposed real wall. Thus
\[
                     N(g(t),h(t))=0,\qquad h(t)=g^\#(1/t)
\]
on \(R_0<|t|<1/R_0\), by the identity theorem from the unit circle. In fact \(h\) is regular and univalent near each point of the inner circle by the physical exterior map. The following argument works locally whenever \(h\) extends nonconstantly and holomorphically across the point and the one-sided region has a basis of connected neighborhoods there.

Fix a boundary point \(t_0\). The function \(A(t,Z)=N(Z,h(t))\) is holomorphic for \(t\) near \(t_0\) and every finite \(Z\). It cannot vanish identically, by openness of \(h\) and nonvanishing of \(N\) as an entire function. In its Taylor series in \(t-t_0\) let \(m\) be the first index with coefficient not identically zero in \(Z\). Divide out \((t-t_0)^m\). The result \(B(t,Z)\) is holomorphic and \(B(t_0,\cdot)\not\equiv0\).

Suppose \(g(t_j)\to z_0\in\mathbb C\) for some sequence \(t_j\to t_0\). Then \(B(t_0,z_0)=0\). Take a small circle \(|Z-z_0|=\epsilon\) on which \(B(t_0,Z)\) is nonzero. The circle stays free of zeros for \(t\) in a full small disk about \(t_0\), by compactness. The intersection of this disk and the annulus is connected and contains points of the sequence. Its image under \(g\) cannot cross the circle. Hence \(|g-z_0|<\epsilon\) throughout this cap. As \(\epsilon\) may be arbitrarily small, there is just one limit.

Weierstrass preparation at \((t_0,z_0)\) now gives a monic polynomial in \(Z-z_0\) with holomorphic coefficients whose roots include the chosen branch. Passing to its reduced roots, the convergent Puiseux theorem in one variable gives finitely many convergent power series in \((t-t_0)^{1/m'}\), for some positive integer \(m'\). On a sufficiently small annular cap one may choose the root coordinate holomorphically. The connected regular branch coincides with one series there by the identity theorem. In a smaller punctured disk every determination continues holomorphically locally. Thus every other point of the circle sufficiently near \(t_0\) has ordinary analytic continuation.

The set of points with no finite cluster is therefore closed. Around any such point there is an annular cap on which \(|g|>1\). The bounded nonzero holomorphic function \(1/g\) in the cap has limit zero at each point of this exceptional set on the cap's boundary arc. This subset has arclength measure zero. Indeed conformally map a smaller cap to a disk; across the open circular arc the map and its inverse extend by reflection, with nonzero derivative. A nonzero bounded disk function cannot have zero radial limit on a positive-measure set, by Jensen's inequality and Fatou applied to its negative log modulus after scaling to norm one and choosing a nonzero center. Compactness gives a finite cover. Consequently ordinary points have full measure on the inner circle, since the locally isolated finite branch points are countable. The disk separation argument also proves spherical continuity of \(g\) up to that whole circle.

## Polynomial growth through a finite limiting radius

Suppose the asserted upper bound fails. Set \(s=1/t\), \(G(s)=g(1/s)\), \(x_*=-\log R_0\), and
\[
 u(x)=\log\max_{|s|=e^x}|G(s)|,\qquad
 \lambda(x)=u'_+(x),\qquad x<x_* .
\]
The function \(u\) is convex and increasing near the endpoint, with \(u\to\infty\). Failure of every polynomial bound gives
\[
        \limsup_{x\uparrow x_*}
                 u(x)/\log(1/(x_*-x))=\infty .
\]
We show that the maximum-modulus rescaling in [the annular graph proof, §4](small-companion-annuli.md) still works, with controlled changes of logarithm.

For large \(U\), let \(x(U)\) invert \(u\), and put \(h_1(U)=\log\lambda(x(U))\). This is nondecreasing and tends to infinity. It has \(\liminf h_1(U)/U=0\), since otherwise for some \(c>0\)
\[
       x_*-x(U)=\int_U^\infty \frac{dV}{\lambda(x(V))}
            \le c^{-1}e^{-c U}
\]
for every sufficiently large \(U\), contrary to the preceding limsup. The integral uses the locally absolutely continuous inverse of an increasing convex function with positive slopes.

Take \(U_*\to\infty\) on a sequence with \(h_1(U_*)=o(U_*)\). For any fixed \(K\), on some interval \([U_j-K,U_j+K]\subset[U_*/2,U_*]\) the oscillation of \(h_1\) is \(o(1)\), by partitioning into intervals of length \(2K\) and summing variations. By a diagonal choice we may take \(K\to\infty\). Put \(x_j=x(U_j)\) and \(\lambda_j=\lambda(x_j)\). Then
\[
 \log\lambda_j=o(U_j),\qquad
 \lambda_j(x_*-x_j)\longrightarrow\infty,\qquad
 u(x_j+y/\lambda_j)=U_j+y+o(1)
\]
uniformly for \(y\) in fixed compact real intervals. These follow by integrating the inverse derivative on that interval and inverting the resulting uniform estimates.

Choose maximizing \(s_j\) on \(|s|=e^{x_j}\). As in the annular graph proof, the functions \(G(s_j e^{\zeta/\lambda_j})/G(s_j)\) converge to \(e^\zeta\) on fixed complex disks. Indeed their limiting upper modulus is \(e^{\Re\zeta}\), and the normalized value at zero is one. This gives a holomorphic inverse on every fixed log box of \(Y/G(s_j)\) with \(Y=G(s)\). The opposite physical coordinate \(X=g^\#(s)\) is holomorphic and uniformly bounded there, because \(e^{x_*}=1/R_0>1\). As in [the annular graph proof, §3](small-companion-annuli.md), we have swapped and conjugated the host chart names to write \(Y=f^\#(v), X=f(w)\).

Pass to a subsequence with \(s_j\to s_*\). If \(g^\#(s_*)\) is a critical value, the inverse over \(X\) is still regular on the scaled disks. Indeed its only possible exceptional parameter in a fixed sufficiently small neighborhood is \(s_*\), and the scaled disks have distance \(O_K(1/\lambda_j)=o(x_*-x_j)\) from \(s_j\). They stay inside the open annulus. The reached \(w\) remains in a fixed compact subannulus of \(\mathbb C^*\). For access, take the initial part of a radial path in a fixed compact annulus avoiding the finitely many critical preimages of \(X\) by small detours, then the near-terminal radial part with angles tending to \(\arg s_*\). The variation of the lifted argument of \(w\) on these accesses is bounded by regularity and the local Puiseux charts at \(s_*\). More explicitly, one may choose the fixed starting radius for the terminal radial accesses close enough to \(e^{x_*}\) that the entire terminal wedge lies in a Puiseux neighborhood avoiding its center. The initial access then only reaches the starting point of that wedge.

The supporting-line Jensen count of [the annular graph proof, §4](small-companion-annuli.md) bounds the angular turns in \(v\) by
\[
              O((U_j+1)\lambda_j)=e^{o(U_j)} .
\]
Here the fixed inner radius lies in that wedge's radial range, the outer Jensen circle has log radius \(x_j+1/\lambda_j<x_*\) and log maximum \(U_j+O(1)\), and the uniform lower bound at the fixed inner circle follows after the same generic choice of supporting-line direction. Angular perturbations \(o(1/\lambda_j)\) avoid all critical preimages on the radial segments. The resulting turn bound is smaller than any positive power of \(e^{U_j}\).

If the reached \(v\) is an outer inverse, the bounded opposite coordinate, full angular box and sheet bound contradict the incident plane on a growing ray. For an inner inverse these same boxes give zero graphs at \(r_j=e^{-U_j/p}\) with uniformly bounded \(w\) and the required turn bound, contradicting [the small-companion exclusion, §2](small-companion-annuli.md). This proves the polynomial estimate.

**What remains.** The exceptional null set may in principle carry nonisolated divergence, and a finite Puiseux branch may change the sheet of the continued map. The result does not assert that the maximal continuation is a compact algebraic cover.


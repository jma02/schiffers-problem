# Three traveling atoms have no common wall with diffuse illumination

Fix three distinct unit vectors \(d_1,d_2,d_3\) in \(\mathbb R^n\),
\(n\ge 2\), and three nonzero complex coefficients. At any \(k>0\) the
entire field
\[
 U(z)=\sum_{j=1}^3 a_j e^{ikd_j\cdot z}
       +\int_{S^{n-1}} e^{ik\theta\cdot z}g(\theta)\,dS(\theta),
       \qquad g\in L^1(S^{n-1}),
\]
cannot vanish on the whole boundary of a bounded nonempty \(C^2\) solid.
In two dimensions its real zero set contains no arc, even a straight
arc. Coefficients may have arbitrary relative sizes and phases, and
the three directions may include an antipodal pair.

## Discrete joint roots in a complex plane

Let \(P=\operatorname{span}(d_1,e)\) for a unit \(e\perp d_1\), chosen
so the restrictions to \(P\) of the two covectors \(d_j-d_1\),
\(j=2,3\), are real-linearly independent. Such \(e\) form an open
dense set. Indeed the \(d_j-d_1\) are independent since a line meets
the real unit sphere in at most two points, and both have negative
scalar product with \(d_1\). Their nonzero linear combination
annihilating \(d_1\) must therefore take a nonzero value on generic
\(e\perp d_1\). Fix any real translate \(x_0+P\) and complexify
it. Write \(z=x_0+t d_1+y e\), \(t,y\in\mathbb C\), absorb the
translation phases into the coefficients and density, and write
\(U^\#(t,y)=\overline{U(\bar t,\bar y)}\).

Consider a pure three-atom sum \(D\) on this plane with any three
nonzero coefficients \(b_j\). The joint zero set of \(D,D^\#\) is
discrete, including the possibility of no zeros. The map
\[
 (t,y)\longmapsto(w,v)=
 \big(e^{ik(d_2-d_1)\cdot(td_1+ye)},
       e^{ik(d_3-d_1)\cdot(td_1+ye)}\big)
\]
is locally biholomorphic into \((\mathbb C^*)^2\). Up to two
nowhere-zero scalar factors the zero equations there are
\[
 b_1+b_2w+b_3v=0,\qquad
 \bar b_1 wv+\bar b_2 v+\bar b_3 w=0 .
\]
Eliminating \(v\) gives a quadratic in \(w\) with leading
coefficient \(-\bar b_1 b_2\) and constant coefficient
\(-\bar b_2 b_1\), upon multiplying the second equation by \(b_3\).
Thus at most two points in the torus solve both equations.

Write \(Z=\{U=U^\#=0\}\subset\mathbb C^2\). For each \(M<\infty\),
every point of \(Z\) with \(|\operatorname{Im}(t,y)|\le M\) and
sufficiently large \(|\operatorname{Re}(t,y)|\) is isolated in \(Z\).
Otherwise choose nonisolated points and translate their real parts
to zero. Along a subsequence the imaginary parts converge and the
translated three coefficients converge to three coefficients of the
same positive absolute values. The translated diffuse terms converge
to zero uniformly on compact subsets of the complex plane. For this
decay, bounded complex offsets multiply the original \(L^1\) sphere
density by a compact family of smooth exponential multipliers.
The Fourier transforms of all these surface densities decay uniformly
at real infinity, by approximation with smooth densities, stationary
phase on the sphere and a finite-net argument. The same holds for
the conjugate field. The translated pair thus converges locally
uniformly to a pure pair \(D,D^\#\).

Its limit root is isolated by the quadratic calculation. Take a
small closed ball about this root whose boundary avoids joint zeros.
Joint zeros of the translated pairs also avoid that boundary for
large indices, by a uniform positive lower bound on the norm of
the limiting pair there. The joint zero set inside the ball is now a
compact complex analytic subset of \(\mathbb C^2\). Every such set
is finite, by the maximum principle for the coordinate functions on
each irreducible component. The translated root inside the ball was
nonisolated, a contradiction. This proof allows a multiple limiting
root.

## Escape in the remaining imaginary direction

For each \(M\) the joint equations with \(|\operatorname{Im}y|\le M\)
also imply \(|\operatorname{Im}t|\le C_M\), independently of both
real parts. For \(\operatorname{Im}t\to-\infty\) the first atom in
\(U\) has modulus \(|a_1|e^{k|\operatorname{Im}t|}\). Each other
atom divided by this factor decays exponentially since
\(d_j\cdot d_1<1\). The absolute value of the normalized diffuse
term is bounded by
\[
 C_M\int |g(\theta)|e^{-k|\operatorname{Im}t|(1-\theta\cdot d_1)}
 \,dS(\theta)\longrightarrow0
\]
by dominated convergence. For \(\operatorname{Im}t\to+\infty\) apply
the same estimate to \(U^\#\).

If \(Z\) had a positive-dimensional irreducible analytic component
\(Y\), its intersection with any strip \(|\operatorname{Im}y|\le M\)
would consequently be bounded in all four real coordinates. Indeed
it has only nonisolated points, so the preceding real-infinity result
applies once the imaginary coordinates are bounded. In particular
\(Y\to\mathbb C,\ (t,y)\mapsto y\), is proper. It cannot be constant
since that would give a positive-dimensional compact analytic set.
Its image is the whole plane, by the proper mapping theorem and
nonconstancy (equivalently by normalization and the open mapping
theorem for a complex curve). This contradicts the bound on its
points over the real \(y\) axis. The field \(U\) is not identically
zero by the same imaginary-direction estimate, so \(Z\) has complex
dimension at most one. We conclude that \(Z\) is discrete for every
real translate of the chosen plane. A real zero of \(U\) is a joint
zero, proving the planar assertion.

For \(n>2\) a generic \(x_0\in P^\perp\) in the projection of the
solid interior is a regular value of the wall projection onto
\(P^\perp\) by Sard's theorem (\(C^2\) suffices). The plane then
intersects the wall in nonempty compact smooth curves, since its bounded
nonempty open interior section has a boundary in that intersection.
These curves contradict discreteness on the plane.

## Physical operator consequence

For three prescribed directions on **three distinct unoriented axes**,
the positive-power responses \(\{F^j\delta_{d_i}:j\ge1,\ 1\le i\le3\}\)
of any one smooth sound-soft obstacle are jointly linearly independent.
Indeed a polynomial dependence, after removal of common powers of the
normal operator \(F=S-I\) on the closure of its range, yields a
transparent nonempty atomic sum supported on a subset of these three
directions with an analytic angular correction. Such a field vanishes
on the obstacle. Three nonzero atoms contradict the theorem above.
One or two contradict the [traveling-wave exclusion](traveling-atom-range.md)
or the [two-wave exclusion](two-traveling-atoms.md). Consequently any
collision at three such incidences forces **at least three eigenvalues
of each sign** in every rotation of the far-field difference, also on
every positive-measure angular aperture, by the
[kernel-mismatch bound](collision-numerical-range.md).

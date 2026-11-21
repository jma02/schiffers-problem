# A different quantifier: preselected waves for a finite-dimensional model

Fix \(k,B\). Suppose the obstacle belongs to a known family with a
second-countable \(p\)-dimensional parameter manifold \(P\). Write
\(A(a,x)\) for its far field, where \(x=(\hat x,d)\) belongs to
\(X=S^{N-1}\times S^{N-1}\). Assume \(A\) is real analytic in \(x\), and
its \(x\)-derivatives of every order are jointly \(C^1\) in parameters and
angles in local charts. Joint real analyticity suffices. Parameter values
describing the same obstacle need not be distinguished.

**Result:** almost every list of \(2p+1\) observation/incidence pairs
distinguishes *every two distinct obstacles in the family*, for either
boundary condition. In particular, almost every list of \(2p+1\) incident
directions distinguishes the entire family with the full patterns of
Problem 1. The list can be chosen **before seeing any data**. "Almost every"
uses product surface measure; this is not a result for every specified list.
This is the dimension-counting principle of
[Sontag, J. Nonlinear Sci. 12 (2002)](https://doi.org/10.1007/s00332-002-0506-0)
applied to the scattering response, not a new abstract sampling theorem.

## Why the quantifiers work

1. For distinct obstacles \(a,b\), \(g(a,b,x)=|A(a,x)-A(b,x)|^2\) is
   not identically zero on the connected \(X\), by the all-data theorem
   in the PDF. Its real-analytic germ at each zero has finite positive
   vanishing order **in \(x\)**. No uniform bound on that order is needed.
2. At an \(m\)-sample collision \((a,b,x_1,\ldots,x_m)\), for each \(i\)
   some \(x_i\)-derivative \(G_i=D_x^{\alpha_i}g(a,b,x_i)\) vanishes but
   has nonzero first derivative in some \(x_i\)-coordinate: take one
   derivative short of a first nonzero Taylor coefficient. The \(m\)
   equations \(G_i=0\) have full rank on the locus of those nonzero
   derivatives, since the selected sample-coordinate columns are diagonal.
   Derivative orders and charts may vary from point to point; there are
   only countably many choices. Thus all collisions between distinct shapes
   are contained in a countable union of regular \(C^1\) submanifolds of
   dimension \(2p+m\dim X-m\).
3. Project these submanifolds to \(X^m\). When \(m>2p\), each image has
   measure zero: in countably many local compact chart pieces, a \(C^1\)
   map is Lipschitz and the source dimension is smaller than \(m\dim X\).
   Fubini then gives, for almost every incident list, almost every
   observation list that works **simultaneously** for the family. In
   particular the full patterns for such incidences work. Simply observing
   that each *fixed pair* collides with probability zero would not justify
   this conclusion over uncountably many pairs.

## A nonsymmetric acoustic example

Take all planar star-shaped obstacles about a fixed origin with positive
radial profile
\[
 r(\theta)=a_0+\sum_{j=1}^L (a_j\cos j\theta+b_j\sin j\theta).
\]
Positivity is an open parameter condition. The estimate is **\(4L+3\)**
generic incidences, with no upper bound on the radii or lower bound on
feature size over the family. This number is sufficient, not claimed sharp.

Here is why parameter regularity is valid for both boundary conditions,
not merely an assumption about a numerical forward solver. Locally in
parameter space enclose the obstacles in a fixed large circle and truncate
with the exact outgoing Dirichlet-to-Neumann operator on that circle.
From a reference annulus use a radial diffeomorphism adding the change
in the profile, cut off smoothly to zero before the outer circle. For a
sufficiently small parameter change its Jacobian is invertible. The
pullback variational coefficients (Jacobian determinant and inverse
matrices) depend real analytically in \(L^\infty\) on those parameters.
The total field has homogeneous essential or natural condition on the
fixed inner boundary, so the test space is fixed. On the outer circle the
forcing is \(\partial_\nu u^i-T_k u^i\), analytic in incidence; \(T_k\)
itself is fixed. The operator is invertible by the direct exterior problem,
and its inverse is locally analytic by a Neumann series. The scattered
outer Cauchy traces give the far field by the fixed-circle Green formula
with analytic observation-angle kernel. This proves the asserted joint
regularity locally, which is all the counting argument requires.

## Quantifier stress test (exact, not acoustic data)

For a one-parameter analytic toy response
\(f_s(t)=st^2-s^2t+s^3/4,\quad t=d\cdot e_1\),
the distinct shapes labelled \(s=1,1/4\) would give
\[
       f_1(t)-f_{1/4}(t)=\tfrac34(t-\tfrac38)(t-\tfrac78).
\]
Moreover, for nearby distinct positive \(s,u\) the two collision samples
are \((s+u\pm\sqrt{su})/2\). Their map has nonsingular Jacobian there
(use sum and product), so an **open set** of two-sample lists fails on
some pair. Any three distinct \(t\)'s distinguish all parameters because
a nonzero quadratic cannot vanish at three points.

**Worked:** common preselected measurements are possible without size or
symmetry assumptions *within a finite model*, even accounting for all
pairs at once. **What failed:** per-pair genericity is not family-wide
genericity; the toy example makes the distinction exact. The full class
of \(C^2\) boundaries is infinite dimensional. Density of Fourier models
does not transfer their injectivity to the full class at a fixed \(m\).

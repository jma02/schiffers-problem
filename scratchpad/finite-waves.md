# A multiplicity test for arbitrary sound-soft shapes

This is a different route from the rotation argument. No symmetry is
assumed, but the resulting sufficient condition depends on size or on the
spectrum of the discrepancy. The real/imaginary improvement of the
small-ball argument is known; see D. Gintides,
[doi:10.1088/0266-5611/21/4/001](https://doi.org/10.1088/0266-5611/21/4/001).

Use \(E_j,G,\Omega\) from step 1 of `angular-obstruction.md`. If one obstacle
is empty it is already distinguished from a nonempty one: zero scattering
would force the plane wave itself to vanish on the nonempty boundary.
Assume both obstacles are nonempty. For each measured direction \(d_j\)
the real and imaginary parts of \(u_2(\cdot,d_j)\) on **every** such connected
\(\Omega\) belong to the real Dirichlet eigenspace at \(k^2\), by step 2.
How many independent vectors is that?

## Rank supplied by the incidences

Let \(q\) be the number of unoriented axes \(\{d,-d\}\) represented by the
\(m\) directions. Let \(V\) be the real span of the directions whose
**antipodes are also measured** (the empty span is zero). A safe lower
bound for the real rank is
\[
 r=\begin{cases}
  2m,&V\ne\mathbb R^N,\\
  2q,&V=\mathbb R^N.
 \end{cases}
\]
In particular a single plane wave always supplies **two** real eigenfunctions,
not just one.

To check the count, write a real dependence as
\(\operatorname{Re}\sum_j c_j u_2(\cdot,d_j)=0\). By unique continuation it
holds on \(E_2\). Thus the real part of the corresponding incident sum
\(I=\sum_j c_j e^{ikx\cdot d_j}\) tends to zero at infinity, by decay of
the scattered sum. A finite exponential sum with distinct wave vectors
cannot tend uniformly to zero unless all its coefficients vanish: average
its squared modulus along a ray on which their projected frequencies are
distinct. The long average is the sum of the squared moduli. Apply this
after collecting the frequencies in \(I+\bar I\). The only coefficients
that can survive are on paired axes, with \(c_{-d}=-\bar c_d\); in
particular \(\operatorname{Re}I=0\) identically. Using just one direction
per axis already proves the \(2q\) lower bound.

For the stronger count, the scattered sum is now purely imaginary, but it
is outgoing. A real (or purely imaginary) outgoing field must be zero:
the imaginary part of the radiation condition for a real field forces
\(|x|^{(N-1)/2}u^s=o(1)\), so its far field is zero. Hence \(I\) itself
vanishes on \(\partial D_2\). If \(V\) is proper, \(I\) is constant on
lines in a direction orthogonal to \(V\). The line through any point in
\(D_2\) hits \(\partial D_2\) since \(D_2\) is bounded. Thus \(I=0\) on
\(D_2\), hence everywhere; independence of the original distinct
exponentials gives \(c_j=0\) for all \(j\).

## Consequences and the obstruction

The first Dirichlet eigenvalue of a bounded **connected** open set is
simple, and the Dirichlet resolvent is compact even for the possibly rough
\(\Omega\) (zero extension into a containing ball). Since \(r\ge2\),
\(k^2\) cannot be the first eigenvalue there. Counting multiplicities
starting at index 1 gives
\[
       \lambda_{r+1}(\Omega)\ \le\ k^2 .
\]
If both candidates lie in the *same* ball \(B_R\), so does \(\Omega\):
the exterior of the ball is in \(G\). By Dirichlet domain monotonicity,
\[
 \boxed{\quad k^2 < \lambda_{r+1}(B_R)\quad\Longrightarrow\quad D_1=D_2.\quad}
\]
This is a finite-wave sufficient condition, not a necessary condition for
uniqueness. For \(m=1,N=3\), the ball has a simple radial first eigenvalue
and a triple first degree-one eigenvalue. Thus
\(\sqrt{\lambda_3(B_R)}\,R=4.493409\ldots\), the first positive zero of
the spherical Bessel function \(j_1\). This recovers the known improvement
over \(\pi\). In 2D the corresponding constant is the first positive zero
of the ordinary \(J_1\), \(3.831706\ldots\).

Without any bound on \(kR\), the comparison eigenvalue scales as \(R^{-2}\)
for fixed \(r\). Merely knowing finite multiplicity does not contradict
having \(r\) functions. Experiment 1 constructs an actual annulus with a
degree-one eigenspace of dimension at least three at the chosen \(k^2\);
even matching this whole multiplet does not match plane-wave data.
There is no Dirichlet domain monotonicity argument of this kind for Neumann.

## Why not blindly count \(2m\) with antipodal data?

Here is an exact non-scattering **superposition**, not an invisible plane
wave. In 2D at \(k=1\), take the six directions in three antipodal pairs
appearing in
\[
 F(x,y)=\cos x+2\cos(x/2)\cos(\sqrt3 y/2).
\]
The product-to-sum formula gives three cosines with unit wave vectors.
There is a smooth closed nodal oval around the origin. To check, put
\(s=x/2,\ t=\sqrt3 y/2,\ C=\cos s\). In the rectangle
\(|s|\le\pi/2,\ |t|\le\pi\), \(F=2C^2-1+2C\cos t\) is negative on the
boundary and positive at the origin. Its zero set consists of the two
graphs \(t=\pm\arccos(1/(2C)-C)\) for
\(C\ge(\sqrt3-1)/2\), meeting at their ends. The gradient is nonzero along
the oval: if \(F_t=0\) there, \(t=0\) and \(F_s=-2(2C+1)\sin s\ne0\).

Use the inside as a sound-soft obstacle. Its scattered response to \(F\)
is zero, so linearity gives a genuine real dependence among the twelve
real and imaginary parts for the six individual incidences (take the
imaginary part of their sum with the real cosine weights). In particular
those twelve parts need not always be independent. Each individual plane
wave still scatters: it cannot vanish on the oval. This example is why
equality for **one sum** cannot substitute for equality for **each** of
the measured waves.

# One plane wave distinguishes planar ellipses

**Claim.** In two dimensions let each obstacle be the interior of a single
nondegenerate ellipse, with disks allowed. At any \(k>0\), for any one
incident plane wave, equality of the complex far fields implies equality
of the ellipses. The centers, axes, and foci need not be known or shared.
The proof works for Dirichlet and Neumann; it even distinguishes which
condition was imposed if that is not given.

There are two separate issues: locating the foci and distinguishing the
infinitely many ellipses with the same foci. Neither step uses a size
bound. This is a proof within a shape class, not a claim of novelty or a
reconstruction algorithm for noisy measurements. Separation in elliptic
coordinates is classical ([DLMF 28.32](https://dlmf.nist.gov/28.32));
focal singularities in scattering are discussed by Kyurkchan, Sternin and
Shatalov, [Phys.-Usp. 39 (1996)](https://doi.org/10.1070/PU1996v039n12ABEH000184).
The continuation and non-removability arguments needed here follow.

## 1. Continue the scattered field onto a two-sheeted surface

In rigid coordinates for a noncircular ellipse with focal half-distance
\(c>0\), set \(w=e^{t+i\theta}\) and
\[
 z=x+iy=\frac c2(w+w^{-1})
       =c\cosh t\cos\theta+i c\sinh t\sin\theta .
\]
The exterior is \(t>a\) for some \(a>0\). The whole cylinder
\(\mathbb R\times S^1\) maps twice onto the plane except at the two foci
\(\pm c\), with sheet interchange \(I(t,\theta)=(-t,-\theta)\).
The field is **real analytic in two real variables**, not holomorphic in \(z\).
Put \(q=(kc)^2/4\). After pullback the equation is
\[
 U_{tt}-L U+2q\cosh(2t)U=0,\qquad
 L=-\partial_\theta^2+2q\cos(2\theta).
\]
This is elliptic on the cylinder, including at the preimages of the foci.
Take an orthonormal periodic eigenbasis \(LS_j=\lambda_j S_j\).
The spectrum is discrete; in increasing order with multiplicities,
\(\lambda_j\) grows quadratically in \(j\), by bounded perturbation of
\(-\partial_\theta^2\). A projected coefficient obeys
\[
 s_j''=(\lambda_j-2q\cosh(2t))s_j. \tag{1}
\]
Continuing each individual ODE is easy. Continuing the **sum** is the
point that would fail for general boundary data.

**Both Cauchy coefficients decrease faster than every \(e^{-b\sqrt{\lambda_j}}\).**
First consider the prescribed scattered datum: the negative incident value
for Dirichlet, or negative incident \(t\)-derivative for Neumann. At \(t=a\)
each is entire and periodic in \(\theta\), by the displayed coordinate map.
The normal derivative is \(h^{-1}\partial_t\), with
\(h=c|\sinh(a+i\theta)|>0\), so using \(\partial_t\) loses no information.
For an entire periodic datum \(f\), write \(M_B=\sup_{|\Im\theta|\le B}|f|\).
Shrinking this strip in \(n\) equal steps and applying the Cauchy estimate
for a second derivative gives
\[
 |\langle f,S_j\rangle|
 \le \sqrt{2\pi} M_B
 \left[\frac{2n^2/B^2+2q\cosh(2B)}{\lambda_j}\right]^n .
\]
Here \(L\) was moved onto \(f\) by periodic integration by parts \(n\)
times. Take \(n=\lfloor B\sqrt{\lambda_j}/4\rfloor\); the bracket is
eventually below \(1/4\). Since \(B\) is arbitrary, the asserted decay
follows. The finitely many small or nonpositive eigenvalues do not matter.

To get the *other* datum, use the bounded exterior Dirichlet-to-Neumann
and Neumann-to-Dirichlet maps on this fixed smooth ellipse
(\(H^{1/2}\to H^{-1/2}\) and its reverse, by exterior well-posedness).
These act mode by mode for the pair \(s,\partial_t s\): projecting the
exterior scattered field gives a separated Helmholtz solution with the
projected boundary datum, and it is outgoing. To check the last point,
write \(r_t=ce^t/2\). Uniformly in \(\theta\), \(|z|=r_t+O(r_t^{-1})\)
and \(\arg z=\theta+O(r_t^{-2})\). The outgoing expansion and its first
derivative (from the exterior Green representation) give
\[
 s=r_t^{-1/2}e^{ikr_t}(A(\theta)+O(r_t^{-1})),\qquad
 r_t^{-1}\partial_t s-ik s=O(r_t^{-3/2}).
\]
Angular projection preserves both estimates. For a fixed smooth \(S_j\)
this is also the physical radiation condition, since the physical radial
derivative is \(r_t^{-1}(1+O(r_t^{-2}))\partial_t+O(r_t^{-3})\partial_\theta\).

In the Dirichlet direction, pair the projected normal derivative with
\(S_j\); \(ds=h\,d\theta\) cancels the \(h^{-1}\). This gives
\(|s'_j(a)|\le C\|S_j\|_{H^{1/2}}^2 |s_j(a)|\).
In the Neumann direction apply the reverse map to
\(h^{-1}s'_j(a)S_j\) and take the \(L^2\) norm of its output to obtain
\(|s_j(a)|\le C |s'_j(a)|\). The \(H^{1/2}\) norm of \(S_j\) grows at
most polynomially by its angular equation. Thus both coefficients have
the required decay, without a large-order outgoing Mathieu asymptotic.

On any compact \(t\)-interval containing \(a\), (1) propagates the vector
\((s_j,s'_j/b_j)\), \(b_j=\sqrt{1+|\lambda_j|}\), with growth at most
\(\exp((b_j+C)|t-a|)\) by Gronwall. The Cauchy decay absorbs this for
*every* fixed interval. Higher derivatives of \(S_j\) cost polynomial
factors by its ODE; likewise for \(s_j\) on compact intervals. The series
therefore continues smoothly over the whole cylinder and solves the
displayed elliptic equation there. Analytic elliptic regularity makes it
real analytic. Denote this continuation of the **scattered** field by \(S\).

## 2. The exterior germ determines the two foci

If \(S=S\circ I\) on any open set, analytic continuation gives equality
on the cylinder. Then \(S\) would descend to a single-valued Helmholtz
solution on the plane minus the foci. It is bounded near each focus by
regularity upstairs. Bounded isolated singularities of the planar
Helmholtz equation are removable (in a punctured disk the singular Bessel
terms are logarithmic or unbounded powers). This makes the scattered field
entire and outgoing, hence zero. That is impossible: a plane wave never
vanishes, and has nonzero normal derivative at a support point with normal
parallel to its incident direction. Thus the two sheet germs are genuinely
different, even if their values happen to agree at a particular point.

A loop around exactly one focus switches those germs; a loop around both
does not. This follows directly from
\(w=z/c\pm\sqrt{(z/c)^2-1}\). Equality of far fields gives the same exterior
germ by Rellich. If the unordered focal pairs differed, follow that germ
from infinity along a path avoiding both pairs, around a small loop about
a focus belonging only to one pair, and back. Uniqueness of continuation
of real-analytic germs along a fixed path forbids obtaining a switched
germ for one ellipse and the original germ for the other. Coordinates in
this loop argument are physical; each ellipse may have its own rigid frame.

**Consequence not requiring an elliptic rival:** the closure of *any*
matching obstacle must contain both foci. Otherwise its connected exterior
allows a path from infinity to a small loop around the missing focus,
avoiding the other focus, on which its own field is single-valued. For a
convex rival this also puts the entire focal segment in its closure. This
is not enough to conclude that the rival is an ellipse.

## 3. Eliminate the confocal ambiguity

Once the two foci agree, distinct ellipses would be levels \(0<a<b\) in
one chart. The smaller obstacle's total field satisfies its condition at
\(a\) and, by exterior equality, the larger obstacle's condition at \(b\).
For every separated total-field coefficient \(v_j\), (1) gives
\[
 \int_a^b \big(|v'_j|^2+(\lambda_j-2q\cosh(2t))|v_j|^2\big)\,dt
       =\Re[v'_j\bar v_j]_a^b=0 .
\]
Each endpoint term is zero for **either** homogeneous condition.
All modes with \(\lambda_j>2q\cosh(2b)\) vanish on the shell and by ODE
uniqueness for every \(t>a\). Thus at every large \(t\) the total field
would lie in the *same finite-dimensional angular subspace*.

But its incident part has fixed \(L^2(d\theta)\) norm \(\sqrt{2\pi}\) and
converges weakly to zero as \(t\to\infty\). Up to a constant phase and a
uniform \(O(1/r_t)\) error, it is \(e^{ikr_t\cos(\theta-\theta_d)}\).
Its integral against each fixed smooth \(S_j\) tends to zero: omit small
arcs at the two stationary angles, integrate by parts elsewhere, then
shrink the omitted arcs. The scattered part tends to zero even in norm.
Hence the finitely many surviving coefficients all tend to zero, while
the total norm tends to \(\sqrt{2\pi}\). Contradiction, for every incidence
including one along a principal axis.

**Disks.** In log-polar coordinates \(t=\log r\), the same Cauchy decay
and continuation proof uses Fourier modes and radial potential \(k^2e^{2t}\).
The continued scattered field is single-valued on the plane minus its
center. It cannot share a noncircular ellipse's switching loop. Two disks
with different centers would have continuations agreeing on the plane
minus both centers; each fills in the other's center, again producing an
entire outgoing field. For concentric disks step 3 applies with angular
eigenvalues \(n^2\) and potential \(k^2e^{2t}\). Finally, on the *same*
ellipse or disk, different boundary conditions would give zero Cauchy
data for the common total field and hence zero total field, impossible at
infinity.

**Limit:** the pullback and diagonal exterior trace maps were essential.
A general analytic boundary has local analytic continuation, not necessarily
a global two-sheeted continuation or a separated shell. The loop test is
an exact-data argument, not a prescription for continuing noisy samples.

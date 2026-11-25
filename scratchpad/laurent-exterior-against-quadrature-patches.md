# A single plane separates finite exterior Laurent bodies from rational interior ovals

Let the true planar sound-soft obstacle have exterior conformal map
\[
       F(\zeta)=a\zeta+a_0+\sum_{j=1}^p b_j\zeta^{-j},
       \qquad a b_p\ne0,\quad p\ge1 ,
\]
regular and one-to-one on and outside the unit circle. At every \(k>0\)
and each real traveling incidence, **every equal-data rival is free of
an open wall arc of any rational interior quadrature-domain oval**.
Here such an oval is the image of the unit circle under a nonconstant
rational map \(G\) that is holomorphic and univalent on a neighborhood
of the closed disk. The other parts and other components of the rival
wall can have arbitrary admissible geometry. In particular a single
rival patch of a circle rules out equality. Neither the Laurent degree
nor the rational degree is bounded.

More generally, let \(X\) be the compact normalization of the
irreducible complex algebraic curve through a regular real analytic
arc of a proposed rival wall. Use characteristic coordinates
\(z=x_1+i x_2,\ w=x_1-i x_2\), regarded as meromorphic functions on
\(X\). Equality of this single column requires **some point of \(X\)
to be a pole of both \(z\) and \(w\)**. Equivalently the closure in
\(\mathbb P^1\times\mathbb P^1\) must contain \((\infty,\infty)\).
This is a condition on a geometric wall of the rival imposed by the
original full complex pattern. It is independent of the location of
that arc and of the interior spectrum.

## The pulled-back scattered field in two independent characteristic coordinates

Set \(F^\#(\eta)=\overline{F(\bar\eta)}\). For independent complex
variables \(A,B\), put \(z=F(e^A),\ w=F^\#(e^B)\). Both the outgoing
physical total and its incoming real-space conjugate lift to holomorphic
functions on the whole \(\mathbb C^2_{A,B}\). On \(B=\bar A\),
\(\Re A>0\), these lifts represent the actual fields.

Here are details of the required joint continuation. Write real
exterior coordinates \(s=\log|\zeta|\), \(\theta=\arg\zeta\) and
\(A=s+i\theta,\ B=s-i\theta\). The potential of the pulled-back
Helmholtz equation in this cylinder is a finite Fourier polynomial in
\(\theta\) with entire coefficients in \(s\), since it is
\(k^2e^{A+B}F'(e^A)(F^\#)'(e^B)\). The homogeneous Dirichlet condition
at \(s=0\) and reflection of the physical field on arbitrarily wide
strips give Fourier coefficients of both Cauchy data decaying faster
than \(e^{-b|n|}\) for every \(b>0\), by the weighted one-dimensional
Green estimate in the [finite Laurent continuation proof, §1](../Schiffer_Ansh/scratchpad/algebraic.md).
For complex \(s\) on the disk \(|s|\le T\), solve the Fourier ODE
from 0 along the radial segment. Its normalized free mode propagator
has norm at most \(C_T e^{|n||s-\sigma|}\), also for complex \(\sigma,s\).
In the weighted sequence norm with weight
\(e^{(b+T-|\sigma|)|n|}\) this growth is absorbed along the radial
segment. The finitely many mode shifts in the forcing operator cost at
most \(e^{(p+1)(b+T)}\), and its finitely many scalar coefficients are
bounded on the compact \(s\)-disk. Picard iteration on each segment
therefore converges with \(j\)-th bound \(C^j T^j/j!\), uniformly
on the disk and on \(|\Im\theta|\le b\). Its terms are holomorphic,
by integration of the holomorphic ODE kernels along the segment.
Arbitrary \(T,b\) give a globally holomorphic solution in the
independent variables \(s,\theta\), hence \(A,B\). The angular
\(2\pi\)-periodicity gives invariance under
\((A,B)\mapsto(A+2\pi i,B-2\pi i)\). Subtract the respective entire
incident factors to get scattered fields \(W^\pm\). Both obey
\[
 W^\pm_{AB}=-\tfrac{k^2}{4}Z'(A)\widetilde Z'(B)W^\pm,
 \qquad Z(A)=F(e^A),\quad \widetilde Z(B)=F^\#(e^B).
 \tag{1}
\]

## A growth estimate on any bounded second-coordinate lift

Approach infinity on any fixed directed straight ray of the \(z\)
plane using the **exterior** inverse germ of \(F\), so
\(\zeta=z/a+O(1)\). Fix any continuous determination \(A=\log\zeta\)
along its far tail, and any compact subset \(L\) of the \(B\)-plane.
On this native first-coordinate lift, uniformly for \(B\in L\),
\[
            |W^\pm(A,B)|\le C\exp(C\sqrt{|z|}).
 \tag{2}
\]
To anchor the physical sheet, pick a point \(z_0\) sufficiently far
on that ray, with \(\zeta_0=F_{\rm ext}^{-1}(z_0)\),
\(A_0=\log\zeta_0\) on the chosen determination and \(B_0=\bar A_0\).
At \((A_0,B_0)\) we have the physical real germ even if \(A_0\)
includes extra turns, by the angular periodicity. Continue \(z\)
up the straight ray holding \(B=B_0\) fixed, so \(w=\bar z_0\).
The outgoing and incoming Green representations on the true bounded
physical wall continue along that path. Every squared distance is
\((z-\xi)(\bar z_0-\bar\xi)\), nonzero and of modulus comparable to
\(|z|\) on the far ray. Both factors remain in fixed sectors around
their values for \(\xi=0\), after taking \(|z_0|\) large. The Hankel
sheet indices are bounded, starting with the physical positive
distances. The fixed-source layers on this path are therefore
\(O(\exp(C\sqrt{|z|}))\), including a first source derivative when
using a double layer. This proves the estimate at \(B_0\).
[Hankel continuation](https://dlmf.nist.gov/10.11)
[Large-argument bounds](https://dlmf.nist.gov/10.17)

Hold \(A=A_0\) on the other characteristic side. On a fixed closed
disk of \(B\)'s containing \(B_0,L\), the two fields there are
bounded by their established holomorphy. Integrate (1) over the
rectangle of paths formed by the \(z\)-ray segment and the straight
segment from \(B_0\) to each \(B\in L\). The total variation of
\(Z(A)\) on the first path is \(|z-z_0|\), and that of
\(\widetilde Z(B)\) on the second is uniformly bounded by some \(C_L\).
Successive Goursat integral iterates of level \(j\) have absolute norm
at most \((k^2 C_L |z-z_0|/4)^j/(j!)^2\), by ordered integration
in both paths. The characteristic-side data are bounded by
\(C\exp(C\sqrt{|z|})\). Summation proves (2), since
\(\sum T^j/(j!)^2\le e^{2\sqrt T}\). This argument allows any fixed
\(B\)-sheet, including those unavailable on the exterior inverse
branch of \(F^\#\) itself.

## Lifting a rival arc and reaching a native infinity

Start near a point of the proposed algebraic arc away from its
singularities and the finitely many critical values of \(F\). In the
rival's connected physical exterior one can reach the exterior side
of a small patch there from infinity along a real path avoiding these
finitely many values. Lift this path under \(F\), starting on the
physical inverse near infinity. The true total and its conjugate
continue by their pulled-back real fields, and agree with the rival
fields from the common far exterior all along this access. At the
wall patch the inverse is regular, so the lifted fields are analytic
across it and both total fields vanish there. The real patch thus
gives holomorphic zero identities on a germ of the complex curve,
on the two reached log-coordinate lifts \(A,B\).

Take the irreducible component through this germ in the algebraic
fiber product over \(X\) defined by
\[
                z=F(\zeta),\qquad w=F^\#(\eta).
\]
More precisely use its closure in \(X\times(\mathbb P^1)^2\), then
the compact normalization of the selected curve component. Its
projection to \(X\) is nonconstant, as is its \(\zeta\) function:
the original real arc had both varying \(z,w\). Its \(\zeta\)
function maps onto \(\mathbb P^1\), so there is a point with
\(\zeta=\infty\). There \(z=\infty\).

Suppose \(X\) had no common pole of \(z,w\). At that point \(w\) is
then finite and so \(\eta\) is **finite and nonzero**, because
\(F^\#\) has poles at both zero and infinity. A punctured sector at
the selected end admits any chosen far direction of the \(z\) ray
via an inverse Puiseux sheet. Connect the regular seed to this sector
on the normalization, avoiding the finitely many poles and zeros of
\(\zeta,\eta\) on the compact part. Choose also to avoid the finitely
many affine branch singularities. Both log-coordinate lifts continue
along this path, and the two total-field identities persist. On the
far ray \(A\) is exactly a determination of the native inverse
logarithm, since \(F(\zeta)=a\zeta+O(1)\) near its simple pole
\(\zeta=\infty\). Also \(B\) stays in a fixed compact disk, since
\(\eta\) has a finite nonzero limit along the Puiseux ray. Estimate
(2) applies without any additional assumption on either reached log
sheet.

Choose the \(z\)-ray so \(|\Im(\bar d_c z)|=|z|\) for
\(d_c=d_1+i d_2\). With \(w\) bounded, the larger incident modulus
is at least \(\exp(k|z|/2-O(1))\). The two zero identities would
bound both incident terms by (2), an impossibility. This establishes
the necessary common pole condition.

For a rational interior oval its characteristic coordinates have the
parametrization \(z=G(t),\ w=G^\#(1/t)\). Every pole of the first is
strictly outside the closed unit disk (possibly at infinity), where
the second remains finite. They therefore have no common pole even
after descending to the irreducible image: the parameter sphere maps
surjectively to its compact normalization, and a common pole would
pull back to a common pole. This proves the stated separation. The
same applies to each polynomial oval in the last section of the
[angular-growth calculation](analytic-wall-angular-growth.md);
its Newton balance explicitly gives \(w\to0\) at every \(z\)-pole.

As one nonconic pair comparison, every exterior template
\(F(\zeta)=\zeta+\epsilon\zeta^{-2}\), \(0<|\epsilon|<1/2\), is
distinguished from every obstacle having even one arc of any
translated, rotated or rescaled regular interior polynomial oval
\(G(t)=t+\delta t^2\), \(0<|\delta|<1/2\), at each fixed \(k,d\).
Exterior injectivity here follows from
\(|\zeta_1^{-2}-\zeta_2^{-2}|\le2|\zeta_1-\zeta_2|\) for
\(|\zeta_i|\ge1\); interior injectivity follows from the linear
bound for the derivative of \(\delta t^2\). This conclusion does
not require the outer geometry of the rival to have a conformal
parametrization of either kind.

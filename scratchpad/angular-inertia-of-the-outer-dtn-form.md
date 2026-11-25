# Angular signs of the exterior Dirichlet-to-Neumann shell test

Let the outer obstacle be the unit disk and let \(K\) be any smooth strictly buried inner solid with connected exterior and connected comparison shell. Use \(x=kR\) after rescaling the outer radius \(R\) to one. Write \(P_m\) for the orthogonal projection on the real angular harmonics of order \(m\), including the constants at \(m=0\). For a shell eigenfunction let \(q\) denote its outward conormal on the outer circle. The real, direction-independent form of the exterior test is
\[
 H(q,q)=\sum_{m\ge0}h_m(x)\|P_mq\|^2,\qquad
 h_m=1+\tfrac12(D_{|m-1|}+D_{m+1}),\qquad
 D_j=\Re\frac{xH_j^{(1)\prime}(x)}{H_j^{(1)}(x)}.
\tag{1}
\]
Indeed \(\cos\theta,\sin\theta\) shift the Fourier orders up and down by one and their two quadratic forms cancel the mixed terms. A definite sign on the whole outer conormal space distinguishes the obstacles for every single plane direction. [Exterior form and proof of the obstruction](outer-dtn-at-a-shell-doublet.md)

The following descriptions give criteria using arbitrary inner shapes, and prove a strict positive sign at the first excited cluster near circular annuli of **every** thickness.

1. At each fixed \(x>0\), \(h_1>h_2>h_3>\cdots\). For \(m\ge2\), \(h_m\) has a unique zero \(x_m\). It is negative below \(x_m\) and positive above. The zeros increase strictly and \(x_m/m\to\sqrt2\).
2. At every \(x\ge3\), \(h_0,h_1\ge1/3\). For \(m\ge2\), \(h_m>1-m\). Thus at such a frequency the inequality
\[
 \sum_{m\ge2}(m-1)\|P_mq\|^2\le\tfrac13\|(P_0+P_1)q\|^2
\tag{2}
\]
for every real conormal in the shell eigenspace is sufficient for separation. Every multiple shell eigenfrequency of this disk geometry has \(x>3\), by comparison with the second disk eigenvalue \(j_{1,1}^2>9\).

## Order and frequency monotonicity

Nicholson's formula represents \(M_j=|H_j^{(1)}(x)|^2\) by \((8/\pi^2)\int_0^\infty K_0(2x\sinh t)\cosh(2jt)\,dt\). Thus \(2D_j=xM_j'/M_j\) is an average of \(-zK_1(z)/K_0(z)\), with \(z=2x\sinh t\). The averaged function strictly decreases with \(t\). In fact the derivative of \(zK_1/K_0\) is \(z[(K_1/K_0)^2-1]>0\), since the integral representations give \(K_1>K_0\). When the order increases, the ratio of the new and old weights, \(\cosh(2(j+1)t)/\cosh(2jt)\), strictly increases with \(t>0\). Oppositely ordered nonconstant functions have strictly negative covariance under the positive normalized original weight, by integrating the product of their differences over two independent copies. Consequently \(D_{j+1}<D_j\), proving the order assertion in (1). [Nicholson's formula](https://dlmf.nist.gov/10.9.E30) · [Integral representation for \(K_j\)](https://dlmf.nist.gov/10.32.E9)

Change variables to \(s=2x\sinh t\) and put \(y=s^2/(4x^2)\). Up to a constant independent of \(x\),
\[
 xM_j(x)=\int_0^\infty K_0(s)F_j(y)\,ds,\qquad
 F_j(y)=\frac{T_j(1+2y)}{\sqrt{1+y}}
       =\frac{\cosh(2j\operatorname{arsinh}\sqrt y)}{\sqrt{1+y}} .
\tag{3}
\]
For \(j\ge1\) the roots of the numerator are \(-a_i\), where \(a_i=(1-\cos((2i-1)\pi/(2j)))/2\) for \(1\le i\le j\). In particular \(0<a_i<1\) and \(\sum_i a_i=j/2\). Hence
\[
 \frac{d}{dy}\left(y(\log F_j)'\right)
       =\sum_i\frac{a_i}{(y+a_i)^2}-\frac{1}{2(1+y)^2}>0 .
\]
This gives strict logarithmic convexity of \(F_j(e^t)\) in \(t\), meaning that its logarithm is strictly convex. Integration against the positive kernel preserves this strict convexity by Hölder's inequality. Thus \(D_j=\tfrac12(d/d\log x)\log M_j\) increases strictly with \(x\) for \(j\ge1\). Also
\[
 D_j=-\tfrac12-
 \frac{\int K_0(s)y F_j'(y)\,ds}{\int K_0(s)F_j(y)\,ds}.
\tag{4}
\]
The limits of \(D_j\) at zero and infinity are \(-j\) and \(-1/2\), respectively, either by the ordinary Hankel asymptotics or by (3) and (4). For order zero, \(F_0=(1+y)^{-1/2}\) gives \(D_0>-1/2\). These facts give the unique sign transitions for \(m\ge2\), the bound \(h_m>1-m\), and their strict ordering.

For \(j=1,2\) the numerators of \(F_j\) in (3) are \(1+2y\) and \(1+8y+8y^2\). Both \(F_j\ge1\). Their numerators give the upper bounds \(yF_1'\le2y\) and \(yF_2'\le 8y+16y^2\). The even moments of \(K_0\) for powers \(0,2,4\) are \((\pi/2)(1,1,9)\). Hence
\[
 h_0\ge\tfrac12-\tfrac1{2x^2},\qquad
 h_1>\tfrac12-\tfrac1{x^2}-\tfrac9{2x^4} .
\]
At \(x\ge3\) these prove the claimed constants. If a nonzero conormal has only orders zero and one its form is positive. If it has any higher order, the strict inequality \(h_m>1-m\) makes (2) sufficient even at equality. [Moment formula for \(K_0\)](https://dlmf.nist.gov/10.43.E19)

For the transition limit fix \(c>1\), set \(x=cm\), and take \(j=m\pm1\) in (3). At every fixed \(s\) the kernel factor \(F_j\) tends to \(\cosh(s/c)\), and \(yF_j'\) tends to \((s/(2c))\sinh(s/c)\). The factors are bounded by \(C(1+s)e^{bs}\) for some \(1/c<b<1\) and large \(m\), using \(\operatorname{arsinh}u\le u\) and differentiation of (3). This is integrable against \(K_0\). From \(K_0(s)=\int_0^\infty e^{-s\cosh t}\,dt\) one gets \(\int_0^\infty K_0(s)\cosh(bs)ds=\pi/(2\sqrt{1-b^2})\) by the substitution \(v=\sinh t\) after the \(s\) integration. This identity and its derivative in (4) give
\[
     \lim_{m\to\infty}h_m(cm)=1-\frac1{2(1-c^{-2})}.
\]
Testing any \(1<c_-<\sqrt2<c_+\) and using strict frequency monotonicity proves the transition limit.

## A finite certificate for a general buried solid

Suppose \(K\subset\{|z|<e^{-T}\}\) with \(T>0\). Let \(V\) be any shell eigenfunction at \(x^2\) and use \(L^2(d\theta)\) on the circle. In the free collar let \(v_m(t)=P_m V(e^{-t},\cdot)\), \(0\le t\le T\). For \(m>x\) its components obey
\[
 v_m''=(m^2-x^2e^{-2t})v_m,\qquad v_m(0)=0,\quad v_m'(0)=-P_mq .
\]
The real scalar solution with initial slope one is at least \(\sinh(\beta_mt)/\beta_m\), where \(\beta_m=\sqrt{m^2-x^2}\). This follows from the positive integral equation with the constant coefficient \(\beta_m^2\) and nonnegative potential remainder. With \(I_m=\int_0^T e^{-2t}(\sinh(\beta_mt)/\beta_m)^2dt\), orthogonality and the area factor give \(\sum_{m>x}I_m\|P_mq\|^2\le\|V\|_{L^2(C)}^2\). For any integer \(N\ge\max(2x,6/T,2)\),
\[
 \sum_{m>N}(m-1)\|P_mq\|^2
 \le E_N\|V\|_{L^2(C)}^2,\qquad
 E_N=\frac{18e^{2T}}{T}N^3e^{-NT/2} .
\tag{5}
\]
In fact on \(T/2\le t\le T\), \(\beta_m\ge m/2\) and \(\beta_mt\ge1\), so \(I_m\ge Te^{-2T}e^{mT/2}/(18m^2)\). The function \(m^3e^{-mT/2}\) decreases beyond \(6/T\). In any volume-orthonormal basis of the shell eigenspace, form the finite matrix from (1) for orders through \(N\). If its smallest eigenvalue exceeds \(E_N\), the exact form is positive definite and all single incidences distinguish the pair. All coefficients entering this test are the known circular multipliers and finitely many moments of the shell eigenfunctions. No exterior solve is needed. Its error estimate uses only the free collar width and the frequency.

## First excited clusters with two varying walls

Fix any \(0<a<1\). In the annulus \(a<r<1\), the first radial eigenvalue increases strictly with angular order. The second radial eigenvalue at order zero exceeds the first at order one. Indeed its sign-changing radial profile has distinct critical points between its three consecutive Dirichlet zeros, counting the two endpoints. Its derivative solves the order-one radial equation and vanishes at those two interior critical points. The first radial eigenvalue for order one on that shorter interval is no larger than the order-zero second energy, while on the whole interval it is strictly smaller by domain monotonicity. The first excited cluster is consequently the isolated order-one doublet. Its frequency is above \(\pi\), by applying ordinary interval Poincaré to the transformed radial operator \(-\partial_r^2+3/(4r^2)\). Thus \(H(q,q)\ge\|q\|^2/3\) there for every thickness.

This strict sign persists on all eigenspaces in the two-level cluster under independent perturbations of the following kind. The outer wall is sufficiently close to the unit circle in \(C^3\). The inner smooth solid satisfies \(B_{a-\delta}\subset K\subset B_{a+\delta}\) for sufficiently small \(\delta>0\). Its boundary can oscillate within the sandwich with unrestricted derivatives. Closeness thresholds may depend on \(a\).

To prove this, flatten the outer perturbations by diffeomorphisms converging to the identity in \(C^3\), supported in a fixed collar away from the inner solid. Min–max between concentric annuli with inner radii \(a\pm\delta\), allowing the uniformly small coefficient and mass perturbation from this pullback, gives convergence of the ordered eigenvalues. Unit shell eigenfunctions in the cluster, extended by zero, have subsequences converging weakly in \(H^1_0(B_1)\) and strongly in \(L^2\). The sandwich forces their limits to vanish in \(B_a\), and testing on compact subsets of the limiting smooth annulus gives the limiting Dirichlet equation. Energy convergence and ellipticity give strong \(H^1\) convergence. On a smaller fixed outer collar the homogeneous boundary condition and the pulled-back equation give strong \(H^2\) convergence by the boundary elliptic estimate applied to the difference, after a cutoff in the larger collar. Thus conormals converge in \(H^{1/2}\) on the outer wall. The exterior Dirichlet-to-Neumann forms converge after the same change of variables. Indeed the truncated exterior variational operators with an exact fixed reporting circle condition converge in operator norm and the limiting outgoing Dirichlet operator is invertible. Curvature and normals converge in \(C^1\). Every putative sequence losing positivity would therefore have a unit limiting dipole eigenfunction with nonpositive form, impossible by the displayed bound and boundary Cauchy uniqueness.

For example, deform both polar walls by small smooth functions invariant under rotation by \(2\pi/3\), taking each nonconstant. The isolated real two-dimensional cluster remains the nontrivial real representation of that rotation by continuity of the spectral projection. A real symmetric operator commuting with this rotation is scalar, so the first excited eigenvalue stays exactly double. These are nonspherical pairs at a genuine double resonance, with no thin-shell limit and no requirement of a mirror. The sign criterion also works for unrelated perturbations whenever the cluster stays multiple. If it splits, each simple level already excludes the required two real phases.

## Spherical outer walls in every higher dimension

Let \(n\ge3\), \(t=n/2\), and again rescale the outer radius to one. Define \(D_v\) by (1) for real order \(v\). The spherical outgoing multiplier at angular degree \(l\) has real part \(D_{l+t-1}-(t-1)\). For a degree-one conormal \(q(\omega)=a\cdot\omega\), each product \(\omega_jq\) splits into a constant and a degree-two harmonic. The total squared norm in their constant parts equals \(\|q\|^2/n\), by integrating \(\omega_i\omega_j\); the rest is in degree two. The unit sphere has curvature sum \(n-1\). Thus
\[
 \frac{H(q,q)}{\|q\|^2}=t+\tfrac1nD_{t-1}+(1-\tfrac1n)D_{t+1}
                      >\frac1n\qquad\text{if }x^2\ge t^2+9 .
\tag{6}
\]

Here are bounds proving the strict inequality without evaluating half-integer Hankel functions. Use \(M_v=|H_v^{(1)}|^2\) and abbreviate \(H_v^{(1)}\) by \(H_v\) in this paragraph. Nicholson's formula gives \(D_v<0\) for real \(v\) and \(M_{t-1}\le M_t\). The derivative recurrences give, for \(v\ge1\),
\[
 (v+D_v)M_v=x\Re(H_{v-1}\overline{H_v})=(v-1-D_{v-1})M_{v-1}>0.
\]
At \(v=1/2\) the elementary outgoing Hankel solution gives \(D_{1/2}=-1/2\). Thus \(D_{t-1}\ge-(t-1)\). Also \(D_t\le-1/2\), by (3)–(4), valid for real order with the hyperbolic-cosine expression there. Its factor \(F_t\) increases with \(y\) since \(\cosh(2tu)/\cosh u\) increases for \(u>0\) and \(2t\ge1\). The recurrence \(H_{t+1}=2tH_t/x-H_{t-1}\) now gives \(M_{t+1}/M_t\le1+4t^2/x^2\), because its squared-modulus cross term is nonpositive. Consequently
\[
 t+1+D_{t+1}= (t-D_t)M_t/M_{t+1}
   \ge \frac{t+1/2}{1+4t^2/x^2}>1.
\]
For the last step use \(x^2\ge t^2+9\). The polynomial \((t-1/2)(t^2+9)-4t^2\) is positive at \(t=1\) and its derivative \(3(t^2-3t+3)\) is positive everywhere. This proves (6). [Hankel recurrences](https://dlmf.nist.gov/10.6)

In the spherical annulus of any fixed thickness the first excited cluster is the degree-one multiplet of multiplicity \(n\). The critical-point argument above applies because the derivative of an order-zero radial eigenfunction solves the degree-one radial equation in every dimension. For the degree-one radial mode the transformation by \(r^{(n-1)/2}\) gives potential \((t^2-1/4)/r^2\). Interval Poincaré then gives \(x^2>\pi^2+t^2-1/4>t^2+9\). Thus (6) applies to the entire cluster. The sandwich argument and smooth outer-wall continuity above are dimension independent. They prove positive definiteness on every perturbed eigenspace in this cluster for nonspherical outer walls close in \(C^3\) and arbitrary smooth inner walls trapped between two sufficiently close concentric spheres about the reference inner radius. For explicit nonspherical examples retaining exact multiplicity \(n\), make both radial perturbations invariant under signed permutations of their coordinates, for instance using nonconstant multiples of \(\sum_i\omega_i^4\). The cluster carries the standard real representation by projection from the undeformed cluster. A symmetric matrix commuting with every coordinate sign change is diagonal and commuting with every coordinate permutation makes it scalar.

More generally every spherical degree \(l\ge1\) has a unique transition frequency \(x_{l,n}\), negative below and positive above, and
\[
                      \lim_{l\to\infty}\frac{x_{l,n}}{l}=\sqrt{\frac{n}{n-1}} .
\]
To see this put \(p=l/(2l+n-2)\). The normalized real-form eigenvalue on that degree is
\[
                h_{l,n}=t+pD_{l+t-2}+(1-p)D_{l+t} .
\]
For the angular weights, extend the mode to its harmonic homogeneous polynomial \(P\) of degree \(l\). The lower-degree harmonic in \(x_jP\) restricted to the sphere is \(\partial_jP/(2l+n-2)\), by subtracting \(|x|^2\partial_jP/(2l+n-2)\) to leave a harmonic polynomial of degree \(l+1\). The total \(L^2\) norm squared of \(\nabla P\) on the sphere is \([l^2+l(l+n-2)]\|P\|^2\), adding radial and tangential parts. Thus the lower-degree weight is \(p\). Distinct input degrees are orthogonal in the form since its boundary operator commutes with all rotations and hence with the spherical Laplacian, the sum of squares of the generators of rotations.

For an integer order at least one, strict frequency monotonicity of \(D_v\) was proved above. For \(v=j+1/2\), \(j\ge1\), \(F_v(y)=\cosh((2j+1)u)/\cosh u\) with \(y=\sinh^2u\) is a degree-\(j\) polynomial in \(y\). Its \(j\) roots are \(-\sin^2((2i-1)\pi/(4j+2))\), \(1\le i\le j\), as follows by taking imaginary \(u\). A product of these positive affine factors has a strictly convex logarithm as a function of \(\log y\). Formula (3) and Hölder give the same strict frequency monotonicity, with the exceptional \(v=1/2\) multiplier constant. Thus \(h_{l,n}\) is strictly increasing. Its small-frequency limit is \(1-l-(n-2)/(2l+n-2)<0\), from \(D_v\to-v\), and its large-frequency limit is \(t-1/2>0\). This proves the unique transition. In (3)–(4) with \(x=cl\), fixed \(c>1\), both orders have ratio to \(x\) tending to \(1/c\). The same dominated-convergence proof as in the plane gives the limit \(t-1/(2(1-c^{-2}))\), yielding the stated ratio. For degree zero the scalar is \(t+D_t\), which is positive at every \(x>0\) by the recurrence estimate above.

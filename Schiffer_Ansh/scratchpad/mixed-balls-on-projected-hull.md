# All mixed balls centered on the boundary of their center hull

**Stronger result, Experiments 4–6.** One prescribed traveling wave at any \(k>0\) determines every sound-soft or sound-hard ball whose center belongs to the boundary in \(\mathbb R^n\) of the convex hull of all centers, among all finite mixed ball arrays. The incident direction and the orientation of the supporting hyperplane are arbitrary. In particular every array whose centers lie in an affine hyperplane, at any arrangement within it, is identified with unknown competing count, radii and labels. Every true array of at most \(n+1\) mixed balls also has this guarantee: either all centers lie in a hyperplane, or there are \(n+1\) affinely independent vertices. More generally, if every true center belongs to the hull boundary, every true ball is recovered, and Experiment 3 rules out extra rival balls.

**Theorem.** Fix one traveling plane wave with wave number \(k>0\), direction \(d\), and its full complex far field in \(\mathbb R^n\), \(n\ge2\). The true scatterer consists of any finite collection of pairwise disjoint closed balls of positive radius, with individually unknown sound-soft or sound-hard labels. Write \(H\) for the convex hull of their centers. Whenever a supporting hyperplane of \(H\) is parallel to \(d\), the exact data determine every whole ball centered on that hyperplane, including its label, among all finite mixed ball arrays of arbitrary count. Equivalently this recovers every center whose projection onto \(d^\perp\) belongs to the boundary in \(d^\perp\) of the projected hull, together with its radius and label.

If every true center is recovered this way, there are no extra rival balls. In particular uniqueness holds for **all** directions whenever \(\dim\operatorname{aff}H\le n-2\). This covers every arbitrarily long collinear mixed array in three dimensions and every coplanar mixed array in dimension four, at all positive frequencies and without a gap or radius scale. It also identifies every array with codimension-one center hull and incidence parallel to that affine hull. The comparison class consists of finite ball arrays.

**Finite-count corollary.** Every true array of at most \(n\) mixed balls in dimension \(n\ge3\) is identified against all finite ball arrays, with no prior bound on the number of rivals' components. If its center hull has dimension at least \(n-1\), there are exactly \(n\) affinely independent centers, all vertices, and the earlier convex-carrier theorem applies directly. Every other case has codimension at least two.

## Experiment 1. The hard radial reflection kernel at large radius

We use the [radial reflection and convex carrier theorem](hard-ball-arrays.md), and adapt the positive-kernel method for a [planar soft circle](collinear-disk-growth.md). Put \(b=(n-2)/2,\ q=k^2a^2\) for one ball \(B(c,a)\). Let \(v(s,\omega)=e^{bs}U(c+ae^s\omega)\). On a real ray where the segment of the continued exterior field is available,
\[
 v(-t)=\sigma\left(v(t)+\int_0^t K(t,s)v(s)\,ds\right),\qquad
 \sigma=+1\ ({\rm hard}),\quad -1\ ({\rm soft}).
\]
The kernel potential difference has no dimension term. In characteristic variables \(A=(t+s)/2,\ B=(t-s)/2\), put \(X(A)=\cosh(2A)-1,\ Y(B)=(1-e^{-2B})/2\), \(P(A,B)=qX'(A)Y'(B)\ge0\). Write \(K(A,B)\) for the same kernel in these coordinates. In the hard case its exact integral equations from the Robin log-radius boundary \(v_t(0)=b v(0)\) are
\[
\begin{split}
 K(A,B)&=g(A)-g(B)+h(B)+\int_B^A\int_0^B P(u,v)K(u,v)\,dv\,du,\\
 g(A)&=-2b+\tfrac q2 X(A),\\
 h(B)&=e^{-2bB}g(0)+2\int_0^B e^{-2b(B-u)}
       \left(g'(u)+\int_0^uP(u,v)K(u,v)\,dv\right)du .
\end{split}                                                       \tag{1}
\]
Here \(h(B)=K(B,B)\). The soft equation has \(g=qX/2\) and \(h=0\).

For the hard diagonal fix \(B_1\ge0\), work first on \(0\le B\le A\le B_1\), and substitute the last equation into the first. The absolute value of the free term is at most \(C e^{2B_1}\), since \(b\ge0\). For the absolute integral terms, symmetrize \(P|K|\) by interchanging its two arguments below the other diagonal. The two triangle copies \(2\int_0^B\int_0^u P|K|\) fill \([0,B]^2\), and the other integral fills \([B,A]\times[0,B]\). The resulting majorant inequality extends symmetrically to the full square with kernel bounded by \(C e^{2B_1}\). Ordered-simplex Picard iteration gives
\[
 |h(B_1)|\le C e^{2B_1} I_0(C B_1 e^{B_1}).
\]
Bound the first line of (1) again, now treating \(h\) as known and majorizing its remaining nonnegative integral operator by rectangles. Its \(j\)-th iterate on 1 is bounded by \((q X(A)Y(B))^j/(j!)^2\). Since \(B\le t/2,\ A\le t\), both labels satisfy the uniform bound
\[
 |K(t,s)|\le \exp\!\big(C(1+t)e^{t/2}\big)
                   I_0\big(2\sqrt{qX(A)Y(B)}\big).                         \tag{2}
\]
For \(u=e^{s-t}\in[e^{-t},1]\) one has \(2\sqrt{XY}\le e^t\sqrt{u(1-u)}\). Its maximum is \(e^t/2\), attained asymptotically at \(u=1/2\).

To exclude cancellations in the hard kernel, fix any finite \(B_0\). For \(0\le B\le B_0,\ A\ge B\), the free term in the first line of (1) is at least \(-M\) with \(M\ge1\). Choose \(A_0>B_0\) large enough that it is at least \(3M+2\) on \(A\ge A_0\). The integral resolvent is positive. For its positive source on \(A\ge A_0\), restrict each \(A\)-integration to \(A'\ge A_0\); since \(B\le B_0<A_0\), the rectangle \([A_0,A]\times[0,B]\) and all succeeding ordered subrectangles lie in the original integration domain. For the negative constant majorize each integral by its full rectangle. Thus
\[
 K(A,B)\ \ge\
 (3M+2) I_0\big(2\sqrt{q(X(A)-X(A_0))Y(B)}\big)
 -M I_0\big(2\sqrt{qX(A)Y(B)}\big) \quad(A\ge A_0).                       \tag{3}
\]
The two Bessel arguments differ by \(O(1/\sqrt{X(A)})\) uniformly on this \(B\)-range, and \(0\le(\log I_0)'=I_1/I_0\le1\). Their ratio tends uniformly to one. In particular \(K\) is positive and at least its principal \(I_0\) factor on every fixed interval \(1/4\le u\le3/4\) for large \(t\). The complementary region in \(u\) has strictly smaller limiting coefficient by (2), at most \(\sqrt q\,\sqrt 3/4<\sqrt q/2\). Within the positive interval, each fixed neighborhood of \(u=1/2\) has positive \(s\)-length; \(e^{-t}2\sqrt{XY}\to\sqrt{u(1-u)}\) uniformly there. The same comparison applies to the soft kernel with its simpler nonnegative source. [Modified Bessel integral](https://dlmf.nist.gov/10.32)

**What worked.** The hard Robin kernel can start negative. Its entire diagonal contribution has logarithm \(O(t e^{t/2})\), while positivity in the fixed interval containing the maximum gives growth with logarithm \((ka/2+o(1))e^t\). **Limit.** This argument uses the actual sign only on real rays whose long input portion has a common pressure phase.

## Experiment 2. Sharp growth at each center of a supporting hyperplane

Let \(\Pi\) be a supporting hyperplane of \(H\) with unit outward normal \(e\perp d\). Write \(x=x_\Pi+y e\) with positive exterior height \(y\). The reflection theorem gives single-valued continuation of the measured total field away from a union of compact convex carriers strictly inside the respective balls, each in \(H\). A carrier whose center lies strictly below \(\Pi\) stays a positive distance below it: the Kelvin iteration for that carrier takes convex hulls of \(c_i\) and points \((1-\tau)c_i+\tau z\), \(z\) in another carrier, with \(\tau\le\rho<1\) uniformly by strict ball separation. The limiting recursion follows by continuity for decreasing compacts under inversion and convex hull. Thus all continuations are regular on the open upper half-space, and near \(\Pi\) the only possible singularities lie in shrunken balls of the centers on \(\Pi\).

At such a center \(c\), the incident pressure equals \(P_0=e^{ikd\cdot c}\) all along \(c+r e\). The true total along the outward ray is bounded and tends to \(P_0\) as \(r\to+\infty\). The finite continuation segments used by reflection also remain regular since they have positive height. After rotation by \(\overline P_0\), the input pressure has real part at least \(1/2\) throughout the saddle interval \(1/4\le e^{s-t}\le3/4\) for large \(t\). The factors \(e^{bt},e^{bs}\) from returning to \(U\) are positive and cost only \(O(t)\) in the logarithm. Apply the lower bound (3) in smaller fixed neighborhoods of \(u=1/2\), retaining positivity in the entire saddle interval. Bound everything outside the saddle in absolute value by (2), with strictly smaller exponential coefficient; the single endpoint term has only logarithmic cost \(O(t)\). Applying (2) for the overall upper bound and writing \(r=ae^{-t}\) gives the exact limit
\[
           \lim_{r\downarrow0} r\log |U(c+r e)|=ka^2/2 .                   \tag{4}
\]

**What worked.** A supporting normal perpendicular to the prescribed incidence makes the far physical pressure asymptotically constant on the ray, for both labels in any dimension. Near-field multiple scattering may have arbitrary phase on bounded parts of the ray.

## Experiment 3. The depth envelope and reverse inclusion

On \(\Pi\) define the common measured rate
\[
 A(x)=\limsup_{x'\to x,\ y\downarrow0}y\log^+|U(x'+ye)|,\qquad x'\in\Pi.
\]
Here is the height estimate, with dimension-independent details. Choose radii \(b_i'<a_i\) strictly enclosing the shrunken carrier of each ball centered on \(\Pi\). Off these open balls the continuation is uniformly bounded on the closed upper half-space, by outgoing decay outside a fixed large ball and compact regularity in the remainder. Put \(M(h)=\max(1,\sup_{y\ge h}|U|)\). At a point inside a shrunken ball, reflection for true radial distance \(r\ge y\) samples radii from \(a_i\) to \(a_i^2/r\), whose heights are at least \(ya_i/r\ge\Lambda h,\ \Lambda=\min_i a_i/b_i'>1\). Equation (2) and the dimension prefactors then give \(\log M(h)\le C/h+\log M(\Lambda h)\) near zero. Iteration yields \(O(1/h)\). If there are no centers on \(\Pi\), the rate is zero.

At \(x=c_i\), let \(x'+ye\to c_i\). In (2) the exponent is at most \(ka_i^2/(2r)+o(1/r)\); all prefactors have smaller order. The input supremum costs at most \(C r/(ya_i)+O(1)\) in its log. Multiply by \(y\le r\) and let \(r\to0\). This proves \(A(c_i)\le ka_i^2/2\), with equality by (4).

At a noncenter point \(x\) of the same shrunken footprint, set \(r=|x-c_i|>0,\ \sigma=(x-c_i)/r\in T\Pi\). All kernels and dimensions' prefactors stay bounded on the finite sampled radial range. Compactness of the sampled radii, applied to a sequence realizing the limsup, therefore gives
\[
     A(x)\le\max_{a_i\le s\le a_i^2/r}
                     \frac r s\, A(c_i+s\sigma).
\]
If the maximizing term is positive, \(z=c_i+s\sigma\) lies inside another ball \(j\) centered on \(\Pi\). Its depth \(\delta_j(z)=a_j-|z-c_j|\) is strictly less than \(s-a_i\), since the disjoint balls have positive gap (triangle inequality with their centers). Also \(r(s-a_i)^2/s\le(a_i-r)^2\), from \(rs\le a_i^2\) and \(s\ge a_i\). The bounded nonnegative upper-semicontinuous rate has compact support within the disjoint shrunken footprints. A positive maximum of \(A/\delta_i^2\) over them cannot be attained at a noncenter: the transfer would bound it strictly below its own maximum. Hence
\[
    A(x)\le \tfrac k2(a_i-|x-c_i|)^2
\]
on each footprint and \(A=0\) off them.

The two candidates have the same intrinsic \(H\), and therefore the same eligible support planes. Their fields agree throughout the upper half-space by continuation from infinity. Each true center \(c_i\in\Pi\) has \(A(c_i)=ka_i^2/2\), so there must be a rival ball also centered on \(\Pi\) whose depth at \(c_i\) is at least \(a_i\). This is containment of the entire true ball in that rival ball. Reversing labels gives a containing true ball in turn. Positive separation within each array makes the two containments equalities. Different labels on an identified sphere give zero Cauchy data on an outward cap in the upper half-space. If every true ball was recovered, any extra rival ball lies wholly in the true fluid, where an entire ball solution regular at the rival center and satisfying its homogeneous condition has only finitely many spherical harmonics. Their regular radial Bessel continuations all decay at real infinity, contradicting the traveling plane. This last argument is detailed in [the convex carrier proof, §4](hard-ball-arrays.md).

**What worked.** The maximum principle for the measured growth rate uses physical depth rather than the dimension of the face. No other centers, radii, or labels need to be known. **Limit.** A center in the interior of a full-dimensional projection need not lie on any supporting plane parallel to \(d\). The argument gives no sharp depth value there.

The shell worktree independently checked the Robin diagonal and saddle estimates, positive physical phase, squared-depth comparison, and finite-harmonic exclusion of extra balls.

## Experiment 4. Complex radial kernel with its leading coefficient

Continue to write \(T=e^t,\ u=e^{s-t},\ A=t+\tfrac12\log u,\ B=-\tfrac12\log u\). The transformation in Experiment 1 gives
\[
        X=(T^2u+T^{-2}/u)/2-1,\qquad Y=(1-u)/2,\qquad K_{XY}=qK .
\]
The third identity holds first away from \(X'(A)=0\) and extends in the formula below. The diagonal of (1) is entire in \(B\). To see this, complex-scale a real characteristic triangle by \(w\), taking \(A=w a', B=w b'\) with \(0\le b'\le a'\le1\). On any compact disk in \(w\), the integrands, all integration scale factors and the diagonal exponentials are uniformly bounded. Symmetrizing the two ordered regions as in Experiment 1 gives uniform Picard majorants \(C_R^j/(j!)^2\) for the successive two-variable terms, after elimination of \(h\) in the original pair. This proves that \(h(w)=K(w,w)\) is entire, by uniform convergence of holomorphic functions. With \(h\) now known, the first equation (1) shows \(K(A,B)\) is entire jointly: in its iterates the \(B\) integrations are nested from zero, giving \(1/j!\), while all \(A\) integration endpoints remain in the compact convex disk containing the starting \(A,B,0\). Bound their path lengths by the diameter of the disk. The same statements hold for the soft kernel.

Choose any fixed \(A_*>0\), put \(X_*=X(A_*)\), and set \(H(Y)=K(A_*,-\tfrac12\log(1-2Y))\). This is holomorphic whenever \(1-2Y\) avoids the nonpositive real ray, with the physical logarithm. Write \(G_*=g(A_*)\) and \(Z=2\sqrt{q(X-X_*)Y}\). The exact Goursat solution is
\[
\begin{split}
 K(X,Y)={}&G_* I_0(Z)+\frac q2(X-X_*)\frac{I_1(Z)}{\sqrt{q(X-X_*)Y}}\\
          &+Y\int_0^1 H'(\tau Y) I_0\big(Z\sqrt{1-\tau}\big)\,d\tau .           \tag{5}
\end{split}
\]
Indeed its data along \(Y=0\) are \(G_*+q(X-X_*)/2\) for either label, and along \(X=X_*\) they are \(H(Y)\); the Bessel series solves the constant-coefficient equation with these data. The expression is entire in \(X\). It matches the actual kernel by the real Goursat identity and holomorphic uniqueness. Formula (5) is valid along any indicated segment \(\tau Y\) for which \(1-2\tau Y\) avoids the cut.

Parametrize \(u=(1+\cos\theta)/2\). Fix \(0<\epsilon<\pi/4\) and any fixed finite range \(\epsilon\le\Re\theta\le\pi-\epsilon,\ |\Im\theta|\le H_0\). Both \(u\) and its segment to 1 stay in a compact set avoiding the cut and zero. Here
\[
 Z=kaT\sin\theta/2+O(T^{-1}),\qquad \Re Z\ge c_{\epsilon}T ,
\]
with the square root chosen by the real interval. The integral representation gives \(|I_0(Z\sqrt{1-\tau})|\le e^{\sqrt{1-\tau}\Re Z}\), and the fixed-order Bessel asymptotic \(I_1(Z)=e^Z(2\pi Z)^{-1/2}(1+O(1/T))\) holds uniformly in this closed right sector. Equation (5) therefore gives
\[
 K(t,s)=T^{1/2}\exp(kaT\sin\theta/2)
          \{a_0(\theta)+O(T^{-1/2})\}.                                        \tag{6}
\]
The leading coefficient is analytic and nowhere zero on this rectangle: it is supplied by the nonzero factor \(q(X-X_*)/2\sim qT^2u/4\) divided by a nonzero multiple of \(Z^{3/2}\). The two other terms in (5) cost \(O(e^{\Re Z})\). Constants in (6) may depend on \(\epsilon,H_0\). [Modified Bessel asymptotics](https://dlmf.nist.gov/10.40)

**What worked.** The variable-coefficient reflection PDE becomes one constant-coefficient characteristic equation, and both physical labels have exactly the same nonzero linearly growing characteristic datum. Controlling the Bessel functions by the real part of their argument preserves the oscillatory cancellation needed at oblique incidence.

## Experiment 5. Different saddle points for incident and outgoing pressure

Now let \(e\) be **any** supporting normal, and choose a real ray direction \(\omega\) with \(e\cdot\omega>0\) at a true center \(c\) of radius \(a\) in its supporting plane. Write \(\beta=d\cdot\omega\). With \(r=a/T\), the reflection formula samples total values at physical radius \(aTu\) and has the factors \(T^b(Tu)^b\,du/u\) in its integral. The incident term there is \(P_0\exp(ikaT\beta u)\). The two small endpoint pieces \(0\le\theta\le\epsilon\) and \(\pi-\epsilon\le\theta\le\pi\), restricted to \(u\ge T^{-1}\), have upper logarithmic rate \(O(\epsilon)T+o(T)\) by (2). For \(\omega\) in a compact upper cap the full input in these pieces is uniformly bounded: its physical height is at least \(a\, e\cdot\omega>0\). For \(u\) between the endpoints the physical radius diverges uniformly. Split exact input there into incident and scattered terms.

For \(-1<\beta<1\), substitute \(\theta=v-i\eta\) with \(\eta=\operatorname{artanh}(\beta)\). Holomorphic contour deformation on the truncated interval is valid by (5). The combined leading exponential becomes
\[
 \exp\!\left(\frac{ikaT\beta}{2}+
             \frac{kaT}{2}\sqrt{1-\beta^2}\,\sin v\right).
\]
On the vertical sides of the truncated rectangle the real coefficient in the exponent is at most \(C_\eta\sin\epsilon\), because at general shift \(h\) the real coefficient before \(kaT/2\) is \(\sin v(\cosh h-\beta\sinh h)\). Choose \(\epsilon\) sufficiently small. The horizontal integral has a unique, nondegenerate real maximum at \(v=\pi/2\). Equation (6), \(u^{b-1}\,du/d\theta\ne0\) there, and the ordinary one-dimensional Laplace asymptotic give
\[
 \text{incident saddle}=
    T^{2b}e^{ikaT\beta/2} e^{kaT\sqrt{1-\beta^2}/2}
       \big(C_{\omega}+o(1)\big),\qquad C_{\omega}\ne0.                      \tag{7}
\]
The factor \(\sigma P_0\) only changes the nonzero constant. The uniform relative error \(O(T^{-1/2})\) in the amplitude has this same fractional bound after the real Laplace integral. The endpoint \(v(t)\) of the reflection formula is polynomially bounded on the real ray.

For the scattered input use its **own** deformation \(\theta=v-iH_0\), \(H_0>0\), preserving positive \(\Im u\). For every compact \(\theta\)-rectangle of this form the exterior compact-source Green representation gives
\[
 |U^s(c+aTu\omega)|\le C(1+T)^C \exp(-kaT\Im u).
\]
Indeed the complex distance to each bounded source on the chosen outgoing branch is \(aTu-\omega\cdot(y-c)+O(1/T)\), uniformly on the compact set of \(u\)'s, and the outgoing fundamental solution and its needed derivatives obey the resulting large-argument Hankel estimate there. The source surface can be a single large real enclosing sphere. The angle of \(u\) stays in \((-\pi,\pi)\) with a margin depending on the fixed contour. This deformation uses no analytic continuation through any physical obstacle. Thus the scattered integral on the shifted horizontal has exponential coefficient at most \(ka e^{-H_0}/2\); on its vertical sides it is \(O_{H_0}(\epsilon)\). For any desired positive bound first choose \(H_0\) large, then \(\epsilon\) small. Its contribution and the real tails cannot cancel (7). In particular
\[
 \lim_{r\downarrow0}r\log |U(c+r\omega)|
          =\frac{ka^2}{2}\sqrt{1-(d\cdot\omega)^2}
       \quad(e\cdot\omega>0,\ |d\cdot\omega|<1).                            \tag{8}
\]
When \(|\beta|=1\), the same large fixed shift with the appropriate sign for the incident contribution gives upper first-order rate zero. Only the upper bound is needed at these directions.

**What worked.** On its own outward contour the scattered field carries the radial phase \(e^{ikR}\), with the limiting endpoint parameter \(+1\). Its reflected exponential rate is zero; the traveling wave has a different interior saddle with nonzero coefficient. Keeping the two deformations separate also covers negative \(\beta\).

## Experiment 6. Uniform directional bound and all supporting hyperplanes

For a sequence of physical evaluation points approaching \(c\), pass to a limiting direction \(\omega_*\) of their rays. If \(e\cdot\omega_*=0\), (2) and the height supremum bound of Experiment 3 give zero upper height rate, since \(y/r\to0\) and the log input bound costs only \(O(r)\) after multiplication by \(y\). If \(e\cdot\omega_*>0\), all rays eventually stay in a compact upper cap. For \(|d\cdot\omega_*|<1\), use the **fixed** shift \(\operatorname{artanh}(d\cdot\omega_*)\) in the upper estimate. The horizontal real exponent and all contour bounds vary continuously in \(\beta\); no lower asymptotic uniform in direction is required. At \(|d\cdot\omega_*|=1\) use arbitrarily large fixed shifts of its sign and then take the limit in the sequence. The outgoing upper bound remains uniform in the real orientations on that compact cap, as seen from the same compact-source representation. Therefore (8) and the upper bounds give the exact common height rate
\[
\begin{split}
 A(c)&=\frac{ka^2}{2}
       \max_{|\omega|=1,\ e\cdot\omega\ge0}(e\cdot\omega)
                           \sqrt{1-(d\cdot\omega)^2}\\
     &=\frac{ka^2}{4}\left(1+\sqrt{1-(d\cdot e)^2}\right).                   \tag{9}
\end{split}
\]
For the elementary maximization choose the maximizing unit tangent direction for the projection of \(\omega\) onto \(d^\perp\), and maximize \((e\cdot\omega)(v\cdot\omega)\) over unit \(\omega\) and \(v\perp d\). The top eigenvalue of the symmetric product of two unit vectors is \((1+e\cdot v)/2\); maximizing over \(v\) gives (9). A maximizing \(\omega\) has positive height component and \(|d\cdot\omega|<1\), so (8) supplies the lower bound.

The factor in (9) divided by \(a^2\) is strictly positive, the same at all centers on a given support plane, and independent of either wall label. Plug it into the noncenter depth maximum calculation of Experiment 3 instead of \(k/2\); both candidates have exactly the same factor. The two containments and recovery of all labels now hold for this **arbitrary** supporting hyperplane. Every boundary point of a compact convex hull has such a hyperplane. This proves the stronger theorem at the top of the note.

**What worked.** Angular optimization converts the nonaxial rate loss into a single common multiplicative constant in the squared-depth comparison. **Limit.** A center strictly inside a full-dimensional center hull in \(\mathbb R^n\) has no supporting hyperplane through it. The conclusion for such centers still requires a different argument.

## Experiment 7. Independent spherical-wave check

We evaluated the ordinary three-dimensional soft and hard unit-sphere partial waves at \(k=a=1\) from their Bessel boundary quotients, independently of the reflection computation. To remove the known polynomial factor in (7) we formed slopes of \(\log|U(c+\omega/T)|-\log T\). The following table compares the predicted rate with the slopes over \(60\le T\le80\). [Reproducible calculation](check-mixed-ball-center-saddle.js)

| \(d\cdot\omega\) | Predicted | Soft | Hard |
|---:|---:|---:|---:|
| 0 | 0.500000 | 0.500271 | 0.500698 |
| 0.4 | 0.458258 | 0.458493 | 0.458883 |
| \(1/\sqrt2\) | 0.353553 | 0.353698 | 0.353994 |
| 0.8 | 0.300000 | 0.300094 | 0.300342 |

**What worked.** For all eight label/direction combinations the errors decreased on the successive intervals \([20,40]\), \([40,60]\), and \([60,80]\). **Limit.** Double precision eventually loses accuracy through cancellation at more axial directions. The numerical experiment checks the single-sphere asymptotic, and the proof treats the additional multiple-scattering term.

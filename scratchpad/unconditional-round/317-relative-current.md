# Clockwise pressure traces and the width of an opposed excursion

Let \(C\) be a bounded nonzero chamber of a planar or higher-dimensional sound-soft field for the prescribed incident wave \(p=e^{ikd\cdot x}\), \(|d|=1\). All sizes are allowed. For any constant clock angle \(\alpha\), put \(V=a+ib=e^{-i\alpha}\bar p U\) in \(C\) and extend \(V\) by zero elsewhere. Its real quadratures belong to \(H^1_0(C)\). The formulas below also hold for a bounded Dirichlet eigenfunction at \(k^2\) on any bounded open set; independence of its two physical quadratures is needed only to guarantee chamber winding. The scalar results improve as the measured pressure excursion extends farther in the negative real direction relative to its span in the imaginary direction.

## Signed winding along incident lines

For almost every \(y\in d^\perp\), the complex pressure trace \(\gamma_y(s)=V(y+sd)\) is an absolutely continuous rectifiable loop based at zero, oriented by increasing \(s\). Write \(n_y(z)\) for its ordinary counterclockwise winding about \(z\) off its image, and put \(W(z)=\int_{d^\perp}n_y(z)\,dy\) almost everywhere in the complex target plane. If \(H=\{\operatorname{Re} z<-t\}\), \(t\ge0\), then
\[
            -2k\int_H W(z)\,d^2z
                =\int_{C\cap\{a<-t\}}|\nabla a|^2\,dx .              \tag{1}
\]
A constant rotation gives every target half-plane whose interior omits the origin. The identity on its complementary half-plane follows by subtraction from the whole-plane identity. For the original carrier \(\alpha=0\), \(a<-t\) entails \(|w|>1+t\). Every nonempty opposed open target cap that is a half-plane and meets \(V(C)\) therefore contains a positive-area set of targets of **negative averaged winding**. In particular a positive-measure family of incident-parallel traces winds clockwise about targets there. This is a signed order condition on the complex pressures along straight lines of the prescribed experiment.

Subtracting parallel half-planes gives the same identity for every target strip. In differential form the entire Radon transform of \(W\) has a sign. For each target unit vector \(q\), set \(a_q=q\cdot V\). Fubini and spatial coarea give, for almost every real \(u\),
\[
    -2k\int_{q\cdot z=u}W(z)\,d\mathcal H^1(z)
     =\int_{C\cap\{a_q=u\}}|\nabla a_q|\,d\mathcal H^{n-1}.
\]
In particular every open strip meeting the pressure range on a connected nonzero chamber contains clockwise winding on a positive-area set of targets. This follows from the same analyticity argument as the half-plane assertion below.

In fact the closed convex hull of the essential support of \([W]_-\) is exactly the closed convex hull of \(V(C)\cup\{0\}\). To see this, the winding vanishes outside the latter hull. Every half-plane meeting \(V(C)\) has positive \(\int|\nabla a|^2\) on its inverse image, after choosing its oriented real coordinate \(a\). Otherwise \(a\) would be constant on an open ball and hence on the connected chamber by analyticity. Its zero Dirichlet condition and gauged equation would then imply \(a=0\), \(\partial_d b=0\) in \(C\), and \(b=0\) by bounded support and zero extension. Half-planes containing just the base point from the closure also meet \(V(C)\), since zero belongs to the closure of the range by the zero trace. The separating hyperplane theorem and (1) now give the equality of hulls.

For a proof retaining all target directions, define the symmetric matrix-valued measure \(\Gamma=V_*(DV\,DV^T\,dx)\), with the two target components as rows of \(DV\). The global target relation is
\[
              \int DF :d\Gamma=-2k\int W(z)\,\operatorname{div}F(z)\,d^2z       \tag{2}
\]
for smooth compactly supported target vector fields \(F=(F_1,F_2)\). The weak equations are \(\Delta a=2k\,\partial_d b,\ \Delta b=-2k\,\partial_d a\) in \(C\). Test them with \(F(V)-F(0)\), which has zero Dirichlet trace. Constants make no contribution to the integrals of the longitudinal derivatives of the zero extension. Along each incidence line the remaining pairing is the integral of \(F_1\,db-F_2\,da\), giving (2) by the planar winding formula.

Here is a direct justification of the winding formula and its integrability. Close the loop outside a fixed interval having \(\gamma_y=0\) at both ends. Its radial cone \((\sigma,s)\mapsto\sigma\gamma_y(s)\), \(0\le\sigma\le1\), gives
\[
  \int_{\mathbb C}|n_y(z)|\,d^2z
         \le \tfrac12\int|\gamma_y(s)|\,|\gamma_y'(s)|\,ds.
\]
Indeed parametrize a rectifiable loop by arclength, so the cone map on the parameter rectangle is Lipschitz. Its signed degree equals the winding away from the image of the boundary, a set of planar area zero. The area formula bounds the absolute degree by the integral of the absolute Jacobian. Stokes on the same cone gives the claimed one-form identity. Fubini and Cauchy–Schwarz bound the integral of the right side over \(y\) by \(\|V\|_2\|\partial_d V\|_2/2\). The winding is measurable, for example by its usual line-integral formula away from the loop. To recover (1) in (2), use \(F=(\min(\operatorname{Re} z+t,0),0)\), smoothing and cutting it off outside a disk containing the bounded range of \(V\). Dirichlet heat domination gives the required bound on \(U\). The derivative limit holds in the spatial integral since \(\nabla a=0\) almost everywhere on \(a=-t\). The line \(\operatorname{Re}z=-t\) is null for \(W(z)\,d^2z\). As a check, \(F=(\operatorname{Re}z,0)\) gives \(-2k\int W=\int_C|\nabla a|^2=k^2\int_C|U|^2\), recovering the known global quadrature formula. [Global demodulated gradient identity](169-chamber-phase-mass.md)

## The spectrum and straight-line width of each negative component

Fix one component \(D\) of \(\{x\in C:a(x)<0\}\) and a depth \(t\ge0\). Write \(D_t=D\cap\{a<-t\}\) and \(h=\sup_D(-a)\). For \(0\le t<h\) let \(f=(-a-t)_+\) on \(D\), extended by zero. It belongs to \(H^1_0(D_t)\). This follows by Lipschitz truncation, the quasi-everywhere zero-extension characterization and projection to the chosen component of the original sign set. The construction works for irregular chamber walls. On almost every incidence line, split \(D_t\) into its open intervals \(I\). Denote by \(\langle b\rangle_I\) the average on that interval and set
\[
             S_t=\int_{d^\perp}\sum_I\int_I|b-\langle b\rangle_I|^2\,ds\,dy .
\]
Then
\[
 \lambda_1(D_t)<\frac{4k^2 S_t}{\int_{D_t}f^2},\qquad
 L_e(D_t)>\frac{\pi}{2k}\left(\frac{\int_{D_t}f^2}{S_t}\right)^{1/2}
                      \quad\text{for every unit }e,                  \tag{3}
\]
where \(L_e\) is the essential supremum of lengths of connected intervals on lines parallel to \(e\). Testing \(\Delta a=2k\partial_d b\) with the negative truncation gives \(\|\nabla f\|_2^2=-2k\int b\,\partial_d f\). On each of the incidence intervals \(f\) has zero endpoint traces. To verify this for a rough wall, take smooth compactly supported approximants in \(H^1_0(D_t)\) and pass on almost every line in the one-dimensional \(H^1\) norm along a subsequence. Hence the interval means can be subtracted. Cauchy–Schwarz and \(\|\partial_d f\|_2<\|\nabla f\|_2\) give the first claim. Strictness follows because a boundedly supported nonzero function in dimension at least two has positive derivative energy transverse to \(d\). The one-dimensional Dirichlet inequality on lines parallel to \(e\) gives the second.

## How deep a small component can go

Let \(V_t=|D_t|\), let \(\omega_n\) be unit-ball volume, and define \(\Omega_t=\sup_{D_t} b-\inf_{D_t} b\) for \(t<h\). The following bound uses only the depth and transverse extent of the **complex values**:
\[
       \left(\frac{V_t}{\omega_n}\right)^{1/n}
          \ge \frac1k\int_t^h\frac{du}{\Omega_u}
          \ge \frac{h-t}{k\Omega_t}.                                 \tag{4}
\]
For the level-set proof, use the zero extension of \(f_0=(-a)_+\mathbf1_D\). For almost every \(u>0\) its superlevel \(D_u\) has perimeter \(P_u\) and the outward unit normal on its reduced boundary is \(\nu=\nabla a/|\nabla a|\) at the interior regular points. Testing the equation at these levels gives
\[
 \int_{\partial^*D_u}|\nabla a|\,dS
    =2k\int_{D_u}\partial_d b
    =2k\int_{\partial^*D_u} b\,d\cdot\nu\,dS
    \le k\Omega_u P_u .                                               \tag{5}
\]
One obtains the equalities by testing with a linear ramp in \(f_0\) between \(u\) and \(u+\delta\) and passing by coarea. Apply the same ramp to integrate \(\partial_d b\) by parts. The integral of \(d\cdot\nu\) is zero by bounded support, allowing subtraction of the midpoint of the \(b\)-range. For rough boundaries the coarea integrals at almost every positive level are supported inside \(D\): apply Sobolev coarea to the zero extension of \(f_0\), whose derivative vanishes almost everywhere off \(D\). Inside \(D\) the fields are analytic. At a regular point of the level, values of \(b\) there are limits of values in \(D_u\). These arguments justify the use of \(\Omega_u\) in (5). In particular the integrated downstream value of \(b\) exceeds its upstream value when summed over the component's incidence-line intervals at this depth, since their total difference integrates to \(\int_{D_u}\partial_d b>0\).

Nonconstancy and analyticity give \(|\nabla a|>0\) almost everywhere in \(D\). Coarea yields \(-V_u'=\int_{\partial^*D_u}|\nabla a|^{-1}\,dS\) almost everywhere and absolute continuity of \(V_u\) on positive level intervals. The isoperimetric and Cauchy–Schwarz inequalities with (5) give
\[
 n\omega_n^{1/n}V_u^{1-1/n}\le P_u\le k\Omega_u(-V_u').
\]
Integrate the derivative of \(V_u^{1/n}\) and take the limit up to \(h\). The highest level has area zero by analyticity; monotone convergence also permits \(t=0\). This proves (4). All the estimates permit changes of topology with \(u\).

The fixed incident direction improves the right sides of (4) by a dimension-dependent factor. Put \(Q=\int_{\partial^*D_u}|d\cdot\nu|\,dS\) and \(P=P_u\). The last bound of (5) is actually \(k\Omega_u Q\), so that \(P^2/Q\le k\Omega_u(-V_u')\). For \(0<c<1\), let \(T\) be the positive linear map having eigenvalue \(1-c\) along \(d\) and \(\sqrt{1-c}\) transversely. The elementary inequality
\[
    (1-cx)^2-(1-c)(1-cx^2)=c(1-x)^2\ge0,\qquad 0\le x\le1,
\]
gives \(P-cQ\ge\int_{\partial^*D_u}|T\nu|\,dS\). The linear area formula makes the last integral \(\det(T)\,P(T^{-1}D_u)\). Euclidean isoperimetry on the transformed set and \((P-2cQ)^2\ge0\) consequently give
\[
 \frac{P^2}{Q}\ge 4c(P-cQ)
     \ge 4c(1-c)^{(n+1)/(2n)}\,n\omega_n^{1/n} V_u^{1-1/n}.
\]
Thus (4) holds with a multiplier \(4c(1-c)^{(n+1)/(2n)}\) on both right sides, optimized at \(c=2n/(3n+1)\). Even \(c=1/2\) gives the factor \(2^{(n-1)/(2n)}>1\).

An open continuation mask containing the proposed component must permit the straight chords and volume in (3)–(4), with upper bounds for the unobserved \(b\)-variation when needed. At \(\alpha=0\) every positive depth is strictly inside the measured superunit excursion wherever the native field is available. These constraints depend on the actual complex values. Local primitive doublets can have arbitrarily small superunit volume at frequency one as their enclosures grow; the ratio in (4) may then degenerate. The closed-line winding law gives an order condition beyond an excursion-volume count, but neither it nor the width estimates establish that a scattering collision is impossible. [Small-excursion examples](175-balanced-chambers.md) · [Genuine single-quadrature budget](316-opposed-energy.md) · [Uniform enclosure-dependent opposition](../opposed-phase-volume-at-unit-scattered-amplitude.md)

# Exact one-wave identification of all collinear soft disk arrays at parallel incidence

Let \(D\) be any finite nonempty union of closed planar disks of positive radius and positive mutual distance. Suppose their centers lie on one line and the incident plane wave propagates along this line, in either direction. At every \(k>0\) its complex far field identifies \(D\) among all finite unions of disjoint disks. No lower bound on the gaps, upper bound on the radii, or prior component count enters this exact uniqueness statement. This is a disk-array comparison theorem.

The center-hull result implies that every matching disk array also has its centers on the same line (a singleton hull is already settled). Put that line on \(y=0\). The physical total field has a single-valued continuation \(U\) off a finite union of compact subintervals of that line. The subinterval for disk \(i\) lies in \([c_i-b_i,c_i+b_i]\), with \(b_i<a_i\), where \(c_i\) and \(a_i\) are its center coordinate and radius. Thus \(U\) on \(y>0\) is intrinsic to the measured datum, even at points originally inside a disk. [Center hull, continuation, and radial reflection](two-circles-reflection.md)

## Experiment 1. The large log-radius reflection kernel is positive with a sharp exponent

For a Dirichlet circle of radius \(a\), write the exterior log radius \(s=\log(r/a)\). The radial continuation into the disk is

\[
 U(c+a e^{-t}n)=-U(c+a e^t n)-\int_0^t K(t,s)U(c+a e^s n)\,ds,\qquad t>0,
\]

on every open ray sector where the sampled field is available. Here \(n\) is any real unit direction in the open upper halfplane. The incoming and outgoing terms below refer to the *continued total* on all sampled finite intervals; far enough outward this is always the actual exterior total. Put \(A=(t+s)/2,\ B=(t-s)/2,\ p=k^2a^2\). The kernel integral equation in the linked proof has free term \((p/2)(\cosh(2A)-\cosh(2B))\) and its positive coefficient is

\[
 q(A-B)-q(-A-B)=p(e^{2A}-e^{-2A})e^{-2B}.
\]

With \(X(A)=\cosh(2A)-1\) and \(Y(B)=(1-e^{-2B})/2\), this coefficient is \(pX'(A)Y'(B)\). Picard iteration starts with a nonnegative free term and has nonnegative integrands. Rectangular majorization of the triangle integrals gives

\[
 0\le K(t,s)\le \tfrac p2 X(A)\sum_{j\ge0}
 \frac{[pX(A)Y(B)]^j}{(j!)^2}
 =\tfrac p2 X(A) I_0(2ka\sqrt{X(A)Y(B)}).
\]

In fact the \(j\) nested \(X\) and \(Y\) integrations each give a factor \(1/j!\) upon enlarging their ranges to the full ordered simplices. For \(u=e^{s-t}\in[e^{-t},1]\),

\[
 2\sqrt{XY}=
 \left(e^{(t+s)/2}-e^{-(t+s)/2}\right)\sqrt{1-u}
 \le e^t\sqrt{u(1-u)}\le e^t/2 .
\]

Thus \(1+\int_0^t K(t,s)\,ds\le\exp(ka e^t/2+O(1+t))\). On each fixed early interval \(0\le s\le S\) the logarithm of \(1+\int_0^S K\) is only \(O_S(e^{t/2}+t+1)\).

For the sharp lower exponent choose \(0<\delta<1/4\), and keep \(u\in[1/2-\delta,1/2+\delta]\). Here \(B\) lies in a fixed compact subinterval of \((0,\infty)\). Choose \(A_0>\max B+1\), put \(X_0=X(A_0)\), and let \(m_0=(p/2)(X_0-X(\max B))>0\). In each Picard iterate restrict every \(A\)-integration to \(A'\ge A_0\); the free term at each resulting innermost point is at least \(m_0\). For sufficiently large \(t\) this gives uniformly in the stated \(u\)-range

\[
 K(t,s)\ge m_0 I_0(2ka\sqrt{(X-X_0)Y}).
\]

Indeed all restricted rectangles \([A_0,A]\times[0,B]\) lie inside the allowed ordered integration domain and the same remains true at each succeeding level. Since \(e^{-t}2\sqrt{(X-X_0)Y}\to\sqrt{u(1-u)}\) uniformly there and \(I_0(z)=\exp(z+O(\log z))\) for real \(z\to+\infty\), the integral over this fixed positive \(s\)-length interval alone has lower rate \(ka\sqrt{1/4-\delta^2}\) in units \(e^t\). Letting \(\delta\) decrease to zero proves, for every fixed \(S\),

\[
 \lim_{t\to\infty}e^{-t}\log\int_S^t K(t,s)\,ds=ka/2 .
\]

**What worked.** The kernel is positive and most of its exponential growth comes from sampled physical radii near \(ae^t/2\). Any bounded initial portion contributes a strictly smaller exponential order. This calculation does not require comparison with a separate scattering solution or an assumed sign for a physical scattered wave.

## Experiment 2. Complex cancellation at an actual center

For a fixed ray \(n\perp d\) in the upper halfplane, the incident field has the same constant value \(P=e^{ikd\cdot c}\) on the entire ray. The physical scattered field decays at large real distance. Therefore \(U(c+a e^s n)=P+o(1)\) as \(s\to\infty\) and is bounded for all \(s\ge0\). Even if a finite portion of this ray crosses another disk, the common continuation is analytic there because its height is positive; that finite portion affects only the early interval.

Choose \(S\) so that \(\operatorname{Re}(\bar P U(c+a e^s n))\ge1/2\) for \(s\ge S\). In the reflection identity multiply by \(-\bar P\) and take the real part. The endpoint term on the right is bounded, the early integral is bounded in absolute value by \(C_S\exp(O_S(e^{t/2}+t))\), and the late integral is at least \(\tfrac12\int_S^t K(t,s)\,ds\). The early integral and the endpoint cannot cancel the late one at scale \(e^t\). The upper bound follows by absolute values and the uniform boundedness along this fixed ray. With \(r=a e^{-t}\) this proves the exact physical limit

\[
 \lim_{r\downarrow0} r\log|U(c+r n)|=ka^2/2 .
\]

For parallel incidence \(n\) is the vertical unit vector, so \(r=y\). More generally this radial lower rate holds whenever a perpendicular ray lies strictly above the center line. The height-based lower bound is then multiplied by \(n_y=|d_\parallel|\). No argument here replaces an obliquely oscillating physical trace by a positive function.

**What worked.** Positivity is used only for the kernel. The actual complex physical trace is first rotated by its incident phase on the chosen ray; the large-radius tail then has positive real part. The entire possibly sign-changing part nearer the circle lies on the negligible early interval.

## Experiment 3. A datum-defined height growth with a sharp boundary-depth upper bound

Use the upper semicontinuous quantity

\[
 A(x)=\limsup_{(x',y)\to(x,0),\,y>0} y\log^+|U(x'+iy)|.
\]

It is finite. To see uniform finiteness let \(M(h)=\max(1,\sup_{y\ge h,x\in\mathbb R}|U(x+iy)|)\). This supremum is finite for every \(h>0\) by analyticity on the upper halfplane and outgoing decay outside a large ball. Choose \(b_i<b'_i<a_i\). Away from the union of the open disks of radii \(b'_i\), the field stays uniformly bounded, including down to the real line, by the smaller compact continuation carriers. For a point \(c_i+r n\) with \(r\le b'_i\) and \(y\ge h\), all radii \(r'\) sampled by reflection are between \(a_i\) and \(a_i^2/r\), and their heights are \(yr'/r\ge\Lambda h\), where \(\Lambda=\min_i a_i/b'_i>1\). Experiment 1 and \(r\ge y\ge h\) give, uniformly at small \(h\),

\[
 \log M(h)\le C/h+\log M(\Lambda h).
\]

Iterating to a fixed positive height gives \(\log M(h)\le C'/h\). The limit superior defining \(A\) is upper semicontinuous, finite, nonnegative and supported in the compact shrunken diameter intervals.

At \(x=c_i\) let \(x'+iy\to c_i\), \(r=|x'+iy-c_i|\). In the kernel bound the exponential term contributes at most \(k a_i^2y/(2r)\le k a_i^2/2\), and \(y(1+|\log r|)\to0\). The input supremum contributes at most \(C' r/a_i+o(1)\) after multiplying its logarithm by \(y\), since its minimum sampled height is \(ya_i/r\) and the just established global bound applies. Thus \(A(c_i)\le k a_i^2/2\) at every incidence.

For \(x\ne c_i\) in the shrunken interval let \(r=|x-c_i|>0\) and let \(\sigma=\operatorname{sign}(x-c_i)\). Reflection stays on a bounded log-radius interval, so the kernel and integration length are uniformly bounded. Take a sequence approaching \(A(x)\); extract a subsequence of sampled radii approaching \(s\in[a_i,a_i^2/r]\) with value as large as the preceding supremum, including the endpoint term. Since those input heights are \(y'=y s_j/r_j\to0\), it follows that

\[
 A(x)\le \max_{a_i\le s\le a_i^2/r}\frac r s\,A(c_i+\sigma s).
\]

If the expression on the right is positive, its maximizing input lies in another disk \(j\). Put \(d_j(u)=a_j-|u-c_j|\) for depth on its line interval and \(u=c_i+\sigma s\). Positive mutual gaps give \(d_j(u)<s-a_i\), since the distance from \(u\) to disk \(i\) must cross the nearer boundary of disk \(j\) and the intervening gap. Furthermore \(s\le a_i^2/r\) implies

\[
 \frac r s(s-a_i)^2\le (a_i-r)^2 .
\]

For example \(r/s\le a_i^2/s^2\) and \(a_i-a_i^2/s\le a_i-r\). Now maximize \(A(x)/(a_i-|x-c_i|)^2\) across all the closed shrunken intervals. Its positive maximum is attained by upper semicontinuity and positive boundary depth there. At a noncenter, the last two inequalities and the transfer bound make it strictly less than itself, a contradiction. At a center it is at most \(k/2\). This also covers the case where the maximum is zero. Consequently, at *every incidence*,

\[
 A(x)\le \tfrac k2 (a_i-|x-c_i|)^2
 \quad\text{inside disk }i,\qquad A(x)=0
 \quad\text{outside the disk diameters}.
\]

**What worked.** Reflection strictly increases physical height in all the relevant disk interiors. Disjointness makes a noncentral point strictly inefficient at maximizing the squared-depth ratio. No singularity order or blow-up profile at any other point is assumed.

## Experiment 4. Identification and the remaining incidence gap

At parallel incidence Experiments 2 and 3 give the exact center values \(A(c_i)=ka_i^2/2\). If a disk-array rival has the same column, its array has the same center line and the *same* upper-halfplane \(U\), by the center-hull and continuation results. Its depth bound at \(c_i\) therefore forces membership in a rival disk of center \(c_j'\) and radius \(a_j'\) with \(a_i\le a_j'-|c_i-c_j'|\). This is containment of the entire true disk in that rival disk. The argument applied in reverse gives the converse containments. Composing the two forces every disk to agree with a disk of the other family, since no two distinct disks in either family contain one another.

The upper depth estimate of Experiment 3 is incidence-independent, and the sharp radial limit of Experiment 2 gives \(A(c_i)\ge (k/2)a_i^2 |d_\parallel|\) if \(d_\parallel\ne0\). Thus even at oblique incidence each true \(c_i\) must lie a distance at least \(a_i\sqrt{|d_\parallel|}\) from the boundary of some rival disk; the same holds in reverse. The containment proof at oblique incidence would require either matching sharp direction-dependent constants or an independent uniqueness argument. Directly taking the real part of the Volterra integrand on a ray where the incident phase oscillates cannot supply the sharp lower bound used here.

**What worked.** Equality of the one scalar growth at every actual center forces physical containments, without dividing the array into successive hulls. **What remains restricted.** Full array identification proved in this note assumes incidence parallel to the line. The comparison is among disk arrays.

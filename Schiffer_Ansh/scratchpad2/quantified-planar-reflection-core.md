# A quantitative reflection core for planar convex hosts close in Hausdorff distance

Let \(D\) be a smooth filled convex planar sound-soft obstacle at filled Hausdorff distance \(\epsilon\le 1/10\) from the unit disk. Suppose a smooth sound-soft solid \(K\subset D\), star-shaped about some point of \(K\), gives exactly the same far field for the one incident plane \(e^{ikd\cdot x}\), \(k\ge1\). No uniform curvature, inradius, reach, or common star center is assumed. Write \(h_K(u)=\max_K u\cdot x\). For an absolute constant \(C\),
\[
 h_K(u)\ \ge\ h_{C_d}(u)-C(\sqrt\epsilon+k^{-1/22})
                      \qquad (u\in S^1).                         \tag{1}
\]
Here \(C_d\) is the [least convex set meeting all the reflected chords of the unit disk](compulsory-reflection-core-of-a-ball.md). In height \(z=-d\cdot x\), let \(\beta\in[-\pi/2,\pi/2]\) be the elevation of \(u\) above the equatorial line. Its support is \(\cos(\beta/2)\) for \(\beta\ge0\), and \(\cos\beta\) for \(\beta<0\). In particular, for convex \(K\) and positive stated radius,
\[
    B_{\,1/(2\sqrt2)-C(\sqrt\epsilon+k^{-1/22})}
           \big(-d/(2\sqrt2)\big)\ \subset K .
\]
The power is a conservative rate. The exact equality is used on the physical true wall. The smooth-convergence theorem in the linked note instead allows a vanishing error on the measured far field.

## The fixed-radius source bound

Write \(S=U_K-e^{ikd\cdot x}\). On any fixed reporting ball,
\[
         \|S\|_{L^2(B_R\setminus K)}\le C_R,\qquad
         \|\nabla S\|_{L^2(B_R\setminus K)}\le C_R k.           \tag{2}
\]
To verify this uniformly even if \(K\) collapses, subtract \(\chi e^{ikd\cdot x}\) from the total field, where \(\chi=0\) near all obstacles and is 1 outside a larger ball. The difference is outgoing, has zero wall trace and has compact \(L^2\) forcing of norm \(O(k)\). Translate a star center to 0 and choose a single radius \(R'\) about every possible center that encloses both forcing and observation region. For the identity matrix and unit index, the squared energy bound is \(4[(R')^2+(R'+1/(2k))^2]\|f\|_2^2\) in two dimensions. Adding \((\chi-1)e^{ikd\cdot x}\) gives (2). No surface density estimate enters. [Graham, Pembery and Spence, Condition 2.4, Theorem 2.5 and equations (1.9)–(1.10)](https://arxiv.org/pdf/1801.08095)

For \(0<\delta<1/4\), form a smooth \(\eta\) equal to zero on a neighborhood of \(K\), equal to one outside \(N_\delta(K)\), with derivatives bounded by \(C_m\delta^{-m}\). For instance convolve the indicator of a fixed-fraction enlargement with a smaller scaled bump and subtract from one. The zero extension of \(\eta S\) is the free outgoing solution with a volume source \(H=\pm[\Delta,\eta]S\) in the collar. By (2) and a fixed support volume,
\[
                 \|H\|_{L^1}\le C(k/\delta+\delta^{-2}).
                                                                    \tag{3}
\]
All constants are independent of the regularity of the support of the cutoff.

## An illuminated or grazing test for each missing support

Suppose that a support inequality fails by at least \(s\), where \(0<s<s_0\) for a fixed small \(s_0\). Assume \(\epsilon\le c_0s^2\), with \(c_0\) a sufficiently small numerical constant. If \(u\) has nonnegative elevation, choose the physical unit-circle point \(p\) on the illuminated half at meridional elevation \(\beta/2\) above the equator, on the side corresponding to \(u\). Its reflected direction is \(r=d-2(d\cdot p)p\). The line through \(p\) in direction \(r\) has normal \(u\) and satisfies \(u\cdot p=h_{C_d}(u)\). This includes grazing at \(\beta=0\). If \(u\) has negative elevation, choose an equatorial point \(p\) on that side, so that \(u\cdot p=h_{C_d}(u)\) and \(r=d\). At the downward vertical normal either equatorial point suffices.

For every \(y\in K\), \(u\cdot(p-y)\ge s\), so \(|p-y|\ge s\). Since \(K\subset D\subset B_{1+\epsilon}\), its unit arrival direction \(v=(p-y)/|p-y|\) satisfies
\[
 v\cdot p=\frac{|p-y|^2+1-|y|^2}{2|p-y|}
                  \ge \frac{|p-y|}{4}\ge s/4 .
\]
Thus \(|v-d|\ge s/4\), because \(d\cdot p\le0\). For upper normals \(|v-r|\ge |u\cdot(v-r)|\ge s/(2+\epsilon)\). For lower normals \(r=d\) already supplies this bound up to an absolute constant.

In tangent/normal coordinates \(T,p\) at \(p\), the local upper wall of \(D\) has the form \(x(t)=tT+(1+f(t))p\). Convexity and the Hausdorff assumption imply the inclusions \(B_{1-\epsilon}\subset D\subset B_{1+\epsilon}\), by support functions. On \(|t|\le1/4\) the upper graph is concave, and is within \(C\epsilon\) of \(\sqrt{1-t^2}-1\), by the explicit graphs of the two circles. Forward and backward difference quotients of the concave graph at steps \(\sqrt\epsilon\) then give \(|f'(t)|\le C(|t|+\sqrt\epsilon)\) on a smaller fixed interval. For \(\epsilon=0\) this follows from the circle. In particular \(\int|f''|\le C\) on that interval, regardless of the maximum curvature.

Choose both the cutoff thickness \(\delta\) and the wall test half-length \(\ell\) equal to \(c_1s^2\), with \(c_1\) sufficiently small independently of \(s,u,d\). For \(|t|\le\ell\), \(|x(t)-p|\le C(\epsilon+\ell)\). For any \(z\in N_\delta(K)\) choose a nearest \(y\in K\). Then \(|x(t)-z|\ge s/2\) and replacing \((p,y)\) by \((x(t),z)\) changes the arrival direction by at most \(C(\epsilon+\ell+\delta)/s\). The wall's unit normal differs from \(p\) by \(C(\sqrt\epsilon+\ell)\); the actual reflected direction \(r_t\) changes by at most four times this amount. Choosing \(c_0,c_1\) small preserves both lower bounds \(|v_t-d|,|v_t-r_t|\ge c s\) for \(v_t=(x(t)-z)/|x(t)-z|\).

Let \(\phi(t,z)=|x(t)-z|-d\cdot x(t)\). For the unit wall tangent \(T_t\), the circle identity
\[
          |(v_t-d)\cdot T_t|=\tfrac12|v_t-d|\,|v_t-r_t|
\]
follows from the cosine difference formula and reflection of \(d\) across the tangent. Hence \(|\partial_t\phi|\ge c s^2\) throughout the patch. In addition,
\[
 \int_{-\ell}^{\ell}|\partial_t^2\phi|\,dt
       \le C\left(\ell/s+\int_{-\ell}^{\ell}|f''(t)|\,dt\right)\le C
\]
by the separation and slope bounds. This integrated bound is the only curvature estimate needed.

## One integration of the exact wall trace

Take a fixed nonnegative smooth bump rescaled to the test interval and normalized to integral one in \(dt\). Denote it by \(\chi_\ell\). Its supremum and the \(L^1\) norm of its derivative are bounded by \(C s^{-2}\). The patch is disjoint from \(K\). Exact equality of exterior far fields gives \(S(x(t))=-e^{ikd\cdot x(t)}\) on this wall by exterior uniqueness and the physical Dirichlet trace. Thus the modulus of the tested scattered field is one.

On the other hand \(\eta=1\) there, so insert the free potential of \(H\). Assume \(k s\ge2\); otherwise \(s\le2/k\) is already sufficient. The demodulated two-dimensional kernel \(b_k(R)=e^{-ikR}(i/4)H_0^{(1)}(kR)\), \(R=|x(t)-z|\), obeys \(|b_k|\le C k^{-1/2}s^{-1}\) and \(|\partial_t b_k|\le C k^{-1/2}s^{-2}\) for \(R\ge s/2\). These relaxed bounds follow from the differentiated order-zero Hankel large-argument bounds, enlarged on the compact interval starting at \(kR=1\). One integration by parts in \(t\) bounds the tested kernel by
\[
 \left|\int\chi_\ell(t)b_k(R)e^{ik\phi(t,z)}dt\right|
 \le k^{-1}\left(\frac{\|(\chi_\ell b_k)'\|_1}{\inf|\phi'|}
       +\frac{\|\chi_\ell b_k\|_\infty\|\phi''\|_1}{(\inf|\phi'|)^2}\right)
 \le C k^{-3/2}s^{-7}.
\]
The bound is uniform in the source point \(z\). Equation (3) is at most \(Ck s^{-4}\). Consequently the same unit wall pairing is bounded by \(Ck^{-1/2}s^{-11}\), giving \(s\le Ck^{-1/22}\). If \(\epsilon>c_0s^2\), then \(s\le C\sqrt\epsilon\) directly. These bounds for \(s<s_0\) imply (1) for all deficits: test \(s=s_0/2\) when the deficit exceeds \(s_0\); in that case \(\sqrt\epsilon+k^{-1/22}\) is bounded below by an absolute positive constant, and every deficit is bounded because \(K\) is nonempty in \(B_{1+\epsilon}\). Support comparison with the ball contained in \(C_d\) proves the stated ball inclusion.

## A planar version for arbitrary smooth strictly convex limits

For a quantitative extension, fix a compact smooth strictly convex planar reference \(E\) with positive curvature, and put \(p_E(\nu)=\arg\max_{p\in E}p\cdot\nu\). Use fixed length units. Given \(d,u\), define \(H_{E,d}(u)\) as the maximum of \(u\cdot p\) over the following points:

* the two grazing points \(p=p_E(\nu)\), \(\nu\perp d\);
* for each of the two unit \(r\perp u\) with \(r\ne d\), the point \(p=p_E((r-d)/|r-d|)\).

For convex true \(D\) with \(d_H(D,E)\le\epsilon\) small and an exactly matching buried point-star-shaped rival, the same argument proves
\[
     h_K(u)\ge H_{E,d}(u)-C_E(\sqrt\epsilon+k^{-1/22})
                     \qquad\text{for every }u,d .                    \tag{4}
\]
At any maximizing specular point the line in direction \(r\) has normal \(u\); at a maximizing grazing point the two stationary rays coincide. A support deficit \(s\) gives \(u\cdot(p-y)\ge s\) for \(y\in K\) in both cases. The positive curvature and compactness of \(E\) give \((p-y')\cdot\nu_p\ge c_E|p-y'|^2\) for all \(p\in\partial E,y'\in E\). On the boundary this follows near \(p\) from its tangent graph with a uniform quadratic term, and away from \(p\) from strict convexity and compactness. For interior points use convexity of the squared distance and the fact that \(E\) is the convex hull of its boundary. Choosing \(y'\in E\) within \(\epsilon\) of \(y\) thus gives \((p-y)\cdot\nu_p\ge c'_E|p-y|^2-C_E\epsilon\). It supplies the same uniform arrival-angle separation as for the circle whenever \(\epsilon\le c_{0,E}s^2\).

For the approximating graph estimate, support functions give \(E_{-\epsilon}\subset D\subset E_{+\epsilon}\). Near each \(p\) the two parallel curves on fixed tangent coordinates are \(O_E(\epsilon)\) in height from the reference graph, since their normal parametrizations are regular on a common tube and the slopes on the chosen charts are bounded. Difference quotients bound the slopes by \(C_E(|t|+\sqrt\epsilon)\) in tangent coordinates centered at \(p\). A finite chart cover and the uniform source enclosure then give (4) by the preceding integration. None of these constants depends on the incident direction, the outgoing direction, or the approximating curvatures.

For the centered ellipse \(E=\{x:x^TQx\le1\}\) with largest and smallest semiaxes \(a,b\), (4) gives an explicit ball at a fixed location. Set
\[
    n=\frac{Qd}{|Qd|},\qquad H=\frac{b^2}{\sqrt2\,a},\qquad
    r_0=\frac{bH}{4(2a+b)},\qquad t=C_E(\sqrt\epsilon+k^{-1/22}).
\]
For convex \(K\), one has \(B_{r_0-t}(-r_0 n)\subset K\) whenever this radius is positive and \(\epsilon\le a/4\). Indeed the convex body \(K+\bar B_t\) contains both grazing points by support comparison in all directions. Their connecting segment is the full central ellipse section on \(n^\perp\), which contains the centered segment of radius \(b\). Choose unit \(r\perp n\) with \(d\cdot r\le0\) and \(\nu=(r-d)/|r-d|\). For \(p=Q^{-1}\nu/\sqrt{\nu^TQ^{-1}\nu}\) we have
\[
     -n\cdot p
       =\frac{|d\cdot\nu|}{|Qd|\sqrt{\nu^TQ^{-1}\nu}}\ge H.
\]
Both signs \(u=\pm n\) in (4) ensure that \(K+\bar B_t\) intersects the full line through \(p\) in direction \(r\), at some \(y\) with \(-n\cdot y=H'\ge H\). We have \(|y|\le a+\epsilon+t\le2a\) for \(t<r_0\). At depth \(0\le l\le 2r_0\), the convex hull of \(y\) and the central segment contains the interval with center \((l/H')\Pi_{n^\perp}y\) and radius \((1-l/H')b\) in its parallel line. This interval contains the centered interval of radius \(b-l(2a+b)/H'\ge b/2\). This strip contains \(B_{r_0}(-r_0n)\), because \(r_0\le b/2\). Subtract \(t\) from the supporting inequalities of that ball to obtain the claim for \(K\). The sharper sphere constants come from the exact blocker rather than this triangle.

Suppose the filled convex true bodies \(D_j\) converge in Hausdorff distance to any smooth strictly convex \(D\) of positive curvature. Suppose \(k_j\to\infty,\ d_j\to d\) and buried star-shaped rivals \(K_j\) match exactly. Every Hausdorff limit \(K\) meets every backwards reflected chord of \(D\) at an illuminated point, and contains each grazing point. For a chord missing \(K\), a fixed small free wall patch has the phase derivative in the preceding proof bounded away from zero. The other stationary ray, backwards along \(d\), is excluded by the supporting plane. At grazing the two rays coincide and strict convexity leaves only the grazing point inside \(D\). Local graphs for \(D_j\) converge with their slopes to the smooth limit on smaller intervals: uniform convergence of concave graphs and upper and lower difference quotients prove this. Their derivative variations are uniformly bounded. One integration gives \(O(k_j^{-1/2})\) after including the source, contradicting the unit trace pairing. Here the reference may be an unmodified smooth host; no engineered change to its wall is used.

In particular \(\operatorname{conv}K\) has a positive inradius. The two grazing points give a nondegenerate segment in its hull. Its supporting line \(L\) is transverse to \(d\), since their transverse projections are the two distinct extreme points. At every interior transverse coordinate the point on \(L\) between the grazing points lies in \(D^\circ\) by strict convexity. The illuminated point at this coordinate therefore lies strictly on the incoming side of \(L\). Take a unit outgoing direction parallel to \(L\). It differs from \(d\), so the support point with outward normal \((r-d)/|r-d|\) is illuminated. Its whole backward reflected chord is parallel to and separated from \(L\). An intersection with \(K\) supplies the third vertex of a nondegenerate triangle. By compactness, for each such fixed \(D\) there is one positive inradius lower bound for exact buried convex rivals of all convex hosts sufficiently close to \(D\) in filled Hausdorff distance at all sufficiently high frequencies, simultaneously in incidence.

**What worked.** The zero wall supplies the phase of the scattered trace exactly. In one surface dimension the total slope variation of a convex graph controls the single integration needed to rule out the missing ray. The elementary circle factorization keeps the estimate valid up to grazing.

**Where it stops.** This gives a core and thickness constraint, not coincidence of the whole obstacle. The estimate uses exact equality; it does not convert small far-field error into small error on the unknown rough wall. For nonconvex true approximants in Hausdorff topology the graph and total-turning bounds can both fail.

# A Laurent wall forces a component of every equal-data rival to carry its exterior inverse

Let \(D\) be a planar Jordan solid with exterior chart
\[
 f(t)=at+a_0+\sum_{j=1}^m b_jt^{-j},\qquad ab_m\ne0,\quad m\ge1,
\]
univalent and regular on the closed exterior of the unit circle, including its simple pole at infinity in spherical coordinates. The true wall may have homogeneous Dirichlet or Neumann data. Fix \(k>0\) and one traveling plane wave. A rival \(K\) has finitely many pairwise disjoint filled \(C^2\) Jordan components and connected exterior. Its boundary labels can be componentwise Dirichlet or Neumann. The argument requires only that its native total field be a single-valued Helmholtz solution on its exterior and have the same far-field column.

## 1. A single component of an arbitrary rival carries the inverse

Write \(E_K=\widehat{\mathbb C}\setminus K\). There is exactly one component \(K_*\) of \(K\) for which \(f^{-1}(K_*)\) separates the two poles \(0,\infty\) in the parameter sphere. The native exterior inverse of \(f\), determined at infinity, extends as a single-valued univalent holomorphic map on the entire spherical exterior of \(K_*\).

The input is the global real-analytic lifted true field \(U(t)\) for \(0<|t|<\infty\). This holds for every finite Laurent chart as above, including repeated critical values. In log coordinates the potential \(k^2|tf'(t)|^2\) has bounded angular Fourier bandwidth on each compact strip. Reflect the homogeneous true boundary condition at log-radius zero and use both endpoints of arbitrarily wide reflected strips to obtain arbitrarily high exponential Fourier weights on the Cauchy traces. The inward Duhamel series with the original finite-band potential converges on every compact strip in a linearly decreasing exponential-weight norm. The construction and estimates appear in [the Laurent covering proof, Experiment 1](algebraic.md). Its continuation on the parameter plane is spatial and holds for one actual plane incidence.

Each component of \(f^{-1}(E_K)\) maps properly and surjectively onto \(E_K\). Indeed its restriction is proper, open and closed onto its connected target. In particular every such component contains a pole. On the component through infinity the native rival field composed with \(f\) agrees with \(U\) away from the poles. Both functions are real analytic there, including at finite critical points, and Rellich supplies agreement for large \(|t|\). Removing two isolated points from a connected open planar surface preserves connectedness. If this component also contained zero, it would be the entire inverse image. Over every ordinary sufficiently large physical point all sheets of \(U\) would therefore give the same native rival germ.

Continue all these equalities along any ordinary physical path avoiding the finite branch values. Path lifting transports all the sheets simultaneously, so there is one descended Helmholtz solution off that finite set. At any finite branch value every preimage is a regular point of the parameter cylinder as a real-analytic solution domain, and consequently the descended field is locally bounded. A bounded Helmholtz solution on a punctured planar disk extends across its puncture, for example by the angular Bessel expansion. The resulting entire scattered field is radiating and hence zero. A nonzero plane wave fails the Dirichlet wall condition everywhere. For a Neumann wall, a support maximum in the incident direction has normal parallel to that direction and nonzero incident normal derivative. This proves separation of the poles by \(f^{-1}(K)\).

To see that a single physical component suffices, suppose each \(f^{-1}(K_j)\) separately allows a pole-to-pole path in its complement. Choose such paths with positive clearance in the parameter sphere. Enlarge each \(K_j\) by a small smooth exterior collar. The enlargements may be disjoint, avoid the finitely many critical values on their boundaries, and keep each of the selected paths disjoint from the corresponding preimage. These choices follow from compactness, continuity, and the tubular neighborhood of each wall. The preimage boundaries are finitely many pairwise disjoint smooth Jordan curves. If the enlarged union separates the poles, its boundary curves separate them, and one individual curve does so. Indeed each disjoint Jordan curve splits one of the complementary components formed by its predecessors, giving a tree of complementary regions. A path in this tree between two different complementary regions crosses at least one curve separating its endpoints. That curve already belongs to a single enlarged preimage, contradicting its selected path. Separation for the original union persists after enlargement, giving existence of \(K_*\).

The pole components of \(f^{-1}(E_{K_*})\) are distinct. The component through infinity has degree one, since its unique preimage of infinity is the simple pole. Its proper map is biholomorphic and yields the claimed inverse section. Two distinct such solid components would give inverse sections on their two exteriors. They agree near infinity and hence on the connected intersection, the exterior of the two disjoint filled Jordan solids. They glue to a right inverse on the sphere, impossible because the rational map \(f\) has degree \(m+1>1\). This proves uniqueness. The same reasoning shows \(K_*\) contains at least two distinct finite critical values: enlarge a Jordan component containing at most one such value to a regular closed Jordan disk containing no others. Each connected component of its preimage is a closed topological disk. Removing the branch value first gives a connected cyclic cover of a punctured disk on each component, whose completion fills its single puncture. Disjoint disks avoiding both poles cannot separate them.

**Outcome.** One physical component carries the whole inverse obstruction for nonnested and disconnected rivals as well as nested rivals. A layer argument following both complex characteristics can require separate geometric clearance for the reciprocal characteristic. The global real-analytic parameter lift removes that requirement. The proof uses the finite Laurent bandwidth and supplies no global conformal continuation for an arbitrary analytic true wall.

## 2. A three-ray support certificate

Use the concrete oval
\[
 f(t)=2t+a/t+b/t^2+c/t^3,\quad
 a=.32e^{.22i},\quad b=.16e^{.85i},\quad c=.045e^{-.41i}.
\]
The exterior derivative and difference-quotient tests hold since \(|a|+2|b|+3|c|=.775<2\). Write \(v_i=f(\tau_i)\) for the critical values. The three exterior vertices, listed clockwise, are enclosed at
\[
 v_1\simeq 2.204853+.308354i,\qquad
 v_2\simeq-.563622-1.313775i,\qquad
 v_3\simeq-1.730669+.433093i .
\]
The fourth value lies strictly inside their triangle \(T\). The entire \(T\) is contained in \(\operatorname{conv}K_*\).

For each of the three vertices the parameter ray \(s\tau_i,\ s\ge1\) gives the native exterior continuation down to \(v_i\) for every support direction maximized at that vertex. In fact put \(B=b/\tau_i^2,\ C=c/\tau_i^3\). The critical equation gives the exact identity
\[
 f(s\tau_i)-v_i={ (s-1)^2\over s^3}
 \big[2\tau_i(s-1)^2+(4\tau_i+B+2C)(s-1)
                         +(2\tau_i+B+3C)\big].
\]
All three vector coefficients belong to the open positive cone spanned by \(v_i-v_j,v_i-v_l\), where \(j,l\) are the two other vertices. The smallest of the 18 interval-verified cone coordinates exceeds .072. The [standalone Arb checker](laurent-oval-critical-hull.py) applies linear-term Rouché on four disjoint root disks of radius \(3\cdot10^{-8}\) for \(2t^4-at^2-2bt-3c\), then verifies each sign by two real determinants. No sampling along the rays is used.

Given any unit direction \(\eta\), choose a maximizing vertex \(v_i\) of \(T\) for the real functional \(z\mapsto\operatorname{Re}(\bar\eta z)\). All three strict cone combinations have positive \(\eta\)-projection because the two generators are independent with nonnegative projections. If \(h_{K_*}(\eta)<h_T(\eta)\), the whole path \(s\mapsto f(s\tau_i)\), including the critical endpoint, lies in \(E_{K_*}\). Its inverse under the section from Section 1 equals \(s\tau_i\) for large \(s\) by normalization, hence for the entire path down to \(s=1\). One can apply the one-variable identity theorem to the compositions on the open preimage of \(E_{K_*}\), without assuming the absence of other branch values of the rational map along the target path. At \(\tau_i\) the derivative of the identity \(G(f(t))=t\) would equal \(G'(v_i)f'(\tau_i)=0\), a contradiction. Every support inequality holds, proving \(T\subset\operatorname{conv}K_*\).

This direct finite-ray proof of hull inclusion also identifies the Borel indicator diagram computed from the tail of the native inverse. The exterior of \(T\) is simply connected on the sphere and contains no finite branch value, so the inverse extends there by monodromy. Every vertex is a singularity accessible from that exterior, by the same ray and derivative contradiction. The Borel indicator description additionally interprets the support function as directional exponential growth of an entire transform. Its three extreme points need not all be proved to belong to the physical solid itself by a hull test. By Section 1 at least two finite branch values actually belong to \(K_*\).

**Outcome.** The multi-direction constraint applies at every frequency and incidence, regardless of how far the other parts of the rival extend and which labels they carry.

## 3. Size of a single component, with a logarithmic-capacity improvement

The Arb checker bounds the triangle's area below by \(3.36462\), its longest side below by \(3.93749\), its minimum width below by \(1.70901\), and its mean width below by \(2.94342\). For a triangle, its minimum width is the altitude to its longest side and its mean width is perimeter divided by \(\pi\). The hull of the distinguished component has at least these sizes in the corresponding monotone metrics. Its physical perimeter is at least the perimeter of \(T\) by total variation of orthogonal projections and integration over the projection angle. Its logarithmic capacity exceeds \(1.003\), even when its area is unknown and the solid is nonconvex.

Here are the capacity details. Let \(c_0=\operatorname{cap}K_*\) and let \(F(w)=c_0w+A_0+O(w^{-1})\) map the exterior of the unit disk conformally onto the exterior of \(K_*\). A pair realizing the diameter implies some \(z\in K_*\) with \(|z-A_0|\ge3.93749/2\). Rotate both planes and translate so \(z-A_0>0\) and the map retains positive leading coefficient. The normalized odd univalent exterior map
\[
 h(w)=\sqrt{(F(w^2)-z)/c_0}=w-\sigma/w+E(w),\qquad
 \sigma={|z-A_0|\over2c_0},
\]
is defined by its expansion at infinity. The nonvanishing radicand has even winding, giving the stated square root; oddness and injectivity of \(F\) give injectivity of \(h\). The exterior area theorem implies \(\sigma\le1\) and the squared coefficients of the odd tail, with weights equal to their orders, sum to at most \(1-\sigma^2\). This follows also by integrating the nonnegative area inside \(h(|w|=r)\) and taking \(r\downarrow1\). At \(r>1\), Cauchy–Schwarz then gives
\[
 |E(w)|\le e(r,\sigma)=
 \sqrt{(1-\sigma^2)\big(\operatorname{atanh}(r^{-2})-r^{-2}\big)} .
\]
The entire \(K_*\) lies inside \(F(|w|=r^2)\). For \(F(w^2)=z+c_0 h(w)^2\), the imaginary part of the principal square \((w-\sigma/w)^2\) has amplitude \(r^2-\sigma^2/r^2\). Hence the width perpendicular to \(z-A_0\) is at most
\[
 2c_0\left[r^2-{\sigma^2\over r^2}
             +2(r+r^{-1})e(r,\sigma)+e(r,\sigma)^2\right].
\]
If \(c_0\le1.003\), substitute \(r=1.057\) and \(\sigma\ge3.93749/(4\cdot1.003)\). The displayed upper bound is below \(1.698\), contradicting the triangle's minimum width. This improves the diameter-only estimate \(c_0\ge \operatorname{diam}(K_*)/4\), whose guaranteed right-hand side from the triangle is approximately .98437. Monotonicity gives the same lower bound on the capacity of the total rival.

**Limit.** Hull area is a bound for the convex hull. The proof uses a connected component's exterior map to obtain the capacity estimate. Diameter and hull width alone for an arbitrary finite union of tiny disks impose no positive lower bound on logarithmic capacity as all disk radii tend to zero with their centers fixed.

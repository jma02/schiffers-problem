# Returning to infinity removes the restriction on coincident values

**Theorem.** Let $D$ be a planar sound-soft Jordan obstacle. Suppose a rational function $f$ maps the open unit exterior conformally onto the exterior of $D$, is regular and one-to-one on the closed unit exterior on the sphere, and has a simple pole at infinity. Suppose $f(0)$ is finite. For every $k>0$ and **any** distinct directions $d_1,d_2$ fixed in advance, including opposites, equality
$$
       u_D^\infty(\hat x,d_i,k)=u_{D'}^\infty(\hat x,d_i,k)
         \qquad (\hat x\in S^1,\ i=1,2)
$$
implies $D'=D$ for every admissible $C^2$ sound-soft competitor with connected exterior. There are no restrictions on pole multiplicities, critical values or coincidences of finite values.

The previous [winding argument](arbitrary-pole-orders-in-a-rational-exterior-map.md) used a path to the value at the center. We instead use a path from infinity back to infinity. Among all inverse images there, only one can produce an incident plane in the vertical trace.

## 1. What is forced to return unchanged

Use Sections 1 and 4 of the winding argument. A disk is already covered by one wave. Otherwise write $p_i$ for the distinct finite poles of $f$, $m_i$ for their orders, and set
$$
    r_i=\bar p_i,\qquad s_i=1/p_i,\qquad
    A(t)=f(1/t)-f(1),\qquad B(u)=\overline{f(\bar u)-f(1)} .
$$
Choose the rim base $1$ by rotation so that $0=B(1)$ is a regular value and differs from $B(0)$. With coordinates $X=A(t),Y=B(u)$ the normalized first plane is $e^{\alpha X+\beta Y}$, where $\alpha=ik\bar d_1/2,\ \beta=ikd_1/2$ in complex notation and $p=k^2/4$.

Suppose a distinct match exists. By [the measure bound (2)](two-waves-and-one-double-exterior-map-pole.md), each height measure for a lift of $t=0$ is dominated on disjoint limit sets by the height measures for lifts of $u=s_j$ with weights $(m_j-1)/2$. This bound assumes no separation of finite values. For each $j$ choose once and for all a simple path from $1$ to $s_j$ strictly outside the unit circle after departure. Take its $B$ image $\gamma$ simple, avoiding infinity and critical values except possibly at its endpoint $y_0=B(s_j)$, and straight near that endpoint. This is possible by exterior univalence.

Fix a lift over $s_j$ sharing positive measure with a lift over $t=0$. Thus $m=m_j\ge2$. Represent its access by based loops on the interior and exterior sides of the rim, then the specified path, with terminal turns allowed. Let $n(a)$ be the sum of interior loop winding numbers about $a$. We need only prove
$$
                              n(0)=n(r_i)\quad\text{for every }i .       \tag{1}
$$
Indeed Section 4 of the winding argument then applies verbatim. The logarithm of $u/(u-r_i)$ has just one limiting value on all selected lifts over each $s_j$. Its mean positive logarithm grows too slowly to supply the height required at $t=0$. This last step only involves the distinct parameter points.

Use the diagonal-zero solution $M$ with small entire horizontal trace from [Sections 1–3 of the local transform proof](a-cut-from-a-repeated-pole-to-infinity.md), and set
$$
             C_Y(w)=\sum_{l\ge0}
        \frac{l!\,\partial_X^l M(0,Y)}{(-p)^l(Y-w)^{l+1}} .
$$
We use only the following consequence of the estimates there.

**Return property.** If the germ $C_0$ continues along a fixed finite path off $\gamma$ starting and ending sufficiently far out, then the terminal germ agrees with the initial determination at infinity evaluated there.

In fact take the sequence $Y_n\to y_0$ of that proof. We have, near infinity,
$$
             C_{Y_n}(w)=C_0(w)+\int_{0}^{Y_n}
                               \frac{dM(0,U)}{U-w}.                     \tag{2}
$$
Use the path $\gamma$ with the turns and last radial segment in a small disk about $y_0$ missing the fixed path. The integral is single valued near that path and near infinity. By equations (3)–(6) there the same rational partial sums approximate $C_{Y_n}$ to $o(1)$ on the continued terminal disk and on the original determination there. More explicitly the tail is exponentially small in the truncation index near infinity, while along a finite chain of continuation disks the logarithmic bounds for the sums and (2) are sublinear in that index. Three-circles propagates convergence. Subtract (2) on the two determinations. The integral cancels and the difference of the two fixed germs of $C_0$ is zero. The estimates used here precede the cut argument and never require $B(0)\ne y_0$.

## 2. Continuing the contour integrals

Fix $i$. Join $r_i$ to $\infty$ by a path $\sigma$ avoiding $B^{-1}(\gamma)$. This is possible on the sphere. Each inverse branch over the open arc gives an edge, and two edges can meet only at the endpoint over $y_0$, since $0$ is a regular value. Thus the inverse set is a finite disjoint union of embedded trees. Its complement is connected, for instance by taking small disjoint closed disk neighborhoods of these trees. The two desired endpoints are poles of $B$ and lie in the complement.

Arrange the interior of $\sigma$ to avoid all preimages of critical and puncture values, including infinity, by avoiding an additional finite set of points. Its image starts and ends along rays at large $|w|$, and we may prescribe the **last** ray to have $\beta w>0$ real since $B$ has a simple pole at infinity. Truncate the path far out on both rays. We will apply the return property to $B(\sigma)$, which may cross itself.

Here is the precise signed contour sum. For a solution $U$ vanishing on the diagonal write $Q(t)$ for its derivative in the first parameter there and $L(t)=U(0,B(t))$ for its vertical trace, in physical coordinates based at zero. Put
$$
 I_\Gamma(X)=\int_\Gamma Q(t)J((X-A(t))(-B(t)))\,dt,\qquad
 J(z)=\sum_{l\ge0}\frac{(-pz)^l}{(l!)^2}.
$$
By [formula (6) and its proof](arbitrary-pole-orders-in-a-rational-exterior-map.md) the transform at $Y=0$ of $I_\Gamma$ is
$$
                         -\int_\Gamma \frac{dL(t)}{B(t)-w}.              \tag{3}
$$
The terms in $M(X,0)$ using the original physical solution are exactly
$$
              n(0) I_{\rm rim}(X)
                          -\sum_{\Gamma\ {\rm interior}}I_\Gamma(X),      \tag{4}
$$
with the parameter rim oriented counterclockwise. To check the sign, simultaneous transport along an interior loop changes the horizontal trace by its horizontal period **minus** the integral $I_\Gamma$, by the diagonal integral formula. The period is $n_\Gamma(0)$ times the counterclockwise parameter rim period, since in the physical exterior $A(t)$ traces the class of that many copies of the image of the rim. This follows by deforming the horizontal path in the punctured unit disk, where the only puncture needed for that trace is zero. Both the rim and a positive circuit of zero in the parameter go clockwise in the exterior coordinate. Simultaneous transport along the rim restores the physical germ, so the rim period equals $I_{\rm rim}$. An exterior loop contributes to the vertical class. All other terms in $M(X,0)$ are integrals for solutions with small entire horizontal trace, arising from transport of the preceding horizontal changes. This is the decomposition used in (2).

Choose piecewise analytic contours and paths with finitely many transverse crossings of regular image pieces away from vertices. Small perturbations in regular charts suffice, as in Section 3 of the winding proof. The rim can be moved in a collar keeping the base fixed. Multiple traversals may also be counted separately. Continue (3) along $B(\sigma)$. At each crossing the change from the undeformed integral is a signed $2\pi i$ times
$$
                             \frac{d}{dw}L(t(w)),\qquad B(t(w))=w,        \tag{5}
$$
on the inverse branch from the crossing, by local Cauchy integration. These germs continue along the remaining path by our avoidance of the critical and puncture values. Thus the continuation required in Section 1 exists.

At the end all undeformed integrals have their original values. The return property says that the sum of the residues (5), including the coefficients in (4) and all the other terms, is identically zero there. Continue this identity out along the terminal ray and integrate once. The corresponding signed sum of the primitives $L(t(w))$ is constant.

For fixed accesses the [trace estimates (5) and the subsequent native bounds](rational-exterior-degree-two.md) give the following alternatives, also for multiple poles as explained below.
* For every horizontal change the primitive is $O(e^{C\sqrt{|w|}})$ at every pole of $B$.
* For the original solution the same bound holds at each $r_l$. At the inverse branch tending to infinity it is
$$
                        e^{\beta w}+O(e^{C\sqrt{|w|}}).
$$
Indeed $A$ is holomorphic at every pole of $B$, **including infinity** by $f(0)\ne\infty$. Its variation is bounded on a fixed access followed by a ray in $w$, also for a converging fractional power series at a multiple pole. Ordered integration for a horizontal change therefore costs at most a constant times $\sum_{l\ge0}(C|w|)^l/(l!)^2$. A vertical change has the bound directly. At $r_l$ the original horizontal trace on an interior reference path is regular in the physical exterior up to $A(r_l)$, and the same ordered integration applies to it. At infinity use the exterior vertical trace and the scattered layer estimate. Changing the fixed accesses adds only the two types of changes and compact endpoint histories, with the same square-root bound. In particular the coefficient of $e^{\beta w}$ is independent of the access.

There is a unique terminal inverse tending to infinity. Its backward lift along the image path is precisely $\sigma$. By uniqueness of lifting at regular values, a crossing contributes to that branch exactly when the parameter contour crosses $\sigma$ at that time. Since $B$ is locally orientation preserving, the signed count equals, up to a common sign, the change in the winding number of the contour as the test point moves from $r_i$ to infinity. For the rim this change is $-1$. For each interior loop it is $-\operatorname{wind}_\Gamma(r_i)$. Consequently (4) gives the total incident coefficient, up to the common sign and factor,
$$
                               -n(0)+n(r_i).
$$
The signed sum is constant, so division by $e^{\beta w}$ along our last ray proves (1). This concludes the proof.

## 3. Examples and limitation

For $r=1/10$, $s=10$ and any integer $m\ge2$, take
$$
               f(z)=z+\frac{c}{(z-r)^m},\qquad
               c=\frac{s}{(-r)^{-m}-(s-r)^{-m}} .
$$
Then $f(0)=f(s)$. The divided difference of the perturbation on the closed exterior is bounded by $m|c|/(1-r)^{m+1}<1$ by factoring the difference of powers. Indeed $|c|<2r^{m-1}$ and the resulting bound decreases from $400/729$ at $m=2$. This proves regularity and injectivity there. These examples are covered even at the coincident value. [Exact checks](check_return_to_infinity.py) test that family and the orientation calculation in (4).

**What worked.** The path to infinity detects the original incident coefficient on just one branch and needs no separation at the finite end of the approach. **What remains.** If $f$ has a pole at zero, $A$ also has a pole at infinity. The bounded-variation estimate for the other contributions on the last ray then fails. This argument also needs rationality to continue the inverse branches and identify their endpoints.

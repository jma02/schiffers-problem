# At most one rational wall can collapse

Fix a circular exterior $G$ of $m\ge2$ disjoint closed disks $K_i$ and a compact subset $E$ of their open interiors. Consider rational maps $f$ of degree at most $n$, regular and injective on the closed exterior, normalized by
$$
                         f(z)=az+O(1/z),\qquad |a|=1 ,
$$
whose finite poles lie in $E$. Write $D_i$ for the bounded region inside $f(\partial K_i)$.

**Proposition.** There exist $R<\infty$ and $\epsilon>0$ depending only on $G,E,n$ such that every $D_i$ lies in the disk of radius $R$ and all but at most one of the areas $|D_i|$ are at least $\epsilon$. More precisely, if $f_j$ converges locally uniformly across the exterior and its circles to a rational map $F$ of degree $d$ and $|D_i(f_j)|\to0$, then $F$ has exactly $d/2$ poles in $\operatorname{int}K_i$, counted with multiplicities.

This applies in particular when a bounded number of poles of bounded orders move down the reflection tree. All tiles beyond depth one are contained in a fixed compact subset of the open disks. The estimate prevents loss of the total area in arguments using [the boundary integral at critical centers](the-area-identity-at-critical-centers.md).

## 1. Compactness and the boundary integral

Write $f(z)=az+P(z)/Q(z)$ with $Q$ monic of degree $l\le n-1$ and $\deg P<l$, allowing zero numerator. The coefficients of both polynomials are uniformly bounded. For $Q$ this follows from its roots. To see the bound for $P$ choose a fixed large circle $|z|=R_1$ containing the disks strictly inside. On $|z|\ge R_1$ write
$$
           f(z)=az+\sum_{h\ge1} b_h z^{-h}.
$$
Nonnegativity of the area inside the image of the circle, by substituting this Laurent series into the area integral, gives $\sum h|b_h|^2 R_1^{-2h}\le R_1^2$. Cauchy–Schwarz gives a uniform bound for $f(z)-az$ on $|z|=2R_1$, hence for $P$ there and for all its coefficients. Off $E$ the monic denominator is bounded away from zero on compact sets. This proves the radius bound on the images of the parameter circles. It also yields a subsequence with fixed $l$, convergent coefficients and convergence of all derivatives on compact subsets off $E$, using the reciprocal coordinate at infinity for the principal part. The reduced limit $F$ still has a simple pole at infinity even if finite factors cancel.

Fix a circle $\Gamma=\partial K_i$ oriented counterclockwise and suppose its enclosed physical area tends to zero along the subsequence. For **every** smooth compactly supported real one-form $\eta$ on the finite physical plane,
$$
             \int_\Gamma F^*\eta
                 =\lim_j\int_{D_i(f_j)}d\eta=0.                           \tag{1}
$$
Indeed each physical wall is simple, positively oriented, and the boundary parametrizations converge with their first derivatives. Equation (1) records cancellation with orientation even if the limiting curve retraces subarcs.

## 2. The count on the normalized curve

Use the antiholomorphic reflection $\sigma(z)=c_i+r_i^2/(\bar z-\bar c_i)$ in $\Gamma$. Map the parameter sphere to the product of two spheres by
$$
                  z\longmapsto (F(z),\overline{F(\sigma(z))}).
$$
Both components are rational. Let $C$ be the compact normalization of its irreducible image, $h$ the induced finite holomorphic map of the sphere onto $C$, and $\pi$ the first projection from $C$. Thus $F=\pi h$. Swapping the two factors and conjugating lifts to an antiholomorphic involution $\tau$ of $C$ since it preserves the image and acts on its local branches. In particular $h\sigma=\tau h$ by equality on the nonsingular part and continuation.

We claim that for every smooth one-form $\beta$ on $C$,
$$
                                \int_\Gamma h^*\beta=0 .                  \tag{2}
$$
On the circle the product point is $(F,\bar F)$. Away from the finitely many first coordinates of singular image points and critical values of $\pi$, each value on the trace therefore determines a **unique** point of $h(\Gamma)$ and the first projection has a local holomorphic inverse there. Near such a value, all nearby points of the trace in $C$ lie in that one inverse chart by compactness of $h(\Gamma)$. Consequently on the part over this neighborhood $\beta$ can be represented by pulling back a smooth planar one-form. After cutting off in the first coordinate near the finite exceptional set, use a finite partition of unity on the remaining compact planar trace and apply (1). The cutoffs can tend to one off the exceptional values, with moduli at most one. Only finitely many points of $\Gamma$ map to those values since $F$ is nonconstant. Dominated convergence on $\Gamma$ proves (2).

For a point $y$ outside $h(\Gamma)$ let $M(y)$ count inverse images of $h$ in $\operatorname{int} K_i$ with multiplicity. This bounded function is locally constant there. The missing curve has area zero. By change of variables for the finite map and Stokes' theorem, (2) gives
$$
                       \int_C M\,d\beta
                            =\int_{K_i} h^*d\beta=0 .
$$
Testing in coordinate disks shows both distributional first derivatives of $M$ vanish. Thus $M$ is constant almost everywhere on connected $C$, hence has this same constant value at every point off the trace. By $h\sigma=\tau h$ the number of preimages outside $K_i$ at $y$ equals $M(\tau y)$. This proves $M=\deg(h)/2$ there. The fiber of $\pi$ above infinity misses $h(\Gamma)$ because $F$ is finite on the circle. Summing with the local degrees of $\pi$ over this fiber gives exactly $\deg(\pi)\deg(h)/2=d/2$ poles of $F$ inside $K_i$.

Two collapsing circles would therefore account for all $d$ poles in disjoint finite disks, contradicting the pole at infinity. If the uniform lower bound for all but one area failed, a subsequence with two fixed collapsing circles would exist by finiteness and the compactness in Section 1. This proves the proposition.

**What worked.** Following both a rational function and its reflected conjugate makes the orientation cancellation on the physical trace persist on the normalized curve. A scalar area identity alone gives no such immediate count. [Checks](check_wall_collapse.py) cover a collapsing ellipse and the multiplicity arithmetic.

**Limits.** A single wall can collapse. For example $z+s/z$ on the unit exterior as $s\uparrow1$ gives an ellipse of area $\pi(1-s^2)$ and the limiting map has one of its two poles inside the disk. One may remove additional closed disks from the exterior without affecting this example.

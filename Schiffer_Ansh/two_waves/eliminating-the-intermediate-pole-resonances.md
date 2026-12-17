# Eliminating the intermediate pole resonances

**Theorem.** Use just the geometric assumptions in Section 1 of [the rational image theorem](rational-images-of-several-disks.md). Thus the true planar exterior is the image of the open exterior of a finite collection of two or more pairwise disjoint closed disks by a rational map regular and one-to-one on the closed exterior. The map has a simple pole at infinity. Its finite poles and those of its conjugate are simple, lie in open reflected tiles and project to distinct points away from the two infinities. Assume (2) there on the ordinary first derivatives, and distinct neighbor limits (3) there at each finite pole.

Then at **every** $k>0$ and for **any two distinct prescribed directions**, including opposites,
$$
 u^\infty_D(\hat x,d_j,k)=u^\infty_{D'}(\hat x,d_j,k)
       \quad(\hat x\in S^1,\ j=1,2)\qquad\Longrightarrow\qquad D=D'
$$
for every admissible bounded sound-soft competitor with $C^2$ boundary and connected exterior. No frequency, angle, algebraicity or derivative tests at the finite poles are needed beyond the geometric assumptions stated above.

In particular the potential exceptions in the [sine](sine-test-at-an-intermediate-pole.md) and [curvature](curvature-test-at-an-intermediate-pole.md) tests cannot occur. The new point is to keep the very last physical coordinate in the expansion, including at a critical point. Before that last operation, reversing the sign simply reverses the square root variable in a normalized series. The last operation has the **same horizontal coordinate** for both signs.

## 1. The common expansion before the last integral

Suppose $D'\ne D$. Sections 2–5 of the rational image theorem force a fixed pair of lifts, the first direct and the second at an auxiliary pole with a finite final coordinate. Use the notation of the sine test:
$$
 X=S^2,\qquad |S|\asymp U\to\infty,\qquad T=a_* S+o(U),\qquad
        p=k^2/4,\quad \gamma=\alpha a_*,\quad \alpha\beta=-p.
$$
Here $T$ is the direct physical coordinate, $X$ the large coordinate at the intermediate pole, $a_*\ne0$ is common to the fields and $\alpha,\beta$ are one incident pair. Use $\sigma=\pm1$ for the simultaneous sign in the two coefficients. For nonparallel waves we use the field and its physical conjugate for each direction. For opposite directions we use the two outgoing fields. In either case the two signs for a direction have the same maximal incoming neighbor $B$ since $\gamma^2=-4p(b_C-b_B)$ and the neighbor limits are distinct. The outgoing neighbor $C$ and the final coordinate $Y$ are common to all the fields. The sine test proves that for each sign the leading power in (2) there is zero. In the nonparallel case apply its argument with each choice of signs on common growing disks.

The odd parts of $Q_B$ in that calculation agree for the two signs after division by their respective leading coefficients. Indeed each starts after normalization with $S$, and the change at $B$ vanishes. If the difference had leading term $A S^{1-2j}$ for $j\ge1$, the unit-turn calculation after (12) of [the intermediate pole lemma](passing-through-one-intermediate-pole.md) would require
$$
                    \Phi_{1/2-j}(-pc_B)=0.
$$
But $x=k\sqrt{c_B}$ is a nonzero integral multiple of $\pi$. At $t=-x^2/4$ we have $\Phi_{1/2}(t)=0$ and $\Phi_{-1/2}(t)=\cos x\ne0$. Successively using
$$
       \Phi_{\mu-1}(t)=\Phi_\mu(t)+t\Phi_{\mu+1}(t)/(\mu(\mu+1))
$$
expresses each $\Phi_{1/2-j}(t)$, $j\ge1$, at this point as $\cos x$ times a polynomial in $t$ with rational coefficients and constant term one. It cannot vanish by transcendence of $\pi$. This proves the assertion.

We use the approximations (4)–(6) of the sine test, on the same scaled annuli. For the sign $\sigma$ let $h_\sigma(S)$ be the segment approximation to the vertical trace **before** its final operation with $T$. In this notation the argument is $S$, so the coordinate of differentiation in the last operation is $Y(S^2)$. For any fixed $N$, at the end of the segment,
$$
 h_\sigma(S)=K_\sigma e^{\sigma\gamma S}
  \exp\left(\sum_{j=1}^N\frac{\ell_j}{(\sigma S)^j}
               +O(U^{-N-1})\right),\qquad K_\sigma\ne0.                   \tag{1}
$$
The constants $\ell_j$ agree for the two signs, and can depend on the incident direction. The approximation is used on the entire annulus, including where the actual field need not be approximated. On growing disks the normalized errors in the zero equation are exponentially small, as proved in Section 2 of the sine test.

Here are details justifying (1).

* The input to the first operation is the retained exponential in (2) of the sine test. The identity of the normalized odd parts above and the oddness of that change in $S$ show that, up to a constant, the other sign's input is obtained by replacing $S$ by $-S$. The multipliers of the exponentials have convergent series at infinity with nonzero constant terms.
* The first inverse $L_{C,A}^{-1}$ and the finite operators that follow it have coordinates depending on $S^2$ only. For the second sign take the negative of the first sign's segment direction, with the same length. Under $S\mapsto-S$ the full oriented integrals are carried to those for the other sign because the differential is a physical coordinate differential. Thus the normalized segment constructions before the last operation are identical under this substitution. The common segment length can be chosen small enough for all the finitely many growing disks used. Compact prefixes and regular additive contributions have been discarded with exponentially small relative error on those disks.
* To see existence of the expansions, conjugate the integral operators by the retained exponential. Their integral parts have norm $O(U^{-1})$ by Section 2 of the sine test. Truncate inverse Neumann series after $N$ integrals, with error $O(U^{-N-1})$. At the endpoint of the resulting finite iterates let $t_i$ be the successive backward complex displacements on the segment. The weight is $e^{-\sigma\gamma\sum_i t_i}$. All kernels, with the coordinate derivatives included, have Taylor expansions in $1/S$ with polynomial coefficients in the $t_i$. For the first operation the possible growing factor is $S^2$ multiplying a derivative of order $S^{-3}$, and the product in the kernel series is $O((1+\sum|t_i|)/U)$ at bounded displacements. More explicitly at an output $s$ and earlier point $s-t$, the difference $C(s^2)-C((s-t)^2)$ is $O(|t|/|s|^3)$ for $|t|\le |s|/2$. Multiplication by $s^2-b_*$ therefore gives an analytic function of $1/S$ bounded on $|1/S|\le c/(1+\sum|t_i|)$, with $b_*$ the physical anchor and $c$ fixed sufficiently small. The other kernels with finite coordinates have the same property. Cauchy's estimate bounds the Taylor remainders by $O(U^{-N-1}(1+\sum|t_i|)^{N+1})$ on a sufficiently short segment. The weight makes this integrable with a constant independent of $U$. Extending the polynomial moments to the full rays costs exponentially small errors since the omitted region has total length of displacements at least a fixed multiple of $U$. This proves the expansion and also proves it uniformly at points in the last half of the segment, with their own endpoint in place of $S$. Taking the logarithm after removing the nonzero constant gives (1).

## 2. The final operation

Each finite coordinate is a nonconstant composition of a local inverse, finitely many fractional linear maps and a nonconstant rational map. Thus for an **even** integer $m\ge2$ we have
$$
             Y(S^2)=y_0+y S^{-m}+O(S^{-m-2}),\qquad y\ne0 .
$$
Let $M_\sigma(T,S)$ be the ratio of the output of the final operation to $h_\sigma(S)$, with the opposite argument $T$ held fixed. For $|T|=O(U)$ we claim
$$
 \log M_\sigma(T,S)=
        \frac{p m y(T-b_*)}{\sigma\gamma S^{m+1}}
       +\frac{p m(m+1)y(T-b_*)}{\gamma^2 S^{m+2}}
       +O(U^{-m-2}).                                                       \tag{2}
$$

Indeed at displacement $t$ the kernel times the coordinate derivative is
$$
 J_s(Y(S^2)-Y((S-t)^2),T-b_*)\frac{d}{d(S-t)}Y((S-t)^2).
$$
The derivative equals $-my S^{-m-1}-m(m+1)y t S^{-m-2}+O((1+|t|)^2U^{-m-3})$. The derivative $J_s$ of the characteristic kernel is $-p(T-b_*)+O((1+|t|)U^{1-m})$ since the coordinate difference is $O(|t|U^{-m-1})$. The product error from the latter term is $O((1+|t|)U^{-2m})$, which suffices since $2m\ge m+2$. On the last half of the segment the ratio of traces at $S-t$ and $S$ equals $e^{-\sigma\gamma t}(1+O((1+|t|)U^{-2}))$ by (1). The other half is exponentially suppressed. Integrating $1,t$ against the exponential gives $1/(\sigma\gamma),1/\gamma^2$, respectively. The square of the integral correction is $O(U^{-2m})$, proving (2).

At a growing zero, using (1) with $N=m+1$, the scalar equation is therefore
$$
 e^{\sigma(\alpha(T-a_*S)+\beta Y(S^2))}
   =-K_\sigma \exp\left(\sum_{j=1}^{m+1}\ell_j(\sigma S)^{-j}
                       +\log M_\sigma(T,S)+O(U^{-m-2})\right).           \tag{3}
$$
In the opposite-direction case it also holds on the continued positive approximating graph for $\sigma=+1$, even on the opposite ray. This use of (3) concerns the zero of the approximating equation on the annulus. By Sections 3–4 of the sine test the actual common zero at a selected point on the opposite ray differs in $T$ from that approximating zero by $O(e^{-cU})$. Thus there (3) holds for both signs at the **same** $T$, using (2) and absorbing exponentially small differences in the error.

## 3. Contradictions for both choices of directions

**Opposite directions.** Multiply (3) for the two signs at the selected common zero on the opposite ray. The left side is one, so first $K_+K_-=1$ by taking limits. Take the logarithm near one on the right. The first terms of (2) cancel **including the entire displacement $T-a_* S$**. The second terms add. Thus
$$
 0=2\sum_{\substack{2\le j\le m\\j\ {\rm even}}}\ell_j S^{-j}
      +\frac{2p m(m+1)y a_*}{\gamma^2 S^{m+1}}+o(U^{-m-1}).              \tag{4}
$$
All coefficients in this finite expansion must vanish by successive multiplication by powers of $S$ and passage to the limit. Since $m+1$ is odd, no term in the sum can cancel the last displayed coefficient. It is nonzero, a contradiction.

**Nonparallel directions.** For each choice of signs for the two waves take a common growing disk and available zeros as in Section 3 of the sine test. This is possible because the two real growth forms are independent. For a wave with unsigned coefficients $\alpha,\beta$, take the logarithm of (3) and divide by $\sigma\alpha$. The result through order $m$ is
$$
 T-a_* S=D_\sigma+
         \sum_{j=1}^{m-1}\frac{\ell_j}{\sigma^{j+1}\alpha S^j}
         +\left(\frac{\ell_m}{\sigma\alpha}
                  +\frac{(m+1)p y}{\alpha^2}\right)S^{-m}
         +o(U^{-m}).                                                       \tag{5}
$$
Here $D_\sigma$ lies in a fixed translate of $(2\pi i/\alpha)\mathbb Z$. We used $\gamma=\alpha a_*$ and $\alpha\beta=-p$. In particular the contribution at order $m$ from the last operation and the direct exponential is independent of the sign.

For a given choice of signs the difference of the two constant terms lies in a fixed translate of a discrete lattice of rank two, since $\alpha_1/\alpha_2$ is nonreal. It tends to zero, hence is zero for all sufficiently large scales. Successive comparison in (5) forces equality of all the coefficients through order $m$. Do this for the four sign choices. The fixed lifts and $a_*$ are common, and the coefficients in (1) do not change when the other wave's sign changes. Averaging the order $m$ equality over the signs gives
$$
                          (m+1)p y/\alpha_1^2=(m+1)p y/\alpha_2^2 .
$$
This is impossible since $y\ne0$ and the directions are nonparallel.

Both possibilities have led to contradictions, proving the theorem.

**What worked.** The normalizations for opposite growth signs are related by the exact substitution $S\mapsto -S$ before the last integral. After that integral the horizontal variable is shared. The first moment of the final kernel therefore produces an odd power in (4) while the earlier terms have only even powers. [Checks](check_last_finite_coordinate.py) verify the sign substitution, the first two moments and both contradictions for several orders of vanishing.

**Scope.** This removes the restrictions at exceptional frequencies in the rational image theorem. Its original geometric assumptions, including the ordinary derivative test and separation of the auxiliary poles and neighbor values, still apply. The theorem concerns the plane.

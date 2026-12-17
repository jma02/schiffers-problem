# Coincident neighbor values at a pole

Use the [rational image theorem](rational-images-of-several-disks.md) for a planar sound-soft exterior parametrized by a rational map on the exterior of $m\ge2$ disks. Keep the assumptions on the exterior map, the simple poles and their projections, and the ordinary derivative test (2) there. **Drop** the assumption that the limiting physical values in (3) there are distinct. Write $B(X)=b_B+c_B/X+O(X^{-2})$ for any neighbor at a pole. Call $B$ exceptional at $k$ when
$$
             \Phi_\nu(-pc_B)=0
             \quad\text{for some }\nu\in\mathbb Z+1/2,\qquad p=k^2/4,      \tag{1}
$$
with the series (4) there.

**Theorem.** A match to a distinct admissible competitor at two prescribed distinct directions requires, at some finite pole, a neighbor $C$ and a value $b\ne b_C$ attained by **at least two exceptional neighbors**. For nonparallel directions there must also be a third exceptional neighbor with value different from both $b$ and $b_C$. More precisely for some $b_1,b_2\ne b_C$ attained by exceptional neighbors, at least one attained by two exceptional neighbors,
$$
                \frac{b_C-b_1}{b_C-b_2}
                      =\left(\frac{\bar d_1}{\bar d_2}\right)^2 .          \tag{2}
$$

Consequently with two parameter disks **all distinct pairs** suffice at every frequency, and with three disks **all nonparallel pairs** suffice at every frequency. For any number of disks, possible exceptions for all direction pairs together are locally finite in $k>0$ by the estimate after (3) of [the intermediate pole lemma](passing-through-one-intermediate-pole.md) and its proof. These conclusions allow arbitrary admissible planar competitors.

## 1. Separating equal values

The proof through Section 3 of the rational image theorem did not use separation of the neighbor values. At the selected pair of lifts use $T$ for the direct coordinate and $X$ for the intermediate pole. The second coordinate finishes at a finite vertex, with exit neighbor $C$. For each distinct value $b$ let
$$
                        Q_b=\sum_{B\ne C,\ b_B=b} Q_B
$$
in (9)–(12) of the intermediate pole lemma. Use subscripts $B$ for a specific neighbor and $b$ for a group. Write
$$
 D_{b,n}(X)=\int_X^{X^{[n]}} I(-p(C(X)-b)(X-t))\,dQ_b(t),\qquad
                I(z)=\sum_{j\ge0}\frac{z^j}{(j!)^2}.
$$
The right hand side of (12) there is exactly $-\sum_b D_{b,n}$. If $b=b_C$, the kernel argument is bounded on the circle of $n$ turns for fixed $n$, since $C(X)-b_C=O(1/X)$. Thus (10) there and Cauchy's estimate give
$$
       \log^+|D_{b_C,n}(X)|\le C_n(1+|\arg X|+\log |X|).                   \tag{3}
$$
The argument of $X$ includes all turns.

For the groups $b\ne b_C$ the limits $-p(b_C-b)$ are distinct and nonzero. In the small-window estimates preceding the use of [the turn lemma](detecting-a-turn-around-an-intermediate-pole.md), move the term (3) to the left. Its log cost $O(R)$ on the indicated offsets is negligible both relative to $e^{R/2}$ and to $\tau=e^{qR+o(R)}$ for $q>0$ in Section 3 of the rational image theorem. Thus the turn lemma applies to the other **sums** $Q_b$. If $q<1/2$ or $\tau/e^{R/2}$ tends to zero on a subsequence, all their one-turn changes vanish, and (3) alone cannot meet the lower bound (11)–(12) of the rational image theorem. Accordingly $q=1/2$ and we can take $\tau/e^{R/2}\to\lambda>0$. Two turns on a nongrowing disk now give
$$
                Q_b(X)=P_b(X)+Q_b^-(X),\qquad
                 Q_b^-(X^{[1]})=-Q_b^-(X),\quad b\ne b_C ,                \tag{4}
$$
where $P_b$ is a polynomial and $Q_b^-$ has a convergent Laurent expansion in the odd powers of $S=\sqrt X$, with only finitely many positive powers. No assertion about the separate $Q_B$ is being made here.

The upper and lower rate comparisons (12)–(14) there work with the grouped changes, again by (3). Thus for every signed field the maximal group is prescribed by
$$
                       -4p(b_C-b)=\alpha^2 a_*^2                          \tag{5}
$$
with the same $a_*\ne0$ as in [the sine test](sine-test-at-an-intermediate-pole.md). It has $Q_b^-\ne0$ since polynomials make zero change. This gives the ratio in (2). We must still rule out the possibility that every maximal group has just one exceptional neighbor, since there can be other terms in the same group.

## 2. One turn as a linear operator

For a single neighbor $B$ with $b_B=b$, the change at its **own** coordinate vanishes by (9)–(11) of the intermediate pole lemma. Thus, putting $\kappa(X)=-p(B(X)-b)$, integration by parts gives
$$
       Q_B(X^{[1]})-Q_B(X)+\int_X^{X^{[1]}}
                       \kappa(X) I'(\kappa(X)(X-t)) Q_B(t)\,dt=0 .         \tag{6}
$$
Take $X=r e^{i\theta}$ for large fixed $r$ and put $L=2\pi$. The kernel on the turn $\theta\le s\le\theta+L$ is
$$
       K_r(\theta,s)= i r e^{is}\kappa(r e^{i\theta})
                I'\big(r\kappa(r e^{i\theta})(e^{i\theta}-e^{is})\big) .
$$
It is periodic under simultaneous addition of $L$ in both angles. On the space of continuous functions on $[0,L]$ with supremum norm define $M_{B,r} f=g$ by
$$
      g(\theta)+\int_0^\theta K_r(\theta,s+L)g(s)\,ds
                = f(\theta)-\int_\theta^L K_r(\theta,s) f(s)\,ds.          \tag{7}
$$
This is a bounded operator by Volterra inversion. For $f(\theta)=Q_B(r e^{i\theta})$ on the starting turn its $n$-th iterate gives the next $n$ turns by (6). It is the identity plus a compact operator. Indeed the two integral operators in (7) take bounded sets into bounded equicontinuous sets, and the inverse on the left is bounded. These operators converge in norm as $r\to\infty$ to the same formulas with $r\kappa(r e^{i\theta})$ replaced by $-p c_B e^{-i\theta}$, by uniform convergence of kernels and bounded inversion.

If $B$ is not exceptional, $M_{B,r}+1$ is invertible for sufficiently large $r$. To prove this, first check injectivity at the limit. A solution of the limiting equation $g=-f$ has $f(L)=-f(0)$ by the equation at $0$ and $L$. Extend it antiperiodically, so $f(\theta+L)=-f(\theta)$. The limiting kernel depends only on $s-\theta$. Thus the left side of the change identity in (6), now in the angle variable, acts by multiplication on the Fourier coefficients of frequencies $\nu\in\mathbb Z+1/2$. The multiplier is $-2\Phi_\nu(-pc_B)$ by applying the unit-turn integral to $X^\nu$ as at the end of the intermediate pole lemma. This computation for the smooth modes applies to coefficients of continuous functions by integrating against the mode and changing integration order. All these multipliers are nonzero by assumption. Completeness on the double interval gives $f=0$.

For clarity, both invertibility from injectivity here and the resolvent argument below follow by finite-rank approximation. Write $M=1+K$ with $K$ compact as above. On $|\xi-1|>\epsilon$ approximate $K$ within $\epsilon/2$ by finite rank $F$, for example by piecewise linear interpolation of its equicontinuous outputs. Factor $\xi-M$ using the invertible $A=(\xi-1)1-(K-F)$ and $1-F A^{-1}$. For the latter factor invertibility is equivalent to a finite-dimensional determinant on the range of $F$, with failure giving a kernel. The determinant is analytic and nonzero near infinity. Thus the resolvent is meromorphic off $1$, and at $-1$ injectivity suffices. Norm convergence gives the claimed invertibility for large $r$.

## 3. Extracting the antiperiodic part

Fix $b\ne b_C$ and take $r$ sufficiently large for all the nonexceptional neighbors in this group. Let $f_B$ now denote just the restriction of $Q_B$ to the starting turn, and write $f_0,f_-$ for the restrictions of $P_b,Q_b^-$ there. Formula (4) gives for every integer $n\ge0$
$$
        \sum_{b_B=b} M_{B,r}^n f_B=f_0+(-1)^n f_- .
$$
Multiply by $\xi^{-n-1}$ and sum for $|\xi|$ large. By meromorphic continuation off $1$,
$$
           \sum_{b_B=b}(\xi-M_{B,r})^{-1}f_B
                =\frac{f_0}{\xi-1}+\frac{f_-}{\xi+1}.                     \tag{8}
$$
All terms of nonexceptional neighbors are holomorphic at $-1$. Thus if there are no exceptional neighbors, $f_-=0$. If there is just one, say $B_0$, its resolvent term has at most a simple pole with residue $f_-$. Multiplying that term by $\xi-M_{B_0,r}$ and taking residues gives
$$
                             M_{B_0,r}f_-=-f_- .
$$
This proves (6) for $Q_b^-$ with the coordinate $B_0$, since its next turn actually is $-f_-$. The identity holds for all sufficiently large radii. By integration by parts this is precisely the vanishing change at $B_0$ required for the half-power calculation. In particular we have not assumed that the individual $Q_B$ are periodic after two turns, or that an arbitrary eigenspace of (7) is one dimensional.

If a maximal group has no exceptional member this contradicts (5) and nonvanishing of $Q_b^-$. Suppose each maximal group has exactly one. We verify the two remaining uses of the earlier proofs.

* The two-exponential expansion in Section 1 of the sine test uses (4) and applies to every $b\ne b_C$ having nonzero change. The leading powers for the maximal groups are now constrained by (6) for their unique exceptional member, by the calculation above. The strict gap estimates in Section 2 there are between **different values** $b$. The additional term (3) is exponentially smaller on each growing disk. Thus the same segment approximations and power comparisons apply.
* In Section 4 of the sine test the field $W$ with canceled incident part gives a one-turn identity for the auxiliary trace $g_W$. In our setting the left side of (12) of the intermediate pole lemma can have a nonzero right side from $b_C$ only. Indeed the one-turn small-window comparison applies to the other groups since the initial $O(U^{3/4})$ bound there is unchanged. Consequently the one-turn inequality for $g_W$ acquires an additive term at most $\exp(C(1+|\arg X|+\log|X|))$ by (3). It preserves the bound $\log^+|g_W|\le C'(U^{3/4}+|\arg X|)$ on the outer circle. In detail, advancing or retreating one interval of angles by Gronwall bounds the next supremum by a fixed multiple of the previous one plus $\exp(C'(1+R+|\arg X|))$ there. Iteration gives the stated bound since $\log|X|=R+O(1)$ and $R=o(U^{3/4})$. The inward estimate and continuation through the half-turn are unchanged.

The sine test therefore gives order $1/2$ for each maximal group. Its normalized odd part for both signs is unique by (6) for the **same** exceptional member, exactly as in Section 1 of [the last integral proof](eliminating-the-intermediate-pole-resonances.md). The two contradictions (4) and (5) there now apply without change. Thus at least one maximal group has at least two exceptional members. Since the two maximal values are different for nonparallel directions, this proves all the assertions.

**What worked.** The resolvent identity (8) isolates a change of sign even when the individual terms in the sum have unknown changes. Only the sum is first known to return after two turns. [Checks](check_neighbor_projection.py) verify the limiting multipliers and the residue calculation in a finite model with canceling terms.

**Scope.** When multiple exceptional neighbors contribute to the same maximal value, (8) gives a sum of residues. It need not give the individual boundary equation (6) for that sum. The assumptions on distinct projections of the poles and on the ordinary derivatives are separate.

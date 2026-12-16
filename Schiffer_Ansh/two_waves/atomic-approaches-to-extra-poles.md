# No atom at a paired additional pole with finite physical coordinate

Use the [paired cusp theorem](paired-cusps-of-a-common-zero-curve.md) for the two prescribed nonparallel waves. Thus $A(t)=f(1/t)$, $B(u)=\overline{f(\bar u)}$ and the extra punctures are
$$
                    r_j=\bar p_j,\qquad s_j=1/p_j .
$$
At $u=s_j$ the physical coordinate $Y=B(u)$ is finite and regular. At $u=r_j$ it has a pole. The roles are reversed for $X=A(t)$. The following result distinguishes the two kinds of additional end. An atom means positive mass of a single point on the boundary of the disk parametrizing the normalized common zero curve.

**Theorem.** If $\mu_{\xi,a}$ at either $t=0$ or $t=\infty$ has an atom, it cannot be shared with a measure $\mu_{\eta,b}$ at any $u=s_j$. Interchanging the coordinates, an atom at either $u=0$ or $u=\infty$ cannot be shared with a measure at $t=r_j$.

In particular each atom for $t=\infty$ requires an atom at some lift of $u=r_j$, of at least twice its mass. Each atom for $u=0$ requires one at $t=s_j$ of at least twice its mass. For $t=0$ the possible partners of an atom reduce to $u=\infty$ or $u=r_j$, with the analogous reversal for $u=\infty$. The competitor has no assumed continuation property. The proof uses the full turn of [the algebraic arc argument, Section 2](rational-exteriors-and-algebraic-arcs.md), but the curve at the boundary point need not admit any fractional-power expansion.

## 1. Two logarithms at a common atom

Rotate the parameter disk to place a proposed common atom at $1$, and take $p=(1+z)/(1-z)$ in the right half-plane. Denote the two masses by $a_1,a_2>0$. Define
$$
 T=\begin{cases}
          A(t)&t\to0,\\
          B(t)&t\to\infty,
    \end{cases}\qquad
 y=Y-y_0,\quad y_0=B(s_j).
$$
In each closed angular sector strictly inside the right half-plane, for large $p$ the two projections belong to the specified lifted ends. Choosing logarithms there,
$$
        \log T=a_1p+o(|p|),\qquad -\log y=a_2p+o(|p|).                       \tag{1}
$$
The derivatives are $a_1+o(1)$ and $a_2+o(1)$ respectively.

Indeed the holomorphic function with real part a pulled-back cusp height is the integral of $(\zeta+z)/(\zeta-z)$ against its representing measure, up to an imaginary constant. Its atom contributes exactly the corresponding multiple of $p$. After division by $|p|$ the rest tends uniformly to zero in the indicated sectors by dominated convergence, using boundedness of the scaled kernels and their convergence to zero away from $\zeta=1$. In particular the two heights tend to infinity, so the points are in the specified horoballs. A cusp coordinate and the reciprocal of $T$, respectively $y$, differ by a regular factor nonzero at the puncture. This uses simplicity of the exterior pole and $B'(s_j)\ne0$. Taking the logarithm of the factor changes the expression by a bounded term, with fixed choices on a connected sector. Cauchy's estimate on smaller sectors proves the derivative assertions.

Each of the two functions in (1) is invertible on a narrower terminal sector, with image containing a still narrower such sector. Injectivity follows by integrating the derivative close to its nonzero limit on a convex cone cut off by a vertical line. For large target $h$ in a strictly smaller cone, use Rouché on $|p-h/a_i|=\delta|h|$ with a fixed small $\delta>0$ to get existence. Thus we can parametrize by $\log T$ or $-\log y$. Put $q=a_1/a_2>0$. On every fixed interval of arguments of $T$,
$$
    |y(T)|=|T|^{-1/q+o(1)},\qquad
           \frac{T y'(T)}{y(T)}=-1/q+o(1),\qquad
                      |\arg y(T)|=o(\log|T|).                              \tag{2}
$$
These are lifted arguments. On a bounded turn in $-\log y$ the derivative of $\log T$ with respect to that variable tends to $q$. The whole turn stays on the common zero curve. This conclusion uses only an inverse on the terminal cone, with arbitrarily large margin in the imaginary direction as the real part grows.

## 2. The trace forced by this curve

For either choice of field set $\alpha=ik\bar d/2$, $\beta=ikd/2$, with both signs reversed together for the physical conjugate. Normalize by the constant incident phase if translating the anchors. Write $L(Y)$ for the vertical total trace, on the determination along our curve, as in the [algebraic arc proof](rational-exteriors-and-algebraic-arcs.md). Put $\gamma=\alpha$ for $t\to0$ and $\gamma=\beta$ for $t\to\infty$. With $\mu=\Re(\gamma e^{i\theta})$, $T=R e^{i\theta}$, we have
$$
\begin{aligned}
 |L(Y(T))|&\le C_\epsilon e^{(\max(\mu,0)+\epsilon)R},\\
 L(Y(T))&=c_* e^{\gamma T}(1+o(1))\qquad(\mu\ge c>0),                       \tag{3}
\end{aligned}
$$
where $c_*$ is nonzero. The bounds are uniform on any bounded interval of lifted angles of $T$. The possible unbounded turn of $y$ in (2) is allowed.

Here are details for both cases. Use the integrated characteristic formula (4) of the [degree two proof](rational-exterior-degree-two.md), with $J(v)=\sum_{l\ge0}(-k^2v/4)^l/(l!)^2$ in a single product variable. Fix the two initial histories at a large cutoff radius, permitting bounded angular adjustments there. The vertical coordinate then follows $Y(T)$ along the chosen ray.

* If $T=X=A(t)$, subtract the incident solution. The horizontal scattered trace and its integral cost $O(e^{C\sqrt R})$ because this is the exterior pole. The equation for $L-e^{\beta Y}$ in anchors translated to zero is (9) of the algebraic arc proof. Its forcing term is $-e^{\alpha T+\beta Y(T)}$ up to $O(e^{C\sqrt R})$. From (2) we can fix any $0<\delta<1/q$ and bound $|dY(v e^{i\theta})/dv|\le C v^{-1-\delta}$. On $R/2\le v\le R$ the vertical integral kernel including this derivative is bounded by $C R^{-\delta}\exp(C\sqrt{(R-v)R^{-\delta}})$. On the earlier segment the crude kernel bound is a polynomial times $e^{C\sqrt R}$. Dividing by the weight $e^{\rho R}$ gives vanishing integral norm on a late tail for $\rho>0$ uniformly separated from zero. A running supremum first gives the upper bound with $\rho=\max(0,\mu)+\epsilon$. For $\mu\ge c$ use $\rho=\mu$ and substitute the bound back to obtain the second line of (3). The bounded vertical incident term does not affect the relative error.
* If $T=B(t)$, the first physical coordinate $A(t)$ stays bounded and has derivative $O(T^{-2})$. By the reflected trace estimate (6) of the degree two proof the horizontal total trace has leading term $-e^{\alpha A(t)+\beta T}(1+o(1))$ on growing rays, and has the first bound of (3) everywhere on the chosen turns. The estimate uses just one pole chart and the finitely many compact loop generators, as in Section 2 of the paired cusp theorem. Its horizontal integral at the actual bounded second coordinate is lower order on growing rays by the factor $O(v^{-2})$ from the first coordinate derivative. All compact prefix terms are bounded. The equation for the vertical trace now has kernel bounded by $C v^{-1-\delta}$ on the final ray, since both coordinates remain bounded. The same weighted argument proves (3), now with the opposite sign for the leading term.

In particular $q\le1/2$. To see this, choose a maximizing ray in (3). At this additional pole the independent vertical trace bound from the [compact loop estimate, Section 1](rational-exterior-degree-two.md) is
$$
         |L(Y)|\le \exp\left(C(1+|\arg y|)+C |y|^{-1/2}\right).              \tag{4}
$$
Indeed after a fixed access, each whole turn at this puncture can be moved to the cutoff circle with bounded added compact length. The direct trace is regular and the changes cost at most the displayed bound since $A(u)$ has a simple pole. Substituting (2) in (4) would give strictly subexponential growth in $R$ if $q>1/2$.

## 3. One turn on the second lifted end

Fix the determination reached at a large starting radius on one growing ray. On the whole lifted neighborhood of $y=0$ we have
$$
                       L(Y)=g(Y)+l(Y)
$$
where $l$ is holomorphic through $y=0$ and $g$ is the vertical trace of a solution $M(X,u)$ entire in its first coordinate, zero at $X=A(u)$. This is (6) of the algebraic arc proof. The splitting at one fixed access continues along every turn in that neighborhood. Indeed the regular summand extends through the puncture and the other summand is continued by the diagonal integral. Thus $l$ is bounded by the same constant even if the history to the starting point of a turn winds increasingly often.

For any circle $|y|=\rho$ sufficiently small and any starting angle, with either orientation, (10)–(11) there give
$$
            |g_{\rm end}-g_{\rm start}|
                       \le C\int_{\rm turn}|g(Y)|\,|d\arg y| .               \tag{5}
$$
At the starting point freeze $X_*=A(u)$. The two values of $M(X_*,u)$ before and after the turn are both zero since the diagonal returns to the same first coordinate and $M$ is entire in it. Only the added vertical integral changes. Integration by parts gives (5) because $|X_*|=O(1/\rho)$, the difference of the two vertical arguments is $O(\rho)$ and $|dY|=\rho |d\arg y|$. In particular the constant does not depend on the earlier turns.

Now take $T_0$ on a maximizing ray so $\gamma T_0=|\gamma|R$, $R\to\infty$. Let $z_0=-\log y(T_0)$ on the chosen lift. Follow $-\log y=z_0+i\theta$ on a fixed interval $[-\epsilon,2\pi+\epsilon]$. Section 1 gives
$$
                         T(\theta)/T_0=e^{iq\theta+o(1)}
$$
uniformly, with bounded changes in the lifted argument of $T$. Thus (3) applies throughout this interval. The normalized real exponent $\Re(\gamma T(\theta))/R$ tends uniformly to $|\gamma|\cos(q\theta)$. Since $0<q\le1/2$, this has a unique maximum at zero on that interval for small fixed $\epsilon>0$.

Choose $\theta_R$ maximizing the actual real exponent on $[-\epsilon,\epsilon]$. Then $\theta_R\to0$. Start the turn there and end at $\theta_R+2\pi$. On a fixed small initial part the quotient $|g(Y)|/|g_{\rm start}|$ is bounded by (3) and maximality, since $l$ is bounded and the growth rate is uniformly positive. Elsewhere it tends to zero uniformly by the strict loss in the limiting real exponent and the first bound of (3). At every fixed positive displacement from the start the quotient goes to zero. Dividing (5) by $|g_{\rm start}|$ and using dominated convergence gives a left side tending to one and a right side tending to zero.

This proves the claimed exclusion. Exchange coordinates to get its counterpart. The remaining alternatives and mass factors follow from (1) of the paired cusp theorem, since a single atom cannot split over different radial limits of the same projection.

**What worked.** A common point mass produces an invertible logarithmic coordinate on wide sectors. That is enough for a complete turn comparing the two values of a single continued trace, even if the vertical path winds without a uniform bound.

**Where this stops.** The proof does not exclude an atom when the second physical coordinate also has a pole. It also needs a common atom to get (1). The measure comparison alone permits singular measures with no atoms.

[Checks](check_atomic_approaches.py) test the logarithmic changes of variable with unbounded turning and the loss after a turn for several mass ratios.

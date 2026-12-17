# Two opposite waves force strict inclusion at high frequency

Let $D$ be a fixed bounded strictly convex planar sound-soft obstacle with **real analytic boundary of strictly positive curvature**. Fix a unit vector $d$.

**Theorem.** There exist $c>0$ and $k_0$ depending on $D,d$ such that for every $k\ge k_0$ and every admissible sound-soft $K$,
$$
 \left.
 \begin{aligned}
 u_D^\infty(\hat x,d)&=u_K^\infty(\hat x,d)\\
 u_D^\infty(\hat x,-d)&=u_K^\infty(\hat x,-d)
 \end{aligned}
 \right\}\quad(\text{all }\hat x)
 \quad\Longrightarrow\quad
 \begin{cases}
 K=D,\quad\text{or}\\
 \overline K\subset D,\quad
 \operatorname{dist}(\overline K,\partial D)\ge c k^{-2/3}.
 \end{cases}                                                       \tag{1}
$$
The competitor may depend on $k$, have many components and have no uniform geometric bounds. Both directions are fixed before measurement. In particular if one knows that $|K|\ge |D|$, or that the two obstacles have equal area, there is uniqueness. The size assumption is unnecessary for the inclusion in (1).

The [two-sided collar](two-sided-clearance-through-grazing.md) proves the separation at the wall. The new task is to rule out every component lying outside $D$. We localize possible simultaneous exterior zeros to two shrinking neighborhoods and use [the physical tangency limit](closed-components-at-a-tangency.md) there. We need no pointwise sign or zero count for that limit.

## 1. Localization to the two tangencies

Write $h=k^{-1/3}$. For each $b>0$, all common exterior zeros of the two total fields with distance at least $b h^2$ from $\overline D$ lie in the following two boxes for all large $k$. At either tangency choose Cartesian axes with horizontal direction parallel to $d$ and vertical direction the exterior normal. Put the tangency at the origin and write the graph as
$$
                  y=f(x)=-\kappa x^2/2+O(x^3),\qquad \kappa>0.
$$
With constants independent of $k$, the boxes are
$$
        |x|\le C_b h,\qquad |y|\le C_b h^2,\qquad
                           y+\kappa x^2/2\ge (b/2) h^2.             \tag{2}
$$
Only smoothness of the host and strict positive curvature are needed for this localization.

To prove it take any sequence of such zeros with $k\to\infty$. At each exterior point $P$ its nearest wall point $p$ has $P=p+\rho\nu(p)$, $\rho>0$. Choose the sign of the incident direction $e\in\{d,-d\}$ so that $e\cdot\nu(p)\le0$, fixing it by passage to a subsequence. The backward incident half-line through $P$ misses $\overline D$ by the support at $p$. Minimize $e\cdot y+|P-y|$ on $\overline D$. The gradient cannot vanish. The minimizer $q$ is on the wall with strict inward normal gradient, hence
$$
      P=q+v r,\qquad r=e+2\beta\nu(q),\qquad
                         \beta=-e\cdot\nu(q)>0,\quad v>0 .           \tag{3}
$$
Indeed the two unit vectors have equal tangential projections and distinct normal components. The strict supporting inequality gives uniqueness.

The [zero-free reflected ray estimate](../scratchpad/illuminated-rays.md) excludes $\beta$ bounded away from zero uniformly for every $v>0$. Therefore $\beta\to0$ and $q$ tends on a subsequence to a tangency. We also have $v\to0$. If $v$ diverged, the limiting nearest normal would be $e$ by boundedness of $D$. If $v$ tended to a strictly positive finite value, the limiting point would lie on the open forward tangent ray. Its unique nearest normal would have positive scalar product with $e$, by taking its scalar product with the displacement from the tangency and using the support at the nearest point. Both possibilities contradict the choice at $p$.

Choose the horizontal axis along $e$ and write $q=(-a,f(-a))$ with $a\downarrow0$. The nearest point $p$ has horizontal coordinate at most zero since $e\cdot\nu(p)\le0$. Thus $P$ does too. Write
$$
 V=v/a,\quad P=(aX,a^2Y),\quad F(u)=a^{-2}f(au),\qquad
 X=-1+V r_x\le0,\quad Y=F(-1)+V r_y/a .
$$
Here $r_x=1+O(a^2)$, $r_y/a\to 2\kappa$ and $0<V\le 1+O(a^2)$. On this whole interval
$$
                     c V\le Y-F(X)\le C V .                        \tag{4}
$$
Indeed the derivative in $V$ is $r_y/a-r_x F'(X)$ and $0\le F'(X)\le\kappa+o(1)$. In particular $b h^2\le\rho\le C a^2 V$.

If $a/h$ is bounded, (2) follows from these formulas and $f(x)=-\kappa x^2/2+O(x^3)$, using $P_y-f(P_x)\ge\rho$. Reflection of the horizontal axis leaves (2) unchanged. Thus it suffices to exclude sequences with
$$
          \lambda=k a^3\to\infty,\qquad
          V\ge c_b\lambda^{-2/3},\qquad
          \mu=\lambda V\ge c_b\lambda^{1/3}.                        \tag{5}
$$
We prove for those sequences that the scattered field $U_e^s$ satisfies
$$
          |U_e^s(P)|=
              \left(1+\frac{2\kappa(q)a V}{\beta}\right)^{-1/2}
                   +o(V),                                         \tag{6}
$$
where $\kappa(q)$ denotes the curvature at $q$. Since $\beta/a\to\kappa>0$, (6) is strictly less than one for all sufficiently large indices. This contradicts a zero of the total field and proves (2) by the sequence argument.

## 2. The scaled outgoing integral

We give the details of (6) including the case $V\to0$. An error just tending to zero in the reflected field would be insufficient then. As in [the tangency limit, Section 1](closed-components-at-a-tangency.md), set
$$
 Q_a(u)=\frac{\sqrt{1+f'(au)^2}}{ka}\,
               e^{-ikau}\partial_\nu U_e(au,f(au)).
$$
For $|au|$ in a fixed small graph and every fixed $j$,
$$
  |\partial_u^j Q_a(u)|\le C_j (|u|+\lambda^{-1/3})^{1-j},\qquad
  Q_a(u)=-2iF'(u)+O_{C^j}(\lambda^{-1})
                    \quad\text{on compact subsets of }u<0.         \tag{7}
$$
In fact $Q_a(u)=(h/a)Q_h(au/h)$ in the notation of that proof, giving the first estimate. For the second use the positive asymptotic expansion of the surface profiles with derivatives. In the current divided by $k$, terms of total order $n\ge1$ on this patch are $O(a(k a^3)^{-n})$ as in the proof of (15) in [the two-sided collar](two-sided-clearance-through-grazing.md). Each $u$ derivative preserves this bound since the positive defining function is comparable to $a$ and all its positive-order $u$ derivatives are $O(a)$. The leading coefficient including the graph factor is $-2if'(au)$. The finite-profile remainder can be taken smaller than the stated error in each required derivative.

Set
$$
 z=X-u,\qquad B=Y-F(X-z),\qquad R=(z^2+a^2B^2)^{1/2},
                    \qquad \phi=(R-z)/a^2 .
$$
The graph contribution to $e^{-ikP_x}U_e^s(P)$ is
$$
        C_0\sqrt\lambda \int_{\mathbb R} e^{i\lambda\phi}
            R^{-1/2} H(\lambda R/a^2)\,Q_a(X-z)\zeta(a(X-z))\,dz,   \tag{8}
$$
where $C_0=-(i/4)\sqrt{2/\pi}\,e^{-i\pi/4}$, $H$ is the normalized Hankel factor of the [tangency integral (4)](closed-components-at-a-tangency.md), and $\zeta$ is a fixed smooth graph cutoff equal to one on a smaller patch. The remainder away from the graph is $O(k^{-N})$ for every fixed $N$ by the same nonstationary argument there. The stationary point in (8) is at $z_*=V r_x$. The Hankel argument is large everywhere, since the physical distance is at least $b h^2$.

We first show that the part outside a fixed small neighborhood of $z/V=r_x$ is $o(V)$. Use smooth cutoffs throughout. We give the scale bounds to make uniformity in both parameters explicit. On a shell $|z|\asymp l$ write the integration variable as $z/l$. The rescaled derivatives of $Q_a(X-z)$ on bounded shells cost at most $C_j\lambda^{j/3}$ by (7), and on large shells $O_j(l)$, including the graph cutoff. The normalized Hankel factor has bounded rescaled derivatives wherever $R$ and its derivatives in that variable are bounded by a constant times the local size of $R$.

* If $|z|\le 2aV$, rescale by $aV$. By (4), $B/V$ stays between two positive constants and its first derivative in this variable is $O(a)$. The phase $\lambda\phi$ has first derivative bounded below in magnitude by $c\mu/a$ and derivatives of positive orders $O_j(\mu/a)$. Indeed it is $(\mu/a)(\sqrt{w^2+(B/V)^2}-w)$ with $w=z/(aV)$. For $aV\le |z|\asymp l\le\epsilon V$, with $\epsilon$ sufficiently small, the positive shells have phase derivative size $\lambda V^2/l$ in the rescaled coordinate and the negative ones $\lambda l/a^2$. Higher derivatives are bounded by these same respective orders. Use $B\asymp V$, $B_z=O(1)$, and
$$
     \phi_z=-\frac{B^2}{R(R+z)}+\frac{B B_z}{R}
            =a^{-2}(z/R-1+a^2 B B_z/R).                            \tag{9}
$$
The first expression applies directly on positive shells and the last on negative ones.

* On $\epsilon V\le z\le M V$ for fixed large $M$, put $w=z/V$. With
$$
 D(w)=B(Vw)/V=r_y/a-(r_x-w)\int_0^1 F'(-1+\theta V(r_x-w))\,d\theta ,
$$
the phase is $\mu\Phi(w)$, where
$$
             \Phi=\frac{D(w)^2}{\sqrt{w^2+a^2 D(w)^2}+w}.           \tag{10}
$$
It has bounded derivatives, and away from the stationary neighborhood its first derivative is bounded away from zero after removing $\mu$. Indeed at $a=0$ and any limiting $0\le V\le1$ we have
$$
  D=\kappa[1+w+V(1-w)^2/2],\qquad
        2wD'-D=\kappa(w-1)[1+V(3w+1)/2].
$$
Thus $\Phi=D^2/(2w)$ has only the critical point one, nondegenerate. On the corresponding negative shells the derivative scale is $\lambda l/a^2$ by (9).

* On $M V\le z\asymp l\le M_1$ for fixed large $M_1$, the derivative scale is $\lambda l$ for $M$ sufficiently large. To see the lower bound in (9), write $B/z=(Y-F(X))/z+\int_0^1 F'(X-\theta z)\,d\theta$. For $z\ge M V$, $B/z$ is bounded below by a positive constant, since either $-X$ is bounded below or $z$ is bounded below. Concavity gives $B/z\le C/M+F'(X-z)$, so $F'(X-z)-B/(R+z)$ stays strictly positive. Rescaled upper bounds follow from $B=O(l)$ and the graph derivatives. For $z<0$ in this range use again the scale $\lambda l/a^2$.

* For $|z|\asymp l\ge M_1$, the positive derivative scale is $\lambda l^3$ by the cubic phase estimate in [the tangency limit, Section 2](closed-components-at-a-tangency.md), now with $a$ as the graph scale. The negative scale is $\lambda l/a^2$, at least a constant times $\lambda l^3$ since $al$ is bounded. In (9), $|a B_z|$ is small by the slope bound. All fixed rescaled phase derivatives are bounded by the corresponding scale.

For clarity about summation, on the bounded shells with $V$ small and $|z|$ small, $X-z$ stays in a compact illuminated interval about $-1$, so there is **no** derivative loss from (7). The phase scales are at least $c\mu$. On the remaining bounded shells they are at least $c\lambda$ with constants depending on the fixed small thresholds, and each derivative costs at most $C\lambda^{1/3}$. The central interval uses the same division according to $V$. The amplitude with measure apart from the current costs $O(\sqrt{\lambda l})$ with all rescaled derivatives, with $l=aV$ on the central interval. The geometric sum of $\sqrt l$ over bounded shells stays bounded. Thus repeated integrations by parts give arbitrary powers of $\lambda^{-1}$ by (5). On large shells the prefactor including the current costs $O(\sqrt\lambda\, l^{3/2})$, so these shells sum with room to spare by the cubic bound. These estimates prove the asserted $o(V)$ remainder.

## 3. The stationary contribution when the ray is short

In the fixed neighborhood of $w=r_x$ use (10). Write $R_0=\sqrt{w^2+a^2 D^2}$, so $R=V R_0$. The integral becomes, up to a smooth cutoff equal to one near the stationary point,
$$
  C_0\sqrt\mu \int e^{i\mu\Phi(w)} R_0^{-1/2}
                 H(\mu R_0/a^2)\, Q_a(X-Vw)\,dw .                  \tag{11}
$$
Here $X-Vw$ stays in a fixed illuminated interval about $-1$. By uniform nondegenerate stationary phase the replacement of $Q_a$ by $-2iF'(X-Vw)$ costs $O(\lambda^{-1})=o(V)$ by (7). All the needed amplitude derivative bounds are uniform. The critical point is exactly $r_x$ by reflection, and $R_0(r_x)=1$. Its Hessian is
$$
          \Phi''(r_x)=
             \frac{\beta^2}{a^2}(1+f'(-a)^2)
                    \left(1+\frac{2\kappa(q)aV}{\beta}\right).
                                                                    \tag{12}
$$
Indeed the physical phase along the wall in arclength has second derivative $\beta^2/v+2\kappa(q)\beta$ by differentiating distance at the reflected source. The horizontal source coordinate has derivative $-a V$ in $w$, and the physical phase increment is $a^3 V\Phi$.

After the replacement in (11), remove the stationary phase factor $e^{i\mu\Phi(r_x)}$. The resulting expression has the form
$$
                A_0+i A_1/\mu+A_2/\mu^2+O(\mu^{-3}),               \tag{13}
$$
where the coefficients are real, continuous up to $a=0$ and $V=0$, and uniformly bounded. In particular by (12)
$$
                     A_0=-\left(1+\frac{2\kappa(q)aV}{\beta}
                                                        \right)^{-1/2}.
$$
For details, change variables smoothly to $\eta$ with $\Phi=\Phi(r_x)+\eta^2/2$ and positive derivative of $\eta$ in $w$. All derivatives needed for a finite stationary expansion are uniformly bounded by (10) and nondegeneracy. The [Hankel expansion](https://dlmf.nist.gov/10.17.E5) in $(\mu R_0/a^2)^{-1}$ has real coefficients times $i^j$ at order $j$, with each positive order carrying $a^{2j}$. Quadratic stationary phase contributes $e^{i\pi/4}\sqrt{2\pi/\mu}$ and the operators $i^j\partial_\eta^{2j}/(2^j j!\mu^j)$ at zero. These follow by Fourier inversion and expansion of the Gaussian multiplier $e^{-i\xi^2/(2\mu)}$, with a bounded remainder using finitely many amplitude derivatives. Combining the constant phases with $C_0$ and the factor $-2i$ gives the stated reality and sign. The expansion and its error are uniform.

When $V$ stays bounded away from zero, (13) suffices. When $V\to0$, the bound $\mu^{-2}=O_b(V)$ from (5) is borderline. We need the following cancellation:
$$
                           A_1(0,0)=A_2(0,0)=0.                    \tag{14}
$$
At $a=V=0$ the amplitude apart from a constant is $w^{-1/2}$, since the graph slope factor is now evaluated at $-1$ and the positive-order Hankel corrections vanish. The phase is $\kappa^2(w+2+1/w)/2$. Make the change
$$
   \eta=\kappa(\sqrt w-1/\sqrt w),\qquad
   \Phi=2\kappa^2+\eta^2/2,\qquad
   w^{-1/2}\frac{dw}{d\eta}
          =\frac1\kappa\left(1+\frac{\eta}{\sqrt{\eta^2+4\kappa^2}}\right).
$$
Every positive even derivative at zero vanishes, proving (14). In (13) the first correction is purely imaginary, hence the modulus differs from $|A_0|$ by at most $C(A_1^2+|A_2|)\mu^{-2}+O(\mu^{-3})=o(V)$ when $a,V\to0$. This proves (6) in all cases, and completes the localization proof.

## 4. Exclusion of outside components

Apply the [two-sided collar theorem](two-sided-clearance-through-grazing.md) with $d,-d$. It gives a whole outer collar in the unbounded joint exterior and a constant $b>0$ such that either $D$ is a component of $K$, or $\overline K$ misses the wall by at least $b h^2$. In either case every other component is strictly inside or strictly outside and the outside components have distance at least $b h^2$ from $\overline D$.

All walls of outside components are reached from the unbounded joint exterior. Indeed a fluid point outside $\overline D$ can be joined to infinity in the connected exterior of $K$. If the path meets $\overline D$, before its first meeting it reaches the free outer collar already connected to infinity outside both obstacles. Thus one may stay outside both. Rellich's lemma and continuity now give zero values of both physical total fields of $D$ on the whole boundary of any exterior component $L$.

The two boxes (2) are disjoint for large $k$. Each component $L$ has connected boundary. In the plane its outer Jordan curve must enclose only material of this component, since any open fluid on its bounded side could not reach infinity through the exterior of $K$, and separate compact components are disjoint. Equivalently, any inner boundary curve would leave fluid trapped inside the outer one. Hence $\partial L$ belongs to a single box.

The whole closure of $L$ belongs to that box as well. Linear coordinate extrema occur on the boundary and so does the minimum of $y+\kappa x^2/2$ since its vertical derivative is one. In the scaled coordinates $S=x/h$, $T=y/h^2$, this puts $\overline L$ in the fixed compact set
$$
      |S|,|T|\le C_b,\qquad T+\kappa S^2/2\ge b/2 .
$$
The [physical tangency limit](closed-components-at-a-tangency.md) together with [exclusion of shrinking closed walls](no-closed-walls-in-a-paraxial-limit.md) forbids such a component for even one of the two waves. This eliminates all exterior components and proves (1). $\square$

**What worked.** The opposite wave allows the choice of the incident sign at the nearest point. This bounds the length of a nearly tangent reflected ray in terms of the distance of its source to tangency. At the shortest lengths the quadratic phase change cancels the two corrections that otherwise compete with the curvature effect. For the remaining bounded scaled boxes the argument uses whole closed walls, without needing to rule out every zero.

**Where it stops.** For this host the remaining question is whether a strictly buried competitor can produce both prescribed far fields. No lower bound on the rival's area, no fixed separation and no bound on the number of components are given in the unrestricted problem. The theorem does not treat arbitrary hosts or arbitrary angles between the two waves. The [checks](check_strict_inclusion.py) test the phase geometry and the borderline cancellation.

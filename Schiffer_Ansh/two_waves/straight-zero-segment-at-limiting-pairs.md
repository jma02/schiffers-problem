# The common arc must include a straight segment

Fix a bounded planar sound-soft obstacle $D$ with $C^2$ boundary and connected exterior and fix $k>0$. Suppose distinct pairs converge, each consisting of two different incident directions for which one admissible competitor different from $D$ matches both complete complex far fields. The competitors may vary. Work with the changed component and strip of the [finite-limit theorem](finitely-many-limiting-directions.md). The four real rows below are the real and imaginary parts for the two limiting directions, with the angular derivative replacing the second field if the directions coalesce. Opposite directions are included.

At a good finite stop $b$ use the notation of the [common harmonic arc theorem](common-harmonic-arc-at-limiting-pairs.md). The arriving state is $(z_b,w_b,P_b)$. Hold $z=z_b$ fixed and solve the history equation in $w$ from the mark $w_b$. Its four real evaluations are denoted by $F_b(w)$. Put
$$
           C_b=\big((P_b)_x+\overline{(P_b)_y}\big)(z_b,\bar z_b).
$$
The variables $x,y$ are the two independent trial coordinates of the history.

**Theorem.** For almost every good finite stop there is a unit complex number $\xi$ such that
$$
          \Re(C_b\xi)=0,\qquad
          F_b(w_b+\bar\xi s)=0\quad\text{for all small real }s.      \tag{1}
$$
In particular the two real columns of $C_b$ have rank at most one, as do those of the free derivative $\mu_b$ by the [derivative theorem](dependent-derivatives-at-limiting-pairs.md). Equation (1) specifies how the two null directions are related, and holds also at multiple zeros. The exceptional set of length zero is in the strip labels.

The proof takes contacts at nearby **different** physical points. Their common arcs need not pass through the original zero. Differentiating the requirement of an arc, rather than just a common point, gives a relation along a whole interval. Its first two independent Taylor coefficients force straightness.

## 1. The nearby frozen problems

We recall the equations. With $p=k^2/4$ and $J(X,Y)=\sum_{n\ge0}(-pXY)^n/(n!)^2$, write
$$
  dP(x,y)=\mu J(x-z,y-w)\,dw,\qquad \mu=A'(w)-P_y(z_0,w).
$$
Here $A$ is the edge at a common anchor $z_0$. Write $P=\Phi(z,w,Q)$ for the solution at constant $z$ with value $Q$ at $w_b$. Along the actual lifts
$$
                 dQ=G(z,w,Q)\,dz,\qquad G=O(|w-w_b|)               \tag{2}
$$
by [the common null vector proof, Section 2](terminal-null-vector.md). We denote this last proof by I and the common harmonic arc proof by II. For $z,Q$ near $z_b,P_b$ define
$$
         F(z,Q,w)=\Re\{\Phi(z,w,Q)(z,\bar z)\}.
$$
These columns are harmonic in the variable $w$, with real analytic parameter dependence on a fixed disk around $w_b$. Thus $F_b=F(z_b,P_b,\cdot)$.

We show that at almost every good stop there are sequences
$$
      z_n\ne z_b,\qquad t_n=|z_n-z_b|\longrightarrow0,\qquad
                       \|Q_n-P_b\|=o(t_n)                          \tag{3}
$$
such that $F(z_n,Q_n,\cdot)$ has a common arc meeting a fixed small closed disk interior to the chart. We may take this disk small enough that the first cosine row of $F_b$ has its simple power coordinate on a strictly larger disk. In particular, the first cosine row is nonconstant. The distinction between $o(t_n)$ and just $o(1)$ in (3) will matter.

Here are the continuation and sign arguments establishing (3). Use $u$ for the first cosine row of $R=\Re P(z,\bar z)$, a nonzero constant multiple of its physical field. By the planar separation proof in I, Section 6, we may discard a set of labels of length zero and suppose there is an arbitrarily small $H>0$ and one choice of sign for which extensions from sufficiently late marks to
$$
                    \pm u>H \quad\text{keeping}\quad \pm u>-H/4    \tag{4}
$$
are impossible in some fixed small physical neighborhood of $z_b$. Indeed labels having both signs accessible in arbitrarily small neighborhoods for every sufficiently small level form a null set there. Fix one such forbidden sign and level. Choose $H$ sufficiently small for the following choices.

Use a small value chart of the complex physical coordinate $Y$ supplied by two extra rows as in I, (5), and II, Section 1. At the limiting parameters $Y$ is a diffeomorphism of $w$ near $w_b$, with $Y(w_b)=0$. For the limiting $u$, which in a power coordinate is the real part of a nonzero power, there is a short ray in the prescribed sign sector from the center to a target with $\pm u>2H$. It stays in the chart, and we can join the center and that target inside the strict region $\pm u>-H/8$. All these choices have room on a larger disk. Use a small closed disk in the $w$ plane containing this path and a neighborhood of it in its interior. The same path with a small open thickening still lies in $\pm u>-H/4$ at all sufficiently close parameters. The additive constant and normalization of $Y$ remain fixed.

**Contacts with a small free-coordinate excursion.** Consider any contact with limiting material reached from a late mark by a short physical path staying in $|w-w_b|\le 10\delta$, with sufficiently small $\delta$ compared with the fixed $H$. Take starts and lengths close enough to the original end and zero respectively. Then $|u|<H/8$ throughout these added paths, by (2) and continuity. Write $z_e,Q_e$ for the terminal parameters, which exist by (2) even if $w$ has not been shown to converge. We claim that $F(z_e,Q_e,\cdot)$ has a common arc meeting the chosen closed disk.

Suppose otherwise. The common zeros there are finite, since a scalar harmonic row has only finitely many analytic zero branches locally and an accumulation of joint zeros forces an arc. By I, Section 3 there is at least a subsequence of marks approaching the contact with $R\to0$. Pass to a limit $w_e$ on it. In the $Y$ plane the limiting point is a joint zero in the small starting neighborhood.

We explain carefully the use of II at this contact. If all paths of length tending to zero from these marks had $Y$ displacement tending uniformly to zero, the remaining original access to $e$ also would have that property. The full state would converge by (2) and the regular coordinates $(z,Y,Q)$. One could then choose one mark and a fixed short length allowance, including its remaining access, with all continuations kept in an arbitrarily small chart about this isolated zero. Indeed otherwise first exits give one of the prohibited sequences of short paths. This is impossible by the second application in II, Section 1 and Sections 2–4 there. Those arguments after confinement use just the finite zero property on a small disk, the two extra rows, the nonvanishing of some physical angle, and the contact and continuation facts of I. They apply at $e$: the extra determinant and the nonvanishing persist from $b$, and the first cosine fiber stays nonconstant. The initial contact path may be used instead of the original strip tail; (2) gives all the limiting history estimates needed there.

Consequently there are paths of length tending to zero from the subsequence with $Y$ changing by some fixed amount. Stop at the first exit from a still smaller disk in the starting neighborhood. This gives a nonzero displacement within the strict constraint in (4), and by intermediate radii we can choose a limit avoiding the finite joint zeros. Apply the rectangle argument for the set of attainable limits in II, Section 1, now at the parameters $z_e,Q_e$. On any connected open value region avoiding the joint zeros and the seed limit and satisfying the strict path constraint, attainable limits fill the region if they meet it. We use here the small open thickening of the path to the target, including the starting neighborhood, at the parameters $z_e,Q_e$ in the $Y$ coordinate. Removing finitely many points leaves it connected. Thus the target with strict margin is attainable on arbitrarily short added paths, giving (4) from the original late marks. This contradicts the choice of sign. It proves the contact claim.

**Obtaining contacts.** Fix the large annulus and length constants $J_0,A_0$ of I, Sections 3–5 for the first cosine row. We need contacts reached by paths in (9) there, with the weak bounds allowed at the end:
$$
 \frac{s}{J_0}\le |z-z_b|\le J_0s,\qquad
 l_z\le A_0J_0 s,\qquad |w-w_b|\le10\delta .                       \tag{5}
$$
Here $l_z$ is added physical length and the starts are the last marks at radius $\rho$ with $s/2\le\rho\le2s$ on the original tail. As in I, limits of such starting marks are allowed, with the same estimate (7) there.

For each sufficiently small fixed $\delta$ there are such contacts at arbitrarily small $s$. If there were none at all sufficiently small scales, the rectangle proof of I, Sections 4–5 applies for that fixed $\delta$. The only use of the preceding quadratic exclusion in that proof is absence of contacts in (5). In particular, for a unit $\omega$ in the direction of maximal growth of the desired sign in the leading harmonic term, we can reach the right side of
$$
              -a_0<\Re(Y/(\delta\omega))<1,\qquad
                          |\Im(Y/(\delta\omega))|<a_0
$$
on added paths of length tending to zero. Otherwise the energy estimate forces a bounded continuation on a punctured disk and the forbidden angular extension. We may take $a_0$ sufficiently small as in I, before fixing $J_0,A_0$. The paths keep $|u|<H/8$ by small $\delta$. A limiting right-side value is off the zero set in the interior of the chosen sign sector, by the leading power and the $Y$ normalization. It connects to the target of (4) within that same sector, choosing the target in the sector of $\omega$. For example first follow an arc of fixed radius in the power coordinate and then its central ray. Throughout that path the first row has strict sign, even if the joint zero set elsewhere contains arcs. Apply the attainable-limits argument of II from the original marks at $b$ with the constraint in (4). The limiting right-side point thus gives (4) at the fixed level $H$, a contradiction. This passage from the small rectangle to $H$ is needed because $\delta$ will tend to zero.

Take $\delta\downarrow0$, selecting a scale $s\downarrow0$ and a contact as above at each step. By the proof of (7)–(8) of I, at the contact
$$
                    \|Q_e-P_b\|\le o(\rho)+C\delta(\rho+l_z).
$$
The norm is on a fixed trial bidisk. Since $s/J_0\le |z_e-z_b|\le J_0s$, we obtain (3). The contact claim gives the required arc for each member.

## 2. The variation when the first coordinate moves

There is a useful exact formula for the parameter derivative. The anchoring identity is $Q(z_0,w_b)=A(w_b)$. Indeed $\Phi(z,w,Q)(z_0,w)-A(w)$ is constant under the frozen motion in (1) of II, and it is zero along the actual anchored paths. For any such $Q$ define $V(x,y)$ by the characteristic data
$$
       V_{xy}=-pV,\qquad V(x,w_b)=0,\qquad
       V(z_0,y)=A(y)-Q(z_0,y).
$$
In this section $V$ depends on $Q$, not on the parameter $z$. Then
$$
               F(z,Q,w)=\Re\{Q(z,\bar z)+V(z,w)\}.                 \tag{6}
$$
Indeed $Q(x,y)$ satisfies the same characteristic equation, by (2) and the history representation. More explicitly, the original histories are superpositions of the kernels $J$, and both forward and reverse frozen transports add more such terms. At $y=w$ the frozen history $\Phi(z,w,Q)(x,w)$ equals $Q(x,w)+V(x,w)$. To verify this, the difference vanishes initially, and its derivative in $w$ is $-p$ times its integral from $z_0$ to $x$, by the edge identity and $J(x-z,0)=1$. Finally $\Phi(z,w,Q)(z,\bar z)-Q(z,\bar z)=\Phi(z,w,Q)(z,w)-Q(z,w)$ since the added kernel has first argument zero. This proves (6).

In the rest of the proof take $Q=P_b$ in $V$. Pass to a subsequence with $(z_n-z_b)/t_n\to\xi$, $|\xi|=1$. On a neighborhood of the chosen disk, (3) and (6) give
$$
 F(z_n,Q_n,w)=F_b(w)+t_n D(w)+o(t_n),\qquad
 D(w)=\Re\left\{\left(C_b-p\int_{w_b}^w V(z_b,y)\,dy\right)\xi\right\}.
                                                                    \tag{7}
$$
Here $V_x(z_b,w_b)=0$ and $V_{xy}=-pV$ give the integral. The expansion holds with all fixed finite orders of derivatives on smaller disks, by analytic dependence or the characteristic integral equation.

The arcs obtained in Section 1 give a limiting common branch on which $D(w)$ is parallel over the reals to the normal derivative column of $F_b$. We justify this even if the arcs vary between different branches at critical points. In a holomorphic coordinate centered at $w_b$ the first cosine row of $F_b$ is $\Re\zeta^m$. Arrange the original closed disk and its neighborhood inside this coordinate patch, with a larger coordinate circle around the disk. This is possible by first taking $H$ sufficiently small. For the corresponding row at the $n$-th parameters, all critical points within this circle lie close to the origin, by derivative convergence. Each joint arc meeting the disk continues along a scalar zero branch to the larger circle. At a critical zero follow the same analytic branch in the local power coordinate, preserving all zero identities. There are only finitely many critical points on the compact region and no cycle of zero curves by the maximum principle. In particular one can reach the larger circle; locally these zero sets are finite graphs of analytic arcs, and there is no compact component without an endpoint or a cycle. In a fixed thin annulus at that circle, the arcs are smooth graphs over the original radial zero segments by the implicit function theorem. Pass to one such segment, common for a subsequence. Along it the perturbed arcs differ from the original one by $O(t_n)$ by (7). Letting $n\to\infty$ gives all four zero identities on the segment, and dividing by $t_n$ after Taylor expansion gives the parallelism, since the first cosine row has nonzero normal derivative there. Both the zero identities and the vanishing two-by-two minors for this parallelism extend analytically along the original branch all the way to the center.

## 3. Two Taylor orders force a line

Use a regular real analytic parametrization $w=w(s)$ of the limiting branch through $w(0)=w_b$. Write
$$
       V(z_b,w(s))=iL(s),\qquad
       g(s)=p\Im(\xi w'(s)),\qquad \alpha=\Re(C_b\xi).
$$
Indeed $R_b=0$, $V(z_b,w_b)=0$, and the real part vanishes on the branch. Here $L$ is a real column and $L(0)=0$. The normal derivative column of $F_b$ on this curve is a real multiple of $L'(s)$ by the Cauchy–Riemann equations. Thus the parallelism from (7) says
$$
       \left(\alpha+\int_0^s L(u)g(u)\,du\right)\wedge L'(s)=0,    \tag{8}
$$
where the wedge denotes the list of two-by-two minors.

The values of $L$ span at least two real dimensions. In fact, if $L$ took values on a real line, a nonzero real row $\ell$ would annihilate $V(z_b,w)$ on the arc and hence on the disk. Then $\ell V(x,y)=0$ by its zero data on $x=z_b$ and $y=w_b$. Thus $\ell A(y)=\ell P_b(z_0,y)$ on the disk. The constant scalar history $\ell P_b$ solves the arriving equation backwards, by analytic continuation of the edge identity along the path and uniqueness. At the rim it must be zero. Hence the real field of that row vanishes on an open physical set, contrary to independence of the four limiting rows, including for opposite or coalescing incidence as in [Section 2 of the derivative theorem](dependent-derivatives-at-limiting-pairs.md).

After an invertible real row change take two entries
$$
                L_1(s)=s^a+O(s^{a+1}),\qquad
                L_2(s)=s^b+O(s^{b+1}),\qquad 1\le a<b ,
$$
with $a$ the first order of the column and the leading vector normalized to the first coordinate. In this display $a,b$ are integer orders, unrelated to the subscript of the original stop. Divide (8) by $s^{a-1}$ and take the limit. The only possible nonzero entry of $\alpha$ is the first. In the minor of rows one and two, its contribution at order $b-1$ is $b\alpha_1$, whereas both integral products are $O(s^{a+b})$. Thus $\alpha=0$.

If $g$ has a first nonzero term $\gamma s^d$, $d\ge0$, the coefficient at order $a+b+d$ in this same minor is
$$
       \gamma\left(\frac{b}{a+d+1}-\frac{a}{b+d+1}\right)\ne0,
$$
since $b>a$. This is impossible. Consequently $g=0$ identically, so $\xi w'(s)$ is real and the regular branch is a segment in direction $\bar\xi$. With $\alpha=0$ this proves (1).

**What worked.** Nearby contacts give common arcs over a fixed disk and a first-order comparison with the history error smaller than the physical displacement. The characteristic equation integrates the variation explicitly. The first two independent orders on the limiting branch then determine its direction.

**Where this stops.** This leaves straight common zero segments. They concern functions of the independent free coordinate at a limiting pair. They are not physical wall segments. In particular this result alone does not decide the case of two prescribed incident waves.

[Finite checks](check_straight_zero_segment.py) test the characteristic derivative, the two orders in (8) and the first-order displacement of a regular arc.

# Radiation of real nodal sets in a strictly nested one-wave shell

Fix one incident $e^{ikd\cdot x}$, $k>0$, in dimension $n\ge2$. Let $K\Subset W^\circ$ be matching $C^2$ sound-soft obstacles with connected exteriors and connected shell $C=W^\circ\setminus K$. Write $q_W,q_K$ for their complex physical conormals in the normals pointing out of the respective solids. In the shell the native $U=U_K$ vanishes on both walls. For a real angle $a$ use $u_a=\Re(e^{-ia}U)$ and $q_{D,a}=\Re(e^{-ia}q_D)$. Every quadrature is nontrivial, and two independent quadratures remain independent even in their conormals on any nonempty wall patch. This follows by boundary Cauchy uniqueness and the nondecaying incident standing waves at infinity. Use $T\sigma(\omega)=\int e^{-ik\omega\cdot x}\,d\sigma(x)$, dropping the common nonzero outgoing far-field factor.

## The internal nodal source has an exact measured-wall formula

There is a positive finite measure $\eta_a$ in the open shell, given on the regular nodal hypersurface by $|\nabla u_a|dS$. Extend it by zero off $C$. For $r_+=\max(r,0)$ and $r_-=\max(-r,0)$ the distributions of the two sign truncations satisfy

$$
 (\Delta+k^2)\widetilde{(u_a)_\pm}
 =\eta_a+(q_{W,a})_\mp\,dS_W+(q_{K,a})_\pm\,dS_K . \tag{1}
$$

Indeed both distributions are positive finite measures by the convex truncation argument of the [wall-mass lemma](../finite-list/finite_list.tex#L1772). Their restrictions to $C$ agree because $(\Delta+k^2)u_a=0$ there. Integration across regular zeros gives the stated density. Interior critical zeros carry no mass: on compact subsets their analytic critical set has Hausdorff dimension at most $n-2$, and the divergence of the bounded gradient of $(u_a)_\pm$ charges none of such a set. This also follows by testing with cutoffs whose gradient $L^1$ norm tends to zero on shrinking covers. At the two walls the shell-outward conormals of $u_a$ are $q_{W,a}$ and $-q_{K,a}$. Green's formula gives minus the outward normal derivative of each sign truncation. To justify the trace limit, take inner parallel boundaries tending to the walls. Where the normal derivative of $u_a$ is nonzero its sign fixes the local truncation. At the remaining points the full gradient tends to zero. Bounded native gradients in the collars give dominated convergence. Alternatively one may use the common restriction to $C$ as the definition of $\eta_a$; none of the following tests requires a parametrization of its nodal set.

Each left side in (1) has zero Fourier restriction to the frequency sphere. Thus with $\Phi_D(a)=T((q_{D,a})_+dS_D)$ one obtains

$$
                T\eta_a=-\Phi_W(a+\pi)-\Phi_K(a).                \tag{2}
$$

These far fields concern positive sources on the internal real nodal sets of the one native wave. They are available from the two calculated conormals for a proposed pair. The measured outgoing pattern by itself gives $T(q_{D,a}\,dS_D)$ for every $a$, but need not give the rectified quantities $\Phi_D(a)$ without a wall realization.

If $q_{W,a}$ takes both signs, $T\eta_a\ne0$. Otherwise the outgoing single layer of the two wall sources from (1) vanishes outside $W$. Its outer density vanishes on one open patch, giving zero Cauchy data from inside $W$ there. It must vanish throughout the connected shell, contradicting the nonzero outer density on another patch. If $q_{W,a}$ has one sign and $q_{K,a}$ takes both signs, choose the truncation with zero outer density. A nonzero density on the inner wall vanishing on an open patch cannot be nonradiating, by the same Cauchy argument in the connected interior of $K$. Here and in the next sentence the inner solid is taken connected. When both shell-outward conormals have constant sign, the classification is exact. If these signs agree then one truncation has no wall source and $T\eta_a=0$. If they are opposite, that truncation has just the full signed inner conormal, up to sign, so $T\eta_a=0$ exactly when $T(q_{K,a}dS_K)=0$. At most one real phase line of a physical obstacle can have this last property. Indeed its real conormal being nonradiating is equivalent to extending that native quadrature through the obstacle, by the layer jump and boundary Cauchy uniqueness. If two independent quadratures extended, the entire outgoing scattered field would vanish, contradicting the wall trace of the incident plane.

## Infinite rank at a single nesting

Choose a nonzero outer conormal patch whose continuous argument ranges over an interval $I$ of length less than $\pi$, using a smaller open interval in its image. Such an interval exists by local independence of the two conormals. For **every** finite set of distinct angles $a_j$ with one sign-change direction $a_j+\pi/2$ in $I$, the patterns $T\eta_{a_j}$ are linearly independent over $\mathbb C$, taking the $a_j$ in the same interval $I-\pi/2$.

It suffices to check real coefficients, since complex conjugation and $\omega\mapsto-\omega$ separate real and imaginary parts for real source measures. A relation gives, by (2), a nonradiating wall source with outer density $b(q_W)=\sum_j c_j(q_{W,a_j})_-$. The outgoing potential for $-\Delta-k^2$ vanishes outside $W$. Its interior trace on the outer wall is zero and its conormal is $b(q_W)$. On a subpatch in one open angular sector the density is a single linear combination of the real and imaginary native conormals. The potential is consequently that native real quadrature throughout the connected shell, by Cauchy uniqueness. Thus $b(q_W)$ must be the same linear combination even on the other sectors of the outer patch. After division by $|q_W|$, the function $b(e^{it})$ on $I$ must be a first harmonic. Its one-sided derivative jump at $a_j+\pi/2$ has magnitude $|c_j|$, since none of the other selected kinks is there. All coefficients are zero.

## A strictly larger lower bound for shell mass from the known outer wall

Fix a compact guard $B\Subset W^\circ$ that contains $K$ with $W^\circ\setminus B$ connected. Choose any phase $a$ for which the measured $q_{W,a}$ takes both signs. Set $\beta_\pm=(q_{W,a})_\mp dS_W$. Define $m_B$ as the infimum of $\|\lambda\|_{\rm TV}$ over real measures on $B$ with $T\lambda=T(q_{W,a}dS_W)$. Define $c_B$ as the infimum of

$$
       \gamma_+(B)+\gamma_-(B)+2\zeta(W)
$$

over positive measures $\gamma_\pm$ on $B$ and $\zeta$ on $W$ subject to $T(\beta_++\gamma_++\zeta)=T(\beta_-+\gamma_-+\zeta)=0$. Infeasible problems have value $+\infty$. Both use the known outer conormal, the guard and the fixed frequency. Every passing inner satisfies

$$
        k^2\int_C |u_a|\,dx\ \ge\ \int_{\partial W}|q_{W,a}|\,dS+c_B,
                 \qquad c_B>m_B\quad(m_B<\infty).                 \tag{3}
$$

For the first inequality take the two inner conormal parts and $\zeta=\eta_a$ in (1), then integrate both identities against one on the shell. For the strict inequality suppose $c_B<\infty$. Compact supports and a finite mass bound give a weak-* minimizing triple. Subtraction of the constraints shows that $\gamma_+-\gamma_-$ is feasible for $m_B$. Also $\zeta$ cannot vanish. In that case the potential of $\beta_++\gamma_+$ would vanish outside $W$, and across the unused outer patch into $W^\circ\setminus B$. It would have zero jump at the remaining nonzero outer density. Hence $c_B\ge m_B+2\zeta(W)>m_B$. This is a strict improvement over charging only the minimum possible real inner source mass from its signed radiative moments. It does not bound the unknown shell mass from above.

More locally, for each finite $M$, the $C(S^{n-1})$ distance of $-T\beta_+$ from the set of transforms of all real $B$-supported measures of total variation at most $M$ is strictly positive. The transforms form a compact set by uniform boundedness, equicontinuity and weak-* compactness, and membership would contradict the same missing-patch argument. This gives a positive lower bound for $\|T\eta_a\|_\infty$ whenever the positive inner conormal part has mass at most $M$. The analogous statement holds for the other sign.

## The full angular family determines the wall underlying a rectified source

For any smooth physical obstacle $D$ with its one native traveling-wave total, the family $\Phi_D(a)$ for all $a$ determines $\partial D$ uniquely, including disconnected solids. To prove this, apply the periodic distributional operator $1+\partial_a^2$ to the family. For each complex $z\ne0$ it sends $(\Re(e^{-ia}z))_+$ to the measure $|z|(\delta_{\arg z+\pi/2}+\delta_{\arg z-\pi/2})$ in $a$. It follows that the transformed data are the spatial far transforms of a joint positive measure on angle and space. Its spatial marginal is $2|q_D|dS_D$.

Compare two candidates with equal families and dominate their angular marginals by their sum. Disintegrating the joint measures with respect to this common marginal gives for almost every $a$ finite conditional measures whose difference has zero spatial far transform. One can first test a countable dense set of receiver directions, then use continuity in the receiver. For either candidate the conditional support is contained in $\{x\in\partial D:q_{D,a}(x)=0\}$. This closed subset has empty relative interior, since $q_{D,a}$ cannot vanish on an open wall patch.

Removing a relatively closed, nowhere dense subset of a smooth hypersurface preserves connectedness of a connected open ambient set. Locally a graph box has connected fluid halves joined through a missing point of the graph; smaller such boxes are available at every point in the removed set. Cover a path in the ambient set by such boxes and open sets already disjoint from the removed set. Overlaps are open and contain points outside the set, so the path can be rerouted. Apply this successively to the two walls, including their finitely many components. The conditional signed source thus has connected complement and is supported on a set of zero spatial volume. Its outgoing potential is locally integrable, vanishes throughout the complement by Rellich and continuation, and consequently is zero as a distribution. Its source vanishes. The two joint measures therefore agree. Their spatial marginals agree, and each marginal has support the whole wall by local boundary Cauchy uniqueness. This identifies the obstacle from its wall and its connected exterior.

The same disintegration for any finite linear relation $\sum_i c_i\Phi_{D_i}=0$ gives $\sum_i c_i|q_{D_i}|dS_i=0$ as spatial measures. In particular the families $\Phi_{D_i}$ of distinct connected matching candidates are linearly independent. If a nontrivial relation existed, take the subpool with nonzero coefficients. By the [exposed comparison patch](../finite-list/finite_list.tex#L448), some member owns an open patch of the joint frontier not owned by any other member. Connectedness makes the whole owning solid unique among the members retaining that patch, and the other walls miss a smaller patch. The spatial relation there would force its conormal to vanish everywhere on the patch. This contradicts boundary Cauchy uniqueness.

For a fixed outer $W$, (2) shows that the entire internal nodal radiation family determines the inner wall by this argument. These are necessary properties of an unchanged one-wave collision. The extra rectified or internal nodal responses are mathematical functions of a proposed realized field; the original exterior measurement does not directly supply them for an unknown inner wall. The infinite-rank condition consequently supplies no contradiction by itself.

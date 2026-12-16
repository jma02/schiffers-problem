# Common material arbitrarily close to the outer wall

We remove the fixed clearance from the [local capacity theorem](vanishing-local-capacity-near-the-crossing.md) and its [two-row version](two-bounded-rows-near-the-crossing.md). The local step concerns two real fields near a common zero arc, without a circular hypothesis.

In the plane at $k=1$ compare $K_n\cup C_n$ and $W_n\cup C_n$ in a fixed ball, with $C^2$ boundaries and connected exteriors. The central radial graphs converge in $C^2$ to the circles of radii $a,b$ of the [crossing of orders 1 and 20](two-prescribed-annulus.md). Assume $C_n$ is disjoint from $W_n$ as closed material, with **no uniform lower bound on the distance**, and
$$
        \int_0^1\omega(s)\frac{ds}{s}<\infty,\qquad
        \omega(s)=\limsup_n\sup_x
             \operatorname{cap}_{H^1(\mathbb R^2)}(C_n\cap\overline B_s(x)).
                                                                    \tag{1}
$$
Take any two distinct prescribed incident directions $d_{1,n},d_{2,n}$, allowed to vary with $n$.

**Theorem.** Suppose the two full complex far fields agree between the obstacles for every $n$. Then
$$
          |d_{1,n}+d_{2,n}|\to0,\qquad
          \sup_{|x|=b^2/a}\operatorname{dist}(x,C_n)\to0.          \tag{2}
$$
In each Hausdorff limit of the common material all but finitely many first ray hits are at radius $b^2/a$, and none is farther out. A uniform analytic arc of the inner wall in the sense of the [inner arc theorem](continuation-across-one-inner-arc.md) is impossible. The two conclusions there concerning continuation of a single normalized field hold as well.

In particular any fixed nonparallel pair distinguishes the configurations eventually. For exact opposites this follows if the common material stays out of one fixed open disk meeting the circle of radius $b^2/a$, or if the inner wall has the uniform analytic arc. All these conclusions allow the common material to approach the outer wall at an arbitrary rate. For example the sufficient condition on small disks in (3) of the local capacity theorem can be used without imposing a clearance from the wall independent of $n$.

## 1. A local exclusion at a regular point

Consider a fixed small disk with moving common zero graphs $\Gamma_n$ converging in $C^2$ through a limiting arc $\Gamma$. On one side, called the inner side, there is no material. On the outer side lie finitely many smooth solid components for each $n$, allowed to vary without uniform shape bounds. Components may also extend beyond the disk. Two real fields $u_n,v_n$ solve the fixed Helmholtz equation off the material, including through $\Gamma_n$. They vanish on $\Gamma_n$ and on the material and are extended by zero. Assume the following locally about $p\in\Gamma$.

* The fields converge strongly in local $L^2$ to $u,v$. On the inner side these limits extend as independent real analytic Helmholtz solutions through $p$, and at least one has nonzero gradient at $p$.
* On a full neighborhood of $p$ the limits are continuous, and both have first-order expansions at $p$ with the inner gradients. The limits on the outer side need not equal the analytic extensions.

**Lemma.** The material stays a fixed positive distance from $p$ for all sufficiently large $n$.

This extends the [regular zero arc proof](no-contact-along-a-regular-zero-arc.md). There the two limiting solutions had to satisfy the free equation through the arc, and the approaching point had to minimize distance to the wall in a fixed patch. We justify both changes.

### Choosing the scale

Suppose material tends to $p$. Use tubular coordinates $(d,y)$ of signed distance and arclength along $\Gamma_n$ from a point tending to $p$. The outer side has $d>0$. The coordinate patches and their Lipschitz constants can be fixed by $C^2$ convergence after shrinking. Minimize $d+y^2$ on the closed material in a small closed coordinate rectangle with $d\ge0$. The minimum tends to zero and is attained away from the other three edges. Let $(b_n,y_n)$ be a minimizer, $o_n$ its foot on $\Gamma_n$. Then $b_n>0$ and $b_n,|y_n|\to0$. For any fixed $M$, all material within distance $M b_n$ of $o_n$ satisfies
$$
               d\ge b_n+y_n^2-y^2
                   \ge b_n-O_M(b_n |y_n|+b_n^2).                 \tag{3}
$$
Take an actual nearest material point to $o_n$, of distance $h_n\le b_n$. Thus $h_n/b_n\to1$ and its unit direction tends to the outer normal at $p$. Indeed $d$ at that point is at most $h_n$, and the linear expansion of signed distance about $o_n$ has a uniform quadratic error. Use coordinates based at $o_n$ with positive horizontal axis toward this actual nearest point. The normal tends to $(1,0)$. At scale $h_n$ the open unit disk is clear and the nearest point is exactly $(1,0)$. By (3) each compact subset of $X<1$ in the scaled neighborhood is eventually clear as well. These are the two clearance properties used in the last-segment argument below.

The mean and energy bounds for zero extensions, and the inner homogeneous boundary estimates as in [Section 3 of the shrinking-gap calculation](when-components-approach-a-zero-wall.md), give local uniform bounds and $C^1$ convergence from the inner side up to the moving graphs. Use bounded, convergent, uniformly invertible real row operations to arrange, in the moving coordinates,
$$
                  \partial_x u_n(0)=1,\qquad \nabla v_n(0)=0.
$$
The two gradients are parallel since the trace is zero. Denote the new limiting fields again by $u,v$, in the limiting coordinates with $p=0$. We have $u(x,y)=x+o(|(x,y)|)$ on both sides. The inner analytic extension of $v$ has a first nonzero homogeneous term $P_m$ of finite degree $m\ge2$. It is harmonic by the equation. We first need control at arbitrarily small scales on the outer side.

### Rescaling with only a first-order expansion

For **every** $\rho_n\downarrow0$ we claim that
$$
         U_n(X,Y)=u_n(\rho_n X,\rho_n Y)/\rho_n\longrightarrow X
                            \quad\text{in local }L^2.              \tag{4}
$$
Coordinates here are the moving ones. The inner limit follows from the boundary estimates. To get the sharp outer bound, fix small $l>0$. On some circle of radius between $l$ and $2l$ centered at the moving origin the error $u_n-u$ tends uniformly to zero as $n\to\infty$. Indeed strong local $L^2$ convergence and the energy bound persist in the moving coordinates. Average on circles to select radii with $L^2$ trace error tending to zero and bounded tangential energy, and use the one-dimensional Sobolev inequality. The limit belongs locally to $H^1$ by the energy bound, so the averaging also applies to the difference. Write $d$ for the moving signed distance. By the first-order expansion and $d=x+O(l^2)+o_n(l)$ on the circle, on its outer side
$$
               u_n\le d+\epsilon(l)l,\qquad -u_n\le\epsilon(l)l
$$
for all sufficiently large $n$ depending on $l$, with $\epsilon(l)\to0$, $\epsilon(l)\ge\sqrt l$. On that half-disk use the two barriers
$$
   (j+A\epsilon(l))d-B\epsilon(l)d^2/l+L\epsilon(l)y^2/l,
                                           \qquad j=1,0.         \tag{5}
$$
Choose $L=8,B=32,A=160$. They dominate the respective signs on the circular boundary since either $|y|\ge l/2$ or $d\ge l/2$ there, and are nonnegative on the wall and material. They are supersolutions for small $l$: $|\nabla d|=1$, $\Delta d$ is uniformly bounded, and the leading Laplacian term $-2(B-L)\epsilon(l)/l$ dominates the bounded errors. Apply the maximum principle in the small disk. Divide by $\rho_n$ at the scaled points, first taking $n$ large for each $l$ and then $l\downarrow0$. We get uniform bounds on compact scaled sets and $0\le U\le X$ on $X>0$ for every subsequential limit $U$. Compactness follows by the cutoff energy estimate at the scaled frequency.

Replace the first scaled field by its absolute value just on the outer side. It remains unchanged on a thin collar of the graph on that side for each $n$, by positivity of the normal derivative from the inner estimates. The resulting zero extension satisfies $(\Delta+\rho_n^2)U_n^{\rm mod}\ge0$ distributionally, using convex approximation on the outer side. Its limit is still $U$, since $U\ge0$ outside. Thus $X-U$ is nonnegative superharmonic and vanishes on the inner half, proving (4).

It follows that **any** real multiples $V_n$ of $v_n(\rho_n X,\rho_n Y)$ bounded in $L^2$ on a fixed disk about zero converge along subsequences on smaller disks to harmonic functions across the limiting line. Here are the needed details from the regular zero arc argument. The mean and energy bounds give compactness and interior sup bounds. From the inner boundary estimates the normal derivatives on the graph are bounded on smaller patches. On the outer side we have $|V|\le C X$ for a limit $V$ on smaller disks. Indeed at each graph point compare both signs of $V_n$ in a small disk about it with a multiple of the barrier $A d-Bd^2/l+L y^2/l$ in centered normal coordinates at the scaled frequency, with fixed small radius $l$ and a multiple large enough for the uniform sup bound. On the local normal this bounds the values by a constant times the distance. Thus for small fixed $\tau>0$ the outer absolute values of $U_n\pm\tau V_n$ keep the same limits $X\pm\tau V$. The normal derivatives are positive on the patch. The two subsolution inequalities give $\Delta(X\pm\tau V)\ge0$, hence $\Delta V=0$. This argument is local on smaller disks, taking the constant and $\tau$ for each such disk.

We also need to know the order of the **limiting** $v$ from both sides. In the limiting coordinates let
$$
            L_f(s)=\left(\frac{1}{\pi s^2}\int_{B_s}|f|^2\right)^{1/2}.
$$
For each fixed $s_0$ small, on dyadic radii $s=s_0 2^{-j}$ we have $L_v(s)=O(s^m)$. Otherwise choose successive records of $L_v(s)/s^m$ tending to infinity. On $B_2$ the functions $v(sX,sY)/L_v(s)$ are bounded in $L^2$ by the preceding radius, vanish in the limit on the inner half by the known Taylor term, and have unit mean square on $B_1$. They must have a harmonic subsequential limit on smaller disks. To justify this last assertion, for each selected $s$ take $n$ large enough that $v_n$ in its moving coordinates after exactly this scaling and division differs in $L^2(B_2)$ by less than $1/j$ from the scaled $v$. Strong convergence for each fixed $s$ allows this diagonal choice, and we have just proved harmonic compactness for those multiples. Vanishing on the inner half contradicts the unit normalization. This proves the bound. Applying the same diagonal argument now with denominator $s^m$ shows convergence to $P_m$ on $B_1$, by harmonic uniqueness. In particular $L_v(s)/s^m$ tends to a positive number on the dyadic sequence.

Take $D=m+1/2$. We now have all inputs for the three-disk argument of [Section 2 of the regular zero arc proof](no-contact-along-a-regular-zero-arc.md). For clarity, choose a sufficiently late fixed starting radius in this dyadic sequence so that $L_v(s)<2^D L_v(s/2)$ there and at all subsequent radii. If $L_{v_n}(s)\le 2^D L_{v_n}(s/2)$ fails anywhere, take the first failing radius on a subsequence. It tends to zero and the preceding inequality at $2s$ gives a bound on the rescaled $B_2$ after division by $L_{v_n}(s)$. The harmonic limit has $L(1)=1$, $L(1/2)\le2^{-D}$ and $L(2)\le2^D$, using exhaustion for the outer norm. Orthogonality of the homogeneous harmonic terms gives $L(t)^2=\sum c_j t^{2j}$ with $c_j\ge0$, hence equality in $L(1)^2\le L(1/2)L(2)$. A single homogeneous degree is required, impossible for the noninteger $D$.

Consequently on the scale $\rho_n=h_n$, normalizing $v_n$ by $L_{v_n}(s_n)$ at a dyadic $h_n\le s_n<2h_n$ gives a nonzero entire harmonic limit $P$ on a subsequence. Indeed the successive inequalities give bounds on every fixed scaled disk and the integral on $B_2$ is at least $\pi$. We have smooth convergence on compact subsets of $X<1$ by (3) and interior estimates. In particular
$$
                      P(0,Y)=0,\qquad \nabla P(0,0)=0.            \tag{6}
$$
The first assertion uses the moving zero graphs and the second uses the choice of row.

### Contradiction on the final segment

Sections 3–4 of the [regular zero arc proof](no-contact-along-a-regular-zero-arc.md) now apply in these coordinates. To make the use of the nearest point precise, denote the two scaled fields by $U_n,V_n$ and write $p_0=(1,0)$. The proof there needs an actual zero at $p_0$, all material outside the open unit disk and smooth convergence on compact subsets of $X<1$. The first two hold by the choice of axis and the last by (3). The tangent at the moving origin need not be exactly vertical before taking the limit. It suffices that the physical zero arc passes through the origin with a nonzero gradient for $U_n$ there.

In detail, for small fixed disks about $p_0$ select bounding circles by the same trace averaging as above. The limit of the first field is $X$, positive on these circles. Comparison gives $0\le U_n\le1+o(1)$ near $p_0$ along the segment and $V_n-P(p_0)U_n\to0$ when the segment parameter tends to 1, taking the disk radii to zero after convergence. The boundary source measure of the first field is nonnegative on one such disk and controls the total variation of that of the second. Both masses tend to zero on smaller disks by harmonicity of the limits. The logarithmic potential at $p_0$ of the first measure stays bounded by the zero there. Thus equation (5) of that proof gives bounded integrals of the absolute gradients on the segment and vanishing integrated transverse derivative errors. The only distance comparison used for the kernel is $|s-q|\ge 1-s$ for $0\le s\le1$ and sources $|q|\ge1$ in complex coordinates, which holds here.

For the independent coordinates $z=X+iY,w=X-iY$, the characteristic integration in (8) there gives
$$
       \Phi_n^F(s,w)=\Phi^F(s,w)+\tfrac12(F_n(s)-F(s))+o(1)
$$
for each row, uniformly for $0\le s<1$ and $w$ near $[-1,0]$. Here $F=X$ or $P$ and $F_n(s)$ means the physical value at $(s,0)$. For the first row the right side is $(w+U_n(s))/2+o(1)$. Its simple nearby root persists on the segment by Rouché's theorem and is common to the other row by the physical zero arc and holomorphic uniqueness. At the last points with $U_n(s)=t$, $0<t<1$, we have $s\to1$ by the zero at $p_0$ and interior convergence. Thus
$$
                     \Phi^P(1,-t)+\tfrac12 P(p_0)(t-1)=0 .
$$
Since $\Phi^P(z,w)=A(z)+B(w)$ for an entire harmonic function, $B$ is affine and $A(z)+B(-z)=0$ by (6). This makes $P$ affine, contradicting (6) and nontriviality. The lemma follows.

## 2. Passage through a limiting wall under (1)

We next verify the first-order expansion required by the lemma. The equilibrium function, limiting equation and compactness in Sections 1–3 of the [local capacity proof](vanishing-local-capacity-near-the-crossing.md) continue to hold here. Indeed the equilibrium function is taken for $C_n$ alone. All compactly supported tests in $E=\{|x|>a\}$ stay off $K_n$ for large $n$, and the smaller-obstacle fields solve the equation through $\partial W_n$ wherever tested away from $C_n$. No clearance from $\partial W_n$ is used in the test, in the small logarithmic integral estimate, or in the continuation and normalization arguments of those sections. Thus each locally bounded sequence of real rows has continuous subsequential limits solving
$$
                    \Delta u=u\gamma-u\,dx
$$
as distributions in $E$, with $\gamma$ a nonnegative locally finite measure satisfying on compact subsets
$$
       \sup_x\int_{B_s(x)}\log(1/|x-y|)\,d\gamma(y)\to0.           \tag{7}
$$
Here local boundedness means uniform local $L^2$ bounds for the zero extensions. The normalized rows used below have such bounds by Section 3 of that proof.

The limiting gap fields are linear combinations of the four circular modes. Consider a point $p$ on the limiting outer circle. In a neighborhood of $p$ the limiting field vanishes on the circle and obeys $|u(y)|\le C|y-p|$. Indeed the gap side is smooth in the limit, and on the outer side one can compare the moving fields with fixed multiples of the distance barrier in Section 1, centered at each nearest wall point, using the local sup bounds and a fixed small disk radius. This bounds the absolute values by a constant times wall distance on the outer side. Pass to the limit by local $L^2$ convergence and continuity.

We show differentiability at $p$. On a smaller disk the difference of $u$ and the potential
$$
            \frac1{2\pi}\int\log|x-y|\,u(y)\,d(\gamma-dy)(y)
$$
is harmonic, with the integral restricted to the original disk. The potential has a continuous representative by (7). Differentiate the kernel formally at $p$: the integrand in absolute value for the derivative is bounded by $C$ against $\gamma+dy$. For $h=|x-p|$ split the difference quotient error at $|y-p|=2h$. Inside this radius, $|u(y)|\le2Ch$ and the two absolute logarithmic integrals tend to zero by (7) and the corresponding volume bound. The inner derivative contribution tends to zero since there is no atom at $p$. Farther out, the Taylor error after division by $h$ is at most $Ch/|y-p|$, bounded and tending pointwise to zero. Dominated convergence proves differentiability. The differentiating linear map must be the inner one by agreement on the inner side. This proves the exact first-order hypothesis of the lemma.

## 3. Proof of the theorem

Pass to subsequences of directions and fields as needed. For limiting directions that are neither opposite nor coincident, all four real rows have a uniformly positive lower Gram bound on the gap and uniform local $L^2$ bounds, by Section 3 of the local capacity proof. For coincident limits use the same proof with the angular divided difference. Orthonormalizing in the gap therefore gives four locally bounded rows spanning the entire circular eigenspace in the limit, by the gap compactness in [the local growth proof](local-field-growth-at-the-nearest-component.md). In particular at every point of the limiting outer circle there is a row with nonzero normal derivative by simplicity of the radial zeros. It has an independent partner on the inner side by analytic uniqueness. The lemma applies since the total fields of the smaller configuration vanish on the moving outer wall by the matching assumption. If there were no uniform separation on this subsequence, a converging pair of closest points would contradict the lemma at the limit. We now have the fixed clearance required by the local capacity theorem, which excludes agreement. This proves the first assertion of (2).

For a limiting opposite pair use just the first measured complex wave. The proof of the corollary in [the two-row argument](two-bounded-rows-near-the-crossing.md) gives two real rows orthonormal in the gap with uniform local $L^2$ bounds and independent limiting gap restrictions. Their limiting inner normal derivatives are trigonometric polynomials not identically zero. Thus they can vanish together at only finitely many angles. Outside this set the lemma excludes any point of a Hausdorff limit $C$ of the common material on the limiting outer circle. We can take $C_n$ nonempty eventually, since any subsequence with empty common material is already excluded by the two-row argument.

Every ray has a first hit. Indeed a ray avoiding $C$ would continue the two limiting rows as free circular modes from the gap to infinity through an open passage, exactly as in Section 1 of the two-row argument. Equivalently one may use the original complex wave directly since its gap norm is bounded by the capacity proof. This contradicts its far exterior incident term. The limiting outer circle may touch $C$ at the finite exceptional angles only. Take a ray avoiding those angles and the additional finite exceptional set of the Laurent determinant in Section 1 of the two-row argument. Its first hit radius exceeds $b$. The two-row proof applies to this individual ray. To check the localization, there is a narrow closed angular sector about it with a fixed clear patch across the outer wall by compactness and the lemma. All compact initial radial segments before the hit have clear neighborhoods. The gap convergence up to the moving edges is independent of common material because it uses the gap restrictions and the two zero traces only. The starting simple outer zero and both history equations can therefore be used on this ray. The short circle and translated comparison disk at the end require clearance only from the central solids. Thus Sections 2–3 of that proof exclude every other first radius than $b^2/a$, and exclude that radius as well on a uniform analytic inner arc.

This proves the assertion about all but finitely many rays. A larger first radius would occur on an open interval by lower semicontinuity, which is impossible. Closedness and Hausdorff compactness give the second limit in (2). Any uniform analytic inner arc contains an angle outside the two finite sets, proving the arc assertion. The two further continuation conclusions follow from the gap-only argument in Section 3 of the inner arc theorem.

**What worked.** A small logarithmic integral guarantees differentiability of the limiting field at the wall even when the limiting equation changes across it. The first-order expansion of one row gives harmonicity on every smaller scale for normalized multiples of the other. Penalizing arclength when selecting a nearby material point makes this argument local at each regular point of the wall.

**What remains.** The proof still needs (1) for the stated uniform conclusions and the prescribed limiting central shapes. The opposite case permits the exceptional circle when the inner wall has no uniform analytic arc. At a simultaneous critical zero the local lemma alone gives no exclusion.

[Checks](check_outer_contact.py) test the selection inequality, distance barriers and the difference quotient bound. The [regular contact checks](check_regular_contact.py) cover the last-segment calculation.

# Mixtures with fluid cut off from infinity

Fix $k>0$ and two distinct directions $d_1,d_2$ in $\mathbb R^n$, $n\ge2$, allowing $d_2=-d_1$. Write $P=e^{ikd_1\cdot x}$, $Q=e^{ikd_2\cdot x}$. All obstacles are bounded nonempty sound-soft solids with $C^2$ boundary and connected exterior. For a fixed obstacle $D$ let $\mathcal M$ be the set of all obstacles $H$ such that
$$
             F_H(\alpha P+\beta Q)=F_D(\alpha P+\beta Q)
                        \quad\text{for some }(\alpha,\beta)\ne(0,0),
$$
where $F$ is the full complex far field. The coefficients can vary with $H$.

**Theorem.** Let $K$ be the closure of a bounded Lipschitz open set with connected exterior $E=\mathbb R^n\setminus K$. There are $\epsilon,s>0$ depending on the fixed data and $K$ such that the only possible member of $\mathcal M$ satisfying
$$
  \sup_{x\in\overline H}\operatorname{dist}(x,K)<\epsilon,\qquad
  \sup_{x\in\partial K}\operatorname{dist}(x,\overline H)<\epsilon,\qquad
                |(\operatorname{int}K)\cap E_H|\le s                 \tag{1}
$$
has $\overline H=K$. Here $E_H=\mathbb R^n\setminus\overline H$ and $|\cdot|$ is volume. There is **no connectivity condition** on $E\cap E_H$ or on any multiple intersection of competitor exteriors.

In particular the list over all mixtures is finite on every compact family in the metric
$$
       d(K_1,K_2)=d_{\rm Haus}(K_1,K_2)+|K_1\mathbin\triangle K_2|
$$
of closed solids with Lipschitz limits and connected limiting exteriors. A sequence of distinct members would converge along a subsequence and satisfy (1). Within such a family all but finitely many ratios give exactly the joint list for both prescribed waves by linearity. The theorem does not require bounds on the numbers of components, derivatives, or passages between pieces of the approaching obstacles.

The proof actually works for a nonempty compact $K$ with connected complement, $|\partial K|=0$, and compact embeddings $H^1\hookrightarrow L^2$ on both $E\cap B$ and $\operatorname{int} K$, for a large ball $B$ containing $K$ with margin. Ignore the second embedding if the interior is empty, in which case the volume condition is automatic. This includes finite flat screens with disjoint closures, each a closed rectangular plate of codimension one. Indeed subdivide a large enclosing cube by their supporting and edge hyperplanes into finitely many convex cells and use compactness on each cell, treating the remaining outer annulus separately.

The [rough-limit proof](mixtures-near-a-rough-limit.md) requires connectivity of $E\cap E_H$ and works with considerably less regularity of $K$. The key change here is to restrict each field to the part of that intersection reached from infinity. This loses the equation on unknown fluid pockets. We use compactness on **fixed** domains to control their energy. The sign argument then has to be localized on the accessible side, including when different sides of a screen meet at the same point.

## 1. The fields on the accessible components

Suppose there is a sequence of distinct $H_i\in\mathcal M$ with the distance bounds in (1) tending to zero. We now specify the fixed positive $s$ it suffices to use. Write $E_i=E_{H_i}$. Choose $B$ so large that all sets under comparison lie inside with a common outer collar, and take $E_B=E\cap B$. We may discard finitely many terms and take $B$ fixed before choosing $s$ by requiring the distance bounds to be below one.

On either fixed open set $W=E_B,\operatorname{int}K$, compactness gives $\sigma_W>0$ such that
$$
 q_W(h,h)>0 \quad\text{if}\quad 0\ne h\in H^1(W),\
                    |\{h\ne0\}|\le\sigma_W,\qquad
 q_W(h,l)=\int_W(\nabla h\cdot\nabla\bar l-k^2 h\bar l).             \tag{2}
$$
Otherwise functions with $L^2$ norm one and gradient norms at most $k$ on supports of volume tending to zero would have a strong $L^2$ limit of norm one, necessarily zero. Take $s=\sigma_{\operatorname{int}K}$ when needed. No zero trace is imposed in (2).

Use the [finite list for each fixed mixture](one-equal-amplitude-measurement.md). We can pass to distinct ratios, interchange the two waves if necessary, and normalize the inputs to $I_0+t_iQ$, where
$$
       I_0=P+z_* Q,\qquad 0\ne t_i\longrightarrow0,\quad
       t_i/|t_i|\longrightarrow\tau,\qquad |\arg(t_i/\tau)|<\pi/12.    \tag{3}
$$
Let $u_i$ be the total field of $H_i$ for this input, extended by zero on its solid. It is continuous and belongs to $H^1(B)$. On the common outer collar, by Rellich uniqueness, $u_i=f+t_i g$ with $f,g$ the total fields of $D$ for $I_0,Q$.

The fields $f,g$ have single-valued analytic continuations $a,b$ throughout $E$. Indeed, every fixed compact path in $E$ from the collar is eventually in $E_i$ by the first distance bound. Two distinct late indices give the continuations along the path by solving two linear equations. Any two paths and the finitely many indices used on them can be compared with a common pair of still later indices by continuation from the collar. Thus the continuations agree.

Let $G_i$ be the **unbounded component** of $E\cap E_i$. Define only on $E_B$
$$
                   h_i=u_i\,1_{G_i}.
$$
Then $u_i=a+t_i b$ in $G_i$. Every compact subset of $E$ is contained in $G_i$ for all sufficiently large $i$, by covering with finitely many balls and joining them by fixed paths. In particular $|E_B\setminus G_i|\to0$. Both $h_i$ and $u_i-h_i$ are in $H^1(E_B)$ with disjoint gradients almost everywhere. Indeed $\partial G_i\cap E$ lies on $\partial H_i$, where $u_i=0$. One may truncate $u_i$ away from zero, restrict to the specified components and then remove the truncation, or use the local zero trace at this smooth wall.

For functions with outer data in the span of $f,g$, put
$$
    A(h,l)=\int_{\partial B}\partial_r h\,\bar l,\qquad
                        J(h,l)=q_{E_B}(h,l)-A(h,l).
$$
The form $A$ is Hermitian by Green's formula on the exterior of the single reference obstacle $D$ inside $B$. Green's formula for $H_i$ gives $q_B(u_i,u_i)=A(h_i,h_i)$. Since $|\partial K|=0$, locality and (2) give for all late indices
$$
        J(h_i,h_i)=
           -q_{E_B}(u_i-h_i,u_i-h_i)
           -q_{\operatorname{int}K}(u_i,u_i)\le0 .                    \tag{4}
$$
Each subtracted term is strictly positive unless its function vanishes. This is where we account for the fluid pockets without assuming agreement on them.

## 2. The trace at the limiting set

We need the following property, which concerns simultaneous access along the **same sequence of points**:
$$
   p\in\partial K\cap\overline{G_i\cap G_j},\quad i\ne j
                    \quad\Longrightarrow\quad u_i(p)u_j(p)=0 .        \tag{5}
$$
Suppose both values are nonzero. In a ball about $p$ inside $E_i\cap E_j$ solve
$$
          u_i=a_*+t_i b_*,\qquad u_j=a_*+t_j b_*
$$
for analytic $a_*,b_*$. These agree with $a,b$ on the part in $G_i\cap G_j$. On the ball the analytic scalar
$$
  G=|L\wedge\bar L|^2,\qquad L=b_*\nabla a_*-a_*\nabla b_*
$$
is nontrivial by [the rank calculation for two total fields](one-equal-amplitude-measurement.md). Indeed it is nontrivial on the outer collar, continues through $E$, and the ball overlaps $G_i\cap G_j$. The input change from $P,Q$ to $I_0,Q$ preserves independence and at least one scattered pattern is nonzero.

In each shrinking ball about $p$ choose a point of $G_i\cap G_j$. For sufficiently late $m$ it lies in $G_m$, and $\overline H_m$ meets the shrinking ball by the second distance bound. Take a segment to the first point of this solid. The analytic expression $a_*+t_m b_*$ agrees with $u_m$ near the starting point and continues along the segment up to the wall. It vanishes on a whole wall patch by continuity and local connectedness of the fluid side of this individual wall. Thus so does $G$, by tangential differentiation. This argument needs no membership of the segment in the limiting exterior.

For clarity, use the product argument of [Section 1 of the rough-limit proof](mixtures-near-a-rough-limit.md). Choose one axis transverse to the chosen patches at their marked points, on which $G$ has a nontrivial restriction through $p$. This avoids countably many hyperplanes and a polynomial zero set. In coordinates $(y,z)$ with this last axis and $p=0$, complexify near zero and choose a circle $|z|=r$ free of zeros of $G(0,z)$. Shrink $r$ and the $y$ ball so the circle stays free of zeros for all such $y$, and $a_*+t_i b_*$ is nonzero on the product with the closed $z$ disk. The product
$$
       \prod_{\substack{G(y,z)=0\\ |z|<r}}(a_*(y,z)+t b_*(y,z))
$$
counting multiplicity is analytic in $y$ and polynomial in $t$, by contour integration of power sums and Newton's identities. For infinitely many distinct $t_m$ it vanishes on an open real set of $y$ by transversality, hence at $y=0$. This is impossible since the polynomial is nonzero at $t_i$. This proves (5).

The $h_i$ are bounded in $H^1(E_B)$. Indeed their $q_{E_B}$ values are bounded above by (4) and the collar data. Normalizing any subsequence of diverging norms would give a strongly $L^2$ convergent subsequence with limit zero, since the values converge pointwise to $a$ before normalization. This contradicts the normalized gradient bound. Thus $h_i$ tend weakly in $H^1$ and strongly in $L^2$ to $a$, after passage to a subsequence.

We claim
$$
        \chi a\in H^1_0(E_B)\qquad(\chi\in C_c^\infty(B)).              \tag{6}
$$
Take the mean $m_N$ of the first $N$ restricted fields and let $M_N=N^{-1}\max_{i\le N}|h_i|$. The Sobolev maximum rule gives $\|M_N\|_{H^1}^2\le N^{-2}\sum_{i\le N}\|h_i\|_{H^1}^2=O(1/N)$. The continuous functions on $E_B$
$$
         r_N=m_N\max(1-M_N/|m_N|,0)
$$
with value zero at $m_N=0$ tend to $a$ in $L^2$ and are bounded in $H^1$ by the Lipschitz formula. For each fixed $N$, $r_N$ tends to zero on approach to $\partial K$. Otherwise take a sequence converging to a boundary point and a subsequence with all $N$ membership indicators in $G_i$ fixed. Continuity of the original $u_i$ and (5) permit at most one nonzero limiting entry. This forces the limit of $r_N$ to vanish. Hence $\chi r_N\in H^1_0(E_B)$ by truncation away from zero. Weak closure proves (6). In particular neither boundary traces of individual $h_i$ nor a single side at every limiting boundary point are needed.

## 3. A sign on just the accessible side

We prove
$$
                            \Re J(a,h_i)\ge0 .                         \tag{7}
$$
Use a small ball $V$ with closure in $\{u_i\ne0\}\cap B$ and a constant $c\in\mathbb C$ such that $\Re(\bar c\,\tau u_i/t_i)>0$ on the closed ball. The set $G_i\cap V$ is a union of components of $E\cap V$ since $V\subset E_i$. Define $w=\Re(\bar c a)$ there and extend by zero to the rest of $V$. It belongs locally to $H^1(V)$ with local zero Dirichlet trace on $G_i\cap V$. Indeed (6) permits approximation after each cutoff by smooth functions compactly supported in $E\cap V$. Restrict those functions to the selected components, retaining the same approximation bounds and support away from the relative boundary. The equation $(\Delta+k^2)w=0$ holds inside $G_i\cap V$.

Each component $C$ of $\{w>0\}$ there has
$$
                         \overline C\cap V\subset G_i .               \tag{8}
$$
To prove this, observe that at $\partial G_j\cap G_i\cap V$ one has
$$
                      a=-\frac{t_j}{t_i-t_j}u_i
$$
by the exterior zero of $u_j$. Thus $\Re(\bar c a)<0$ there for every sufficiently late $j$, by (3) and the strict half-plane condition on the compact ball. Every fixed point of $C$ is eventually in $G_j$. Since $\partial G_j$ misses $C$, this gives $C\subset G_j$ for every sufficiently late $j$. If $p\in\overline C\cap V$ were outside $G_i$, then $p\in\partial K$ since $V\subset E_i$. By (5) and $u_i(p)\ne0$, all those late $u_j(p)$ are zero. Yet on $C$, $u_i$ is a constant linear combination of any two of those $u_j$ at distinct ratios. Continuity gives a contradiction.

Here are details of the sign consequence of (8). As in [Section 3 of the crossing-wall proof](mixtures-with-crossing-walls.md), for $w_\pm=\max(\pm w,0)$ the distributions $\mu_\pm=(\Delta+k^2)w_\pm$ are nonnegative measures on $V$. Test the equation on the selected open set with a nonnegative compactly supported smooth function $\phi$ times $\min(w_+/\eta,1)$ and let $\eta\downarrow0$. The zero trace allows the test, and the resulting distribution on $\phi$ is the limit of $\eta^{-1}\int_{0<w<\eta}\phi|\nabla w|^2$. Use $-w$ for the other sign. They agree inside the selected open set. The positive-part measure gives no mass outside it, since on each positive component one can use the same test restricted to that component. Each such measure is supported on its closure in $V$, contained in $G_i$ by (8). Truncating first at a positive height justifies restriction to a component, and the positive parts summed over components converge locally in $H^1$ by disjointness. Positivity thus gives the sum of the measures. Consequently $-(\Delta+k^2)w=\mu_--\mu_+\ge0$ on $V$. Equivalently
$$
             \Re\int_{G_i\cap V}
                 (\nabla a\cdot\nabla\overline{c\phi}-k^2a\overline{c\phi})
                                      \ge0\quad(\phi\ge0).             \tag{9}
$$

Take a smooth nonnegative cutoff equal to one away from the outer collar and zero near $\partial B$. In $J(a,h_i)$ the term with one minus this cutoff cancels the outer integral by the equation on the collar. The remaining test on $G_i$ is the cutoff times $u_i$. Truncate smoothly away from $|u_i|=0$ first. The tests converge in $H^1$ since the differentiated factor times $|u_i|$ is bounded by a constant times $|\nabla u_i|$ on a shrinking transition set. On their compact supports $u_i$ itself lies in the strict half-plane of allowed constants $c$ at each point, by (3). Locally write $u_i$ as a smooth nonnegative linear combination of two fixed allowed constants with arguments just to either side of its central argument. A finite nonnegative partition of unity and (9) yield (7). The integrals were all on $G_i$, so no equation for the unobserved sides of $E\cap E_i$ has been used.

## 4. Both fields at the limit and equality

Since $a$ solves Helmholtz in $E$ and satisfies (6), Green's formula with a cutoff gives $J(a,a)=0$. This uses $a$ itself times a compact cutoff as a test in $E_B$ and integration by parts only on the smooth outer collar. Define
$$
                        v_i=(h_i-a)/t_i .
$$
The form $J$ is Hermitian on these data. Equations (4) and (7) give
$$
 |t_i|^2 J(v_i,v_i)=J(h_i,h_i)-2\Re J(a,h_i)\le0 .                    \tag{10}
$$
The collar data of $v_i$ equal $g$, and $v_i=b$ eventually at each point of $E_B$. The same compactness argument used for $h_i$ now bounds $v_i$ in $H^1(E_B)$ and gives weak convergence to $b$.

The trace argument also gives $\chi b\in H^1_0(E_B)$ for every $\chi\in C_c^\infty(B)$. Indeed approximate $a$ in $H^1(E_B)$ to error at most $|t_i|/i$ by continuous $a_i$ vanishing near $K$, using (6) and leaving the outer collar unchanged. Apply the mean and maximum construction to $(h_i-a_i)/t_i$, which is within $1/i$ of $v_i$ in $H^1$. The same finite-subsequence boundary argument applies since the $a_i$ vanish there.

For each fixed $i$ the function $y_i=a+t_i b$ therefore solves Helmholtz in $E$ with local zero Dirichlet trace. It equals $h_i$ on $G_i$. The difference $y_i-h_i$ vanishes on the collar and belongs to $H^1_0(E_B)$. To justify this last point, it equals $y_i$ or zero pointwise and is in $H^1(E_B)$. Use domination by the absolute value of a compact cutoff times $y_i$, which belongs to $H^1_0(E_B)$. The domination property follows by clipping the real and imaginary parts separately between plus and minus the absolute values of compactly supported approximants to the dominating function. These clips are bounded in $H^1$, have compact support and converge in $L^2$ to the desired parts.

Testing the equation of $y_i$ with this difference and using locality of gradients gives
$$
             q_{E_B}(y_i-h_i,y_i-h_i)=q_{E_B}(y_i,y_i-h_i)=0 .
$$
Since the support in the sense of nonzero values has volume at most $|E_B\setminus G_i|\to0$, (2) forces $y_i=h_i$ for all sufficiently large $i$. Thus $J(h_i,h_i)=0$ by the equation and the zero trace of $y_i$. Each hidden term in (4) must vanish. By (2), $u_i=0$ almost everywhere in $\operatorname{int}K$ and $u_i=h_i$ in $E_B$ almost everywhere. Since $y_i$ is analytic and nontrivial on the connected $E$, the nonzero set of $u_i$ agrees up to measure zero with $E_B$ within the ball. It also agrees there up to measure zero with $E_i\cap B$ by analyticity and connectedness of $E_i$. The late solids are therefore identical by boundary regularity. This contradicts their distinctness.

We have proved finiteness for some distance tolerance. A fixed member satisfying (1) for arbitrarily small tolerances would have $\partial K\subset\overline H\subset K$. A point of $K$ outside $\overline H$ could be joined to infinity in $E_H$ only by crossing $\partial K$, which is impossible. Hence $\overline H=K$, and reducing the tolerance eliminates the finitely many other members.

## 5. A family outside the connected-intersection hypothesis

For a geometric check take the planar closed unit disk $K$ centered at $(0,-1)$. For $0<\delta<1/10$ take the concentric disk of radius $1-4\delta$ and add the closed component
$$
            \{(\delta x,\delta y):x^2+(y-2+4x^2)^2\le1\}.
$$
This is the image of a disk under a smooth invertible shear and a scaling. Its lowest possible height is at least $-3\delta$ whereas the smaller disk ends at $-4\delta$. The two components are disjoint and have connected exterior together. The distances in (1) are $O(\delta)$ and the missing volume inside $K$ tends to zero.

However the union with $K$ contains the simple loop formed by the parabola $y=2-4x^2$ for $-1\le x\le1$ and the chord $y=-2$, in the scaled coordinates. The chord is inside $K$ since $\delta^2+(1-2\delta)^2<1$. The point $(0,\delta/2)$ in physical coordinates lies inside this loop and outside both solids. Thus $E\cap E_H$ is disconnected for **every** such $\delta$. The theorem rules out matches along this family for sufficiently small $\delta$ for any fixed data, including the union over all mixture ratios.

**What worked.** Separating the two hidden energies in (4) makes it possible to use the sign only where both fields actually agree with their continuation from infinity. The boundary argument (5) requires simultaneous approach on that same part. It makes no assertion about values on inaccessible sides.

**Where this stops.** The proof uses small volume inside the limiting set and compactness on fixed domains. A limiting set with large hidden fluid can violate the energy comparison. An isolated obstacle matching the two separate waves belongs to the list for every mixture, so even finiteness of this larger list does not by itself prove two-wave uniqueness.

[Finite checks](check_inaccessible_fluid.py) cover the sign, energy identity and a geometric example with an inaccessible pocket.

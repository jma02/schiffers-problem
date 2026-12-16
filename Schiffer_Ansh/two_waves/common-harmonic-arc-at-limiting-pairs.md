# A common zero arc for four harmonic functions at a limiting pair

Let $D$ be a fixed bounded planar sound-soft obstacle with $C^2$ boundary and connected exterior, and fix $k>0$. Suppose distinct pairs of distinct incident directions converge. For each pair assume that one admissible obstacle different from $D$ has the same two complete complex patterns as $D$. The matching obstacle can change with the pair.

Use a fixed changed component, subsequence and strip of paths as in the [finite-limit theorem](finitely-many-limiting-directions.md). Use the four real and imaginary parts at the two limiting directions, replacing the second wave by the angular derivative of the first if the directions coalesce. Opposite directions are allowed.

At a good finite stop $b$, hold the first coordinate fixed at $z_b$ and continue just the history equation in the free complex variable $w$ from the limiting history $P_b$. Explicitly, with $p=k^2/4$ and $J(X,Y)=\sum_{j\ge0}(-pXY)^j/(j!)^2$, solve
$$
 \begin{aligned}
     \frac{d}{dw}P^0(w)(x,y)
        &=\big(A'(w)-P^0(w)_y(z_0,w)\big) J(x-z_b,y-w),\\
                 P^0(w_b)&=P_b .
 \end{aligned}                                                     \tag{1}
$$
Here $A$ is the anchored edge of the four rows and $x,y$ are trial variables, with the notation of [the common null vector proof](terminal-null-vector.md). This is a local linear equation with holomorphic coefficients. Define the four real harmonic functions
$$
                     F_b(w)=\Re P^0(w)(z_b,\bar z_b).              \tag{2}
$$

**Theorem.** For almost every good finite stop, **all four functions (2) vanish on a common nonconstant real analytic arc through $w_b$**. The statement includes stops where every first derivative in (2) vanishes. The exceptional set of length zero is in the auxiliary path labels.

For instance if one of the four harmonic functions has nonzero gradient, solve its zero equation for a regular curve through the mark. Each of the three other functions must vanish on the whole local curve, not just to first or second order. If all gradients vanish, one may use the finitely many analytic branches of the first cosine row. This row is nonconstant by [Section 2 of the common null vector proof](terminal-null-vector.md), using growth of the incident term on the free characteristic. The theorem strengthens the [dependence of the derivative columns](dependent-derivatives-at-limiting-pairs.md).

We use three preceding proofs. We refer to [the common null vector proof](terminal-null-vector.md) as I, [all derivatives at a limiting pair](all-derivatives-at-limiting-pairs.md) as II and [dependent derivative columns](dependent-derivatives-at-limiting-pairs.md) as III. We give the changes required when no two of the four limiting rows supply independent first derivatives.

## 1. Ruling out an isolated zero by controlling short paths

Suppose a positive length set of labels fails the theorem. At each such stop $w_b$ is an isolated common zero. Indeed a nonconstant scalar harmonic function with a zero has local form $\Re \zeta^m$ in a holomorphic coordinate centered there, by factoring the first nonzero Taylor term. On each of its finitely many analytic zero branches, accumulating common zeros would force the other rows to vanish identically. Choose a small closed disk about $w_b$ with no other common zero.

Use physical paths in the limiting fluid $\Omega$ from late marks on the arriving path, with $L$ the limiting material inside the changed rim. Denote the continued state by $(z,w,P)$, and write
$$
 \begin{aligned}
   R&=\Re P(z,\bar z),\quad C=(P_x+\overline{P_y})(z,\bar z),
       \quad \mu=A'(w)-P_y(z_0,w),\\
   dP&=\mu J_{z,w}\,dw,\quad J_{z,w}(x,y)=J(x-z,y-w),\\
   P&=\Phi(z,w,Q),\qquad dQ=G(z,w,Q)\,dz .                         \tag{3}
 \end{aligned}
$$
The flow $\Phi$ is (1) with constant first coordinate $z$ and initial history $Q$ at $w_b$. In particular $G=-(\Phi_Q)^{-1}\Phi_z$ is bounded. Use the equations also for two extra rows chosen from **all** angles by the source argument of I, Section 2. Their two columns in the $w$ derivative are independent. Normalize their physical values, subtracting their values at $b$, to get the single-valued complex coordinate $Y$ of I, (5). We have the local coordinates $(z,Y,Q)$ and estimate (8) of II. Include the extra histories in $Q$. With $z,Q$ fixed near their original values the map
$$
                    w\longmapsto R(z,w,\Phi(z,w,Q))               \tag{4}
$$
is harmonic component by component. On the original disk it has only finitely many joint zeros after the disk and neighborhood are suitably chosen. Indeed the boundary has no joint zero, a stable condition. The first cosine row remains nonconstant. A common arc in the interior would continue along a nodal branch of that row up to the boundary. To see this, at a critical zero continue on the same analytic branch in the power coordinate; the other zero identities persist. There are finitely many critical points on a slightly larger compact disk. Equivalently the harmonic conjugate is strictly monotone on each regular nodal segment and a compact network of nodal segments without endpoints would contain a cycle, excluded by the maximum principle. Thus an interior accumulation is impossible. The argument applies also to limits of the parameters in a sufficiently small closed neighborhood.

We recall why the rectangle argument of II works here. Continuation in the physical variable is possible while the state stays in the small chart and the physical path avoids $L$. At an approach to $L$ of finite physical length there is at least a subsequence with $R\to0$, by I, Section 3. These facts do not require independence in the four limiting rows. The coordinate $Y$ comes from the two extra rows so it satisfies the derivative estimate of II, (7), with a bounded Laplacian in place of the homogeneous equation because of the subtracted constant. Thus Section 1 of II works in a rectangle in the value plane of $Y$ whenever its **closed rectangle misses $R=0$** at the limiting parameters. In fact that exclusion persists for small physical displacements and small changes of $Q$, so no limiting path in the compactness argument can hit $L$. The exponential barrier, energy and intrinsic ball estimates are unchanged. We only need rectangles of one fixed aspect ratio, say $-1/10\le X\le1$, $|V|\le1/10$ in similarity coordinates. Shrink the original neighborhood first so the coefficient of $|Y_z|$ in the estimate for $|Y_{\bar z}|$ is sufficiently small. The absolute constants in a given rectangle can depend on its size.

Here is a useful consequence. Consider paths of length tending to zero from a sequence of starts in this chart with $z,Q,Y$ converging. Suppose we may append paths of length tending to zero as long as their $Y$ values stay in a specified open value disk and satisfy any specified strict open constraint on the physical values, with the chart bounds still valid. We use only disks compactly inside the coordinate chart. The limiting $z,Q$ are fixed throughout each such sequence by (3). Put $K$ equal to the set of limits of the endpoint values of $Y$ on these paths, allowing subsequences and requiring the constraint along the paths. This set is relatively closed in the disk by a diagonal selection. Let $v_0$ be the limiting starting value.

On any connected open subregion where the limiting constraint holds strictly and (4) does not vanish, omitting also $v_0$, the set $K$ is either empty or fills the subregion. Indeed otherwise there is an open round ball in the relative complement tangent to $K$ at a point $v$ inside the subregion, with the closed ball still in the subregion. Obtain it by taking a point of the complement near the relative boundary and using distance to $K$. At $v$ orient a small rectangle as above with its origin at $v$ and right side strictly inside the ball, with the closed rectangle in the subregion. This is possible by taking its positive horizontal direction toward the center and its length sufficiently small. Take seeds tending to $v$ from the definition of $K$. Reversing the short paths to the starts gives passage out of a fixed small central disk in the rectangle since $v\ne v_0$. The rectangle estimate now reaches the right side by added paths of length tending to zero. The strict margins ensure the constraint along the added pieces, and a subsequential limit on that side contradicts the choice of the ball. This proves the assertion.

We apply this twice.

* If $w$ can escape a fixed small disk about $w_b$ on arbitrarily short paths from marks tending to $b$, then $Y$ passes through every sufficiently small positive modulus on such paths. Here $v_0=0$ and at the limiting parameters $R=0$ only at zero. Take the first cosine row $u$ of $R$. At these parameters it has the form $\Re(c(w-w_b)^m)+O(|w-w_b|^{m+1})$, $c\ne0$. For either sign and every sufficiently small $H>0$ impose $\pm u>-H/4$. The punctured region near zero contains a small punctured disk satisfying the constraint. The paths reach a nonzero limiting value there by stopping at a sufficiently small fixed modulus. This disk connects in the allowed region to a point with $\pm u>H$, by following a ray of the appropriate sign in the $w$ coordinate. The conclusion about $K$ yields arbitrarily short extensions reaching that sign with the prescribed margin. Consequently the labels admitting such escapes have length zero by the same planar separation and uniform superlevel argument as II, Section 2.
* Fix a remaining label. As in II choose a late mark $p_0$ and $r>0$ with the original remaining length $<r/4$ and all paths of length $<r$ from the mark controlled in a very small state neighborhood. We may arrange that all their $Y$ values are confined in a strictly smaller concentric disk than the one used for $K$. We claim uniform continuity of the lifted state on short added paths with any fixed positive slack. Otherwise take such paths with lengths tending to zero and $Y$ changing by a fixed amount, using (3) and the coordinate change. Pass to convergent starting parameters. For histories this follows by boundedness on a larger trial bidisk and compact convergence on a smaller one containing all evaluations, by (3) and the bounded linear flows on the larger bidisk. Use $K$ with these starts, no sign constraint and the larger value disk. It contains a point different from $v_0$ and the finitely many joint zeros, by passage through intermediate moduli relative to $v_0$. The disk minus those finitely many points is connected. Thus $K$ reaches outside the smaller closed disk, a contradiction. All added lengths here tend to zero so the original slack suffices.

We now have an actual limiting state at every contact with positive slack, $R=0$ there, and uniform convergence of $R$ to zero near $L$ with fixed slack by a segment to a nearest point. The extra $Y$ need not be zero there.

## 2. Why continuation of the physical rows is still impossible

We prove the required statement even at $\mu=0$. Suppose the first cosine row of $2R$ extends analytically through a reached contact $e$ along its access. Use just that scalar row in this section. Write $P^z$ for the history along a final part of the lifted path, with the superscript indicating the moving mark. Define
$$
                       B(z,y)=P^z(z,y).
$$
On each reached chart $B_{zy}=-pB$, since differentiating in $z$ gives $(P^z)_x(z,y)+\mu W'$, with second term independent of $y$. The analytic extension assumed above is the physical restriction of
$$
                      B(z,y)+\overline{B(\bar y,\bar z)} .
$$
Fix a late mark $z_m$. At $y=\bar z_m$ the second term is already holomorphic in $z$ throughout the required disk, being an evaluation of the fixed trial history there. Thus $B(z,\bar z_m)$ extends in $z$ through the contact, by using the complexification of the extended physical solution in a product neighborhood. With the other edge $B(z_m,y)$ the characteristic equation extends $B$ on this $z$ disk for all $y$ in a trial disk containing $w_e$ and $\bar z_m$. Existence and uniqueness here follow by integrating $B_{zy}=-pB$ on rectangles from the two edges and iterating, with factorial denominators in both variables. It agrees on the entire final tail by continuation. In particular
$$
                       B(z_e,y)=P_e(z_e,y).
$$

Let $w_m=W(z_m)$. Construct a second characteristic solution $N(x,y)$ from
$$
             N(z_0,y)=A(y),\qquad N(x,w_m)=P^{z_m}(x,w_m),
$$
on a trial $x$ disk and a small $y$ disk about $w_e$ containing the final tail. The corner data agree since $P^z(z_0,W(z))=A(W(z))$ by (3) and the original anchoring. We have
$$
                  N(x,W(z))=P^z(x,W(z)).                          \tag{5}
$$
Indeed the difference $D(x)$ along the path has differential
$$
            dD(x)=-p\left(\int_{z_0}^{x}D(t)\,dt\right)dW .
$$
This follows by differentiating, since $J_{z,W}(x,W)=1$ in the notation $J_{z,w}(x,y)=J(x-z,y-w)$, and subtracting the edge derivative at $z_0$. The initial difference vanishes. Uniqueness on every compact initial piece of the remaining path proves (5), irrespective of winding at the end.

Consequently $N(z,y)-B(z,y)$ is holomorphic near $(z_e,w_e)$ and vanishes on the arriving graph. Its fiber at $z_e$ is not identically zero. By (5) the characteristic solution $N(x,y)-P_e(x,y)$ is zero on $y=w_e$. If it were zero also for $x=z_e$ it would vanish identically, giving $A(y)=P_e(z_0,y)$. This contradicts the nonconstant first cosine fiber in (4) at this limiting state. That nonconstancy persists by taking the original chart small, since one Taylor coefficient is nonzero at $b$.

The local zero set therefore supplies a finite complex parametrization through the end, as in I, Section 3. In detail, preparation in $y$ gives finitely many branches over a punctured $z$ disk after shrinking and taking the reduced equation. A finite power parameter covers the arriving branch. The contact lies on $L$ so the preterminal tail avoids its $z$ coordinate, and the parameter tends to zero even if the path winds. Equation (3) for the histories extends the whole angular family to the parameter disk. Some angle remains nonzero at its center by the choice of neighborhood at $b$. This is the forbidden continuation by the angular trace argument in I. The proof used only extension of the stated physical row.

## 3. Two independent equations at contacts

Here and below a neighborhood of a reached contact may be reduced by starting at a late mark on its access and taking a new short length bound. All extensions retain positive slack in the original neighborhood. By the uniform continuity in Section 1 their states stay as close to the reference contact as needed. We explain how to find two scalar real analytic equations $B_1=B_2=0$ valid at **every** contact in such a neighborhood, with independent derivatives in $w$ along (1).

For a function of the state write
$$
       D_{\xi,\eta}=(\xi,\eta,\mu J_{z,w}\eta)
$$
for the tangent used to differentiate it. A free-coordinate derivative means $D_{0,\eta}$, not a derivative holding $P$ fixed. If any contact has two independent real columns $\Re\mu,\Im\mu$, use the corresponding two pivot entries of $R$. This case is impossible by II, Sections 3–4 and III, Sections 2–4, since the required controlled paths and uniform continuity have just been obtained. In this application the pivot entries of $R$ themselves give the coordinates of III. No positive length assertion at the new contact is needed: the starting point for those sections is the controlled neighborhood.

Suppose a contact has $\mu\ne0$. Work around it with $\mu_j\ne0$ in a fixed row. Throughout the neighborhood the two real columns at contacts now have rank one. Use the vector field
$$
                          V=D_{0,i/\mu_j}.
$$
It parametrizes a regular zero arc of the $j$-th entry of (4) at any contact, since $VR_j=0$. Some entry of $R$ has finite order of vanishing along that arc by the isolated-zero property in Section 1. Let $m$ be the smallest such order over all contacts in the neighborhood and all entries. Then $m\ge2$ by rank one. At a contact attaining the minimum in entry $l$, use
$$
                           B_1=R_j,\qquad B_2=V^{m-1}R_l .
$$
Both vanish at all contacts by minimality. Their free-coordinate derivatives are independent, since $VB_2\ne0$ at the selected contact and $D_{0,1/\mu_j}B_1=1$. Shrink around that contact.

In the remaining case $\mu=0$ at every contact. In the first cosine row take the least $m\ge1$ such that
$$
           A^{(m+1)}(w)-\partial_y^{m+1}P(z_0,w)\ne0
$$
at some contact. Finiteness follows from the nonconstant first cosine fiber: vanishing of every derivative of $A(y)-P(z_0,y)$ after the constant would make the constant history solve (1) for that row. Take $B_1,B_2$ to be the real and imaginary parts of $A^{(m)}(w)-\partial_y^m P(z_0,w)$. These vanish at all contacts and the free-coordinate derivative is invertible at a minimizing contact since $\mu=0$ there. Again shrink. In this case the two derivatives $D_{\xi,0} B_j$ are identically zero.

### Consequence of the two equations

Determine the real linear map $T$ by $D_{\xi,T\xi}B_j=0$ for $j=1,2$ and use $H_\xi=D_{\xi,T\xi}$. All ordered $H_1,H_i$ derivatives of every real analytic identity valid at all reached contacts vanish there. Here are the details for applying II, Sections 3–4 with the new equations.

* The coordinates $(z,B_1,B_2,Q)$ are regular by construction and (3). On a connector of length $l$ between contacts the endpoint state difference is $O(l)$ since both $B_j$ have zero difference and $G$ is bounded. Linearizing as in II gives $\Delta w=T\Delta z+o(l)$ and $\Delta P=\mu J_{z,w}\Delta w+o(l)$ when the states are near the reference contact, with errors bounded by an arbitrarily small constant times $l$ upon shrinking. A nonzero derivative of a contact identity therefore gives precisely the narrow cone inequality (10) of II.
* The geometry of the vertical sections then gives either an interval of a Lipschitz graph or a graph with dense gaps. In the first case the endpoint states are Lipschitz by the same connector bound, so the analytic differential equation in II gives extension. In the second case on any small **closed** fluid loop the extra $Y$ returns to its value. By (3) the change of $Q$ is $o(l)$ and hence so are the changes of $w,P$ by the regular coordinates $(z,Y,Q)$. Thus the box proof using (11) of II gives analytic extension of the physical limiting rows. Both alternatives contradict Section 2 above.

This proves the differentiation assertion. In particular $R=0$ and the vanishing minors of the two real $\mu$ columns persist along all the local auxiliary motions of III, Section 2, by analyticity. We show that at every contact in the new neighborhood
$$
                          T=0,\qquad C=0 .                         \tag{6}
$$
For the rank-zero construction $T=0$ at once, and $H_\xi R=0$ gives $C=0$.

For the rank-one construction put $E=\operatorname{span}_{\mathbb R}(\Re\mu,\Im\mu)$, a real line all along short auxiliary motions. As in III we have
$$
          \Re(C\xi+\mu T\xi)=0,\qquad
          d\mu=(A''(w)-P_{yy}(z_0,w)+p(z_0-z)\mu)\,dw .             \tag{7}
$$
The line $E$ cannot remain constant throughout a neighborhood of motions where $T\ne0$. Indeed the fixed-plane contradiction in III, Section 2 works verbatim for a line: a fixed annihilator would have constant history, identically zero physical evaluation and edge derivative determined by that history. Backward uniqueness would make a nonzero combination of the four original rows vanish in the exterior.

If $T$ has rank two, each ratio $\mu_l/\mu_j$ is real throughout the motions. By (7) its derivative along $H_\xi$ is a complex scalar times $T\xi$. Real values for both independent increments force the scalar to vanish. Thus the ratios stay constant, a contradiction. If $T$ has rank one, that rank persists locally since rank two is excluded. Move in an analytic kernel direction. Then $w,P$ stay fixed and $z$ moves regularly. The function $\Re P(x,\bar x)$ takes values in $E$ for every trial point, since any row killing $E$ has zero Cauchy data on this curve by (7). Along all motions its derivative also takes values in $E$, being $\Re(\mu J_{z,w}\dot w)$ at a fixed trial point. If some evaluation is nonzero at any nearby reached state, it spans the line and keeps it fixed locally, impossible. Otherwise all evaluations vanish identically throughout the motions. Taking $\dot w\ne0$ contradicts this, since $\Re(\mu_j\dot w J_{z,w}(x,\bar x))$ cannot vanish identically. The kernel equals one at $x=z$ and has a nonzero imaginary linear term there as $\bar z\ne w$. This proves (6).

## 4. The flux argument with the extra rows

We explain the remaining change to III. At the contacts where the $B_j$ supply the coordinates, the physical rows supplying $Y$ need not have zero trace. We need
$$
                         \int_{G_s}|\nabla Y|^2<\infty
                             \quad (0<s<r)                          \tag{8}
$$
in the reduced neighborhood. As in III, $G_s$ denotes the points with fluid path distance $d<s$ from its starting mark, and $r$ denotes its length bound.

Fix $s<s_1<s_2<r$. Use the completion for the path metric on $\Omega$, with distance the infimum of lengths of fluid curves. For the boundary points reached by accesses of length $<s_2$, the values of $Y$ at the ends are well defined in this metric. Indeed $Y$ is single valued in the reached fluid, and Section 1 gives uniform continuity on short paths with fixed slack. The boundary values are **Lipschitz** in this metric. To see this for close ends, take a late mark on the first access and append a short connector to a late mark on the second, then the final piece of that access. Compare the two contacts from the first mark. Both are within the length bound for small distances, and both have $B_1=B_2=0$ regardless of the lift. The endpoint state difference is bounded by a constant times the sum of the two tail lengths and the connector length, by the regular coordinates $(z,B_1,B_2,Q)$ and the bound on $G$ in (3). Hence the same holds for the difference of $Y$. Let the tails tend to zero and take the infimum of connector lengths. For more distant points use boundedness of $Y$.

Extend each scalar boundary value to a function $g$ Lipschitz in the path metric by the infimum of boundary values plus the Lipschitz constant times distance, clipping to the uniform range. It has bounded Euclidean gradient in the fluid since small segments there are available. For the corresponding entry $Y_1$ of $Y$, the function $Y_1-g$ tends to zero uniformly near $L$ in $G_{s_1}$, by the short segment to a nearest material point and the margin $s_2-s_1$. Test the equation for $Y_1$ with the square of a length cutoff between $s$ and $s_1$ times the signed truncation of $Y_1-g$ away from zero. The Laplacian of $Y_1$ is bounded. The test has compact support in the fluid; the terms involving the cutoff gradient and $\nabla g$ are absorbed into half the integral of the squared gradient on the untruncated set plus a uniform constant. Sending the truncation height to zero gives (8), using $\nabla Y_1=\nabla g$ almost everywhere on the equality set.

Apply now III, Sections 3–4 to each actual limiting row $U=2R_j$, which does have zero boundary values. For completeness, the exact substitutions in the arc estimate there are as follows.

* Use $I=\int_{\rm arc}(1+|\nabla Y|)\,ds$. The oscillation of the lifted state is $O(I)$ by $(z,Y,Q)$, and $|\nabla U|\le C(1+|\nabla Y|)$ by the same coordinates. Equation (8) gives the necessary line integrability on a translated grid.
* For an open perimeter arc ending at contacts the endpoint change is $O(l)$ by $(z,B_1,B_2,Q)$, where $l$ is the length. Linearizing the two zero identities as in (12) of III gives $\Delta w=T_{\rm start}\Delta z+O(lI)=O(lI)$ by (6). For a closed perimeter use the zero difference of $Y$ and $\Delta Q=O(lI)$ directly. Thus $C_{\rm start}\Delta z+\mu_{\rm start}\Delta w=O(lI)$ in both cases.
* The integral of $U_z\,dz$ is consequently $O(lI)$ by (13) of III. This is the required flux estimate with a path length cutoff. The weak identity (11) of III and its analytic estimates now use only $U$, its zero boundary values, and impossibility of analytic continuation at a reached contact. Apply them simultaneously to the four rows. If a cutoff derivative is nonzero at a point of the material, all four rows extend in the corresponding disk, as in step 2 of III, Section 4. Otherwise the factorial estimates give analytic extension from the final tail. Both alternatives contradict Section 2 of the present proof.

This contradicts the choice of an isolated zero and proves the theorem.

**What worked.** Isolated zeros let the physical continuation avoid contacts using two free rows from the angle family. Higher derivatives of the contact conditions then replace missing first derivatives. The extra rows have Lipschitz boundary values in fluid path distance, which suffices for the flux calculation.

**Where this stops.** A common arc of the four frozen harmonic functions really is the remaining alternative in this argument. The short-path proof uses the connectedness of a disk after removing finitely many zeros. A zero arc can separate that disk. The construction of the frozen functions also uses an accumulating family for a fixed obstacle, whereas one prescribed pair could fail in isolation.

[Finite checks](check_common_harmonic_arc.py) illustrate the zero orders, the two contact equations and the characteristic identity used when the first derivative vanishes.

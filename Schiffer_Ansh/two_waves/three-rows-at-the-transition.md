# Three bounded real fields at the radius $b^2/a$

We work in the plane at $k=1$. Let $a<b$ be the [annular crossing of orders 1 and 20](two-prescribed-annulus.md). Compare
$$
                   K_n\cup C_n,\qquad W_n\cup C_n .
$$
The inner and outer solids have $C^2$ radial graphs converging in $C^2$ to the circles of radii $a,b$, respectively. The common material $C_n$ lies outside and is separated from $W_n$ for each $n$, with no prescribed lower bound on the separation unless indicated. Use closed material, $C^2$ boundaries, connected exteriors, and a fixed enclosing ball. Suppose both full complex far fields agree between the two configurations for two distinct plane waves, whose directions may vary with $n$. Write $H_n$ for the four-dimensional real span of their real and imaginary total fields for the smaller configuration, with norm in the gap $\Omega_n=\operatorname{int}W_n\setminus K_n$. Extend fields by zero on the material. Set $z_*=b^2/a$.

**Theorem 1.** Assume there is fixed clearance $|x|\ge b+\delta$ on $C_n$, $\delta>0$. It is impossible to have three-dimensional real subspaces $L_n\subset H_n$ such that on every fixed disk $B$,
$$
           \|u\|_{L^2(B)}\le M_B\|u\|_{L^2(\Omega_n)}
                                   \quad (u\in L_n) .              \tag{1}
$$
There is no angle restriction. Moreover, if $|d_{1,n}+d_{2,n}|\ge\epsilon>0$, then on **every** open disk $B$ meeting $|x|=z_*$,
$$
       \inf_{\substack{L\subset H_n\\\dim L=3}}
          \ \sup_{0\ne u\in L}
             \frac{\|u\|_{L^2(B)}}{\|u\|_{L^2(\Omega_n)}}\to\infty.  \tag{2}
$$
Thus at least the second largest singular value of restriction diverges locally there. In (2) even a disk confined to one short arc of the limiting circle works.

**Theorem 2.** Drop the fixed clearance. Suppose
$$
     \int_0^1 \limsup_{n\to\infty}\sup_x
        \operatorname{cap}_{H^1(\mathbb R^2)}
              (C_n\cap\overline B_s(x))\,\frac{ds}{s}<\infty .     \tag{3}
$$
Then agreement forces
$$
    |d_{1,n}+d_{2,n}|\to0,\qquad
           \|F_{1,n}\|_\infty+\|F_{2,n}\|_\infty\to0,             \tag{4}
$$
where $F_{j,n}$ are the common far fields. In particular, for a fixed opposite pair, a single nonvanishing limiting far field excludes agreement. Both total fields must approach their respective incident plane waves in the far exterior. The [earlier capacity test](vanishing-local-capacity-near-the-crossing.md) for opposites required excluding a single standing wave whose scattered field tends to zero. Here scattering must tend to zero for *every* combination with bounded coefficients.

These results concern sequences approaching the indicated annulus. In particular they impose no preparation rate and do not require uniform analytic continuation of an inner wall arc.

## 1. Locating a contact and selecting three rows

Pass to subsequences throughout. We use two consequences of the circular limit proofs.

* For (1), choose a gap-orthonormal basis starting with two rows in $L_n$. The [two-row proof](two-bounded-rows-near-the-crossing.md) gives a nonempty Hausdorff limit $C$ of the common material with first ray hit $z_*$ except for finitely many angles. More precisely this follows after taking a subsequence on which the basis has a limit in the gap. Although that result was stated for the first measured wave, Sections 1–3 there use just the bounds for two normalized real rows, except for the argument excluding a passage to infinity. For that step we give a replacement below.
* For (2), a subsequence on which the left side is bounded supplies $L_n$ satisfying (1) on the chosen disk. All four gap-normalized basis fields converge along compact fluid paths from the gap by [the forced circle proof](a-forced-circle-at-the-crossing.md), Section 1, including the [angular divided-difference argument](continuation-across-one-inner-arc.md) if the directions coalesce. Almost every angle, in fact all but countably many, has first ray hit $z_*$ by the same results. We only need a dense set of such angles in a nonempty interval.

Here is the passage-to-infinity argument for (1). On the compact parts of a passage from the gap to infinity the original first complex total field is bounded by the [fluid disk estimate](planar-doubling-along-fluid-paths.md) applied from the far exterior. It is applicable to this single wave since every normalized real incident combination of its two quadratures has a nonzero limiting oscillation there. For **any** gap-orthonormal basis, the restrictions on a fixed compact subannulus have a Gram matrix bounded below. This follows by compactness of the restrictions in the full gap and independence of the limiting four circular modes on every open subannulus. Thus the coefficients of this original field are bounded, regardless of the fields used for the first two rows. To propagate the actual first wave on the passage one can use the same disk estimate directly on it, so it has a limit there. The limit continues a combination of the four circular modes to infinity, impossible by their decay. The same proof excludes empty arrays along a subsequence.

In either case choose the first three basis rows in $L_n$. The compactness used here is [Section 1 of the local growth proof](local-field-growth-at-the-nearest-component.md). The restrictions have bounded $H^1$ norms by the eigenfunction identity on the gap. Their limits are an independent basis of the circular eigenspace, with $C^1$ convergence up to the moving inner boundary in fixed short charts. Make a fixed invertible real change on the first three rows so they are in the limit an orthogonal projection $P:\mathbb R^4\to\mathbb R^3$ in orthonormal row coordinates of $\mathbb R^3$, applied to the reference
$$
           U^*=(Z_1(r)\cos\theta,Z_1(r)\sin\theta,
                 Z_{20}(r)\cos(20\theta),Z_{20}(r)\sin(20\theta)).
$$
Here $Z_j$ is the nonzero real radial order-$j$ solution zero at $a,b$ with the normalization of the linked proof. The column of the three measured combinations is denoted $U_n$. In case (1) its convergence to $PU^*$ along compact fluid paths from the gap also follows directly by local bounds, interior estimates and continuation. Write $N$ for the real unit kernel vector of $P$ and use complex linear extension of $P$ in the calculations below.

## 2. The two columns at equality

The calculation below addresses precisely the equality case omitted in the two-column rank test in [Section 3 of the three-row argument](three-real-fields-near-the-crossing.md). Rotate the physical plane by the chosen ray angle and rotate each sine-cosine pair accordingly. Write the two cosine entries first, then the two sine entries. In these coordinates let
$$
  V=(Z_*,0),\quad Q_a=(C_a,0),\quad Q_b=(C_b,-iS_b),\qquad
             x=\log(b/a)>0 ,
$$
where for $j=1,20$,
$$
 \begin{aligned}
  (Z_*)_j&=Z_j(z_*),& (C_a)_j&=Z'_j(a),\\
  (C_b)_j&=Z'_j(b)\cosh(jx),& (S_b)_j&=Z'_j(b)\sinh(jx).
 \end{aligned}
$$
The [radial check, Section 2](weak-obstacles-at-every-exterior-radius.md) shows that $V$ lies outside the complex span of $Q_a,Q_b$. In particular $Z_*,C_a$ are independent. Both entries of $S_b$ are nonzero. The sine entries of the rotated kernel vector are
$$
           n_{s,j}=-N_{j,1}\sin(j\theta)+N_{j,2}\cos(j\theta)
$$
in terms of the original coordinates. In the rotated system use $P$ with the same change of coordinates understood. Then
$$
            PV,\ PQ_a,\ PQ_b\text{ independent over }\mathbb C
               \quad\Longleftrightarrow\quad
                         \det(n_s,S_b)\ne0.                       \tag{5}
$$
Indeed the first two unprojected columns span the entire cosine plane. Quotient by this plane and take the determinant of the third column and the kernel vector. The determinant on the right is not identically zero since the two frequencies are distinct, both multipliers nonzero and $N\ne0$. There are at most 40 exceptional angles. Also discard the finitely many angles where $P$ annihilates the radial derivative on the outer wall. This derivative vector rotates at the two distinct orders with nonzero magnitudes, so its projection cannot vanish identically.

Choose a first hit $p$ of radius $z_*$ satisfying (5) and the outer derivative test. For (2) choose it inside the specified disk. For (1) choose any such point. We now use the local gradient comparison. It needs bounds on three rows only in a fixed small disk at $p$, besides convergence on compact initial pieces of the ray.

## 3. Stopping at a small change of gradient

On the ray choose $o$ a fixed short distance $\epsilon$ before $p$. Take a nearest $y_n\in C_n$ to $o$, passing to a subsequence with $y_n\to y\in C$. Write $R=|y-o|$. We have $0<R\le\epsilon$. In particular $|y|\le z_*$, with equality possible only for $y=p$. The open disk $B_R(o)$ is in the limiting fluid for $\epsilon$ sufficiently small, and the three rows converge to $PU^*$ on its compact subsets. In case (2) we use convergence from the gap. It is enough that $U_n$ be bounded in $L^2$ on the original disk at $p$ and converge near $o$, by interior estimates and uniqueness. Choose $\epsilon$ small relative to that disk and to the open conditions at $p$ in (5).

Let $u_0$ be a real row of the three with limiting value $u_0^*(p)>0$. Travel from $o$ along $e_n=(y_n-o)/|y_n-o|$ and stop at the first point $\xi_n$ with
$$
           |\partial_z(u_0-u_0^*)|=\eta,\qquad
                  \partial_z=(\partial_1-i\partial_2)/2,          \tag{6}
$$
for a small fixed $\eta>0$. Here $u_0^*$ denotes the corresponding row of $PU^*$. There is such a point before $y_n$ and $\xi_n\to y$. Otherwise the gradient bound would propagate the nonzero value to the zero trace, by starting arbitrarily near the endpoint in the open limiting disk.

On the whole segment up to the stop we have
$$
   U_n-PU^*=o(1),\quad
   \partial_z(U_n-PU^*)=E_n PU^*(y)+o(1),\qquad
             E_n=\partial_z(u_0-u_0^*)/u_0^*(y).                    \tag{7}
$$
This is precisely [the local comparison, Section 2](local-field-growth-at-the-nearest-component.md) with [the translated center in Section 3 here](two-bounded-rows-near-the-crossing.md). To check its use, each of the three real solutions is bounded locally in energy by testing with a cutoff times the solution, by the assumed local $L^2$ bound and zero traces. Each is locally bounded in value by the zero-extension mean estimate. The logarithmic circle energy estimate around $y$ supplies a comparison circle on which $u_0$ is positive, using its value on the strict initial part. The measures on the walls inside the circle are dominated by the positive boundary measure of $u_0$ by scalar comparison. In the growth estimate there only $|w-o|\ge|y_n-o|$ for each material point $w$ is needed. The derivative bound before the stop controls the mass on radius-$s$ disks at the moving evaluation point by $O(s)$. Comparison again after subtracting the present value ratio controls the residual wall density by $O(s(1+|\log s|))$ times that positive measure. Subtraction of the derivatives at a fixed earlier point thus gives (7) by summing inverse-distance kernels. These comparisons apply one row at a time. They require no bound for the fourth row. In particular $E_n$ is uniformly small by taking $\eta$ small, tends to zero in $L^1$ along the segment, and has modulus $\eta/u_0^*(y)$ at the stop.

Write $z=x_1+ix_2$ and $v=x_1-ix_2$ as independent variables and use the analytic continuation $\Phi$ of $U_n$ with $\Phi_{zv}=-\Phi/4$. Continue the outer zero $v=v(z)$, initially near $b^2/z$, along the chosen ray and then the segment up to the stop or its first contact with the conjugate inner wall. For the first part the reference vertical derivative at the zero cannot vanish in all three rows. Indeed $Q_b$ there has nonzero, independent real cosine and imaginary sine parts for $|z|>b$, so their span cannot be killed by one real kernel line. At $b$ use the discarded-angle test. The product estimates (9) of [Section 4 of the transition proof](weak-obstacles-at-every-exterior-radius.md) follow from (7) and compact convergence by integration of the mixed equation along the path. The horizontal derivative has added term $E_n PU^*(y)$ on the final segment, while the vertical derivatives and values converge uniformly up to the conjugate inner edge. These are estimates on paths of bounded length with derivative errors tending to zero in the integral. One may use arbitrarily narrow tubes about the individual paths. The compact ray and the final segment meet only at $o$ for sufficiently large $n$: in the limit $p$ is the only possible point of $C$ on the initial ray up to $p$, and a segment directed back along that ray could not end in $C$. If needed the original ray is truncated at $o$.

If the outer zero reaches the stop without passing the inner wall, differentiate $\Phi(z,v(z))=0$ there. Subtract the reference equation, take a subsequence, and use (7) with nonzero limiting modulus for $E_n$. This places $PU^*(y)$ in the complex line of the outer vertical derivative at $y$, impossible by (5) and continuity for $y$ near $p$. This settles $|y|<z_*$, since then the entire limiting path stays strictly within $|z|<z_*$ and the outer zero cannot reach the inner edge. For this last assertion use convexity of the disk on the final segment.

In the remaining case $y=p$ the unit directions $e_n$ tend to the outward radial direction. Rotate so this limiting direction is positive real. If contact occurs before the stop, its location tends to $z_*$, and the limiting inner coordinate is $a$. From contact use the two zeros $(z,v),(I,v)$ as in [Section 5 of the transition proof](weak-obstacles-at-every-exterior-radius.md). For clarity the derivative equation there, with $P_0(U)=\Phi(U,v)-\Phi(c,v)$ for an anchor $c$ in the gap and $\mathcal J_I P_0(U)=\int_c^U(P_0(w)-P_0(I))\,dw$, is
$$
  \partial_U P_0(I) I'
  +\tfrac14\big(\mathcal J_I P_0(z)-\mathcal J_I P_0(I)\big)v'
                   =\partial_U P_0(z).
$$
Here derivatives of the moving coordinates are with respect to $z$. The two reference columns are nonzero multiples of $PQ_a$ and a combination of $PQ_a,PQ_b$ with nonzero outer coefficient. By (5) a two-row minor is nonsingular, and the reference derivative $I'=a^2/b^2$ is positive. Use that minor in place of the signed order-one rows in the linked proof. It stays invertible, also when solving first with $I$ as parameter, for sufficiently small $\eta$. Indeed the reference column for $\partial_U P_0(z)$ is the combination of the other two with first coefficient $a^2/b^2$, and (7) perturbs it by $O(\eta)+o(1)$. Use a simple scalar row for the outer root, which also persists by the same smallness.

The one-sided integration from the inner edge in that proof therefore gives both zeros on a first portion after contact. Its image contains the forward segment since $e_n\to1$ in the rotated coordinates and the derivative of $z$ in $I$ is close to $b^2/a^2$. On the remaining segment the length tends to zero, the derivative deviations are $O(\eta)+o(1)$ by the estimates (14) there, and $I$ stays on the fluid side since its derivative along the segment is close to the strictly outward $a^2/b^2$. There is no fixed continuation distance into the material in this argument. The estimates use bounded integrals over the final segments and the bound on $E_n$, unchanged by the unit factor $e_n$ in the segment derivative. The limiting two columns at the stop are consequently the reference ones. The right side has the additional term $E_n PU^*(p)$ by (7). Subtracting the reference identity forces $PV$ into the complex span of $PQ_a,PQ_b$. This contradicts (5) and proves Theorem 1.

## 4. Passing to the limit when the common material satisfies (3)

Suppose (3) holds. By [the result without clearance](common-material-up-to-the-outer-wall.md) we already have $|d_{1,n}+d_{2,n}|\to0$. Pass to limiting opposite directions and suppose at least one limiting pattern is nonzero. The local bounds, compactness and propagation for both original fields are given by [Sections 1–3 of the capacity proof](vanishing-local-capacity-near-the-crossing.md). In particular there is strong local $L^2$ convergence on a subsequence. Outside the enclosing ball convergence is smooth and gives uniform far-field convergence by the outgoing representation. A real linear combination vanishing on an open gap subannulus in the limit vanishes throughout $|x|>a$ by the common limiting equation and the propagation argument there.

At least three of the four limiting real fields are independent on such a subannulus. Indeed at infinity a relation $\Re(\alpha U_1+\beta U_2)=0$ forces $\beta=-\bar\alpha$ by the two opposite incident phases. On this real two-dimensional plane of coefficients the outgoing combination of the scattered fields must have vanishing real part to give a relation. It would then be incoming as well, hence zero. Two independent such relations would exhaust the plane. Inserting $\alpha=1,i$ shows both scattered fields zero, contrary to the chosen subsequence. This is the rank argument of [the three-row proof](three-real-fields-near-the-crossing.md).

Choose three fixed real combinations independent there. Their Gram matrix on the gap is uniformly bounded below by testing just the compact subannulus. Thus their span satisfies (1) on this subsequence. We need not have global clearance. The proof of [the result without clearance](common-material-up-to-the-outer-wall.md) already gives, in a Hausdorff limit, a first hit of radius $z_*$ outside finitely many angles. Take one of these rays satisfying the finite tests in Section 2. The compact segment crossing the outer wall and ending at any fixed radius before $z_*$ has a clear neighborhood in the limit. The argument of Sections 2–3 uses only this clearance, the gap convergence and the three local bounds. It gives the same contradiction, proving (4).

In this remaining zero-pattern case the limiting total fields are conjugate throughout $|x|>a$ by propagation of their difference after conjugating one, since they agree in the far exterior. In particular the four limiting rows have exactly two independent real members in the gap. The first wave by itself retains both quadratures by the nondecaying incident terms at infinity.

**What worked.** At the transition the two derivative columns and the value already span the entire cosine plane plus one sine direction before projection. Three real observations on the gap preserve this complex independence on all but finitely many rays. This permits the argument to stop at a small change of gradient, before a second crossing of the inner edge needs to be considered.

**What remains.** With just two bounded real rows the two complex derivative columns can span both projected entries. The same subtraction then gives no contradiction. Neither the exactly opposite zero-pattern limit nor configurations far from this annular crossing are excluded by these theorems.

[Checks](check_transition_projection.py) verify the determinant factorization, the bound on exceptional angles and the elementary rank calculation for the limiting pair.

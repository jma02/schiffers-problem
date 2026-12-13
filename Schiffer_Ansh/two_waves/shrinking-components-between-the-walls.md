# Shrinking components between two zero walls

Can we obtain two equal plane-wave patterns by putting many additional small sound-soft components between the two walls of the [four-dimensional circular construction](two-prescribed-annulus.md)? The answer is negative when the extra material shrinks to any finite set of interior points. Its components can have arbitrary shapes, numbers and separations within the shrinking neighborhoods. Neither a first-order expansion of the walls nor a comparison of the sizes of the different perturbations is required.

## 1. The consequence for two waves

Use $k=1$ and the radii $a<b$ at the crossing of the order-one second radial level and the order-twenty first radial level. For $m=1,20$ write

$$
 Z_m=c_mJ_m+s_mY_m,\qquad
 Z_m(a)=Z_m(b)=0,\qquad c_m^2+s_m^2=1 .
$$

Here $Y_m$ is the Bessel function of the second kind, and $c_m,s_m$ are real. In particular $Z_{20}$ has **no zero** on $(a,b)$. The two regular inputs in a ball $B_L$, $L>b^2/a$, are

$$
           p_m^0(r,\theta)=(c_m+i s_m)J_m(r)e^{im\theta}.
\tag{1}
$$

Suppose the smaller central obstacle consists of $K_j$ and additional nonempty material $B_j$. The boundary of $K_j$ tends in $C^2$ as a radial graph to the circle of radius $a$. The larger central obstacle $W_j$ has boundary tending in the same manner to the circle of radius $b$. Assume that

$$
 \overline B_j\subset\bigcup_{\ell=1}^s B(P_\ell,\epsilon_j),
 \qquad a<|P_\ell|<b,\qquad \epsilon_j\longrightarrow0
\tag{2}
$$

for distinct fixed points. Here $B(P,r)$ is a disk. At each $j$ we allow any finite collection of $C^2$ solid components with disjoint closures and connected exterior. The collection need not be uniformly bounded in number.

**Theorem.** Suppose in the smaller configuration the actual regular inputs on $\overline B_L$ tend uniformly to (1). Then for all sufficiently large $j$ the total field for the input tending to $p_{20}^0$ cannot vanish on $\partial W_j$. In particular there is no such sequence matching the two full patterns.

The regular input is the part left after removing the outgoing contribution of the central obstacle. In a physical comparison with a common array outside $\overline B_L$, it includes the plane wave and the field incident on the center from that array, with all repeated scattering included. Equality of the patterns for an incident wave forces the smaller configuration's total field to vanish on $\partial W_j$ by exterior uniqueness. The theorem only needs convergence of the one indicated input. Its assertion also holds for arbitrary local regular inputs with outgoing central corrections.

Equivalently, for any compact subannulus strictly between $a,b$ and any fixed upper bound on the number of extra components, the components cannot all have diameters tending to zero there. Otherwise a subsequence of their centers would give (2). Condition (2) also covers an unbounded number in finitely many shrinking clusters.

The proof uses the following general observation. A loop around the added material changes the continued field by a logarithmic term. As the material shrinks, the vector of these changes points in the direction of the limiting field at that point. A common zero would require this vector to follow the varying direction of the normal derivatives all along a zero arc.

## 2. A test for a general zero arc in the plane

Fix $k>0$. Let the main obstacle $K_j$ converge in $C^2$ boundary charts to $K$, all compactly inside $B_L$. Allow several main components. Suppose $B_j$ satisfies (2) with points now in $G=B_L\setminus\overline K$. Suppose the regular incident fields $p_j$ on $\overline B_L$ converge uniformly to $p$ there. Write $u_j$ for the total field of $K_j\cup B_j$ with input $p_j$, and $u$ for the total field of $K$ with input $p$. The corrections in these definitions are outgoing. Assume the two real functions

$$
                    U=(\Re u,\Im u)^T
$$

are independent on the connected fluid $G$. For a genuine single plane wave on the full exterior this is automatic, by continuation to infinity and the nondecaying incident term.

Use independent coordinates $z=x_1+ix_2$ and $v=x_1-ix_2$ for the complexification of the two real functions separately. Write $U(z,v)$ for this continuation, always specifying paths if there are different determinations. The physical slice has $v=\bar z$. A regular zero arc is an arc on this slice where $u=0$ and the gradient of at least one component is nonzero. Locally its equation in the independent variables is $v=S(z)$, since a real function with nonzero gradient has nonzero $v$ derivative. The arc is real analytic by the implicit function theorem and

$$
                    U(z,S(z))=0,\qquad U_v(z,S(z))\ne0 .
\tag{3}
$$

Here nonzero means the vector is nonzero. The first identity follows by analytic continuation of the two zero traces.

**Proposition.** Start at a point $z_0$ of such an arc, away from the marked points. Suppose that for one $P=P_\ell$ the following hold.

1. The cluster at $P$ is nonempty along the sequence and $u(P)\ne0$ in physical coordinates.
2. The germ $S$ continues along a path in $G$ from $z_0$ to $P$, avoiding all marked points until arrival, and holomorphically across $P$. Its values stay in $\{\bar z:z\in G\}$ and avoid all $\bar P_\ell$, including at arrival.
3. The second condition of (3) holds on the path, including arrival, on the reached continuation of $U$.

Then no sequence of zero arcs of $u_j$ can have points tending to $z_0$. In fact the same conclusion holds for nonisolated zeros tending to $z_0$. The other clusters need not have nonzero limiting field values.

The path conditions are only imposed on the **limiting** field and curve. In particular no extension of any perturbed wall is an assumption. Near a regular zero arc the conditions always allow a point sufficiently near the arc on one side with reflected point on the other side, when it is the only cluster. Indeed $S$ is locally invertible and $S(z)=\bar z$ on the arc. In a local holomorphic parametrization the map $z\mapsto\overline{S(z)}$ is just conjugation of the parameter. The regular zero arc is locally the whole zero set of the selected real component. Thus the proposition also excludes a cluster collapsing to any fixed sufficiently nearby point off the arc in this local situation.

## 3. Size and direction of the boundary sources

Choose disjoint closed disks of a fixed small radius $r$ about the $P_\ell$ inside $G$, missing $\overline K_j$ for large $j$. Let $\nu$ point from each solid into the fluid. On the added boundaries use the two real components of the normal derivative,

$$
 q_j=(\partial_\nu\Re u_j,\partial_\nu\Im u_j)^T,\qquad
 F_{\ell,j}=\int_{\partial B_j\cap B(P_\ell,r)} |q_j|\,ds,\qquad
 F_j=\sum_\ell F_{\ell,j}.
$$

We prove

$$
 F_j\longrightarrow 0,\qquad
 \frac{1}{F_{\ell,j}}\int_{\partial B_j\cap B(P_\ell,r)}q_j\,ds
          \longrightarrow \frac{U(P_\ell)}{|U(P_\ell)|}
\tag{4}
$$

where the second assertion applies to nonempty clusters with $u(P_\ell)\ne0$. Here $U(P_\ell)$ denotes the physical value.

To control $F_j$, take $h(x)=\cos(k(x_1-P_{\ell,1}))$ in each disk, with $r$ so small that $1/2<h\le1$. Then $u_j/h$ satisfies $\operatorname{div}(h^2\nabla(u_j/h))=0$ there in the fluid. Let $e$ solve this real divergence equation with values 1 on the rim and 0 on all the added material in this disk. If $M_j$ is the maximum of $|u_j/h|$ over all rims, comparison in every real unit direction in the two-component space gives

$$
               |q_j|\le M_j h\,\partial_\nu e .
$$

Indeed each projected solution is bounded above by $M_j e$ and both vanish on the added boundary, so the same derivative inequality holds into the fluid. The weighted flux $\int h^2\partial_\nu e$ summed over the added boundaries equals the total weighted Dirichlet energy of $e$, by integration by parts and flux balance. This energy is bounded by testing with the radial function equal to zero up to radius $\epsilon_j$ and $\log(|x-P_\ell|/\epsilon_j)/\log(r/\epsilon_j)$ beyond. Consequently

$$
                 F_j\le \frac{4\pi s}{\log(r/\epsilon_j)} M_j .
\tag{5}
$$

No bound on individual boundary lengths enters this estimate.

Let $\Phi_k(x)=iH_0^{(1)}(k|x|)/4$ and put

$$
 w_j(x)=-\int_{\partial B_j}\Phi_k(x-\xi)
                     (q_{j,1}+i q_{j,2})(\xi)\,ds_\xi .
$$

Writing $S_{K_j}$ for the outgoing correction with trace minus its argument on $\partial K_j$, we have

$$
             u_j=p_j+w_j+S_{K_j}(p_j+w_j).
\tag{6}
$$

For example, extend the total by zero through the added bodies. Its distributional Helmholtz operator there is the surface density $\partial_\nu u_j$. The potential $w_j$ has the same source since $(\Delta+k^2)\Phi_k=-\delta_0$. Removing this term leaves the outgoing correction to $p_j+w_j$ on the main walls. For local inputs apply this argument to the correction extended by $-p_j$ through the added bodies.

The potential and its derivatives on the rims and near $\partial K_j$ are $O(F_j)$ by separation. The outgoing solve on the main walls is uniformly bounded to the rims. One can use the [combined layer argument](two-prescribed-finite-receivers.md), Section 2, on each fixed boundary chart. Pullback gives norm convergence of the operators on continuous densities from the continuous double layer kernel and integrable logarithmic singularity of the single layer, with the interactions between distinct components smooth. Invertibility at the limiting wall gives bounded inverses nearby. Thus $M_j\le C(1+F_j)$ and (5) proves $F_j\to0$. Equation (6) proves uniform convergence to $u$ on each compact fluid subset avoiding the limit points.

For the direction assertion of (4) shrink $r$ after fixing a tolerance $\delta>0$. On the rim at $P=P_\ell$ the values of $(\Re u_j,\Im u_j)^T/h$ are within $\delta$ of $U(P)$ for all sufficiently large $j$, by continuity and the convergence just proved. Compare the difference between that vector field and $U(P)e$ with $\delta e$ in every real unit direction. At the added boundaries this gives

$$
             |q_j-h\,\partial_\nu e\, U(P)|
                       \le \delta h\,\partial_\nu e .
\tag{7}
$$

The integral of $h\partial_\nu e$ is strictly positive for nonempty material by the energy identity. Both the vector integral and the integral of the norm in (4) are therefore determined to relative error tending to zero as $\delta$ decreases. Their ratio is independent of the chosen small rim once $j$ is large. This proves (4). In particular no lower bound on $F_{\ell,j}/F_j$ is needed.

## 4. Following a zero once around an added cluster

Complexify $U_j=(\Re u_j,\Im u_j)^T$ from the physical slice. On any fixed finite chain of coordinate disks along the lifted path in (3) that stays off the marked projections, $U_j$ and its derivatives converge on smaller disks to $U$. Here are details of this use of (6).

* A regular Helmholtz input in $B_L$ continues to $|z|,|v|<L$. To see local uniform convergence, expand on a real circle of radius $R<L$ larger than the desired coordinate moduli, choosing $J_m(kR)\ne0$ for every integer order. For positive order $m$ the extension of $J_m(k|x|)e^{im\theta}$ is
  $$
            (kz/2)^m \sum_{l\ge0}\frac{(-k^2 zv/4)^l}{l!(l+m)!}.
  $$
  For the other sign exchange $z,v$. Division by $J_m(kR)$ costs at most a fixed multiple of $m!(2/(kR))^m$ by its series for large $m$. Thus the continued series converge normally on each smaller product and depend continuously on the circle values.
* For the main walls use the same combined layer densities as in Section 3. For a source at $\xi$ the squared distance becomes $(z-\xi)(v-\bar\xi)$. Continue each logarithm along its coordinate path from the physical determination. On compact paths separated from the sources the kernels and derivatives are uniformly bounded on the chosen lifts, and the main densities converge. For $w_j$ the same assertion with (4) gives an $O(F_j)$ bound. These arguments also apply to the conjugate physical field, so they apply to the two real components separately.

End the path just short of $P$ and take a small positive circle about $P$ inside the final continuation disk. Follow $v=S(z)$ on this circle. Its image is in a disk avoiding all conjugate sources. The limiting field has a single determination here on the reached sheet, since $P$ is in its fluid. The loop encloses precisely the added cluster in the $z$ coordinate for all large $j$.

By (3), one scalar equation at a time, with nonzero $v$ derivative, continues a nearby root $v=S_j(z)$ by the implicit function theorem. To justify the **common** root assertion, suppose nonisolated physical zeros tend to the starting point. In the first disk they lie on this unique nearby scalar root. Substitution into the other component gives a holomorphic function with accumulating zeros, hence zero. On a finite chain of smaller disks covering the path and loop, each chosen scalar root exists and converges to $S$ by uniform convergence and a simple-root contour. When switching components, the previous common root is a root of the next scalar equation on the overlap, so uniqueness identifies them. The other component then vanishes throughout the next disk by the identity theorem. This gives a common root all the way around. On a fixed small disk at the start of the circle denote the roots before and after by $S_j$ and $\widetilde S_j$. Both converge to $S$. They are allowed to differ.

Write $U_j$ for the incoming determination on that disk. The change after the circle is exactly

$$
 \Delta_j(z,v)=\frac{i}{2}
 \int_{\partial B_j\cap B(P,r)}
          J_0\!\left(k\sqrt{(z-\xi)(v-\bar\xi)}\right)
                    q_j(\xi)\,ds_\xi .
\tag{8}
$$

Indeed the logarithmic coefficient of the outgoing kernel in the squared distance is $-J_0/(4\pi)$. Its conjugate physical kernel has the same coefficient. The negative sign of the potential in (6) and a $2\pi i$ increase in the logarithm give (8) for each of the two real components. The remaining kernels and the incident functions have no change on this loop. The Bessel expression is entire in the squared distance by its power series. Equations (4) and (8) therefore give locally uniformly

$$
 \frac{\Delta_j(z,v)}{F_{\ell,j}}
       \ \longrightarrow\ \frac i2 J_0\!\left(k\sqrt{(z-P)(v-\bar P)}\right)
                               \frac{U(P)}{|U(P)|}.
\tag{9}
$$

Subtract the two zero identities. With $t$ a real integration variable this gives

$$
 \begin{aligned}
 0&=(\widetilde S_j-S_j)A_j+\Delta_j(z,\widetilde S_j),\\
 A_j&=\int_0^1 (U_j)_v(z,S_j+t(\widetilde S_j-S_j))\,dt .
 \end{aligned}
$$

Take the determinant with $A_j$ and divide by $F_{\ell,j}>0$. The first term disappears **exactly**, even if the motion of the walls or inputs is much larger than the effect of the added cluster. By (9) and $A_j\to U_v(z,S(z))$ we obtain

$$
                       \det\big(U_v(z,S(z)),U(P)\big)=0 .
\tag{10}
$$

The Bessel factor is nonzero for a sufficiently small circle, since at $z=P$ it is 1. Equation (10) holds on an open disk and hence back along the path to the original arc.

Choose a nonzero real row orthogonal to $U(P)$. Applied to $U$ it gives a real Helmholtz solution with zero value and zero $v$ derivative along the physical arc. Its real gradient there vanishes since $\partial_v=(\partial_{x_1}+i\partial_{x_2})/2$. Thus the solution is zero throughout the connected fluid by Cauchy uniqueness. For example, on the analytic arc the equation determines every higher normal derivative from the zero Cauchy data, and the solution is real analytic. This contradicts the assumed independence and proves the proposition. $\square$

## 5. Verification at the circular pair

For (1) the outgoing addition $-i s_m H_m^{(1)}(r)e^{im\theta}$ gives the exact total field $Z_m(r)e^{im\theta}$ for the inner disk. Take $m=20$. The real and imaginary parts are independent, and the physical field is nonzero throughout the open annulus since this is the first radial level at this order. The zero on the outer circle is simple since $Z_m'(b)\ne0$ by the radial differential equation.

Use $S(z)=b^2/z$. Along the graph the complexified total and the complexification of its physical conjugate have the forms

$$
           Z_m(\sqrt{zv})(z/\sqrt{zv})^m,\qquad
           Z_m(\sqrt{zv})(v/\sqrt{zv})^m ,
$$

with $\sqrt{zv}=b$ along the path. In particular the $v$ derivative of the first at $v=S(z)$ equals $Z_m'(b)(z/b)^m z/(2b)$, which never vanishes there. From the outer circle one can move $z$ in $a<|z|\le b$ to any one of the indicated points, avoiding the others. The second coordinate has $b\le|v|<b^2/a<L$ and misses all conjugate points. These are exactly the access and derivative conditions. Choose a point with a nonempty cluster on a subsequence. The assumed outer zero walls yield nonisolated zeros tending to the starting point. The proposition gives a contradiction and proves the theorem. $\square$

The [small disk check](check_shrinking_components.py) compares (8) with direct continuation of a cylindrical expansion, and samples the limit in (9) for four radii. It uses the regular input $J_2(r)e^{2i\theta}$ and one disk centered at $(2,0)$. This is a check of the source identities only.

**What worked.** The small total flux gives convergence, but convergence alone would permit arbitrarily weak added material. Normalizing by the flux of just one cluster retains its direction. The two determinations at the same horizontal coordinate eliminate the unknown motion of the zero without a rate estimate.

**What remains.** This excludes (2) at the two-wave circular construction. It leaves material that accumulates along a continuum, components approaching either wall, and configurations without the assumed limiting illumination. It gives no contradiction at a cluster where the limiting field vanishes or the reflected path cannot be continued.

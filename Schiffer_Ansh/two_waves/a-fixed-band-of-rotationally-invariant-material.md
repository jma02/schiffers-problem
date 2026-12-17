# A fixed band of rotationally invariant common material

In the plane take $k=1$ by scaling, and use the [order 1 and 20 annulus](two-prescribed-annulus.md) with radii
$$
           a=19.9098813094\ldots,\quad b=26.1975756078\ldots,
                         \quad p=b^2/a=34.4709723309\ldots .
$$
Consider sound-soft configurations $K\cup A$ and $W\cup A$, with closed bounded $C^2$ solids, connected exteriors, $K$ strictly inside $W$ and $A$ disjoint from $W$. The common material $A$ is invariant under rotation through $2\pi/m$ about the origin. No symmetry of $K,W$ is assumed.

**Theorem 1.** There exist $m_0<\infty$ and $\eta>0$ such that if $m\ge m_0$,
$$
 \overline B_{a-\eta}\subset K\subset\overline B_{a+\eta},\quad
 \overline B_{b-\eta}\subset W\subset\overline B_{b+\eta},\quad
             A\subset\{34.4709\le |x|\le34.6\},
$$
then **any one incident direction** distinguishes the configurations by the full complex far field.

**Theorem 2.** Fix any $d>0$. There exist $m_0(d)<\infty$ and $\eta(d)>0$ such that **any two distinct incident directions**, including opposites, distinguish the configurations if $m\ge m_0(d)$, the two central walls are radial graphs within $\eta(d)$ of their respective circles in $C^2$, and
$$
                         A\subset\{b+d\le |x|\le34.6\}.             \tag{1}
$$

The band in Theorem 1 has fixed positive width and in (1) the common material may start well below $p$. There is no assumption on the number, shapes, angular extent or spacing of its components. In exchange, the minimum order of rotation here is qualitative. The [thin layer test](rotating-the-fields-through-a-common-layer.md) has explicit rotation orders but requires the common layer to be close to a single circle.

## 1. A general radial test

For Theorem 1 we prove a criterion for general radii $0<a<b<s<R<T$. Keep the disk inclusions about $a,b$ and require only $s<|x|\le R$ for the common material. Assume that the Dirichlet eigenspace at one on $a<r<b$ has no radial mode. For each angular order $l$ occurring in it put
$$
 Z_l(r)=J_l(a)Y_l(r)-Y_l(a)J_l(r),\qquad
 \tau=\sqrt{1+1/(4s^2)},\qquad
 D(s,T)=\frac1{2s}+\tau\cot(\tau(T-s)).
$$
Assume
$$
 \tau(T-s)<\pi,\qquad Z_l(s)\ne0,\qquad
                 D(s,T)+Z_l'(s)/Z_l(s)>0                          \tag{2}
$$
for every such order. The conclusion of Theorem 1 holds. Material may touch $r=s$ by decreasing $s$ slightly, since the inequalities are strict and the list of orders is finite.

Suppose instead there are matches with $\eta_n\to0$ and $m_n\to\infty$. Rotating the whole configuration fixes the incidence at angle zero. Write $U_n$ for the smaller obstacle's total field and $h_n$ for its $L^2$ norm in $\operatorname{int}W_n\setminus K_n$. This norm is positive by continuation. The field vanishes on both central walls by Rellich's lemma. Decrease $s$ slightly, retaining (2), so there is a fixed free collar of the new circle.

We use two planar estimates already proved in this folder.

* After extraction $U_n/h_n$ converges smoothly near $r=s$ to a radially continued nonzero annular eigenfunction $V$. Indeed the gap restrictions normalized in $L^2$ and extended by zero are bounded in $H^1$ by the energy identity. The disk inclusions and compactness give a unit Dirichlet limit on $a<r<b$. The [planar doubling estimate](planar-doubling-along-fluid-paths.md) for the physical complex fields propagates boundedness from a fixed gap disk to compact subsets of the fluid annulus up to and across $s$. Interior estimates and continuation give the assertion, as in [the thin layer proof, Section 1](a-thin-layer-with-one-opening.md). The angular orders are finite by separation of variables, so the continuation is given by the same $Z_l$.
* The unscaled $U_n$ converge after extraction smoothly on compact subsets of $r>R$ to a plane wave plus an outgoing field. Use [the uniform planar exterior bound, Theorem 2](unrestricted-planar-enclosure.md), followed by the same doubling along paths and interior estimates. Outgoing radial Hankel coefficients of the corrections stay outgoing in the limit by comparison of their Cauchy data on a fixed exterior circle.

Let $M_n$ be the complex average of $U_n$ under the $m_n$ rotations. On the inner circle both $M_n/h_n$ and its radial derivative tend uniformly to zero by the first assertion. Indeed every angular order of $V$ is positive and less than $m_n$ for large $n$. On each outer circle of radius $t>R$, $M_n$ tends uniformly to the angular mean of the second limit,
$$
                         J_0(t)+b_0 H_0^{(1)}(t).
$$
Here $b_0$ is a fixed complex number on the extracted subsequence. This mean cannot vanish on an interval by independence of $J_0,Y_0$. Choose $R<t<T$ where it is nonzero. A fixed real projection $P_n$ of $M_n$ is strictly positive and bounded below on $r=t$ for large $n$.

Choose $X_n$ to be the real or imaginary part of $U_n$ such that its normalized limit $X$ has nonzero trace at $s$. Such a part exists by (2). For a sufficiently large fixed $M$, the two real functions
$$
                       w_{n,\pm}=M P_n\pm X_n
$$
are positive on $r=t$ for large $n$. They solve the Helmholtz equation in the same fluid in $s<r<t$ with zero values on all intervening material by the rotation hypothesis. Their values and radial derivatives divided by $h_n$ on the inner circle converge to those of $\pm X$. There is no assumption about the size of $h_n$.

## 2. Using both signs in the energy inequality

For any real $H^1$ function $f$ on $s<r<t$ with zero trace at $t$,
$$
 \int_{s<r<t}(|\nabla f|^2-f^2)
                     \ge D(s,t)\int_{r=s} f^2\,dS .                \tag{3}
$$
To prove this discard the angular energy and set $u(r)=\sqrt r f(r,\theta)$ along each ray. Integration by parts gives the one-dimensional expression
$$
       \frac{u(s)^2}{2s}+
       \int_s^t\left(|u'|^2-(1+1/(4r^2))u^2\right)\,dr .
$$
Replace the potential by the larger $\tau^2$. At fixed endpoints the resulting integral is minimized by $u(s)\sin(\tau(t-r))/\sin(\tau(t-s))$ since $\tau(t-s)<\pi$. Its value is $\tau\cot(\tau(t-s))u(s)^2$. This proves (3).

Apply (3) to $f_{n,\pm}=(-w_{n,\pm}/h_n)_+$ extended by zero on the common material. Testing the field equation against the negative part gives
$$
   D(s,T)\int_{r=s}f_{n,\pm}^2\,dS
     \le\int_{r=s} f_{n,\pm}\,\partial_r(w_{n,\pm}/h_n)\,dS ,
$$
using $D(s,T)\le D(s,t)$ and the inward radial orientation of the annulus normal at $s$. Add the two inequalities and pass to the limit. Since $(-X)_+-X_+=-X$,
$$
                     \int_{r=s} X\,(D(s,T)X+\partial_r X)\,dS
                                           \le0 .                   \tag{4}
$$
For each angular order $l$ the radial derivative is $Z_l'(s)/Z_l(s)$ times that part of the trace. Orthogonality of the different orders contradicts (4) by (2). Testing the two signs separately and then adding avoids having to know the zeros of the limiting combination.

## 3. Application to the two prescribed waves

The [interval calculation](check_fixed_band_rotation.py), using the certified crossing, gives for $s=34.4709$ and $T=34.6001$
$$
     D(s,T)+Z_l'(s)/Z_l(s)>
         \begin{cases} 7 & l=1,\\ 0.0059 & l=20.\end{cases}
$$
It also verifies the nonzero denominators and the width inequality. These are the only two orders, so the criterion with $R=34.6$ proves Theorem 1.

If Theorem 2 fails, take a sequence of matches with the central graph errors tending to zero and rotation orders tending to infinity. The [early contact lemma, Lemma 2](high-angular-orders-and-arbitrary-surrounding-material.md) applies to the full two-wave equality with (1). Its radial hypothesis at these orders is checked in [the radial calculation](weak-obstacles-at-every-exterior-radius.md). In a Hausdorff limit of the surrounding material, all but at most countably many rays have no first contact below $p$. But a limit point at any radius below $p$ would force the whole circle at that radius to be present by the rotation orders tending to infinity. Equivalently, if material of radius at most $34.4709<p$ persisted, pass to a subsequence with one such point converging and with Hausdorff convergence of the compact sets. Approximating each fixed rotation by rotations through multiples of $2\pi/m_n$ contradicts the lemma. Hence all common material eventually satisfies the lower radius bound in Theorem 1. That theorem contradicts even the first of the two equalities. $\square$

**What worked.** The radial mean of the exterior field cannot vanish on every circle of an open interval. This permits a sign test outside a band of unknown material without first identifying the exterior limit as scattering by a disk. The two directions are used to exclude earlier contacts in Theorem 2.

**Limits.** The argument does not give a numerical minimum rotation order. With the stated $s$, the radial margin for order 20 changes sign as the outer testing radius is increased. Thus the proof does not cover arbitrary outer radii or a surrounding arrangement with no rotation symmetry.

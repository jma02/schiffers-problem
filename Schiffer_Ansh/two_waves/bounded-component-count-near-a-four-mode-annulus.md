# A four-mode annulus with arbitrary surrounding obstacles of bounded count

Work in the plane with sound-soft obstacles. Scale $k$ to 1. Take $0<a<b$ with the following two properties.

* The real Dirichlet eigenspace at 1 on $a<r<b$ consists of the four modes
$$
          Z_p(r)\cos(p\theta),\quad Z_p(r)\sin(p\theta),\quad
          Z_q(r)\cos(q\theta),\quad Z_q(r)\sin(q\theta)             \tag{1}
$$
for positive integers $p<q$, with $Z_j$ nonzero radial solutions of the order $j$ Bessel equation.
* The two radial functions have no common zero for $r>b$.

These properties hold at the [orders 1 and 20 crossing](two-prescribed-annulus.md) by the [no third circle proof](no-third-circle.md), including its integer certificate. In particular the four real modes required by two plane waves really are available.

**Theorem.** Fix any $R>b$ and any positive integer $M$. There is $\eta>0$ with the following property. Suppose the two obstacles are
$$
                     K\cup A,\qquad W\cup A ,
$$
where, using closed solids,
$$
 \begin{aligned}
        \overline B_{a-\eta}&\subset K\subset\overline B_{a+\eta},\\
        \overline B_{b-\eta}&\subset W\subset\overline B_{b+\eta},\\
        A&\subset\overline B_R,\qquad A\cap W=\varnothing .
 \end{aligned}                                                     \tag{2}
$$
Require $C^2$ boundaries and connected exteriors. Assume $K\cup A$ has at most $M$ connected components. Then for **any** two distinct directions chosen in advance the full complex far fields differ for at least one direction.

No uniform gap between $A$ and $W$ is required. The two directions can be arbitrarily close or opposite. There are no assumptions on curvature, diameters, thicknesses of openings, or angular placement of the common material. It can be empty. Only the disk inclusions are used for the convergence of the central walls. In particular an exact matching sequence approaching (1) within a fixed ball would have to use a number of material components tending to infinity on the smaller side.

The key issue is that the measured fields might become arbitrarily small in the gap. After division by their gap norms, they need not have any global energy bound. We first give a boundary argument for such rescaled solutions. It also treats the case in which two different zero walls collapse to the same limiting circle.

## 1. Limits of fluid regions in circle coordinates

Take a sequence of bounded open fluid regions
$$
                  \Omega_n=B_L\setminus D_n,
$$
where the $D_n\subset\overline B_R$, $R<L$, are closed admissible solids with at most $M$ components. Use a subsequence with a fixed number of components and Hausdorff limits of the individual components. Write $D_*$ for the union of these compact limits. Each limit is connected and may be a point. Fix $x_0\in B_L\setminus D_*$ and let $\Omega$ be its connected component there. A compact subset of $\Omega$ eventually lies in $\Omega_n$.

We give details of the change of coordinates. By [Koebe's circle domain theorem for finite connectivity](https://www.math.stonybrook.edu/~bishop/classes/math536.S24/Younsi_KoebeConj_2016.pdf#page=2), take a conformal map
$$
                  \Phi_n:\Omega_n\longrightarrow G_n,\qquad
                \Phi_n(x)=\frac1{x-x_0}+O(x-x_0)
$$
to a domain in the sphere complementary to finitely many round closed disks. The normalization uses a Möbius transformation. The inverse is denoted by $F_n$. The complementary components correspond to the boundary components in physical space. For instance the cluster set of a shrinking connected collar of one boundary circle is connected and contained in the physical boundary, and the inverse correspondence follows by applying the same argument to the physical collars. A point component of the parameter complement is impossible here since $F_n$ would extend through that point and collapse a physical boundary curve to one point.

All these disks stay in a fixed ball in the parameter plane. In fact on a fixed disk about $x_0$, the normalized maps in the reciprocal variable $1/(x-x_0)$ are normalized univalent exterior functions. For a disk of radius $s$ about $x_0$, the area formula applied to $\Phi_n(x_0+s/\zeta)s=\zeta+\sum_{j\ge1}a_{n,j}\zeta^{-j}$ gives $\sum j|a_{n,j}|^2\le1$. This follows by integrating $\bar f\,df/(2i)$ on circles decreasing to the unit circle. The images of $|\zeta|=2$ are thus uniformly bounded and enclose the omitted disks. Pass to limits of all their centers and radii, permitting points and tangencies. Let $G$ be the component containing infinity in the complement of the limiting disks.

After extraction $F_n\to F$ on compact subsets of $G$ and $\Phi_n\to\Phi$ on compact subsets of $\Omega$, giving inverse conformal maps between these two regions. Indeed $F_n$ are bounded by $L$ with $F_n(\infty)=x_0$ and first coefficient 1 in $1/z$. The series bound just proved starts compactness for $\Phi_n$ near $x_0$. Away from that point local bounds on their values and derivatives propagate by the [univalent function distortion theorem](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/conwaycx2.pdf#page=80) through finite chains of disks in $\Omega\setminus\{x_0\}$. The limits are nonconstant and injective by the normalization and Hurwitz's theorem. Each interior image point of a limit has a whole fixed neighborhood in the images for all large $n$, by local inversion on a small circle. The Hausdorff convergences therefore put $F(G)$ in $\Omega$ and $\Phi(\Omega)$ in $G$. Composition gives the assertion.

Except at finitely many points the boundary of $G$ consists locally of arcs of nondegenerate circles, each belonging to one specified limiting disk. There each small closed subarc away from contacts has neighborhoods with just the one corresponding boundary arc for $G_n$. Call the arc a material arc if it corresponds to part of $D_n$, and an outer arc if it corresponds to $\partial B_L$, after passing to fixed labels. We will also distinguish different groups of material components by these labels.

## 2. Bounds and signs at a material arc

Let $u_n$ be real solutions of $(\Delta+1)u_n=0$ in $\Omega_n$ with zero trace on $D_n$, continuous up to the material. Suppose
$$
   u_n\longrightarrow u\ \text{smoothly on compact subsets of }\Omega,
       \qquad
      \sup_{B(x,2r)}|u_n|\le C\sup_{B(x,r)}|u_n|
           \quad\text{if } B(x,4r)\subset\Omega_n.                 \tag{3}
$$
The doubling bound is unchanged by arbitrary nonzero scalar rescaling. It is enough to have it on disks within $B_L$ as indicated.

**Boundary assertion.** On every material arc away from contacts and a further finite set, $u\circ F$ extends continuously by zero. In local coordinates straightening the circular arcs, $u_n\circ F_n$ converge uniformly up to the arc on smaller neighborhoods. Furthermore suppose the limit is positive in the open half of such a neighborhood. Then on a smaller neighborhood the $n$-th solutions are strictly positive throughout the fluid half for large $n$. The analogous assertion holds for negative sign.

Here and below $u_n\circ F_n$ denotes the pullback, allowing the straightening map on its argument. There is no assumption of uniform boundary regularity in physical coordinates. We prove the assertion.

The measures $|F_n'|^2\,dA$ on $G_n$, extended by zero to the sphere, have total mass at most $\pi L^2$, by injectivity. Take a weak limit. Outside finitely many atoms of mass at least a fixed small $\delta>0$ we can choose a neighborhood of each point of a material arc such that its physical image has area at most $2\delta$ for all large $n$. Indeed use a closed neighborhood of sufficiently small limiting mass. We will fix the small constant using only $L$. Straighten the varying circle by local Möbius coordinates mapping the fluid to the upper side, converging smoothly to those for the limiting circle. This gives a fixed upper half-disk $H$ with a slightly larger such chart. Write $f_n$ for $F_n$ in this chart. On $H$ put
$$
           v_n=u_n\circ f_n,\qquad
           -\Delta v_n=q_n v_n,\qquad q_n=|f_n'|^2 .
$$
The diameter has zero data. There is no uniform pointwise upper bound assumed for $q_n$.

**Green estimate.** For any disk or half-disk $U$ inside this chart on the fluid side, including ones with diameter on the boundary, let $G_U$ be its positive Green function for $-\Delta$. Then
$$
 \begin{aligned}
   \sup_{x\in U}\int_U (1+G_U(x,z))q_n(z)\,dA(z)
                     &\le \omega_L(2\delta),\qquad
                   \omega_L(t)\longrightarrow0\quad(t\downarrow0). \tag{4}
 \end{aligned}
$$
In fact the integral after changing variables is over $f_n(U)$ with Green function of that image by conformal invariance. The latter is bounded above by $(2\pi)^{-1}\log(2L/|f_n(x)-y|)$, by comparison with a disk of radius $2L$ centered at $f_n(x)$. The integral of this radially decreasing bound on any set of area $t$ is bounded by its integral on a centered disk of that area. We can take
$$
                  \omega_L(t)=t+\frac{t}{2\pi}
                           \left(\log(2L\sqrt{\pi/t})+\frac12\right).
$$

**Uniform bound.** On smaller half-disks there is a preliminary estimate $|v_n(x+iy)|\le C y^{-P}$ for some fixed $P$. To see this, descend vertically from a fixed interior height by steps that are a sufficiently small fixed fraction of the present height. The distortion theorem and the [one-quarter theorem](https://www.math.stonybrook.edu/~bishop/classes/math536.S24/itd.pdf#page=26) show that a parameter disk of radius $\beta y$ is mapped into a physical disk of radius $2\beta y|f_n'|$ about the image center and contains one of radius $\beta y|f_n'|/4$. The image of the disk of radius $y/2$ contains a disk of radius $y|f_n'|/8$. Choose $\beta$ small. A fixed number of physical doublings then bounds the supremum on a doubled parameter disk by a fixed multiple of that on the original parameter disk. Iterating gives the asserted polynomial cost from the interior bound in (3).

Take a smaller half-disk of radius $r_0$ centered at the point on the diameter under consideration. Put $d(z)=r_0-|z-z_0|$, where $z_0$ is its center. Maximize $d(z)^P|v_n(z)|$, and suppose the maximum is positive, attained at $z$. On the disk of radius $\epsilon d(z)$ about $z$, intersected with the upper half, the supremum of $|v_n|$ is at most
$$
                        H_*=(1-\epsilon)^{-P}|v_n(z)|.
$$
On this intersection take the harmonic function with boundary values $|v_n|$. It is nonnegative, at most $H_*$, and zero on the diameter part. Its zero extension across the diameter is subharmonic. By Green comparison the value of $|v_n(z)|$ is at most the harmonic value there plus $\omega_L(2\delta)H_*$. Estimate (4) holds on the intersection as well by the identical proof. If the height of $z$ is at most $\epsilon d(z)/4$, at least a fixed fraction, say $1/8$, of the averaging disk is below the diameter. Hence
$$
                    |v_n(z)|\le(7/8+\omega_L(2\delta))H_* .
$$
Choose $\delta$ sufficiently small, then $\epsilon$ sufficiently small. This is impossible. At greater height the preliminary power bound controls the weighted maximum. This proves a uniform bound on smaller neighborhoods.

At a point of the diameter free of **any** atom, the area estimate on shrinking half-disks tends uniformly to zero in the limit superior in $n$. The harmonic comparison with zero diameter and bounded semicircle values, plus (4), now gives continuity to zero for the limit and convergence to zero along points approaching this diameter point. To obtain the assertion outside just a finite set, one can also argue directly with the fixed small constant in (4). On the concentric half-disk of radius $\tau r$ inside a half-disk of radius $r$, harmonic measure of its semicircle is at most $C\tau$ by odd reflection. Thus the supremum drops by a factor at most $C\tau+\omega_L(2\delta)<1/2$ for a fixed small $\tau$. Iteration gives uniform convergence to zero at the diameter locally, and (3) gives the rest.

**Preservation of sign.** For a positive harmonic function $T$ on a half-disk $U$ we use
$$
       G_U(x,z)\frac{T(z)}{T(x)}\le C_0(1+G_U(x,z)).               \tag{5}
$$
Map conformally to the unit disk with $x$ at the origin. At image radius $r$ of $z$, the Green function is $\log(1/r)/(2\pi)$ and the harmonic ratio is at most $(1+r)/(1-r)$ by the Poisson formula. For $r\le1/2$ the ratio is at most 3. For $r>1/2$ use $\log(1/r)\le(1-r)/r$. This proves (5) with $C_0=3$.

Take a fixed small half-disk in the neighborhood of uniform convergence where the limiting solution is positive inside. Let $H_n$ be the harmonic extension of the boundary values of $v_n$, and $T_n$ that of their absolute values. On a smaller concentric half-disk $H_n\ge T_n/2$ for large $n$. Indeed the negative parts of the semicircle data tend uniformly to zero and a compact middle subarc has a uniform positive lower bound. The harmonic measure of this subarc is bounded below by a positive constant times height in the smaller half-disk by the Hopf lemma and compactness, and that of the full semicircle is bounded above by a constant times height.

Let $\mathcal G_n$ be the integral operator with kernel $G_U(x,z)q_n(z)$. Equations (4) and (5) give
$$
             \|\mathcal G_n\|_{\infty\to\infty}\le\omega_L(2\delta),
                       \qquad \mathcal G_n T_n\le T_n/4
$$
by choosing $3\omega_L(2\delta)<1/4$. The representation $v_n=H_n+\mathcal G_n v_n$ follows from the Dirichlet equation. One can also obtain the representation and the preceding Green comparisons by exhaustion of the open subdomain, since each fixed $v_n$ is bounded and continuous up to the relevant arcs, and (4) gives domination. The convergent series for this equation gives $|v_n-H_n|\le T_n\sum_{j\ge1}4^{-j}=T_n/3$. Thus $v_n>0$ on the smaller open half-disk. This proves the boundary assertion.

## 3. Two consequences in physical space

First suppose $f$ is a smooth real function compactly supported in $B_L$ which on $\Omega$ is a smooth cutoff times $u$. Then
$$
                               f|_\Omega\in H^1_0(\Omega).          \tag{6}
$$
Indeed $f\circ F$ is bounded and has finite Dirichlet energy on $G$ in the spherical metric, by conformal invariance. On the regular material arcs its trace is zero by Section 2. On a regular outer arc $f\circ F_n$ has zero trace by its support, and the energy bound and interior convergence in the straightened coordinates pass that trace to $f\circ F$ by weak $H^1$ convergence. In this last step the composition uses the given smooth physical $f$, not the varying solutions.

The remaining finitely many points can be cut out at arbitrarily small energy cost. Use a cutoff increasing linearly in the logarithm of distance between radii $\epsilon^2$ and $\epsilon$. Its squared gradient has integral $O(1/|\log\epsilon|)$, and $f\circ F$ is bounded. After cutting out those points only smooth arcs with zero trace remain, so usual zero-trace approximation on smooth charts gives compactly supported approximants in $G$. They can be kept uniformly bounded by truncation and smoothing. Pulling these back to $\Omega$ preserves the Dirichlet seminorm, and gives $L^2$ convergence along a subsequence by bounded convergence, proving (6).

Second, if $f$ in (6) is nonzero at a point of $\partial\Omega$, the part of the complement of $\Omega$ on the sphere containing that point must be a singleton. More precisely, **no nontrivial connected compact subset of the complement can contain that point**. To see this choose a small disk centered at the point where $|f|$ is bounded below. Every sufficiently small concentric circle meets $\Omega$ by openness, connectedness and approach to the center. A nontrivial connected compact set through the center also meets all these circles. Take the zero extension of (6) and approximate it by smooth functions compactly supported in $\Omega$. On almost every one of these circles a subsequence converges in $H^1$ of the circle, hence uniformly, by integrating in polar coordinates on closed radial intervals away from zero. The continuous limit on the circle is zero at the complement and agrees with $f$ on the fluid arcs. This contradicts the lower bound at an endpoint of a fluid arc.

In particular, if the limiting solution has a smooth continuation near a physical boundary point, it vanishes there whenever the local cutoff in (6) can be used and the complementary component is not a singleton. In the applications the continued function is explicit on the whole relevant annulus.

## 4. The four fields, even for varying pairs of directions

Argue against the theorem by taking $\eta_n\to0$ in (2) and two distinct matching directions $d_{1,n},d_{2,n}$ for each $n$. Take convergent subsequences of the directions and of the solid components of $D_n=K_n\cup A_n$. We choose $L$ sufficiently large to include a fixed far exterior annulus around $\overline B_R$. We apply Sections 1–3 first from this exterior, then from the gap, with different base points.

Use total fields for $D_n$. For distinct limiting directions take the two fields themselves. If the directions converge to the same direction, take the first field and the difference of the second and first divided by their signed angular separation tending to zero. These operations use only the prescribed pair. We explain why the scattered parts have subsequences converging smoothly on compact sets outside a fixed large disk to outgoing solutions, also for these divided differences.

For the original fields this follows from [the uniform exterior bound](unrestricted-planar-enclosure.md). For the differences one can argue by reciprocity. In the outgoing angular expansion the coefficients at angular order $m$ are bounded uniformly in the obstacle and the incident angle by
$$
                 C B^{|m|}/|m|!
$$
for constants depending on $R$. Indeed divide the uniform bound for the trace coefficients on a fixed enclosing circle by $|H_{|m|}^{(1)}|$ there and use the [fixed-argument large-order estimate](https://dlmf.nist.gov/10.19), enlarging $B$ to absorb a polynomial factor. Up to a fixed modulus factor these are the angular Fourier coefficients of the far field. Sound-soft reciprocity, $u^\infty(\hat x,d)=u^\infty(-d,-\hat x)$, gives the same bound with the roles of the two angles exchanged. To see reciprocity directly, the Green formula writes the far field as a constant times the boundary pairing of the incident plane from $-\hat x$ with the normal derivative of the total field from $d$. This pairing is symmetric in the two incident directions by Green’s identity for the two entire plane waves inside the solid and for their two outgoing corrections outside, whose bracket at infinity is zero. Thus the double Fourier coefficient at $(m,l)$ is bounded by the smaller of the two bounds for $m,l$. Summing with weight $|l|$ first up to $|l|\le |m|$ and then over the factorial tail costs at most a factor $C(1+|m|)^2$ times the $m$ bound. This gives the required bound for divided differences by the mean value formula. The outgoing series consequently converges uniformly on compact annuli of sufficiently large inner radius with uniformly summable tails, by the same Hankel estimate. Extract coefficient limits and apply interior estimates. The limits are outgoing by angular separation on the exterior of any such circle, or by the outgoing Dirichlet representation there.

The four limiting real fields on this far exterior are linearly independent. For nonparallel limiting directions this follows from the independent incident exponentials and decay of the corrections. For coinciding limiting directions the two limiting incident fields are
$$
               e^{id\cdot x},\qquad i(d^\perp\cdot x)e^{id\cdot x}.
$$
No nonzero real combination of their quadratures decays at infinity, by varying the transverse coordinate with incident phase fixed, then varying that phase.

For opposite limiting directions, any real dependence must cancel the standing incident part. It would give a nonzero real standing incident wave $P(x)=A\cos(d\cdot x)+B\sin(d\cdot x)$ whose complex outgoing correction in the limit is purely real, after a constant phase adjustment. A real outgoing solution vanishes by Rellich's lemma. In more detail a dependence is the vanishing of the real part of a complex combination. Its incident sum must be purely imaginary, so multiplication by $-i$ gives the stated real standing incident wave and a real correction. The incident sum is nonzero as a complex function, by independence of the two signed exponentials. Taking real parts after this adjustment gives a sequence of real solutions tending to $P$ on the far exterior. The [sequential doubling result](planar-doubling-along-fluid-paths.md), Sections 1–2, applies to this sequence since the far limit is nonzero. Its Section 4 continues the convergence through the component of $B_L\setminus D_*$ adjoining $\partial B_L$, by finite chains and uniqueness. Hence (6) holds there for any smooth cutoff of $P$ supported in $B_L$.

This is impossible. The limit $D_*$ contains $\overline B_a$. In coordinates along and perpendicular to $d$, take the lines with first coordinate in $(-a,a)$. Each line from above has a last material point before it goes to the far exterior, of radius at most $R$. The cutoff can equal one on $\overline B_R$. Approximation in (6) restricted to almost every such line, as in Section 3, forces $P$ to vanish there. It cannot vanish for almost every first coordinate in an interval. This proves independence.

Consequently **any** sequence of real linear combinations with unit coefficient vectors in the chosen four fields has, after extraction, a nonzero far exterior limit. The sequential doubling estimate applies, and its conclusion is unchanged by any subsequent nonzero scalar normalization. In particular it applies to rows orthonormalized on the gap even if the coefficients of those rows become unbounded.

## 5. The component reached from the gap

Take four real combinations $u_{1,n},\ldots,u_{4,n}$ orthonormal on $\operatorname{int}W_n\setminus K_n$. Independence for each $n$ follows by unique continuation and the [four real fields argument](two-prescribed-eigenspaces.md), since the change of incident basis at coalescing directions is invertible for each $n$. These fields are those of the **smaller** configuration. By Rellich's lemma and zero boundary data for the larger one they vanish on all of $\partial W_n$, since the exterior of $W_n\cup A_n$ is connected. They also vanish on the native walls. Their gap restrictions extended by zero have unit $L^2$ norm and unit squared gradient norm by the equation. Passing to strong $L^2$ limits gives four orthonormal Dirichlet modes on $a<r<b$. Indeed the limits are zero off the closed annulus by (2), belong to $H^1_0$ of its interior by the smooth limiting boundary and solve the equation inside by interior convergence. Thus they form a basis of (1).

Now use a point $x_0$ with $a<|x_0|<b$ in Section 1. The region $\Omega$ contains the whole open annulus and lies in $|x|>a$. By (3) and finite disk chains the convergence extends smoothly to every compact subset of $\Omega$, where the limits are exactly the radial continuations of the four modes in the chosen basis. Indeed those expressions are single valued on $r>0$ and continuation is unique.

The region $\Omega$ cannot reach the far exterior. If it did, a fixed fluid path from a far exterior disk to the gap would persist for all large $n$. The first unnormalized physical wave would be bounded on compact subsets of the gap by doubling from that exterior disk, applied to its two real parts. Its gap norm would then be bounded as well, by expansion in our orthonormal basis, since the Gram matrix on a fixed interior subannulus tends to a positive definite matrix. Its far exterior limit would be a combination of the continued modes (1). These decay at infinity by the [fixed-order Bessel asymptotics](https://dlmf.nist.gov/10.17). The far exterior limit has a nondecaying plane wave plus an outgoing correction. Equality on even a far annulus extends to all greater radii by uniqueness of continuation, a contradiction.

It follows that every point of $\partial\Omega$ belongs to $D_*$. Except for finitely many singleton components, at each such point all four limiting fields vanish by Section 3. We can use any cutoff supported in $0<|x|<L$ multiplying their explicit formulas. By (1) and the absence of a third common zero, there are only finitely many boundary points with radius greater than $b$. In fact
$$
                            \Omega=\{a<|x|<b\}.                    \tag{7}
$$
Otherwise $\Omega$ meets $b<|x|<L$. This last annulus with the finitely many boundary points removed is connected, so $\Omega$ would reach the far exterior. This proves (7). The argument so far has not excluded an enclosing wall of common material collapsing precisely to $r=b$.

## 6. Two zero walls cannot collapse there

Use $F:G\to\Omega$ of Section 1 with (7). There exists a regular open boundary arc of $G$ mapping to $|x|=b$. To see this, the cluster set at each regular point is connected by using small half-disk neighborhoods. It lies in the boundary of (7) by continuity of the inverse in the interior. Thus $|F|$ tends to $a$ or to $b$, locally constantly in the choice of circle, since these circles are disjoint. If only $a$ occurred, the bounded harmonic function $\log(|F|/a)$ would have zero trace on all regular arcs. It has finite Dirichlet energy by conformal invariance. The point cutoffs of Section 3 put it in $H^1_0(G)$, so testing its equation gives zero gradient, impossible. The trace assertion here also follows from the continuous local boundary limit of the modulus. In particular the possibility that no regular arcs exist is excluded by the same energy argument or by the conformal equivalence to the annulus.

On an arc mapping to the larger circle, $\log(|F|/b)$ extends harmonically by odd reflection. Taking a local harmonic conjugate extends $F$ holomorphically through the arc, with nonzero derivative after shrinking the arc, since $F$ is nonconstant. This arc must correspond to components of **$A_n$**. Indeed take a fixed smooth radial cutoff equal to one near $b$ and zero near $a$ and $L$. If the arc corresponded to a component of $K_n$ or to the artificial outer boundary, the cutoff composed with $F_n$ would have zero trace there, and so would its limit by the energy and trace argument of Section 3. Its limiting trace is one.

Choose a point on this arc avoiding the exceptional finite set of Section 2. At its physical image at least one real limiting mode has nonzero radial derivative. This follows from the basis (1) and simplicity of the radial zeros. Choose its sign positive just inside the circle. The pullback of this mode is positive throughout a sufficiently small upper half-disk, since it vanishes along the diameter with strictly positive inward derivative. The sign assertion of Section 2 makes its approximants strictly positive on a smaller half-disk for large $n$.

Take a fixed interior point of that smaller half-disk. Its $F_n$ image lies in $\operatorname{int}W_n$ for large $n$, by convergence and (7). Follow a segment inside the half-disk to the diameter. For each fixed $n$ its images approach the component of $A_n$ corresponding to the diameter. This component is disjoint from $W_n$ with positive distance for that $n$. Consequently the path crosses $\partial W_n$ at an interior parameter point. All four fields are zero there, contrary to strict positivity. This proves the theorem.

**What worked.** The finite number of components gives circle coordinates with only finitely many exceptional boundary contacts. Formula (4) controls the transformed equation by the area of its physical image, even when derivatives of the conformal map are unbounded in the sequence. Formula (5) preserves a strict sign all the way to the wall. Merely passing the zero trace to the limit would have left the possibility of two walls approaching $r=b$.

**What remains.** The proof gives no uniform tolerance as the number of surrounding components or their enclosing radius grows. The reference gap has four specified radial modes and no common third zero. Neither condition is known to follow from a general match. The [checks](check_circle_domain_limits.py) test the Green bounds, the angular tail estimate and the sign comparison. The [independent radial certificate](check_no_third_circle.py) checks the property used in (7) for orders 1 and 20.

# Two nonparallel prescribed waves identify every finite planar disk array

**Theorem.** Let $D$ be the union of any finite positive number of pairwise disjoint closed disks in the plane. Let $D'$ be an arbitrary bounded sound-soft solid with $C^2$ boundary and connected exterior. At any $k>0$ and for **any two prescribed directions** $d_1,d_2\in S^1$ with $d_1\ne\pm d_2$,

$$
 u_D^\infty(\hat x,d_i)=u_{D'}^\infty(\hat x,d_i)
   \quad\text{for every }\hat x\in S^1,\quad i=1,2
            \quad\Longrightarrow\quad D'=D .
$$

No conditions on the centers, radii or phases are needed. The other obstacle need not be a disk array or have analytic boundary.

The [previous comparison for many disks](arbitrary-disk-count-algebraic-exceptions.md) left exceptional algebraic conditions on the disks. Here we avoid deciding which pairs of long reflection lists satisfy those conditions. First we force the continued zero curve to project into a **compact analytic curve** on a product of two surfaces. That permits a choice of continuation where one list is empty. The comparison with the empty list has no exceptional configurations.

We use the [two-disk estimates](two-disks-against-arbitrary-competitors.md), Sections 1–4, and an auxiliary-function argument suggested by the [polynomial level proof](all-regular-polynomial-lemniscates.md). We include the estimates needed for arbitrary arrays and state explicitly where two directions are used. The [one disk case](../scratchpad/soft-disk-angular-fibers.md) needs only one wave. From now on there are $n\ge2$ disks.

## 1. The two punctures of the doubled exterior

Let $Y$ be obtained by gluing the original exterior and its conjugate along the $n$ disk circles. The complex coordinate changes from the first plane to the second and back at a circle of center $c_i$ and radius $a_i$ are

$$
       z\mapsto \bar c_i+\frac{a_i^2}{z-c_i},
            \qquad w\mapsto c_i+\frac{a_i^2}{w-\bar c_i}.
 \tag{1}
$$

With the two infinities $p_z,p_w$ included, $Y$ is a compact Riemann surface of genus $g=n-1$ by doubling the sphere with $n$ disks removed. Write $Y^o=Y\setminus\{p_z,p_w\}$. Use the reciprocal of the original exterior coordinate as the local parameter at each of these points, namely $1/T$ in its own plane.

The reflected planar domain $X_z$ is the original exterior joined to its images under all reduced lists of the disk inversions, with the images of infinity removed. Define $X_w$ analogously starting in the conjugate plane. We call the regions tiles and their common circles seams. Neighboring tiles meet along one seam. Each physical inversion contracts every different closed disk by a fixed factor less than one, uniformly over the finite array. Hence nested disks shrink geometrically and seams are locally finite away from the infinite limiting lists. Unfolding each tile back to the original or conjugate exterior gives coverings $X_z,X_w\to Y^o$ by (1). Each has a distinguished original tile, the one in the actual plane of that coordinate. An end of any tile is an inverse image of one of the punctures. In the original tile of $X_z$ it is $p_z$, and in that of $X_w$ it is $p_w$.

If a point at an end unfolds to $T$, its actual coordinate is given by successive maps (1) on $T$ in the appropriate order. Use reduced lists in order of application starting at $T$. The empty list gives $T$ itself. All nonempty lists give bounded actual coordinates. For successive values $X_i(T)$ on a reduced list of length $j$ write

$$
   X_0(T)=T,\qquad X_i(T)=u_i+v_i/T+O(T^{-2})\quad (i\ge1).
$$

Here $u_1$ is the center in the target coordinate of the first map, $v_1$ its squared radius, and at each later step $v_{i+1}=f_{i+1}'(u_i)v_i$ for the next map $f_{i+1}$ in (1). In particular

$$
 0<|v_{i+1}|<|v_i|,\qquad
 |X_i'(T)|\le C\rho^{i-1}|T|^{-2}\quad(i\ge1),\qquad 0<\rho<1 .
 \tag{2}
$$

The latter estimate is uniform over the lists by the contraction on other disks. For large $|T|$ the first inversion already maps inside its original disk.

For a base in the physical exterior use a point $b$ on the real line far from all disks. Let $U$ range over the two complexified total fields and their physical conjugates. In independent physical coordinates $z,w$ they satisfy

$$
 U_{zw}=-p U,\quad p=k^2/4,\qquad
 U^{\rm inc}=e^{\alpha z+\beta w},\quad
 (\alpha,\beta)=\pm(ik\bar d/2,ikd/2).
$$

We regard the directions as complex unit numbers. The signs are common. The fields continue to the product of the universal covers of $X_z,X_w$, hence to the product of disk covers of $Y^o$. Here is the construction. Write $F(z)=U(z,b)$, $G(w)=U(b,w)$ and $J(u,v)=\sum_{h\ge0}(-puv)^h/(h!)^2$. Use

$$
 \begin{aligned}
 U(z,w)={}&F(z)+G(w)-U(b,b)J(z-b,w-b)\\
 &+\int_b^z J_u(z-s,w-b)F(s)\,ds
   +\int_b^w J_v(z-b,w-s)G(s)\,ds .
 \end{aligned}
 \tag{3}
$$

The formula follows by differentiation and the two traces. The original traces come from Green representation on contours slightly within the circles, available by analytic boundary regularity. For a path crossing a first circle, use the conjugate physical path for the opposite trace up to the crossing, then apply (1) to the remaining path. That path has one fewer crossing. On the paired paths (3) has zero left side by continuation of the initial circle identity. It is a Volterra equation of the second kind for the requested trace, with leading coefficient one and locally bounded kernels. The factorial estimate for ordered integration and solution on a short final chart give continuation by induction on crossings. This works across each seam, including tangential contacts by the analytic charts. See also the [array construction](../scratchpad/disk-array-schottky.md).

## 2. Close agreement of the unfolded coordinates

We use the following consequence of the two-wave estimates. On each disk cover project a point to $Y^o$. At one of its ends measure its size by $|T|$ in that exterior coordinate, and use a fixed bounded size off the ends. Use access paths to the chosen lifts with compact prefixes of summed length $\ell$ in the unfolded metric and total seam count $N$, followed near the ends by radial segments. Put $M=2+\ell+N$.

**Comparison.** Suppose a point on a joint complex zero curve has larger endpoint size $R>C M^C$, with a sufficiently large fixed constant. Suppose also that at least one coordinate is on an end with nonempty list. Then both projections are near the **same** puncture of $Y$, with large coordinates $T,S$ satisfying

$$
              |T|\asymp |S|\asymp R,\qquad |T-S|\le C .
 \tag{4}
$$

In particular the difference of their local parameters on $Y$ is $O(R^{-2})$. All constants are independent of the lifts.

We give the details of the uniformity. In a starting plane let the coefficients of the incident exponential in order be $A,B$, either $\alpha,\beta$ or $\beta,\alpha$, so $AB=-p$. For $T=t e^{i\theta}$ the compact histories have cost at most $e^{C M^C}$. Indeed on the original tile the bounded-contour representation grows at most linearly in prefix length from the logarithmic periods of the Hankel kernel, and on a terminal ray its scattered trace is bounded by $C(1+\ell)e^{C\sqrt t}$ by the Hankel series. On compact prefixes all intermediate lengths are $O(1+\ell)$ by (2) and the original tile bounds. Each crossing costs at most $C(1+\ell)e^{C(1+\ell)}$ by Gronwall in (3). The terminal operators for consecutive coordinates $x(t),y(t)$ are

$$
     L_{xy}f(t)=f(t)+\int_{t_0}^t
               J_u(x(t)-x(s),y(t)-b)x'(s)f(s)\,ds .
$$

The equation between trace occurrences is $L_{xy} f_x+L_{yx}f_y=H$, with $|H|\le e^{C M^C+C\sqrt t}$ from the compact histories since at most one coordinate is large.

Sections 2–3 of the [two-disk proof](two-disks-against-arbitrary-competitors.md) use the following operator bounds. They hold for any number of disks. In the norms $\sup t^m e^{-\gamma t}|f(t)|$, $m=0,1$, $\epsilon\le\gamma\le k/2$, the operators and inverses are uniformly bounded for a sufficiently large fixed cutoff. For bounded $x$ the integral kernel is at most $C t s^{-2}e^{C\sqrt{(t-s)/s}}$. Its weighted integral costs $O_\epsilon(1/t)$ by splitting at $t/2$. For large $x=T$ replace $y(t)-b$ by $y(\infty)-b$. The operator becomes the identity plus the convolution given by $e^{i\theta}J_u(e^{i\theta}v,y(\infty)-b)$. Its inverse just changes the sign of the second argument, by the series. The replacement error kernel has bound $C t^{-1}(1+t-s)^C e^{C\sqrt{t-s}}$. Both errors are bounded from the norm with $m=0$ to that with $m=1$ and small on either norm, giving the inverse bounds too.

The total effect of the histories and the original scattered trace is therefore at most $e^{C_\epsilon M^{C_\epsilon}+\epsilon t}$. For the incident part each retracing in the list cancels exactly in the homogeneous transfers $-L_{yx}^{-1}L_{xy}$, since the coordinate two steps later is identical. In the reduced list just the first step transfers a large coordinate to a bounded one. On a growing sector $\Re(A T)\ge\delta t$ the convolution multiplier there is $e^{B(u_1-b)}$ by integrating against $e^{A T}$, with the missing tail bounded in the $m=1$ norm at rate $\Re(A e^{i\theta})$. Subsequent bounded-coordinate transfer errors carry the summable factor $\rho^{i-1}$ from (2). Thus the leading trace for a nonempty list is

$$
                (-1)^j e^{A T+B u_1}(1+O_\delta(1/t))
$$

apart from the history bound. The constant in $O_\delta$ is independent of the length since the product of the norm bounds for the reduced tail is at most $\prod_{i\ge1}(1+C_\delta\rho^{i-1})$. The empty list retains the original incident exponential exactly in the homogeneous calculation. In particular for two fixed paths with the same reduced list, compared on a common ray at the same cutoff, the homogeneous terms agree. Their trace difference is $O_\epsilon(e^{\epsilon t})$ for every $\epsilon>0$, since the remaining terms are precisely histories and scattered terms. Changing the cutoff to accommodate a smaller $\epsilon$ adds only a fixed compact portion to each path. For arbitrary angles the entire trace has upper bound $e^{C_\epsilon M^{C_\epsilon}+\max(\epsilon t,\Re(A T))}$.

At a pair with at least one actual coordinate bounded at an end, insert these estimates in (3). The compact parts cost $e^{C M^C+C\sqrt R}$. If a bounded-side trace grows at rate $\Re(A T)\ge\delta R$, its terminal integral is relatively $O_\delta(1/R)$ up to the history error, since the kernel bound is $C R s^{-2} e^{C\sqrt{R(1/s-1/t)}}$ and the exponential weight on the last half is $e^{-\delta(t-s)}$. The first half is exponentially smaller. For an empty list subtract the exact incident solution in (3), leaving a small error from the large trace. The other trace has only a bounded incident part on its finite terminal coordinates. Accordingly the leading large contribution on an empty side is the full incident term, with its bounded opposite argument replaced by the limiting value when the other unfolded radius is comparable to $R$.

Choose the signed field maximizing the two real growth rates, using only available rays. The maximum is at least $\delta_* R$ for fixed $\delta_*>0$ by nonparallelism. The other coordinate must have a ray and its rate for that field must be at least $\delta_* R/2$. Otherwise the growing contribution dominates by the preceding estimates, choosing $\epsilon$ small and then the threshold large. In particular the moduli are comparable. The leading terms are $a_1 e^{A T}$ and $a_2 e^{A'S}$ with both constants and inverses uniformly bounded. Here $A'$ is the first coefficient in the second starting plane for this field. Both relative errors are $O(1/R)$.

For clarity we recall the passage from this one point $(T_*,S_*)$ to the other direction. Choose $C_1$ with $a_2 e^{A'C_1}=-a_1$ and $S_*=(A/A')T_*+C_1+O(1/R)$. We have $|C_1|\le C R$ and $|\Re(A'C_1)|\le C$. In a narrow sector about $T=T_*+x/A$, $x\ge0$, starting just behind $T_*$, take a fixed small tube about $S=(A/A')T+C_1$. Both real rates stay above a positive multiple of $R+x$ and moduli stay comparable to $R+x$. Rotate at the cutoff through bounded angles, preserving the sheets and adding bounded path lengths. After division by $a_1 e^{A T}$ the scalar equation is $1-e^{A'(S-(A/A')T-C_1)}+O(1/(R+x))=0$. Rouché on a fixed small circle in $S$ gives a simple root graph passing through the given point. It contains the joint germ and the other identities continue on it.

On this graph at infinity the other incident direction must give the same slope $A/A'$. Otherwise on a ray one signed real growth rate is strictly larger and positive, impossible by the growth estimates. Opposite starting planes would now require parallel directions. Thus the starting planes agree, which means that the two projections tend to the same puncture. The slope is one. On a smaller sector take a growing sign for each wave. The two leading relations imply $|\Re(A C_1)|\le C$ for two independent real forms, so $|C_1|\le C$ uniformly. Substitution at the initial point gives (4).

## 3. Heights of the punctures on a common zero curve

Suppose the fields vanish on a regular real analytic arc off the original circles on a determination reached along a physical path. This includes continuations into an open first reflected tile. Their physical conjugates vanish there too. Complexify the arc in the product of the universal covers, take an irreducible component of the common zero locus containing a germ of the arc, normalize and pass to the universal cover of this normalization. Both projections are nonconstant and take values in disks, so the parameter surface is a disk as well. Here we use uniformization, since $Y^o$ has negative Euler characteristic. Choose an ordinary point on the arc as the parameter origin.

Write $\xi_1,\xi_2$ for the two holomorphic projections to disk covers based at the chosen trace origins, $x_1=x,x_2=y$ for their images in $Y^o$, and set

$$
     D_i=\log\frac1{1-|\xi_i|^2},\qquad D_*=D_1+D_2,\qquad
     \mathcal M(r)=\langle D_*\rangle_r ,
$$

where brackets denote normalized means on the parameter circle of radius $r$. Write $h_z,h_w$ for nonnegative smooth functions on $Y^o$ equal to $\log|T|$ near the respective punctures and zero off disjoint end charts. Write $o_i$ for the part of $h_z(x_i)+h_w(x_i)$ on the **original tile only** of the corresponding $X_z$ or $X_w$, taking it to be zero on all other tiles. Let $\mathcal A$ be the area of $Y^o$ in its complete hyperbolic metric of curvature $-1$. We claim that as $r\uparrow1$,

$$
 \begin{aligned}
   \mathcal M(r)&\longrightarrow\infty,\\
   \langle h_e(x_i)\rangle_r
        &= (2\pi/\mathcal A)\langle D_i\rangle_r
                    +o(\mathcal M(r))\qquad(e=z,w),\\
   \langle o_i\rangle_r&=o(\mathcal M(r)),\\
   \langle\log M\rangle_r&=o(\mathcal M(r))
 \end{aligned}
 \tag{5}
$$

for suitable access paths in Section 2. The third line lets us discard the region where the two actual coordinates are simultaneously large.

Both disk projections have radial limits almost everywhere by Fatou's theorem for bounded holomorphic functions. They cannot both have interior limits on a radius. Otherwise the image path converges in the closed analytic curve, and in the normalization by local properness, finite fibers and connectedness of the cluster set of the tail. A sufficiently short final chart is evenly covered by the parameter disk, which would give a limit interior to that disk. Fatou's inequality gives the first line. These are boundary integrals on the parameter disk for a fixed obstacle and fixed directions.

Here are details of the second line, also valid on any connected finite unbranched cover with the corresponding area and any one selected puncture. In a suitable local parameter $q$ the cusp metric is $|dq|/(|q|\log(1/|q|))$. Indeed small peripheral circles have length tending to zero by Schwarz–Pick on a punctured coordinate disk. Their nontrivial deck transformation is thus parabolic, the cyclic cover is a punctured disk, and the lift of a small end to it has a simple zero at the puncture by winding number one. Thus $\log(1/|q|)$ differs from the local height by a bounded amount.

On the surface of area $\mathcal A$ construct a smooth function $f$ with $\Delta_{\rm hyp} f=1$, using the sign $\partial_{11}+\partial_{22}$ in Euclidean coordinates. Start with $-\log\log(1/|q|)$ at each end and add $(\mathcal A/2\pi)\log(1/|q|)$ at the selected end only. Each expression has the required Laplacian there. Cut off smoothly and solve for a correction on the compactification. Indeed the remaining right side converted to any smooth metric is smooth, supported away from the ends and has integral zero. The outward flux of the logarithmic term tends to $\mathcal A$ and those of the log-log terms tend to zero. Compact Poisson solvability gives a bounded correction.

On the unit disk cover $\log(1/(1-|\xi|^2))$ also has hyperbolic Laplacian one. The difference from the lift of $f$ is harmonic, so after composition with $\xi_i$ its means are constant. Consequently, for any selected end $e$,

$$
  (\mathcal A/2\pi)\langle h_e(x_i)\rangle_r
   =\langle D_i\rangle_r+\sum_b\langle\log(1+h_b(x_i))\rangle_r+O(1),
$$

where $b$ ranges over the punctures. Sum in $e$ and use concavity of the logarithm. The sum of all height means is $O(1+\langle D_i\rangle_r)$ since a fixed multiple of its logarithm is sublinear. Substitution gives the second line of (5).

To distinguish the original end, for any integer $m\ge2$ take $m$ copies of each half of $Y^o$ indexed modulo $m$. Across circle 1 glue the first half of index $j$ to the conjugate half of index $j+1$. Across all other circles keep the index unchanged. This is a connected degree $m$ cover since $n\ge2$, has area $m\mathcal A$, and has $m$ separate copies of each end with unchanged local parameters. Both $X_z$ and $X_w$ cover it by giving the original tile index zero and propagating along their trees. The original height $o_i$ is bounded by the height of a single specified puncture on this cover. Applying the preceding estimate for each fixed $m$ gives

$$
  \limsup_{r\uparrow1}\frac{\langle o_i\rangle_r}{\mathcal M(r)}
                    \le\frac{2\pi}{m\mathcal A}.
$$

Letting $m$ increase proves the third line.

For the last line we give the path bound used in the [two-disk argument](two-disks-against-arbitrary-competitors.md). Project the radial hyperbolic segments to the two disk coordinates, with lengths $D_i+O(1)$. On compact parts use disjoint compact seam collars. Replace returns by paths on the same side and traversals by paths crossing once, preserving the lifted angular endpoints. The total cost in length and crossings is $O(1+D_*)$ since a full traversal costs a fixed positive length and the angular variation is bounded by a constant times length. In cusps project radially to a fixed cutoff, keeping one final radial segment as needed. The length cost per unit hyperbolic length is at most $C e^s$ for maximum penetration depth $s$ in the cusp metric. Using $1/T$ in place of $q$ changes the projected angular length bound only by a fixed factor and a bounded terminal adjustment, by the analytic change with nonzero derivative at zero.

Shrink the cusps so their lifts are disjoint horoballs away from the disk origin. At most $C e^j$ of them start at hyperbolic distances in $[j,j+1)$, by packing fixed balls just inside the nearest points. The directions of rays penetrating one to depth $s$ have length at most $Ce^{-j-s}$ since the deeper horoball is a tangent disk at distance at least $j+s$. The supremum along a ray of the positive excess of each penetration over $3\log(2+j)$ is integrable in angle by summation. Its Poisson integral bounds this excess on the segment to $\xi_i$, up to fixed factors and a constant. Indeed an angular interval of width comparable to $1-|\xi_i|$ about that ray has harmonic measure bounded below at $\xi_i$, and all rays there stay within bounded hyperbolic distance up to that radius. Pulling the two Poisson integrals back gives a positive harmonic function $P_0$ on the parameter disk with

$$
        \log M\le C+C\log(2+D_*)+P_0 .
$$

One may use this continuous upper bound everywhere in place of $\log M$, so no choice of paths needs a measurability assumption. Its mean is $o(\mathcal M)$ by concavity, as required.

## 4. A compact curve containing the projected arc

Put $L=10(g+1)$ and $H=12(g+1)$. By Riemann–Roch the space of functions meromorphic on $Y$ with no poles except possibly at $p_z$ and pole order at most $L$ has dimension at least $L+1-g$. Products of basis functions in the separate variables $x,y$ are linearly independent, by fixing each variable in turn. We find a nonzero linear combination $Q(x,y)$ with prescribed vanishing at $(p_z,p_z)$ and $(p_w,p_w)$.

In local parameters $a=1/T,b'=1/S$ at either pair first clear the poles by multiplying by $(a b')^L$ at the first pair only. In the resulting holomorphic germ set the coefficients of all terms $a^i(b'-a)^j$ with $i+2j<H$ equal to zero. These linear conditions cost at most

$$
    2\sum_{0\le j<H/2}(H-2j)
       = 12(g+1)(6(g+1)+1)<(L+1-g)^2 .
$$

Hence such a $Q$ exists. When (4) holds, $|a|\le C/R$ and $|b'-a|\le C/R^2$. Absolute convergence on a fixed smaller bidisk bounds the cleared germ by $C R^{-H}$. At all points we have the crude bound $\log|Q|\le L(h_z(x)+h_z(y))+C$ by compactness. Combining these, on the common zero curve we have

$$
 \begin{aligned}
 \log|Q(x,y)|\le {}&
       L(h_z(x)+h_z(y))
       -\frac H2\sum_{e=z,w}(h_e(x)+h_e(y))\\
       &+ C(1+\log M+o_1+o_2).
 \end{aligned}
 \tag{6}
$$

Indeed if $R\le C M^C$ all heights are $O(1+\log M)$. If the only end charts encountered are original ones their heights are paid for by $o_1+o_2$. In the remaining case use (4) and the cleared germ bound, since the sum of the four heights is $2\log R+O(1)$.

The composition of $Q$ with the pair of projections is holomorphic on the parameter disk. By (5) and (6),

$$
    \langle\log|Q(x,y)|\rangle_r
       \le (L-H)(2\pi/\mathcal A)\mathcal M(r)+o(\mathcal M(r))
       \longrightarrow-\infty .
$$

Jensen's formula rules this out unless the composition is identically zero, also when there is a zero of finite order at the origin.

Clearing poles in the local charts gives the zero divisor of a nonzero holomorphic section on the compact product $Y\times Y$. Take the irreducible component containing the projected germ, and let $C_*$ be its compact normalization. The maps

$$
                      \pi_1,\pi_2:C_*\longrightarrow Y
$$

are nonconstant, hence finite and surjective. Delete from $C_*$ the preimages by either projection of the two punctures, obtaining $C_*^o$. On a small chart about an ordinary point of the original arc the field identities hold on this curve, with the original local lifts. They therefore continue along **every path** in $C_*^o$ by lifting the two projected paths to the disk covers and using the identity theorem. No single-valued continuation of the fields on $C_*^o$ is required.

## 5. Returning to the original infinity

Choose a path to the original end of $X_z$ from the first lift of this ordinary point, ending with a radial ray. Avoid all lifts of the critical values of $\pi_1$ and of the first projections of deleted points except at the terminal limit. This is possible by choosing the initial point outside this finite set of values and avoiding a locally discrete set on $X_z$. Lift its projection to $C_*^o$ from the initial point. The lift tends to some $q_*\in C_*$ over $p_z$ by the local form of a finite map. In a local parameter at $q_*$ the first reciprocal coordinate is a positive integer power of that parameter. The second projection has a regular limit, possibly at a puncture. Thus each path has a fixed compact history followed near a puncture by a path with bounded angular variation. Along a sufficiently small final sector one can use radial rays with bounded changes of the compact prefixes. In particular $M$ stays bounded.

We must exclude $\pi_2(q_*)=p_w$ even if the second path also reaches its original end. For this step change the lifts while keeping the point $q_*$ fixed. Use the same gluing as in Section 3 with indices in $\mathbb Z$ instead of modulo $m$. A loop crossing circle 1 to the conjugate half and returning across circle 2 shifts the index by one. Join it to the first starting point by a path and its reverse, avoiding the finite set of forbidden values. Some positive power lifts to a closed loop in $C_*^o$ based at our point, since it permutes a finite fiber of the first projection on the complement of those values. Prepend this closed loop to the path to $q_*$. The first path now ends at a different index over $p_z$, hence in a nonoriginal tile. The new histories are still fixed. By (4) the second projection tends to $p_z$ as well. This proves $\pi_2(q_*)=p_z$ independently of the choice of lifts.

Return to the original path. The second coordinate now necessarily has a nonempty reduced list of odd length $l$, since $X_w$ starts over $p_w$. Write $T=z$ for the first actual coordinate and $w=X_l(S)$ for the second, using (2) with the list starting in the $z$ plane at $S$. Both $T,S$ are meromorphic at $q_*$, and (4) shows that $S-T$ is bounded along the path. It thus has a removable singularity in the local parameter. Write $C_0$ for its limit. The identities continue to small sectors at this end, with bounded histories on bounded rotations. We may choose a sector avoiding the two lines of zero real growth and take a growing sign for each incident wave there.

## 6. The comparison with one empty list

Fix one of the growing signed waves, with coefficients $\alpha,\beta$ in $z,w$ order. In the fixed list of Section 5, the trace at $X_i(S)$, with opposite argument anchored at $b$, is

$$
    f_i(S)=(-1)^i e^{\alpha S+\beta u_1}
             \left(1+\frac{2\beta v_1}{S}+O(S^{-2})\right),
                  \qquad 1\le i\le l .
 \tag{7}
$$

We detail the coefficient since it rules out longer words even for complex centers. The leading estimate of Section 2 gives the parenthesis with error $O(1/S)$ from 1. The terminal integral for this trace in (3) divided by $f_i(S)$ is

$$
 \begin{cases}
     O(S^{-2}) &\text{if the opposite coordinate is bounded},\\
     -\beta v_i/S+O(S^{-2}) &\text{if it is }S+O(1).
 \end{cases}
 \tag{8}
$$

Indeed the first half of the ray is exponentially negligible. On the last half the trace ratio is $e^{\alpha(s-S)}(1+O(1/|S|))$ and $X_i'(s)=-v_i/S^2+O((1+|s-S|)/|S|^3)$. The kernel with opposite coordinate $y$ has leading term $-p(y-b)$ with error $O(|y-b|^2 |s-S|/|S|^2)$ by the series. Integration uses $\int e^{\alpha(s-S)}ds=1/\alpha$ up to an exponentially small error and $p/\alpha=-\beta$.

Across the first circle the incident solution at $(S,X_1(S))$ contributes $e^{\alpha S+\beta u_1}(1+\beta v_1/S+O(S^{-2}))$ and the reflected contribution is $f_1(S)(1-\beta v_1/S+O(S^{-2}))$ by (8). Their sum is subexponential by the circle identity and Section 2, giving (7) at $i=1$. For subsequent circles both actual coordinates are bounded and the first line of (8) preserves this coefficient, reversing the sign. The transfer comparison in Section 2 permits these identities on determinations paired at the respective circles, since for a fixed reduced list the change in traces on changing the compact history is $O_\epsilon(e^{\epsilon |S|})$ for every $\epsilon>0$. This proves (7).

Return to the actual pair $(T,X_l(S))$. Since $l$ is odd, equations (3), (7) and (8) give

$$
 e^{\alpha T+\beta u_l}
       (1+\beta v_l/T+O(T^{-2}))
 =e^{\alpha S+\beta u_1}
       (1+\beta(2v_1-v_l)/T+O(T^{-2})).
$$

Pass to the limit after division, then expand the logarithm near one. This yields

$$
 e^{\alpha C_0+\beta(u_1-u_l)}=1,\qquad
 \alpha(S-T-C_0)=2\beta(v_l-v_1)/T+O(T^{-2}).
 \tag{9}
$$

For the two prescribed directions $\beta/\alpha=d_i^2$ are distinct. Thus $v_l=v_1$, and (2) forces $l=1$. Now $\Re(\alpha C_0)=0$ for two independent real forms, giving $C_0=0$.

In fact $S=T$ identically. Fix a growing ray within the sector. For $S$ in a small disk of fixed radius about $T$ the function
$e^{-\alpha T-\beta u_1}U(T,X_1(S))$ is $1-e^{\alpha(S-T)}+O(1/|T|)$ there. Its derivative in $S$ has the corresponding estimate on a smaller disk by Cauchy's inequality. At $S=T$ this function is exponentially small. Indeed the first circle identity gives an exact zero on the paired determinations. The difference from those determinations is subexponential before division, by the trace comparison in Section 2 and (3), since at most one actual coordinate is large. The derivative estimate gives a difference quotient bounded away from zero between $T$ and the zero $S=T+o(1)$, so $|S-T|$ is exponentially small on the ray. A nonzero holomorphic germ at $q_*$ has only finite order there, and $T$ has a pole. Hence $S-T$ vanishes identically near $q_*$.

It follows for some circle $i$ that $(z-c_i)(w-\bar c_i)=a_i^2$ holds on the final piece. Continue this polynomial identity in the **actual** coordinates back along the original lifted path. On the initial real arc $w=\bar z$, so the arc is on that original circle, a contradiction.

## 7. Excluding arbitrary competitors

Rellich uniqueness gives equality of both total fields in the unbounded common exterior. If $D'$ had an interior point outside $D$, a path in the exterior of $D$ from that point to infinity would have a last exit from $D'$. Its local exterior side belongs to the unbounded common exterior. Both true fields therefore vanish on a free boundary patch of $D'$. The patch contains a regular real analytic arc by the local nodal structure of a nonzero real Helmholtz solution, contradicting Section 6. Since these solids are closures of their interiors, $D'\subseteq D$.

If $D'$ meets an original circle, the true fields extend through that circle, so agreement continues to the local exterior side of the competitor boundary there. Any open part of that boundary off the circle would again give a forbidden arc. Thus contact is relatively open and closed on the circle. The entire circle, hence its closed disk by connectedness of the competitor exterior, belongs to $D'$.

If instead $D'$ misses a circle, consider the open first reflected tile inside it, with its center puncture removed. The component of the competitor exterior in the tile adjoining the rim has no relative boundary there. A boundary point would give a free patch of the competitor wall. Continue the true fields along a path from the rim in the component to the local exterior side, where they agree with the competitor fields. This gives the impossible common zero arc in the tile. The whole tile is therefore in the competitor exterior by connectedness. So is its puncture since a whole punctured neighborhood lies in the exterior and $D'$ is a solid.

Approach the puncture by the first circle image of a growing radial ray and its physical conjugate, after a fixed path from the rim. The actual paths have finite lengths and the competitor fields and first derivatives stay bounded. On this physical path the two complex partials of the continued fields are linear combinations of those first derivatives. Differentiate (3) in each coordinate. Boundedness of the kernels and their derivatives bounds the sum of the absolute trace derivatives by a constant times one plus the absolute trace values and their integrals in path length. Integrating along the finite path and applying Gronwall gives bounded traces. This contradicts (7) on the growing ray. No circle can be missed, proving the theorem.

The [finite checks](check_every_disk_array.py) cover the dimension count, the gluing indices and the coefficient comparison on example lists. The proof uses analytic continuation and integral estimates, independently of these checks. The argument needs nonparallel directions both for growth comparisons and in (9). It does not handle opposite directions or a general smooth obstacle.

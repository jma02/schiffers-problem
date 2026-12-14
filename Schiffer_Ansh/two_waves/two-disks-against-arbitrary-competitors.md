# Two prescribed nonparallel waves distinguish two disks against arbitrary competitors

**Theorem.** Let $D$ be the union of two disjoint closed disks of positive radii in the plane. Let $D'$ be any bounded sound-soft obstacle with $C^2$ boundary and connected exterior, with the usual convention of taking the closed solid. Fix $k>0$ and any two directions $d_1,d_2\in S^1$ with $d_1\ne\pm d_2$. If

$$
 u_D^\infty(\hat x,d_i)=u_{D'}^\infty(\hat x,d_i)
       \quad\text{for all }\hat x\in S^1,\qquad i=1,2,
$$

then $D'=D$. Neither direction depends on the data. There is no size, separation beyond disjointness, or phase condition.

We prove a stronger local assertion. Continue both total fields from the fluid along a real path in the reflected domain defined below. Every regular real analytic arc where both vanish is part of one of the two **original** circles. A key point is to find a region where the fields can be compared near images of infinity, without assuming that the equation of the arc continues meromorphically to any such image.

We use the [continuation and ray estimates for disk arrays](disk-arrays-with-nowhere-analytic-components.md), Sections 1–2, and extend the [calculation at an isolated image of infinity](two-directions-at-a-disk-center.md). We give the needed arguments here, including the changes when there is no additional component. Sections 1–3 force a comparison at infinity. Sections 4–5 calculate it. Section 6 returns to the physical obstacles.

## 1. The continued zero curve must enter a deep puncture

By rotation and translation put the two centers on the real axis. These changes preserve the hypotheses, with a constant incident phase removed for each direction. Write $z=x_1+i x_2$, $w=x_1-i x_2$ independently. For each measured illumination continue both the total field and its physical conjugate. Their incident terms are

$$
 e^{\alpha z+\beta w},\qquad
 (\alpha,\beta)=\pm(ia\bar d,ia d),\qquad a=k/2,\quad p=a^2 ,
 \tag{1}
$$

where $d$ is the complex direction and the sign is common. In particular $\alpha\beta=-p$. In the opposite order of variables exchange $\alpha,\beta$. All four fields satisfy $U_{zw}=-pU$.

A disk with real center $c$ and radius $r$ has complex boundary relation $w=c+r^2/(z-c)$. Use the two maps of this form between the two coordinate planes. The original tile is the exterior with its two circles included, infinity punctured. Attach the reflected tiles by reduced words in the two inversions, leaving out the corresponding point of infinity in each tile. Each reflection contracts the other disk by a fixed factor less than one. Thus the tiles form a doubly infinite chain with disjoint interiors, seams locally finite off the two limiting points. Denote this open planar union by $X$ and its conjugate by $X^*$. The physical inversion uses complex conjugation. The coordinate changes between opposite planes written above are holomorphic.

The quotient obtained by repeating the chain every **four** tiles is a surface $Y$ with four punctures. Each tile is a sphere minus two open disks and its infinity, and adjacent coordinate charts glue by the circle maps. Filling the punctures gives a compact torus. The natural unfolding $X\to Y$ is a covering, and similarly for $X^*$. In each coordinate choose the tile of index 0 to be the original one. A point at the end of a tile has unfolded coordinate $T$ in one of the original planes, and actual coordinate

$$
 X_j(T),\qquad X_0(T)=T,\qquad
 X_i(T)=c_i+\frac{r_i^2}{X_{i-1}(T)-c_i}\quad(1\le i\le j),
 \tag{2}
$$

with the disks listed in order of application starting at infinity. Thus $j$ is the reduced word length and the disks alternate. The subscript on $c_i,r_i$ denotes the step in this list. The end of the tile of index 2 modulo 4 always has $j>0$.

The fields continue to the product of the universal covers of $X,X^*$. For clarity, put $F(z)=U(z,b)$, $G(w)=U(b,w)$ for a fixed real exterior basepoint $b$ and

$$
 J(u,v)=\sum_{n\ge0}\frac{(-p u v)^n}{(n!)^2}.
$$

Then

$$
 \begin{aligned}
 U(z,w)={}&F(z)+G(w)-U(b,b)J(z-b,w-b)\\
 &+\int_b^z J_u(z-s,w-b)F(s)\,ds
 +\int_b^w J_v(z-b,w-s)G(s)\,ds .
 \end{aligned}
 \tag{3}
$$

This follows by differentiation and the two traces. In the original tile one has Green representation on slightly smaller disks by analytic boundary regularity. At a first crossing, follow the conjugate physical path up to the crossing for the opposite coordinate, then map the rest of the first path by that circle map into the opposite plane. The resulting path has one fewer crossing. On the paired paths the left side of (3) is zero, initially by the circle boundary relation. The right side determines the new trace from the opposite one by a Volterra equation of the second kind with leading coefficient one. On compact paths the iterates obey the ordered-integral factorial bound. Solving on a short final chart gives holomorphic continuation. Induction on crossings gives the assertion, as in the [disk array continuation proof](../scratchpad/disk-array-schottky.md). Section 2 gives quantitative details.

Suppose there is a common physical zero arc as in the local assertion. Complexify it in the product of the covers, take the irreducible curve component of common zeros through an ordinary point of the arc, and normalize it. Use a disk parameter for its universal cover. Indeed each coordinate projects nonconstantly to a disk cover of $Y$, so uniformization gives a disk. Here $Y$ is hyperbolic, for instance by uniformization and the fact that its universal cover cannot be the plane (its fundamental group is nonabelian and a free planar deck action by holomorphic automorphisms would be by translations). Write $\pi_1,\pi_2$ for the holomorphic projections into these two unit disk covers, based so that the physical base lifts correspond to 0. Write

$$
 D_*(v)=\log\frac1{1-|v|^2},\qquad d(v)=\log\frac{1+|v|}{1-|v|}.
$$

With the metric of curvature $-1$, $d$ is distance to 0, $D_*=d+O(1)$ and $\Delta_{\rm hyp}D_*=1$.

**A potential selecting a nonoriginal end.** On $Y$ there is a real function $h$ satisfying

$$
 \Delta_{\rm hyp} h=1,\qquad
 h\le C+C\,\mathbf 1_{\{\text{end of index }2\}}\log^+ |T|.
 \tag{4}
$$

We include details because the choice of the end is essential. Each puncture has a conformal coordinate $\zeta$ in which the hyperbolic metric near it is $|d\zeta|/(|\zeta|\log(1/|\zeta|))$. To see this, a small peripheral circle has hyperbolic length tending to zero by Schwarz–Pick on an included punctured disk. Its nontrivial deck transformation is therefore parabolic. The cyclic cover in the upper half-plane modulo this translation is the punctured disk with the indicated metric. The local punctured neighborhood lifts to that cover. Its bounded coordinate extends through the puncture with a simple zero by the winding number one, giving the asserted local chart. In particular $\log(1/|\zeta|)=\log |T|+O(1)$. The area $A_Y$ is finite.

Use $-\log\log(1/|\zeta|)$ near every puncture, adding $(A_Y/2\pi)\log(1/|\zeta|)$ at just the selected end. Its hyperbolic Laplacian is 1 on each end. Cut off smoothly elsewhere. The integral of the resulting Laplacian is $A_Y$ by boundary flux at the punctures. The remaining Poisson equation on the filled torus has smooth right side of integral zero after conversion to any smooth conformal metric. Solve it there and add the bounded correction, proving (4).

On the parameter disk the pullbacks $h(\pi_i)-D_*(\pi_i)$ are harmonic, where $h$ is lifted from $Y$. The sum of circle means of $D_*(\pi_i)$ tends to infinity as the parameter radius increases to 1. Indeed both $\pi_i$ have radial limits almost everywhere and these cannot both be interior. Otherwise the path converges in the product of covers, hence in the normalization by local properness, finite fibers and connectedness of the tail cluster set. A covering chart would then give convergence inside the parameter disk. Fatou's inequality gives the assertion.

We need one estimate on paths to the chosen lifts. There is a positive harmonic function $P$ on the parameter disk such that paths to each pair of endpoints can be chosen with bounded-coordinate prefixes of total unfolded length $\ell$ and total seam count $N$ satisfying

$$
           \log(2+\ell+N)\le P+C\log(2+d(\pi_1)+d(\pi_2)).
 \tag{5}
$$

After the prefixes use a single radial segment $T=t e^{i\theta}$ on each final end, if needed. The fixed cutoff radius $t_0$ for the ends may be taken arbitrarily large.

Here is a proof of (5). Take disjoint standard cusp neighborhoods as above. In the disk cover their lifts are disjoint horoballs (Euclidean disks tangent to the unit circle). Shrink the neighborhoods so the base has distance at least one from them. For a horoball at distance in $[m,m+1)$ from the base, the angular size of the set of radial geodesics reaching depth $s$ in it is at most $Ce^{-m-s}$. Indeed the deeper horoball is at distance at least $m+s$, and the Euclidean radius of a tangent disk at distance $u$ is $1/(1+e^u)$. There are at most $Ce^m$ such horoballs at level $m$, by packing disjoint fixed hyperbolic balls just inside their nearest points and using hyperbolic area growth.

For a unit boundary point take the supremum, over visited horoballs, of the positive parts of maximum ray depth minus $3\log(m+2)$. This boundary function has tail measure at most $Ce^{-s}$ at height $s$, by summing the angular estimates, and is integrable. Its Poisson extension $P_0(v)$ bounds the maximal depth on the segment to $v$ by

$$
                C+C P_0(v)+3\log(2+d(v)).
$$

Indeed the angular interval of width comparable to $1-|v|$ about the direction of $v$ has harmonic measure bounded below at $v$. Rays there stay within bounded hyperbolic distance of the segment up to radius $|v|$, so they all see any given depth on that segment up to a bounded loss. Use a fixed constant on $|v|\le1/2$.

Project this segment onto $Y$. The number of seam crossings needed is at most $C(1+d(v))$. In disjoint compact annular collars a complete passage costs a fixed positive length. Replace excursions returning to the same edge by paths on that side, and traversals by paths with one crossing and the same lifted angular endpoints. This costs at most a constant times one plus the original length. In the ends radially project excursions onto $|T|=t_0$, restoring only the last radial segment. Per unit of hyperbolic length this projection costs at most $C\log|T|$, hence at most $C$ times the exponential of the maximal horoball depth, by the cusp metric. The two choices of cusp coordinate differ by a regular change at zero. This preserves the homotopy to the endpoint, including turns. Summing for the two variables gives (5) with the harmonic pullbacks of multiples of $P_0$ and a constant.

It now follows that there is a sequence on the zero curve with at least one coordinate in the selected end and

$$
 R=\max(1,|T|,|S|)\longrightarrow\infty,\qquad
                    (2+\ell+N)^M=o(R)
                    \quad\text{for every fixed } M .
 \tag{6}
$$

Here $T,S$ are the two unfolded coordinates, bounded on the compact portions. Indeed the sum of the means of $h(\pi_i)$ differs by a constant from the mean of $D_*(\pi_1)+D_*(\pi_2)$, which tends to infinity. By concavity of the logarithm the mean of the right side of (5) grows at most as a constant plus a constant times the logarithm of that diverging mean. Hence the positive sum of the two selected-end logarithms in (4) divided by one plus the right side of (5) is unbounded. Choose points where that quotient tends to infinity. This proves (6), with the selected-end logarithm itself tending to infinity for at least one coordinate after taking a subsequence. In particular **at least one actual coordinate is bounded** there. No assertion about typical paths or typical illuminations is used.

## 2. Estimates uniform in the path

We give the uniformity needed to use (6). For a trace on either final ray let $A,B$ denote the two coefficients (1) in the order starting in its **unfolded** plane, and let $T=t e^{i\theta}$. Write $\lambda=\Re(A e^{i\theta})$. Fix any small $\epsilon>0$. In the following estimates $Q$ denotes a bound $C_\epsilon(2+\ell+N)^{C_\epsilon}$, increased finitely many times as needed. By (6) it is $o(R)$ along our sequence.

On a bounded-coordinate prefix all traces in the crossing reduction of (3) are bounded by $e^Q$. On a final ray the following estimates apply.

* The trace at an original end equals $e^{A T+B b}$ plus a remainder at most $e^{Q+\epsilon t}$.
* At a nonoriginal end of reduced length $j>0$ the trace is bounded by $C e^{\max(\lambda,2\epsilon)t}+e^{Q+\epsilon t}$. When $\lambda\ge 2\epsilon$ it is
$$
      (-1)^j e^{A T+B c_1}(1+O_\epsilon(1/t))+O(e^{Q+\epsilon t}).
 \tag{7}
$$

These bounds hold uniformly over the words and angles. We justify them using the operators of [the multiple-disk estimate, Section 2](disk-arrays-with-nowhere-analytic-components.md). On the original tile the scattered traces are bounded by $C(1+\ell)e^{C\sqrt t}$ on a ray and by $C(1+\ell)$ on bounded portions, from the order-zero Hankel expansion and the two contour winding numbers. The smaller contours stay away from the paths. Each step peeling off a crossing uses bounded kernels on the prefixes, whose actual lengths are $O(1+\ell)$ by contraction on other disks. Gronwall in (3) costs at most $C(1+\ell)e^{C(1+\ell)}$ times one plus the preceding bound at each step. This proves the prefix bound since there are at most $N$ steps.

On a final ray, write $x(t),y(t)$ for the two neighboring coordinates in one reduction step. Their respective traces $f_x,f_y$ satisfy

$$
 L_{xy}f_x+L_{yx}f_y=H,\qquad
 L_{xy} f(t)= f(t)+\int_{t_0}^t
 J_u(x(t)-x(s),y(t)-b)x'(s)f(s)\,ds ,
 \tag{8}
$$

where $|H|\le e^{Q+C\sqrt t}$ accounts for the compact histories. Indeed at most one coordinate here is large, and $|J(u,v)|\le e^{2a\sqrt{|uv|}}$, $|J_u|\le p|v|e^{2a\sqrt{|uv|}}$. Each coordinate is $T$ or a reduced word (2), with $|x'|\le C/t^2$ for a nonempty word.

Use the sup norms with weights $t^m e^{-\gamma t}$, $m=0,1$ and $\epsilon\le\gamma\le a$ (take $2\epsilon<a$). For bounded $x$, $L_{xy}-1$ has norm $O_\epsilon(1/t_0)$ and is bounded also from $m=0$ to $m=1$. Indeed its kernel is bounded by $C t s^{-2}\exp(C\sqrt{(t-s)/s})$, which integrates against $(t/s)^m e^{-\gamma(t-s)}$ to $O_\epsilon(1/t)$ by splitting at $t/2$. When $x=T$, replace $y(t)-b$ by $h=y(\infty)-b$. The error kernel is bounded by $C t^{-1}(1+t-s)^C e^{C\sqrt{t-s}}$, giving the same two error estimates. The constant-argument operator is $\exp(-p h e^{i\theta}\mathcal I)$, where $\mathcal I$ is integration from $t_0$, by the kernel series. Both it and its inverse are uniformly bounded in the indicated norms. Consequently the same holds for every $L_{xy}$ and inverse by taking $t_0$ large.

The terms from $H$ and the initial scattered trace therefore cost at most $e^{Q+\epsilon t}$, since $C_\epsilon^N$ is absorbed into $e^Q$. On the incident exponential alone the transfers are $-L_{yx}^{-1}L_{xy}$ going from $x$ to $y$. Retracing a crossing gives exactly the inverse operator since the two outside coordinates agree as functions of $t$ with the same basepoint. Cancel pairs until the word is reduced. At an original end this leaves precisely the incident exponential.

For a nonempty reduced word there is just one transfer from a large coordinate to a bounded one. Its leading coefficient for $\lambda\ge2\epsilon$ follows by integrating the constant-argument convolution against $e^{A T}$, giving the multiplier $e^{-p h/A}=e^{B h}$. The missing tail beyond $t-t_0$ is bounded in the $m=1,\gamma=\lambda$ norm by exponential decay in the integration difference. The remaining operator errors have the $m=0$ to $m=1$ bound. This gives (7) after the first step.

For uniformity in arbitrarily long reduced words, in step $i$ of (2) we have

$$
            \left|\frac{d}{dt} X_i(T)\right|\le C\rho^{i-1}t^{-2},
                       \qquad 0<\rho<1.
$$

In a transfer from $X_i$ to $X_{i+1}$ with $i\ge1$ the two kernels therefore have the extra factor $\rho^{i-1}$ in the preceding small-operator bounds. The transfer differs from minus the identity by $O_\epsilon(\rho^{i-1})$ from $m=0$ to $m=1$ and on either fixed norm, by the inverse identity. The product norms stay bounded by $\prod_{i\ge1}(1+C_\epsilon\rho^{i-1})$ and the errors sum with that same bound. This proves (7) uniformly, and using $m=0,\gamma=\max(\lambda,2\epsilon)$ gives the other stated upper bound.

A consequence for **fixed** paths is useful later. Trace differences between determinations on one final ray are $O_\epsilon(e^{\epsilon t})$ for every $\epsilon>0$, uniformly on any fixed finite angular interval. Indeed the homogeneous transfers after cancellation depend only on the tile and the terminal ray. Compare the paths at the same cutoff and angle. Bounded additional turns at the cutoff cost only a fixed constant. By (3) the same subexponential bound holds at a pair of comparable unfolded radii when at least one coordinate is in a nonoriginal tile. For this last statement, on the two terminal segments subtract the corresponding traces, and estimate the two compact histories separately by $C e^{C\sqrt R}$. The free-variable derivatives of $J$ have at most a polynomial extra factor.

## 3. From a deep pair to a graph at infinity

Write the actual pair at the points of (6) as $X_j(T),Y_l(S)$ using (2) for two lists. Here $l$ denotes the length of the second list. At least one length is positive. Use $A,B$ and $A',B'$ for the incident coefficients in the respective starting orders, for the **same** choice among the four fields.

Here are precise rules for substituting the estimates in (3) when the two radii are at most $R$ and at least one actual coordinate is bounded. Write $M_T=\Re(A T)$ and $M_S=\Re(A'S)$. The compact terms cost at most $e^{Q+C\sqrt R}$. At a nonoriginal end, the trace and its terminal integral together have the upper bound

$$
        C(1+R)^C \exp\{Q+C\sqrt R+\max(M_T,2\epsilon R)\}.
 \tag{9}
$$

The other coordinate is allowed to be large. When $M_T\ge \delta R$ for fixed $\delta>2\epsilon$, this contribution is

$$
             (-1)^j e^{A T+B c_1}(1+O_\delta(1/R))
                      +O_\delta(e^{Q+C\sqrt R+\epsilon R}).
 \tag{10}
$$

Indeed $|T|\ge\delta R/a$, and the kernel of the terminal integral is bounded by
$C R s^{-2}\exp(C\sqrt{R(1/s-1/|T|)})$. The first half of the integral is exponentially smaller than the leading exponential. On the second half use the weight $e^{-\delta(|T|-s)}$ and $R/s^2=O_\delta(1/R)$. This gives the stated relative bound, improved to $O_\delta(1/R^2)$ for the integral alone when the opposite coordinate stays bounded. The same estimates hold for $S$. At an original end the contribution is the **full incident term** up to $O(e^{Q+C\sqrt R+\epsilon R})$ after accounting for bounded incident pieces on the other trace. This follows by applying (3) with the incident solution subtracted. Its bounded opposite trace and compact portions cost at most $e^{Q+C\sqrt R}$. If a coordinate is on a compact portion with no final ray, only the compact bound is needed there.

Nonparallel directions give a constant $\delta_*>0$ for which the maximum of $M_T,M_S$ over the four fields is at least $\delta_* R$. This is the positive minimum on the unit circle of the maximum of the absolute values of two independent real linear forms. Choose $\epsilon$ sufficiently small compared with $\delta_*$. At each sufficiently deep pair take a field attaining the maximum. The other exponent **for this same field** must be at least $\delta_*R/2$ by (9)–(10), since $Q=o(R)$. Thus both unfolded radii are comparable to $R$. Both leading terms apply and their moduli are comparable, whence $M_T-M_S=O(1)$.

We make explicit the passage from one such point to a holomorphic graph. Fix a sufficiently far point $(T_*,S_*)$ of this sequence. Approximate the chosen field by

$$
                 a_1 e^{A T}+a_2 e^{A'S}.
 \tag{11}
$$

For a nonempty word the corresponding constant is the signed factor in (10). If $j=0$ use $a_1=\exp(B Y_l(\infty))$, and likewise if $l=0$. All coefficients have uniform positive lower and upper modulus bounds. Because of the zero at the point, one can choose $C_0$ with

$$
   a_2 e^{A'C_0}=-a_1,\qquad
   S_*=(A/A')T_*+C_0+O(1/R).
 \tag{12}
$$

In particular $|\Re(A'C_0)|\le C$ and $|C_0|\le C R$. We may follow the ray $T=T_*+s/A$, $s\ge0$, and a narrow open sector about this ray with vertex slightly behind $T_*$. Throughout, $\Re(A T)$ and $\Re(A'S)$ on a fixed small tube about $S=(A/A')T+C_0$ are at least a fixed positive multiple of $R+s$, and the two moduli are at most $C(R+s)$. Shrink the angle if necessary. The constants can be chosen using only $\delta_*,a$ and the fixed geometry. The $\epsilon$ in the estimates can be chosen at the outset smaller than these positive growth constants. Change the terminal angles continuously along this sector, adding bounded angular segments at the cutoff. Prefix lengths and counts increase by at most a fixed amount, and the lifts agree by homotopy. Thus the relative error of (11), measured in units of $|e^{A T}|$, is $O(1/(R+s))$ by (10), uniformly in the tube.

On a fixed sufficiently small circle in $S$ about the affine solution in (12), (11) has exactly one simple root inside and modulus bounded below by a positive constant times $|e^{A T}|$ on the circle. Rouché's theorem and the implicit function theorem yield a single holomorphic graph

$$
                 S=(A/A')T+C_0+O(1/|T|).
 \tag{13}
$$

It passes through the original point, and all four fields vanish on it. Indeed at that point the chosen field cuts out a smooth graph containing the original common curve germ, so the other identities hold locally and then by continuation. We now keep this pair of words and lifts fixed as $T$ goes to infinity in the sector.

For the other direction the two starting exponential coefficients must have the same ratio $A/A'$. Otherwise on some ray in the sector the two real growth rates differ and, choosing the common sign, the larger is positive. The growing contribution cannot be cancelled by (9)–(10) with arbitrarily small fixed $\epsilon$. The ratios for opposite starting orders would be $d/\bar d$ or its reciprocal for each direction, unequal for nonparallel directions. Consequently the two words start in the **same plane**, $A=A'$, $B=B'$ for every field, and the lengths have opposite parity. In particular (13) reads $S=T+C_0+O(1/T)$. We can use a smaller sector where a choice of sign for each direction gives strictly positive growth for both.

## 4. Two coefficients of the comparison

For a nonempty list use

$$
       X_i(T)=u_i+\frac{v_i}{T}+O(T^{-2}),\qquad
       u_1=c_1,\quad v_1=r_1^2,\quad
       v_{i+1}=-\frac{r_{i+1}^2 v_i}{(u_i-c_{i+1})^2}.
 \tag{14}
$$

Use $\tilde u_i,\tilde v_i$ for $Y_i$. Work in the fixed growing sectors just obtained. We derive the needed trace coefficients with errors uniform on smaller closed sectors. All compact histories and all fixed choices of sheets can now be changed at subexponential cost by Section 2.

Let $f_i(T)$ be the trace at $X_i(T)$ with the opposite anchor at $b$, for the field under consideration. It is a trace in one variable, not the full value at a pair of varying coordinates. Write

$$
    f_i(T)=(-1)^i e^{A T+B c_1}\exp L_i(T),\qquad L_i(T)=O(1/T)
$$

using the logarithm near 1 from (7). We need the following facts.

1. For every $i\ge1$, $L_i(T)=2Bv_1/T+O(T^{-2})$.
2. Put $K_i=L_i+Bv_i b/T^2$ and $\omega_i=v_i u_{i+1}-v_{i+1}u_i$. Then
$$
                  K_{i+1}-K_i=-B\omega_i/T^2+O(T^{-3}).
 \tag{15}
$$
3. If the first disks have equal radius and $\Delta=\tilde u_1-u_1$, then
$$
       \widetilde K_1(T+\Delta)-K_1(T)= B v_1\Delta/T^2+O(T^{-3}).
 \tag{16}
$$

To prove these, the terminal integral with trace $f_i$ and opposite coordinate $y$ has leading ratio to $f_i(T)$

$$
 \frac{\int J_u(X_i(T)-X_i(s),y-b) f_i(s) X_i'(s)\,ds}{f_i(T)}
 =
 \begin{cases}
 -B v_i(y-b)/T^2+O(T^{-3}) & (y\ \text{bounded}),\\
 -B v_i/T+O(T^{-2}) & (y=T+O(1)).
 \end{cases}
 \tag{17}
$$

Here $s$ runs on the terminal ray to $T$. To verify this, the first half is exponentially negligible. On the final half $X_i'(s)=-v_i/T^2+O((1+|T-s|)/|T|^3)$, $X_i(T)-X_i(s)=O(|T-s|/|T|^2)$ and $f_i(s)/f_i(T)=e^{A(s-T)}(1+O(1/|T|))$. In the series for $J_u$ use $-p(y-b)$ with error bounded by $C|y-b|^2 |X_i(T)-X_i(s)|$ there. Integrate using $\int e^{A(s-T)}ds=1/A$ up to an exponentially small error, and $p/A=-B$. In the second line one may also take $y=T+O(1)$ with the trace evaluated at $S=T+O(1)$, replacing $T$ by $S$ in the denominator to this precision.

The first disk identity says the sum of its first reflected trace, its integral with opposite coordinate $T$, and the incident term $e^{A T+B X_1(T)}$ vanishes up to subexponential terms. This is (3) with the original-end scattered trace estimated separately. By (17),

$$
     e^{L_1}(1-Bv_1/T+O(T^{-2}))
                       =1+Bv_1/T+O(T^{-2}).
$$

For any subsequent circle the endpoint coordinates are bounded. The two trace contributions in the circle identity have opposite signs. Their normalized logarithms agree to order two, giving

$$
       K_i-Bv_i u_{i+1}/T^2
          =K_{i+1}-Bv_{i+1}u_i/T^2+O(T^{-3}).
$$

This proves (15) and the first assertion by induction. These circle identities can always be used on paths paired across the relevant circle. Changing to the lifts used for the actual comparison costs only subexponential errors.

For (16) translate the first disk and the base by the real $\Delta$. The first reflected coordinate at $T+\Delta$ is $X_1(T)+\Delta$. With the translated anchor the normalized first trace agrees with the original to subexponential absolute error before normalization by the growing exponential. Indeed the homogeneous one-step operators (8) use only differences and derivatives, identical under this translation, and the incident traces differ by the factor $e^{(A+B)\Delta}$. Equivalently subtract the translated first circle identities in (3) after removing this factor and use the bounded inverse in (8). One may compare on a translated terminal ray since (8) uses just its differences and derivatives, and (17) is unchanged to leading order for a fixed translation. Choose the real base far enough out that both anchors are exterior. Changing the opposite anchor from $b$ to $b+\Delta$ on the second trace subtracts $Bv_1\Delta/T^2$ from its logarithm by (3) and the first line of (17). The other contributions for this fixed change of anchor are bounded on fixed paths. This proves (16), since the terms $Bv_1 b/T^2$ in the definition of $K$ agree through this order.

### A comparison with one original end

If one word is empty label it $X_0$ and use $T$ as its unfolded variable. The graph can be inverted near a smaller sector at large radius if the labels must be interchanged, since (13) has derivative $1+O(T^{-2})$ there by Cauchy's estimate. The other length $l$ is odd. The incident contribution at $(T,Y_l(S))$ is $e^{A T+B Y_l(S)}$. From (17) the other contribution is

$$
       -e^{A S+B\tilde u_1}
                 (1+B(2\tilde v_1-\tilde v_l)/T+O(T^{-2})).
$$

Thus first $e^{A C_0+B(\tilde u_1-\tilde u_l)}=1$, and then

$$
       A(S-T-C_0)=2B(\tilde v_l-\tilde v_1)/T+O(T^{-2}).
$$

The two different ratios $B/A$ force $\tilde v_l=\tilde v_1$. The absolute values decrease strictly in (14) since each intervening point lies in the other disjoint disk. Hence $l=1$. Then $\Re(A C_0)=0$ for two independent real forms, so $C_0=0$.

### A comparison with both coordinates reflected

Let $j,l>0$. Their opposite parities give opposite signs in (7). At leading order and then by (17) at order one,

$$
         e^{A C_0+B(\tilde u_1-u_1)}=1,\qquad
         A(S-T-C_0)=2B(v_1-\tilde v_1)/T+O(T^{-2}).
$$

Here $\tilde u_1-u_1$ is real and $A+B$ is purely imaginary. Taking real parts for the two waves in the first equality gives $C_0=\Delta=\tilde u_1-u_1$. Comparing the two different ratios in the second gives $v_1=\tilde v_1$ and $S=T+\Delta+O(T^{-2})$. In particular the first disks have equal radii even if they are different disks. We have not ruled out equal phases at distinct centers.

Put $E=S-T-\Delta$. Formula (17) for the pair itself now gives

$$
       A E= K_j(T)-\widetilde K_l(S)
                  -B(v_j\tilde u_l-\tilde v_l u_j)/T^2+O(T^{-3}).
$$

We may replace $S$ in $\widetilde K_l$ by $T+\Delta$ to this precision by the Cauchy estimate on a slightly smaller sector. Using (15)–(16),

$$
 \begin{aligned}
 A E&=-B\,\mathcal A/T^2+O(T^{-3}),\\
 \mathcal A&=v_1\Delta+\sum_{i=1}^{j-1}\omega_i
                  -\sum_{i=1}^{l-1}\tilde\omega_i
                  +v_j\tilde u_l-\tilde v_l u_j .
 \end{aligned}
 \tag{18}
$$

All entries of $\mathcal A$ depend only on the disks and the paths of reflections. Since the same graph works for both directions, their distinct values of $B/A$ force $\mathcal A=0$.

## 5. The geometry of two disks

We show that (18) is possible only for consecutive lengths on the same alternating list. Let the centers be $0,D_0$ with $D_0>0$, choosing the first list to start at the left disk. This normalization is harmless. Subtracting a common translation from the $u$ values in (18) cancels by telescoping and $v_1=\tilde v_1$, and reversing the real axis only reverses the sign of $\mathcal A$.

Let $L<R_0$ be the two numbers with

$$
       L R_0=r_{\rm left}^2,\qquad
       (D_0-L)(D_0-R_0)=r_{\rm right}^2 .
$$

They exist with $0<L<r_{\rm left}$ and $D_0-r_{\rm right}<R_0<D_0$. Indeed they are the roots of the monic quadratic with constant term $r_{\rm left}^2$ and sum of roots $(D_0^2+r_{\rm left}^2-r_{\rm right}^2)/D_0$. Evaluate the polynomial at the two centers and at the two inner rim points, using $D_0>r_{\rm left}+r_{\rm right}$. Both circle maps interchange $L,R_0$. Write $m=(L+R_0)/2$, $g=R_0-L$ and $\sigma_i=(-1)^{i+1}$. Then along the first list

$$
 u_i=m-\sigma_i(g/2+s_i),\qquad
 v_i=\sigma_i s_i(g+s_i),\qquad
                         s_1>s_2>\cdots>0 .
 \tag{19}
$$

Indeed $u_1=0<L$ and each next map is decreasing, exchanging the two limiting points and strictly contracting on the preceding disk. Thus the excess distances $s_i$ decrease strictly. For the second identity use (14) and the identity for either circle map $f$ of center $c$ and radius $r$,

$$
      (f(x)-L)(f(x)-R_0)
                 =r^2(x-L)(x-R_0)/(x-c)^2 .
$$

First suppose both lists start on the same disk. They must be prefixes of the same alternating sequence. Interchange the lists if necessary to have $j<l$. By (18) the following difference must vanish,

$$
        \sum_{i=j}^{l-1}\omega_i-(v_j u_l-v_l u_j).
 \tag{20}
$$

For two indices of opposite parity, subtract the contribution $m(v_i-v_h)$ from $v_i u_h-v_h u_i$. By (19) the result is

$$
        (s_i-s_h)\{g^2/2+g(s_i+s_h)/2+s_i s_h\}.
$$

The first two terms in braces telescope in (20). Since $xy(x-y)=(x^3-y^3-(x-y)^3)/3$, (20) equals

$$
           \frac{(s_j-s_l)^3-\sum_{i=j}^{l-1}(s_i-s_{i+1})^3}{3}.
 \tag{21}
$$

It is strictly positive if $l>j+1$. Thus the two lengths are consecutive.

Now suppose the lists start on different disks. Their radii must be equal by Section 4. We have $m=D_0/2$, $\Delta=D_0$, $\tilde u_i=D_0-u_i$ and $\tilde v_i=v_i$. Put $a_i=g/2+s_i$ and $b_i=s_i(g+s_i)$. Define $P_i=\omega_i-m(v_i-v_{i+1})$, strictly positive by the displayed formula above. Substitution into (18) gives

$$
       \mathcal A=D_0 v_1+
         \sum_{i=1}^{j-1}P_i+\sum_{i=1}^{l-1}P_i
                      -b_j a_l-b_l a_j .
 \tag{22}
$$

Indeed $\tilde\omega_i=D_0(v_i-v_{i+1})-\omega_i$ and $\sigma_j\sigma_l=-1$. Both $a_i,b_i$ strictly decrease and $a_1=D_0/2$, $b_1=v_1$. At least one index exceeds one, so $b_j a_l+b_l a_j<D_0 v_1$. This contradicts $\mathcal A=0$, even if the incident phases agree at the centers.

## 6. Exact equality with a circle

We have shown in every remaining case, including the empty list, that after ordering the two variables the coordinate pair is

$$
               X_j(T),\qquad X_{j+1}(S),\qquad S=T+O(1/T)
 \tag{23}
$$

on a growing sector, with all four fields zero. The same list is used on both sides. We prove $S=T$ identically. Merely comparing a finite number of Laurent coefficients would not imply this.

At $S=T$ the pair satisfies the equation of the last circle in (2). There is a determination with exact zeros for all four fields there. Start from a physical arc of that circle and continue the first coordinate along any path in its reflected domain to $X_j(T)$, moving the other by the circle map. This stays in the opposite reflected domain since the map exchanges tiles, and the zero identity continues. For the determinations of (23) the value at $S=T$ is consequently at most $C_\epsilon e^{\epsilon|T|}$ on each fixed finite angular interval, for every $\epsilon>0$, by the fixed-path difference estimate of Section 2.

On any closed angular interval where one of the four values of $\Re(A T)/|T|$ is bounded below by a positive constant, the corresponding scalar equation has a unique simple root in a sufficiently small fixed disk $|S-T|<r$ for all large $|T|$. In fact, after division by its growing exponential and a nonzero constant it is

$$
                   1-e^{A(S-T)}+O(1/|T|).
$$

This follows from (10) and its original-end version. The leading constants agree up to sign because the first steps agree, or, when $j=0$, because the other word is that single reflection. Use $r$ small enough for the simple root comparison on a slightly larger disk as well. The value at the center after division is exponentially small by the preceding paragraph. Cauchy estimates for the error give a derivative bounded away from zero near the center and bounded second derivatives. The root therefore satisfies $|S-T|\le C e^{-c|T|}$ for some $c>0$ on the interval.

For every angle some signed incident exponent has strictly positive real growth because the two directions are nonparallel. Start with the root (23), and cover a closed angular interval of length strictly between $\pi$ and $2\pi$ containing an initial smaller sector by finitely many overlapping growth intervals. Continue the two coordinate lifts over the sector and the small disks about $S=T$. On an overlap the new scalar root is the old one by uniqueness, since all four equations hold on the old graph. The other identities then continue by the identity theorem. After finitely many steps $S-T$ is holomorphic on a sector of aperture greater than $\pi$ beyond a fixed radius and satisfies the uniform bound $C e^{-c|T|}$ there.

Such a function vanishes identically. The sector contains a translated closed half-plane. A nonzero bounded holomorphic function there, continuous across the boundary line, must have integrable negative logarithm of its boundary modulus against harmonic measure from a nonzero interior value. This follows by mapping to the disk, applying Jensen's inequality and then Fatou's inequality to the nonnegative logarithm of the reciprocal after scaling. Here the exponential bound would force the divergent integral of a positive multiple of $|t|/(1+t^2)$ at infinity. This proves $S=T$.

Hence the polynomial equation of one original circle holds on an open piece of the continued common curve. It holds throughout its irreducible component by the identity theorem, giving the local assertion on the initial arc.

Finally suppose $D'$ has the same two far fields. The fields agree in the unbounded common exterior by Rellich uniqueness. If $D'$ has an interior point outside $D$, a path from there to infinity in the connected exterior of $D$ gives a last-exit wall patch of $D'$ free of $D$. Both true fields vanish on that patch. It contains a regular real analytic subarc by the local nodal structure of a nontrivial real Helmholtz solution, contradicting the local assertion. Thus $D'\subseteq D$. If it touches an original circle it contains that disk, since the true fields are analytic through that circle and the local competitor boundary is a zero arc by agreement on the connected local exterior side. The local assertion, or uniqueness of the nodal branch with the same tangent, makes contact open as well as closed on the circle. Connected exterior then forces inclusion of the disk.

If a circle is missed, take the open first tile immediately inside it. In that tile the component of the competitor exterior adjoining the rim cannot have any relative boundary. A relative boundary point would give a free patch of the competitor wall on which the continued true fields vanish, by agreement from that component. This is impossible by the local assertion since no original circle meets the tile interior. Hence that whole connected open tile lies in the competitor exterior. In particular its puncture, the original disk center, is either free or on the competitor boundary. The latter is impossible since a whole punctured neighborhood lies in the exterior. In the former case the fields of the competitor and their first derivatives stay bounded there. Approach the puncture along the image of a radial ray to infinity and its physical conjugate, starting with a fixed path from the rim within the tile. As in [the first-tile comparison](disk-arrays-with-nowhere-analytic-components.md), differentiation of (3) along these bounded finite-length paths bounds $|F'|+|G'|$ by a constant times one plus the two current trace moduli and their arc-length integrals. The two complex partials on the physical path are bounded by the physical first derivatives, and all kernel derivatives are bounded. Integration and Gronwall imply bounded traces, contradicting (7) on a growing ray. This excludes a missed circle and completes the proof.

## What the calculation uses

The selected puncture in Section 1 guarantees a comparison where at least one actual coordinate is bounded. The cancellation of returning transfers keeps the path errors small enough for this selection. The coefficient at order $1/T$ forces equality of the first radii. The order $1/T^2$ comparison then gives the positive differences in (21) and (22). The [algebra checks](check_two_disks_arbitrary.py) test the signs, the formulas for both geometries, and the cancellations. They do not replace the analytic estimates.

This proof uses two nonparallel directions, including in the last sector argument. Opposite directions have the same ratio $B/A$. More than two disks permit reduced lists that start together and then diverge, so (19)–(22) do not apply to those lists. No claim of general two-wave uniqueness follows here.

# Crossing a periodic layer at the critical radius

Take the planar sound-soft problem with the two distinct directions chosen in advance, allowing the directions to vary with the index. Use the [order 1 and 20 annulus](two-prescribed-annulus.md) at $k=1$, with radii $a,b$, and put
$$
                  p=b^2/a,\qquad \lambda=a/b.
$$
The central solids $K_n,W_n$ have radial graphs converging in $C^2$ to the circles $a,b$. Compare $K_n\cup C_n$ and $W_n\cup C_n$ in a fixed enclosing ball. Use closed solids, $C^2$ boundaries, connected exteriors and $C_n\cap W_n=\varnothing$.

**Theorem.** Suppose
$$
 \int_0^1\limsup_n\sup_x
    \operatorname{cap}_{H^1(\mathbb R^2)}(C_n\cap\overline B_s(x))
                                    \,\frac{ds}{s}<\infty .        \tag{1}
$$
In a fixed band $||x|-p|<d$ suppose all the common material is contained in $||x|-p|\le\epsilon_n$, where $\epsilon_n\to0$. This part of the material is invariant under rotation by $2\pi/N$ with $N=N_n\to\infty$. Use rotated axes for this geometric description, allowed to depend on $n$. Assume either

* it lies within angular distance $o(1/N)$ of the rays $2\pi j/N$, or
* it lies within angular distance $\pi/(2N)$ of those rays and is invariant under reflection about the ray of angle zero.

Then for every sufficiently large index at least one of the two complete far fields distinguishes the obstacles. This includes exactly opposite incidence with both measured patterns tending to zero. There is no symmetry requirement on either central wall or on the common material outside the fixed band. The ratio of $\epsilon_n$ to $1/N$ can be arbitrarily large.

For example one can place identical disks of radius $\exp(-cN)$, $c>0$, on the critical circle with equal angular spacing, in addition to other arrays away from it satisfying (1). Indeed any $s$-disk meets $O(1+Ns)$ disks in the row, of individual capacities $O(1/N)$ by a logarithmic cutoff. Even several rows at different radii tending to $p$ can be used. The argument allows the effect of the layer on the limiting normal derivative to be large. This is different from the spreading assumption in [the cluster proof](passing-the-critical-circle-between-clusters.md).

The proof also works with (1) replaced by the following two assumptions together. The common material stays outside $|x|<b+\delta_0$ for some fixed $\delta_0>0$, and the two real quadratures of one measured wave on the smaller obstacle satisfy the local bounds (1) of [the two-row proof](two-bounded-rows-near-the-crossing.md) relative to their $L^2$ norm in the gap.

## 1. A favorable interval of rays

Suppose agreement holds along a subsequence. Use the notation $U_n,G_n,U^*,G^*$ of Section 1 of the cluster proof. The four real rows are a basis orthonormal in the gap, and the first two $G_n$ have local $L^2$ bounds on fixed disks after zero extension on material. We only use the limited conclusions of that section, which follow from (1) by [the proof without clearance](common-material-up-to-the-outer-wall.md), or from the replacement hypotheses by the two-row proof. In particular all but finitely many rays in a Hausdorff limit first hit the surrounding material at radius $p$. Along clear compact initial pieces before that circle the first two fields converge to $G^*$, and the four fields, their characteristic integrals and the outer zero converge on the indicated arcs after discarding finitely many more angles. The angular coordinate for the algebra below uses fixed axes, with the lattice of rays rotated accordingly.

Write the first two limiting fields as
$$
 G^*(r,\theta)=\sum_{m=1,-1,20,-20}T_m Z_{|m|}(r)e^{im\theta}.
$$
These are real rows, so $T_{-m}=\overline{T_m}$, and the two-by-four coefficient matrix has rank two. Set
$$
 \begin{gathered}
 t_m=T_m Z'_{|m|}(a),\qquad
 r_j=Z_j(p)/Z'_j(a),\qquad d_m=\lambda^{-m}Z'_{|m|}(b)/Z'_{|m|}(a),\\
 A=\sum_m t_m e^{im\theta},\quad
 B=\sum_m d_m t_m e^{im\theta},\quad
 V=\sum_m r_{|m|}t_m e^{im\theta}=G^*(p,\theta).
 \end{gathered}                                                   \tag{2}
$$
In coordinates rotated along the ray, the inner horizontal and outer vertical derivatives at the two reference zeros are $A/2,B/(2\lambda)$ respectively. We will need an open angular interval on which, writing
$$
                V=\alpha A+\beta B ,
$$
we have
$$
       \det(A,B)\ne0,\quad \det(V,B)\ne0,\quad
                           \Re(\alpha+\lambda\beta)>0.             \tag{3}
$$

To prove this set $D=\det(A,B)$, $E=\det(V,B-\lambda A)$. The ratio $E/D$ is $\alpha+\lambda\beta$. We show the angular mean of $\Re(E\overline D)$ is strictly positive. In the expansion each pair of labels $i,j$ in the displayed ordering contributes frequency $i+j$ and coefficients
$$
 (d_j-d_i)M_{ij},\quad
 \big(r_{|i|}(d_j-\lambda)-r_{|j|}(d_i-\lambda)\big)M_{ij}
$$
to $D,E$ respectively, where $M_{ij}=\det(t_i,t_j)$. The four mixed frequencies are distinct. The [interval check](check_periodic_crossing.py) using the [certified crossing](check_center_value.py) gives the following bounds.

* Both $r_1,r_{20}$ are positive. For each mixed pair the two real factors above have positive product. For $i=\pm1,j=20$ that product exceeds $60000$.
* $(r_1+r_{20})|(d_{-1}-d_1)(d_{-20}-d_{20})|<150$.

In the constant term the two diagonal contributions are nonnegative, strictly positive for each nonzero same-order minor. The possible loss from their cross terms is at most $150|M_{1,-1}M_{20,-20}|$. By the two-by-four minor identity and conjugacy,
$$
            |M_{1,-1}M_{20,-20}|
                     \le |M_{1,20}|^2+|M_{-1,20}|^2 .
$$
This is more than covered by the two indicated mixed terms. Rank two gives strict positivity. Also $\det(V,B)$ is not identically zero. For mixed pairs the coefficient factor $r_1d_j-r_{20}d_i$ is negative since $d_{\pm1}>0>d_{\pm20}$. If there is no mixed minor only a single order occurs, giving a nonzero constant determinant. This proves (3). Fix a short closed interval in this open set avoiding all the exceptional rays above. Use strict uniform margins on that interval.

## 2. What happens between neighboring copies of the material

Reduce the band to a thin fixed concentric annulus about $p$, with edges a fixed distance from all material and first Dirichlet eigenvalue above one. Use $z=x_1+ix_2$, $\partial_z=(\partial_1-i\partial_2)/2$. At points of radius $s$ and angle $\theta$ midway between the repeated rays, we claim
$$
  2e^{i\theta}\partial_z G_n(se^{i\theta})
       =2e^{i\theta}\partial_z G^*(pe^{i\theta})
                     + t_n(s,\theta)V(\theta)+o(1),
        \qquad 0\le t_n(s,\theta)\le C.                            \tag{4}
$$
Here and below the error tends to zero uniformly as $n\to\infty$ and $s\to p$, on the chosen interval. We write $G^*$ also as a function of the planar point. The complex derivative includes both radial and tangential derivatives. The real sign and the direction in (4) are essential.

**Comparison with a periodic solution.** In the thin fixed annulus solve $(\Delta+1)H_n=0$ off the material with values one on its two edges and zero on the material. Use zero extension throughout this proof. This scalar function is nonnegative by the maximum principle, has all the layer symmetries and is uniformly bounded. For the upper comparison one can use the solution with no material and the same two edge values. Its boundary source
$$
                         \mu_n=(\Delta+1)H_n
$$
is a positive measure in the open annulus, with uniformly bounded mass by a fixed cutoff test. Also $|G_n|\le C H_n$ componentwise by comparison from the two edges, which have uniform smooth bounds on the $G_n$ by interior estimates. The zero extensions have uniform $H^1$ bounds in a smaller band by the cutoff energy inequality.

Pass to weak $H^1$ and strong local $L^2$ limits, smooth off the middle circle. The limit $H$ is radial by rotational invariance with step tending to zero and is continuous across that circle by its one-dimensional $H^1$ bound. The limit of $G_n$ on the inner side equals $G^*$ throughout the smaller inner half-band by continuation from any selected ray. On the outer side it has the same trace $V$ by the common $H^1$ limit. It is smooth up to the circle there by Dirichlet regularity on a round annulus with smooth trace and smooth data at a fixed outer edge. In particular $H(p)>0$ by the comparison and (3).

For one scalar row $u_n$ of $G_n$, write $\nu_n=(\Delta+1)u_n$ and let $L(\theta)$ denote its limiting trace divided by $H(p)$. Write $\nu_n=f_n\mu_n$. Existence and boundedness of this density follow from $|u_n|\le C H_n$ by taking derivatives from the material into the fluid. We claim
$$
 \int |f_n-L(\arg z)|\,d\mu_n\to0,\qquad
 |f_n(Rz)-f_n(z)|\le C|\phi| \quad(\mu_n\text{-a.e.}),             \tag{5}
$$
where $R$ rotates by any multiple $\phi\in[-\pi,\pi]$ of the period. For the second bound compare $u_n(Rz)-u_n(z)$ with $C|\phi|H_n$ using the uniform tangential derivative bounds at the two edges.

For the first, $w_n=u_n-LH_n$ has fluid forcing $(\Delta+1)w_n$ bounded in $L^2$ on a smaller fixed band by the energy bound and smoothness of $L$. On the two circles of radii $p\pm h$, with $h>0$ small and fixed, we have $|w_n|\le C h H_n$ eventually, by smooth convergence on those circles and one-sided smoothness of the limits with $w=0$ at $p$. The constant is uniform for small $h$. In this subannulus let $P_n$ solve
$$
             (-\Delta-1)P_n=|(\Delta+1)w_n|_{\rm fluid}
$$
in the fluid, with zero data on all boundaries. Then $|w_n|\le ChH_n+P_n$ and $P_n\ge0$. The total inward-to-fluid derivative of $P_n$ on the material is at most the integral of the forcing plus $\int P_n$, by integration and the signs on the two edges. This is $O(\sqrt h)$ by Cauchy–Schwarz and the uniform energy estimate from the eigenvalue bound. The comparison of derivatives on the material now gives $\int |f_n-L|\,d\mu_n\le C(h+\sqrt h)$ for all sufficiently large $n$. Let $h$ decrease to zero.

**Summing the angular copies.** At a midpoint ray let $\theta$ be its angle. In the logarithmic potential representation for $u_n$ the contribution of $\nu_n$ to $2e^{i\theta}\partial_z u_n$ is
$$
              \frac{1}{2\pi}\int
                       \frac{f_n(y)}{s-e^{-i\theta}y}\,d\mu_n(y).
                                                                    \tag{6}
$$
All other terms are uniformly equicontinuous for these derivative evaluations near the circle. Indeed subtract the log potential of $\nu_n-u_n\,dx$ in a fixed subannulus. The harmonic remainder has bounded derivatives on a narrower band by its local $L^1$ bound, and the volume term has equicontinuous gradient by bounded density and integrability of the translated inverse-distance kernel.

Use the angular cell immediately to one side of the midpoint as base, and integrate there against $N\mu_n$ while averaging the $N$ rotated integrands. In these averages replace each rotated density by the base value $f_n(y)$. The resulting error **in the difference** between (6) at $s$ and at $p-h$ tends to zero as $h\downarrow0$ after taking the upper limit for $n\to\infty,\ s\to p$. To see this, label rotations by $|j|\le N/2$ using one representative per class. Their density differences cost $C|j|/N$ by (5), and the inverse distances cost at most $CN/(1+|j|)$ by the angular clearance from the midpoint ray. Terms with $|j|\le\eta N$ thus cost $O(\eta+1/N)$ after averaging. For the other terms the difference of kernels costs $C_\eta|s-p+h|$. The base measure has uniformly bounded mass. First send $h$ down and then $\eta$ down.

With the density held fixed the averaged kernel is exactly
$$
   \frac1N\sum_{j=0}^{N-1}\frac1{s-e^{-i\theta}y\,e^{2\pi i j/N}}
                 =\frac{1}{s}\frac1{1+(|y|/s)^N e^{i\gamma}},
                                                                    \tag{7}
$$
where $\gamma$ is $N$ times the signed angular displacement from the base cell center. It has magnitude at most $1/s$ for $|\gamma|\le\pi/2$ and tends uniformly to zero at $s=p-h$ for fixed $h>0$. We may replace $f_n(y)$ in this last average by $L(\theta)$ with error tending uniformly to zero. Indeed the numbers $N\int_{\rm cell}|f_n-L|\,d\mu_n$ have mean tending to zero and are uniformly Lipschitz in the circular grid distance measured in radians by (5) and smoothness of $L$. Thus their maximum tends to zero, and $L$ varies by $O(1/N)$ on a cell.

In the first geometric alternative $\gamma=o(1)$, so the imaginary part in (7) is uniformly $o(1)$ for all radii. In the second it cancels in the integral by reflection of the base cell and measure after replacing the density. The real part is nonnegative in both cases. Compare with the known limit at $p-h$ and let $h$ go to zero. This proves (4), with $t_n$ the integral of the real part of (7) against $N\mu_n$ on the base cell, divided by $2\pi H(p)$. It is the **same scalar** for both bounded rows.

## 3. Continuing all four fields

We now use (4) to replace the small derivative error of Section 3 of the [cluster proof](passing-the-critical-circle-between-clusters.md). We include the derivative equations to track a possibly large change. Take a midpoint ray in the selected interval. Rotate the coordinates along that ray so its positive real coordinate is $s$. All columns of (2) retain the phases for this ray. Follow the interval
$$
                             p-\delta\le s\le p+\delta
$$
for a small fixed $\delta>0$ and then all sufficiently large $n$. There is no material along it. At the start we have the common outer zero $(s,v)$ near $(s,b^2/s)$ and the four characteristic integrals close to their reference values. These starting assertions are uniform on a smaller closed angular interval, by compact clear access to radius $p-\delta$, the determinant test of Section 1 along the selected rays and the two-row continuation on this compact set.

Use (7)–(10) of the cluster proof. Its increment denoted there by $\alpha$ will here be written $dP_0=\Phi_z(s,\bar c)\,ds$ for fixed anchor $c$, to distinguish it from the scalar in (3). At the physical point the horizontal derivative is $dP_0/ds$ plus continuous evaluations of the horizontal integral and its conjugate. With the moving state close to its reference at $p$, the first two entries of $dP_0/ds$ therefore differ from their reference values by
$$
                              t_n V/2+o(1).                       \tag{8}
$$
In this section the small errors can be made uniformly as small as desired by reducing $\delta$ and then taking $n$ large. To see the needed state control, start in a fixed small neighborhood of the reference. The nonzero outer derivative entry before contact and the invertible two-row system after contact, as used below, bound all coordinate and integral derivatives by a constant times $1+|\nabla G_n|$. This is bounded by (4). The starting distance is $O(\delta)+o_n(1)$ and the path has length $2\delta$. Thus the state remains arbitrarily close, while the vertical coordinate before contact or the inner coordinate after contact stays on its required side. The bounds use derivative evaluations on smaller bidisks as in (7)–(8) of that proof. They apply uniformly at the moving inner edge from the fluid side.

Before first contact with the conjugated inner boundary, the derivative equation (9) there gives, after subtraction at the reference and multiplication by two,
$$
                   t_n V=-\frac B\lambda(v'+\lambda^2)+o(1).
$$
By (3), $t_n=o(1)$ there and $v'=-\lambda^2+o(1)$. Thus contact must occur by $s=p+\delta/2$. Indeed the initial value is $a+\lambda^2\delta+O(\delta^2)+o_n(1)$ and the real derivative points strictly into the conjugated solid, with imaginary derivative small. The contact location is $p+o(\delta)$ in the sense that its distance from $p$ divided by $\delta$ tends to zero in the successive limits $n\to\infty,\delta\downarrow0$. We only need the stated upper bound. By continuity up to first contact the derivative estimates still hold there.

At contact introduce the second zero $(I,v)$ with $I=\bar v$ initially, exactly as in the one-sided step of Section 3 of the cluster proof. The reference derivatives are $I'=\lambda^2$, $v'=-\lambda^2$. The initial derivatives are close since $t_n=o(1)$ at contact. The two-row minor is invertible by (3), including in the inverse parameter $I$ initially, so the one-sided integration starts the system into the fluid. After contact, subtract the reference from (10) of that proof. Twice the first column equals $A$ at the reference and twice the second equals $A-B/\lambda$ because the anchored vertical terms cancel. Thus
$$
       t_n V=A(I'-\lambda^2)+(A-B/\lambda)(v'+\lambda^2)+o(1),
$$
whence
$$
                  I'=\lambda^2+t_n(\alpha+\lambda\beta)+o(1),
          \qquad v'=-\lambda^2-t_n\lambda\beta+o(1).                \tag{9}
$$
These equations do not require $v'$ to remain nonzero after contact. By (3)–(4) we have $\Re I'\ge 3\lambda^2/4$ and $|I'|\le C$ for sufficiently small errors. The inner graph in the rotated coordinates has arbitrarily small slope on the short patch by $C^2$ convergence and small $\delta$. Consequently the derivative of the horizontal distance of $I$ into the fluid is at least $\lambda^2/2$. This proves the side condition for continuation, with distance at least $\lambda^2\delta/4$ in that graph coordinate at $p+\delta$. As in the cluster proof the identities transport the actual remaining two horizontal integrals by linear equations. In particular all four physical entries are uniformly bounded on each of these rays, without estimating the last two derivatives in (4).

**Closing the sector.** Fix such a $\delta$. The inner arc at $p-\delta$ is controlled for all four rows by the starting continuation. On the outer arc at $p+\delta$ there is a fixed fluid neighborhood for large $n$. Thus the first two physical derivatives are bounded by interior estimates, with a constant now allowed to depend on $\delta$. Starting from the end of one midpoint ray, the two-zero equations continue on a short angular interval of fixed positive length in that arc. Indeed the inverse minor and state have fixed margins and the coordinate $I$ has just gained a fixed margin on its fluid side. The derivative bound used for (8) with the new interior estimate preserves all these margins on a sufficiently short interval. This yields uniform bounds on all four physical rows there as well. Only the physical values need agree with those from a different ray.

Choose two distinct angles strictly inside the selected interval with angular separation smaller than this last length, and midpoint rays tending to each of them. Together with the two circular arcs they bound a sector containing a fixed disk about an intermediate point of the critical circle. Reduce the angular separation and $\delta$ as needed so the sector fits in a disk of radius less than one, taking the separation after fixing $\delta$. The four rows are bounded on its perimeter and vanish on the material inside. Comparison in the fluid with a fixed positive cosine on the disk bounds both signs of each row throughout. This supplies all four local bounds about a first hit, including the two rows for which no a priori estimates were used in (4).

The last two paragraphs of Section 4 of the cluster proof now apply. In detail use an intermediate ray satisfying the initial access tests, a point just before its hit inside the disk, and a segment to the nearest moving material. The local comparison of gradients at the first small derivative change forces the **full** limiting value vector into the outer derivative line or into the complex span of both derivative columns. Both are excluded by [the four-row radial test](weak-obstacles-at-every-exterior-radius.md), Section 2. This is the required contradiction.

**What worked.** Two effects have to be combined. Rotation of the comparison problem makes the possibly large change of gradient a nonnegative multiple of the limiting value along the midpoint rays. A determinant average supplies an interval where exactly this change moves the inner coordinate farther into the fluid. It is enough to cross on two nearby rays.

**Limit.** The proof uses symmetry of the thin layer itself, with arbitrarily complicated geometry allowed elsewhere subject to the hypotheses. It does not cover arbitrary angular placements or general central walls.

The [checks](check_periodic_crossing.py) certify the interval inequalities and test the complex angular sums and the signs of the two derivative equations. The path continuation and limiting estimates are analytic parts of the proof.

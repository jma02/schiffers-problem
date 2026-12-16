# Two prescribed nonparallel waves for any number of nonzero simple poles

**Theorem.** Let the exterior of a planar sound-soft obstacle $D$ be the image of $|z|>1$ under
$$
 f(z)=az+b+\sum_{j=1}^N\frac{c_j}{z-p_j},\qquad
 a c_j\ne0,\quad 0<|p_j|<1,\quad p_j\ne p_l\ (j\ne l),                       \tag{1}
$$
where $N\ge1$ is arbitrary and the map is regular and injective on the closed exterior in the sphere. Fix $k>0$ and any $d_1,d_2\in S^1$ with $d_1\ne\pm d_2$ before either measurement. If a bounded sound-soft obstacle $D'$ with $C^2$ boundary and connected exterior satisfies
$$
        u^\infty_{D'}(\hat x,d_j)=u^\infty_D(\hat x,d_j)
                     \quad(\hat x\in S^1,\ j=1,2),
$$
then $D'=D$. The competitor can have several components. No analytic continuation of its boundary is assumed.

The [degree three argument](rational-exterior-degree-three.md) used up all the available growth at two poles. With more poles that count loses information. Instead we work at **one fixed pair** of lifted ends. For each value of one coordinate along a suitable path, we will find a value of the other at which all the measured fields vanish. These choices can jump between branches. Only the trace in the first, continuously varying coordinate is integrated along the path.

## 1. Reduction to one pair of ends

Suppose $D'\ne D$. We use the [paired cusp theorem](paired-cusps-of-a-common-zero-curve.md) and the [ordinary pole theorem](every-ordinary-pole-requires-a-finite-coordinate.md). We recall precisely the input. In independent complex coordinates, translated at the rim point corresponding to $1$, put
$$
       X=A(t)=f(1/t)-f(1),\qquad Y=B(u)=\overline{f(\bar u)-f(1)}.
$$
An arc of common zeros off the original rim is reached by continuation of the two total fields and their physical conjugates. Consider its irreducible complex curve on the product of the two universal covers of the sphere punctured at $0,\infty,\bar p_j,1/p_j$. Take the normalization of that curve. Both projections are nonconstant. The normalization map into the product is proper over compact sets since the component is closed and normalization is locally finite and proper.

On a disk covering the normalization, the positive harmonic height of any fixed lift of $t=0$ represents a nonzero singular measure $\mu$. By (1) of the ordinary pole theorem there is a fixed second lift, at $u=1/p_j$ for some $j$, whose height measure $\nu$ has nonzero common part with $\mu$. We now keep just these two lifts.

Put $y_0=B(1/p_j)$. Since $A$ has a simple pole at zero and $B$ is regular with nonzero derivative at $1/p_j$, we have independent logarithmic charts
$$
                   z=\log X,\qquad v=-\log(Y-y_0).                         \tag{2}
$$
They contain full right half-planes on the two covers. The imaginary parts keep track of turns. Write $\mathcal S$ for the part of the normalization over this product of half-planes. Throughout $\mathcal S$ all four continued fields vanish. Compact subsets of the product have compact inverse image there.

We will use that for arbitrarily large fixed constants $C_0,C_1$, there are points of $\mathcal S$ with both real parts arbitrarily large and
$$
       \Re z-C_0-C_1\log|z|-C_1\log|v|>0 .                                  \tag{3}
$$
Here is a short verification. Let $Z,V$ be holomorphic right half-plane functions on the parameter disk whose real parts are the two lifted heights. On the two charts $z=Z+O(1)$ and $v=V+O(1)$ by the nonzero regular factors between the cusp parameters and $1/X,Y-y_0$ respectively, with fixed logarithms on each lift. Both real parts tend radially to infinity almost everywhere for the common part of $\mu,\nu$. Moreover $\log(1+Z)$ and $\log(1+V)$ have bounded imaginary parts and belong to $H^2$ of the disk. Indeed on every centered circle the real and imaginary parts after subtracting the central value have the same mean square. The real parts thus have absolutely continuous representing measures, by weak compactness in $L^2$. Their ratios to $\Re Z$ tend radially to zero at $\mu$-almost every point. This follows by differentiating each absolutely continuous measure relative to $\mu$ on centered arcs and integrating the inequalities on small arcs against the decreasing Poisson kernel, since $\Re Z\to\infty$ there. This proves (3).

We also recall the estimates from [the trace formula](rational-exteriors-and-algebraic-arcs.md), [the compact path bound](rational-exterior-degree-two.md) and [the one-turn inequality](atomic-approaches-to-extra-poles.md). A signed incident plane, normalized at the translation point, is $e^{\alpha X+\beta Y}$ with $(\alpha,\beta)=\pm(ik\bar d/2,ikd/2)$. The four signs and directions give $\max\Re(\alpha X)\ge c|X|$ for a fixed $c>0$. In the two charts, compact access followed by turns at cutoff circles and radial segments gives the following bounds.

* After subtracting the plane, the horizontal trace up to $X$ has $\log^+$ modulus at most $C(1+|\Im z|+\sqrt{|X|})$. The analogous vertical bound up to $Y$ is $C(1+|\Im v|+e^{\Re v/2})$. The physical vertical coordinate stays bounded. The imposed turns add at most $C(1+|\Im z|+|\Im v|)$ to the compact path lengths.
* The vertical total trace $L(v)$ at $X=0$ splits as $g(v)+l(Y)$, with $l$ bounded holomorphic near $y_0$. On every sufficiently far vertical segment of length $2\pi$,
$$
        |g(v+2\pi i)-g(v)|\le C\int_0^{2\pi}|g(v+i\theta)|\,d\theta .       \tag{4}
$$
The constant is independent of the starting turn. Indeed $g$ is the vertical trace of a solution entire in $X$ vanishing at $X=A(u)$. Freeze this last value at the start of the turn. At the end it is the same value. Subtract the two zero formulas and integrate the added vertical integral by parts. The frozen argument is $O(e^{\Re v})$ and the vertical length is $O(e^{-\Re v})$, giving (4) as in Section 3 of the one-turn proof.

Write $x=\Re v$, $h=\Re z$. Take half-planes $x>x_0>1$, $h>h_0>1$ within the charts. Define
$$
                 w(z,v)=z-C_0-C_1\log z-C_1\log v
$$
with the usual logarithms on the right half-plane, say $C_1=4$. We can choose $C_0$ so large that at all points of $\mathcal S$ with $\Re w>0$,
$$
                 h\le x/2+C,\qquad 0<\Re w\le (x-x_0)/2 .                 \tag{5}
$$
Indeed the scattered field at a joint zero has log positive modulus at most $C(1+|\Im z|+|\Im v|+e^{h/2}+e^{x/2})$ by the integrated trace formula, since its kernels cost only polynomial factors times $\exp(C e^{h/2})$. The growing signed plane has log modulus at least $ce^h-O(1)$. For $\Re w>0$ we have $|z|,|v|\le e^{h/4}$ and $h>C_0$. Absorbing the smaller terms gives the first assertion with constant independent of $C_0$, then the second by increasing $C_0$. We take $C_0>h_0+1$.

## 2. Choosing a point and a slope

On $x>x_0$ define
$$
     U(v)=\max\big(\{0\}\cup\{\Re w(z,v):(z,v)\text{ comes from }\mathcal S\}\big).
$$
For $v$ in a compact set, (5) and $|z|\le e^{h/4}$ confine all positive candidates to a compact subset of the product of charts. The projection to $v$ is locally a finite branched map at each such point. Hence the maximum exists and $U$ is continuous and subharmonic. In detail, compactness gives upper semicontinuity, while the open mapping theorem at any positive maximizing point gives lower semicontinuity. For the mean inequality at such a point take a local parameter $\tau$ in which $v-v_*=\tau^m$. Average $\Re w$ on a small $\tau$ circle and dominate by $U$ on the corresponding $v$ circle traversed $m$ times. At zero the inequality is immediate.

By (3) and (5), $U$ is nonzero and bounded between zero and $(x-x_0)/2$. Its least harmonic majorant on this half-plane is
$$
                         q(x-x_0),\qquad 0<q\le1/2.                         \tag{6}
$$
To see this, exhaust by half-disks centered at $x_0$ and use the increasing harmonic replacements with value zero on the diameter. The limit is harmonic and lies between zero and $(x-x_0)/2$. Its odd reflection across the diameter line is entire harmonic of at most linear growth, hence affine by the interior derivative estimates. This gives (6).

There exist $v_0$ with $r=\Re v_0\to\infty$, $|\Im v_0|\le 2r$ and
$$
                     U(v_0)=q(r-x_0)-o(r).
$$
Indeed at $x_0+1$ the harmonic replacements of the nonnegative deficit $q(x-x_0)-U$ tend to zero. On the semicircle of radius $s$ about $x_0$ the harmonic measure density in the angular variable at that point is the difference of the disk Poisson kernels at $1/s$ and $-1/s$ in scaled coordinates, divided by $2\pi$. It is bounded below by $c/s$ on $|\theta|\le\pi/4$ by direct subtraction. Thus some point in that interval has deficit $o(s)$.

For each such $v_0$ maximize
$$
         U(v)-q(x-x_0)-\frac{\epsilon}{r}|v-v_0|^2
$$
on the half-plane, taking $\epsilon\to0$ slowly enough that the deficit at $v_0$ is $o(\epsilon r)$. The maximum is interior and attained at $v_c=v_0+o(r)$ by the quadratic penalty and the zero boundary bound. Choose a maximizing $z_c$ over $v_c$, and set
$$
            R=\Re v_c,\qquad H=\Re z_c,\qquad T=e^H.
$$
We have
$$
 qR-o(R)\le H\le R/2+C,\qquad |\Im v_c|=O(R),\qquad |z_c|\le e^{H/4}.       \tag{7}
$$
Expansion of the penalty gives for every point of $\mathcal S$
$$
 \begin{aligned}
 F(z,v)&=w(z,v)-w(z_c,v_c)-a_c(v-v_c),\\
 \Re F&\le \epsilon_R |v-v_c|^2/R,\qquad
 a_c=q+2\epsilon\,\overline{(v_c-v_0)}/r=q+o(1),\quad
 \epsilon_R=\epsilon R/r\to0 .                                             \tag{8}
 \end{aligned}
$$

## 3. Finding zeros along straight segments

We give the projection argument in detail. Put $\delta=\sqrt{\epsilon_R}+R^{-1/3}$. For any $0<d\le R-H$ call $v$ accessible at scale $d$ if there is a point of $\mathcal S$ over it with
$$
        |v-v_c|<d,\qquad |z-z_c-a_c(v-v_c)|<\delta d.                     \tag{9}
$$
For each fixed $0<\theta<1$, the set of inaccessible points in $|v-v_c|\le(1-\theta)d$ has projections onto the real and imaginary axes of lengths $o(d)$, **uniformly in $d$**.

Take the component in the normalization of (9) containing the chosen point. It has compact closure inside the product charts. Indeed $\Re v\ge H$ there and
$$
             \Re z\ge H-(q+o(1))(R-H)\ge q^2R-o(R).
$$
Both imaginary parts lie in bounded intervals for each fixed center and scale. Compactness now follows by properness over the product. On this closure
$$
          |F-(z-z_c-a_c(v-v_c))|\le C_q d/R
$$
by integrating the logarithmic derivatives along straight segments in the right half-planes. In particular on the side $|z-z_c-a_c(v-v_c)|=\delta d$ we have $|F|\ge\delta d/2$. Set $b=2\epsilon_R d^2/R>0$. The function
$$
                       B=3\,\Re\sqrt{b-F}/\sqrt{\delta d}
$$
is positive harmonic on the component by (8), is at least one on this side since $\Re\sqrt{b-F}\ge\sqrt{|b-F|/2}$, and is $O(\sqrt{\epsilon_R/\delta})=o(1)$ at the center. Here $b=o(\delta d)$ uniformly.

Scale to $\zeta=(v-v_c)/d$ in the unit disk. Let $K$ be the compact set in $|\zeta|\le1-\theta$ missed by this component. It suffices to estimate the projections of $K$. If its real projection has length $m>0$, place a probability measure on $K$ projecting to normalized length on that projection. For example choose the lowest point in each vertical fiber, a Borel choice by compactness. The disk Green potential
$$
             P(\zeta)=\int_K\log\left|\frac{1-\bar w\zeta}{\zeta-w}\right|\,d\sigma(w)
$$
is harmonic off $K$, tends to zero at the unit circle, is at least $-\log(1-\theta)>0$ at zero, and is bounded above by $1+\log(4/m)$. The last bound follows from $\log(2/|\Re\zeta-\Re w|)$ by integrating on the centered interval of length $m$ which maximizes the integral. On the component, $P((v-v_c)/d)$ is harmonic, bounded by this constant on the side, and zero in the limit on the rest of the boundary. By the maximum principle it is at most $(1+\log(4/m))B$. At the center this forces $m=o(1)$ uniformly. Interchange the axes to finish the proof of the projection assertion.

In particular on a rectangle in this smaller disk we may select any horizontal line whose height avoids the imaginary projection of $K$ and every point on the line in that rectangle is accessible. The analogous statement holds for vertical lines. We require no single branch over a line.

## 4. A path ending in one turn

Fix one of the measured fields with exponent $\alpha$. Write $v=v_c-s+i y$, where $s,y$ are real. Choose $|\theta_*|\le\pi/q$ so $\alpha e^{z_c+i q\theta_*}=|\alpha|T$. Let $\eta=1/10$. We construct a polygonal path of length $O_q(R)$ in this plane. Every point admits a choice of $z$ giving a joint zero. The starting point satisfies
$$
             1.4H\le \Re v\le 1.5H,\qquad |\Im v|=O_q(R),                  \tag{10}
$$
and throughout the path $\Re v\ge1.4H$. The path ends with a vertical segment
$$
       s=s_e=o(1),\qquad y_b\le y\le\theta_*+2\pi+\eta,\qquad
              \theta_*-2\eta\le y_b\le\theta_*-\eta.                        \tag{11}
$$
The choices will satisfy $|X|\le C_q T$, $|z|\le |z_c|+O_q(R)$ throughout. Before the vertical segment there is a fixed $\gamma>0$ with
$$
                 \Re(\alpha X)\le (1-\gamma)|\alpha|T,                    \tag{12}
$$
and on (11) uniformly
$$
            \Re(\alpha X)/(|\alpha|T)=\cos(q(y-\theta_*))+o(1).             \tag{13}
$$

For the construction put $L_0=R-1.5H$, $\ell_j=2^{-j}L_0$, stopping at the index $j_*$ where $2\le\ell_{j_*}<4$. By (7), $L_0$ tends to infinity. Use
$$
   d_j=(1+q/4)\ell_j,\qquad
   \ell_j/3\le s\le (1+q/32)\ell_j,\qquad |y|\le q\ell_j/32 .               \tag{14}
$$
These rectangles lie in $|v-v_c|\le (1-q/16)d_j$ by the triangle inequality. Also $d_0\le R-H$ by (7). Choose a horizontal line in each rectangle avoiding the bad projection of Section 3. Choose $s_j'$ in $[\ell_j,(1+q/32)\ell_j]$ so the vertical line there avoids the bad projections of rectangles $j$ and $j-1$ for $1\le j\le j_*$. This is possible because both lengths are $o(\ell_j)$ uniformly. The line lies in the overlap in the $s$ coordinate. Start at $s_0'=L_0$ on the first horizontal line. Follow the horizontal lines toward decreasing $s$, switching to each successive line by a vertical segment at $s_j'$. On a connector the union of the two rectangles contains the entire segment since their $y$ intervals are centered at zero. In the last rectangle continue to some $s_f\in[0.7\ell_{j_*},0.8\ell_{j_*}]$.

At all these points (9) implies $\Re z\le H-qs/2$ for large $R$, since $s\ge\ell_j/3$ and $a_c=q+o(1)$. This gives (12) on this part. The sum of the rectangle diameters is $O(R)$. We finish using a fixed disk of radius $d=100(1+1/q)$ centered at $v_c$. Its half-radius disk contains the rest of the construction. Choose $s_f$ as above avoiding the bad real projection for this disk, then move vertically to $y_b$ as in (11) avoiding the bad imaginary projection. Move horizontally there to $s_e=o(1)$ avoiding the bad real projection, and follow (11). These choices are possible since both projected lengths are $o(1)$ on this fixed scale. Everywhere on the final three segments
$$
                      z=z_c+q(-s+i y)+o(1).
$$
On the first, $s_f$ is bounded away from zero. On the second, $s\ge-o(1)$ and $\cos(q(y_b-\theta_*))$ is bounded away from one. This proves (12) and (13), as well as the asserted size bounds. The construction works even if neighboring points have unrelated choices of $z$. The path is continuous in the one variable $v$.

## 5. Comparing the trace to its maximum

Use the integrated characteristic formula (9) of the [algebraic arc proof](rational-exteriors-and-algebraic-arcs.md) for the scattered field. Write $h_L(v)=L(v)-e^{\beta Y}$ and $J(w)=\sum_{n\ge0}(-k^2 w/4)^n/(n!)^2$. Reach (10) by a fixed access to the second end, turns at the cutoff circle and a radial segment. Then follow the path in Section 4. At any point of the path, use a horizontal history to the chosen $X=e^z$ independently. The zero equation is
$$
     h_L(v)+\int_{\text{path up to }v} X J'(X(Y-W)) h_L(v')\,dW
            =-e^{\alpha X+\beta Y}+O(\exp(o(T))),\qquad W=y_0+e^{-v'}.      \tag{15}
$$
In this integral $X$ is frozen at its endpoint value. The error is uniform. Indeed the vertical prefix up to (10) costs at most $C(1+R+e^{0.75H})$ in the positive logarithm of the modulus by Section 1. The horizontal scattered trace costs at most $C_q(1+|z_c|+R+\sqrt T)$. The kernel bounds for the two prefixes contribute at most polynomial factors in $T,1+|z_c|,1+R$ times $\exp(C_q\sqrt T)$ since $Y$ and the vertical history stay bounded. All these log costs are $o(T)$ by (7). The same bounds apply to the anchor terms of the characteristic formula.

On the continuous path itself we have
$$
 |X(Y-W)|\le C_q T e^{-1.4H}=o(1),\qquad
             \int_{\rm path}|dW|\le C_q R e^{-1.4H}.
$$
Thus the absolute value of the integral in (15) is bounded by $o(1)M$, where $M$ is the maximum of $|h_L|$ on the path. This uses only boundedness of $J'$ at zero. In particular no variation estimate for the choices of $z$ is required.

At $y=\theta_*$ on (11), equation (15) and (13) give
$$
                         M\ge\exp((|\alpha|-o(1))T).
$$
By (12), (13) and (15), the ratio $|h_L|/M$ tends uniformly to zero before (11) and on the portion of (11) with $|y-\theta_*|\ge\delta_0$, for every fixed $\delta_0>0$. Indeed the cosine on $[-2\eta,2\pi+\eta]$ in the variable $y-\theta_*$ has its unique maximum at zero after multiplication of its argument by $q\in(0,1/2]$. The difference $g-h_L$ is bounded by the splitting in Section 1. Pick a point of maximum $|h_L|$. It therefore lies on (11) at $y_m=\theta_*+o(1)$, and $|g|/M\to1$ there.

Apply (4) starting at this last point. The full turn lies in (11). After division by $M$ the left side tends to one, since the endpoint is away from the maximum. On the right the ratio is bounded by $1+O(1/M)$ and tends to zero at every fixed positive displacement. Dominated convergence gives zero, a contradiction. This rules out the required pair of lifts, and proves the theorem.

**What worked.** A quadratic upper bound at one maximizing pair controls the two projections of the set where a nearby zero might be unavailable. We only integrate the vertical trace. This permits a path assembled from straight lines while the horizontal choices need no continuity. The small physical length of the path makes the entire integral negligible at the scale of its maximum.

**Where this stops.** The reduction to this pair of ends uses nonparallel directions and a rational map with distinct nonzero simple poles. Neither an arbitrary smooth true boundary nor an antipodal pair of incident directions is covered. The number of poles may be any positive integer, $k$ may be arbitrarily large and the walls may touch.

[Checks](check_turn_path.py) test the harmonic barrier, the rectangle overlaps and margins, the trace scales and the strict loss after a turn. They are checks of the proof's inequalities, not simulations of an obstacle pair.

# Arbitrarily many radial intervals in a shrinking layer

Work in the plane with the full complex far fields of sound-soft solids. Use closed material, $C^2$ boundaries and connected exteriors. Scale lengths by $k$, so $k=1$. Compare
$$
      K_n\cup A_n,\qquad W_n\cup A_n,
$$
where for $0<a<b<c$ and $\eta_n,\epsilon_n\downarrow0$,
$$
 \overline B_{a-\eta_n}\subset K_n\subset\overline B_{a+\eta_n},
 \quad
 \overline B_{b-\eta_n}\subset W_n\subset\overline B_{b+\eta_n},
 \quad
 A_n\subset\{c-\epsilon_n\le |X|\le c+\epsilon_n\}.
$$
No radial assumption is made on the central solids.

**Theorem.** Take $a,b$ at the [crossing of orders 1 and 20](two-prescribed-annulus.md). Any two fixed distinct incident directions, including opposites, distinguish these obstacles for all sufficiently large $n$ under the following condition on $A_n$. There is **no component count restriction** and no lower bound on the angular widths or gaps.

Write $x=c\arg X$, $y=c\log(|X|/c)$ and $s=2\epsilon_n$. Suppose there is a graph $y=f_n(x)$ with $|f_n|\le s$ and uniformly bounded Lipschitz constant. Each occupied vertical section is an interval
$$
                [f_n(x)-p(x), f_n(x)+q(x)],\qquad p,q\ge0.
$$
The condition at $l(x)=\max(p,q)>0$ is
$$
  \min(p,q)\ \ge\
   \frac{\alpha_n l(x)}{(1+\log(2s/l(x)))^\tau},\qquad
  0<\alpha_n\le1,\qquad s\log(1/\alpha_n)\to0,\qquad 0\le\tau<1 .       \tag{1}
$$
Here $\tau$ is fixed. Singletons on the graph are allowed, and we set $l=0$ on empty sections. For large $n$ all the material has $|y|\le s$.

For example, intervals centered at $|X|=c$ in ordinary radial distance satisfy (1) with $f_n=0$, $\tau=0$ and $\alpha_n=1/2$ for all large $n$, by the mean value theorem. At $\tau=0$ even $\alpha_n=\exp(-1/\sqrt{s})$ is allowed. At positive $\tau$ a uniform lower bound on the ratio within each layer is unnecessary.

For general $a,b,c$ the same result holds for $N$ fixed directions distinct up to sign if $2N\ge t+2$, where $t$ is the dimension of the real Dirichlet eigenspace at one in $a<|X|<b$ restricted to those functions whose radial continuations vanish at $c$. In particular one wave suffices if $t=0$.

The [previous interval theorem](radial-intervals-with-arbitrarily-small-gaps.md) allows even one-sided sections but assumes $s\log(2+m_n)\to0$ for the component count $m_n$. Here we replace its count argument by a local estimate. The point is that a long interval on a ray supplies part of a vertical cut. The highest nearby endpoint and the lowest nearby endpoint need not lie on that same ray. Two short horizontal segments suffice to join the three rays.

## 1. Estimate needed between the two sides

We use the reduction and the scalar estimates in [Sections 1–3 of the previous interval theorem](radial-intervals-with-arbitrarily-small-gaps.md), called the radial proof. We give the details of the replacement for its Sections 2–3. Work in either choice of sign of $y$, interchanging $p,q$ and reflecting $f_n$ when necessary. On a fixed open interval the real solution $v=v_n$ satisfies
$$
       \Delta v+V(y)v=0,\qquad V(y)=\exp(\pm 2y/c)
$$
in the fluid, with zero trace on the material and zero extension there. The undivided solution is bounded near the line. Above the line its compact limit has zero trace and strictly positive upward derivative. Below the line $v/h$ has a compact limit for $h=h_n\downarrow0$, with $|v|/h\le C|y|^{-P}$ for $y\le-6s$ near the line. We use the doubling estimate of the radial proof in clear fluid disks below or accessible from below. Only chains of these disks are needed. We return to the auxiliary solutions at the end.

Put
$$
 H=\log(1/h),\qquad u=(-v/h)_+,\qquad
 M(x)=\max_{-16s\le y\le2Ds} u(x,y).
$$
We always work inside compact subintervals, leaving a fixed margin. By (3) of the radial proof, for some fixed $D\ge8$ and $\lambda,\kappa>0$,
$$
 v\ge\lambda y\quad(Ds\le y\le y_0),\qquad
 hM(x)\le \exp(-\kappa/s).                                           \tag{2}
$$
These comparisons use no geometry inside the strip. The second uses comparison with decaying exponentials in a strip with positive upper data and lower data of size $O(hs^{-P})$ when $H\ge\kappa_1/s$ for a fixed $\kappa_1>0$. As in the radial proof we may assume this last bound on $H$ by subsequences. If $sH\to0$, the undivided bound alone gives the local conclusion by [Section 2 of the interval argument](a-finite-number-of-pieces-in-a-thin-layer.md).

Fix
$$
               \tau<\gamma<\eta<1 .
$$
Suppose $j=\log M(x_*)\ge A\log(1/s)$ for a sufficiently large fixed $A$, and set
$$
            J=\min(j,H-j),\qquad L=sJ^{-\gamma},\qquad W=sJ^{-\eta}.
$$
In particular $J\to\infty$. The main claim is that there are constants $\delta>0,C>0$ such that, whenever
$$
             J\ge T=(s\alpha_n)^{-2/(\gamma-\tau)},                    \tag{3}
$$
there is another point with
$$
       |x'-x_*|\le C L,\qquad
       M(x')>\exp(j+\delta\alpha_n J^{1-\tau}).                       \tag{4}
$$

To prove this, suppose $M\le B=\exp(j+\delta\alpha_n J^{1-\tau})$ throughout $|x-x_*|\le 10L$, with $0<\delta\le1/8$ to be fixed. Allow also the slightly larger vertical range $-17s\le y\le(2D+1)s$. The same bound holds there by (2) and the power bound below, taking $A$ large. We build cuts from the bottom to the top on each side of $x_*$ with $u=o(e^j)$ on the cuts. All little-oh estimates below are uniform along sequences satisfying (3).

## 2. How to bound a vertical segment with clear space on one side

We record the details because the useful intervals of free space may be extremely short. A chain of $m$ overlapping disks from depth $-8s$ to a point in the fluid, with radii changing by bounded factors and fixed small steps relative to radii, gives
$$
                     u\le C s^{-P}\exp(C_1 m).                       \tag{5}
$$
We require a fixed large enlargement of each disk to be in the fluid. This follows from the power bound at the start and successive doublings in physical coordinates, using the bounded local metric distortion. From above, on any such chain inside our box, use the positive solution $v+4hB\psi$, where $\psi''+V\psi=0$, $\psi(0)=1$, $\psi'(0)=0$. It has $1/2\le\psi\le2$ for large $n$. Starting at $3Ds/2$, Harnack's inequality and (2) give
$$
                     v\ge c_1s\exp(-C_1 m)-8hB.                     \tag{6}
$$
Constants can be enlarged for either chain. Since $hB\le\exp(-7(H-j)/8)$, for some sufficiently small fixed $\mu>0$, $m\le\mu J$ gives $u\le e^{j/2}$ from (5) or $u=0$ from (6). Here $J\le j,H-j$, and $A$ is chosen large.

The following observation lets us go all the way to a tip. Suppose that for a point $z$ and each radius $d$ between $d_0$ and $d_1$ a fixed positive fraction of the disk of radius $d$ at $z$ has $u\le e^{j/2}$. Suppose the disks are inside the enlarged box. Then
$$
        u(z)\le C e^{j/2}+C B(d_0/d_1)^\zeta                         \tag{7}
$$
for some $\zeta>0$ depending on the fraction. Indeed $\Delta u\ge -Vu$ in distributions, also across the material by convex truncation and the zero trace. If $S(d)$ denotes the supremum on the disk, apply the disk mean inequality at every point within $d/4$ with averaging radius $3d/4$. Use the small fraction in the concentric disk at $z$ of radius $d/2$, contained in each averaging disk. The defect from $-Vu$ is at most $C d^2 S(d)$ by adding a quadratic. Thus $S(d/4)\le(1-c_2)S(d)+C e^{j/2}$ for $2d_0\le d\le d_1$ and small $s$, proving (7) by iteration. No lower bound on the size of a piece of material near $z$ was used.

## 3. Building the cuts

On each side choose a block of length $2L$ between distances $2L$ and $4L$ from $x_*$. Write $f=f_n$. We can find an abscissa $x_0$ in the block or within $o(L)$ of it, and a choice of horizontal orientation, with
$$
         l_0=l(x_0),\qquad
         l(x)\le2l_0\quad(x_0\le x\le x_0+W) .                      \tag{8}
$$
We have written the chosen orientation as increasing $x$. Indeed, if the maximum in the block is at most $W$, take a maximizing point and use the longer side. The maximum exists by compactness of the material and continuity of $f$, with $l=0$ on empty sections. Otherwise start with $l_0>W$ and, as long as necessary, move by at most $W$ to a point with more than twice the current value. This takes $O(1+\log J)$ steps since $l\le2s$, and $W(1+\log J)=o(L)$. This also proves (8) in that case.

Take a small constant $\beta>0$ and a large constant $K>1$ chosen below. First suppose $l_0>s\exp(-\beta J)$. Put
$$
                          r=K l_0/J .
$$
We have $r=o(W)$. In $[x_0,x_0+r]$ take a point of highest material $(x_+,y_+)$ and one of lowest material $(x_-,y_-)$. We claim that for some $c_3>0$
$$
 \begin{array}{ll}
 u(x_+,y)\le C e^{j/2}+C B e^{-c_3J} & (y_+\le y\le2Ds),\\
 u(x_-,y)\le C e^{j/2}+C B e^{-c_3J} & (-16s\le y\le y_-).
 \end{array}                                                        \tag{9}
$$

For the first line consider a point $z$ on that upper segment with height at most $Ds$, since higher points already have $u=0$. Inside the interval of width $r$, at least one side of $x_+$ has length $r/2$. From $z$ a fixed cone going up and into this side is clear to scale $r/8$, since every material height there is at most $y_+$. At every scale $d$ from $r e^{-\beta J}$ to $r/8$ a disk of radius a fixed fraction of $d$ inside the cone and inside $B_d(z)$ can be reached from above in at most
$$
        C_4\big(1+\log(r/d)+l_0/r+\log(W/r)+s/W\big)                 \tag{10}
$$
steps as in (6). The same holds from below on the lower segment down to $-6s$, with (5). We detail the chain for (10).

* From the small disk enlarge the step size geometrically to a fixed small multiple of $r$ within the clear side, rising or descending into it. This costs $O(1+\log(r/d))$. One can end over the middle of $[x_0,x_0+r]$ at distance at least $r/16$ beyond the starting height in the clear direction.
* In this column move farther by at most $C(l_0+r)$ in steps comparable to $r$ until the vertical distance on the clear side of the graph at $x_0$ is at least $2l_0+C_5r$. Use $C_5$ larger than four times one plus the Lipschitz constant of $f$. This costs $O(1+l_0/r)$, since the starting upper height is at least $f(x_0)$, and likewise below. If the target line at $3Ds/2$ or $-8s$ is reached first, stop.
* By (8), the space above $f(x_0)+2l_0+\operatorname{Lip}(f)(x-x_0)$ in $[x_0,x_0+W]$ is clear, with the corresponding reflected inequality below. Moving diagonally into this space permits step sizes growing geometrically up to a small multiple of $W$, at cost $O(1+\log(W/r))$. Continue vertically to the target line at cost $O(1+s/W)$. At each stage stop early if that line is reached. All steps can use radii a sufficiently small fixed fraction of the available clearance, subdividing steps by a fixed factor. The fixed margins above and below the target lines accommodate the enlarged disks.

The constants in this construction are independent of $\beta,K$. The bound in (10) is at most $C_6(2\beta J+J/K+O(1+\log J)+J^\eta)$. Take $\beta$ small and $K$ large so it is below $\mu J$ for all large $J$. Then (5)–(7) give (9). The unused part of the lower segment is covered by the power bound.

For the case $l_0\le s\exp(-\beta J)$ the whole vertical line at $x_0$ in the strip satisfies (9), with possibly a smaller $c_3$. For points on or above $f(x_0)$ use the clear region above the line of slope $\operatorname{Lip}(f)$ just used, and its reflection otherwise. For
$$
         C_7s\exp(-\beta J)\le d\le W/8
$$
a fixed fraction of $B_d(z)$ is accessible in $O(1+\log(W/d)+s/W)$ steps by moving diagonally and then vertically. Here $C_7$ is a sufficiently large fixed constant depending on the slope. The offset $2l_0$ is absorbed by this choice. This proves the assertion by (7), decreasing $\beta$ in both cases at the outset if necessary. This case covers empty blocks too.

It remains to join the segments in (9) in the first case. Write $f_0=f(x_0)$ and put
$$
             b_0=\frac{\alpha_n l_0}{(1+\log(2s/l_0))^\tau}.
$$
By (1) the central ray at $x_0$ contains material throughout $[f_0-b_0,f_0+b_0]$. Also
$$
                b_0/r\ge c_8\alpha_n J^{1-\tau}\longrightarrow\infty \tag{11}
$$
by (3) and $l_0>s e^{-\beta J}$. Thus the graph differs from $f_0$ by less than $b_0/8$ across the interval of width $r$. On the upper ray the material connects $y_+\ge f_0+b_0$ down to $f(x_+)$, and on the lower ray it connects $y_-\le f_0-b_0$ up to $f(x_-)$. These statements use the interval assumption.

In the rectangle from $x_0$ to $x_+$ with heights $f_0+b_0/4$ to $f_0+3b_0/4$ the two vertical sides are therefore zero. At the middle height $f_0+b_0/2$ we have
$$
                          u\le C B\exp(-b_0/(4r)).                  \tag{12}
$$
In fact with $x_m,y_m$ the rectangle center, a supersolution is
$$
  \frac{B}{\cos 1}\cos(2(x-x_m)/r)
       \frac{\cosh((y-y_m)/r)}{\cosh(b_0/(4r))}.
$$
It dominates on the horizontal sides and is positive throughout. Its Laplacian equals $-3/r^2$ times itself. Comparison follows by the maximum principle on a narrow rectangle, for example by dividing by this strict positive supersolution in the fluid. Intervening material has zero values. Use the reflected rectangle for $x_-$. A rectangle of zero width needs no estimate.

The middle segments in (12), together with the three material segments and (9), form the required cut. In view of (11), choose $\delta$ smaller than both $c_3/2$ and $c_8/8$. Then $u=o(e^j)$ along each cut. All constants were chosen independently of $j$ and $\alpha_n$. The top and bottom of the strip have the same small bound by (2) and the power bound. Between the two cuts comparison with a constant times a positive cosine of the vertical variable (bounded away from zero and with squared frequency above $\sup V$) gives $M(x_*)=o(e^j)$. This contradiction proves (4).

## 4. Summing the distances and applying the estimate

Start at any point in a smaller compact interval with $M\ge s^{-A}$. Whenever (3) holds apply (4). Otherwise use the [growth estimate (4) of the radial proof](radial-intervals-with-arbitrarily-small-gaps.md), which gives a factor $1.01$ within distance $C s/J$. That estimate uses only the section geometry and the upper and lower field estimates. Its proof for a uniformly Lipschitz graph is included there. In particular it does not use a component count.

The logarithms $j$ strictly increase by at least a fixed positive constant. While $J<T$ the total distance is $O(s(1+\log T))=o(1)$, summing reciprocals on either side of $H/2$ separately. For $R=2^mT$, $m\ge0$, the number of steps starting with $R\le J<2R$ is at most
$$
               C(1+\alpha_n^{-1}R^\tau).
$$
Indeed there are at most two intervals of $j$ of length $R$ and each such step increases $j$ by at least $\delta\alpha_n R^{1-\tau}$. Thus the additional distance is at most
$$
 C s\sum_{m\ge0}\left((2^mT)^{-\gamma}
               +\alpha_n^{-1}(2^mT)^{\tau-\gamma}\right)
     \le C' s\left(T^{-\gamma}+\alpha_n^{-1}T^{\tau-\gamma}\right)=o(1).
$$
This is independent of the size of $H$. All steps stay inside the original interval and iteration contradicts (2) for each fixed large $n$. Therefore $M<s^{-A}$ locally. In particular $s\log^+\sup M\to0$. The disk mean argument following (12) of [Section 2 here](a-finite-number-of-pieces-in-a-thin-layer.md) gives local boundedness of $u$ and convergence of $u$ to zero along every sequence tending to the line. That argument uses the bound below the strip, the positive sign above it and this last logarithmic estimate. The limit of $v/h$ on the lower side consequently has nonnegative trace wherever the upper derivative is strictly positive, if the lower limit is continuous up to the line.

For clarity, these are precisely the uses of the geometry in the application of [Section 3 of the radial proof](radial-intervals-with-arbitrarily-small-gaps.md).

* For directions distinct up to sign, project out the $t$ limiting modes with zero trace and take the two remaining real rows as in [Section 3 of the interval argument](a-finite-number-of-pieces-in-a-thin-layer.md). On dividing by the larger gap norm their limiting inner traces $p_1,p_2$ are trigonometric polynomials, not both zero. The sign conclusion for all real projections against the outer normal derivatives $G_1,G_2$ gives $p_1G_2-p_2G_1=0$ identically. That section proves that this trigonometric relation is impossible.
* For opposite incidences the same sign conclusion in the reversed coordinates first excludes a dependence of the exterior limits by the standing wave argument of Section 4 there. When one radial factor vanishes, the [local reciprocity argument](reciprocal-transfer-on-a-sector.md) also uses sector solutions $T_n[\phi]-q_0v_n$ with a fixed real multiplier $q_0$. The measured solution is treated first. For the sector solutions the estimate $|T_n[\phi]|\le C_\phi(v_n+C h\cos(C_2 y))$ on the selected sector, as in Section 4 there, transfers (5) from the measured solution on every lower chain. Indeed the measured absolute value divided by $h$ has the bound in (5) by doubling. The same estimate transfers the lower power bound. The upper argument uses positivity after adding $4hB\psi$ to the chosen signed solution, so no doubling for the auxiliary function is needed. One works on subintervals of strict derivative sign, reversing the sign if needed. Thus the same sector tests and limiting trace equation apply, yielding the [opposite-wave contradiction](opposite-wave-fourier-obstruction.md).

**What worked.** Taking a nearby maximum of the section length makes the cost of crossing the local height proportional to $l_0/r$. Using the height of the full layer in that estimate could cost arbitrarily more. Exponential decay across (12) then gives a gain in the logarithm large enough to sum over every scale.

**What remains.** Alternating tall pieces that reach almost entirely to one side of the graph can violate (1). The two rectangles may then have too little height. The central disk limits and the section hypothesis are also restrictions on the obstacles.

[Checks](check_arbitrarily_many_radial_intervals.py) test the barrier, the distance sums, and explicit examples of height and width scales. They do not test far-field equality.

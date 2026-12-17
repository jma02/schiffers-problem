# A cut from a repeated pole to infinity

Use the rational planar exterior and the normalized curve through a reached off-rim zero arc as in the [finite-side estimate](cost-of-a-repeated-pole-on-the-finite-side.md). The argument needs one measured wave and its physical conjugate. We retain the condition that zero is not a pole of the exterior map $f$. Write
$$
 A(t)=f(1/t)-f(1),\quad B(u)=\overline{f(\bar u)-f(1)},\quad
 s=1/p_j,\quad y_0=B(s),\quad m=m_j,\quad p=k^2/4 .
$$
Fix an ordinary lift over $t=0$ and an additional lift over $u=s$. A lift over $s$ is specified by a path from the rim base $1$ in the punctured sphere to a point near $s$, allowing arbitrary subsequent turns in a small punctured disk. As in [Section 1 of the count](two-waves-and-one-double-exterior-map-pole.md), the lift heights have singular measures on the disk covering the normalized curve.

**Theorem.** Assume $B(0)\ne y_0$. Suppose we can represent the access to $s$ as follows.

* Take a finite succession of loops based at $1$, each in the unit interior or the unit exterior except for its endpoints, avoiding the punctures. Then follow a direct exterior path toward $s$.
* There is a simple cut from $s$ to infinity in the open unit exterior avoiding the exterior loop pieces and the final approach except for the limiting endpoint $s$.

Then the two specified height measures are mutually singular, **regardless of $m$**. One may use any number of interior loops. The cut is required only for the exterior pieces of this representative. The result also holds with the two physical coordinates exchanged. As throughout, the cut and terminal paths can be taken piecewise smooth and straightened in local coordinates near their endpoints.

The point of the restriction is that continuation of a certain series from infinity toward $y_0$ then has at most algebraic growth. On the other hand, overlap of the height measures would force its change after a circuit about $y_0$ to reproduce a rapidly growing trace. The proof below gives the transform and the comparison, including why one can use a sparse sequence of radii.

## 1. Bounds on a sequence of circles

Suppose the measures share a nonzero part and choose a finite positive differentiation ratio $q$. Use (2)–(5) of the finite-side estimate, so $A(u)=e^{mv}$, $Y(v)=B(u)=y_0+c e^{-v}+O(e^{-2v})$. The vertical trace has singular part
$$
      g(v)=M(0,v),\qquad M_{Xv}=-pY'(v)M,\qquad M(e^{mv},v)=0,       \tag{1}
$$
where the first variable of $M$ is entire. Section 3 will specify precisely how $M$ is chosen. By that estimate
$$
                        0<q\le(m-1)/2 .
$$
In particular $m\ge2$. The centers $v_c$ there have $R=\Re v_c\to\infty$, $\Im v_c=o(R)$, and $T=e^{qR+o(R)}$.

Two parts of that proof still give bounds when $q$ is in this range. First, the vertical path construction and (9) there give points $v$ within bounded distance of $v_c$ with
$$
                           \log^+|g(v)|\ge c_1 T                 \tag{2}
$$
for some $c_1>0$. They use only $q>0$, $q\le m/2$. Second, the propagation up to and including (12) there applies at these same slopes. The strict inequality $q>(m-1)/2$ was used only in passing to (13). Thus there are terminal points $v_n$ with $\Re v_n=R$ and $|\Im v_n-\Im v_c|=O(1)$ such that
$$
 \log^+\sup_{|X|\le e^{mR}} |M(X,v_n)|
                         \le \exp(((m-1)/2+o(1))R).                \tag{3}
$$
Indeed use the interval of length $2\pi/m$ where the limiting incident cosine is nonpositive, iterate (12) to $R$ and bound the accumulated log cost by $O(R^2+R e^{(m-1)R/2})$. The good interval estimate (7) there is uniform on the radial segment of $v_n$ down to real part $bR$ with $mb/2<q$. From a fixed small cutoff circle near $s$, move any extra turns there, and then follow the radius. For the part below $bR$ use the crude estimate (4) there and Cauchy's estimate on small disks. Consequently the total variation of $g$ on this whole path costs at most the right side of (3) in positive logarithm. These statements concern just a sequence and use no global finite type at the improved order.

## 2. A series at infinity and its change around the pole

Here $Y$ is a local coordinate on the terminal lift. Define the germ at $w=\infty$
$$
       C_Y(w)=\sum_{l\ge0}
           \frac{l!\,\partial_X^l M(0,Y)}{(-p)^l(Y-w)^{l+1}} .    \tag{4}
$$
For every fixed access the growth of $M$ in $X$ is at most $C e^{C\sqrt{|X|}}$ by the trace decomposition and rectangular integration. Cauchy's estimate on circles of radius $l^2$ therefore gives convergence near infinity. The same holds locally uniformly in the parameter. Differentiating, the terms cancel in pairs by the mixed equation except for the first derivative of $g$, giving
$$
    C_{Y_2}(w)=C_{Y_1}(w)+\int_{Y_1}^{Y_2}\frac{dg(U)}{U-w}.        \tag{5}
$$
On a general path $dg$ denotes the parameter differential, so (5) also holds across a critical point of the coordinate.

Choose a fixed $Y_*$ near $y_0$ on the direct access, and take $Y_n=Y(v_n)$. We record an implication of (3). Let $\mathcal P$ be a fixed path starting far out in the $w$ plane along which $C_{Y_*}$ continues. Suppose the Cauchy integral in (5) from $Y_*$ to $Y_n$ continues along $\mathcal P$ with the following simple geometry. An initial fixed path from $Y_*$ crosses $\mathcal P$ at most transversely at finitely many regular points, and the remaining turns and radial tail lie in a small disk about $y_0$ disjoint from $\mathcal P$. In addition, all residue germs picked up at crossings continue along the rest of $\mathcal P$. Then the continuation of $C_{Y_n}$ along $\mathcal P$ agrees up to $o(1)$ with the following **single-valued** rational function on the path, provided the path misses $y_0$:
$$
       S_n(w)=\sum_{l=0}^{N_n-1}
          \frac{l!\,\partial_X^l M(0,Y_n)}{(-p)^l(Y_n-w)^{l+1}},
          \qquad N_n=\lfloor e^{(m/2-1/4)R}\rfloor.               \tag{6}
$$

To see this, $C_{Y_n}$ is bounded by $\exp(o(N_n))$ in fixed small continuation disks along the path. For the variable tail use the variation bound after (3) and positive separation. The initial integral uses only fixed analytic elements and their continued residues, by the local Cauchy integral formula. For $S_n$ the same bound holds on those disks since $l!|\partial_X^l M(0,Y_n)|\le(l!)^2 e^{-mlR}$ times the supremum in (3). In particular $N_n^2 e^{-mR}\to0$. At infinity, (5) bounds the complete analytic germ by $\exp(o(N_n))$ outside one fixed circle, since all the paths of integration lie in a fixed compact set. Cauchy's estimate for the Taylor series in $(Y_n-w)^{-1}$ therefore gives a tail at most $e^{-c_2 N_n}$ on a farther fixed starting disk. This exponential estimate for $C_{Y_n}-S_n$ propagates along every fixed finite chain of continuation disks, with a possibly smaller positive constant. Indeed apply the three-circles inequality on each larger disk with inner radius in the preceding region of smallness. The outer logarithm $o(N_n)$ is absorbed at each of the finitely many steps. This proves the assertion, also for paths with self-intersections by following the chosen analytic elements.

Let $\gamma$ be a path of continuation of $C_{Y_*}$ from infinity to a point close to $y_0$, avoiding the terminal approach from $Y_*$ to $y_0$. Follow it by a small circle once about $y_0$, crossing this approach just once. Take all variable turns in a smaller disk, as permitted above. Across the fixed transverse crossing the Cauchy integral gains a residue $\pm 2\pi i\,dg/dY$ continued from that crossing. In particular if $C_{Y_*}$ continues on this path, the comparison (6) on the incoming and returned elements gives an identity of germs near the starting point of the circle,
$$
               C_{Y_*}^{\rm after}(w)-C_{Y_*}^{\rm before}(w)
                              =\pm 2\pi i\,g'(w).                 \tag{7}
$$
The prime in (7) is differentiation in $Y$ on the branch from the crossing. In fact the two values of $S_n$ agree exactly, and the two continued values of the tail integral differ only by the **fixed** residue just described. Thus the difference of the two fixed germs in (7), with the residue moved to the left, tends to zero and is identically zero. The continued residue exists on the circle since $g$ continues on the punctured coordinate disk. This calculation does not require $g$ itself to be single valued.

## 3. Continuing from infinity along the cut

We now show that the left side of (7) has at most a pole in a fractional power of $w-y_0$ on the indicated access. We specify the origin of the entire horizontal trace $H(X)=M(X,0)$ at the base $B(1)=0$, as this need not be true for an arbitrary entire trace.

Let $J(z)=\sum_{l\ge0}(-pz)^l/(l!)^2$. The [loop formulas (2)–(3)](../scratchpad2/rational-no-centered-pole.md) give a choice of $H$ which is a finite sum of two kinds of terms:

1. regular Bessel layers on the physical wall, evaluated at vertical coordinate zero,
2. integrals on compact loop paths $\Gamma$ from the specified access, of the form
$$
           \int_\Gamma Q(t)J((X-A(t))(-B(t)))\,dt .               \tag{8}
$$
Here $Q$ is a continued diagonal derivative holomorphic along the path and continuable along every path of the punctured parameter sphere.

For verification, transport the diagonal germ simultaneously along the based loops, retaining the original germ plus changes with small entire horizontal or small entire vertical trace. For an interior loop the change of the original horizontal trace alone is a regular Bessel layer, by the logarithmic period of the physical representation. Moving the second argument around that loop too adds (8) up to a sign. For an exterior loop apply this rule to the vertical trace instead and put the whole change of the original germ in the vertical class. An existing horizontal change continued simultaneously retains its horizontal trace plus a term (8), since the horizontal trace alone is entire. The vertical class stays in that class by the same reasoning. This proves the assertion by induction. Each diagonal derivative used here continues by the diagonal integral equation in the cited proof. For the original vertical trace with the first argument fixed, undoing the extra first-coordinate motion adds an entire function of the vertical coordinate by the same compact path integral. On the final direct exterior access the original vertical trace is regular at $y_0$, as is the vertical class at fixed first argument. This gives exactly (1) and the bounded summand in the finite-side proof, with the stated $H$.

For a single kernel $J((X-d)(Y-e))$ the transform (4) is
$$
         \frac1{e-w}+\int_e^Y
              \frac{\partial_U J(-d(U-e))}{U-w}\,dU .             \tag{9}
$$
Indeed at $Y=e$ the horizontal trace is one, and (5) then proves the formula. For a regular Bessel layer the sources $e$ are on the translated conjugate wall. In (9) at $Y=0$ join them to zero along the wall with bounded lengths. Thus its transform is holomorphic in the open translated conjugate exterior, in particular along the image of the cut by $B$ and through $y_0$.

For (8), set $d=A(t),e=B(t)$ in (9) and integrate against $Q(t)\,dt$. Near infinity the second integral in (9) equals
$$
 K(t,w)\log\frac{-w}{B(t)-w}+L(t,w),
 \qquad K(t,w)=\left.\partial_U J(-A(t)(U-B(t)))\right|_{U=w},
$$
where $L$ is entire in $w$ and holomorphic in the path variable. This follows by subtracting the numerator at $U=w$ before dividing. Use the logarithm zero at infinity. In the first term of (9) we have an ordinary Cauchy integral on $B(\Gamma)$.

Take $\gamma$ toward $y_0$ from infinity along the image by $B$ of the given exterior cut. The exterior univalence makes this an arc in the translated conjugate exterior. The paths may be perturbed slightly within the stated avoidance conditions, keeping their homotopy classes and endpoints. Take the based loops piecewise analytic and avoid critical points of $B$ on their interiors. Choose the cut image away from the finitely many intervening critical values and the images of the deleted points, except for its required endpoints, with only finitely many transverse crossings of the compact interior loop images. Such choices follow by using short polygonal pieces in regular coordinate charts, avoiding the finitely many vertices and tangencies. The loops themselves can be chosen so their images miss $y_0$, since its inverse images are finite. The two exterior paths at $s$ can end along different rays in the $Y$ coordinate.

There are no crossings with images of exterior loop pieces. At a crossing with an interior loop image continue the Cauchy term by adding or subtracting
$$
                 2\pi i\, Q(t(w))/B'(t(w))
$$
on the inverse branch from the crossing. For the logarithmic term the change is an integral of $\pm 2\pi i Q(t)K(t,w)\,dt$ up to the moving inverse point, plus a holomorphic term from a fixed part of the path. These rules follow by deforming a short regular integration arc past the pole, and by the jump of the logarithm across the part swept out. Equivalently use the local integration coordinate $B(t)$ and integrate the logarithmic term by parts before taking its residue.

Every such inverse point stays on the interior side as $w$ follows the rest of $\gamma$, since $B$ takes the unit circle to the boundary of the translated conjugate exterior. Its limit over $y_0$ is not zero by $B(0)\ne y_0$, cannot be a pole of $B$, and is not a pole of $A$ because those besides zero are exterior. It is therefore an ordinary parameter point for $Q,A,B$, possibly a critical point of $B$. The local inverse is meromorphic in a fractional power with finite branching. Thus the residue terms and the variable-end primitives have convergent Laurent expansions in a fractional power at $y_0$, with finite principal part. For the primitives split off the fixed history and integrate the last holomorphic element in the parameter. This also justifies continuation onto a small full circle about $y_0$. The fixed-path terms are regular there up to the already described changes.

Finally transport (4) from the base to $Y_*$ using (5). The direct exterior path avoids $\gamma$ and stops a positive distance from $y_0$, so this adds a regular term on the terminal disk. Consequently both germs on the left of (7) continue on the punctured disk at $y_0$ with at most polynomial growth in $|w-y_0|^{-1}$ and finite branching. Equation (7) gives the same assertion for $dg/dY$ on one branch and hence by continuation on the whole lifted punctured disk. Its primitive $g$ can acquire an additional linear term in the lifted logarithm. At $\Re v=R+O(1)$ and $|\Im v|=O(R)$ this gives $\log^+|g|=O(1+R)$, contradicting (2). This proves the theorem.

**What worked.** The transform (4) replaces propagation of an entire horizontal trace by the Cauchy integral (5). The gap of one half in the two growth exponents leaves room for the single-valued truncations (6), even with increasing numbers of turns on the terminal lift. The [checks](check_repeated_pole_cut.py) test the kernel transform, the sign of the transported derivative and the truncation scales.

**What remains.** An exterior path crossing the cut can introduce a residue on the inverse branch ending at $s$ itself. The derivative there need not have a finite principal part. Also an interior inverse ending at zero would meet the ordinary exterior pole. Neither possibility has been discarded in general.

# A repeated pole loses one power on the finite side

Use the planar sound-soft problem. The exterior of the true obstacle is the image of the exterior of the unit circle by a rational function $f$ regular and univalent there including the rim, with a simple pole at infinity and all remaining poles nonzero and strictly inside the unit disk. We allow arbitrary positive orders $m_j$ at the distinct finite poles $p_j$. Use
$$
 A(t)=f(1/t)-f(1),\quad B(u)=\overline{f(\bar u)-f(1)},\quad
                  s_j=1/p_j,\quad r_j=\bar p_j .
$$
At $u=s_j$ the coordinate $Y=B(u)$ is finite and regular although $A(u)$ has a pole of order $m_j$. We call this the finite side.

Suppose a common zero curve off the rim has been reached as in the [paired cusp proof](paired-cusps-of-a-common-zero-curve.md). Use a disk covering its normalization and the two projections to the covering disks of the sphere punctured at $0,\infty,s_j,r_j$. Use the positive harmonic heights of individual lifts of the punctures there. The measures below are their representing measures on the parameter disk. Take **one incident wave and its physical conjugate**, or a common curve for more prescribed waves.

**Theorem.** Fix a lift over $t=0$ and a lift over $u=s_j$, with height measures $\mu,\nu$ respectively. On their common part, provided the measures are singular with respect to arclength,
$$
                     \frac{d\mu}{d\nu}\le\frac{m_j-1}{2}.          \tag{1}
$$
Here the derivative means the density of the absolutely continuous part relative to $\nu$. More generally the conclusion holds at the singular differentiation points used in the [all-scale comparison](affine-comparison-on-every-scale.md). The reflected assertion holds for $u=\infty,t=r_j$. In particular even a **double pole** can supply at most half the height of its finite-side lift to an ordinary exterior pole.

The crude bound is $m_j/2$. To improve it, we control a whole circle in a different coordinate while the incident wave is small. A turn of length $2\pi/m_j$ suffices. The field on that circle is entire in this coordinate, so its interior is controlled as well. Both transporting the data to that circle and transporting them back cost the square root of the product of its radius and the very short length in the other coordinate.

## 1. Coordinates and estimates

Write $m=m_j$ and $p=k^2/4$. On the fixed lifts take
$$
 X=A(t)=e^z,\qquad A(u)=e^{mv},\qquad
             Y=Y(v)=B(u)=y_0+c e^{-v}+O(e^{-2v}),\quad c\ne0.     \tag{2}
$$
In the second chart use the logarithm of a holomorphic local pole coordinate, by taking the $m$-th root once. Thus $v$ retains all the turns and $Y'=O(e^{-\Re v})$. The logarithms differ from the two half-plane height coordinates by constants plus exponentially small errors.

Here are the trace facts we need, including the effect of multiplicity. Normalize the incident phase at the base point, so the plane is $\exp(\alpha X+\beta Y)$ with $\alpha\beta=-p$. On a fixed access at $t=0$ the horizontal scattered trace costs at most $C(1+|\Im z|+\sqrt{|X|})$ in positive log modulus, including the prefixes made with turns on a fixed cutoff circle. On our second lift the vertical total trace has the form
$$
          L(v)=g(v)+l(Y(v)),\qquad
          g(v)=M(0,v),\quad M(e^{mv},v)=0,\quad
          M_{Xv}=-pY'(v)M.                                        \tag{3}
$$
Here $l$ is regular near $y_0$ and $M$ is entire in $X$. In particular
$$
                 \log^+|g(v)|\le C(1+|\Im v|+e^{m\Re v/2}).        \tag{4}
$$
For clarity these follow from the decomposition in [Section 1 of the trace proof](rational-exteriors-and-algebraic-arcs.md) and [the two spaces of changes of branch](../scratchpad2/rational-centered-continuation.md). The direct vertical trace is regular here. The possibly singular term comes from a solution with a small entire horizontal trace and zero diagonal. Once a fixed access is chosen, continuing around this end leaves the regular summand single valued. Compact turns before the radial part cost $C$ per turn in the positive logarithm by the [ordered integral estimate (4)](rational-maps-of-the-gap.md). On the radial part the two diagonal lengths are $O(e^{m\Re v})$ and $O(1)$, which gives exactly (4). The decomposition uses only the two disjoint sets of poles. The order enters in the length estimate. In particular, we never subtract two values of $M$ at the same first coordinate while ignoring the change in the second.

Suppose $q>0$ is a finite differentiation value of the two measures as in the all-scale comparison. That comparison is a result about the disk and the two heights, independent of pole orders. We have centers with
$$
      R=\Re v_c\to\infty,\quad \Im v_c=o(R),\quad
                 z_c=qR+o(R),\quad H=\Re z_c,\quad T=e^H.
$$
For every fixed $0<\gamma<1$ and $0<\theta<1$, uniformly for $1\le d\le(1-\gamma)R$, the points of $|v-v_c|\le (1-\theta)d$ for which there is no joint zero with
$$
                 |z-z_c-q(v-v_c)|\le\delta_R d,\qquad\delta_R\to0 \tag{5}
$$
have real and imaginary projections of lengths $o(d)$. We used (3) of that comparison with the actual coordinate $v$. On every fixed disk we can therefore select nearly arbitrary horizontal and vertical lines, with a choice of $z$ at every point. Choices need not depend continuously on $v$.

First $q\le m/2$. On a sufficiently large fixed disk choose a point with $\Re(\alpha X)\ge|\alpha|T/2$ and $|X|=O(T)$, by varying $\Im v$ and taking $\Re v=R+o(1)$ in (5). The scattered field there has positive log modulus at most
$$
                    C(1+R+\sqrt T+e^{m R/2})
$$
by (4) and the [characteristic formula (5)](rational-exteriors-and-algebraic-arcs.md), using bounded vertical coordinates and compact turns followed by radial histories. The growing incident term must be canceled. This gives the crude inequality.

Assume for contradiction
$$
                         (m-1)/2<q\le m/2 .                        \tag{6}
$$
Pass to a subsequence with $\alpha e^{z_c}/T\to a$, so $|a|=|\alpha|$. Put $v=v_c-s+iy$ for real $s,y$, and set $h(y)=\Re(a e^{iqy})$. Choose an interval $I$ of length $2\pi/m$ on which $h\le0$. This is possible since $2\pi q/m\le\pi$. Write $y_*$ for its midpoint, and choose $y_+$ with $h(y_+)=|\alpha|$. All are fixed.

## 2. What the measured zeros imply for the vertical trace

Fix $0<b<1/4$ sufficiently small that $m b/2<q$. We prove the following two estimates.
For every $\epsilon>0$, for large $R$,
$$
       \log^+(|g(v)|+|g'(v)|)\le \epsilon T
       \quad\text{if}\quad bR\le\Re v\le R+2,\quad y\in I.        \tag{7}
$$
On the other hand, for any sufficiently large fixed $C_*$ containing $I$ and $y_+$ in $(-C_*,C_*)$,
$$
       \max_{|y|\le C_*}\log^+|g(v_c+iy)|
                      \ge (|\alpha|-o(1))T                         \tag{8}
$$
with a possible $o(1)$ real shift of the vertical line. We will use the shifted version.

We give details covering also $q>1$, where the ordinary unweighted small-kernel estimate may fail. Consider a path of horizontal and vertical segments admitting (5) throughout, of length $O(R)$, starting with $\Re v$ between $bR/3$ and $bR$ and staying above $bR/3$. Suppose $|X|\le C T$ and $|\Im z|+|\Im v|=O(R)$ on its chosen zeros. The characteristic formula, after integrating the vertical scattered trace by parts, gives at any endpoint on this path
$$
  f(v)+\int_{\text{path to }v} X J'(X(Y-W)) f(v')\,dW
             =-e^{\alpha X+\beta Y}+O(\exp(o(T))),                 \tag{9}
$$
where $W=Y(v')$, $Y=Y(v)$, $f(v)=L(v)-e^{\beta Y(v)}$ and $J(t)=\sum_{l\ge0}(-pt)^l/(l!)^2$. The $X$ in the integral is frozen at the endpoint. Indeed the compact access, turns and radial prefix to the start have logarithmic cost $O(1+R+e^{mbR/2})$ by (4). The horizontal scattered history and the Bessel kernels cost $O(1+R+\sqrt T)$ in the logarithm, with polynomial factors absorbed. All these bounds are $o(T)$. No derivative of an $X$ choice occurs.

The path in $Y$ has length $L_0=O(R e^{-bR/3})$. If $\sigma$ denotes arclength along it, weight the supremum of $|f|$ by $e^{-C_1 T\sigma}$. In that norm the integral in (9) costs at most
$$
       \int_0^\infty C T\exp(C\sqrt{T r}-C_1 T r)\,dr<1/2
$$
for $C_1$ large enough by the series for $J'$. Undoing the weight costs $\exp(o(T))$. Thus the log upper bound for $|f|$ anywhere on the path is the largest positive part of $\Re(\alpha X)$ on its preceding portion plus $o(T)$. Conversely a single point with $\Re(\alpha X)\ge cT$ forces the maximum on its preceding portion to be at least $\exp(cT-o(T))$, directly by (9). The same assertions hold for $g$ since $g-f$ is bounded.

Here is a precise path construction for these uses of (9). We may decrease $\epsilon$ freely. Choose $\delta>0$ so small that $e^{4q}\max(h,0)<\epsilon/16$ on $I$ enlarged at both ends by $3\delta$. For the portion far to the left use scales
$$
             a_j=2^{-j}(1-2b/3)R,\qquad d_j=(1+b/8)a_j
$$
stopping with $S\le a_j<2S$, where $S$ is a large fixed constant. Use (5) with $\gamma=b/3$ and $\theta=b/64$. The following rectangles fit in the indicated smaller disks. Take their two $s$ edges in
$$
       [a_j/4,a_j/3],\qquad [a_j,(1+b/32)a_j],
$$
and their two $y$ edges with opposite signs and absolute values between $ba_j/64$ and $ba_j/32$. Select each line to avoid the corresponding missed projection. All four sides then admit (5). The boundaries of successive rectangles can be connected along a horizontal line of the smaller rectangle extended to the far $s$ edge of the larger one, choosing the line to miss the two bad projections. Alternatively choose the upper edge of the smaller rectangle to miss both and use its extension. On the extension use (5) of the larger disk. Every such point has $s\ge a_j/8$ on the scale in use, hence
$$
                    |X|\le T e^{-q s/2}
$$
for large $R$. Start on the far edge of the first rectangle, with $\Re v$ between $bR/3$ and $bR$. The total length along this network is $O(R)$. Take $S$ large enough that the positive incident logarithm throughout is below $\epsilon T/16$ and that the final rectangles span all fixed $y$ intervals used below. The path estimate and the maximum modulus principle inside each rectangle give the bound $\log^+|g|\le\epsilon T/8$ there.

Use one more fixed disk, of radius much larger than $S+C_*+4$, centered at $v_c$. All missed projection lengths on its half-radius disk are $o(1)$. Connect the last rectangle to a rectangle spanning
$$
         -3\le s\le 2S/3,\qquad y\in I+[-\delta,\delta]
$$
by choosing its far $s$ edge between $3S/4$ and $4S/5$ and its near edge between $-4$ and $-3$, and both $y$ edges within the enlargement by $2\delta$ but outside the enlargement by $\delta$. The far edge lies inside the last large-scale rectangle. To connect to its perimeter extend the far edge up to that perimeter, choosing the line to miss the bad projections on both scales. There $s\ge3S/4$ and the exponential bound follows as before. All four new sides admit (5) on the fixed scale. There $\Re(\alpha X)/T=e^{-qs}h(y)+o(1)$, so the positive part is again small. Another application of (9) and the maximum modulus principle gives the same small bound on this rectangle. The union covers the set of (7) with a fixed positive margin. Cauchy's estimate gives (7) for the derivative too.

Finally take a vertical line with $s=o(1)$ missing the bad real projection on the fixed disk, starting on the near-$I$ rectangle's $y$ edge on the side toward $y_+$. We can take $y_+$ at the next maximum beyond this edge. Continue to $y_+$. Every earlier portion up to this edge has small positive incident logarithm, while at the last point $\Re(\alpha X)=(|\alpha|+o(1))T$. By (9) the needed large maximum must be on the new vertical segment. This gives (8) in the stated shifted form.

## 3. The full circle in the first coordinate

We use two elementary propagation bounds. On two paths of lengths $L_X,L_Y$ with data on the two initial axes, the mixed equation bounds the supremum on the product by the sum of the initial suprema times $3\exp(2\sqrt{p L_X L_Y})$. This follows from double integration, the $j$-th iterate costing $(pL_XL_Y)^j/(j!)^2$. Along a zero diagonal, knowing one trace from a diagonal base point bounds the variation of the other by
$$
            C(1+L_XL_Y)\exp(C\sqrt{L_XL_Y})                       \tag{10}
$$
times the variation of the given trace. This is the [ordered integral bound](rational-maps-of-the-gap.md#1-estimates-for-passing-from-one-trace-to-another). Either bound applies to the parameter histories, even when their images intersect. For the first bound one can control the variation on the final vertical edge directly from
$$
          M_Y(X,Y)=M_Y(0,Y)-p\int_0^X M(x,Y)\,dx .                 \tag{11}
$$
The analogous formula holds for the other edge. We use $Y$ as a local coordinate in (11).

For $bR\le r\le R+1$ let $v_r$ have real part $r$ and imaginary part $\Im v_c+y_*$. Put
$$
                 P_r=\sup_{|X|\le e^{mr}} |M(X,v_r)|.
$$
Initially $\log^+P_{bR}=o(T)$. Indeed the initial horizontal entire trace on a fixed access is of growth at most $C\exp(C\sqrt{|X|})$. Continue the vertical edge to $v_{bR}$ along the fixed prefix, at most $O(R)$ turns at the cutoff and the radial path. Its length is $O(1+R)$, and (4) and the product estimate give logarithmic cost at most $C(1+R+\sqrt{1+R}\,e^{mbR/2})=o(T)$.

Advance from $r$ to $r'\le r+1$ in this interval. We claim
$$
 P_{r'}\le (1+P_r+e^{\epsilon T})
                \exp\!\big(C(1+R+e^{(m-1)r/2})\big).              \tag{12}
$$
Take paths in $v$ from $v_r$ within the rectangle of real parts $[r,r']$ and angular interval $I$, of bounded parameter length. Their $Y$ lengths are $O(e^{-r})$. With (7), the product estimate first controls $M(X,v)$ on $|X|\le e^{mr}$ for those paths. By (11) the variations in $v$ at fixed $X$ there have the same bound up to the displayed exponential factor in (12). The logarithms of all polynomial length factors are $O(1+R)$.

For each angle $y\in I$ start at $v=r+i(\Im v_c+y)$, $X=e^{mv}$, a zero of $M$. Go horizontally in the parameter from $v$ to $v'=v+r'-r$. The two diagonal lengths are $O(e^{mr})$ and $O(e^{-r})$. The vertical trace at the initial $X$ is controlled by the preceding estimate. By (10) we now control the horizontal trace at the initial $v$ along the radial path in $X$ to $e^{mv'}$. Use the product estimate again to change the second argument from this initial $v$ to $v_{r'}$ at the new $X$. Only the same two length bounds occur. As $y$ spans $I$, these new $X$ fill the **entire** circle $|X|=e^{mr'}$. The maximum modulus principle in $X$ gives (12). The finitely many exponential factors in this step have been combined in its constant $C$.

Iterate (12) with unit steps and one possible shorter step. By (6),
$$
     \log^+ P_{R+1}\le\epsilon T+
                   O(R^2+R e^{(m-1)(R+1)/2})+o(T)
                     \le \epsilon T+o(T).                         \tag{13}
$$
The coefficient of $\epsilon T$ does not grow on iteration since (12) is linear in the previous supremum.

To apply this bound back to the vertical trace, we need a horizontal trace based on the diagonal and controlled also in variation. First move the second argument from $v_{R+1}$ to $v_R$ inside the good interval by the product estimate using (7), retaining the entire larger disk. Cauchy's estimate there controls the horizontal derivative on $|X|\le e^{m(R+1/2)}$ with the same logarithmic bound. Start now at $(e^{mv_R},v_R)$ and follow any bounded parameter path to a point on the segment of (8), staying within $O(1)$ of $v_c$ with real part at most $R+1/2$. The diagonal lengths are $O(e^{mR})$ and $O(e^{-R})$. The horizontal trace at $v_R$ is bounded in variation as just proved. Apply (10) with the roles reversed. It bounds the vertical trace at $X=e^{mv_R}$. The product estimate transports this bound back to $X=0$ using the horizontal trace between that point and zero. Thus
$$
                 \log^+|g(v)|\le\epsilon T+o(T)
$$
on the entire segment. This contradicts (8) for $\epsilon<|\alpha|/2$ and proves (1).

**What worked.** The initial vertical estimate uses the ordinary incident phase in the measured field. The propagation uses a separate entire solution $M$ supplied by the branch decomposition. Moving along the diagonal in steps limits the cost of each transfer to the scale $e^{(m-1)r/2}$ instead of $e^{mr/2}$. [Checks](check_repeated_pole_cost.py) cover the angular width, the rectangles and the transfer scales.

**What remains.** The result improves the local measure estimate at the finite side. It does not exclude a smaller positive common density at a repeated pole, identify the other possible partners of the ordinary lift, or by itself give uniqueness for arbitrary rational maps.

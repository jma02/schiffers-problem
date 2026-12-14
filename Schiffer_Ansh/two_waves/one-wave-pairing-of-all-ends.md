# A single plane wave and all pairings of the ends of a disk array

Let $D$ be any union of $n\ge2$ pairwise disjoint closed disks in the plane. Fix $k>0$ and **one prescribed direction** $d$. Rotate so that $d=1$ in complex notation. Let a real analytic arc be a zero of the total sound-soft field, on a determination reached by a physical path. Continue the arc as a common zero curve of the field and its physical conjugate, as in [the disk-array proof](every-finite-disk-array.md). This includes the arc arising at an exposed competitor boundary, and also a continued arc inside a first reflected tile. For two opposite illuminations one can include both fields and both conjugates in defining the common curve.

We use the doubled exterior $Y$ and its two punctures $p_z,p_w$ from Section 1 of that proof. The projections of the common curve are into the punctured double $Y^o$. In each copy of the exterior the coordinate at its infinity is $T$ in that exterior plane, so $1/T$ is a local parameter. One example of a finite unbranched cover of $Y$ consists of $m$ copies of each half joined along the circles by arbitrary permutations, giving a connected surface. We allow any connected unbranched cover of the compact double of finite degree $m$. Removing the lifts of $p_z,p_w$ gives $2m$ punctures with the same local parameters. We may take $m=1$, meaning $Y^o$ itself.

**Theorem 1.** If the two projections of a germ of the arc into $Y\times Y$ lie on a compact complex analytic curve, the arc lies on an original circle of $D$.

**Theorem 2.** If the arc is off the original circles, the following conditions are necessary.

* There are expanding cutoffs on the parameter disk of the common zero curve, specified below, at which both unfolded exterior coordinates $T,S$ have size comparable to a common $R\to\infty$, apart from boundary sets of harmonic measure tending to zero. For every $\epsilon>0$, the set where $|T-S|>R^\epsilon$ also has measure tending to zero.
* For **any two fixed finite covers** of the indicated kind of degrees $m_1,m_2$, choose any puncture in each. The harmonic measure of simultaneous arrival in these two end charts tends to exactly
$$
                            \frac1{4m_1m_2}.
 \tag{1}
$$
In particular on the base double all four pairings must occur with equal weight.

This improves the [leading-order estimate](one-wave-simultaneous-approach.md), which only gave $|T-S|=o(R)$ and separate angular distributions. The new estimate reaches the threshold where every deviation from (1) forces a compact curve. Harmonic measure means evaluation of the Dirichlet solution at a fixed interior point. No direction, obstacle or frequency is chosen at random.

## 1. The compact case

Set $A=ik/2$, $p=k^2/4$. The incident exponent in independent actual coordinates $z,w$ is $A(z+w)$, and the conjugate gives its negative. Recall that a projected coordinate at a puncture unfolds to $T$ and has actual value $X_j(T)$ for a reduced list of $j$ consecutive circle maps. Thus $X_0(T)=T$, while
$$
 X_i(T)=u_i+v_i/T+O(T^{-2}),\qquad
 v_1=a_1^2,\quad 0<|v_{i+1}|<|v_i|
 \tag{2}
$$
for the successive nonempty prefixes, with $a_1$ the first radius. The inequalities follow from strict contraction on other disks. The only empty list of the first projection is its original tile over $p_z$, and for the second it is the original tile over $p_w$.

Normalize the compact irreducible curve containing the germ. Both projections are finite surjective maps to $Y$. Delete all points over punctures of either projection. The field identities continue on every path of this punctured normalization by lifting the projections to the two universal covers. As in [Section 5 of the disk-array proof](every-finite-disk-array.md), start at an ordinary point of the arc, choose a path in the first reflected domain ending at its **original** infinity with the empty first list, and lift the projected path through the finite first map. Avoid the finitely many critical values and images of deleted points on the way. This is possible since their lifts are locally discrete. The path ends at a point $q$ of the compact normalization. Near $q$ one has a local parameter in which $1/T$ is a positive integral power. Each endpoint near a puncture is reached with a fixed history and a bounded final turn on any fixed sector.

We first change the histories without changing $q$. There is a closed loop at the starting point whose projections both make nonzero shifts on the integer covers obtained by advancing one index across circle 1 and keeping it unchanged across all other circles. Indeed each shift is a homomorphism into $\mathbb Z$, nonzero since a power of a loop across circle 1 and back across circle 2 lifts to a closed loop through the corresponding finite map. Such loops avoid its extra finite set of forbidden values. Take a product of powers to avoid zero in both homomorphisms. Prepend a sufficiently large power of the resulting loop to the path. Both projections, if at punctures, now have nonempty lists.

The second projection must reach a puncture. Otherwise the first reflected trace grows exponentially along a growing sector with no term to balance it, by [Section 2 of the disk-array proof](every-finite-disk-array.md). Write $S$ for its unfolded coordinate. Both $T,S$ are meromorphic at $q$. Their pole orders and leading coefficients agree. Indeed for unequal orders or coefficients a ray in the local parameter gives a strictly larger positive real growth rate for one side for one of the signs. On each growing side the leading coefficient is nonzero by that same estimate. Once the leading terms agree, on a common growing sector cancellation implies $\Re(A(S-T))=O(1)$. A pole in the difference would violate this on some ray, so $S-T$ is holomorphic at $q$.

In fact
$$
                         S=T+C+O(T^{-2}).
 \tag{3}
$$
Here and below such estimates can first be taken along any sufficiently small growing sector. We give the coefficient argument so that no regularity of the two projections at $q$ has to be assumed. Call the first squared radii in the two nonempty lists $a,b$. For either sign put $\alpha=\pm A$ and use its growing sector. Extract the signed leading constants and exponentials from the two contributions to the field. By [the trace expansion through second order](multiple-zeros-of-the-schwarzian.md), Sections 2–3, the logarithmic corrections are
$$
 \frac{2\alpha a}{T}+\frac{\alpha P_1+2a}{T^2}+O(T^{-3}),\qquad
 \frac{2\alpha b}{S}+\frac{\alpha P_2+2b}{S^2}+O(S^{-3}).
$$
Indeed the first inversion gives the sign-independent term $2a$ or $2b$ by formula (5) there, since $\beta=\alpha$. The subsequent steps at bounded coordinates and the final integral change the second coefficient by $\alpha$ times a geometric constant by formula (7) there. Shifting the large variables by the first centers also has only this latter effect. These orders need only $S=T+C+o(1)$ since the final bounded opposite argument is its limiting center plus $O(1/T)$. Thus $P_1,P_2$ are common to the two signs. Subtract the leading constant relation and take the logarithm near one. Then
$$
 S-T-C=\frac{2(a-b)}{T}
   +\frac{P_1-P_2+2bC+2(a-b)/\alpha}{T^2}+o(T^{-2}).
$$
The expansion in the local parameter at $q$ is the same on the two sectors, even if there is ramification. Hence $a=b$, proving (3).

Return to the originally chosen path with $z=T$. If the other list has length $l>0$, the incident term at $(T,X_l(S))$ is
$e^{A T+A u_l}(1+A v_l/T+O(T^{-2}))$.
The other term is
$(-1)^l e^{A S+A u_1}(1+A(2v_1-v_l)/T+O(T^{-2}))$
by [Section 6 of the disk-array proof](every-finite-disk-array.md). This formula allows either parity, since the two starting coefficients are identical. Cancellation at order $1/T$ and (3) give $v_l=v_1$. Thus $l=1$ by (2), and $e^{A C}=1$.

There is one further constraint on $C$ here. For the first circle, at $S=T$ the field is zero on paired determinations. Changing the fixed histories costs $O_\epsilon(e^{\epsilon |T|})$ for every $\epsilon>0$ by the homogeneous transfer comparison.

For either sign let $Y(S)=X_1(S)=u_1+v_1/(S-c)$, where $c$ is the source center, and put
$$
 W(x,S)=-e^{-\alpha S-\alpha Y(S)}
                  U^{\rm sc}(S+x,Y(S)).
$$
Here $U^{\rm sc}$ means the field with its own incident term subtracted, also for the conjugate. Uniformly for bounded complex $x$ on the corresponding growing sector,
$$
 W(0,S)=1+O(e^{-c_0|S|}),\qquad
 W_x(x,S)=-\frac{\alpha v_1}{S^2}
             -\frac{2\alpha v_1 c+2v_1}{S^3}+O(S^{-4}),
 \tag{4}
$$
with $c_0>0$ on any smaller closed sector. The first assertion is the circle identity with the history estimate. To verify the derivative, use (3) of the disk-array proof for the scattered part. Only the reflected terminal integral contributes at these orders. The original scattered trace and compact parts have subexponential growth, including after differentiating by Cauchy's estimate. Put $y=S-s$ on the reflected ray, $v=v_1$. The derivative of its kernel is
$$
 J_{uv}(S+x-b_0,Y(S)-Y(S-y))
       =-p-p^2 v y/S+O((1+|y|)^2/|S|^2),
$$
where $b_0$ is the trace anchor. Also $Y'(S-y)=-v/S^2-2v(c+y)/S^3+O((1+|y|)^2/|S|^4)$. The reflected trace at $S-y$, including the normalizing minus sign and exponential, is
$e^{-\alpha y}(1+\alpha v/S+O((1+|y|)/|S|^2))$
by (7) of the disk-array proof. These expansions hold on the last half of the ray by the convergent kernel series and the uniform trace estimates. The earlier half is exponentially negligible. Integrate $1,y$ against $e^{-\alpha y}$ to get $1/\alpha,1/\alpha^2$ up to exponentially small errors. The two quadratic terms in $v$ cancel because $p^2/\alpha^2+p=0$, giving (4).

On the zero graph $e^{\alpha x}=W(x,S)$ with $x=T-S=-C+O(S^{-2})$. Integrating (4), then taking the logarithm about $e^{-\alpha C}=1$, gives
$$
 x+C=\frac{v_1 C}{S^2}
         +\frac{(2v_1 c+2v_1/\alpha)C}{S^3}+O(S^{-4}).
$$
Again these coefficients belong to the same meromorphic germ for the two signs. Hence $C=0$. Now (4) and $e^{\alpha x}=W$ imply $x$ is exponentially small on a growing ray since the difference quotient at zero tends to $\alpha\ne0$. A holomorphic germ in the local parameter at $q$ cannot vanish to infinite order unless identically zero. Therefore $S=T$.

It remains to exclude the possibility that on the original path **both lists are empty**. Here $z=T$, $w=S=T+C+O(T^{-2})$. Use the ray $T=-it$, $t\to+\infty$, and $a_0=k/2$. The incident modulus is at least $c_1 e^{2a_0 t}$. In contrast the scattered term on these very determinations is $O(e^{2a_0 t}/\sqrt t)$. To verify this, both single-variable scattered traces on fixed histories are $O_\epsilon(e^{\epsilon t})$ for every $\epsilon>0$. Use the scattered version of the same characteristic formula. For the kernel and either first derivative the absolute series gives bounds by
$$
 I_0(2a_0\sqrt{|uv|}),\qquad
 a_0\sqrt{|v/u|}\ I_1(2a_0\sqrt{|uv|})
$$
and the interchanged expression, with limiting values at zero. Here $I_j$ are modified Bessel functions. The bound $I_1(s)\le I_0(s)\le C e^s/\sqrt{1+s}$ for $s\ge0$ follows from the integral over angles. On the compact prefixes $|u|,|v|=t+O(1)$, giving the asserted saving. Use radial terminal paths of lengths $t+O(1)$ in the two original coordinates. For radial parameter $s$ on the first half, the two kernel arguments have moduli $t-s+O(1),t+O(1)$ in one order. Their geometric mean is at most $t-s/2+O(1)$. The bound thus integrates to $O(e^{2a_0 t}/\sqrt t)$ against the trace for $\epsilon<a_0$. On the last half use the cruder derivative bound $p|v| e^{2a_0\sqrt{|uv|}}$ or its interchange. The exponent is at most $(\sqrt2 a_0+\epsilon)t+O(1)$ after including the trace. Choose $\epsilon$ small. This proves the saving and excludes the two empty lists.

We have proved on the original continuation that $(z-c)(w-\bar c)=v_1$ for the first circle of a single reflection. Continue the polynomial identity back on the same path to the real arc. There $w=\bar z$, which proves Theorem 1.

## 2. A ray estimate allowing small growth angles

For Theorem 2 use the parameter disk and both projections of [the leading-order proof](one-wave-simultaneous-approach.md). Denote by $Z_i$ the phase $A T_i$ in either exterior plane of projection $i$, smoothly cut off to zero on the compact part. Use the larger size $r=\max(1,|Z_1|,|Z_2|)$, and $M=2+\ell+N$ for the cost of reaching the two lifts by compact prefixes of total unfolded length $\ell$ and seam count $N$, followed by final radial segments.

We need the following version of the comparison with constants polynomial in the inverse of a small angle. There are $B,C$ independent of $0<\delta<1/10$ such that if
$$
         r>C(M/\delta)^B,\qquad
         \max_i|\Re Z_i|\ge\delta r
 \tag{5}
$$
and an endpoint of maximum size is on a nonoriginal tile, then
$$
                     |\Re(Z_1-Z_2)|\le C.
 \tag{6}
$$
It suffices for the proof that one of the two actual coordinates is bounded. We supply the dependence on $\delta$ because an estimate just for fixed sectors would not give Theorem 2.

We use the operator $L_{xy}$ of [Section 2 of the disk-array proof](every-finite-disk-array.md). Write $t$ for unfolded radius in the $T$ coordinate. Choose a small $\gamma=c_2\delta$ with fixed $c_2>0$ so $\gamma t\le\delta r/8$ on either ray up to its endpoint. Increase the lower cutoff to $t_0=K\gamma^{-2}$ with fixed sufficiently large $K$. Shorter rays are included in the prefixes. All prefix errors have logarithmic cost bounded by a fixed polynomial in $M/\delta$. Indeed intermediate actual lengths are $O(M+t_0)$, and actual arguments are $O(1+t_0)$. For a crossing the kernels on the prefixes may be estimated in the path length variable $s$ by
$$
        C(1+t_0)\exp(C\sqrt{(1+t_0)(s-s')}),\qquad s'\le s .
$$
Multiplying by $e^{-K_1(1+t_0)(s-s')}$ gives integral norm less than $1/2$ for fixed large $K_1$. This bounds each Volterra inverse at cost $2e^{K_1(1+t_0)O(M+t_0)}$. The original bounded contour formula and the remaining terms satisfy the same polynomial logarithmic bound. There are at most $N$ crossings. Compact contributions evaluated on a terminal ray cost at most $\exp(P+C\sqrt{(1+t_0)t})$ with $P$ polynomial in $M/\delta$, as at most one actual coordinate is large. The square-root term is absorbed by increasing $P$ and adding $\gamma t$ in the exponent.

On the final rays use norms $\sup e^{-\lambda t}|f(t)|$ for $\gamma\le\lambda\le k/2$. If $x$ is bounded the integral kernel is bounded by $C t s^{-2}\exp(C\sqrt{(t-s)/s})$. Its weighted integral is $O(1/(\gamma t))$. Indeed absorb the square root by $\gamma(t-s)/2+C/(\gamma s)$ and split at $t/2$. For a reduced tail the additional factors $\rho^{i-1}$ from contraction in (2) are summable. The same errors hold on the norm with the extra factor $t$, and on input bounded by $e^{\lambda t}$ the integral is $O(e^{\lambda t}/(\gamma t))$.

If $x=T$ is large, compose $L_{xy}$ on the **right** with the inverse constant convolution with argument $h=y(\infty)-b_0$. The result is the same operator with second argument $y(t)-y(\infty)$ in the kernel. In fact at each output time $t$ the first convolution has frozen argument $y(t)-b_0$, and the series for constant convolutions add their arguments, the inverse having argument $-h$. The new integral kernel is $O(1/t)$ since $|y(t)-y(\infty)|\le C/t$. Its weighted integral is small by the choice of cutoff. The constant convolution and its inverse have norm at most $\exp(C/\gamma)$ by the series. Thus propagated history errors on the rays have bound $\exp(P+\gamma t)$, increasing the polynomial to absorb all crossings.

For the incident part retracings cancel exactly as in the cited proof. For a growing rate $\lambda=\Re(\alpha e^{i\theta})\ge 2\gamma$ on $T=t e^{i\theta}$, the first large-to-bounded transfer uses the exact convolution against the incident exponential. Extending the convolution to the full half-line gives multiplier $e^{\alpha(y(t)-b_0)}$, by $-p/\alpha=\alpha$. The omitted tail after multiplication by the incident exponential is bounded by $\exp(P+\gamma t)$, by the square-root kernel bound. Replacing $y(t)$ by its limit in the multiplier gives relative error $O(1/t)$. The bounded-coordinate inverse and subsequent reduced transfers give total relative error $O(1/(\gamma t))$ by the preceding two norm bounds and the summable contraction factors. Thus the leading coefficient and its inverse are bounded independently of $\delta$. For all signs the crude upper bound on a ray is $\exp(P+\max(\gamma t,\Re(\alpha T)))$.

Finally insert the two rays in the characteristic formula. For a contribution at a bounded actual endpoint with real growth at least $\delta r/2$ one has $t\ge c_3\delta r$. On the last half of that ray the integral relative to the growing trace is bounded by
$$
 C\int_{t/2}^t (r/s^2)
         \exp(C\sqrt{r(1/s-1/t)}-\gamma(t-s))\,ds
       \le \frac{Cr}{\gamma t^2}
                       \exp(Cr/(\gamma t^2)).
$$
On the first half the growth is at most half the terminal growth, up to $\exp(P+C\sqrt{(1+t_0)r})$ and the history bound. For an empty list subtract the exact incident solution, with the other actual argument bounded. Enlarging $B,C$ in (5) makes all errors small relative to the growing term. Choose the sign giving the largest positive rate. The other rate must then exceed $\delta r/2$ or the crude upper bound cannot balance the growing contribution. Now both leading factors are bounded above and away from zero, proving (6).

## 3. Controlling the lengths of the paths

Let $H=\log R$, with $R$ large. Consider any relatively compact regular domain about zero on the parameter disk with $|Z_i|\le R$ on its closure. Write brackets for harmonic measure at zero on its boundary. We claim one can use a continuous upper bound for $M$ satisfying, for each fixed $s\ge1$,
$$
                            \langle M^s\rangle\le C_s(1+H)^{3s}.
 \tag{7}
$$

Use a smooth metric on $Y^o$ equal to $|dT|/|T|$ near each puncture. In its universal cover, distance to the chosen base, increased by one, has a smooth majorant $L$ differing from it by $O(1)$, with bounded gradient and Laplacian in this metric. For instance use uniformly small coordinate disks and a partition of unity with bounded first and second derivatives and bounded overlap. Such disks come from finitely many charts on the core and translates of Euclidean disks on the flat cylindrical ends. Average the distances of the chart centers using this partition. Subtraction of the distance at the point before differentiating the weights gives the bounds since the derivatives sum to zero. Project a path of length within one of the distance to the lift. In the fixed seam collars, remove returns and replace full traversals by a single crossing while preserving angular winding. In each cylindrical end project onto the cutoff circle and restore one final radial segment if appropriate. These operations on the unfolded surface have compact length and seam count $O(L)$ by the flat cylindrical metric and the fixed widths of the collars. Hence use $M\le C(1+L_1+L_2)$ for the two pulled-back majorants.

Write $\lambda_i$ for the pulled-back hyperbolic length density, $D_i=\log(1/(1-|\xi_i|^2))$ for the lifted radial function of the disk projection $\xi_i$. Thus $\Delta D_i=\lambda_i^2$. The ratio of the cylindrical to the hyperbolic metric is $O(1+H)$ where $|Z_i|\le R$, by the cusp formula. With $h_0=1+H$,
$$
 |\nabla L_i|\le C h_0\lambda_i,\qquad
 |\Delta L_i|\le C h_0^2\lambda_i^2.
$$
By [the Poisson construction in Section 3](every-finite-disk-array.md) there is a real function $f$ with hyperbolic Laplacian one, $|f|\le C h_0$ and hyperbolic gradient bounded by $C h_0$ on this region. The bounds follow from its logarithm and log-log expressions and the smooth correction. Write $f_i$ for its pullback. Choose $K_2$ fixed large enough that $1\le K_2-f_i/h_0\le 2K_2$. For sufficiently small fixed $\eta>0$ the positive function
$$
               (K_2-f_i/h_0)\exp(\eta L_i/h_0^3)
$$
is superharmonic. Indeed after removing the exponential the term $-\lambda_i^2/h_0$ dominates the remaining terms, whose absolute sum is at most $C(\eta+\eta^2)\lambda_i^2/h_0$ by the displayed derivative bounds. The mean inequality bounds the mean of the exponential uniformly at zero, proving (7).

We also need holomorphic phases $\Phi_i$ on the parameter disk with
$$
                      |\Phi_i-Z_i|\le C M.
 \tag{8}
$$
On $Y$ take a meromorphic differential with prescribed principal parts $d(A T)$ at the two punctures and no other poles. For completeness, Riemann–Roch gives dimension $g+3$ for differentials allowing at most these two double poles on a genus $g$ surface, and the kernel of the principal part map has dimension $g$. The four coefficients have the one relation that the residues sum to zero, so the stated prescription is possible. Integrate on the universal cover and pull back. On compact portions the integral is controlled by path length, and at an end the difference from $A T$ has bounded increment because the remaining differential is regular. This gives (8), using the paths just constructed. The continuous bound on $M$ from this section can be used in all estimates below.

## 4. Cutoffs and a sharper second moment

Fix a number $\nu>0$ with $2\nu B<1$ for the exponent of (5). Choose an integer $J$ with $\nu J>4$ and a constant $K>4J$. In each unfolded end use as main boundary the diamond
$$
                  |\Im Z_i|+K|\Re Z_i|= R .
 \tag{9}
$$
On the **original** tile only in each coordinate use instead $|Z_i|=R_0$, where $R_0=R^{1/j}$, with integer $j\ge2$. Take the component about zero lying inside all these cuts and a parameter circle $|\zeta|=r_H$ close to one. Boundary pieces are regular preimages of the indicated curves for levels avoiding critical points on their edges. We may select $R$ away from the countably many excluded values for each $j$. Every active regular inequality supplies an exterior cone, so the Dirichlet means are defined, also at corners. Choose $r_H$ so close to one that the artificial circle has mass at most $R^{-4}$. Indeed at fixed $R$ the height calculation bounds $\langle D_1+D_2\rangle$ by $C(1+H)$ uniformly in the circle. Along almost every radius $D_1+D_2\to\infty$, and the harmonic measure on the artificial circle is dominated by normalized angular measure, as in [Section 1 of the preceding approach](one-wave-simultaneous-approach.md). Choose a threshold larger than $2C(1+H)R^4$ there.

Write $V=Z_1-Z_2$ and $\Phi=\Phi_1-\Phi_2$. We claim
$$
                  \langle |V|^2\rangle\le C(R_0^2+(1+H)^{C}).
 \tag{10}
$$
All constants here are uniform for large $R_0$.

First the parts of (9) with $|\Re Z_i|\le R^{1-\nu}$ have mass $O((1+H)R^{-J\nu})$. On the end use the real part of
$$
                       \left(\frac{2R}{R+R^{-1}\pm i Z_i}\right)^J
$$
with the sign selecting the tip. The denominator has argument of absolute value at most $1/K$ by the diamond. Thus the real part is nonnegative throughout and is at least $c R^{J\nu}$ on the specified part near that tip. Cut off smoothly to zero off that end. The Laplacian is bounded in absolute value by $C\lambda_i^2$ since the transition is compact and the function harmonic elsewhere. Its mean is at most $C(1+\langle D_i\rangle)$ by the mean inequality. This proves the mass bound.

On the rest of the main boundary, $r$ is comparable to $R$, and the original tile sizes are at most $R_0$. Use (5) with $\delta=R^{-\nu}$ when $M\le R^\nu$. The complementary set has mass $O(R^{-4})$ by (7) with a sufficiently high moment. Thus $\Re V$ is uniformly bounded on the main boundary outside sets of mass $o(R^{-2})$.

On an original cut the other coordinate may still be arbitrarily large up to the main cutoff. For every fixed small $\delta_0>0$,
$$
              |\Re V|\le 4\delta_0 |V|+C_{\delta_0}(1+R_0+M^B).
 \tag{11}
$$
Indeed if $r\le 2 R_0$ or the size threshold in (5) fails, use the last term. Otherwise the larger coordinate is nonoriginal and $|V|\ge r/2$. Either (6) applies or $|\Re V|\le 2\delta_0 r$. This proves (11).

Now $\langle\Phi^2\rangle=\Phi(0)^2$ exactly. Use $|\Phi|^2=2(\Re\Phi)^2-\Re(\Phi^2)$ and (8), to get
$$
     \langle |V|^2\rangle
        \le C_4\langle(\Re V)^2\rangle+C_4(1+\langle M^2\rangle)
$$
with a fixed $C_4$. Insert (11) and the main boundary bound. On discarded sets use $|V|\le2R$. Take $\delta_0$ so small that the multiple of $\langle |V|^2\rangle$ on the right is less than half, and apply (7). This proves (10).

Choose a sequence $j\to\infty$ and take $H=H_j$ sufficiently large at each step. The original cuts can be made to have total mass $o(1)$. Indeed the height estimate for a single specified puncture $b$ on any fixed connected finite unbranched cover of $Y$ of degree $m$ is
$$
   \langle h_b(x_i)\rangle
     =\frac{2\pi}{m\,\mathrm{area}(Y^o)}\langle D_i\rangle
                       +O_m(\log(2+H)).
 \tag{12}
$$
Here the lift to the cover is understood, the punctures are the preimages of the two original punctures, and $h_b$ equals $\log|T|$ near $b$ and zero off its end with a smooth transition. The formula is the Poisson calculation of [Section 1 of the leading-order proof](one-wave-simultaneous-approach.md). These covers are unbranched also at the filled points, so the original end parameters work. Use the particular indexed cover of degree $j^3$ for which every point in the original tile maps into the copy of index zero. At its original cut that puncture has height $H/j+O(1)$. Taking $H_j$ sufficiently large for this fixed cover bounds the cut mass by $O(1/j^2)$, using $\langle D_i\rangle\le C(1+H)$. We can require $H_j\ge j^2$ and increase the cutoffs and artificial radii strictly at every step.

From (10), outside sets of vanishing mass,
$$
           |Z_1-Z_2|\le R^{2/j},\qquad
           c_5 R\le |Z_1|,|Z_2|\le R
 \tag{13}
$$
for fixed $c_5>0$. Indeed the main boundary gives the size of one variable, and the second moment divided by $R^{4/j}$ tends to zero if $H_j$ is sufficiently large. This proves the first assertion of Theorem 2. It also implies that the total height mean for each projection divided by $H$ tends to one. By (12) each separate puncture of a fixed cover then has height mean divided by $H$ tending to $1/(2m)$, which by (13) is its limiting mass.

## 5. Testing all pairings

Let $Y_1,Y_2$ be any two of the fixed covers, $n_i=2m_i$ their respective numbers of punctures, and $g_i$ their genera. Along a subsequence take limits $p_{ab}$ of the joint masses of their puncture charts on the boundary. There are $n_1 n_2$ numbers with sum one by (13). Assume they are not all equal, so
$$
              \sum p_{ab}^2>\frac1{n_1n_2}.
$$
There exist nonnegative real weights $w_{ab}$ with
$$
       \sum w_{ab}^2<4n_1n_2,\qquad \sum p_{ab}w_{ab}>2 .
 \tag{14}
$$
Indeed take $w$ proportional to $p$, with Euclidean norm just less than $2\sqrt{n_1 n_2}$.

Fix a large integer $L$. On each $Y_i$ allow meromorphic functions with poles of order at most $L$ at each puncture and no other poles. Products of basis elements in separate variables are independent and span a space of dimension at least
$(n_1 L+1-g_1)(n_2 L+1-g_2)$
by Riemann–Roch. At a puncture pair use $s=1/T,t=1/S$. Clear the possible poles of a linear combination $Q$ by $(st)^L$. Kill the coefficients of $s^u(t-s)^v$ with
$$
                         u+2v< h_{ab}=\lfloor Lw_{ab}\rfloor .
$$
This costs $h_{ab}^2/4+O(h_{ab}+1)$ linear conditions at each pair. By the first inequality in (14), for sufficiently large fixed $L$ there is a nonzero $Q$ satisfying all these requirements and with $\sum p_{ab}h_{ab}>2L$.

The pullback to the parameter disk is holomorphic. Globally on the cut domain $\log|Q|\le 2LH+O_L(1)$ by compactness after clearing the poles. On the good part of (13) at $(a,b)$, $|s|,|t|\le C/R$ and $|t-s|\le C R^{-2+2/j}$. Hence on that part
$$
      \log|Q|\le 2LH-(1-1/j) h_{ab} H+O_L(1)
$$
by absolute convergence of the cleared series. Average, divide by $H$ and take the upper limit on the chosen subsequence. It is at most $2L-\sum p_{ab}h_{ab}<0$.

This forces the pullback to vanish identically. Otherwise remove its possible finite zero at the origin by dividing by a power of the parameter. The correction on the boundaries is bounded because the cut domains contain a fixed disk about zero. The subharmonic mean inequality then gives a uniform lower bound for the logarithmic means, a contradiction. Clearing poles gives a compact analytic curve containing the lifted germ on $Y_1\times Y_2$. The finite map to $Y\times Y$ takes it to a compact analytic curve, as is also seen by multiplying local equations over the finitely many sheets. Theorem 1 contradicts the assumption that the given arc is off the circles. Every subsequential limit is therefore uniform, proving (1).

## Scope and checks

Theorems 1 and 2 apply unchanged when the selected common zero curve includes the identities for an opposite second wave. They give a dichotomy for disk arrays. Either the arc comes from an original circle, or **every** pair of punctures on **every** pair of finite unbranched covers must occur with the exact weight in (1). In particular any extra relation excluding just one such pairing suffices for rigidity. The argument does not prove that an extra arc cannot realize all those weights. At the uniform distribution, Cauchy–Schwarz makes (14) impossible. The [arithmetic checks](check_one_wave_pairing.py) test the period calculation, the weighted counts and this threshold. The analytic estimates are separate.

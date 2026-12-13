# Simultaneous singularities of the planar gap map with unrestricted inner growth

Let $\overline K\subset W$ be strictly nested planar Jordan domains. Compare the sound-soft obstacles $A\cup K$ and $A\cup W$, with $C^2$ boundaries and connected exteriors. Here $A$ can be empty or consist of arbitrary common components at positive distance outside $\overline W$. Let $F$ map $a<|t|<1$ conformally onto the intervening gap, with the inner rim going to $\partial K$. Assume $F$ is holomorphic and univalent on a neighborhood of the closed physical annulus.

**Theorem.** Suppose $0<\rho<a$ and $F$ extends holomorphically to $\rho<|t|<1/\rho$. On the outer side assume just that $F$ extends continuously to $|t|=1/\rho$ and

$$
                   \int_{1<|t|<1/\rho}|F'(t)|^2\,dA(t)<\infty .
\tag{1}
$$

There is no restriction on the growth at $|t|=\rho$. If the full complex patterns at one prescribed plane wave agree, then $F$ extends holomorphically through **both** arcs

$$
             \rho e^{i\theta},\qquad \rho^{-1}e^{i\theta},
                          \qquad \theta\in I
\tag{2}
$$

for some nonempty open interval $I$. In particular a natural boundary on either circle rules out equality for two prescribed directions, even for the first direction alone.

This complements [the simultaneous-boundary theorem](simultaneous-boundaries-of-the-gap.md), which requires a bound on the inner side and imposes no outer growth restriction. It allows both reflected coordinates to reach a singularity together, unlike [the unequal-distance argument](inner-boundary-without-growth-bounds.md). The outer boundary values need not have a derivative. For instance a Hölder estimate of exponent $\alpha>1/2$ on the closed outer collar gives (1) by the interior Cauchy estimate $|F'|\le C\,\mathrm{dist}(t,\{|t|=1/\rho\})^{\alpha-1}$ after subtracting the value at the center of each Cauchy circle.

## 1. Two zeros with one regular coordinate

Suppose the patterns agree. Work with the two complexifications of the real and imaginary parts of the total field for $A\cup K$. They vanish on both walls by Rellich's lemma and the boundary condition. They are independent as germs over $\mathbb C$, since a real relation would continue to infinity and force a nonzero real combination of the incident sine and cosine to decay. Put

$$
 \begin{gathered}
       p=k^2/4,\qquad L=-\log a,\qquad B=-\log\rho,\qquad H(z)=F(e^z),\\
       Y(w)=\overline{H(-\bar w)},\quad X(w)=H(w),\quad
       b(w)=w-2L,\quad Z(w)=H(b(w)).
 \end{gathered}
$$

At $\Re w=B$ the function $Z$ is holomorphic across the edge since $B>L$. The other two may both be singular.

First find an interval where $X$ reaches the physical exterior $E'$ of $A\cup W$. Take the component next to $|t|=1$ of $\{1<|t|<1/\rho:F(t)\in E'\}$. Its image is open, nonempty and bounded by continuity on the closed outer annulus. It has a relative boundary point in the connected unbounded $E'$. A sequence of preimages approaching this value must approach the outer circle along a subsequence. An interior limit point would still belong to the same component and the unit rim maps to $\partial W$. By continuity a small inside half-neighborhood maps into a disk compactly contained in $E'$ and belongs to the selected component. This supplies an accessible edge interval.

Shrink the interval so that $Z'\ne0$ there and the boundary values of $X$ and $Z$ stay in disjoint small disks. Indeed $X=Z$ on an interval would give equality in the strip by reflection of their zero difference and continuation, contrary to the Laurent coefficients of $F(t)-F(a^2t)$. Similarly $X$ cannot be constant on a boundary interval. Use a sufficiently small adjacent rectangle in $w$. The part of (1) used below is exactly $\int |X'|^2\,dA<\infty$ on this rectangle, by the logarithmic change of variables.

We recall the fixed path of [Sections 1 and 3 of the simultaneous-boundary calculation](simultaneous-boundaries-of-the-gap.md). The field $V$ has two independent scalar components and is continued in the horizontal coordinate $\xi=x_1+i x_2$, with second coordinate $Y(w)$. A fixed horizontal chain goes from a rectangle in the $z$ strip $|\Re z|<B$ containing $b(w)$ and $0$ in its interior, then from $H(0)$ along a fixed physical path to the disk of $X(w)$. On the rectangle $\xi=H(z)$ and on the physical disks $\xi$ is the local variable. Choose the physical path by the access just established. The zero at $b(w)$ comes from the inner rim, the zero at $X(w)$ from continuing the outer rim within the selected component. The strip propagation and continuation on the physical chain only need the open strips. In particular the values of $Y$ need not be bounded on the edge patch.

Write $s$ for a local horizontal variable, $h=d\xi/ds$, $D=\partial_s V$. Thus $h=H'$ or $1$ according to the chart. On this chain we have

$$
 V(b(w),w)=V(X(w),w)=0,\qquad
 V(s,w)=\int_{b(w)}^s D(r,w)\,dr,\qquad
 D_w=-pY' J_wD,\quad J_wD=h(s)\int_{b(w)}^sD(r)\,dr .
\tag{3}
$$

These follow from $U_{\xi Y}=-pU$. Integrals follow the chain, retaining different determinations at self-intersections. As in the cited calculation we use continuous functions on the closed rectangle and disks, holomorphic inside, with the product supremum norm, fixed interior joints and endpoints in smaller disks. The operators $J_w$ and their derivatives are uniformly bounded and holomorphic across the edge. We will also use the differentiated identities

$$
 \begin{aligned}
    D(X(w),w)X'-D(b(w),w)&=pY' M,\\
    M&=\int_{b(w)}^{X(w)} V\,d\xi .
 \end{aligned}
\tag{4}
$$

Here $b'=1$, and at a fixed horizontal point $V_w=-D(b(w),w)-pY'\int_{b(w)}^s V\,d\xi$. This proves (4), including when the projected path folds.

## 2. What finite variation would imply

Suppose some locally piecewise smooth path in our rectangle tends to an interior point $w_*$ of the edge interval with finite total variation of $Y$. Set

$$
 x=w-w_*,\quad y=Y-Y_*,\quad q=X-X_*,
 \qquad s_0=b(w_*),\quad s_1=X_*,\quad Z_*=H(s_0),
$$

where $Y_*$ is the limit along the path and $X_*$ the continuous boundary value. Write $J_*=J_{w_*}$. By (3), $D$ has a norm limit $d$ along the path. The evolution and its inverse are bounded by exponentials of a constant times the variation and are Cauchy on the tail. In particular the two scalar components of $d$ are independent as functions on the chain. A dependence would propagate back by the invertible evolution, then to $V$ by the first zero, contradicting independence as germs.

For a scalar component consider the entire function

$$
               \Psi(y)=\int_{s_0}^{s_1}(e^{-pyJ_*}d)(s)\,ds .
\tag{5}
$$

**If either function in (5) is nonzero**, $Y$ is bounded on an inside half-disk about $w_*$. Indeed take a small circle centered at $y=0$ where that function has no zeros. Set $G=e^{pyJ_w}D$ for the vector field. Its derivative is

$$
          G'=(\partial_w e^{pyJ_w})e^{-pyJ_w}G ,
$$

where the partial derivative holds $y$ fixed. This is uniformly bounded for bounded $G,y$. Start sufficiently late on the path with $G$ close to $d$ and $y$ close to zero. On short straight segments inside the half-disk, until $y$ reaches the circle, $G$ stays close to $d$. The identity
$\int_{b(w)}^{X(w)}(e^{-pyJ_w}G)(s)\,ds=0$
prevents $y$ reaching that circle by continuity, since $X(w)$ stays close to $X_*$. This proves the bound.

Now [Sections 3 and 4 of the simultaneous-boundary proof](simultaneous-boundaries-of-the-gap.md) give continuation through a point of this half-disk's straight edge. To spell out the local use, $G$ has a bounded derivative and continuous limits, and the bounded holomorphic $Y$ has nontangential limits on a set of positive length there. The fixed physical disk supplies the other endpoint. The two derivative equations there, including their proportional-vector case, give a holomorphic system for $G,X,Y$ off the zero set of a nonzero holomorphic denominator. Its finite nontangential limits cannot vanish on the entire set of positive length by the boundary uniqueness proof there. A regular limiting state thus continues across the edge. The global growth estimate in Section 2 of that note is not needed in this local application.

**Suppose instead both functions in (5) vanish identically.** We handle this without differentiating a boundary value of $X$. Write

$$
 D^0(y)=e^{-pyJ_*}d,\qquad V^0(y,s)=\int_{s_0}^{s}D^0(y,r)\,dr,
                       \qquad E=D-D^0(y).
$$

Both fixed endpoint values of $V^0$ vanish for every $y$, and $\int_{s_0}^{s_1}V^0\,d\xi=0$ by differentiating (5). For each of two scalar components indexed by $j=1,2$, write

$$
 \begin{aligned}
 V^0_j(y,s_0+x)&=c_j x^{n_j}+O(|x|^{n_j+1}),\\
 V^0_j(y,s_1+q)&=e_j q^{m_j}+O(|q|^{m_j+1}),
 \end{aligned}
\tag{6}
$$

with nonzero leading coefficients and positive integer orders. The expansions at $y=0$ exist with finite orders by analyticity and independence, also in each endpoint chart by continuation along the chain. They hold uniformly for bounded $y$ with the same leading coefficients, since $\partial_y D^0=-ph V^0$ preserves the successive vanishing coefficients and then the leading coefficient at each fixed zero. Take constant linear combinations to arrange $n_1<n_2$ by cancelling a leading coefficient if needed. Use the resulting components for both expansions.

Put $C=V(s_0,w)$. Equations (3) give

$$
 C=-V^0(y,s_0+x)-\int_{s_0}^{s_0+x}E\,ds,\qquad
             E'=-py'(J_*E+h C).
\tag{7}
$$

On each tail of the path let $r$ be the maximum of $|x|$ and $\epsilon$ the remaining variation of $y$. Integrating backwards from $E\to0$ gives

$$
                 \sup\|E_j\|\le C_0\epsilon(r^{n_j}+\sup\|E_j\|).
$$

Choose a point attaining the maximum on each tail. Denote its $x,q$ by $x_0,q_0$. As the tails shrink, $\|E_j\|=o(|x_0|^{n_j})$ at these points. The second moving zero, (6) and (7) therefore give

$$
      e_j q_0^{m_j}=c_j x_0^{n_j}(1+o(1)),\qquad
      \lambda:=n_1/m_1=n_2/m_2>0 .
\tag{8}
$$

Indeed the error in the first equality before absorption is $o(|x_0|^{n_j})+O(|q_0|^{m_j+1})$, and taking logs of absolute values gives the second. In particular $m_1\ne m_2$.

### Continuing around the limiting point

Scale near one of these maximum points by

$$
         t=x/x_0,\qquad Q=q/q_0,\qquad
                    R_j=E_j/x_0^{n_j}.
$$

In this calculation $t$ is the rescaled path parameter. We use (4) and (7) as an ordinary differential equation in $t$ for the state $(Q,y,R_1,R_2)$. More explicitly take $C$ from (7), $D=D^0+E$ and $V=C+V^0+\int_{s_0}^s E\,ds$. The two scalar rows determining the first two derivatives are

$$
 \frac{q_0D_j(s_1+q_0Q)}{x_0^{n_j}}\frac{dQ}{dt}
     -p\frac{M_j}{x_0^{n_j}}\frac{dy}{dt}
       =\frac{x_0D_j(s_0+x_0t)}{x_0^{n_j}} .
\tag{9}
$$

The remaining derivatives are $dR_j/dt=-p(dy/dt)(J_*R_j+h C_j/x_0^{n_j})$.

Here are the coefficient limits, uniform on bounded sets of the scaled variables for $1/2<|t|<2$. The first and last coefficients in (9) tend respectively to $m_jc_j Q^{m_j-1}$ and $n_jc_j t^{n_j-1}$ by (6) and (8). The scaled $C_j$ tends to $-c_j t^{n_j}$. For the integral we have

$$
 \frac{M_j}{x_0^{n_j}}\ \longrightarrow\
    -(X_*-Z_*)c_j t^{n_j}
     +\int_{s_0}^{s_1}\left(\int_{s_0}^s R_j(r)\,dr\right)d\xi .
\tag{10}
$$

Indeed the integral of $V_j^0$ along the fixed chain is zero. Its two short endpoint pieces are $O(|x_0|^{n_j+1}+|q_0|^{m_j+1})=o(|x_0|^{n_j})$. The constant term $C_j$ contributes the difference of the physical endpoint coordinates, and the two short pieces in the term involving $R_j$ cost $o(1)$ after scaling. The estimates also give uniform local Lipschitz bounds on smaller sets by holomorphy.

On either unit semicircle from $1$, using the continued power from $1$, the limiting system has the solution

$$
                     Q=t^\lambda,\qquad y=0,\qquad R_j=0 .
\tag{11}
$$

In fact divide row $j$ of the limiting (9) by $c_j t^{n_j}$. Along (11) the two coefficients are $m_j/t^\lambda$ and $p(X_*-Z_*)$. Their determinant is nonzero since $m_1\ne m_2$ and the endpoint positions are distinct.

The initial states at $t=1$ converge to those in (11). The determinant is bounded away from zero on the two compact paths, so the scaled differential equations are regular with uniform Lipschitz bounds in small neighborhoods of the limiting solution. Continuous dependence along the semicircles follows by integrating the difference and applying Gronwall's inequality, first up to the first possible exit from those neighborhoods. Uniform convergence of the coefficients precludes such an exit for sufficiently late starting points. Thus the equations continue the original germs to and across the first intersection of $w=w_*+x_0 t$ with the edge. The segment of the circle up to this intersection is inside the original half-plane and has angular length at most $\pi$. The system was obtained from the original germs, so uniqueness gives agreement along that segment. This proves (2) in the finite variation case as well. The continuation need not go through $w_*$ itself.

## 3. When every approach has infinite variation

It remains to suppose that no path of finite variation in $Y$ reaches the edge interval. We explain the two modifications to [Sections 3–5 of the unrestricted inner-edge proof](inner-boundary-without-growth-bounds.md). The first controls the length of the moving physical endpoint despite the absence of a boundary derivative. The second handles endpoints whose boundary traces need not be simple arcs.

In a small inside rectangle $P$ abutting the interval, follow horizontal segments starting at a fixed interior vertical line, with heights in a shorter closed interval. Let $S_T$ be the portions up to variation $T$ of $Y$. The hypothesis and Cauchy–Schwarz on the last width $\delta$ of these segments give

$$
          T^{-2}\int_{S_T}|Y'|^2\,dA\ \longrightarrow\ \infty.
\tag{12}
$$

Indeed the variation up to that width is bounded uniformly by some $C_\delta$, so the integral along each segment is at least $(T-C_\delta)^2/\delta$ for large $T$. Then let $\delta$ decrease. The sets $S_T$ may be chosen a positive distance from the three interior sides of $P$.

For any fixed finite collection of polygonal paths starting at zero and of lengths at most $C_1$, translate each by the starting $Y(w)$ after scaling by $M_0$. Lift from $w\in S_T$ using the local inverse of $Y$, stopping if necessary. For the lifted path $v_l(w)$ at projected arclength $l$, let $\ell_g(w)$ denote its length measured after application of $g$, with $g(w)=w$ or $g(w)=X(w)$. The inverse path calculation now gives

$$
         \int_{S_T}\ell_g(w)^2 |Y'(w)|^2\,dA(w)
                   \ \le\ C_1^2 M_0^2\int_P |g'|^2\,dA .
\tag{13}
$$

Indeed at fixed $l$ the map $w\mapsto v_l(w)$ is injective by reversing the lift and its derivative is $Y'(w)/Y'(v_l(w))$. The speed after applying $g$ is $|g'(v_l(w))/Y'(v_l(w))|$. Apply Cauchy–Schwarz in $l$ and change area on the surviving starts. As in that proof, translations through critical values form a null set, partial lifts give the same estimate, and a finite-length stop at the edge is excluded by the assumption of infinite variation. The right side is finite for both choices by (1).

Taking $T=M_0/C_2$ with $C_2$ large and fixed, (12)–(13) supply simultaneous starts for all the paths with both lengths as small as desired for every sufficiently large $M_0$. Short lifts cannot exit the other sides. Shrink the rectangle about a chosen edge point, increase $C_2$ and take $M_0$ sufficiently large at each stage. We get the same conclusions as in that proof, now with **both** moving endpoints of length $o(1)$ during the lifts. The initial approach to the starts has bounded length in $w$ and variation $o(M_0)$ in $Y$. Its length in $X$ is not required. The scales can be the same for two chosen edge points.

To clarify exactly how this suffices, take as fixed path the chain between the two limiting endpoint positions. On it use the derivative $D$ at a common base vertical coordinate $Y(w_b)$ on the outer physical rim. Choose $w_b$ as in [Section 4 of the same proof](inner-boundary-without-growth-bounds.md), so the physical derivative of the complex total field changes by a nonzero entire function on a horizontal loop about all material components. Such a choice exists by the logarithmic term of the Green kernel. Its change is the regular Bessel integral of the physical sources, a nonzero plane-wave integral by Fourier injectivity of the nonzero far field. Its horizontal derivative cannot be identically zero by the mixed equation. We now use that scalar complex total field.

Write $Q_1=X_*$, $Q_2=Z_*$, $d_*=Q_2-Q_1$ and orient the chain from the physical endpoint to the regular strip endpoint. Put

$$
    X_0=(\xi-Q_1)/d_*,\qquad
    y_0=\frac{d_*}{|d_*|}\frac{Y(w)-Y(w_b)}{M_0},\qquad
    N=\sqrt{p|d_*|M_0}.
$$

The integral and the identity used in (14) of that proof are exactly

$$
 \begin{aligned}
 I_*(\lambda)&=\int_{\rm chain} e^{-\lambda X_0}D(s,w_b)\,ds,\\
 \partial_w(e^{-N\zeta X_0+Ny_0/\zeta}D)
      &=(Ny_0'/\zeta)\,\partial_s(e^{-N\zeta X_0+Ny_0/\zeta}V).
 \end{aligned}
$$

Integration across chart joints has no extra terms since the values of $V$ agree there. The weighted norm estimate (15) used in that argument still holds. For detail, attach the finitely many closed disks in order at their fixed joints, treating the chain as separate charts joined at points. Use intrinsic length in the local coordinates. Between any two points integrate on the straight pieces via the intervening joints. On a norm weighted by $e^{-\mu\,\mathrm{dist}(s,s_{\rm zero})}$ the primitive based at a moving zero and multiplied by $h$ has norm at most $C/\mu$, by integration along this shortest path. The mixed equation permits either zero as the base on the actual solution. Moving the center costs at most the exponential of $\mu$ times the center's path length. Thus the growth bound for the weighted norm is

$$
       \exp\!\left(\mu\,\mathrm{length}(s_{\rm zero})
                       +C N^2\operatorname{var}(y_0)/\mu\right).
$$

On the initial horizontal approach use **only the regular zero** $b(w)$, and take $\mu=N\sqrt{\operatorname{var}(y_0)+1/N}$ to get $e^{o(N)}$ bounds throughout the fixed chain. Earlier compact access costs a fixed bound. On the scaled lifts, for the estimate at either fixed endpoint use its own moving zero and $\mu=N/\sqrt\delta$ with $\delta\downarrow0$ bounding the two lengths and distances to their limits. This gives $e^{o(N)}$ endpoint bounds for fixed scaled paths. Taking $\mu=N\sqrt{1+\operatorname{var}(y_0)}$ instead gives a whole-chain bound $\exp(CN\sqrt{1+\operatorname{var}(y_0)})$.

These are precisely the inputs to the four quadrant estimates (14)–(16) and the Cauchy integral approximations (17) in [Sections 4–5](inner-boundary-without-growth-bounds.md). In particular the approximations of

$$
                 \int_{\rm chain}\frac{D(s,w_b)}{\xi(s)-Z}\,ds
$$

start at a distant disk, are bounded by $e^{o(N)}$ on any chosen finite chain of continuation disks avoiding $Q_1,Q_2$, and agree on successive overlaps to exponentially small error. Their dependence on winding is by separate angle terms for these two endpoints.

Choose two sufficiently close edge points with distinct physical endpoint values and distinct strip endpoint values, possible since $X$ is nonconstant on every edge interval and $Z'\ne0$. Use the same fixed joints and disks. In the difference of the two Cauchy integrals the middle parts cancel. The two remaining parts can be taken along **straight segments within the endpoint charts**, by path independence for the initial distant disk. In particular the physical segment is simple, and the strip segment has simple projection by local univalence at $b(w_*)$. The two projections are disjoint. This is why no smoothness or simplicity of the boundary trace of $X$ is needed.

The final jump argument of [Section 5, equations (18)–(19)](inner-boundary-without-growth-bounds.md) now applies verbatim. Crossing the physical segment in two ways around its endpoint gives a difference equal up to sign to $2\pi i$ times the physical horizontal derivative. Only the angle term for that endpoint survives in the corresponding difference of approximations, since both formulas used the same scales $M_0$. A loop about all material components with winding zero about that physical endpoint returns this surviving term unchanged. Propagation of exponentially small errors along finitely many disks would therefore return the derivative unchanged, contrary to the choice of $w_b$. This excludes the infinite variation case and proves the theorem. $\square$

## Example with two natural boundaries

Take $a=1/2$, $\rho=1/4$, $n_j=2^{2^j}$ for $j\ge1$ and

$$
 F(t)=t+\varepsilon\sum_{j\ge1}
        \left[e^{\sqrt{n_j}}(\rho/t)^{n_j}
                     +n_j^{-3/4}(\rho t)^{n_j}\right].
$$

For small positive $\varepsilon$ the stated univalence and regularity hold on $0.49\le|t|\le1.01$ by summing the bounded divided differences of both series there. On the outer circle the first series is regular and the second converges uniformly. The integral of the squared derivative of the second series over $|t|<1/\rho$ is $\pi\sum_j n_j^{-1/2}<\infty$ by orthogonality. But at every dyadic fraction of a turn the radial derivative is unbounded as the outer rim is approached, since all sufficiently late terms have phase one along that radius and their limiting radial derivatives have divergent sum. Thus the outer circle is a natural boundary.

On $|t|=\rho\exp(1/(2\sqrt{n_j}))$ the $j$th inner term has modulus $e^{\sqrt{n_j}/2}$. Earlier terms together are bounded by $j e^{n_j^{1/4}}$ and later terms by $\sum_{l>j}\exp(-n_l/(4\sqrt{n_j}))$ for large $j$. The outer series is bounded there. Thus the minimum modulus tends to infinity along these circles. Even a single path approaching the inner edge with bounded $F$ is impossible. The theorem rules out equality for the corresponding two walls, allowing any separated common exterior obstacles.

[Exact checks](check_simultaneous_scaling.py) verify the limiting rows of (9), the determinant at several fractional ratios, and the area factor in (13). The [earlier sector checks](check_four_paths.py) cover the common four-path calculation.

**What worked.** Two independent components have distinct orders at one endpoint. When all the moments cancel, the second zero forces proportional orders at the other endpoint, giving two independent rows after rescaling. When no finite variation approach exists, the integral in (1) controls the length after applying the irregular outer map.

**What remains.** The argument requires a continuous exterior approach and finite integral of the squared derivative there. It gives continuation through paired arcs. Isolated obstructions elsewhere, more irregular maps and general pairs of obstacles require further arguments.

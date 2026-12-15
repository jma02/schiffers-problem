# Two unbounded edges of the annular gap map

Let $\overline K\subset W$ be strictly nested bounded planar Jordan domains. Compare $A\cup K$ and $A\cup W$ as sound-soft obstacles with $C^2$ boundaries and connected exteriors. The common material $A$ may be empty and otherwise lies a positive distance outside $\overline W$. Let $F$ map $a<|t|<1$ conformally onto $W\setminus\overline K$, taking the inner circle to $\partial K$, and be holomorphic and one-to-one in a neighborhood of that closed annulus. Assume $F$ is holomorphic on $\rho<|t|<1/\rho$ for some $0<\rho<a$.

**Theorem.** Suppose the following two conditions hold.

1. The functions $\theta\mapsto\log(1+|F(r e^{i\theta})|)$ are uniformly integrable in angle as $r\uparrow1/\rho$. For example it suffices that the circular integrals of $|F|^q$ stay bounded for some $q>0$.
2. At almost every point of $|t|=\rho$ the following estimate holds in every fixed nontangential cone from the annulus, with $h=\log(|t|/\rho)$.

$$
                   |F(t)|=o\!\left(\log^2(1/h)\right).           \tag{1}
$$

One can instead require (1) on just the set of angles where the inner function fails to have a finite nontangential limit, up to a set of length zero. No bound is needed at the other angles.

If the complete complex far fields agree for a single prescribed plane wave at $k>0$, then $F$ extends holomorphically through both arcs
$$
                 \rho e^{i\theta},\qquad \rho^{-1} e^{i\theta}
                        \qquad(\theta\in I)
$$
for some nonempty open interval $I$. Thus a natural boundary on either circle excludes a match at **any** two prescribed directions, already for either one alone.

Both edges can be unbounded in every open arc. In Section 5 the inner values even escape to infinity uniformly in angle along a sequence of radii. The boundary measure qualifications in the assumptions are deterministic conditions on the map. The conclusion holds for each incident direction without an exceptional set of directions.

The proof uses the two wall identities and the regular differential system of [the simultaneous-boundary proof](simultaneous-boundaries-of-the-gap.md). Its hypothesis of bounded inner values is dropped here under the outer integral assumption. The outer integral assumption also allows discontinuities outside the scope of [the selected scales argument](paired-continuation-by-selecting-scales.md). The main point is to allow the inner values to oscillate without a limit. We remove their derivatives from the differentiated field by an operator exponential. Too many limiting values would force two consecutive moments of the field to vanish identically.

## 1. Access to an exterior point on a set of positive length

Write
$$
 B=-\log\rho,\quad L=-\log a,\quad H(w)=F(e^w),\quad
 X(w)=H(w),\quad Y(w)=\overline{H(-\bar w)},\quad
 b(w)=w-2L,\quad Z(w)=H(b(w)).
$$
Use the edge $\Re w=B$. There $Z$ extends holomorphically because $-B<B-2L<B$. In these variables the depth $B-\Re w$ is the $h$ in (1) for the reflected coordinate $Y$.

First, $X$ has finite nontangential limits almost everywhere on the edge. Here are details of the standard disk reduction. In the Laurent expansion of $F$ the negative powers are regular on the outer collar. Rescale the positive part with its constant term to the unit disk. The bounded circular integrals of its positive logarithm give a positive harmonic majorant there, by subharmonicity, taking a weak limit of the boundary measures on radii tending to one and using the Poisson kernels. If the majorant is $\Re P$ with $P$ holomorphic, multiplication by $e^{-P}$ makes the function bounded. Both the product and $e^{-P}$ have finite nontangential limits almost everywhere by the bounded holomorphic limit theorem. The denominator has nonzero limit almost everywhere by boundary uniqueness. This proves the assertion.

Let $E'$ be the exterior of $A\cup W$. In $1<|t|<1/\rho$ take the component $\Omega$ of $F^{-1}(E')$ next to the unit circle. It contains a full outer collar of that circle by the initial univalence and the orientation of the map. Let $g$ be the Green function of $E'$ with pole at infinity, zero on the walls. Define $u=g(F(t))$ on $\Omega$ and zero on the remaining part of the annulus. This is continuous subharmonic by pasting at zero. Its circular mean is convex as a function of $\log r$, by comparison with harmonic extensions on subannuli. It tends to zero at $r=1$ and is positive just beyond. Consequently its lower limit at $1/\rho$ is strictly positive. The bound
$$
                   0\le u\le C+\log(1+|F|)
$$
gives uniform integrability by hypothesis.

At a point of finite outer limit $X_*$ on a wall of $E'$ or outside $\overline{E'}$, the radial limit of $u$ is zero. If $X_*\in E'$, a terminal radial segment belongs to one component of the preimage of $E'$, since it lies over an interior disk. There the radial limit is $g(X_*)$ or zero according as this is $\Omega$ or a different component. Uniform integrability and the positive means therefore give a set of **positive length** of angles with $X_*\in E'$ and radial access in $\Omega$. All sufficiently short cones of any fixed aperture at each such point are in the same component and map to an interior disk.

## 2. The transformed derivative has limits

Suppose the fields match. Use the real and imaginary parts of the total field for $A\cup K$, complexified separately. They are independent since no nonzero constant real combination of the two incident phases decays at infinity. We recall the local description from [Sections 1 and 3 of the simultaneous-boundary proof](simultaneous-boundaries-of-the-gap.md). Along the horizontal chain use the variable $\xi$ for physical projection and $s$ for a local parameter. The chain starts in a rectangle in the logarithmic strip with $\xi=H(s)$ and proceeds from the base $s=0$ along a physical path in the exterior of $A\cup K$, using $\xi=s$ there. It ends at a small fixed physical disk about $X_*$. The first endpoint $s=b(w)$ varies inside the rectangle and the other is $X(w)$ in the last disk. Put $p=k^2/4$.

The continued field $V$ on this chain has zeros at both endpoints. At the first this is the reflected inner wall identity. The second follows by continuing the outer wall identity along the access from the unit collar in $\Omega$, with the same horizontal determination. The vertical variable is $Y(w)$. With $D=V_s$ in the local parameters define
$$
     J_w f(s)=\xi'(s)\int_{b(w)}^s f(\sigma)\,d\sigma .
$$
Integrals use the chain in order, retaining its chart at each point. The zero at $b(w)$ gives $V=\int_{b(w)}^s D$. The mixed equation gives
$$
       D_w=-pY'J_wD,\qquad G=e^{pYJ_w}D,\qquad
       G'=(\partial_w e^{pyJ_w})e^{-pyJ_w}G\big|_{y=Y(w)},         \tag{2}
$$
where the partial derivative holds $y$ fixed. The histories are elements of the finite product of spaces of continuous functions holomorphic in the interiors of the closed charts with the sup norm, with joints strictly interior. The rectangle, chain, and horizontal determination can be kept fixed in a sufficiently small cone. The equations for $D,G$ on this fixed chain need only the first zero and continue throughout a small inside strip patch. The second zero is used where $X(w)$ is in the last disk on the selected lift.

We give the estimate that permits unbounded $Y$. Along the fixed chain one may join $b(w)$ to any evaluation point by paths of uniformly bounded total parameter length, with $\xi'$ uniformly bounded. Iterating the primitive along that same path gives
$$
        \|J_w^j\|\le C_1^j/j!,\qquad
           \|e^{\pm pyJ_w}\|\le C_2\exp(C_2\sqrt{|y|}).            \tag{3}
$$
The ordered integrals give the first factorial even if the projection folds. The exponential series gives the second factorial and $\sum x^j/(j!)^2\le e^{2\sqrt{x}}$ for $x\ge0$. These bounds hold also for $w$ in a fixed small enlargement used only as the parameter of $J_w$, since $b(w)$ stays interior. Cauchy's estimate at fixed $y$ therefore gives the same kind of bound for $\partial_w e^{pyJ_w}$. The coefficient in the last equation of (2) is bounded by $C\exp(C\sqrt{|Y|})$.

On a truncated cone of (1) this is at most $C_* h^{-1/2}$ near its vertex. The same holds if $Y$ has a finite nontangential limit. Along the normal radius integration gives a uniform norm bound and a norm limit for $G$. Connecting at depth $h$ by a transverse segment of length $O(h)$ gives the same limit throughout each smaller cone. Thus $G$ has a finite limit at the vertex even when $D$ itself may have none.

## 3. The two moments prevent persistent oscillation

We can work with a single fixed chain on a set of vertices of positive length. Indeed restrict the angles to a bounded interval. Use countably many interior disks in $E'$ with smaller compact subdisks, strip patches as above and rational truncation heights. At an accessible vertex take a cone
$$
              0<h<h_0,\qquad |\Im w-\theta|<2h
$$
in the patch whose image under $X$ stays in the chosen smaller disk. Reach it along a path in $\Omega$, starting in the collar. A turn in the collar allows the required logarithmic lift of the path. Its physical image chooses a continuation to the disk. The possible path classes in the physical exterior are countable, as one can approximate paths with fixed endpoints by polygonal paths with rational intermediate vertices. Once a determination is chosen, the second zero is an identity throughout the cone by continuation. Thus one set of choices suffices on a positive length set of vertices. The conditions on a cone, including the zero identity for a given chain, can be tested on a countable dense subset by continuity. Shrink the angle interval to length less than $h_0/2$, keeping a set of positive length. The union of the selected cones is connected by overlap at common depth. On this union the two zeros and (2) hold with the same chain.

Here is the boundary uniqueness fact we will use. A holomorphic scalar function on this union that tends to zero in the cones of aperture $|\Im w-\theta|<h$ at a positive length set of the selected vertices vanishes identically. For a proof take a compact subset $T$ of positive length with uniform convergence in the smaller cones. For each $j$ one can impose the bound $1/j$ below a fixed depth, losing a summable sequence of lengths totaling less than half the initial length, then take a compact subset. This uses only countably many tests by continuity. Write $x=\Im w$ and use the region
$$
                  \operatorname{dist}(x,T)<h<H_0,
$$
where $H_0<h_0$ is small enough to have $|f|\le1$. The half-plane Poisson integral $P_T(x,h)$ of the indicator of $T$ is at most $1/2$ on the lateral sides, by the missing interval of radius $h$. For each $m>0$ the subharmonic function
$$
            \log|f|+m(P_T-1/2-h/H_0)
$$
is nonpositive on those sides and on the top, and on the bottom cut $h=\epsilon$ for all sufficiently small $\epsilon$ by uniform convergence. The maximum principle and then $\epsilon\downarrow0$ give the bound throughout the region. At a density point of $T$ the Poisson integral tends to one on the normal. Letting $m$ grow shows that $f$ vanishes on an open set, as required.

Consider the cluster set of $Y$ in the Riemann sphere on approach through each smaller cone. It is compact and connected as an intersection of nested compact connected closures of images of cone tails. The singleton $\{\infty\}$ cannot occur on a positive length set. Otherwise choose a common smaller height and a shorter angle interval where $|Y|>1$ throughout the corresponding smaller cones, and apply the preceding argument to $1/Y$ on their union, using cones of half that aperture if needed. The proof works for any fixed smaller aperture, with the Poisson side bound changed to a constant strictly below one.

Suppose the cluster sets are nonsingletons at a set of vertices of positive length satisfying (1). For a trial value $y\in\mathbb C$ put
$$
          \Psi(w,y)=\int_{b(w)}^{X(w)}
                      (e^{-pyJ_w}G(w))(s)\,ds .
$$
This is holomorphic in $w$ on the union, entire in $y$, and $\Psi(w,Y(w))=0$. At every such vertex it has a limit in the smaller cone, locally uniformly in $y$, since $X,G,b,J_w$ have limits and the endpoint remains interior. Each finite cluster value of $Y$ is a zero of this limiting entire vector function. A nonsingleton connected compact set in the sphere has infinitely many finite points with a finite accumulation point, as is seen by taking distances from a finite member. Hence the limiting function is identically zero. Boundary uniqueness applied for each fixed $y$ gives $\Psi(w,y)=0$ for all $w,y$.

Write
$$
 A_0=D(b(w),w),\qquad A_1=D(X(w),w),\qquad
 M=\int_b^X V\,d\xi,\qquad N=\int_b^X(X-\xi)V\,d\xi .
$$
Here $D(s,w)$ denotes evaluation in the chart of $s$. By the exponential series and integration in order,
$$
       \Psi_y(w,Y(w))=-pM,\qquad \Psi_{yy}(w,Y(w))=p^2N .
$$
At fixed horizontal parameter, $V_w=-A_0-pY'\int_b^s V\,d\xi$ by (2). Differentiating the second zero and the first moment therefore gives
$$
       A_1 X'-A_0=pY'M,\qquad M'=-(X-Z)A_0-pY'N.                \tag{4}
$$
The endpoint terms of the differentiated moment vanish, and changing the order in its double integral gives $N$.

The two moments cannot vanish identically together. By (4) this would give $(X-Z)A_0=0$ identically. The equality $X=Z$ on an open set forces $F(t)=F(a^2t)$, impossible by comparing Laurent coefficients on the overlap. Also neither $A_i$ has a nontrivial constant linear combination of its entries identically zero. Such a combination of fields would have zero value and horizontal derivative along its zero curve. Away from isolated critical points the two coordinates of that curve have nonzero derivatives. Differentiation along the curve and the mixed equation then force all Taylor coefficients to vanish, contradicting independence.

This excludes the nonsingleton case on a set of positive length. Thus **$Y$ has a finite cone limit at a positive length set of the selected vertices**. In fact the argument gives this at almost every selected vertex. The cluster alternatives are measurable, for example by testing the spherical diameters of the images of shrinking cones on dense countable sets.

## 4. Continuation at a regular vertex

For clarity we spell out the final step from [Sections 3–4 of the simultaneous-boundary proof](simultaneous-boundaries-of-the-gap.md). If $\det(A_0,A_1)$ is not identically zero then neither is $\det(A_1,M)$ by (4). The first equation of (4) determines $X',Y'$ away from its zeros. Otherwise let $e_i$ denote the ratio of the first to second entry of $D$ in the corresponding chart **before** evaluation. The two ratios evaluated at their endpoints agree as meromorphic functions and are nonconstant by the independence argument. The partial derivatives in $w$ at fixed horizontal parameter vanish at the zeros wherever the ratios are defined, by (2). Hence
$$
          (\partial_s e_1)(X,w)X'=(\partial_s e_0)(b,w).
$$
Neither differentiated ratio here vanishes identically. This gives $X'$. A nonzero component of $M$ in (4) gives $Y'$ if $M$ is not identically zero. Otherwise use the second equation with $M'=0$, since some component of $N$ is then not identically zero.

In the applicable case multiply the denominators after clearing fractions, including the second entries of $A_0,A_1$ in the ratio case. Their product is holomorphic and not identically zero on the connected union. Each factor has finite limits at the vertices with finite $Y$ limit, by $D=e^{-pYJ_w}G$ and continuity of interior evaluation, including horizontal derivatives. By boundary uniqueness the product has a nonzero limit at some such vertex.

Near this limiting state the formulas for $X',Y'$ and (2) form a holomorphic differential equation for $(G,X,Y)$ in a Banach space. Indeed $b(w)$ is regular and stays interior, as does $X$ in its disk. All evaluations, primitives and operator series used here are holomorphic in these arguments. The local solution through the limiting state exists by Picard iteration. The original solution on the normal segment satisfies the same integral equation from the endpoint by taking its limit there. Local uniqueness and the identity theorem give continuation across the vertex. Reflecting the continuation of $Y$ yields the inner arc paired with the outer arc of $X$. This proves the theorem.

## 5. An example with two unbounded edges

Take $a=1/2$, $\rho=1/4$, $n_j=2^{2^j}$ and
$$
     F(t)=t+\gamma\sum_{j\ge2}
          \left[\frac{4^j}{j}(\rho/t)^{n_j}
                      +\frac1j(\rho t)^{n_j}\right] .
$$
The series converges locally uniformly on the open enlarged annulus. On $0.49\le|t|\le1.01$ the sum without $\gamma$ has bounded divided differences, by factoring differences of powers of $t$ and $1/t$ and summing the resulting geometric bounds. Thus for sufficiently small $\gamma>0$ the map is one-to-one there with nonvanishing derivative. Its physical annulus gives two admissible analytic walls with the stated orientation.

At the outer edge Parseval gives uniformly bounded circular second moments since $\sum 1/j^2<\infty$ and the inner series stays bounded. On radii of dyadic fractions of one turn all sufficiently late outer terms have phase factor one. Their sum tends to infinity toward the edge, giving a natural boundary.

At the inner edge choose $J$ by $n_J\le1/h<n_{J+1}$. The terms through $J+1$ have absolute sum $O(4^J/J)$ by geometric comparison. For $j=J+1+\ell$, $\ell\ge1$, the radial damping factor satisfies
$$
       e^{-hn_j}\le \exp(-n_j/n_{J+1})
                     \le\exp(-2^{2^\ell-1}).
$$
This controls the remaining sum by the same order. Since $\log(1/h)\ge 2^J\log 2$, (1) holds uniformly.

In fact at $h=1/(10 n_J)$ the $J$th inner term has size $e^{-1/10}4^J/J$ before multiplication by $\gamma$. The sum of the earlier absolute values divided by $4^J/J$ has upper limit at most $1/3$, since
$$
           \sum_{\ell=1}^{J-2}4^{-\ell}\frac{J}{J-\ell}
                         \longrightarrow \sum_{\ell\ge1}4^{-\ell}=1/3 .
$$
For domination use $J/(J-\ell)\le 1+\ell$. The later ratios have sum tending to zero by dominated convergence applied to $4^\ell\exp(-n_{J+\ell}/(10 n_J))$ for $\ell\ge1$. The other summands of $F$ remain bounded. Thus the minimum modulus on these circles tends to infinity. There is no finite radial limit at any angle and no continuation across any inner arc. The two obstacles cannot match for even one prescribed incident plane wave, with or without the allowed common components.

[Independent checks](check_two_unbounded_edges.py) test the primitive identities on polynomials and the estimates on finite sums. The analytic argument above treats the infinite series.

# One prescribed wave against all convex planar competitors at high frequency

**Theorem.** Fix a bounded strictly convex planar sound-soft obstacle $D$ with $C^\infty$ boundary of strictly positive curvature. Fix a unit incident direction $d$. There is a $k_0(D,d)$ such that, for every $k\ge k_0$ and every bounded convex $C^2$ sound-soft obstacle $K$,
$$
     u_D^\infty(\hat x,d)=u_K^\infty(\hat x,d)
           \quad\text{for every }\hat x\in S^1
                      \qquad\Longrightarrow\qquad K=D .             \tag{1}
$$
There is no a priori bound on the size, position, curvature or higher derivatives of $K$. The competitor may depend on $k$. In particular either of two prescribed waves suffices in this class. With two opposite waves, [the smooth host theorem](two-waves-for-smooth-nonanalytic-convex-hosts.md) and (1) together leave only nonconvex strictly buried competitors of everywhere analytic hosts in this high frequency setting.

The main test uses the field on a support line of $K$. After restricting its tangential frequencies to a small interval, we can compute this test exactly from the incident wave and the far field. We also estimate it directly from the Dirichlet condition. At sufficiently many points of the competitor the two calculations force a wall separation of order at most $1/k$. At a regular illuminated part of the fixed host, the separation must be larger.

Write $U_E$ for the total field of an obstacle $E$, $q_E=\partial_{\nu_E}U_E$ for its outward normal derivative, and $\nu_E$ for the normal pointing into the fluid. We use closed solids when discussing geometric convergence. Suppose (1) fails along $k_j\to\infty$ with $K_j\ne D$. We often suppress $j$.

## 1. A bounded portion of the front wall

We first collect the needed geometric consequences of the [reflected-ray argument for rivals of unrestricted size](../scratchpad2/unbounded-convex-rivals-and-the-incident-shadow.md). After passage to a subsequence there is a local closed-set limit $K_*$ of the convex solids, possibly unbounded. Every finite limit of material points is in $K_*$ and every point of $K_*$ is so approximated. We have
$$
    K_*\subset \overline D+[0,\infty)d,\qquad
           K_j\subset B(0,C(1+k_j)).
                                                                    \tag{2}
$$
Every sequence of material points escaping to infinity has direction tending to $d$. Both tangency points for $D,d$ belong to $K_*$. At each $p\in\partial D$ with $-1<d\cdot\nu_D(p)<0$ the closed backward reflected ray
$$
      p-[0,\infty)r(p),\qquad
      r(p)=d-2(d\cdot\nu_D(p))\nu_D(p)                               \tag{3}
$$
meets $K_*$.

Here are details of the input for this application. The joint exterior of two convex solids is connected. For intersecting solids their union is star-shaped about a common point, and for disjoint ones one can detour around the two separated convex sets. Thus outside $\overline D$ the exterior traces on $\partial K_j$ are zeros of $U_D$. The global bound $|q_D|\le C k$ and the outgoing Hankel kernel give $|U_D^s(x)|\le C\sqrt{k/|x|}$ for large $|x|$. Apply this at an outermost point for the second bound in (2). At infinity in directions separated from $d$, the sharper bound is $O(|x|^{-1/2})$ uniformly at large $k$. On compact sets outside the forward shadow $\overline D+[0,\infty)d$ we have $|U_D^s|<1$ for large $k$. These follow by stationary phase on the fixed host, as in the cited reflected-ray argument. For the first estimate, after subtracting the distance to the origin the phase at inverse radius zero has the two nondegenerate stationary normals parallel to $\pm(d-\hat x)$, both away from grazing. For the second, the unique illuminated stationary source reflects over a positive distance, reducing the leading modulus strictly below one. Its reflected direction is obtained by minimizing $d\cdot y+|x-y|$ on $\overline D$. The smooth current expansion gives rapid decay on compact shadow arcs and tangential derivative cost at most $k^{1/3}$ per derivative after removing the incident phase. See [Ecevit and Eruslu, Theorem 1](https://arxiv.org/pdf/1609.02216#page=5) and [the regular reflected-ray proof](../scratchpad/illuminated-rays.md). Maximizing linear functionals with normal of strictly negative $d$ component now excludes escape in any other direction and excludes each finite point strictly separated from the forward shadow. A separating normal perpendicular to $d$ may be slightly tilted.

For completeness, if a tangency or a point in (3) missed $K_*$ and its two backward rays in directions $-d,-r(p)$ missed $K_*$, the tangential derivative in $s$ of
$$
                     |\gamma(s)-y|-d\cdot\gamma(s)
$$
would be bounded away from zero on a small host arc $\gamma$ about $p$, for all sources $y$ in a fixed small neighborhood of $K_j$. For bounded sources this follows by compactness and the two possible unit vectors with a given tangential projection. For escaping sources the arrival direction tends to $-d$, which has a different tangential projection since $\nu_D(p)\ne\pm d$. The arc also stays a fixed distance from the source neighborhood.

Cut off the scattered wave of $K_j$ to zero close to $K_j$ and leave it unchanged outside that neighborhood. The resulting free outgoing volume source has $L^1$ norm bounded by a fixed power of $k_j$. Indeed, on a ball of radius $R\asymp 1+k_j$ containing the obstacle, subtract from the total field the incident plane with a cutoff zero on this ball and one outside twice the ball. The difference satisfies a homogeneous Dirichlet condition and an outgoing forced problem. The forcing has $L^2$ norm $O((k_j/R+R^{-2})R)$ in two dimensions. The star-shaped estimate of [Graham, Pembery and Spence, Theorem 2.5 and (1.9)](https://arxiv.org/pdf/1801.08095#page=6), centered at any interior point, bounds the local energy norm by $C(R+1/k_j)$ times this forcing on fixed multiples of the ball. No inradius enters. The fixed-thickness cutoff can be made by convolution with a fixed smooth bump, so its commutator gives the claimed polynomial bound. On the host arc the total field of $K_j$ is zero by equality in the joint exterior. Integrate against a fixed smooth bump of mass one times $e^{-ik_j d\cdot\gamma(s)}$. The incident contribution is one, and repeated integration by parts on the arc makes the source contribution tend to zero by the phase separation and the differentiated [Hankel asymptotic](https://dlmf.nist.gov/10.17.E5). This is impossible. The backward incident ray misses the forward shadow except at its endpoint on the illuminated arc, also at tangency by strict convexity. This gives the asserted contacts, ruling out an empty limit as well.

The two tangencies span a line transversal to $d$ since their projections perpendicular to $d$ are distinct. Take a unit vector $r$ parallel to that line. The normal $(r-d)/|r-d|$ selects a point as in (3). It is strictly on the incident side of the line, since the chord joining the tangencies lies strictly inside $D$ except at its endpoints, and the selected point is on the front graph. The ray (3) is parallel to the line. Thus $K_*$ contains a nondegenerate triangle. Approximating its three vertices inside $K_j$ shows that for some fixed center $c$ and $r_0>0$,
$$
                           B(c,r_0)\subset K_j                     \tag{4}
$$
for all large $j$.

Choose a unit vector $b\perp d$. Over a fixed short closed interval about $b\cdot c$ write the front wall of $K_j$ as
$$
                    q_j(t)=t b+f_j(t)d .
$$
This uses the first point of the solid along $+d$. The functions $f_j$ are convex and uniformly bounded on a larger interval by (4) and the escape direction. Thus they have uniformly bounded slopes on the chosen interval and, along a subsequence, converge uniformly there to a convex function $f$. The outer normals $n_j$ on this graph satisfy $-d\cdot n_j\ge\delta>0$. There is uniform positive thickness behind the graph on shortening the interval, by (4). Write $q(t)=t b+f(t)d$ and denote its outward unit normal where defined by $n(t)$. At differentiability points of $f$, $f'_j(t)\to f'(t)$ by the convex secant inequalities.

## 2. Normal derivative and curvature at selected points

We need the uniform bound on every fixed bounded ball $B$,
$$
                  \int_{\partial K_j\cap B}|q_{K_j}|^2\,ds\le C_B k_j^2 .
                                                                    \tag{5}
$$
We distinguish the current $q_{K_j}$ by its obstacle subscript from the point $q_j(t)$. To prove (5), center a larger ball at $c$ and take its radius $R$ in a fixed interval of length one with the whole annulus outside $\overline D$. The integral of $|\nabla U_D|^2+k_j^2|U_D|^2$ over the annulus is $O(k_j^2)$ by the preceding star-shaped estimate with a fixed cutoff for $D$. Hence we may choose a transverse radius for which the corresponding circle integral is $O(k_j^2)$. On the circle outside $K_j$ the field and its derivatives are those of $D$.

For $U=U_{K_j}$, $Z=x-c$, integrate the divergence of
$$
        2\Re((Z\cdot\nabla\bar U)\nabla U)
                     +Z(k_j^2|U|^2-|\nabla U|^2)
$$
over the ball outside $K_j$. In the plane the divergence is $2 k_j^2 |U|^2$. On the obstacle the exterior-domain flux is $-(Z\cdot\nu_{K_j})|q_{K_j}|^2$. By (4) this support height is at least $r_0$. Thus the integral in (5), multiplied by $r_0$, is bounded by the outer flux, proving (5) independently of any downstream extension. The same calculation on a circle of radius $O(1+k_j)$ enclosing both obstacles gives a polynomial bound for the global current norm, using the fixed-host layer formula at large radius.

Restrict the front interval slightly. For almost every $t$ there is a subsequence, depending on $t$, on which for every small $\ell>0$,
$$
   \int_{t-\ell}^{t+\ell}
     \left(f_j''(z)+\frac{|q_{K_j}(q_j(z))|}{k_j}\right)dz
                              \le C_t\ell .                         \tag{6}
$$
Indeed the integrands on the larger interval have bounded $L^1$ norms by convexity, the slope bound and (5). The centered maximal averages have superlevel sets of length at most $C/M$ at level $M$, by the interval covering inequality. The set on which their lower limit is infinite has measure at most $C/M$ for every $M$ by Fatou's lemma, hence measure zero. This selects a subsequence with bounded maximal averages. The argument uses only deterministic integration in the graph parameter for the fixed incident direction.

Fix such a $t$ at which $f$ is differentiable and write $q=q_j(t)$, $n=n_j(t)$ temporarily. Let $T$ be the unit tangent in the increasing graph direction. Use coordinates $X=(x-q)\cdot T,\ Y=(x-q)\cdot n$. Convexity puts $K_j$ in $Y\le0$. On a fixed local interval the boundary is a graph $Y=g_j(X)$ with
$$
       -C_t X^2\le g_j(X)\le0,\qquad
       \int_{|X|\le\ell}|q_{K_j}(q+XT+g_j(X)n)|\,ds
                         \le C_t k_j\ell .                          \tag{7}
$$
Indeed (6) bounds the change of graph slope from its center by $C_t|z-t|$. Projection to $T$ is consequently uniformly invertible near the center and gives (7). The fixed thickness in the front chart ensures that a sufficiently small box contains no other wall, with the part below this graph in the solid.

## 3. A test on the support line

Write $k=k_j$, $\gamma(\xi)=\sqrt{1-\xi^2}$, and choose any smooth $\chi$ compactly supported in $(-1,1)$, equal to one near the limiting value of $d\cdot T$. The support can be as small as desired there. Form the test
$$
    L_j=\int_{\mathbb R} U_{K_j}(q+XT)\,
       \frac{k}{2\pi}\left(\int\chi(\xi)e^{-ik\xi X}\,d\xi\right)dX .
$$
We claim that on the selected subsequence
$$
                                L_j=O_t(k^{-1}).                   \tag{8}
$$
The constants may also depend on the chosen cutoff. To see this, take the exact Helmholtz solution
$$
    \Phi(X,Y)=\frac1{2\pi}\int
            \chi(\xi)e^{-ik\xi X}\frac{\sin(k\gamma(\xi)Y)}{\gamma(\xi)}
                      \,d\xi .
$$
It has zero value on the line and its $Y$ derivative is the testing kernel. For sufficiently small fixed $\epsilon>0$ and $|Y|\le\epsilon|X|$,
$$
    |\Phi(X,Y)|\le C_N k|Y|(1+k|X|)^{-N},\qquad
       |\nabla\Phi(X,Y)|\le C_N k(1+k|X|)^{-N}.                     \tag{9}
$$
In fact the two differentiated phases have $\xi$ derivatives in modulus at least $|X|/2$ before multiplication by $k$. Integrate by parts and then integrate the $Y$ derivative from the line.

Extend $U_{K_j}$ by zero in the solid. Its distributional Helmholtz source is $q_{K_j}\,ds$ on the boundary. Use Green's identity in $Y<0$ with $\Phi$ multiplied by a smooth cutoff equal to one near the origin and supported in the box of (7). Choose the box small enough that the fluid between the graph and the line lies in $|Y|\le\epsilon|X|$. All terms with derivatives of the cutoff are smaller than any inverse power of $k$ by (9), since on their fluid support $|X|$ is bounded away from zero. One may use the weak identity with the zero extension, or integrate up to $Y=-\eta$ and let $\eta\downarrow0$ for each fixed $j$. Any wall segment on the line contributes zero since $\Phi$ vanishes there. The line test outside the cutoff is likewise rapidly decreasing. For these estimates $U_{K_j}$ has a global polynomial value bound by the layer formula and the global current bound following (5). The perimeter is polynomial by (2) and convexity. In a disk of radius $r$ the wall length is at most $2\pi r$ by perimeter monotonicity applied to the convex intersection with the disk. This bounds the squared logarithmic singularity of the Hankel kernel uniformly by summing on dyadic disks, so Cauchy–Schwarz suffices even at the wall.

It remains to bound the graph integral of $|q_{K_j}\Phi|$. On a shell $\ell/2\le|X|\le\ell$, (7)–(9) bound it by
$$
                          C_N k^2\ell^3(1+k\ell)^{-N}.
$$
Summation for $N>3$ gives (8).

On the other hand, put $\omega(\xi)=\xi T+\gamma(\xi)n$. We have the exact data formula
$$
 L_j=e^{ikd\cdot q}
        -\frac{i}{4\pi}\int\frac{\chi(\xi)}{\gamma(\xi)}
           \int_{\partial D} q_D(y)e^{ik\omega(\xi)\cdot(q-y)}\,ds_y\,d\xi .
                                                                    \tag{10}
$$
Indeed, the incident contribution follows from Fourier inversion since $\chi(d\cdot T)=1$ for large $j$. The horizontal Fourier transform at frequency $k\xi$ of the outgoing fundamental solution in the plane is
$$
        \frac{i}{2k\gamma(\xi)} e^{ik\gamma(\xi)|Y|}
                             \qquad (|\xi|<1).
$$
This is the outgoing one-dimensional solution with derivative jump $-1$, obtained also by first taking positive imaginary part of the wavenumber and passing to the limit on the compact frequency support. Apply it to the scattered field $-\int_{\partial K_j}\Phi_k(x-y)q_{K_j}(y)\,ds_y$, where $\Phi_k$ is the outgoing fundamental solution. Every source lies in $Y\le0$, so the absolute value has one sign. Thus (10) holds first with $K_j$ in the inner integral. The angular transform $\int q_E(y)e^{-ik\omega\cdot y}\,ds_y$ is a common nonzero constant multiple of the scattered far field by the outgoing kernel asymptotic. Equality of the single patterns replaces it by the transform for $D$. No field of $D$ at $q$ is used in (10), even when $q$ is inside $D$.

## 4. Which reflected ray reaches the limit point?

Return to $q(t),n(t)$ for the limiting front, and write $p(n)$ for the unique point of the fixed host with normal $n$. At every $t$ selected in Section 2 we must have
$$
     q(t)=p(n(t))+v(t)\,r(p(n(t)))\qquad\text{for some real }v(t).   \tag{11}
$$
To prove this, inspect the phase of (10) after extracting the incident phase from the current,
$$
                 P(y,\xi)=d\cdot y+\omega(\xi)\cdot(q_j(t)-y).
$$
At the limiting central frequency $\xi=d\cdot T_{\rm lim}$ the outgoing direction is $r(p(n(t)))$, separated from $d$. Stationarity in the wall variable requires $d-\omega$ normal to the wall. Of the two points with parallel normal lines, just $p(n(t))$ is illuminated. The other lies strictly in shadow. Stationarity in $\xi$ requires the displacement to be parallel to $\omega$. Therefore if (11) fails we can choose the support in (10) so small that there is no joint stationary point outside a compact shadow patch. This persists along the selected subsequence. The current on that shadow patch is rapidly decreasing after demodulation. Elsewhere repeated integration by parts in the two variables gains arbitrary inverse powers using the derivative bounds of Section 1. Then $|L_j|\to1$, contrary to (8). This proves (11) on a full-measure set of the front interval.

There is an important sign in (11). At almost every point of this set,
$$
            1+\frac{2\kappa_D(p)v}{\beta}>0,\qquad
                      \beta=-d\cdot n(t)>0,\quad p=p(n(t)).         \tag{12}
$$
Here $\kappa_D$ is curvature. Indeed the derivative of the monotone slope of the limiting convex graph exists and is finite almost everywhere. At such a point use the arclength derivative, denote the unit tangent by $T$ and write $n'=\kappa_* T$ with $\kappa_*\ge0$. Differentiate (11) along the full-measure set on which it holds. This is legitimate using the one-sided slope function to define $n$ everywhere and $v=(q-p)\cdot r$ wherever needed. At a differentiability point of these functions the derivative of the difference is zero along a sequence of other points of equality. Write $\alpha=d\cdot T$, so $r=\alpha T+\beta n$. We have
$$
       p'=\frac{\kappa_*}{\kappa_D(p)}T,\qquad
       r'=2\kappa_*(\beta T-\alpha n).
$$
The normal and tangent parts of (11) give
$$
         0=\beta v'-2\alpha\kappa_*v,\qquad
         1=\frac{\kappa_*}{\kappa_D(p)}+\alpha v'+2\beta\kappa_*v .
$$
Eliminating $v'$ gives
$$
                  1=\kappa_*\left(\frac1{\kappa_D(p)}
                                           +\frac{2v}{\beta}\right).
$$
This proves (12) and also rules out zero limiting curvature at these points. It prevents a focus or a reversal of the reflected front from invalidating the modulus comparison below.

## 5. Magnitude of the measured contribution

Choose one such point $t$ with (6), (11) and (12) and keep its subsequence. Write $q=q_j(t)$, $T,n$ for the corresponding moving frame as in Section 3. By (12) the nearby ray map is nonsingular. More explicitly, taking arclength on $\partial D$ as the first variable, at a joint stationary point of (10) we have
$$
      q=y+v_j r(y),\quad \omega=r(y),\quad
      \beta_y=-d\cdot\nu_D(y)>0 .
$$
The phase Hessian at that point satisfies
$$
      P_{ss}=2\kappa_D(y)\beta_y,\qquad
      |P_{s\xi}|=\frac{\beta_y}{\gamma(\xi)},\qquad
      P_{\xi\xi}=-\frac{v_j}{\gamma(\xi)^2},
$$
since $\omega'$ is perpendicular to $\omega$ with length $1/\gamma$. Thus
$$
 \det P''=-\frac{\beta_y^2}{\gamma(\xi)^2}
                     \left(1+\frac{2\kappa_D(y)v_j}{\beta_y}\right). \tag{13}
$$
At the limit this is strictly negative. By the implicit function theorem there is a unique nearby critical point $(y_j,\xi_j)$ with $y_j\to p(n(t))$, $v_j\to v(t)$. By shrinking the fixed support of $\chi$ once more, there are no other critical points on it apart from possible deep-shadow contributions. Indeed the illuminated point at each frequency is fixed by the normal direction $\omega-d$, and therefore remains in the local chart. We have $\chi(\xi_j)=1$.

On a compact illuminated patch the current has the expansion
$$
        q_D(y)=e^{ikd\cdot y}\big(2ik\,d\cdot\nu_D(y)+O(1)\big)
$$
with the remainder bounded in each fixed smooth norm after demodulation. This follows from the current expansion cited in Section 1, or [the outgoing expansion up to the wall](inward-continuation-at-the-two-thirds-scale.md), Section 1. Apply two-dimensional stationary phase to (10). The signature is zero by (13). The prefactor of the leading stationary exponential is
$$
  \frac{-i}{4\pi}\frac{2ik(-\beta_{y_j})}{\gamma(\xi_j)}
             \frac{2\pi}{k\sqrt{|\det P''|}}
        =-\left(1+\frac{2\kappa_D(y_j)v_j}{\beta_{y_j}}\right)^{-1/2}.
$$
All bounds are uniform for the selected subsequence because its critical point tends to a fixed nondegenerate one. Consequently
$$
   L_j=e^{ikd\cdot q}
       -e^{ik(d\cdot y_j+v_j)}
            \left(1+\frac{2\kappa_D(y_j)v_j}{\beta_{y_j}}\right)^{-1/2}
       + O(k^{-1}).                                                \tag{14}
$$
By (8) the second modulus differs from one by $O(k^{-1})$. The quantity in parentheses stays positive, the curvature stays bounded away from zero and $\beta_{y_j}$ is bounded away from zero. Therefore
$$
                            |v_j|\le C_t/k_j .                      \tag{15}
$$
This bound is obtained from the modulus alone. It is unaffected by phase differences of arbitrarily many complete periods.

Finally $q_j(t)\in\partial K_j$ is within $C_t/k_j$ of a fixed compact illuminated arc of $D$ by (15). Use a slightly larger compact illuminated arc. Its exterior reflected rays fill a fixed outer neighborhood and are free of matching material by the [zero-free ray estimate](../scratchpad/illuminated-rays.md). At the wall or inside, the [illuminated collar theorem for arbitrary matching rivals](../scratchpad2/inner-clearance-on-an-illuminated-analytic-arc.md) gives either a shared material component $D$ or exclusion of the whole inward normal collar of depth $\log k_j/k_j$ there. That result uses analyticity on the illuminated arc only when forced by continuation of the rival field. It does not assume an analytic host or nesting. The nearest normal projection of $q_j(t)$ stays on the larger arc. Hence (15) is impossible unless $D$ is a component of $K_j$. Convexity then gives $K_j=D$, the required contradiction. $\square$

**What worked.** On a support line all the obstacle sources are on the same side. A filtered trace thus has an exact far-field formula even on a line passing through the known host. The local zero wall and two maximal-average bounds make this trace $O(k^{-1})$ at enough points. The monotonicity of the limiting normal gives the sign in (12). Without that sign, the absolute Hessian determinant alone could give the same modulus on the other side of a focus.

**Limits.** A nonconvex competitor can have no regular wall arc on its convex hull. The source sign or the local graph estimates can then fail. The theorem is planar, assumes a smooth fixed positively curved host, and gives an existence threshold for high frequency. The [checks](check_support_line.py) verify constants, signs and scales in the argument. For example, for the unit disk the largest absolute error of the reflected term in (14) on the six tests at each frequency was about $0.0751$ at $k=128$, $0.00137$ at $k=512$, $0.000211$ at $k=2048$ and $0.000106$ at $k=4096$. The product of error and frequency is still large at the first frequency. These tests check the formula including at interior evaluation points and do not establish a uniform threshold in (1).

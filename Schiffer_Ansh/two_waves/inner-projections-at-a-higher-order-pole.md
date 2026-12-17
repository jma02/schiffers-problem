# Both projections are inner at a higher order pole

Let the planar sound-soft obstacle $D$ have connected exterior and finitely many disjoint analytic Jordan boundary curves. Suppose the physical coordinate extends meromorphically to the compact double $\Sigma$ of the exterior including infinity. Equivalently, a meromorphic function on the exterior, including infinity, equals $\bar z$ along every boundary curve. We allow **every pole order at every point**. In particular a regular univalent rational parametrization of a simply connected exterior may have a pole of order $m\ge2$ at zero and any additional finite poles.

Use the notation of [the double proof](two-prescribed-waves-on-the-double-of-the-exterior.md). The physical coordinate translated by a rim point is $A$, the reflected one is $B(t)=\overline{A(\tau t)}$, with $\tau$ the reflection interchanging the two halves. Let $P$ be front infinity and $Q=\tau P$. Delete all poles of $A,B$ to obtain $E$. When needed for hyperbolicity, delete also one ordinary point on the rim away from the base and initial arc. Write $X=A(t)$ and $Y=B(u)$ on two copies of its covering disk. The physical section is $u=\tau t$ and the joined boundary has $u=t$.

**Theorem.** Fix $k>0$ and one incident direction $d$. Consider a reached real analytic zero arc of the total field off the joined boundary in regular charts. Take the closed irreducible complex curve through its lifted germ in the common zeros of the field and its physical conjugate, normalize, and take the universal disk as in Section 2 of the double proof. Both projections $\xi,\eta$ of this disk to the covering disks of $E$ are inner. That is, both have radial limits of modulus one almost everywhere on the unit circle.

A different admissible sound-soft competitor giving the same full complex pattern supplies such an arc by Section 1 of the double proof. The result applies also on the component through a simultaneous arc when more waves are given. It implies that every specified lift of each pole has a nonzero singular height measure, by the last paragraph of [the innerness argument for paired ends](paired-cusps-of-a-common-zero-curve.md). This is a deterministic assertion about the holomorphic maps. There is no exclusion of incident directions.

When $B$ is regular at $P$ or has just a simple pole there, use the innerness result in [Section 1 of the meromorphic Schwarz function proof](one-wave-and-a-meromorphic-schwarz-function.md). The disk and ellipse need no off-rim arc from a competitor. For innerness itself after deleting an ordinary point, the same ordinary trace and distance proof works with two original punctures as well. We treat $m=\operatorname{ord}_{\rm pole,P} B\ge2$.

The difficulty is that after an arbitrary path the trace on the $X$ axis need not have the known incident exponential plus a remainder of smaller exponential type. We will use just a rectangle on which zeros can be reached, and a finite substitute for the integral in [the unequal-order test](../scratchpad2/unequal-track-laplace-test.md). We first give the analysis of that rectangle.

## 1. What would happen if one projection covered nearly a whole rectangle?

Here $\lambda=k^2/4$, $\alpha=ik\bar d/2$, $\beta=ikd/2$ with $d$ in complex notation, and the known phase is normalized at the rim base. Write $G$ for the continued field. Take any sufficiently small fixed disk in the second covering disk on which $Y$ is a coordinate. Its image is contained in $|Y-Y_0|<\delta$ about an ordinary value, with the closed doubled disk available in the chart. We will choose $\delta$ small. Let $\mathcal U$ be the image in the **first covering disk** of all our curve points with second coordinate in this disk.

Near the first puncture $P$ we have
$$
                B(t)=P_0(X)=c X^m+O(X^{m-1}),\qquad c\ne0               \tag{1}
$$
with a convergent expansion in $1/X$. Use a lifted logarithm $z=\log X$ there. Put $p=(m+1)/2$, and fix $D_0=10$ and $D_1=10(m+5)$. For a large real $L$ consider rectangles
$$
         L\le\Re z\le D_1 L,\qquad |\Im z-b|\le W .                       \tag{2}
$$
The constant $W$ is sufficiently large depending on the fixed data. We allow an arbitrary initial path to the fixed cutoff circle at the middle angle, with compact length bounded by a fixed power of $L$, including any turns at the cutoff. Equivalently one can put $b$ in a bounded interval modulo $2\pi$ by including the earlier turns in the path. The threshold on $L$ may depend on the power bound.

**Rectangle assertion.** At least one of the two real coordinate projections of the part of (2) missed by $\mathcal U$ has length at least $1/10$.

We prove this by contradiction. For this path and throughout the bounded angular window the trace at $Y_0$ has the form
$$
        G(X,Y_0)=e^{\alpha X+\beta Y_0}+R(X)+M(X,Y_0),\qquad
             \log^+|R(X)|\le C L^j+C\sqrt{|X|}.                          \tag{3}
$$
Here and below $j$ denotes a fixed finite exponent, enlarged when necessary. The last term is a solution $M_{XY}=-\lambda M$ entire in $Y$ on the lifted $X$ chart, with
$$
     M(X,P_0(X))=0,\qquad
         \log^+ |M(X_0,Y)|\le C L^j+C\sqrt{1+|Y|}                        \tag{4}
$$
at a bounded fixed terminal anchor $X_0$ on the cutoff, prior to radial continuation. One can take the same anchor modulo the turns for all windows, increasing the angular allowances by a constant.

For clarity, the decomposition is (1) of the [centered continuation proof](../scratchpad2/rational-centered-continuation.md) with the coordinates exchanged. The compact continuation of Section 1 of the double proof does not require any restriction on the pole orders. Compare the first access with a native one through the front. The native horizontal trace at the base of the other variable is the plane plus a small trace by the exterior layer. Changes with an entire small horizontal edge remain small there. Changes with an entire small vertical edge give the solution $M$ on the native terminal path by rectangular integration and have zero diagonal on simultaneous continuation. Continuing only one variable around the initial loop adds a compact history integral, entire and small in the moving physical coordinate. Transport the second variable to $Y_0$ along its fixed path. The compact generator estimate of the double proof bounds the multiplicative costs by $e^{C(1+\ell)}$ at compact length $\ell$, with the coefficient of the square root in the edge bound fixed. This proves (3)–(4). None of these estimates assume that $M(X,Y_0)$ is small as $X$ grows.

On bounded vertical disks the total field and its first derivatives on this access have positive logarithm at most
$$
                         C L^j+C |X|^p .                                 \tag{5}
$$
Indeed the ordered primitive argument in Section 2 of the centered continuation proof applies to $M_Y$ by integrating $(M_Y)_X=-\lambda\int_{P_0(X)}^Y M_Y(X,y)\,dy$. The two lengths after the cutoff are $O(1+|X|)$ and $O(1+|X|^m)$. Their geometric mean bounds the log cost from the two factorials, and the initial edge on this path adds $O(L^j+1+|X|^{m/2})$. The same argument works at a slightly enlarged angular window. The other terms follow from (3) by bounded vertical transport or from the same decomposition throughout the fixed vertical chart.

Suppose both missed projections have length less than $1/10$. On any full horizontal line segment of (2) contained in $\mathcal U$, at every $X$ there is a $Y_*$ in the small disk with $G(X,Y_*)=0$. No continuity of its choice is required. With
$$
                 N(X)=\sup_{|Y-Y_0|\le\delta}|G_Y(X,Y)|,
$$
we have $|G(X,Y)|\le 2\delta N(X)$ on the disk. Since $G_{XY}=-\lambda G$, along every path of such points,
$$
            N(X_{\rm end})\le N(X_{\rm start})
                            \exp(2\lambda\delta\,\operatorname{length}_X).
$$
This follows by integration and Gronwall's inequality, and uses length in the $X$ plane. For any point at distance at least one from the sides of (2), choose a small surrounding rectangle with full horizontal and vertical sides in $\mathcal U$, each at distances between $1/4$ and $1/2$ in the log coordinates. Every point on its boundary can be reached on these lines from $\Re z=L$ with physical length at most $C|X|$, using the modulus at the original point. By (5) at the start and the maximum principle inside the small rectangle,
$$
             \log^+|G(X,Y_0)|\le C L^j+C e^{pL}+ C_0\delta |X|.            \tag{6}
$$
The last coefficient $C_0$ is independent of the size of the chosen disk.

Translate $x=X-X_0$, $y=Y-Y_0$. Put
$$
  h(x)=M(X_0+x,Y_0)=-a e^{\alpha x}+b_0(x),\qquad
  f(y)=M(X_0,Y_0+y),\qquad a=e^{\alpha X_0+\beta Y_0}\ne0 .
$$
On shrinking the angular window by a further fixed amount, for $e^{L+2}<|x|<e^{D_1L-2}$ the following bounds hold, with $\epsilon>0$ as small a fixed constant as desired by choosing $\delta$ small,
$$
 \begin{split}
     \log^+(|b_0|+|b_0'|)&\le C L^j+C e^{pL}+\epsilon |x|,\\
     \log^+(|f|+|f'|)&\le C L^j+C\sqrt{1+|y|}\qquad(y\in\mathbb C).
 \end{split}                                                             \tag{7}
$$
These follow from (3), (4), (6) and Cauchy's inequality. Up to the lower cutoff on the fixed access and initial rays the first bound holds with just $C L^j+C e^{pL}$, by (5) and the estimates for $M$. The track $y=P_0(X_0+x)-Y_0$ is a zero of this translated solution. We show that (7) and this track are incompatible.

## 2. A finite Laplace integral that still detects the plane

Write $y=y(x)$ for the track in Section 1. Use the scales
$$
 Z=e^{D_0L},\qquad r=Z^{(m-1)/2},\qquad K_0=Zr,\qquad
                      N_0=\lfloor r\sqrt Z\rfloor .
$$
In particular $L^j+e^{pL}=o(r)$, $N_0=o(K_0)$ and $r=o(N_0)$. Choose a point $x_*$ of modulus $Z$ with argument within $2\pi$ of the middle of the angular window at which $-\lambda c x_*^{m+1}$ is positive. Use the root
$$
            T=2\sqrt{-\lambda xy(x)},\qquad s=T/(2x),\qquad v=\log s
$$
with $T$ asymptotically positive there. Write $v_*$ for the value at $x_*$, taking its imaginary part bounded by $\pi$ by a choice of logarithm. On a fixed small disk about $v_*$ this gives a regular parametrization since $d\log s/d\log x=(m-1)/2+O(1/x)$. There $|x|\asymp Z$, $|T|\asymp K_0$, $|s|\asymp r$, and $T$ has argument near zero.

For $\zeta=e^v$ define
$$
 \mathcal H(v)=h(0)-\frac{a\alpha}{\zeta-\alpha}
       +\int_0^{Z^{m+3}/\zeta} e^{-\zeta t} b_0'(t)\,dt
       +\int_0^\infty e^{\lambda y'/\zeta} f'(y')\,dy'.                  \tag{8}
$$
Start the first path on the prescribed access in $x$ from the anchor and finish on the ray of angle $-\Im v$ modulo $2\pi$, lifted to agree at $v_*$ with the direction of $x_*$ up to a small adjustment. Use a decaying ray for the last integral. The meromorphic term is the exact integral of the exponential derivative out to infinity when $v$ is near $v_*$. Only the remainder has a moving finite endpoint.

For **any** fixed large $J$, choose $W$ large enough beforehand. The product
$$
                       \mathcal B(v)=(e^v-\alpha)\mathcal H(v)
$$
is holomorphic on
$$
 \log(|\alpha|/2)<\Re v<\log r+J,\qquad |\Im v|<J,
$$
and there
$$
              \log^+|\mathcal B|\le C_J r,\qquad
              \mathcal B(v)=-a\alpha \quad(e^v=\alpha).                 \tag{9}
$$
Indeed $Z^{m+3}/|\zeta|$ is beyond $2Z$ and below $e^{D_1L-3}$ throughout for large $L$. The lifted paths stay in the allowed window after the initial compact connection. The holomorphic dependence follows by local deformation with the same lifted endpoints, and by decay on the rays for the entire last integrand. For (9) choose $\epsilon<|\alpha|/8$ in (7), giving decay on the terminal ray, and use a fixed bounded connection to it at cost $O_J(L^j+|\zeta|)$ in positive logarithm. The last integral costs $O(L^j+1+|\zeta|)$ by maximizing $C\sqrt t-\lambda t/(2|\zeta|)$ for $t\ge0$. The nonzero value in (9) is bounded away from zero independently of the access, since $X_0$ is bounded.

On the small disk about $v_*$ the zero track gives
$$
   \sqrt{T/(2\pi)}\int_{-\theta_0}^{\theta_0}
                    e^{-T(1-\cos\theta)}\mathcal H(v+i\theta)\,d\theta
                       =O(e^{-c_1 K_0}).                                \tag{10}
$$
Here $\theta_0>0$ is sufficiently small and fixed. This is the calculation in Section 2 of the [unequal-order test](../scratchpad2/unequal-track-laplace-test.md), with the large coordinate called $y$ here. To verify the cutoff, insert the circle kernel with exponent $\zeta x-\lambda y/\zeta$ in the characteristic formula with derivatives $h',f'$ and take $\zeta=s e^{i\theta}$. At the endpoint it gives $T\cos\theta$. On the small arc extend the terminal paths from $x,y$ outwards along their rays. For $b_0'$ stop at the modulus of the finite endpoint, then make the small angular adjustment there. The tail and adjustment beyond the physical endpoint cost $O(e^{-c_2 K_0})$ after normalization, since $|\zeta x|=|\lambda y/\zeta|=|T|/2$ and the rays have strict decay. The plane and $f'$ can be extended to infinity with the same loss. On the rest of the circle the exponent on each straight terminal segment interpolates between $T\cos\theta$ and $T e^{\pm i\theta}/2$, giving a strict gap. Compact connections cost $O(r+L^j)$ in positive logarithm and the traces up to the two physical endpoints cost $O(L^j+e^{pL}+Z+Z^{m/2})=o(K_0)$. This proves (10).

We need more than the first term of Gaussian asymptotics. We specify the change in the number of terms in Sections 3–4 of the unequal-order test. Use $N_0$ above in place of the number of terms there. With
$$
 \frac{\mathcal H(v+2i\arcsin(u/2))}{\sqrt{1-u^2/4}}
       =\sum_l g_l(v)u^l,\qquad a_j(v)=(2j-1)!!\,g_{2j}(v),
 \qquad F(v,\tau)=\sum_{j<N_0}a_j(v)(\tau/K_0)^j ,
$$
we have $a_0=\mathcal H$ and $2(j+1)a_{j+1}=((j+1/2)^2-\partial_v^2)a_j$. On a smaller fixed disk the bounds on the coefficients and two derivatives are $e^{C r}(C(1+j))^j$ by (9). Consequently $F$ is bounded by $e^{C'r}$ on every fixed bounded $\tau$ disk. Taylor expansion of (10) through degree $2N_0-1$ in $u=2\sin(\theta/2)$ gives
$$
 \begin{split}
 F(v,K_0/T)&=O(E_1),\\
 \tau^2 F_{\tau\tau}+(2\tau-2K_0)F_\tau+(1/4-\partial_v^2)F&=O(E_1),\\
             E_1&=\exp(-c_3 N_0\log Z).
 \end{split}
$$
The first remainder is at most $e^{C r}(C N_0/K_0)^{N_0}$ plus exponentially small tails. The second consists of the last coefficient by the recurrence and has the same bound up to polynomial factors. These estimates use $K_0/N_0\asymp\sqrt Z$.

For the propagation to $\tau=0$ use (11) there, shifting $\tau$ by $K_0/T$ whose first two derivatives are uniformly bounded. The inequality on $N_0$ nested disks of spacing a fixed constant times $1/N_0$ costs $C N_0/K_0$ times the next supremum with $\tau$ radius increased by $1/N_0$, plus $C N_0^2/K_0$ times its integral from zero to the current radius. Indeed integrating the equation once after shifting combines the two pure $\tau$ derivative terms into endpoint terms, and the mixed term needs just one $v$ derivative at the endpoints. Only the integrated second $v$ derivative costs two Cauchy factors. Iterating gives a bound
$$
               C E_1 e^{C N_0}
                    +e^{C N_0+C r}(2C N_0/K_0)^{N_0}.
$$
Here $l$ integrations contribute an extra factor bounded by $C^l/l!$ on a fixed enlarged radius, and the binomial sum is bounded as in that proof. Thus on a fixed smaller $v$ disk,
$$
                       \log|\mathcal B(v)|\le-c_4 N_0\log Z .           \tag{11}
$$

Finally take a fixed $d_0$ so large that $(m-1)\log 2/(2d_0)<1/4$, then $J$ large compared to $d_0$, and $W$ large compared to $J$. Use three circles on $\mathcal B$ with log upper bound $C_J r$. The positive deficit of a disk log supremum from this bound is multiplied by at least $1/2$ on going from radius $d_0$ to $2d_0$ when radius $4d_0$ is available. Enlarge the initial disk in (11) to radius $d_0$ at a fixed factor loss. Step toward $\log|\alpha|$ in horizontal steps of length at most $d_0$, stopping at distance $5d_0$ from the left edge. This costs at most $\log r/d_0+O(1)$ steps. Finish by a bounded chain of smaller disks to a logarithm of $\alpha$. The deficit there is at least
$$
                 c_5 N_0\log Z\ r^{-\log 2/d_0}\gg r ,
$$
contradicting (9). This proves the rectangle assertion. Longer angular windows are used only for a **fixed** number of turns, independent of $L$.

## 3. Approaches to the boundary of the covering disk

We work in the first covering disk with the hyperbolic metric of curvature $-1$, centered at the base of the paths. A standard cusp above $P$ is a horoball in a half-plane coordinate $V$ with
$$
                 z=\log X=V+c_*+O(e^{-\Re V}) .                          \tag{12}
$$
This follows from the simple pole in the ordinary cusp parameter $e^{-V}$. The additive imaginary constant is chosen modulo turns and the bound is uniform across lifts. The hyperbolic metric in $V$ is $|dV|/\Re V$.

**Claim.** For almost every $\omega$ on the unit circle there are points $w_i\to\omega$ nontangentially, a fixed hyperbolic radius $C_\omega$, and probability measures $\rho_i$ supported in the ball of radius $C_\omega$ about $w_i$ **outside** $\mathcal U$, whose disk Green potentials are bounded above by a constant independent of $i$.

Here are the details. Divide the circle into dyadic arcs of level $n$, each of normalized length $2^{-n}$. Test the point $a$ of modulus $1-2^{-n}$ in the middle direction of each arc. For any $\gamma>0$ one can choose a fixed compact core and a constant $C_\gamma$ so that except on arcs of total length at most $\gamma$, the point projects to the core and has an access of compact length at most $C_\gamma (1+n)^4$.

Indeed use the packing argument in [the path estimate](rational-exterior-degree-two.md). Disjoint standard horoballs at base distance in $[j,j+1)$ number at most $C e^j$, and the shadow of penetration by hyperbolic depth $s$ has length at most $C e^{-j-s}$. Rays crossing a dyadic arc stay within bounded distance of its middle ray up to the tested radius. Excluding maximum depth $C_\gamma+3\log(2+j)$ in each band therefore costs arbitrarily small total length, by increasing $C_\gamma$. Projecting excursions to cutoff circles costs at most the length times the exponential of maximum depth, giving the fourth power. To bound the depth **at** the tested radius, write $d$ for its hyperbolic distance from zero. For a horoball at distance $j+O(1)$ the angular length at radius $d$ giving depth at least $s$ is at most $C e^{-(j+d+s)/2}$, and it is empty for $j>d-s+C$. This follows directly from the Poisson kernel formula for horoballs, with kernel at radius $d$ bounded by $C e^{-d}/(e^{-2d}+\theta^2)$ at angular separation $\theta$. Multiplying by the count and summing gives $C'e^{-s}$, also for the middle tests after a bounded depth adjustment. This proves the assertion about the core.

In every retained arc choose a lift over $P$ whose ideal point lies in the middle third of the arc and whose cutoff horocycle is within bounded distance of $a$, uniformly for this core. We justify that choice. The ideal points over $P$ are dense. A radius whose endpoint is not a cusp point visits a fixed compact core arbitrarily far out, since otherwise its tail stays in a single disjoint lifted horoball. Bring such visiting points back to a fixed compact part of the disk by deck transformations. Their inverse transformations along a subsequence send every boundary point except possibly one to the endpoint, by the disk automorphism formula. Apply this to two different ideal points over $P$ (a cofinite hyperbolic group cannot fix a single cusp, since a discrete group fixing that cusp and containing its translation would be cyclic with infinite quotient area). This proves density since cusp points are countable. In a frame centered at $a$ the middle third subtends an angle bounded below. After returning $a$ to a fixed compact part, finitely many such ideal points suffice to meet all arcs of that size by compactness. Their cutoff horocycles have bounded distance, proving the choice.

Set $L=\sqrt n$. In the chosen half-plane take $w$ at $V=L+i\Im V(a)$. The real part of $V(a)$ is bounded above and below by positive constants. The point is on the geodesic from $a$ toward the chosen ideal point. By the disk automorphism formula its boundary distance is comparable to $2^{-n}/L$ and it is within $C2^{-n}/L$ of that ideal point. For example, in the frame at $a$ the radial parameter toward that point is $(L-\Re V(a))/(L+\Re V(a))$. Returning to the disk multiplies distances near the indicated end by a factor comparable to $2^{-n}$ since the end is in the middle third. Thus there is a dyadic subarc inside the tested arc, of length at least $c 2^{-n}/L$, throughout which $w$ lies in a fixed nontangential cone. Use level $n+\lceil\log_2 L\rceil+C_1$ for these subarcs with fixed sufficiently large integer $C_1$.

For almost every direction there are infinitely many such choices, allowing the core and constants to depend on the direction. Indeed for a fixed core take levels $n=j^2$ so each next partition refines the subarcs selected earlier for large $j$. If the set avoiding all selected subarcs from some level onward had measure greater than $\gamma$, the remaining union of whole arcs after earlier deletions would have measure at least that large at every step. At least a fixed positive measure of those arcs would be retained tests, so the new disjoint deletions would cost at least a fixed positive multiple of $1/j$ at every step. This is impossible. Take the increasing union over starting levels and then let $\gamma$ decrease to zero using a countable choice of cores.

In each such lift use (2) with disjoint angular windows of width $2W$ separated by gaps of one, within $|\Im V-\Im V(a)|\le L$ up to the bounded adjustment (12). There are at least $c_W L$ of them. All the rectangles lie in a bounded hyperbolic ball about $w$ by (12). The path to the chosen cutoff can start with the indicated access to $a$, then a uniformly bounded connection, then $O(1+L)$ turns at the cutoff. In fact in $V$ the horizontal segment from $V(a)$ to a fixed cutoff height has bounded length and does not change the imaginary coordinate. Thus the path length requirement of Section 1 is met uniformly.

The set $\mathcal U$ is open by the nonconstant first projection on the normalized curve. In each closed rectangle put a probability on its compact missed set by lifting normalized length on a coordinate projection of length at least $1/10$. One can choose the lowest point in the remaining coordinate in each fiber, a Borel choice by compactness. Its mass in any Euclidean $z$ disk of radius $r'$ is at most $\min(1,20r')$. Give equal mass to the rectangles. Because of their spacing the result assigns mass at most $C r'/L$ to each such disk of radius $r'\le L$. In the frame centered at $w$, the change from $z$ to the disk on this region scales distances by factors comparable to $1/L$ by (12) and the half-plane formula. Hence the transferred probability in a fixed compact subdisk assigns at most $C r'$ to any disk of radius $r'\le1$. Integrating the logarithmic singularity in layers gives a uniform upper bound on the Green potential, unchanged on returning to the original disk. This proves the claim.

## 4. Interior limits

Suppose $F$ maps a disk holomorphically into $\mathcal U$. Then its radial limits are inside the target disk almost everywhere. To see this let $\nu$ be the image of normalized arclength by the radial limits, restricted to the open disk, and use the Green function
$$
              g(v,y)=\log\left|\frac{1-\bar y v}{v-y}\right|.
$$
The Poisson kernel $P_v(\omega)=(1-|v|^2)/|\omega-v|^2$ satisfies $\int P_v(\omega)d\nu(v)\le P_{F(0)}(\omega)$ by Fatou's lemma. At every direction of the claim form the potentials $G_i(v)=\int g(v,y)\,d\rho_i(y)$. Each is bounded, harmonic on $\mathcal U$ and tends to zero at the outer circle. Taking radial limits of the bounded harmonic function $G_i(F)$ gives
$$
                    G_i(F(0))=\int G_i(v)\,d\nu(v).
$$
For fixed interior $v$ we have $G_i(v)/G_i(0)\to P_v(\omega)$ by the formula for $g$ and approach of the supports. Also
$$
                        G_i(v)/G_i(0)\le C_\omega P_v(\omega)             \tag{13}
$$
for all $v$ and sufficiently large $i$. Indeed $G_i(0)\asymp 1-|w_i|$. In a slightly enlarged hyperbolic ball about $w_i$ use the uniform potential bound and nontangential approach. Outside it $g(v,y)\le C(1-|v|^2)(1-|y|^2)/|1-\bar y v|^2$ since the hyperbolic distance is bounded below. For $y$ in the support, $|\omega-v|\le C|1-\bar y v|$ by $|\omega-y|\le C(1-|y|)$ and $|y-v|\le |1-\bar y v|$. This proves (13). By dominated convergence we have equality in the Poisson inequality at almost every direction. Integration gives $\nu(\mathbb D)=1$.

If $\eta$ has interior radial limits on a set of positive measure, choose one of the small disks of Section 1 in which these limits lie on a positive-measure subset. The exceptional critical points for $Y$ are countable and a bounded nonconstant holomorphic function has a specified radial limit only on a null set. Use a countable cover and shrink to a compact subset of the chosen disk for the limits. As in [the paired cusp proof](paired-cusps-of-a-common-zero-curve.md), take a positive-measure subset $F_0$ with uniform approach in fixed small nontangential cones. Its Poisson integral $p_0$ is at most $1-\epsilon_0$ on the preimage of the chosen small circle for some $\epsilon_0>0$. Indeed a centered interval comparable to the boundary distance must there miss $F_0$ close to the unit circle. On a compact remainder use the strict maximum principle, taking $F_0$ of measure less than one.

Take a point mapping into the small disk with $p_0>1-\epsilon_0$, and map a disk conformally onto its component of the preimage, centered at this point. The component is simply connected by the maximum principle for the disk coordinate. On this disk the first projection has radial limits inside by (13) and the second stays compact. Hence almost every radius ends inside the original parameter disk. Indeed the normalization is proper over compact subsets of the product with finite fibers. The connected cluster set of the lifted path on the normalization is therefore a point, and a final evenly covered neighborhood gives an interior limit on its disk cover. Such a limit lies on the boundary of the component, with $\eta$ on the chosen small circle, by continuity of the inverse conformal map at interior points. This is impossible for the bounded harmonic function $p_0$ with the indicated central value. Thus $\eta$ is inner. Reflection $(t,u)\mapsto(\tau u,\tau t)$ preserving the curve through the real arc, or the same argument with the ordinary exterior ends exchanged, proves innerness of $\xi$.

**What worked.** A nearby zero on each line controls propagation of the derivative in a small chart. Only the remainder in (8) needs a finite cutoff. Taking more Gaussian moments pays for the propagation back to the fixed incident pole. Using many separated angular windows gives uniformly bounded Green potentials even though the omitted length in each rectangle is only fixed.

**Where this stops.** The estimate with one coordinate confined to a fixed small disk does not bound its motion over a second deep puncture. Innerness gives singular measures for individual lifts. It does not yet show that any prescribed pair of those measures overlaps. The [checks](check_high_pole_projection.py) test the analytic scales, the recurrence and the potential estimates. The proof uses no numerical lower bounds.

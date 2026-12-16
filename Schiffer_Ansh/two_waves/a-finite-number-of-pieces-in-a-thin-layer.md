# A finite number of pieces of arbitrary shape in a thin layer

Work in the plane at $k=1$ with the two sound-soft obstacles
$$
                         K_n\cup A_n,\qquad W_n\cup A_n .
$$
Use closed solids, $C^2$ boundaries and connected exteriors. Assume $0<a<b<c$, $\eta_n,\epsilon_n\downarrow0$ and
$$
 \begin{aligned}
 \overline B_{a-\eta_n}&\subset K_n\subset\overline B_{a+\eta_n},\\
 \overline B_{b-\eta_n}&\subset W_n\subset\overline B_{b+\eta_n},\\
 A_n&\subset\{c-\epsilon_n\le |X|\le c+\epsilon_n\}.
 \end{aligned}                                                     \tag{1}
$$
For other fixed wavenumbers use the coordinates $kX$. We compare entire complex far-field patterns at directions prescribed in advance.

In the angular coordinate $x=c\theta$ modulo $2\pi c$, consider a component of $A_n$ whose projection is an interval of length $w_n$ such that
$$
               w_n\longrightarrow0,\qquad
               \epsilon_n^2/w_n\longrightarrow0.                   \tag{2}
$$
Require that **no other component projects into the interior of this interval**. The endpoint rays may meet other components. We count a limiting point $x_*$ if such a component is specified along the sequence with interval midpoint tending to $x_*$. Distinct points use distinct components for large $n$. This condition concerns occupied sectors. It does not require any specified width of free passage through the surrounding material.

Let $E$ be the real Dirichlet eigenspace at eigenvalue one on $a<|X|<b$. Continue its elements to $|X|>0$ by radial separation, and write
$$
                     t=\dim\{f\in E:f(c,\cdot)=0\}.
$$

**Theorem 1.** Fix $N$ directions distinct up to sign. If $2N\ge t+2$, there is a finite integer $J$ depending only on $a,b,c$ and these directions with the following property. If there are at least $J$ distinct limiting points as above, at least one of the $N$ patterns distinguishes the two obstacles for all sufficiently large $n$.

In particular, at the [annulus of orders 1 and 20](two-prescribed-annulus.md), two fixed nonopposite directions suffice at **every** $c>b$ since [there is no common third zero](no-third-circle.md). If neither factor vanishes at $c$, one prescribed direction suffices. There is no required minimum separation of the limiting points. All $J$ points may be in an arbitrarily short fixed arc. The number of other components, their placement outside the specified sectors and their shapes are unrestricted within (1).

**Theorem 2.** At the same annulus any two fixed distinct directions, including opposites, suffice at every $c>b$ if the limiting points are dense on the circle. In fact there is a fixed $\delta>0$ giving the following version for a **single pair of obstacles**. In (1) omit $n$ and assume $0<\eta,\epsilon<\delta$. Suppose the midpoints of components satisfying
$$
                            \epsilon^2/\delta<w<\delta             \tag{2a}
$$
and the same projection restriction come within distance $\delta$ of every point of the circle. Then at least one of the two patterns differs.

The proofs use the following fact. On an interval where a limiting real field is positive just above the layer and vanishes on its limiting circle, two of the indicated components give a sign bound on the other side **between them**. The components may have arbitrarily many folds. We first construct paths to each component and then use the two sides of each limiting point in an analytic argument.

## 1. A path from each side

Use either sign in the coordinates
$$
          x=c\theta,\qquad y=\pm c\log(|X|/c),\qquad
          s=2\epsilon_n .
$$
For all large $n$ the material lies in $|y|\le s$. A real field $v_n$ in a fixed strip about $y=0$, continuous and zero on the material, satisfies in the fluid
$$
             (\partial_{xx}+\partial_{yy}+V(y))v_n=0,\qquad
                          V(y)=\exp(\pm 2y/c).                    \tag{3}
$$
Extend by zero on the material. We use the following assumptions on a fixed angular interval, working locally on its compact subintervals.

* The $v_n$ are bounded. On $y>0$ they converge on compact sets to a smooth solution $v$ up to the line, with $v(x,0)=0$ and $d(x)=v_y(x,0)>0$.
* For $h_n>0$ tending to zero, $v_n/h_n$ converge on compact sets on $y<0$. There is a fixed power bound near the line
$$
                 |v_n|/h_n\le C |y|^{-P}\qquad (y\le-6s).        \tag{4}
$$
* For the measured fields we have uniform doubling on physical fluid disks, meaning that the supremum of the absolute value on the doubled disk is at most a fixed constant times that on the disk when the fourfold disk is in the fluid. We use this only to obtain (4) and a bound on one path below. Indeed (4) follows by doubling down from fixed depth in steps proportional to the depth, as in [the variable scale argument, Section 1](shrinking-layers-with-unequal-disks.md).

Take one of the components in (2) with its projection inside our interval, translate its midpoint to zero and write $w=w_n$. We work with projection intervals remaining in a compact subinterval. On either side put $Y=y$ or $Y=-y$, so the side in question is $Y>0$. Consider the rectangle
$$
                   |x|<w/2,\qquad -2s<Y<2Ds
$$
with $D\ge 8$ fixed. There is a Jordan domain in the fluid bounded by the top, the two vertical sides down to their first contacts with the specified component, and **one arc of that component** connecting the contacts. Indeed the component is a closed Jordan solid by the boundary and connected exterior hypotheses. Use the uppermost points at the two extremal abscissas. The arc of the boundary between them on the upper side touches neither vertical line in its interior. To see the ordering, join any finite set of points of contact horizontally outwards to the respective sides of a slightly wider rectangle. These disjoint segments in the annulus between the solid and the wider rectangle preserve the cyclic order on its two boundary curves, by cutting along one segment and using planar separation. Thus the two topmost points are consecutive on the upper side among all contacts. The Jordan domain above this arc is disjoint from the solid, since the solid interior is connected, lies between the vertical lines and has boundary also on the other arc. Other material is excluded by the projection assumption.

Map the unit disk conformally to this domain by $f$, taking $0$ to $(0,Ds)$. Use the [Riemann mapping theorem and Carathéodory boundary correspondence](https://people.maths.ox.ac.uk/belyaev/TCC/lecture_notes.pdf#page=23) for the Jordan domain. In the parameter circle the arc of material has length $l$ satisfying
$$
 \frac l{2\pi}\ \ge\
 \frac{\sinh(\pi Ds/w)}{\sinh(\pi(2D+2)s/w)}
 \ \ge\ \frac D{2D+2}\exp(-\pi(D+2)s/w).                         \tag{5}
$$
For the first bound compare its harmonic measure with the harmonic function
$$
        \cos(\pi x/w)\,
        \frac{\sinh(\pi(2Ds-Y)/w)}{\sinh(\pi(2D+2)s/w)} .
$$
It is zero on the artificial sides and top, and at most one on the arc. For the second bound use that $(1-e^{-u})/u$ decreases for $u>0$. In particular $\log^+(1/l)=o(1/s)$ by (2).

We record two estimates for $b_n=v_n\circ f$, including the possible reversal of $Y$. In the unit disk its equation is $-\Delta b_n=q b_n$ with $q=(V\circ f)|f'|^2$ in the corresponding coordinates. Write $\mathcal G$ for the positive Green operator for $-\Delta$ with zero boundary data, followed in its input by multiplication by $q$. On the disk or any subdomain of it,
$$
      \|\mathcal G\|_{\infty\to\infty}=o(1),\qquad
                   \mathcal G T\le o(1)T                         \tag{6}
$$
where the second estimate is used on the disk for positive harmonic $T$. Indeed the image has area at most $(2D+2)sw$. Change variables using conformal invariance, bound $V$ by a constant and use the logarithmic Green bound in a fixed enclosing disk, as in [(4) of the circle domain proof](bounded-component-count-near-a-four-mode-annulus.md). For the second estimate also use $G(z,\zeta)T(\zeta)/T(z)\le3(1+G(z,\zeta))$ by mapping $z$ to zero and using the Poisson kernel. Both estimates are uniform in the shape. For a fixed configuration the solutions are bounded and continuous on the closure. Green representation thus follows by exhaustion and (6).

**Path from below.** Take $Y=-y$ and $D=8$. Along the image of the radius to the midpoint of the material arc,
$$
        |v_n|/h_n\ \le\ C s^{-P}\max(1,l^{-P'})
                            =\exp(o(1/s))\ \text{as an upper bound}.       \tag{7}
$$
Here and below the last notation means the bound can be taken at most $\exp(\gamma_n/s)$ with $\gamma_n\to0$.

Here are details. First $|b_n(z)|/h_n\le C s^{-P}(1-|z|)^{-P'}$ throughout the disk. At the center, a fixed small parameter disk maps into $Y>6s$, by the positive harmonic function $Y\circ f+2s$ and Harnack's inequality. At a point of depth $u=1-|z|$ the image of a parameter disk of radius $\beta u$ is comparable with a physical disk of radius $\beta u|f'(z)|$, with uniform factors for small fixed $\beta$. The fourfold clear disks needed in the comparison are supplied by the image of the disk of radius $u/2$. This follows from Koebe distortion and the one-quarter theorem, exactly as in [the uniform bound in Section 2](bounded-component-count-near-a-four-mode-annulus.md), composing also with the inverse logarithmic coordinates, which have derivative modulus close to one. Doubling along the radius costs $O(1+|\log u|)$ steps and proves the power estimate.

To reach the endpoint, center a disk of radius $r=\min(1,l)/10$ at the arc midpoint in the parameter plane. On the part in the unit disk maximize $m(z)^{P'}|b_n(z)|/h_n$, where $m$ is the distance to the small disk's circumference. This expression is zero on the boundary. At a positive maximum the supremum on a disk of radius $\delta m$ about the maximizer intersected with the unit disk is at most $(1-\delta)^{-P'}$ times the value of $|b_n|/h_n$ there. If $u\le\delta m/4$, at least $1/8$ of the averaging disk lies outside the unit disk. The harmonic extension of the modulus on the intersection is zero on the circular edge and extends subharmonically by zero there. Its mean, plus the Green error in (6), bounds the modulus at the center by a factor $(7/8+o(1))(1-\delta)^{-P'}$ times itself, impossible for small fixed $\delta$. At greater depth the power estimate bounds the weighted maximum by $C s^{-P}$. On the inner half of the small disk $m\ge r/2$, proving (7) there. The rest of the radius follows directly from the power estimate. Extend the path vertically from its center to $y=-16s$ using (4).

**Path from above.** Pass to a subsequence where either $s\log(1/h_n)\to0$ or $h_n\le e^{-\kappa/s}$ with fixed $\kappa>0$. In the first case the global bound already gives $|v_n|/h_n\le\exp(o(1/s))$ everywhere. For both cases we need positivity above a strip of width tending to zero. In the second case we also need a path down to the material.

Set $\sigma=\max(s,h_n^{1/M})$ with $M>P+2$. On compact subintervals and for small fixed $y_0>0$ we have
$$
      |v_n(x,y)-v(x,y)|\le C\sigma+o(1)y\quad(0\le y\le y_0),
      \qquad v_n(x,y)>0\quad(D\sigma\le y\le y_0) .                \tag{8}
$$
For the first estimate apply [Section 2 of the variable scale proof](shrinking-layers-with-unequal-disks.md) with constant scale $\rho=\sigma$. Its hypotheses are (4), the uniform bound, $h_n\le\sigma^M$ and containment in $|y|\le3\sigma$. In particular its weighted maximum at the line and Poisson comparison use no tip estimate. Alternatively, starting at $y=-6\sigma$ with bound $O(h_n\sigma^{-P})$, compare the modulus in a fixed small half-disk above this line with this constant plus the harmonic measure of the semicircle times a constant and a quadratic barrier for the bounded right hand side. This gives $|v_n|\le C(y+6\sigma)+O(\sigma^2)$ at the middle vertical line, hence uniformly by varying the center. Now $v_n-v$ tends uniformly to zero for $y\ge0$ locally, its modulus on the line and material there is $O(\sigma)$, and the same comparison above zero gives the first estimate. The second follows for sufficiently large fixed $D\ge8$ from the positive lower bound on $d$, giving also $v_n(x,D\sigma)\ge\gamma\sigma$ for some $\gamma>0$.

Suppose $h_n\le e^{-\kappa/s}$, so $\sigma=s$. On compact subintervals where $d>0$,
$$
                      (-v_n)_+\le C e^{-\kappa'/s}
                      \qquad (-16s\le y\le 2Ds) .                 \tag{9}
$$
Indeed the bottom data satisfy this by (4) with a smaller exponent, the top data are zero by (8), and on two lateral sides a fixed distance away the negative part is bounded. In $|x-x_0|<L$ compare with a constant times
$$
 \cos(\lambda y/s)\left(e^{-\kappa/(2s)}
               +e^{-\lambda(L+x-x_0)/(2s)}
               +e^{-\lambda(L-x+x_0)/(2s)}\right)
$$
for sufficiently small fixed $\lambda>0$. The cosine is bounded below by a positive constant, and the negative second derivative in $y$ dominates the horizontal and potential terms. Comparison holds on the thin strip by the positive cosine supersolution or vertical Poincaré inequality. The zero trace on material permits the comparison with the same barrier. This proves (9) at the center with $\kappa'>0$ independent of the center on smaller intervals.

Use the rectangle with $Y=y$ and this $D$. Then $b_n(0)\ge\gamma s$, and the disk boundary data have negative part at most $C e^{-\kappa'/s}$. Let $H,T$ be the harmonic extensions of the data and their modulus. From $b_n=H+\mathcal G b_n$ and (6) we have
$$
                      |b_n-H|\le o(1)T .
$$
Indeed $|H|\le T$ and the Neumann series is dominated by a geometric series times $T$. Thus $T(0)\ge\gamma s/2$. On the radius to the midpoint of the material arc, with parameter modulus $r$, the Poisson kernel gives
$$
 T\ge(1-r)T(0)/2,\qquad
        0\le T-H\le C(1-r)\max(1,l^{-2})e^{-\kappa'/s}.
$$
For the second estimate the negative data are outside the material arc and the squared distance to their support is bounded below by a constant times $\min(1,l^2)$. By (5) and (2) this error is $o(T)$. Hence $b_n$ is positive along the whole open radius. Extend its image from the center to $y=2Ds$ along the vertical by (8).

Join the ends of the two paths in the specified component, where the field is zero. This gives a curve from the bottom to the top of the strip $-16s\le y\le 2Ds$ lying over the projection interval and satisfying
$$
                          (-v_n/h_n)_+\le\exp(o(1/s)).             \tag{10}
$$
The only input from doubling beyond (4) was the estimate on the lower path. Consequently (10) also holds for any auxiliary solution satisfying the other assumptions with **the same lower path bound** (7) in the form $\exp(o(1/s))$. The upper path argument uses only (4), the uniform bound and the positive limiting derivative. The two path endpoints on the material need not coincide.

## 2. The sign between two components

Let two limiting points $x_1,x_2$ bound an interval on which $d>0$, including its endpoints. Work on a slightly larger interval of positivity. We claim that on compact subintervals of $(x_1,x_2)$
$$
 \begin{split}
  (-v_n/h_n)_+ &\ \text{is uniformly bounded near the line},\\
  (-v_n/h_n)_+ &\longrightarrow0\quad\text{along points tending to the line}.
 \end{split}                                                       \tag{11}
$$
The proof also applies between two moving cuts staying within fixed small neighborhoods of the endpoints and bracketing the subinterval.

In the exponentially small case apply (10) on both sides. Each curve separates left from right in the strip. For instance the paths in each rectangle are simple up to their endpoint, and their vertical extensions can be trimmed at a last intersection to avoid loops. Join by a simple arc with interior in the solid. Alternatively any continuous crossing from bottom to top blocks a crossing from left to right by planar separation. Comparison with a positive multiple of $\cos(\lambda y/s)$ between the curves, using (4) below and (8) above, gives (10) throughout the intervening strip. In the other case, (10) holds directly with $s$ replaced by $\sigma$ since $\sigma\log(1/h_n)\to0$. Thus in either case, with $u_n=(-v_n/h_n)_+$,
$$
 u_n\le C |y|^{-P}\ (y<-16\sigma),\qquad
 u_n\le B_n\ (|y|\le 2D\sigma),\qquad
 u_n=0\ (y>2D\sigma),\qquad \sigma\log^+ B_n\to0                 \tag{12}
$$
locally near the line. The bound in the middle uses $2D\ge16$ and (4) if necessary.

For completeness, at a large value $m$ of $u_n$ average on a disk of radius $C_1(\sigma+m^{-1/P})$. For large fixed $C_1$ the strip where (12) allows values above $m/4$ occupies less than one eighth of the disk. As $\Delta u_n\ge -V u_n$ also across the material by convex truncation, the supremum on the disk must exceed $2m$ once its radius is small. Otherwise the upper bound on the mean is at most $m/4+2m/8$ and the correction from $V$ is $O(m)$ times the squared radius. The global local bound from (12) is at most $B_n+C(16\sigma)^{-P}$. Iteration starting at values tending to infinity therefore costs total distance bounded by
$$
              C_2\big(\sigma(1+\log^+ B_n+|\log\sigma|)
                                                   +m^{-1/P}\big)=o(1),
$$
an impossibility inside a slightly larger interval. This gives the first bound in (11). At a fixed point on the line take the upper limit along approaching sequences. On averaging over a small fixed disk as above, the upper half contributes zero in the limit by (8). The lower half contributes at most half the local limiting supremum. Let the radius decrease to zero, so the error also vanishes. The resulting upper limit is at most half itself. This proves (11).

In particular the trace $p$ of the limit on the lower side is nonnegative between the two points if it is continuous up to the line. Reverse signs when $d<0$. When the components can be chosen in every interval this comparison is local everywhere on $\{d\ne0\}$, with (11) on compact subsets.

## 3. A finite number of limiting points

We justify the analytic data used here to specify $J$. Assume matching for an infinite subsequence in Theorem 1. By [Sections 1 and 2 of the nonopposite proof](all-radii-for-two-waves.md) there are two real combinations of the measured fields, with orthonormal coefficient vectors converging along a subsequence, with the following properties.

* The exterior limits have trace zero on $|X|=c$. Their derivatives $G_1,G_2$ into the exterior there are real analytic. Their angular coefficients satisfy the uniform bounds described below.
* For a common normalization $h_n\to0$ the two fields divided by $h_n$ have limits inside the layer with traces $p_1,p_2$ in the fixed finite-dimensional space $\mathcal P$ of traces of $E$ on $|X|=c$. These are trigonometric polynomials and at least one is nonzero.
* The functions $G_1,G_2$ are independent and
$$
                           p_1G_2-p_2G_1\not\equiv0.              \tag{13}
$$
This last fact is the absence of trigonometric polynomial relations in equation (3) of that proof, using distinct frequencies up to sign.

To recall the selection, impose orthogonality on the gap to the $t$ modes with zero trace at $c$, extended by zero outside the limiting gap. This leaves at least two real coefficient vectors. Compactness of unit gap fields and continuation to $r<c$ by doubling give bounded gap norms for the selected fields. The current comparison in the cited proof forces the limiting trace of every bounded combination to vanish. The selected gap norms therefore tend to zero by the imposed orthogonality. Their maximum gives $h_n$, so some divided limit has unit gap norm and nonzero trace. Every fixed nonzero linear combination of the selected rows has a nonzero unscaled limit in the far exterior, by the standing incident part and the orthonormal coefficients. Hence [sequential doubling](planar-doubling-along-fluid-paths.md) applies, unchanged by rescaling. This proves (4) using boundedness at fixed depth of the divided fields. The uniform undivided bound in the strip follows by comparison with a positive cosine between two fixed close circles where the undivided fields are bounded. The only geometric inputs to these facts are (1) and admissibility.

A point requiring care is the **uniformity** of the zero counts. A real part of a complex outgoing solution need not be outgoing. The $G_i$ need not be derivatives of ordinary disk total fields. We show there are finite uniform bounds $Z_1,Z_2,Z_3$ for the respective zero counts in one period of
$$
                 G_1,\qquad G_1G_2'-G_1'G_2,\qquad
                            p_1G_2-p_2G_1
$$
with primes denoting $x$ derivatives.

Indeed consider any sequence of such limiting data, even from different matching sequences with the same $a,b,c$ and prescribed directions. The orthonormal coefficient vectors lie in a compact set, and the pairs of inner limits belong to the unit ball of $E$ with the larger gap norm one and both orthogonal to the kernel of the trace. Extract limits preserving these conditions. In the exterior derivative formula [(4) of the nonopposite proof](all-radii-for-two-waves.md) the positive angular coefficient of $G_i$ of order $m$ is
$$
       \frac{-2i}{\pi c H_m^{(1)}(c)}(B_m+2C_m)
$$
where $B_m$ is a bounded sum of the incident phases depending continuously on the row coefficients. The incoming correction coefficients $C_m$ are bounded uniformly by $C/|H_m^{(1)}(R_0)|$ for some fixed large $R_0>c$. In fact they come from conjugates of the complex outgoing corrections, with the [uniform bound on a fixed far circle](unrestricted-planar-enclosure.md) since all obstacles eventually lie in $B_{c+1}$. Extract coefficient limits. The [large order Hankel estimate](https://dlmf.nist.gov/10.19) gives uniform convergence of the Fourier series with every derivative, even on each fixed complex strip. The extracted corrections still have $C_m\to0$ as $m\to\infty$. Thus the same highest-frequency argument proving (13) applies at the limit, since it uses only this decay, the displayed formula and orthonormality. All three limiting analytic functions are nonzero as functions, the second by independence. On closed sets away from their zeros the approximants eventually have no zeros. Near a zero of order $m$ the $m$-th derivative is eventually nonzero, giving at most $m$ distinct zeros there by Rolle's theorem. This proves the three uniform bounds by contradiction.

Set
$$
             B=Z_1+Z_2,\qquad J=1+3B+Z_3 .                       \tag{14}
$$
Remove the zeros of $G_1$ and $G_1G_2'-G_1'G_2$. There are at most $B$ removed points since neither function vanishes identically. There is at least one, since otherwise $G_2/G_1$ would be strictly monotone on a full period. On each remaining interval $G_1$ has fixed sign and $G_2/G_1$ is strictly monotone.

Take **three** of the specified limiting points $x_-<x_0<x_+$ in such an interval. Change the sign of the first row so $G_1>0$ there. Suppose for instance $G_2/G_1$ is increasing. For any $q<G_2(x_0)/G_1(x_0)$ the projection with derivative $G_2-qG_1$ is positive throughout $[x_0,x_+]$. Thus $p_2(x_0)-qp_1(x_0)\ge0$ by (11) and continuity from the right. For $q>G_2(x_0)/G_1(x_0)$ the derivative is negative on $[x_-,x_0]$, giving the reverse inequality by continuity from the left. Taking both limits forces
$$
                      (p_1G_2-p_2G_1)(x_0)=0 .
$$
When the ratio decreases, interchange the left and right intervals. Among $J$ points at most $B$ were removed and at most two per remaining interval fail to be middle points. Hence the function in (13) has more than $Z_3$ zeros, a contradiction proving Theorem 1.

## 4. Opposite directions

We first prove Theorem 2 under the following sequential hypothesis. In every fixed nonempty open angular interval one can select components as in (2) whose projections stay in that interval for all large $n$. In particular (11) holds locally wherever the limiting derivative is nonzero, by choosing two smaller intervals in the positivity or negativity set, one on each side of the point of interest.

We explain the use of the sign and reciprocity results so that the hypotheses on the material are explicit. If neither radial factor vanishes at $c$, choose arbitrarily many disjoint intervals and extract distinct limiting points by using smaller closed subintervals. Theorem 1 with a single direction applies. Otherwise exactly one factor vanishes, by the no-third-zero result. The proof of [the opposite-incidence theorem](opposite-incidences-at-all-layer-radii.md) reduces this case to the local comparisons in both directions. We verify each use.

1. Write $X_i,Y_i$ for the real and imaginary parts of the total fields of the smaller obstacle for the two standing inputs $\cos(d\cdot X),\sin(d\cdot X)$ obtained from the prescribed waves. If the four exterior real limits are dependent, a nonzero real combination of the $X_i$ has a standing wave $P$ as its exterior limit, by the real outgoing argument there. Its gap norm $M_n$ diverges. Dividing by $M_n$ gives a unit inner mode with zero trace at $c$, whose derivative into the inner side is a nonzero sinusoid $z$ of the vanishing order. Use (11) with that inner side as source and $h_n=1/M_n$. Doubling holds before rescaling since the far exterior limit is nonzero. Thus $zP\ge0$ on the circle. This contradicts the equal angular spacing of the zeros of $z$ and the equal cosine spacing of those of $P$, as in Section 1 of that proof. This establishes independence.
2. Consequently every real sequence of unit coefficients has a nonzero far exterior limit after extraction, so doubling applies to every such row, even after rescaling. Select two small rows as in Section 2 of that proof. The comparison (11) for all their real projections forces $p_1G_2-p_2G_1=0$ identically, since it holds locally wherever the derivative of each given projection is nonzero. For opposite incidence the parity calculation there shows that the two limiting coefficient vectors then span precisely the two imaginary standing parts. After a real basis change $p_1,p_2$ are the cosine and sine of the other order and $G_i=\tau p_i$ with analytic $\tau\not\equiv0$.
3. For a complementary real standing part $X_i$ with diverging gap norm $M_n$ use $X_i/M_n$ with the inner side as source, derivative $z_i$, receiving scale $1/M_n$ and exterior distributional trace $f_i$ after division by this scale. Pair it with the first small row going the other way, with derivative $G_1$, scale $h_n$ and trace $p_1$. We need the local identity
$$
                  A G_1 f_i=B z_i p_1,\quad
                  A=\lim\frac{1/M_n}{1/M_n+h_n},\quad B=1-A       \tag{15}
$$
off the zeros of the two derivatives. For bounded gap norm the trace is already zero by the cited current argument.

To see (15), use [the local reciprocity proof, Section 4](shrinking-layers-with-unequal-disks.md). The distributional convergence on the moving receiving circles there follows by the clear-side power bound from doubling. On intervals of strict derivative sign (11) supplies the uniform bound on scaled negative parts and hence local bounds on the absolute integrals of the scaled traces. On a slightly smaller sector where both derivatives are positive after changes of sign, the auxiliary test with finite sine data $\phi$ at one end and zero otherwise satisfies
$$
               |T_n[\phi]|\le C_\phi\big(v_n+C h_n\cos(C_2y)\big)
$$
using (11) for the corresponding measured field $v_n$ and its scale, by the same supersolution comparison. Thus $T_n[\phi]-qv_n$ for any fixed real $q$ inherits the undivided strip bound, (4) and the bound $\exp(o(1/s))$ on the very same lower path by (7). The test converges on the source side to the half-sector solution with zero trace at the layer and to zero on the receiving side by the bounded energy of the Dirichlet test and the comparison. Interior compact convergence of its divided receiving fields follows after extraction by the comparison and interior estimates. These are exactly the hypotheses used in (8)–(11). In particular no disk doubling assumption for the new test is required.

Applying (11) for rational $q$ as in that proof identifies the scaled receiving measure of each test with the measured trace times the ratio of source derivatives. The test measures exist after extraction by the absolute integral bound from the comparison. Green's identity between the tests in the two directions then gives (15), by the sine basis calculation in [Section 3 of the sector comparison](reciprocal-transfer-on-a-sector.md). That calculation uses only the two clear strips, symmetry of the energy pairing and the measure identities on the open interval. One may take the angular sides strictly inside a region with the stated bounds for the measured fields.

As $z_i p_1$ is nontrivial, $A>0$. Thus $\tau f_i$ is a trigonometric polynomial off finitely many points for each $i$. This and $G_i=\tau p_i$ contradict the [opposite-wave Fourier obstruction](opposite-wave-fourier-obstruction.md) exactly as in the last step of the opposite-incidence proof.

Finally, if no uniform $\delta$ in (2a) worked, take matching examples for $\delta\downarrow0$. Each fixed open interval would eventually contain the projection of a component with $w<\delta$ and $\epsilon^2/w<\delta$, by choosing a midpoint near the middle of the interval. This gives the sequential hypothesis just excluded. Conversely, the sequential hypothesis follows from dense limiting points. This proves Theorem 2.

**What worked.** The two paths can end on very different parts of the same solid. The harmonic measure cost in (5) is controlled by $s/w$ in the exponent. Condition (2) keeps that cost below the exponential decay in (9). In Theorem 1, two neighboring intervals give the two inequalities needed at their shared endpoint. This replaces a density requirement by a finite count, with no lower bound specified on the distances between the distinct limiting points.

**Experiment.** For $D=8$ and $w=s^\alpha$, the script computes $-s$ times the logarithm of the lower bound in (5). As $s$ went from $10^{-2}$ to $10^{-8}$ this changed from $9.943$ to $0.314$ at $\alpha=1.75$, stayed near $10\pi$ at $\alpha=2$, and increased from $99.35$ to $3142$ at $\alpha=2.25$. Thus this estimate alone loses the comparison with arbitrarily small fixed exponents in (9) at the quadratic scale. A first numerical check against the rectangle with constant bottom data used only 80 terms of an alternating series. Its lower sum was about $0.99602$ times the cosine bound for very wide rectangles. Increasing to 4096 terms brought that lower sum within the chosen $0.0002$ tolerance from below on the grid. The proof of (5) uses the maximum principle directly.

**What failed and what remains.** Treating a real outgoing part as itself outgoing would have removed the $C_m$ term without justification. Uniform control of that term suffices. The argument does not compute $J$ or $\delta$. It still assumes (1). It gives no path estimate of the form (7) at arbitrarily small widths relative to $\epsilon_n^2$ or when other components block the two approaches. The [checks](check_thin_layer_sectors.py) concern the harmonic and counting estimates, not the existence of matching obstacles.

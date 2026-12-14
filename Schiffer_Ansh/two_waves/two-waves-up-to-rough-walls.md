# Two nonparallel waves bound the continued zero curves up to arbitrary smooth walls

Let $D$ be a nonempty bounded planar sound-soft obstacle with $C^2$ boundary and connected exterior $E$. It can have any finite number of components. Take two prescribed plane waves at the same $k>0$, in directions $d_1,d_2$ that are **not parallel**. Identify the plane with $\mathbb C$ and write $E^*=\{\bar z:z\in E\}$. Take the two total fields and their physical complex conjugates and continue them together in
$$
      (z,w)=(X_1+iX_2,X_1-iX_2)\in E\times E^* .
$$
At a real physical point $w=\bar z$. Write $Z$ for the union of the complex curve germs on which all four continued functions vanish, over all determinations from the physical exterior. We consider the projected points, forgetting the determination. Isolated common zeros are excluded.

**Theorem.** There is a finite $B=B(D,k,d_1,d_2)$ such that
$$
                   |z|+|w|\le B\qquad ((z,w)\in Z).                \tag{1}
$$
No positive distance from the walls is imposed in (1). For every $\delta>0$ there is also a finite $N_\delta$ such that for each fixed $w\in E^*$ there are at most $N_\delta$ values of $z$ with
$$
           (z,w)\in Z,\qquad \operatorname{dist}(z,\partial E)
                              \ge\delta .                         \tag{2}
$$
The count is uniform even as $w$ tends to its wall. The analogous assertion holds interchanging the coordinates. Neither bound assumes that the points under consideration can all be reached along one common curve.

**Obstacle comparison.** If the two full complex far fields agree, any real analytic patch of a rival boundary in $E$ exposed to the unbounded common exterior has both zero identities by Rellich uniqueness and the boundary condition. Its complexification has the four identities, since the physical conjugates vanish as well. Every continuation of this wall germ staying in $E\times E^*$ obeys (1)–(2). For instance, for $D=A\cup K$, $D'=A\cup W$ with $\overline K\subset W$ and $\overline A$ outside $\overline W$, any analytic arc of the outer wall can be used. An unbounded sequence on these continuations, even if the other coordinate tends to a nonanalytic wall point, distinguishes the obstacles.

The [previous elimination theorem](eliminating-all-component-windings.md) gives (1) for one wave when all walls are analytic. With just $C^2$ regularity it bounds one coordinate when the other stays in a compact subset of its open exterior. Here we treat the missing approach to the material itself. The second direction is used to control a large coordinate irrespective of its argument.

## 1. The change of determination that matters on a curve

We use two existing results.

* By [Theorem 1 and Section 2 of the elimination proof](eliminating-all-component-windings.md), $Z$ is closed analytic locally, consisting of some of the local factors of a fixed nonzero holomorphic function $H$ on $E\times E^*$. We can use $H$ for the first wave alone. That construction makes $H$ a polynomial in finitely many derivatives of the fields and jump functions with the logarithms at one reference point per component subtracted as in (5) there.
* By [the quadratic confinement estimate](../scratchpad2/all-dimensional-complex-confinement.md), $|zw|\le C(1+|z|+|w|)$ on $Z$. In particular for some fixed large $L$ and $b$,
$$
                       |z|\ge L\quad\Longrightarrow\quad |w|\le b.
                                                                    \tag{3}
$$
Take $L$ sufficiently large that the whole region $|z|\ge L-20$ is exterior, with $L$ more than twice the source radius plus 40.

Use the four rows in the order of the two fields and their conjugates. On a chart choose a reference determination. Write any other determination there as
$$
   U^0+ \sum_{j=1}^m m_j P_j,\qquad m_j\in\mathbb Z,\qquad
   U^0=I+W^0 .                                                    \tag{4}
$$
Here $I$ contains the incident exponentials, $W^0$ contains the scattered parts on reference determinations, and $P_j$ is the entire vector added by one positive turn of the logarithm of $(z-y)(w-\bar y)$ for source points $y$ on component $j$. Discard components contributing zero layers for both waves. All rows use the same turns. Formula (4) is the integer-order Hankel continuation in [Section 3 of the elimination proof](eliminating-all-component-windings.md). In particular, each jump is a fixed nonzero imaginary constant times the regular $J_0$ layer with the physical density. For a conjugate row the density is conjugated and the jump has the same imaginary factor. This last sign follows from the identical real coefficient of the logarithm in the outgoing and incoming fundamental solutions.

Work on the normalization of the reduced curve $Z$, separating its local branches. We use only its local description by parametrized branches and the fact that the normalization is finite and proper over compact subsets of the base curve. On a connected component of the normalization set
$$
         K_0=\{v\in\mathbb R^m : P_v:=\textstyle\sum_j v_jP_j
                         \text{ vanishes identically on the component}\}
$$
and let $\Pi$ denote orthogonal projection onto $K_0^\perp$. An identity on any open part of the branch gives the same $K_0$ by continuation. Along every path on this surface the simultaneous zero identities continue from any determination carrying the starting germ, by the identity theorem. If two determinations carry the same germ, subtraction shows that their integer vectors differ by a vector in $K_0$. Therefore, in a fixed reference chart, the projected vector $a=\Pi(m_1,\ldots,m_m)$ is intrinsic to that branch. It is locally constant in that chart and
$$
                             U^0+P_a=0                            \tag{5}
$$
on that branch, although $a$ need not be integral.

For a continuous global measure of the shift take points $y_j$ on the source walls and use the lifted logarithms from the determination carrying the germ. Put
$$
       M=\left\|\Pi\left(\frac{\Im\log((z-y_j)(w-\bar y_j))}
                                     {2\pi}\right)_{j=1}^m\right\|.
                                                                    \tag{6}
$$
This is well defined and continuous on the normalization by the same subtraction. In (3) use reference charts with bounded arguments, so $|M-|a||\le C$ uniformly. In particular we count no change of determination which is invisible on the chosen curve.

Here and below $C,c$ may change and depend on the fixed data. We record the estimates in these charts for later use. For $|z|\ge L$ take a disk of radius 10 in the first coordinate and a small patch in the bounded second coordinate up to its wall. Take the reference paths from a physical base with a bounded range of arguments in $z$ and a finite cover in $w$. The latter uses interior disks or small boundary charts, always from the fluid side. On these products, with $r=1+|z|$ at the center,
$$
 \begin{aligned}
      |W^0|+|\partial_z W^0| &\le C e^{C\sqrt r},\\
      |W^0(z',w')-W^0(z',w'')|
                    &\le C e^{C\sqrt r}|w'-w''|^{1/2}.            \tag{7}
 \end{aligned}
$$
The estimates also hold for $P_v$ with $|v|\le1$, even in the whole bounded $w$-disk. For these entire functions the growth estimate holds on $|z'|\le r+10$.

Indeed use the series for the regular kernel and the series plus logarithm for the other kernel. The argument squared has modulus $O(r)$ and the regular coefficients and their first derivatives cost a polynomial times $e^{C\sqrt r}$. Powers of $r$ and $\log r$ are absorbed by increasing $C$. Wall conormal densities are bounded. The source integral of $|\log |w-\bar y||$ is uniformly bounded on bounded patches. For the difference at separation $\rho$, two nearby fluid points can be joined in the chart by a path of length $C\rho$, by the local graph property. On the portion of source within $2C\rho$ of the first point the log integrals cost $O(\rho(1+|\log\rho|))$. Farther away integrate the derivative along the path to get the same bound by summing annuli. Arguments stay bounded on these charts. For example an exterior-side patch at a boundary point has a fixed cone of inward directions at every nearby source point that cannot meet the patch, giving a local argument cut. Away from that patch one uses the fixed compact approaches, with bounded accumulated arguments. This proves (7), with smaller patches if needed. The same estimates apply over a fixed compact set of $z$ values in $E$ with constants depending on that set.

Since the four rows include both signs of each incident exponent, (3) gives
$$
        \max_\alpha |I_\alpha(z,w)|\ge c e^{c |z|}.
$$
In fact $\max_j|\Im(\bar d_j z)|\ge c_d |z|$ with $c_d=\sqrt{(1-|\Re(\bar d_1 d_2)|)/2}>0$, by bounding twice the squared maximum below by the sum and using the smaller eigenvalue of the real quadratic form, and $w$ is bounded. Thus (5)–(7) give the key estimate
$$
                   |z|\le C(1+\log(2+M))\qquad (|z|\ge L).
                                                                    \tag{8}
$$
There is no uniformity as the two directions approach a parallel pair.

## 2. Compact regions with one coordinate free

A fact about entire jumps is essential:
$$
 \text{For every real unit }v\text{ and every finite }w_0,\quad
                   P_v(\,\cdot\,,w_0)\not\equiv0
                       \text{ as a vector}.                      \tag{9}
$$
Otherwise conjugation and interchange of the coordinates, using the conjugate rows and the reality of $v$, would give $P_v(\bar w_0,\,\cdot\,)=0$ as well. The equation $4\partial_z\partial_w P_v=-k^2 P_v$ then gives zero everywhere, by the Taylor recursion from the two lines. For each wave the angular density of its regular Bessel layer is proportional to the corresponding sum of the individual far amplitudes. Injectivity of the Fourier transform on finite measures and independence of the nonzero individual outgoing far amplitudes force all its active coefficients to vanish. For independence, a vanishing sum would extend each participating layer through its own solid by the negative of the others, giving an entire outgoing solution. Taking both waves accounts for every retained component. This proves (9).

We first show that for $z$ in any fixed compact $Q\subset E$ and $w$ bounded in $E^*$, $M$ is bounded and the number of distinct partners $z\in Q$ of a fixed $w$ is bounded uniformly. In particular $M$ is bounded over the circle $|z|=L$ by (3).

Suppose first that $M$ is unbounded along a sequence. Pass to limits of $z,w$ and of $a/|a|$ in a common reference chart, writing the limits $z_*,w_*,v$. The second limit can be on the wall. On compact first-coordinate disks about $z_*$, (5) divided by $|a|$ tends at the sequence of second coordinates to $P_v(\,\cdot\,,w_*)$. By (9) choose a scalar entry nonvanishing on a small circle about $z_*$. By (7) the scaled expressions stay nonzero on this circle for all large indices and all $w$ in one fixed small connected fluid neighborhood of $w_*$. They vanish on the respective curve branches inside.

We detail the elementary projection used here and again below. If the chosen entry of (5) is nonzero on the rim of a $z$ disk throughout a connected patch of second coordinates, the branch inside can be followed to every second coordinate in that patch. Indeed take the connected component of the normalization over that disk times the patch containing the starting point. On it the reference choices and (5) persist with the same $a$. The projection of this component to the patch is proper by compactness of the closed disk, local properness of normalization and the missing rim. It is open since no piece of $Z$ is a line $w=\mathrm{constant}$. Such a piece would continue in $z$ to a growing ray with $w$ fixed, impossible by (7) on fixed turns and the incident exponential. The image is thus the whole patch.

Take a single interior $w'$ in the patch. Above $w'$ and within the closed disk there are only finitely many points in the normalization by local analytic finiteness and the absence of a line piece. They carry only finitely many projected vectors in this chart. This contradicts $|a|\to\infty$.

With $M$ bounded, the original integer vectors in (4) might still be unbounded, but only the bounded $a$ matters. For a uniform count in $Q$ consider triples $(z,w,a)$ with (5) on these branches, taking their compact closure locally in the reference charts. For each limit triple the vector $U^0(\,\cdot\,,w)+P_a(\,\cdot\,,w)$ is nontrivial, even for $w$ on the wall. Indeed with this fixed $w$ the first coordinate can be continued along a fixed path to an incident growth ray. The bounds in (7) still hold at the edge by continuity of the layer formula. Choose a small first-coordinate circle around each limit point on which one entry stays nonzero throughout a neighborhood of the parameters $w,a$. For the triples in that neighborhood the projection argument to a common interior $w'$ gives finitely many possible $a$ in that chart. Also for each such vector the number of zeros of the chosen entry inside the circle is bounded uniformly by the argument principle, shrinking the neighborhood to keep a fixed rim bound. A finite cover of the compact closures proves the asserted count.

## 3. Moving a zero a short distance into the fluid

Write $R=\log T$ for $T$ large. Consider points of the normalization with
$$
            |z_0|\ge L,\qquad T/2\le M\le 2T,\qquad w=w_0 .
                                                                    \tag{10}
$$
By (3) and (8), $|w_0|\le b$ and $|z_0|\le C R$. We will prove that such points can be followed to a small grid of interior second coordinates without appreciably changing $M$. The scale we need is
$$
                               h=\exp(-R^{3/4}).
$$
At each such point there is a radius $2<s<3$ and one scalar row of $U^0+P_a$ which is nonzero on
$$
             |z-z_0|=s,\qquad w\in E^*,\quad |w-w_0|\le C_0 h      \tag{11}
$$
in the local chart. Here $C_0$ can be any fixed sufficiently large constant. The choice of the row and radius can depend on the germ.

For the proof put $v=a/|a|$ and $F=(U^0+P_a)/|a|$. In each row $\alpha$ let $D_\alpha=\partial_z-\gamma_\alpha$ where $\gamma_\alpha$ is the coefficient of $z$ in the incident exponent. It has modulus $k/2$. By (9) and compactness,
$$
      \max_{\alpha,\, |z|\le1}|D_\alpha P_{v,\alpha}(z,w_0)|\ge c>0
                        \quad (|v|=1,\ |w_0|\le b).
$$
Indeed a nonzero function killed by $D_\alpha$ would be a nonzero multiple of $e^{\gamma_\alpha z}$, impossible by the entire growth bound (7). Fix a row attaining this lower bound. For $D_\alpha P_{v,\alpha}(\,\cdot\,,w_0)$ apply the three-circle theorem about $z_0$ at radii $1/2$, $|z_0|+1$, $2(|z_0|+1)$. The middle maximum is at least $c$ and the outer one is at most $e^{C\sqrt R}$ by (7). Thus the inner maximum is at least
$$
                          \exp(-C\sqrt R\log R).
$$
The operator $D_\alpha$ kills the incident term exactly. Its application to $W^0_\alpha/|a|$ is bounded by $C e^{C\sqrt R}/T$, so the lower bound holds for $D_\alpha F_\alpha$ after adjusting $C$. By Cauchy's estimate,
$$
   \sup_{|z-z_0|\le1}|F_\alpha(z,w_0)|\ge e^{-C\sqrt R\log R},
   \qquad
   \sup_{|z-z_0|\le9}|F_\alpha(z,w_0)|\le e^{C\sqrt R}.           \tag{12}
$$
For the second bound, at $z_0$ the scaled incident term itself is at most $C e^{C\sqrt R}$ by (5) and (7). Its variation over fixed disks costs a bounded factor.

We include the minimum estimate on a circle since the estimates needed here are for all arguments. Center at a point within 1 of $z_0$ realizing the first bound in (12). Jensen's formula with outer radius 7 bounds the number $q$ of zeros through radius 6, with multiplicities, by $C\sqrt R\log R$. On a circle of radius between 5 and 6 without zeros, divide out the disk Blaschke factors of its interior zeros. The quotient has upper log bound $C\sqrt R$ and its center log is at least $-C\sqrt R\log R$. Harnack's inequality for the difference from the upper bound gives a lower log bound $-C'\sqrt R\log R$ through radius 4. Choose $s\in(2,3)$ at distance at least $1/(4(q+1))$ from the distances of all $q$ zeros to $z_0$. The removed intervals have total length less than 1. On this circle each removed Blaschke factor has modulus at least $c/(q+1)$ by the disk automorphism formula. Therefore
$$
        \min_{|z-z_0|=s}|F_\alpha(z,w_0)|
                      \ge \exp(-C\sqrt R(\log R)^2).              \tag{13}
$$
Changing $w$ by $C_0 h$ costs at most $C e^{C\sqrt R}h^{1/2}$ by (7) and the fixed-disk incident estimate. This is smaller than (13) for all sufficiently large $R$, proving (11).

In particular we can move the germ to a point in any sufficiently close interior grid disk by the projection argument of Section 2, staying within distance 3 of $z_0$. Along this move $M$ changes by at most a fixed constant by (6), since $a$ is fixed and the reference arguments are bounded. No bound on the length of a lifted path is needed.

## 4. Counting shifts on the grid

Cover the bounded $w$ region in (10) by $O(h^{-2})$ patches of diameter $O(h)$, each with a disk of radius $c h$ in the fluid at distance at least $c h$ from the wall. More precisely every point assigned to the disk can be joined to the whole disk in a connected open patch within distance $C_0h$ of the point, with $C_0$ fixed. This follows by squares of side $h$ in the interior and by flattening the $C^2$ boundary in a finite family of charts near the wall, moving a fixed multiple of $h$ inwards into the fluid there. One may use a smaller disk within each indicated disk.

For each patch choose a sample $w'$ in its disk so that the number of zeros, with multiplicity, of
$$
                 H(\,\cdot\,,w') \quad\text{in}\quad
                    L-3\le |z|\le C R+3                          \tag{14}
$$
is bounded by $(R/h)^A$ for a fixed finite exponent $A$. Here $C$ includes the constant in (8) with (10). We prove this estimate explicitly to allow samples close to the wall.

Choose a fixed $z_*$ with $|z_*|>L$ and $H(z_*,\cdot)$ nontrivial, and fix $w_*$ in the open second exterior with $H(z_*,w_*)\ne0$. For $|z|$ between $L/2$ and $C_1 R$, $|w|\le b_1$ and $\operatorname{dist}(w,\partial E^*)\ge c_1 h$,
$$
                          \log^+ |H(z,w)|\le C_2(R+\log(1/h)).
                                                                    \tag{15}
$$
The constants $C_1,b_1$ can be any sufficiently large fixed constants and $c_1$ sufficiently small. Indeed, (7) and the incident exponentials give the corresponding upper bound for local determinations. Compute the fixed finite derivatives in (5) of the [elimination proof](eliminating-all-component-windings.md) on disks of radius a small multiple of $h$ by Cauchy's estimate. This costs only fixed powers of $1/h$. Reference logarithms at the walls cost $O(1+\log R+\log(1/h))$ before taking the outer logarithm. The finite determinant and polynomial operations preserve (15).

Here is the elementary propagation estimate used twice below. For a holomorphic scalar function $f$ with $\log|f|\le B$ on a disk, $B-\log|f|$ is nonnegative superharmonic. If it is bounded by $D_0$ at one point in the central eighth of a disk of radius $r$, its integral over the central half-disk is at most $C r^2 D_0$. This follows by the supermean inequality on a disk of radius $3r/4$ about the chosen point. In any subdisk of radius at least $c r$ there one can therefore choose a point with bound $C_c D_0$. Along a chain of $s$ disks of comparable consecutive radii, each next central eighth contained in the preceding central half, this gives a loss at most $C^s$.

Apply it first to $f(w)=H(z_*,w)$ starting at $w_*$. Every grid disk can be reached by such a chain of length $O(1+\log(1/h))$ in the bounded second exterior with clearance $c_1 h$. To see this, use the fixed tubular neighborhood of the wall. The part a fixed distance from the wall needs only finitely many fixed chains by connectedness and compactness. Descend a normal towards the chosen disk, taking a fixed number of steps per halving of clearance, with radii a small fixed fraction of that clearance. End with a smaller disk inside the grid disk. The bounded region for (15) is chosen to include the fixed connecting paths. With $B$ larger than the right side of (15) by one, this supplies a sample $w'$ satisfying
$$
                         B-\log|H(z_*,w')|\le (R/h)^{A_1}.
$$

Next use the same argument for $f(z)=H(z,w')$. On the annulus (14) use a bounded number of disks per dyadic radial scale with radii a small fixed multiple of the distance to zero. Their central eighths cover the annulus. They can be joined from $z_*$ by chains of length $O(1+\log R)$ staying in the enlarged annulus of (15), by radial steps and bounded angular steps. Thus on each disk a point in its central eighth has $B-\log|f|$ at most $(R/h)^{A_2}$. Jensen's formula there with outer radius half the disk radius bounds the number of zeros in the central eighth by $C(R/h)^{A_2}$. Summing proves (14) with a larger exponent.

For each point in (10), Section 3 moves its branch to the corresponding sample. At each sample, the number of branches over the annulus (14) is bounded by its zero count. Indeed at a root every distinct local irreducible factor carrying a branch contributes at least one to the order of $H(\,\cdot\,,w')$, since the restriction is not identically zero. Each such branch has just one value of $M$ by (6). Consequently the set of all attainable values of $M$ in (10) lies in a union of intervals of bounded length whose total length is at most
$$
              C h^{-2}(R/h)^A
                    =\exp(O(R^{3/4}+\log R))=o(T).               \tag{16}
$$
This counts all continuations together, including at branch points. No lower bound on the separation of the projected integer vectors in $K_0^\perp$ is assumed.

## 5. Why a remote branch cannot stay confined

Suppose points with arbitrarily large $|z|$ exist. By (8) their values $T=M$ tend to infinity. Choose one sufficiently large and take its connected component in the normalization restricted to $|z|>L$. Throughout this component
$$
                               T/2<M<2T .
$$
Indeed a connected range containing $T$ and reaching either endpoint would cover an interval of length at least $T/2$ inside (10), contradicting (16).

For this **fixed** component $|z|$ is now bounded above by (8), and $|w|\le b$ by (3). Projection onto $w\in E^*$ is proper. Over a compact subset of $E^*$ take a convergent subsequence in the closed $z$ annulus using properness of normalization locally over the product. A limit at $|z|=L$ is impossible because $M$ is bounded on that circle by Section 2, whereas $T/2$ was chosen above that bound. An interior limit stays in the same component by closedness of connected components in the restricted surface. This proves properness. Projection is nonconstant by the line exclusion, so the image is both open and closed in $E^*$. It must be all of $E^*$, contradicting $|w|\le b$.

This bounds $z$ and interchanging the roles bounds $w$. Apply the compact count of Section 2 with $Q$ the closed bounded part of the first exterior at clearance $\delta$ furnished by (1). This proves (2).

**What worked.** A projected change of determination has an entire regular wave which cannot vanish on a whole coordinate line. A first derivative removes the incident exponential from the lower estimate on a small disk. This makes a grid of $\exp(o(\log T))$ samples sufficient to follow every curve carrying a shift of size $T$. The grid cannot account for a continuous change by a factor of two. Proper projection then rules out staying at that size.

**What remains.** The proof does not give a uniform count when both coordinates approach the walls simultaneously. More fundamentally, it does not exclude a bounded additional curve with finitely many partners. At antipodal incidence the lower bound used in (8) also fails. The [checks](check_rough_wall_bounds.py) cover the angle constant, the characteristic-line recursion, the shift projection and the relative scales in (13)–(16).

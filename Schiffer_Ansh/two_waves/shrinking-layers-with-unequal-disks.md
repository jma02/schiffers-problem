# A surrounding layer of unequal disks with no restriction on the gaps

In the plane scale to $k=1$. Use sound-soft obstacles
$$
                   K_n\cup A_n,\qquad W_n\cup A_n ,
$$
with $C^2$ boundaries and connected exteriors. The two central solids are squeezed between concentric closed disks of radii $a\pm\eta_n$ and $b\pm\eta_n$, respectively, where $0<a<b$ and $\eta_n\to0$. The common material satisfies
$$
                       A_n\subset\{c-\epsilon_n\le |x|\le c+\epsilon_n\},
             \qquad \epsilon_n\downarrow0 .                         \tag{1}
$$
For now the central disks have center zero and $c>b$. We regard the solids as closed.

**Theorem 1.** Take the [four-dimensional annulus of orders 1 and 20](two-prescribed-annulus.md) for $a,b$. Suppose $A_n$ is any finite union of pairwise disjoint closed disks. For each such disk with center $p$ and radius $s$ assume
$$
                            \big||p|-c\big|\le s/2 .                \tag{2}
$$
For every two fixed distinct incident directions, including opposites, and every fixed $c>b$, at least one full complex far-field pattern differs for all sufficiently large $n$.

There is **no** common lower bound on $s/\epsilon_n$, on the ratio of the smallest to the largest disk, or on the gaps relative to either disk in a neighboring pair. The number of disks can grow without bound. The assertion allows independent changes of the two central walls subject only to the disk inclusions and admissibility.

**Theorem 2.** In each of the following cases it suffices that on **one fixed nonempty open arc** the components of $A_n$ meeting its radial sector are disks satisfying (2). Other material in (1) is arbitrary.

* For any concentric $a,b,c$ let $E$ be the real eigenspace at eigenvalue one for the Dirichlet problem on $a<|x|<b$. Continue its elements radially by their finite angular expansions, and put $t=\dim\{v\in E:v(c,\cdot)=0\}$. Any $N$ fixed directions distinct up to sign suffice when $2N\ge t+2$. In particular at the orders 1 and 20, **two nonopposite directions suffice for every $c>b$**, and one suffices unless one radial factor vanishes at $c$.
* If the common center of the two central disks is instead $y_0\ne0$ with $|y_0|+b<c$, **one prescribed wave suffices** for all $a,b$.

The conclusions for general $k$ use the coordinates $kx$. These theorems extend the [equal disk argument](equal-disks-in-a-thin-layer.md). A disk of radius $s\ll\epsilon_n$ need not have any portion of its boundary near either edge of (1). Estimates at the scale $\epsilon_n$ need not give a useful bound at that disk.

## 1. A local scale and two sides of the layer

We prove the sign and reciprocity conclusions of [the sector comparison](reciprocal-transfer-on-a-sector.md) on any arc with the disk hypothesis in Theorem 2. Write $v_n$ for a real solution near the layer, zero on the material, extended by zero there. As in that comparison, suppose it converges on compact sets on one side to a smooth function $v$ up to the central circle, with zero trace there. Call this the source side and let $d$ be the derivative of $v$ pointing into this side. On the other, receiving side suppose $v_n/h_n$ converges on compact sets, where $h_n>0$, $h_n\to0$. Use convergence smooth on interior compact sets. Assume **uniform doubling in fluid disks**, in the form
$$
            \sup_{B(q,2u)}|v_n|\le C\sup_{B(q,u)}|v_n|              \tag{3}
$$
when the disk of four times the radius stays in the fluid in the fixed neighborhood. The fields used in the application have (3) by the [planar doubling proof](planar-doubling-along-fluid-paths.md). We will state precisely which consequences of (3) suffice for auxiliary tests where (3) is unavailable.

Use coordinates $x=c\theta$ and $y=\pm c\log(|X|/c)$, with $X$ a physical point, choosing the sign so $y>0$ on the source side. In these coordinates the equation is
$$
                  (\partial_{xx}+\partial_{yy}+V(y))v_n=0,
                  \qquad V(y)=\exp(\pm 2y/c).                     \tag{4}
$$
We work on compact subintervals of the specified arc, enlarging them a little at intermediate steps. All heights used are within a sufficiently thin fixed strip. The fields are uniformly bounded there in the physical applications by comparison between two fixed circles using a positive supersolution $\cos(Cy)$ with $C^2>\sup V$. The modulus and both signed positive parts are subsolutions of (4) across the material by convex truncation. These comparisons also apply to solutions on fixed sectors with bounded lateral data.

There is a fixed $P\ge1$ such that the following construction works. We explain the choice of $P$ below. Choose $M>P+2$ and, for small $u>0$, put
$$
 L(u)=1+\log(1/u),\qquad
 T(u)=\int_0^u L(v)^2\,dv=u(L(u)^2+2L(u)+2),\qquad T(0)=0.
$$
For disk centers of angular coordinate $x_i$ and radii $s_i$, define
$$
 T(\rho(x))=\max\left\{ T(h_n^{1/M}),\
                    \max_i\{T(s_i)-|x-x_i|\}\right\}.               \tag{5}
$$
Use circular distance, and use only the disks on the given arc and its edges. Empty disk lists are allowed. We suppress $n$ on $\rho$. Thus $\rho\to0$ uniformly, $h_n\le\rho^M$, and $\rho$ has Lipschitz constant tending to zero, by $T'=L^2$. There is also a uniform bound, for small $u=|x-x'|$,
$$
                    |\rho(x)-\rho(x')|
                           \le C u/L(u)^2 \quad\text{if }u\ge\rho(x).
                                                                    \tag{6}
$$
Indeed both arguments of $T$ are at most $2u$ in this case. At a center $x_i$ one has $\rho(x_i)\ge s_i$. The angular projection of a disk has half-length at most $2s_i$ for large $n$, and its absolute log height is at most $2s_i$, by (2). Hence all the local material lies in $|y|\le 3\rho(x)$ for large $n$.

We need two receiving estimates. The first is
$$
         |v_n(x,y)|/h_n\le C |y|^{-P}\quad\text{for }y\le-6\rho(x)
                                                                    \tag{7}
$$
in our strip. At every such height a ball of radius a fixed small fraction of $|y|$ is clear with its fourfold enlargement, since $\operatorname{Lip}\rho=o(1)$ and the coordinate change is uniformly regular. Doubling down from fixed depth to $|y|$ takes $O(1+|\log |y||)$ steps. Thus $P$ depends only on fixed coordinate bounds and the doubling constant, independently of $M$.

The second estimate is needed only at those centers where $\rho(x_i)=s_i$. Call such centers selected. On the whole radius from $y=-6s_i$ to the receiving tip of this disk we have
$$
                       |v_n|/h_n\le C s_i^{-P}.                    \tag{8}
$$
We justify the geometry for both tips. On any bounded multiple of $s_i$ about a selected center, other centers have radii at most $(1+o(1))s_i$ by (5). In physical coordinates the radial distances of two centers from the reference circle differ by at most $(s_i+s_j)/2$. Since the disks are disjoint, the cosine law gives
$$
        4|p_i||p_j|\sin^2((\theta_i-\theta_j)/2)
                                      \ge \tfrac34(s_i+s_j)^2 .
$$
Thus the tangential distance of any nearby center from the whole radial line is at least $(\sqrt3/2-o(1))(s_i+s_j)$. After subtracting $s_j$ this exceeds $s_i/2$ for large $n$. Only nearby centers need be considered in any fixed scaled box. Indeed a disk reaching that box must have $|x_j-x_i|\le C s_i+2s_j$, so the Lipschitz bound first gives $s_j\le(1+o(1))s_i$ there as well. This proves uniform clearance along the line from all other disks. At the selected disk itself the two radial tips have a fixed smooth cap after rescaling by $s_i$.

Starting with (7), a bounded number of doublings gives (8) except in a small tip neighborhood. In the latter, rescale by $s_i$ and use the [uniform bound at a Dirichlet graph](planar-doubling-along-fluid-paths.md), Section 4. Its proof uses just doubling, zero boundary values on that cap, an interior bound and a bounded scaled wavenumber. It gives (8) up to the tip.

The remaining argument assumes only (7), (8), the fixed-strip bound, the equation and the compact convergences, in addition to the geometry. In particular the auxiliary solutions below need no doubling of their own.

## 2. Bounds on the source side at the variable scale

We prove on compact subintervals, for small fixed positive heights, that
$$
 \begin{aligned}
     |v_n(x,y)|&\le C\rho(x) &&(-6\rho(x)\le y\le 0),\\
     |v_n(x,y)-v(x,y)|&\le C\rho(x)+o(1)y &&(y\ge0).
 \end{aligned}                                                     \tag{9}
$$
The little-oh is uniform on the subinterval. The logarithmic factor in (5) is useful for this estimate.

Here are details of the local comparison. For a bounded nonnegative function $b_n$ extended to the line let
$$
        \mathcal P_y b_n(x)=\frac1\pi
              \int_{\mathbb R}\frac{y\,b_n(x+u)}{u^2+y^2}\,du ,
                         \qquad y>0 .
$$
For $b_n=\rho$ with periodic extension we have
$$
          |\mathcal P_y\rho(x)-\rho(x)|
                          \le o(1)\rho(x)+o(1)y .                  \tag{10}
$$
For $|u|\le\rho(x)$ use the Lipschitz bound. For larger $|u|$ divide the difference by $u^2$. At small $u$ this has the integrable majorant $C/(|u|L(|u|)^2)$ by (6), and away from zero use $\|\rho\|_\infty\to0$. Splitting first at a fixed small distance and then letting it decrease proves uniformity.

Suppose the first bound of (9) fails on a compact subinterval. In a larger closed interval take a fixed smooth nonnegative cutoff $\psi$ equal to zero on the smaller interval and one near the ends, extended by one. Maximize
$$
          \frac{|v_n(x,y)|}{\rho(x)+\psi(x)},\qquad
                          -6\rho(x)\le y\le0 ,
$$
over the larger interval. Along a subsequence the maximum $m_n$ tends to infinity. At a maximizing point $(x_n,y_n)$ put $l_n=\rho(x_n)$ and $B_n=l_n+\psi(x_n)$. Then $B_n\to0$ by the fixed-strip bound. In particular $x_n$ stays away from the ends. For each fixed $D$ we have
$$
    \rho(x_n+u)=l_n+o(l_n),\qquad
    \rho(x_n+u)+\psi(x_n+u)=B_n+o(B_n)\qquad (|u|\le D l_n).
$$
This uses $\psi'(x_n)\to0$ by nonnegativity and smoothness.

Use $b_n=\min(\rho+\psi,C_0/m_n)$ with $C_0$ larger than the fixed-strip bound. On $y=0$ we have $|v_n|\le m_n b_n$ throughout the larger interval. For $|x-x_n|\le D l_n$,
$$
                  \mathcal P_y b_n(x)\le B_n+o(B_n)+o(1)y.          \tag{11}
$$
Indeed in the integral over $|u|<\delta$ use $\rho+\psi$ as an upper bound, use the estimates of (10) for $\rho$, and integrate the linear term in the Taylor expansion of $\psi$ symmetrically. The quadratic error costs at most $C\delta y$. Outside this interval the bound is $C y/(\delta m_n)$. First take $n\to\infty$ and then $\delta\to0$.

On fixed upper half-disks centered at $(x,0)$ in the interior of the larger interval, with radius uniformly bounded below for $x$ near $x_n$, we obtain
$$
                    |v_n(x,y)|\le m_n\mathcal P_y b_n(x)+C y
$$
for $y>0$ small. Indeed $\Delta |v_n|\ge-C$ in (4), including the zero extension. The bounded data on the semicircle cost $O(y)$ by the harmonic measure of the semicircle at its central normal, as follows by odd reflection across the diameter near the center. A multiple of $y(2l-y)$ handles the bounded right hand side on a half-disk of radius $l$.

Now average $|v_n|$ on the disk of radius $24l_n$ centered at the maximizing point. In the part with $y>0$, (11) bounds the modulus by $(1+o(1))m_n B_n$. Between $-6\rho$ and zero the same follows from the maximum. Below that graph, (7) gives $C h_n l_n^{-P}\le C l_n^{M-P}=o(m_n B_n)$, and this part occupies a fixed positive fraction of the disk. The mean inequality for $\Delta |v_n|\ge-C$ costs $O(l_n^2)=o(m_n B_n)$. This contradicts attainment of $m_nB_n$ and proves the first assertion of (9).

For the second, the same upper half-disk comparison at $y=0$ now gives $|v_n|\le C(\rho(x)+y)$ on smaller intervals, by (10), with constant boundary majorant $C\rho$ on the diameter. Hence $v_n-v\to0$ uniformly on compact parts of the closed upper side by interior convergence, including across the material by zero extension. In the fluid take a fixed upper half-disk centered at $(x,0)$. On the diameter the modulus of this difference is bounded by $C\rho$. On material in the upper half it is at most $C y\le C' \rho$ since $v$ has zero trace. There $\mathcal P_y\rho\ge \rho/2$ by (10). Compare with a multiple of $\mathcal P_y\rho$ plus the semicircle barrier and the quadratic barrier just used, now with coefficients tending to zero by uniform convergence and (4). This proves (9). No boundary approximation of the layer by a smooth graph has been used.

## 3. Passing signs through the layer

Work in an interval on which $d>0$, restricting to compact subintervals as needed. By (9) there are constants $D>10$, $l>0$ and $\gamma>0$ such that
$$
        v_n(x,y)\ge\gamma y\qquad
                       (D\rho(x)\le y\le l).                       \tag{12}
$$
On the radial line at **every selected center**, $v_n\ge0$ from the source tip to $y=D s_i$. To prove this, consider a sequence of such centers, and use scaled coordinates $(X',Y')=((x-x_i)/s_i,y/s_i)$. On compact sets $\rho(x_i+s_i X')/s_i\to1$. The functions $v_n/s_i$ are bounded on each fixed box by (7), (9) and $M>P+2$. In the strip $-8\le Y'\le 2D$ the bound can be chosen independent of the fixed horizontal width, for all sufficiently large $n$ depending on that width. The negative parts tend to zero on the bottom edge by (7) and vanish on the top by (12). They tend to zero also on interior compact sets. Indeed on $|X'|\le H$ compare the negative part with
$$
  C\cos(\lambda Y')\left(o(1)+
            e^{-\lambda(H-X')/2}+e^{-\lambda(H+X')/2}\right)
$$
for fixed $\lambda>0$ small enough that the cosine is bounded below on the strip. This is a supersolution for large $n$ since the potential scales by $s_i^2$. Let $n\to\infty$ and then $H\to\infty$.

The cap clearance proved in Section 1 gives a connected open fluid neighborhood of the radial segment above the tip, up to height $2D$ in these coordinates, with uniform smoothness at the tip after extraction. More precisely the source tip has height in $[1/2-o(1),3/2+o(1)]$, and the cap is a rescaled circle up to the smooth coordinate change. The only boundary touching the segment is this cap. A subsequential harmonic limit is nonnegative, and is positive at height $2D$ by (12). It is strictly positive on the open segment, with strictly positive derivative into the fluid at the tip by the Hopf lemma. Interior convergence and $C^1$ convergence up to the cap by local Dirichlet regularity give the claimed sign all along the segment for large $n$. This argument works for both choices of source side.

On a smaller interval put $u_n=(-v_n/h_n)_+$. We show
$$
        u_n(x,y)\le C\rho(x)^{-M}
                        \qquad(-6\rho(x)\le y\le D\rho(x)).         \tag{13}
$$
Every point of a compact subinterval of the angular interval is within $o(1)$ of either a selected center or a point where $\rho=h_n^{1/M}$. Indeed if the floor does not attain (5), a maximizing disk is within $T(\epsilon_n)$ and is itself selected by the triangle inequality. Thus we can choose two such radial sides bracketing any specified smaller interval, staying in a compact portion where the estimates hold. At a selected center (13) holds by (8), the zero data through the disk, and the source-tip sign. On a side at the floor the fixed-strip bound gives $C/h_n=C\rho^{-M}$.

Here is the comparison on this variable strip with exponent $M$. On the upper and lower edges (12) and (7) give the bound. If the maximum $Q_n$ of $\rho^M u_n$ between the chosen sides were unbounded, take a maximum point with first coordinate $x_0$ and scale $s=\rho(x_0)$. In a box $|x-x_0|\le Hs$ for any fixed $H$, the strip after division by $s$ lies in $-8\le Y'\le 2D$ and $\rho/s\to1$ uniformly there. Use the preceding cosine barrier centered at $x_0$ for $s^M u_n/Q_n$ on the portion of the strip in this box. On the actual edges and any chosen radial sides this quantity tends uniformly to zero, and on the artificial sides it is at most $2$. The barrier constant is independent of $H$. Choosing $H$ sufficiently large makes its value at the center line less than one for large $n$, a contradiction.

Together (7), (12) and (13) with exponent $M$ give $u_n\le C |y|^{-M}$ on both sides in a fixed smaller neighborhood, off $y=0$. This implies a uniform local bound even on the line. At a large value $m$ average on a disk of radius $B m^{-1/M}$ with $B$ a sufficiently large fixed constant. The portion where the power bound can exceed $m/4$ occupies less than one eighth of the disk. Unless the supremum exceeds $2m$, the mean inequality for $\Delta u_n\ge -V u_n$ yields a contradiction for large $m$. Starting from unbounded values, doubling repeatedly costs total distance $O(m^{-1/M})$ by geometric summation. This is impossible for each fixed continuous field on a compact set.

In fact $u_n$ tends to zero at all points approaching the circle locally on this interval. Take the upper limit over sequences approaching any one point of the circle. A disk of small fixed radius in the mean inequality sees zero in the limit on the upper half by (12), and at most that upper limit plus a quantity tending to zero with the radius on the lower half. Letting the radius decrease forces the upper limit to be zero. Consequently the receiving trace of $v_n/h_n$ is nonnegative there. Changing sign gives the reverse assertion if $d<0$.

## 4. Local reciprocity for the unequal disks

The argument also gives the distributional version needed for the opposite pair. On the whole receiving annulus off the layer we have
$$
           |v_n|/h_n\le C\big(\big||X|-c\big|-\epsilon_n\big)^{-P}
                     \qquad(\big||X|-c\big|>\epsilon_n)             \tag{14}
$$
near the circle by doubling from fixed depth. Thus on the moving receiving edge the traces converge in distributions to the distributional trace $f$ of the receiving limit. Indeed in angular order $m$, start at distance $l/(1+|m|)$ from that edge and use (14) and the interior gradient estimate. In units of this distance the radial equation has bounded coefficients, giving a polynomial bound up to the edge. Each fixed order converges there by propagation from a fixed interior circle. Section 3 gives a uniform local bound on the negative parts of these traces, tending to zero on compact subintervals where $d>0$. Testing with nonnegative cutoffs gives local bounds on the $L^1$ norms there and shows $f\ge0$ as a measure.

Suppose $w_n$ has the two sides reversed, with scale $b_n\to0$, source derivative $e$ and receiving trace $p$. Set
$$
                  A=\lim\frac{h_n}{h_n+b_n},\qquad B=1-A
$$
along a subsequence. Then on the open set in the specified arc where $d$ and $e$ are nonzero we have
$$
                              A e f = B d p .                      \tag{15}
$$
To check this extension of [the sector comparison](reciprocal-transfer-on-a-sector.md), take a closed angular interval strictly inside that set, with $d,e>0$ after changes of sign. Cut a thin fixed sector around the circle on this interval. Use the auxiliary Dirichlet problem $T_n[\phi]$ with a finite sine sum $\phi$ at the fixed source end of $v_n$, zero data on the opposite end, angular sides and all material. The sector is thin enough for coercivity by radial Poincaré. Take its end circles close enough that the corresponding limiting fields are positive on their source ends. As in equation (5) of the sector proof,
$$
                  |T_n[\phi]|\le C_\phi(v_n+C h_n\cos(C_2y)).
$$
Indeed Section 3 bounds the scaled negative part on the whole sector, using a slightly larger interval. The right hand side is a nonnegative supersolution dominating the prescribed data.

Thus (7), (8) and the fixed-strip bound hold for $T_n[\phi]-qv_n$ with the **same** $\rho$ and any fixed real $q$. This is the reason for using only the receiving estimates in Sections 2 and 3. The auxiliary solutions tend to zero on the receiving side, and on the source side to the Dirichlet solution on the half-sector with trace zero at $c$, by the fixed energy bound and common limiting trace. Write $D\phi$ for its derivative at $c$ into the source side. The scaled receiving edge values of $T_n[\phi]$ are bounded in $L^1$ on the interval by the displayed comparison, so take weak measure limits $f_\phi$ along the sine basis. Applying Sections 2 and 3 to $T_n[\phi]-qv_n$ for all rational $q$ shows on the open interval that
$$
                         f_\phi=(D\phi/d)f .
$$
Indeed on each smaller interval the rational upper and lower bounds for $D\phi/d$ give the same measure bounds relative to $f$, then localize. For the tests from the other side the limit is $(\widetilde D\psi/e)p$.

Green's identity for the two sector tests, exactly [equation (7) and Section 3 of the sector proof](reciprocal-transfer-on-a-sector.md), now gives
$$
       \int (D\phi)(\widetilde D\psi)
                    \left(\frac A d\,df-\frac B e\,dp\right)=0 .
$$
That step uses only the two clear strips from the moving edges to the fixed ends and symmetry of the Dirichlet energy pairing on the full sector. The derivatives are diagonal with nonzero entries on the sine basis and vanish at the endpoints. Fixing the first sine on one side and varying the other gives (15) in the interior by density, with no contribution from endpoint masses.

## 5. Applying the comparison to the measured waves

Here we spell out where the disk geometry is needed in the earlier arguments.

**Concentric, no opposite directions.** Suppose agreement holds along a sequence. By [Sections 1–2 of the real field argument](all-radii-for-two-waves.md) choose two real combinations $v_{1,n},v_{2,n}$ with orthonormal coefficient vectors by imposing orthogonality in the gap to the $t$ modes vanishing at $c$. This is possible since $2N-t\ge2$. Their maximal gap norm $h_n$ tends to zero, their unscaled exterior limits have zero trace at $c$, and their limits divided by $h_n$ inside have trigonometric polynomial traces $p_1,p_2$, not both zero. These compactness and current calculations use (1) alone. Every nonzero real combination has a nonzero unscaled exterior limit because of its standing incident part, so (3) holds by the sequential doubling result, also for the varying coefficient vectors after extraction.

Write $G_1,G_2$ for the derivatives of those exterior limits into the exterior. They are analytic and have no nontrivial relation with trigonometric polynomial coefficients by equation (3) of the real field argument. For every real projection of the two fields the sign conclusion of Section 3 applies on the specified arc. Hence $(p_1,p_2)$ is a nonnegative multiple of $(G_1,G_2)$ wherever the latter is nonzero on this arc. This follows by taking every real linear functional positive on the latter vector. Thus $p_1G_2-p_2G_1=0$ on the arc and by analyticity on the circle, a contradiction. For orders 1 and 20 the [no third circle calculation](no-third-circle.md) gives $t\le2$.

**Off-center disks.** Use the normalized single complex field of [the eccentric layer proof](eccentric-thin-layers.md). Its compactness and current calculation under (1) give a gap norm tending to zero, a nonzero analytic inner trace $p$ after division by that norm, and the disk total field on the outside, with normal derivative $g$. The sign conclusion for every constant phase projection gives $\bar p g-p\bar g=0$ on the given arc. The angular continuation estimate of that proof excludes this identity, since analytic continuation along the circle gives it everywhere. This proves Theorem 2.

**Opposite directions at the crossing.** If neither radial factor vanishes at $c$, a single wave already works. In the remaining case use [the opposite-incidence proof](opposite-incidences-at-all-layer-radii.md), replacing its sector comparison by Sections 1–4 here. We detail the three uses to clarify the scope of the replacement.

1. Exterior independence of the four real fields is proved there by contradiction. A dependence would give a real field with exterior limit a nonzero standing wave and gap norm tending to infinity. Dividing by the gap norm gives a nonzero mode vanishing at $c$ on the inner side. Use Section 3 with the **inner** side as source and reciprocal gap norm as receiving scale. Doubling is available before division because the exterior limit is nonzero. The resulting sign requirement on the whole circle contradicts the zero spacing of the standing wave and the normal derivative of that mode, as in Section 1 of the opposite-incidence proof.
2. Exterior independence gives doubling for all unit real coefficient sequences after subsequence extraction. The two small fields from Section 2 of that proof now satisfy the hypotheses of our comparison in the **outer to inner** direction. It yields $p_1G_2-p_2G_1=0$ just as above. The Fourier calculation there forces the selected limiting coefficients to span the two imaginary parts for standing incidence.
3. Each complementary real part with unbounded gap norm, normalized by that norm, satisfies the comparison from the **inside to outside**, by exterior independence before division. For a small field going the other way we have just checked the reverse hypotheses. Thus (15) gives exactly equation (5) of Section 3 of that proof off finitely many angles. Bounded gap norms give the zero receiving trace by the current calculation there. The same [opposite-wave Fourier obstruction](opposite-wave-fourier-obstruction.md) gives the final contradiction.

These are local comparisons applied around the entire circle for Theorem 1. In all cases (7) and (8) are applied to physically normalized fields or to auxiliary tests dominated by those fields. This completes the proofs.

**What worked.** The scale (5) keeps the material under a slowly varying height while still touching the radii of actual disks. The integrable bound in (6) controls the effect of distant larger disks. Only the selected disks require estimates on both tips. The [checks](check_unequal_disk_layer.py) test the scale, separation and barrier inequalities, and a row with many different scales.

**Experiment.** For each of three rows of 320 disks, radii varied by a factor of $10^{54}$ within the row. There were respectively 142, 113 and 103 selected centers. A preliminary check expecting $\rho\ge0.99s_i$ throughout a $2s_i$ neighborhood failed at $s_i=10^{-5}$, where the observed ratio was about 0.98724. The proof needs $3\rho\ge2s_i$ there. The script checks both that inequality and the actual Lipschitz bound $\rho(x)\ge s_i-|x-x_i|/L(\max_j s_j)^2$. These are geometry checks only.

**What remains.** Several overlapping rows in radial projection may shield the two tips, even if each individual component is a disk. The proof does not cover general arrangements of common material, or arbitrary changes of the two central walls away from circular limits.

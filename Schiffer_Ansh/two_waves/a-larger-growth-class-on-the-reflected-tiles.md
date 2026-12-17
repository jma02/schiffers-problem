# A larger growth class on the reflected tiles

In [the single-wave theorem](a-single-wave-with-polynomial-growth-on-reflected-tiles.md), including its four-dimensional corollary, replace polynomial growth on the closed reflected tiles by
$$
                     |f|\le C\exp(C l^\beta),\qquad 0<\beta<1/2,           \tag{1}
$$
where $l\ge1$ is the depth. All the other assumptions and both conclusions are unchanged. In particular, one prescribed incident wave suffices at every $k>0$. There is no comparison of any two derivatives.

The two-disk case again gives affine $f$. In fact the estimate near each of the two limit points becomes $O(\exp(C(1+|\log r|)^\beta))$ at distance $r$, by geometric contraction. This is $o(1/r)$, so both singularities are removable. We treat at least three disks. We will use [the branching argument](one-wave-three-or-more-disks.md), [the ray and path estimates](one-wave-pairing-of-all-ends.md) and [the double comparison](comparing-the-two-projections-on-the-double.md).

## 1. Two path length estimates

Use the conventions for the parameter disk, the punctured double and the two projection lifts $\xi_i$ to its disk cover from the branching argument. Let $D_i=\log(1/(1-|\xi_i|^2))$, and let $L_i$ be the smooth cylindrical distance majorants in Section 3 of the ray and path estimates. Use
$$
                         D=2+D_1+D_2,\qquad L=2+L_1+L_2 .
$$
On the successive Dirichlet means of the single-wave theorem, through logarithmic height $H\ge1$, we have for a fixed $c>0$
$$
                        \int(e^{cD/H}+e^{cL/H^3})\le C .                  \tag{2}
$$
The second estimate is proved before (7) of the path estimates, by the positive superharmonic majorant there. To check the first let $\lambda_i$ be the pulled-back hyperbolic length density. Then $\Delta D_i=\lambda_i^2$ and $|\nabla D_i|\le C\lambda_i$. The same Poisson construction on the punctured double gives $f_i$ with $\Delta f_i=\lambda_i^2$, $|f_i|\le CH$ and $|\nabla f_i|\le CH\lambda_i$ under this cutoff. Here $f_i$ denotes the auxiliary Poisson solution after pullback. For $K$ large fixed and $\eta>0$ sufficiently small,
$$
                  (K-f_i/H)\exp(\eta D_i/H)
$$
is positive superharmonic. After factoring out the exponential the leading term in its Laplacian is $-\lambda_i^2/H$, and the remaining terms cost $C_K(\eta+\eta^2)\lambda_i^2/H$. These bounds apply over all domains in the successive mean at this height, even where earlier mass has stopped. Combine the two individual estimates by Cauchy–Schwarz and reduce $c$.

One can choose the accesses for the two lifts with
$$
      \text{number of seam crossings}\le CD,\qquad
      \text{compact prefix lengths}\le C D L .                            \tag{3}
$$
The distinction matters because long turns about a puncture need not add any reflections. To prove (3) take a hyperbolic geodesic to the specified point of each covering disk from its fixed base. Its length is $O(D)$ by the disk distance formula. The seams are disjoint simple closed geodesics on the punctured double, since they are fixed by the antiholomorphic reflection. Use disjoint fixed-width embedded collars. A lift of the geodesic meets each lifted seam at most once, so except for end pieces each crossing uses a fixed positive length. The base can be taken off the seams. Endpoints on seams are handled by a short final chart.

Use disjoint standard cusp neighborhoods away from these collars, chosen so that slightly enlarged cusp neighborhoods are also disjoint. Each lifted one is a horoball. At most $O(D)$ are met: horoballs are convex, and apart from end pieces entering the smaller one and leaving the larger costs a fixed positive length. Off the smaller horoballs, compact lengths are bounded by the hyperbolic length times a constant. Replace each excursion inside a horoball by a path on its cutoff horocycle with the same horizontal displacement, restoring one final vertical segment for a terminal end. These changes preserve the lift and do not add any seams.

To bound a displacement, use the upper half-plane coordinate for that horoball with cutoff $y=1$. Everywhere outside it $|dx|\le |dz|/y$. Inside it $|dx|$ is bounded by a constant times the cylindrical length element by the standard cusp parameter. The cylindrical metric dominates the hyperbolic one up to a constant everywhere. Therefore the **total** horizontal displacement between the original endpoints is at most $CL$, by using a path within one unit of shortest cylindrical length. The portions of the geodesic before and after this particular excursion have displacement at most $CD$ since they are outside the horoball. We have $D\le CL$ by the metric comparison. Consequently the replacement costs at most $CL$ for each of the $O(D)$ excursions. In a physical puncture chart the final vertical segment becomes a radial terminal path after bounded adjustments at the cutoff, since the two reciprocal charts differ by an analytic coordinate change. This proves (3).

## 2. A bound for short lists

A useful sharpening of (5) in the branching argument is that the mass at end height at least $H/2$ in tiles of depths $1$ through $b$ together is at most
$$
                                   C b/H .                              \tag{4}
$$
It suffices to treat one projection. We give the potential estimate for one depth $j\ge1$. Behind each entering seam of that depth use the round disk obtained by undoing the preceding inversions. There are just finitely many such normalized configurations. In the tile immediately behind that seam let $h_j$ be the nonnegative cutoff logarithmic height at the puncture, equal to $\log|T|$ sufficiently far out and zero outside its end chart. Its Laplacian on the punctured disk is supported in a compact annulus of the tile and bounded above by a fixed smooth nonnegative bump there. We use Laplacian times area, so that changes of conformal or anticonformal charts preserve the required inequalities.

In the normalized disk let $V$ be the positive Green potential of that bump, with $-\Delta V$ equal to the bump. Let $W$ be the positive bounded Green potential of the measure on the limit set behind this seam constructed for the return bound (6) in the branching argument. Both vanish on the entering circle and are smooth near it. On the accessible region $W$ is harmonic. We have $V\le C_0 W$ throughout the disk away from the limit set. Indeed on a compact inner disk $V$ is bounded and the Green kernel of the unit mass defining $W$ has a positive uniform lower bound there, since the support stays away from the circle. On the intervening collar use the maximum principle. The same $C_0$ works in all the finitely many configurations.

Extend $U=V-C_0W$ by zero outside the entering disk. It is nonpositive, bounded and superharmonic on the accessible region with $-\Delta U$ dominating the bump. To check the seam sign, its interior outward normal derivative is nonnegative since it is nonpositive inside with zero boundary values. Extension by zero contributes the negative of this derivative to the distributional Laplacian. Distinct entering disks of the same depth have disjoint interiors, so summing the extensions gives a uniformly bounded function $U_j$ with the same domination for the whole depth. Use $h_j$ also for the sum of the cutoff heights at this depth. For the upper mean bound use the superharmonic function
$$
                                  h_j+U_j .
$$
Indeed $\Delta h_j+\Delta U_j\le0$. Pull it back by the projection and take the successive means. This gives $\int h_j\le C$ since $U_j$ is uniformly bounded and the initial point has bounded height. Summing and using $h_j\ge H/2$ on the indicated deep ends proves (4). Depth zero can be discarded separately at cost $O(H^{-1/2})$ by the original short-list bound.


## 3. Changing the cutoffs and the scattering estimates

Fix $2\beta<\theta<1$. Take the successive means of Section 1 of the single-wave theorem, stopping at returns of **either** projection, at levels $H=H_s=2^{s-1}H_1$. Make the following changes at each new level.

* Stop on the part of the new boundary where $D>K H^2$ or $L>K H^4$, with $K$ fixed large, in place of the large path length exception. By (2) its mass is at most $Ce^{-6H}$ if $K$ is large enough. It costs a summable amount in the second moment of $\Re\Phi$, since this real part is bounded by $Ce^H$ regardless of the path. Here $\Phi$ is the difference of the two real-normalized primitives in the single-wave theorem.
* After the growth comparison at a main cut, stop also where either list has depth less than $H^\theta$. The cost in mass by (4) is $O(H^{\theta-1}+H^{-1/2})$ since the heights are at least $H/2$ there. At the next step the two return cuts therefore have combined mass at most $2q^{H^\theta-1}$, $0<q<1$, by the original return bound. Both series are summable with tails arbitrarily small for large $H_1$.

We check the estimates permitting these changes. Outside the first exceptional part, (3) bounds the number of crossings by $C H^2$ and compact lengths by $C H^6$. At every intermediate stage in the characteristic continuation, any reflection list uses at most the original number of crossings plus a fixed initial adjustment: passing to an opposite trace through the first seam uses the conjugate initial path without a seam followed by the reflected remainder with one fewer seam. Its prefixes have the same bounds up to polynomial factors from concatenation. Thus on compact charts and on the fixed disks in the reciprocal coordinate at infinity the size bounds for reflected coordinates, together with the derivative bounds used in (3) of the double comparison, cost at most
$$
                          B_H=C\exp(C H^{2\beta}) .
$$
Use a slightly larger constant for Cauchy estimates on the adjacent tile. A nonempty reduced list still has $u_1$ in a fixed finite set. In particular even the last reflected endpoint costs at most $B_H$, much smaller than the large unfolded endpoint on the regular main cuts.

The estimates in Section 1 of the double comparison use a polynomial bound for the physical coordinates and lengths only through their numerical upper bounds and the number of transfers. They apply here with the path majorant replaced throughout by $B_H$ after increasing its constants. Explicitly, choose the terminal cutoff polynomially large in $B_H/\delta$ for the angular threshold $\delta$. The weighted integral norms for reflected differentiation are bounded by $C B_H^b/(\gamma t)$, with $\gamma=c'\delta$ and fixed $b$. They sum to less than $1/4$ after choosing the cutoff. For direct differentiation remove the constant convolution as there. The logarithmic cost of the inverse is polynomial in $B_H/\delta$, as are the sum of those costs and the compact history log bounds. The crude error thus has positive logarithm at most a fixed polynomial in $B_H/\delta$ plus $\gamma t$. For a growing contribution the relative error at large scale $R$ is at most $C(B_H/\delta)^b/R$ after a fixed increase of $b$, provided $R>C(B_H/\delta)^b$. The derivative in the incident coefficient for the four-dimensional comparison only increases the fixed polynomial power.

At a regular main cut $R\asymp e^H$ choose $\delta$ a constant times $e^{-\tau H}$ with $\tau>0$ sufficiently small. The required threshold holds since $2\beta<1$, and the tip bounds use an arbitrarily large fixed power chosen after $\tau$. Both lists are nonempty beyond the first step by the return restrictions. Therefore the constant bound for $|\Re\Phi|$ holds there in the planar case. In the axial case use $C_\epsilon+\epsilon|\Phi|$ as in the four-dimensional corollary. For this the primitive errors apart from the two principal terms are $O(1+DL)$ by (3), since the differential is on the fixed compact double away from the punctures. In particular if the two endpoint sizes are outside a factor of two, $|\Phi|$ is at least a constant times $R$.

On a return cut outside the first exceptional part the corresponding projection is compact. Use the same test with arbitrarily small fixed angular threshold $\delta_0$. Either the size is below the threshold polynomial in $B_H/\delta_0$, or a real part of size at least $\delta_0 R$ would require two large ends and is impossible. In the remaining case $R\le C(1+|\Phi|+DL)$ since one projection is compact. We obtain
$$
             |\Re\Phi|\le C\delta_0|\Phi|+C_{\delta_0}\exp(C_{\delta_0} H^{2\beta}).
$$
The integrated square of the last term on returns is summable since their masses are at most $2q^{(H/2)^\theta-1}$ and $\theta>2\beta$. This explains the use of (4).

We have thus restored the bounded second moment (2) of the single-wave theorem by exactly the same absorption. On the good parts with fixed angular margin use $|T-S|\le C(1+H)^b$ for some fixed $b$, by the primitive and length bounds. Both the exponential approximation (3) there and the initial graph error (8) of the double comparison now have error
$$
                              \exp(-H+O(H^{2\beta})).
$$
This replaces $-H+O(\log H)$ by $-H+o(H)$ in logarithmic estimates. In particular the first polynomial still gives a strictly negative limiting mean after division by $H$. All the subsequent derivative and path arguments in the plane concern the fixed analytic curve and fixed determinations. In four dimensions the sector graph through a good point uses the same constants $B_H$ on that sector, since the added angles and number of crossings are bounded. The two-sign coefficient argument still yields a finite set of shifts. Thus in reciprocal variables $a=1/T,\ b=1/S$ one still has $b-a=O(e^{-2H})$ and $b-a+C_*a^2=O(\exp(-3H+o(H)))$, sufficient for the final polynomial estimate. This proves both assertions.

**What worked.** The hyperbolic distance controls the number of wall crossings, while the longer cylindrical distance controls the winding lengths. The potential behind each seam bounds how much of a cut can have short lists. Treating the two costs separately permits (1).

**Limit.** The proof needs $H^{2\beta}=o(H)$ and an intermediate return exponent $\theta$. It does not include general exponential growth in the depth or extra poles inside the tiles. [Checks](check_reflection_growth.py) test the exponent inequalities, the length comparison in cusp coordinates and the potential sign.

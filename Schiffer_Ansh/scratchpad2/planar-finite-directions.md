# Finite exceptional directions without a component bound

**Claim.** Fix any bounded nonempty one-sided $C^2$ planar sound-soft obstacle with connected exterior and fix $k>0$. Only finitely many directions have the same full complex far field as some different obstacle in this class. Neither solid needs to be connected. Each comparison uses just one traveling plane.

We give the rest of the argument by contradiction after [the graph construction](angular-graph-without-holes.md) and [the free disk argument](angular-free-disk.md). Use their notation, in particular the bounded simply connected physical domain $\Omega$, the two real phases $T$ at the accumulating incidence, the free-coordinate map $W$, $r=F(z,W)$, the primitive moments $H_j$, and the terminal states $z_c,W_c$. All graph and history assertions refer to the continuations in those notes. We assume a sequence of distinct exceptional directions throughout.

## 1. What happens if short physical paths keep $W$ close?

Take any usable endpoint, and use a Riemann map $\Phi$ taking its prime end to parameter 1 in the inverse coordinate. Suppose the following property holds:

For every sufficiently small tolerance around $W_c$, some final part of the central radius has the property that every path starting there and of sufficiently small physical length stays within that tolerance in $W$.

Use circular crosscuts about 1 with physical lengths tending to zero, as in §2 of the free disk argument. In their disk caps measure intrinsic physical distance from the crosscut. Within distance $\alpha$ of the crosscut, for sufficiently small fixed $\alpha$ and sufficiently late crosscuts, we have all of the following.

* The physical and free coordinates are in compact interior patches of $A$ and $B$, respectively. The values of $T$ and all the histories and their fixed trial derivatives are bounded, and a test incidence remains nonzero. The states can be made as close as desired to the terminal state by choosing the tolerance small, then $\alpha$ small, then taking late caps. Indeed first go from the radius along the crosscut and then follow a path approximating the intrinsic distance.
* Almost every original radial exit in this band has zero trace for $T$. More precisely this holds on any subband with a positive margin at the outer intrinsic distance cutoff: a radius with finite physical length accumulating there has a final tail within the larger band, has limits almost everywhere, and is usable by §1 of the free disk argument. The same observation applies to bounded functions shown to have zero trace at all such endpoints.

A whole cap cannot have depth less than $\alpha$ with these bounds. Otherwise take a smaller conformal half-disk on its circle edge. The physical map is univalent with finite area and $T$ is bounded with zero radial trace there. The trace is also zero nontangentially almost everywhere, by §2 of the free disk proof. Almost every physical radius has finite length, and moves of bounded hyperbolic distance on a final Stolz cone cost $o(1)$ physical length, so (2) there and the angular limits of $W$ transfer the radial values. The two phases are independent by continuation to the incident field. The six bounded vectors and their equations in [the rough edge lemma](rough-characteristic-edge.md) are available by (1)–(3) of the free disk argument and the interior free-coordinate bounds. The characteristic paths are the fixed incoming slit, the physical histories and the chords in $B$. Where the maps have a regular $C^1$ edge patch, a compact interior history followed by a short final leg gives all the needed free germs. Indeed the equation for $F$ on $B$ is bounded linear evolution in the physical coordinate, so $F$ and its free jets continue continuously up to that patch on short legs. Thus the lemma gives a regular analytic crossing. Its edge belongs to $L$ by the endpoint test and closedness. The whole angular family extends there with the same finite angular order bound by transport on the regular analytic graph, using a compact access and a short analytic extension. The test incidence remains nonzero by the strict margin in the band. The angular trace theorem and the local first-hit argument of [§7 of the rough limit proof](rough-angular-limit-chart.md) contradict the infinitely many distinct $d_j$. Explicitly join an accessible point of the chart to nearby late material by a segment in the chart. A free-side wall neighborhood at its first hit makes the angular solution vanish on an arc, for each late $j$.

We may therefore take shrinking caps of depth at least $\alpha$. In the middle third of the band one can find points where every fixed-order physical derivative of $T$ tends to zero. The same points work simultaneously for any additional bounded harmonic function with zero trace in the band. We give the details because no uniform geometric regularity of the boundary of $\Omega$ is known.

### The width and energy estimates

Write $d_\Omega(x)=\operatorname{dist}(x,\partial\Omega)$. Its supremum in the shrinking caps tends to zero by continuity of the inverse conformal map on compact subsets of $\Omega$. Start at a point at intrinsic distance $\alpha/2$. If the current width is $\delta$ and there is a point of width greater than $2\delta$ within intrinsic distance $\delta\log^2(1/\delta)$, move to it. All these moves together have length at most $C\mu\log^2(1/\mu)$, where $\mu$ is the cap width supremum, by the geometric increase. They cannot leave the middle third for late caps. The process stops, giving a point $x$ of width $\delta\to0$ with widths at most $2\delta$ in its intrinsic ball of radius $N\delta$, $N=\log^2(1/\delta)$. This ball lies in the band with room to spare.

For a bounded scalar solution $u$ in this ball with the stated zero trace, of either the Helmholtz or Laplace equation, cutoff testing is valid up to the true boundary. Here is a justification. A cutoff changing between two intrinsic radii over a distance $l\gg\delta$ can be smoothed with
\[
                |\nabla\chi|\le C/l,\qquad
                |\Delta\chi|\le C/(l\,d_\Omega).
\]
Use a Whitney partition of unity with small cubes compared to their distance to the boundary and values of a Lipschitz intrinsic cutoff at the cube centers. Neighboring values differ by $O(d_\Omega/l)$ by straight segments inside the local enlarged cubes. Subtract the local constant before differentiating. A margin of $C\delta$ on each transition suffices for the slight enlargement. Extend by zero away from the chosen band.

We have $\chi u\in H^1_0(\Omega)$. Indeed with $\kappa=k$ or $0$,
\[
       \Delta(\chi u)=2\operatorname{div}(u\nabla\chi)-u\Delta\chi-\kappa^2\chi u
\]
belongs to $H^{-1}(\Omega)$ by the [simply connected Hardy inequality](https://arxiv.org/abs/math/0603362)
$\int |f|^2/d_\Omega^2\le16\int|\nabla f|^2$ for $f\in H^1_0(\Omega)$. Solve the same Dirichlet Poisson problem in $H^1_0$ and subtract. On pulling back by $\Phi$, the difference is harmonic. The Poisson solution pulls back into $H^1_0(\mathbb D)$ by compact approximation and Dirichlet invariance, hence has circle $L^2$ norms tending to zero by radial integration. The bounded cutoff function times $u$ has zero radial trace almost everywhere and therefore has the same property. The harmonic difference is zero by the circle mean inequality. This proves the assertion.

Apply the same argument to a slightly larger cutoff first so that testing with $\chi^2 u$ is justified. It gives
\[
        \int|\nabla(\chi u)|^2=\int(\kappa^2\chi^2+|\nabla\chi|^2)|u|^2 .
\]
Use Hardy again with $d_\Omega\le2\delta$ on the support. The $L^2$ mass on a smaller ball is at most $C(\kappa^2\delta^2+M^{-2})$ times that on a larger one separated by $M\delta$. Choose $M$ large fixed, then $\delta$ small enough that this factor is below $1/2$. Iteration through order $N/M$ bands gives mass smaller than every power of $\delta$ on the Euclidean ball of radius $\delta/2$ at $x$. Interior estimates give the same for all fixed-order jets at $x$. Taking successively smaller tolerances and $\alpha$, with caps sufficiently late at each step, gives a sequence converging in all the bounded history states to the chosen terminal state with those jets tending to zero.

## 2. A usable endpoint cannot have a nonreal projective ratio

Suppose $r_1\ne0$ and $\Im(r_2/r_1)\ne0$ at the limiting state. The rank-two case of §4 of the free disk argument gives the short-path property of §1. Hence
\[
                    D=\det(r,T_z)=p\det(r,H_0)
\]
has limit zero at that endpoint by the sequence just constructed. The identity shows this limit is a function of the bounded terminal histories, even if $W'$ has no limit. The argument applies at **every** such usable endpoint. By the positive-measure assertion of the free disk argument, a positive-measure set of radial endpoints is usable with these same strict nonvanishing conditions. On it $D,T$ have angular limits zero by the history estimates.

To see the contradiction define a trial $L_1$ close to $W$ by
\[
      T_1=\int_W^{L_1} F_1(z,t)\,dt,\qquad
      B_1=T_2-\int_W^{L_1} F_2(z,t)\,dt .
\]
These equations are used on interior points in nontangential cones where the histories stay in a fixed small neighborhood and $T$ is small. The implicit inverse is uniform since $r_1$ is separated from zero. We have
\[
       B_1=T_2-(r_2/r_1)T_1+O(|T|^2),\qquad |T|\le C|B_1|
\]
because the phases are real and the ratio is nonreal. Differentiating in $z$ cancels $W'$ exactly in the first identity, giving $F_1(z,L_1)\partial_z L_1=p(H_0)_1+O(|T|^2)$ by (1) of the free disk proof. In the second identity this gives
\[
             \partial_z B_1=D/r_1+O(|T|),\qquad
             \bar\partial D=-p\det(r,T).
\]
Thus $V=(D,\overline{B_1})$ obeys $|\bar\partial V|\le C|V|$ there.

Here are details of boundary uniqueness in this application. Select a compact positive-measure subset of the angles with uniform depth of the stated bounds in fixed Stolz cones, shrinking the parameter arc if needed so their images are in a small physical disk by the limit estimates. The union can be taken connected by overlapping cones at their inner ends. In a flattened parameter patch this can be taken to be the region above the Lipschitz graph $y=C_2\operatorname{dist}(x,E)$ below a fixed small height, for a compact positive-measure set $E$ of the selected real parameters, using a sufficiently short interval around it. On its physical image write $\bar\partial V=M V$ with bounded measurable $M$ by the rank-one formula $(\bar\partial V)V^*/|V|^2$ where $V\ne0$, zero elsewhere. Extend $M$ by zero to the small disk. The Cauchy transform on the disk has uniform-norm bound $C$ times its radius. Contraction in $P=I+\mathcal C(MP)$ gives a continuous invertible matrix with $\bar\partial P=MP$ by choosing the disk sufficiently small. The usual weak product rule applies, for instance by local $W^{1,2}$ regularity of Cauchy transforms of bounded data. Thus $P^{-1}V$ is holomorphic. Its pullback to the Lipschitz region is bounded with zero angular limits on $E$. Boundary uniqueness on a rectifiable Jordan domain makes it zero, by conformal mapping and absolute continuity of boundary arclength and harmonic measure with respect to each other. Consequently $T$ vanishes on an open set, an impossibility.

We conclude that at every usable endpoint with nonzero $r$ its projective ratio is real.

## 3. The real-ratio case

Apply the positive-measure assertion at the original usable endpoint. We can select a usable radial endpoint with limiting
\[
               r_1\ne0,\qquad \det(r,F_V(z,W))\ne0 .
\]
In fact both expressions are holomorphic in the physical chart, have angular limits almost everywhere on the selected subset, and cannot vanish identically. A zero first entry identically forces the first phase to vanish by Cauchy uniqueness on a noncharacteristic open part of the graph. A zero determinant identically gives constant projective ratio by differentiating $r$ and using $F_z(z,W)=0$. Cauchy uniqueness then contradicts independence of the phases. The angular uniqueness theorem of Luzin–Privalov applied after composition with $\Phi$ gives the selection. Use this endpoint as the new center 1.

Write
\[
        e(z)=\frac{F_2(z,W(z))}{F_1(z,W(z))},\qquad
        e_c(w)=\frac{F_{c,2}(w)}{F_{c,1}(w)} .
\]
The first is meromorphic and holomorphic on the short accesses under consideration. The latter is locally univalent at $W_c$ by selection. By §2 its central value is real. If the two frozen scalar zeros do not share an arc, the last argument of [§4 of the free disk proof](angular-free-disk.md) gives the short-path property. We must treat a common arc.

Use the local coordinate $y=\int_{W_c}^w F_{c,1}(t)\,dt$. In it the common arc is the imaginary diameter, and the other primitive is a holomorphic function $P(y)$ with $\Re P(iu)=0$ on a real interval. Hence $e_c=P'(y)$ is real on that diameter with nonzero derivative at the center. Subtract the real multiple $P'(0)$ of the first phase from the second when choosing a scalar sign test. Its first surviving harmonic term is quadratic. The frozen vector zero set is the diameter, and on each open side this quadratic test takes both signs on rays.

Suppose there are arbitrarily short excursions from ever later points of the central arc to a small fixed $|y|=\epsilon$. Stop at first hit. All limit values of $y$ along these paths must lie on the imaginary diameter. Indeed for a proposed off-diameter limit, take the path only up to that point. In its open half-disk connect the limiting value to either sign along a small circular arc and then outward along a ray up to radius $C_1\epsilon$. The signed targets can dominate the entire incoming range on $|y|\le\epsilon$ by taking $C_1$ large and fixed, then $\epsilon$ small. The domains can stay off the zero diameter. This is exactly the short-excursion contradiction of the free disk argument and does not require that the proposed point itself was the first radial hit. We may take $\epsilon$ arbitrarily small below a proposed failing tolerance by stopping earlier. Pass to one of the two limiting ends of the diameter at $|y|=\epsilon$.

It follows that the $e$ values on these paths have imaginary parts tending uniformly to zero, and their real parts sweep a fixed open subinterval $J$ strictly between the two distinct limiting initial and final values. This follows from the uniform $F$ transport and the nonzero derivative of $e_c$. Choose $t\in J$ avoiding critical values on the vertical line $\Re e=t$ and such that
\[
   \int_{\Re e=t}\left(|dz/de|^2+|d\zeta/de|^2\right)|de|<\infty .      \tag{4}
\]
The notation is the sum over inverse branches on that vertical line, in a bounded interval of imaginary heights around zero. Almost every $t$ works by the conformal area formula for the nonconstant meromorphic map $e$ on $\Omega$ and in the disk coordinate. The two total areas are bounded by $|A|$ and $\pi$.

Choose one start on each path over this line. Their heights tend to zero, their physical positions to $z_c$ and their disk parameters to 1. They occupy infinitely many different vertical inverse components. Otherwise on a fixed inverse interval containing starts at heights tending to zero, height zero is either interior, impossible by convergence to the parameter boundary, or an endpoint. In the latter case (4) gives finite length to that end in both coordinates. The endpoint is the same prime end, but $W$ tends to the point where $e_c(w)=t$, different from $W_c$. For the last assertion, the $F$ states converge uniformly along the short tails by (1) and the starts have states tending to $F_c$. Choose a slightly larger neighborhood where $e_c$ is univalent and images of its boundary avoid the small vertical interval used here. The lifts cannot leave that neighborhood and their $W$ values converge by inversion. This contradicts Lindelöf for bounded $W$.

Retain distinct inverse components. Their total individual lengths over a fixed height interval tend to zero by (4) and Cauchy–Schwarz. From each start move vertically in the direction of increasing absolute height until height $\epsilon_1$ in modulus, choosing a fixed small $\epsilon_1$ and either direction at zero. The lifts stay in the selected free patch by the same uniform inverse bound. They cannot terminate early: a positive absolute terminal height gives a finite-length access, with limiting $W$ in the interior by inversion and with nonzero test incidence by the initial small-neighborhood choice. A terminal point in the region would be regular by the choice of $t$. At its boundary §1 of the free disk proof gives a usable endpoint, impossible by §2 here since the limiting ratio is nonreal. This argument uses the pointwise conclusion of §2, not a conclusion only at almost every parameter.

At the final heights we have short physical paths to a limiting point off the frozen diameter. Take $\epsilon_1$ of order $\epsilon$, so the extended paths all stay in $|y|\le C_2\epsilon$ for a fixed constant $C_2$ by uniform local inversion. The same two-sign argument, with outer targets at a sufficiently large fixed multiple of $C_2\epsilon$, rules this out. The short-path property is proved.

## 4. Vanishing derivatives force two constant characteristic fibers

Apply §1 at this endpoint. In the small bands the harmonic function $\Im e$ is bounded and has zero trace by §2 at all usable exits. We obtain a sequence with states tending to the chosen terminal state on which all jets of both $T$ and $\Im e$ tend to zero. Holomorphy makes all positive-order derivatives of $e$ tend to zero. The identity
\[
                e'=\partial_V(F_2/F_1)(z,W)\, W'
\]
has a coefficient tending to a nonzero value, so all positive-order derivatives of $W$ tend to zero by induction. Indeed (1) bounds all needed mixed $F$ derivatives inductively in terms of its free jets and lower derivatives of $W$.

Use (3) of [the free disk proof](angular-free-disk.md) for the physical history, denoting its terminal limit by $Y_c(Z,V)$. For fixed trials, the differential of the last path integral at its endpoint is
\[
     R(Z-z,V-\bar z)T_z\,dz-R_v(Z-z,V-\bar z)T\,d\bar z .
\]
Consequently every positive-order derivative in the physical endpoint, including with arbitrary fixed trial derivatives, tends to zero on the selected sequence. The identity $Y_z^{\rm hist}(Z,\bar z)=T(z)$ gives $Y_c(Z,\bar z_c)=0$ for every $Z$ by convergence at the physical end. The identity $Y_z^{\rm hist}(z,W(z))=0$, differentiated to every order in $z$, now gives
\[
                     \partial_Z^lY_c(z_c,W_c)=0,\qquad l\ge0.
\]
All terms other than the pure trial derivative contain either a positive-order $W$ derivative or a positive-order physical endpoint derivative. Thus $Y_c(Z,W_c)=0$ for all $Z$ by entireness.

We supply details on the joining arc for these two fibers. The initial physical portion up to $a$ misses the later open region $\Omega$. Otherwise by openness choose an interior point strictly before entry whose physical value is also reached in $\Omega$. Compare the real evaluations there as neighborhood germs. They agree as germs by late compact avoidance. Use the first-edge probes of [§§2–3 of the graph lemma](angular-graph-without-holes.md), with opposite edge zero and value zero at entry $b$, tapered over a length tending to zero before $b$. For this comparison enlarge the free approximation set by a tiny closed disk centered on the selected earlier slit point, disjoint from the entry disk and the taper. Choose it to cut out a single short subarc, and prescribe zero jets throughout this additional disk. Its conjugate together with the original compact still has connected complement in the exterior. The distribution argument in §2 of the graph lemma applies with the two disks in place of one, since the test jets solve the equation near both. Thus first-jet approximation gives convergence of the real evaluations on a common neighborhood at the earlier access as well as at the later one. Equality of the two entire $I$ histories follows by independent complexification. The earlier $I$ tends to zero even at the entry, since the bounded density is supported on the shrinking segment. Thus at the later point $z$ the graph equation gives $C(z,W(z))=0$ in the limit for all such probes. The operator on the prescribed free edge in this limit is
\[
             f(V)\longmapsto f(V)+\int_b^V R_v(z-z_0,V-t)f(t)\,dt .
\]
It is invertible on holomorphic functions vanishing at $b$ by the ordered series on chords. Choose output $V-b$, impossible at $W(z)\in B^\circ$. This proves disjointness.

Use the initial simple physical portion, then a simple connector to a final radial tail in $\Omega$, erasing loops and cutting at the first intersection with the tail. The resulting path is simple and rectifiable, with final point $z_c\in L$ outside the preceding access. The initial exterior free slit can be followed by a chord from $b$ to $W_c$ inside $B$. These homotopies preserve the histories by simple connectivity and the free disk. Thus the path in the second coordinate from $W_c$ back to $w_0$ and then along the conjugated physical arm to $\bar z_c$ is a simple rectifiable arc. The first arm after the rim lies outside the true solid and the conjugated physical arm inside the changed rim.

Along this arc the limiting history and all trial $Z$ derivatives are continuous through the endpoints. To verify the only potentially improper integral, the edge $G$ in (3) along the conjugated physical path is given by the conjugate axis formula of [§2 of the rough chart](rough-angular-limit-chart.md). The integral involving a physical derivative converges by (1) and the primitive in the moving free coordinate from §1 of the free disk proof, on the conjugate leg as well. This convergence is uniform for compact sets of the independent trials and their derivatives. Thus the remaining integrals on the rectifiable arm have continuous bounded integrands. The mixed equation along the joining arc holds by continuation up to its endpoint in integral form.

Now integrate $\partial_Z\partial_VY_c=-pY_c$ successively along this arc from the constant zero fiber $\bar z_c$ to the other constant zero fiber $W_c$. All moments
\[
           \int_{\bar z_c}^{W_c}(W_c-t)^lY_c(Z,t)\,dt=0,\qquad l\ge0
\]
vanish. The Cauchy transform of this measure vanishes near infinity, hence off the arc since its complement is connected. A rectifiable arc has area zero, so the locally integrable transform is zero as a distribution. Applying $\bar\partial$ gives zero measure. This contradicts $\partial_V Y_c(z_c,W_c)=F_c(W_c)\ne0$. This is the two-fiber contradiction of [§5 of the rough chart](rough-angular-limit-chart.md), now obtained from the small-width regions.

Thus there is no accumulating sequence of distinct exceptional directions, proving the claim by compactness of the circle. The proof excludes neither an isolated direction nor an isolated pair at the direction specified in advance.

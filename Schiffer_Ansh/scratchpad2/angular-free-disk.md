# A possible accumulation of bad angles and the free disk

This is the first part of an argument about a fixed planar solid $D$ and a fixed positive frequency. Assume that distinct directions $d_j\to d_*$ have different matching rivals, with no restriction on the number of rival components. Here and below "different" means different from $D$. Use [exterior finiteness](../scratchpad/soft-angular-exceptional-rivals.md) to pass to contained rivals and a fixed changed component with analytic Jordan rim. Restore all the other true components. Use the limit material $L$, the physical disk $A$, free disk $B$, single-valued holomorphic $W$ on the simply connected physical region $\Omega$, and entrance point $a$ of [the graph lemma](angular-graph-without-holes.md).

For clarity, the selection of the initial access does not require component compactness. The uniform rim collar, compact avoidance, and §§1–3 of the [bounded-count proof](bounded-count-angular-finiteness.md) give a positive-measure family of finite stops in the exterior strip. Almost every such stop gives a simple rectifiable preterminal physical access to $z_b\in L$, with a simple free path ending at $w_b$ in the open exterior characteristic region. At that stop some angular value is nonzero by the distinguishing pole. We use no partition of the stopping paths by hit components.

## 1. Histories and genuine endpoints

Let $z=\Phi(\zeta)$ be a Riemann map of the disk onto $\Omega$ and use $W$ also for $W\circ\Phi$. For any fixed incidence let $T$ be the two real phases of the physical continuation on $\Omega$. In particular use $T$ without an incidence label for $d_*$. Write $U(z,V)$ for the two complexified phases on the free disk, and
\[
        F=U_V,\qquad r=F(z,W),\qquad p=k^2/4,\qquad
        H_j=\int_{\bar z}^{W}\frac{(W-t)^j}{j!}U(z,t)\,dt .
\]
Here $V$ is the independent second coordinate. In $H_j$ follow the conjugate physical access backwards to the rim and the free access forward. All such expressions start as germs near the rim, with specified paths. They satisfy the differential identities of [the rough characteristic lemma, §4](rough-characteristic-edge.md), now in the physical $z$ variable. In particular
\[
             T_z=-r W'+pH_0,\qquad F_z(z,V)=-p\int_W^V F(z,t)\,dt.       \tag{1}
\]
The two holomorphic histories of [the graph lemma, (2)](angular-graph-without-holes.md), with the two conjugate legs for real phases, are single valued on $\Omega$ by simple connectivity. They give the actual values at $d_j$ on any fixed compact connected set with a fixed compact access for all sufficiently late $j$.

We record estimates independent of the variation of $W$. On paths of bounded physical length, the norm of $F$ on $B$ is bounded by (1), and the change on a length $l$ is $O(l)$. The same holds for interior trial derivatives. For the first entire history, with $Z,Y$ fixed trials, integrate the endpoint term
\[
                      F(x,W(x))R(Z-x,Y-W(x))\,dW(x)
\]
using the primitive in $t$ of $F(x,t)R(Z-x,Y-t)$ on $B$. The derivative of this primitive at fixed $t$ is uniformly bounded by (1), on compact trial sets. Thus the change equals its endpoint difference plus $O(l)$. This also holds for the other leg and all trial derivatives. In particular for small lengths starting near a limiting state $(z_c,W_c,F_c,T_c)$,
\[
              T(z)=T_c-2\Re\int_{W_c}^{W(z)} F_c(t)\,dt+o(1),         \tag{2}
\]
uniformly as the initial state tends to that state and $l\to0$. This uses $R(0,Y-t)=1$ and the conjugate histories.

The same estimates hold for the fixed-trial physical history
\[
 \begin{split}
 Y_z^{\rm hist}(Z,V)={}&G(V)+\int_{w_0}^V R_v(Z-z_0,V-t)G(t)\,dt\\
 &+\int_{z_0}^{z}
 \left[R(Z-x,V-\bar x)T_x\,dx-R_v(Z-x,V-\bar x)T\,d\bar x\right],     \tag{3}
 \end{split}
\]
where $G(V)=U(z_0,V)$ denotes the native edge. The subscript on the left labels the physical endpoint. This is [the moving characteristic formula](rough-angular-limit-chart.md). To see the estimate directly, in the last integral write
$T_x=-F(x,W) W'+D_0(x)$, where $D_0$ is bounded on bounded-length paths by differentiating the entire histories in their trial variables with the endpoints fixed. This is also $pH_0$ by (1). Integrate the $dW$ term by the same primitive rule, allowing the smooth dependence on $x,\bar x$ of its kernel. The histories are bounded on compact trials, and continuous at the end of any finite-length path on which $W$ converges. The $H_j$ are bounded as well. For example from $\partial_V\partial_Z Y_z^{\rm hist}=-pY_z^{\rm hist}$ and $Y_z^{\rm hist}(Z,\bar z)=T(z)$,
\[
          \partial_Z^{j+1}Y_z^{\rm hist}(z,W)=(-p)^{j+1}H_j .
\]
All estimates are uniform for incidence in a compact parameter set.

Call a terminal access usable if it has finite physical length, endpoint in $L\cap A$, limiting $W$ in $B^\circ$ and a nonzero limiting value at some incidence. Then $T_c=0$ at this access. Indeed, if arbitrarily late $K_j$ hit the access including its endpoint, first hits tend to the end by compact avoidance. Continuity of the endpoint formulas and $d_j\to d_*$ give the assertion. Otherwise one late obstacle misses the closed access. Its own complexified fields give a local analytic zero curve through the limiting pair. The Puiseux extension and first-hit contradiction of [§4 of the bounded-count proof](bounded-count-angular-finiteness.md) apply. The free path in $B$ can always be shortened to a chord for the exterior edge, and the graph histories at a terminal parametrization extend by (1) and (2) of the graph lemma. This rules out the second alternative. The original access is usable.

We need also the following fact about terminal limits strictly inside $A\times B^\circ$. If the physical limit is not in $L$, the compact access is free for all sufficiently late obstacles. One of these then gives the local normalization just described. The arriving branch is finite over a small physical disk by Weierstrass preparation. A scalar vertical fiber cannot vanish identically by the incident growth with fixed free partner. Shrink the product so that its parameter values stay in $B^\circ$ and the physical disk misses $L$. The branch can be continued around the punctured disk. Single-valuedness in the graph lemma rules out ramification, so removability and maximality put the endpoint inside $\Omega$. This is impossible for an access terminating at its boundary. Thus any convergent terminal pair in these open disks has its physical endpoint in $L$.

## 2. The radial approach and the low values on it

Any usable access arriving at the boundary of $\Omega$ tends to a single point of the parameter circle. Otherwise its connected cluster set contains an arc, and radial lines over an interval intersect the path arbitrarily close to the circle, forcing the same physical radial limit on a set of positive measure. By Lindelöf both $\Phi$ and $W$ have the corresponding angular limits. The radius to this point has finite physical length by the [Gehring–Hayman inequality](https://smf.emath.fr/system/files/filepdf/AST_2001__270__R1_0.pdf#page=48) applied to geodesics from an interior point of the access to successive points of its tail, then passing to the limit on compact arcs. One may choose the Riemann map to start there. Equivalently join the original center to that point by a compact path before applying the inequality.

The limiting histories on the radius agree with the initial access. Use circular crosscuts centered at the prime end, of radii between $\rho$ and $2\rho$. Some have physical length $o(1)$ by Cauchy–Schwarz, since $\int_{\mathbb D}|\Phi'|^2<\infty$. They join the two approaches. At their intersections both $W$ values tend to the same interior limit, so §1 applies on the intervening arcs without requiring $W$ to stay close between them. Along the radius and on each fixed Stolz cone the histories have those same limits. Indeed bounded hyperbolic displacements near the edge cost $o(1)$ in physical length by the submean bound on $\Phi'$ and finite area. We refer to the final part of this radius as the central arc. Its $T$ values tend to zero.

At almost every disk angle the physical radius has finite length by Cauchy–Schwarz and finite area away from the center, and $\Phi,W$ have angular limits. On these radii the same estimates give the corresponding angular limits of the histories whenever $W$ ends in the open disk $B^\circ$. All local statements below use smaller free disks about the selected limit when interior derivatives are needed.

## 3. A planar obstruction to alternating signs

Fix a real linear projection $u$ of $T$. It is impossible to draw arbitrarily many disjoint simple paths from distinct points on the same side of the central arc, ordered along it, with the following properties for some **fixed** $H>0$:

* $|u|<H/2$ on the portion of the central arc containing the starts.
* On successively alternating paths with signs $\sigma=+1,-1,+1,\ldots$ one has $\sigma u>-H/2$ throughout and $\sigma u>H$ at the end.

The paths must avoid the central arc after the start. Only finite families, with compact images inside $\Omega$, are needed. Indeed transfer such a family and its central arc to one sufficiently late actual $K_j$ solution. In its bounded shell, the numbers of components of each set $\{\pm u_j>H/2\}$ attaining height $H$ are bounded by a fixed $N_0$, by the disk Green comparison in [§3 of the bounded-count proof](bounded-count-angular-finiteness.md). With more than $N_0^2$ consecutive positive-negative pairs, two have the same ordered pair of high components. A sufficiently thin closed tubular disk about the compact central arc is low and cuts each of the selected paths only in its initial transverse piece. The initial transverse pieces can be arranged by small perturbations preserving the strict inequalities. Connect the two positive exits by the remaining paths and their common positive component, and likewise the negative exits. These connections miss the tubular disk except at the exits and are disjoint from each other, by the inequalities. This is impossible for alternating exits along one side in the complementary spherical disk. This version does not require bounded or disjoint approaches all the way back to the physical rim.

## 4. First exit in a free-coordinate subdomain

Fix a usable endpoint over $\zeta=1$. Write $z_c,W_c,F_c$ for its limits and
\[
                     g(w)=-2\Re\int_{W_c}^w F_c(t)\,dt .
\]
No real nonzero linear projection of this harmonic vector is identically zero. At a finite-length access the operator transfer in (1) has an invertible limit by the direct and inverse Gronwall bounds. The starting state for each such phase was nonzero, since otherwise the graph identity would give a zero solution on a product chart, contradicting incident asymptotics. Thus its terminal state is nonzero. The proof applies to every real projection.

We describe the first-exit argument precisely. Choose a smooth Jordan domain $G\Subset B^\circ$ containing a given limiting start $w_s$, and an open target subarc of $\partial G$. Take starting parameters $\zeta_n\to1$ with $\Phi(\zeta_n)\to z_c$, $W(\zeta_n)\to w_s$, reached from the central arc by paths of physical length $o(1)$. The initial histories are those in (2), and the same estimate holds on any further paths of physical length $o(1)$. In the disk, or its upper half when specified, take the connected component of $W^{-1}(G)$ through the starting parameter. It is simply connected. On any simple loop in it the image of the interior stays in $G$ by the argument principle, and the ambient parameter region is simply connected. Take a Riemann map $\psi_n$ from the unit disk to this component with center $\zeta_n$.

On the new circle a fixed positive fraction of radii reach the target or encounter the original parameter boundary. To see this compose a harmonic bump on $G$, with values in $[0,1]$ and boundary support on the target, with $W\circ\psi_n$. Its mean tends to the positive value at $w_s$. Bounded analytic maps have radial limits almost everywhere. A limit inside the ambient parameter region must have its $W$ value on $\partial G$ by continuity and the inverse conformal map. For an upper-half restriction additionally count exits at the diameter.

The mean squared lengths of the radii under $\psi_n$ and under $\Phi\circ\psi_n$ tend to zero. Both maps are univalent into fixed bounded regions, with center values tending to boundary points. For the physical one the center limit is in $L$, outside the image. Thus each sequence converges locally uniformly to its limiting constant by normality and Hurwitz. On $[0,1-\epsilon]$ use convergence of derivatives, and on the remaining radii Cauchy–Schwarz bounds the mean square by $C\epsilon$ times the uniform area bound. In particular we may discard sets of measure tending to zero so both lengths are $o(1)$ on the retained rays. Exits at the original circle then have physical limit near $z_c$, with $W$ in $\overline G$. Almost all such exits are on $L$ by §1. Where the value at a test incidence stays nonzero they are usable and $T$ has limit zero.

Here and below all length statements concern the conformal images of radial paths, not the smoothness of their limiting boundary. For any original-circle null set the $\psi_n$ exits into that set have measure zero, by Poisson domination of open covers of arbitrarily small measure viewed from each fixed $\zeta_n$. At an original angle with existing angular limits, the corresponding limits on an arriving path agree by Lindelöf if they exist. For the history limits one can also join the two approaches by short physical crosscuts as in §2, since both have finite physical length.

### A positive-measure set of genuine endpoints

There is a positive-measure subset on the original circle of usable radial endpoints near the state at 1. We can require their $z,W,F$ and test values to lie in any prescribed open neighborhoods of the limiting state, using finitely many test incidences. Choose a real projection $u$ of $T$. Its frozen harmonic function has a nonzero leading homogeneous term at $W_c$. Choose arbitrarily small domains $G_+,G_-$ as above containing $W_c$ and target arcs on which the corresponding signed frozen value exceeds $2H$ for a fixed $H>0$, with signed value greater than $-H/4$ throughout the respective closure. To construct them follow a positive or negative maximum ray of the leading term, thicken it slightly and smooth its ends. Choose both domains small enough that the nonzero test incidence at the original stop remains nonzero throughout, by (2) for that incidence.

Suppose the asserted set has measure zero. Use upper-half starting points $\zeta_n=1-\rho_n+i C\rho_n$, $\rho_n\downarrow0$. Connect them to $1-\rho_n$ by straight segments. For fixed $C$ these segments are in a fixed Stolz angle, have physical length $o(1)$ and their values tend uniformly to zero at $d_*$. The harmonic measure of the diameter in the first-exit domain is at most $2\arctan(1/C)/\pi$ by comparison with the quadrant $\Re\zeta<1$, $\Im\zeta>0$. Choose $C$ large enough to cost less than half the smaller of the two harmonic bump values at $W_c$. By the supposed nullity, the remaining short original-circle exits are negligible, since they are usable with all selected states sufficiently close. Thus for either prescribed sign one can reach a target along a short path that stays strictly above the opposite signed threshold of §3. Stop just before the target if needed. Both parameter and physical paths are arbitrarily small in diameter.

Choose successively alternating signs at successively smaller scales so each new path lies in a cap missing the previous compact paths, and the attachments on the central arc occur in order. The short starting segments lie on the upper side, and the later paths stay on that side. Erase loops and use polygonal approximations within the open strict inequalities to obtain simple disjoint paths. This contradicts §3, proving the positive-measure assertion.

### Short excursions away from zero directions

We use a second form of the argument. Suppose that paths starting ever farther down the central arc, with physical lengths tending to zero, reach $W$ values tending to $w_s\ne W_c$. Suppose they stay in a small free neighborhood where the test incidence stays nonzero and $|u|<H/4$ along the paths, for the threshold and projection to be chosen. Suppose also that two domains $G_\pm$ containing $w_s$ can be chosen with the following properties:

* Both closures avoid the **vector** zero set of $g$ and stay in the test neighborhood.
* They have the signed inequalities and targets just used.

This is impossible. The approaching paths shrink to the same prime end in the parameter disk. Otherwise connected paths with $\Phi$ tending uniformly to $z_c$ would cross radial lines near the circle on an interval of angles, violating boundary uniqueness. Take their tails after the last central-arc intersection, and retain one side after selection. Apply the first-exit argument in the whole parameter disk. Short original-circle exits are impossible almost everywhere since the limiting $T$ must vanish, whereas (2) and the separation of $\overline G_\pm$ from the vector zeros bound it away from zero. The new paths miss the central arc near its end by separation from $W_c$. They thus stay on the chosen side of it in the small cap. Alternating signs on successively smaller disjoint caps again contradict §3.

Here is the elementary choice of domains needed later. If the real rank of $F_c(W_c)$ as a complex two-vector is two, the zero of $g$ is isolated by the real inverse function theorem. Take first exits of $|W-W_c|=\epsilon$ on any proposed short excursions to that radius, then select a limiting $w_s$. In a punctured neighborhood one can connect that point to either signed maximum direction on the same circle and then outward to radius $C_1\epsilon$ on that ray. For fixed large $C_1$ and sufficiently small $\epsilon$ the signed target can be made larger than eight times the maximum absolute projected value for $|W-W_c|\le\epsilon$. Thicken and smooth these paths without touching the zero. It follows that for each sufficiently small tolerance there is a fixed positive length and a final central segment such that every path of smaller physical length starting there stays within the tolerance of $W_c$.

If the real rank is one and $r_1=F_{c,1}(W_c)\ne0$, rotate real phase coordinates so the first scalar has a simple harmonic zero and the second has leading order $l\ge2$. No projected phase is identically zero. In each half of a small disk cut out by the simple first zero there are rays of both signs for the second phase since its leading harmonic polynomial has adjacent zeros separated by $\pi/l$. More explicitly straighten the simple first zero by its holomorphic primitive as a local coordinate. On each side the second phase is harmonic in that coordinate. Its values on the straight diameter either vanish identically or are nonzero away from the center after shrinking. Thus in each component of the complement of the vector zeros, a nonzero point at radius $\epsilon$ can be joined to both signs along an arc of that circle followed by an outward ray. The same factor $C_1$ comparison uses $\epsilon^l$ instead of $\epsilon$. If the first and second zeros share no arc, the punctured disk is available. Consequently short excursions to any small fixed radius, stopped at first hit, can have limiting values only on a common frozen zero arc. One can use this straightened coordinate to measure every radius in the rank-one argument.

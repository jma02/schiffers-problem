# Doubling on disks that can contain sound-soft material

Fix $k>0$, $0<R<L$ and $0<\eta<1$. In the plane let $D\subset B_R$ range over closed sound-soft solids with $C^2$ boundaries and connected exterior. They may have any finite number of components. Let $h$ solve
$$
    \Delta h=0\quad\text{in }B_L\setminus D,\qquad
          h=0\text{ on }D,\qquad h=1\text{ on }\partial B_L.
$$
Use zero extensions on $D$ throughout. Write $U_j$ for the total fields of a fixed finite list of distinct incident plane waves $e^{ikd_j\cdot x}$, and put $u=\sum_j c_j U_j$ with $\sum_j|c_j|^2=1$.

**Theorem 1.** There are $C<\infty$, $r_0>0$ depending only on the displayed fixed data and the list of directions such that for $x\in\overline B_R$ with $h(x)\ge\eta$,
$$
 \begin{aligned}
    \sup_{B_{2r}(x)}|u|&\le C\sup_{B_r(x)}|u|
                                      &&(0<r\le r_0),\\
       C^{-1}&\le\sup_{B_{r_0}(x)}|u|\le C .                       \tag{1}
 \end{aligned}
$$
Both disks can contain material. No curve of fixed clearance is assumed. Opposite directions are allowed. In particular, for some $P,C'>0$ the supremum on each $B_r(x)$ in (1) is at least $C' r^P$ by iteration. For a single direction the constants are independent of it by rotation.

The same assertions hold for real fields $v=\Re u$ on any fixed real subspace of the coefficients on which $c\mapsto\Re\sum c_j e^{ikd_j\cdot x}$ is injective. We will use the following sequential form as well. For a sequence of real total-field combinations, assume smooth convergence on compact parts of $|x|>R$ to a nonzero solution. For a sequence of real fields the bounds on the modulus hold uniformly on that sequence, with constants allowed to depend on the sequence. In this formulation we require the fields to be nontrivial, discarding any zero initial terms. No bound for them near the obstacles is assumed.

For the application to (1), the [uniform exterior estimate](unrestricted-planar-enclosure.md), Theorem 2, and [doubling in fluid disks](planar-doubling-along-fluid-paths.md) give subsequential smooth convergence outside $\overline B_R$. Indeed start on a distant annulus, propagate bounds along finite disk chains in $|x|>R$, and apply interior estimates. The scattered limits decay by the same exterior estimate. For real combinations as above, take a limit of the unit coefficient vectors. Its real incident sum is nonzero and cannot decay, by averaging on rays separating all distinct signed frequencies.

For complex combinations, in a putative failure of the doubling or upper bound take a constant phase giving at least half the modulus at nearly maximizing points after extraction. The phase can also be chosen to give a nonzero real incident limit. The exceptional phases for that condition form at most two points since the limiting complex incident sum is nonzero. For a failure of the lower bound just use the latter condition. Thus the real sequential result suffices. We prove it below.

## 1. The large components of a real field

Fix a disk $B_*$ strictly containing $\overline B_L$ on whose boundary the limiting exterior solution is nonconstant. Such a circle exists by varying the center slightly near a distant circle through a point of nonzero gradient. The traces of the real fields $v_n$ have uniformly bounded numbers of critical points there for large $n$, by analyticity of the limiting trace, smooth convergence and Rolle's theorem near each zero of its derivative.

For a positive level $t$, take the connected components of
$$
                    \{|v_n|\ge t\}\cap\overline B_*
$$
on which $\max |v_n|\ge 10t$. Call these components large at $t$. We use levels regular for both signs in the interior and on the circle. Arbitrarily small changes of the level suffice by Sard's theorem, since at a nonzero level we are off the material. In particular the components are compact with piecewise smooth boundary. There is a bound $N$, uniform in $t,n$, for their number and a uniform positive lower bound $d$ for the diameters of those meeting a fixed small neighborhood of $\overline B_L$.

Indeed the components meeting the boundary use distinct trace intervals. For a component confined inside, change sign if necessary, let $M=\max v_n/t\ge10$ there and extend $(v_n/t-1)$ on that component by zero. Its distributional Laplacian is at least $-k^2M$ by the sign at the boundary. The disk mean inequality at a maximum with radius $1/k$ gives
$$
               M-1\le Mk^2|\text{component}|/\pi+M/8.
$$
This proves both bounds for interior components. For the diameter assertion on the boundary only components coming into a fixed neighborhood of $\overline B_L$ matter, and these have diameter at least the distance of that neighborhood from $\partial B_*$. In what follows the diameter assertion is used only there.

We use this count also after translating coordinates and rescaling space by factors $s_n$ bounded above, with physical position $x_n+s_n X$. In the new coordinates the equation has wavenumber $s_n k$ bounded above, the count stays the same, and the required diameters stay bounded below. Multiplying $v_n$ by any nonzero real constant simply changes the levels.

## 2. Two different signs must be accessible

Use physical or rescaled coordinates as just described, and write $v$ for a real field, $\kappa$ for the current wavenumber, and $h$ for the corresponding harmonic function. Fix $0<\tau<1$. Work on a ball $B_\rho(y)$ in the region of the harmonic equation off the material, with $\rho$ small compared with $d$ and $1/\sup\kappa$. Suppose that
$$
                h(y)\ge\tau,\qquad |v(y)|\le\tau t/4 .
$$
If a large component at level $t$ lies sufficiently close to $y$, we claim that one large component of **each** sign can be reached from $y$ inside the ball without crossing any other large component. The required closeness depends only on the fixed bounds, $\rho,\tau$.

In fact, let $O$ be the component containing $y$ of the open ball with the material and all large components removed. On $O$, $|v|\le10t$. Suppose that only positive large components, if any, meet its boundary inside the ball. In $O$ put $w=(h-v/t)_+$ and extend by zero elsewhere in the ball. Then
$$
         0\le w\le11,\qquad w(y)\ge3\tau/4,\qquad
                         \Delta w\ge-10\kappa^2.                    \tag{2}
$$
The extension is continuous because $h\le1$ and $v=t$ on positive large boundaries facing $O$, and both fields are zero on material. The inequality follows by convex truncation, first cutting off at a positive height so the extension has no boundary term, then decreasing the height to zero. The negative-only case uses $-v$.

Testing (2) against $\chi^2 w$ with a cutoff on $B_\rho(y)$ equal to one on the half ball gives
$$
                 \int_{B_{\rho/2}(y)}|\nabla w|^2\le C(1+\kappa^2\rho^2).
$$
If a large component comes within distance $\delta<\rho/2$ of $y$, it meets every circle centered at $y$ of radius in $(\delta,\rho/2)$, by connectedness and the diameter bound. Thus $w$ has a zero on each circle. Integration in polar coordinates shows that some such circle has
$$
              \max w\le C(1+\kappa\rho)/\sqrt{\log(\rho/(2\delta))}.
$$
Indeed use the one-dimensional derivative bound from a zero and integrate the squared angular derivatives with weight $dr/r$. The mean inequality for $w+(10\kappa^2/4)|X-y|^2$ now contradicts (2) by first taking $\rho$ small in terms of $\tau$ and then $\delta$ small. Hence both signs meet the boundary of $O$ inside the ball. They can be joined to $y$ by paths in $O$ except for the endpoints. For example at such a boundary point use a short transverse segment at the regular level, and join its inner end to $y$ in $O$.

## 3. A planar counting argument on concentric circles

Suppose we have $m=2N^2+1$ concentric circles with radii in a fixed positive compact interval and pairwise separation bounded below. On each circle let $h\ge\tau$ everywhere. Assume the circles and a small fixed neighborhood of them lie in the region where Section 2 applies. Suppose one fixed open disk $B$ meets them all across a common radial segment, with a fixed margin. More precisely a segment of one ray joining the circles has a fixed neighborhood in $B$. If $|v|\le1$ in $B$, there is a **uniform upper bound on the least of the $m$ circle maxima of $|v|$**.

Suppose otherwise. Pass to a sequence for which all $m$ maxima tend to infinity. Traverse each circle from the segment in the same angular sense. For every level $t$ with $\tau t/4>1$ and $10t$ below all the maxima, mark the arc between the first hits of $\tau t/4$ and $10t$ by $|v|$. For levels increasing by factors greater than $40/\tau$ these arcs are disjoint on each circle. Use arbitrarily many such regular levels as the least maximum tends to infinity. The sum of all marked lengths over the levels and circles is bounded by the total circumference, so at some common level the marked lengths all tend to zero.

At that level let $y_i$ be the first mark on circle $i$. Each $y_i$ stays a fixed distance from the common starting segment because $|v|\le1$ in its neighborhood. Choose $\rho$ in Section 2 also so small that the balls about the $y_i$ are disjoint, miss the segment and miss every other circle. The second mark belongs to a large component. By Section 2 there are paths from each $y_i$ to both a positive and a negative large component within its own ball, avoiding all large components until their ends. The prefix from the common segment to $y_i$ also avoids all large components by the first-mark condition.

There are at most $N^2$ ordered pairs of these components, so three of the marks use the same pair. This is impossible in the plane. Indeed the common segment and the two large components are three disjoint connected sets. Each of three disjoint connected sets formed by a prefix and the two paths in its ball joins all three of the former sets, meeting them only at endpoints. This gives the complete bipartite graph $K_{3,3}$ as a minor of a planar graph. To spell out the finite graph step, take simple polygonal connections in the open sets, with short terminal segments at the regular level curves. The finitely many endpoints in each large component can be joined in that component using its connected interior with short final segments. The starting segment joins the other three ends. Subdivide at intersections within each connecting set and contract connected pieces, leaving a short edge at each of the nine contacts. The three prefixes and their respective pairs of paths need not be simple trees initially. Only their mutual disjointness away from the three target sets matters. Planar graphs remain planar under contraction, whereas a simple bipartite planar graph on six vertices has at most eight edges. This contradiction proves the bound.

On a disk of sufficiently small radius, say $\kappa r<1/2$, a bound on its circle gives at most twice that bound inside, by comparison with a multiple of $\cos(\kappa(X_1-X_{0,1}))$ for center $X_0$. This works with all the material in the disk by the Dirichlet condition. We can therefore carry bounds into a whole disk, even though we have bounded only the least circle maximum.

## 4. Finding the circles with one harmonic function

We give the compactness details for using Section 3. In physical coordinates
$$
       0\le h\le1,\qquad \int|\nabla h|^2\le 2\pi/\log(L/R) .        \tag{3}
$$
The integral is on $B_L$. Compare with the radial harmonic function on $R<|x|<L$ extended by zero inside $B_R$. The energy in two dimensions is unchanged by translations and rescaling. From any point with $h\ge\eta$ there is a path on which $h>\eta/2$ to any prescribed point of the exterior annulus sufficiently near $|x|=L$. Indeed each component of $\{h>\eta/2\}$ reaches the outer circle by the maximum principle, and the radial comparison just used gives a common connected outer collar in that set.

In the coordinates under consideration let $P_n$ be compact connected paths with $h_n\ge\eta/2$, lying in a fixed compact set with a positive margin to the outer boundary of the harmonic problem. Suppose the diameters are bounded below. Pass to a Hausdorff limit $P$, compact and connected. Fix $p\in P$. For sufficiently small fixed $b>0$ and every $0<a<b$, the circles about $p$ of all radii in $[a,b]$ intersect $P_n$ for all large $n$. The upper radius can be chosen uniformly small compared with the diameter and the margin. We also take $b$ small enough for the preceding disk comparison.

Take $\tau=\eta/4$. Call a radius good if $h_n\ge\tau$ on that entire circle. On each bad circle the oscillation is at least $\eta/4$. Since the squared oscillation is bounded by $2\pi$ times the integral of $|\partial_\theta h_n|^2$ in angle, (3) bounds the logarithmic length $\int_{\rm bad} dr/r$ by a fixed number. Hence for $a$ sufficiently small, fixed independently of $n$, the indicators of the good radii in $[a,b]$ have integrals bounded below. After extraction the good-radius measures (indicator times $dr$) have a nonzero weak limit dominated by $dr$. We may take limits simultaneously for a countable dense set of centers $p\in P$.

For each such center choose a radius $r_p$ in the support of its limiting measure with positive measure in every right neighborhood. This excludes at most the right endpoint of the support and endpoints of complementary intervals, a null set. The disks $B_{r_p}(p)$ cover $P$ since $r_p\ge a$. Take a finite subcover. Discard any disk contained in another selected disk, keeping one representative in case of equality. The intersection graph of the remaining disks is connected by connectedness of $P$ and the fact that each disk meets $P$. Boundaries of intersecting disks now cross transversely.

Here is the propagation rule. If the real fields are uniformly bounded on a fixed open disk meeting the circle of radius $r_p$, they are uniformly bounded on $B_{r_p}(p)$. Divide by a fixed bound at least one. Take a short radial segment through a point of the circle inside the known disk. Immediately to the right of $r_p$ in the corresponding radius interval we can choose $m$ disjoint subintervals with positive limiting good-radius measure and positive pairwise separation, since the measure has no atoms. Each provides a good circle for all large $n$. All these circles have the required starting segment with a fixed margin. Section 3 gives a bounded circle of radius greater than $r_p$, hence the bound in the disk. This proves the rule. Using it across successive intersections carries bounds along the entire finite cover.

The same argument carries bounds **relative to a positive number depending on $n$**, by dividing the fields by that number at the outset. In particular if they tend uniformly to zero on the starting disk they tend uniformly to zero on the reached disks. The level count is unchanged by this division. All extractions here may be made inside a proposed sequence of failures.

## 5. The two estimates

First fix any small physical starting radius $s>0$. Take a sequence $x_n\in\overline B_R$ with $h_n(x_n)\ge\eta$ and extract so that $x_n\to x$. Choose an open disk in the common outer collar on which the real exterior limit is nonzero and let $q$ be its center. Use paths from $x_n$ to $q$, stopping at the first reach of the radius of $q$ and then following that circle. This keeps a fixed margin to the outer boundary. Their limiting continuum contains $x,q$. Take the upper cover radius $b$ small enough that every selected disk containing $q$ is inside the chosen exterior disk, and every one containing $x$ is eventually inside $B_s(x_n)$.

The suprema on $B_s(x_n)$ cannot tend to zero. Otherwise propagation from the disk containing $x$ to the one containing $q$ contradicts the nonzero exterior limit. Conversely the exterior bound propagates from $q$ to a neighborhood of $x$. This gives a uniform upper bound on some fixed-radius disk around the moving $x_n$ along the extracted sequence. If there were no uniform choice of a small upper-bound radius for the original family, we could take a sequence of radii tending to zero on which the suprema tend to infinity, contradicting this conclusion.

To prove the doubling estimate it remains to exclude a sequence with $r_n\downarrow0$ on which the ratio in (1) tends to infinity. In coordinates $X=(x-x_n)/r_n$, divide the real field by its supremum in modulus on the unit disk, which is positive by continuation and $h_n(x_n)>0$. Denote this normalized field again by $v_n$. We have $\sup_{B_1}|v_n|=1$ and $\sup_{B_2}|v_n|\to\infty$.

Choose a fixed $A>4$ so large that the logarithmic length of $[3,A]$ exceeds the bad-radius bound in Section 4 by at least one. Follow the high-$h_n$ path from zero to its first reach of radius $A+1$ in the scaled coordinates. It exists for all large $n$. These paths stay in a fixed compact set in the scaled plane with room to spare. Take a limit $P$. Apply the good-radius argument also at the origin on $[3,A]$, since the paths hit all these circles. Choose one limiting radius $r_*$ with the same right-neighborhood property. The disk comparison applies even up to $A+1$ for large $n$ since the scaled wavenumber is $r_n k$.

Use the finite cover of $P$ with upper radius $b<1/4$. The disk containing zero lies in $B_1$, so the normalized fields are uniformly bounded on every disk in the cover by Section 4. The circle of radius $r_*$ about zero meets $P$ and hence one of these open disks. The same propagation rule at the origin bounds the fields on $B_{r_*}$, contradicting the divergent supremum on $B_2$. This proves (1). $\square$

**What worked.** A single high value of the harmonic function supplies many whole circles of positive values by the two-dimensional energy bound. If the wave grew arbitrarily much on every circle, the two signs of the large regions would have to be joined in a way forbidden by planar separation. No estimates of the clearance along those circles are required.

**Limits.** The result is qualitative. No rate is obtained as $\eta\downarrow0$, and it allows configurations in which the harmonic function itself tends to zero in a chamber. It leaves uniqueness for an arbitrary pair undecided. The [checks](check_perforated_doubling.py) test the level selection, the counting step and the circle energy estimates independently of the compactness proof.

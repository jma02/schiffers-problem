# A fixed algebraic crescent forces a rival to follow a long curved arc

In the planar sound-soft problem consider one traveling plane wave, at any \(k>0\) and in any direction. The true solid \(W\) is the filled Jordan domain with exterior chart
\[
       f(t)=t-\frac{b}{t-a},\qquad a=\frac34,\qquad b=\left(\frac{33}{50}\right)^2.
\]
If an equal-data rival is properly contained in \(W\), one of its connected material components contains both \(p_\pm=3/4\pm(33/25)i\). Every polygonal path in \(W\) between these points uses at least ten line segments. Thus every such rival has a component which requires at least ten convex pieces, or at least five star-shaped pieces, to cover by pieces contained in the component. The number of other material components can be arbitrary and finite. The Hausdorff distance of \(W\) to **every** convex compact set exceeds \(0.5719\) in the stated units. All coordinates and bounds below concern this fixed unmodified wall.

## Experiment 1. A two-sheet test for the material itself

More generally let \(0<a<1,\ 0<b<1-a^2\). The two parameters mapping to a finite physical point are exchanged by the Möbius involution \(I(t)=a-b/(t-a)\). It maps the closed exterior parameter disk into the disk of centre \(a(1-h)\) and radius \(h=b/(1-a^2)<1\), strictly inside the unit circle. This follows by inverting \(|t|\ge1\) about \(a\). Consequently \(f\) is regular and one-to-one on the closed unit exterior, including its simple pole at infinity. Its exterior maps onto the exterior of a regular analytic Jordan wall. At all points of the open solid both inverse roots lie inside the unit disk. The critical parameters are \(a\pm i\sqrt b\), with absolute value \(\sqrt{a^2+b}<1\). The two critical values \(p_\pm=a\pm2i\sqrt b\) lie strictly inside the solid since they exhaust the two available roots. The physical wall has real algebraic degree at most four, by eliminating \(t\) from the two quadratic equations for \(z=f(t)\) and \(w=f(1/t)\).

Let \(K\) be a strictly buried matching rival, a finite union of disjoint filled \(C^2\) Jordan solids with connected exterior. Suppose one branch value is free. In the connected punctured region \(W^\circ\setminus K\), a small circle around it has odd branch parity. If both branch values are in different components, a smooth exterior parallel to one component has the same parity. In either case connect this loop through the free open region to a regular point of the rim and retrace the connection after one turn. For the parallel collar choose its thickness below the positive distances to the other components, the other critical value and the true rim. Perturb the itinerary to avoid the ordinary value \(f(0)=b/a\) and the critical values themselves. The real physical path in \(z\) switches the two roots of the quadratic polynomial \(t^2-(a+z)t+az-b\). The lifted path starts at the unit root and returns to the same physical rim point on the other, strictly interior root. Apart from the initial endpoint both conjugate characteristics \(w=f(1/t)\) and their physical counterparts \(\bar w\) are in the respective open conjugate exterior and open exterior of \(W\). At the intermediate rim return it is the *interior* root that is used. The lollipop passes through the true wall only at its based ends.

From that second root continue along the exterior physical \(z\)-plane and then out a ray to infinity. The companion inverse \(I(f_{\rm ext}^{-1}(z))\) exists on the entire true exterior and remains strictly inside the unit disk, tending to \(a\ne0\) as \(z\) tends to infinity. Avoid \(f(0)\) on the exterior route also. The second characteristic tends to \(f(1/a)\), a fixed exterior point. The native rival total field analytically continued on this path vanishes on the graph of the wall. Indeed at the starting point Rellich and exterior equality give its zero wall germ, and its usual outgoing boundary layer can be continued on the graph whenever \(z\notin K,\ w\notin\bar K\). These conditions hold along the whole itinerary. For a source \(y\in\partial K\) put \(P=(z-y)(w-\bar y)\). On the final fixed ray \(P=O(|z|)\), and the branches of \(\log P\) have bounded imaginary parts uniformly in the fixed boundary source. This follows from positive clearance on the compact initial itinerary and from the linear first factor and convergent nonzero second factor along the ray. The entire Bessel and logarithmic expansions of the outgoing Hankel kernel therefore give a uniform bound \(C(1+|z|)^C\exp(C\sqrt{|z|})\) for the continued scattered layer. In contrast, the plane factor is \(\exp(ik(\bar d z+d w)/2)\) with \(|d|=1\); choose the final ray in the strict growth half-plane for its \(z\) coefficient. The two terms cannot sum to zero along that ray. This is the [simple-pole radiation estimate](pole-box-branch-capacity.md), now on an explicit global sheet. Therefore both branch values belong to one connected component \(K_*\).

For a properly contained smooth competitor with boundary contact use the planar same-side contact result: a point on both walls is exposed to the true exterior and identifies the whole connected Jordan component, leaving no room for a different contained solid. Thus the strict-burial proof covers all proper contained comparisons. [Planar contact argument](../scratchpad/contact-audit.md)

The bound has a capacity interpretation. Connected \(K_*\) has diameter at least \(4\sqrt b\), one-dimensional Hausdorff content at least \(4\sqrt b\) (diameter convention), and logarithmic capacity at least \(\sqrt b\) by the diameter inequality for planar continua. For the fixed host the three bounds are \(2.64,2.64,0.66\).

**What worked.** The only two inverse roots are explicitly exchanged, so separating the two branch values in the physical material exposes the pole sheet along a complete path to infinity. **Limit of the test.** A continuum joining the values can block this continuation. A protruding rival can also block the reciprocal path, so the argument concerns contained rivals.

## Experiment 2. The fixed wall forces at least ten segments

Suppose \(m=h-a(1-h)>0\). Every inverse root of every \(z\in W\) has \(m\le |t|\le1\). For the lower bound, a point inside \(I(\{|t|>1\})\) has exterior companion and maps to the true exterior. This open disk contains \(\{|t|<m\}\). The upper bound for closed \(W\) follows by the exterior homeomorphism and continuity. From the product of the two roots we obtain an annulus containing the entire solid,
\[
             m^2/a\ \le |z-o|\le 1/a,\qquad o=b/a.
\]
The only real points on the rim occur at \(t=\pm1\), since \(\Im f(e^{i\theta})=\sin\theta(1+b/|e^{i\theta}-a|^2)\). The real section of \(W\) is therefore the interval with endpoints \(-1+b/(1+a)\) and \(1-b/(1-a)\).

For the fixed host, \(m=0.9924,\ o=0.5808\) and the real section lies in \((-.752,-.742)\). From \(o\) the upper marker has vector \((.1692,1.32)\), with the lower marker its reflection. Every path between the markers meets the real section on the negative ray from \(o\). The total angular variation of such a path about \(o\) is at least
\[
      \pi+2\arctan(.1692/1.32)>\pi+.2.
\]
The inequality follows for example by integrating \(1/(1+s^2)\) on \([0,.12]\).

If a straight segment stays in a concentric annulus with radii \(r,R>0\), its angular variation is at most \(2\arccos(r/R)\). Its angle is less than \(\pi\), and its intersection with the bisector of the endpoint directions has radius at most \(R\cos(\Delta\theta/2)\), by the chord equation. For the fixed annulus a segment changes angle by less than \(0.36\), since \(\cos(.18)\le1-.18^2/2+.18^4/24<m^2\). Nine segments give less than \(3.24\), below the required \(\pi+.2\). This proves the ten-segment assertion. A connected union of \(n\) closed convex pieces has a chain of intersecting pieces from the first marker to the second and hence a path of at most \(n\) segments. For closed star-shaped pieces the same chain gives at most \(2n\) segments. This proves the stated exclusions, including unions with extra disconnected components.

The upper and lower markers lie in the true solid, but their midpoint \(a\) lies in a definite free ball. The annulus proves \(\operatorname{dist}(a,W)\ge m^2/a-|a-o|=1.14394368\). Any convex compact set at Hausdorff distance \(\delta\) from \(W\) contains a midpoint within \(\delta\) of \(a\) and itself lies within \(\delta\) of \(W\). Hence \(\delta\ge1.14394368/2>0.5719\). The same estimate applies to \(K_*\) in place of \(W\).

**What worked.** The root product puts the complete material in a thin round annulus while the real-axis section forces any connected bridge around its long side. **Limit of the estimate.** It excludes rivals of specified geometric complexity at all frequencies. It gives no upper bound on the complexity of an arbitrary smooth solid.

## Experiment 3. Fixed degree suffices for any prescribed number of convex pieces

For an integer \(N\ge1\) keep \(a=3/4\) and use the explicit coefficient \(b=(7/16)(1-1/(8N^2))\). The real section is strictly to the left of \(o\); indeed its right endpoint is \(-3/4+7/(32N^2)<0\). The two branch markers are strictly to its right since \(a>b/a\). Consequently every bridge sweeps total angle greater than \(\pi\). Now \(m=1-7/(32N^2)\), so \(m^2>1-1/N^2\ge\cos(\pi/(2N))\). The last inequality follows by concavity of sine on \([0,\pi/4]\), applied to \(1-\cos(\pi/(2N))=2\sin^2(\pi/(4N))\). Each straight segment sweeps less than \(\pi/N\). Thus at least \(N+1\) segments are needed, and every matching contained rival has some material component which cannot be made from \(N\) convex pieces. Choosing \(2N\) in place of \(N\) excludes \(N\) star-shaped pieces.

The previous [nearby analytic nonconvex construction](analytic-host-buried-competitors.md) places a growing number of small poles on a chosen concave arc. Here the number of finite poles stays one and the wall degree stays at most four for all \(N\). The [finite Laurent critical hull](../scratchpad/laurent-critical-hull-all-rivals.md) handles protrusions for its own chart class; the present exterior map instead has a displaced pole, an infinite Laurent tail, and a macroscopic concavity. The [bounded-degree near-ellipse result](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/bounded-degree-hausdorff-near-ellipses.md) uses closeness to an ellipse.

**What worked.** Letting the branch bridge approach a circular arc increases the required number of segments while preserving degree. The threshold is explicit for each \(N\). **Limit of this family.** The width of the crescent decreases with \(N\). The assertion for arbitrary \(N\) chooses its own fixed host before the measurement.

## Experiment 4. Spatial resolution for completely unrestricted buried material

For the fixed crescent, **every** properly contained matching rival, irrespective of geometric complexity, has one component satisfying \(d_H(K_*,W)<0.0203\). In the family from Experiment 3 this bound is \(3/(4N^2)\). Both statements hold simultaneously over all single traveling waves.

Use the argument about \(o\) with the positive real ray removed. That ray misses \(W\) since its real section is on the negative side of \(o\). Write \(\phi=\arg(p_+-o)\in(0,\pi/2)\). The connected set \(K_*\) meets every ray with argument between \(\phi\) and \(2\pi-\phi\), so on these rays its Hausdorff miss distance from \(W\) is at most the radial width \((1-m^2)/a\). It remains to bound the angular extension of \(W\) past the tips.

Let \(A=a^2+b\), \(t_j=x_j e^{i\theta_j}\), \(m\le x_j\le1\). The root product and sum give \(az-b=t_1t_2=\rho e^{i\theta}\) and \(z+a=t_1+t_2\). With \(\theta\in[0,2\pi]\), taking the real part of \(e^{-i\theta/2}(z+a)\) and using \(|t_1+t_2|\le x_1+x_2\) gives
\[
 \left|\cos(\theta/2)\right|\le {a(x_1+x_2)\over A+x_1x_2},
 \qquad \cos(\phi/2)=a/\sqrt A .
\]
The second identity follows from \(a(p_+-o)=(a+i\sqrt b)^2\). The rational bound on the right achieves its maximum on the square \([m,1]^2\) at a corner, since it is fractional linear in each variable with positive denominator. For the fixed coefficients all four corner values are below \(0.75072\) by rational cross-multiplication, while \(a/\sqrt A>0.75071\) by squaring. Since \(|(\arccos)'|<2\) on this range, the angular distance past either marker is less than \(0.00004\). Project any such ray to its nearest marker ray and use the outer radius \(1/a\). The total miss distance is at most
\[
                 (1-m^2)/a+0.00004/a < 0.0203 .
\]

For the family write \(\epsilon=1-h=1/(8N^2)\). Here \(m=1-(7/4)\epsilon\), \(A=1-(7/16)\epsilon\), with \(m>.78\), \(A>.945\) and \(\sqrt A>.97\). Since \(m<\sqrt A<1\), the exact factorization
\[
 {a(x+y)\over A+xy}-{a\over\sqrt A}
       =-{a(x-\sqrt A)(y-\sqrt A)\over\sqrt A(A+xy)}
\]
bounds the excess by \(1.54\epsilon^2\). Indeed \(a(7/4)^2/[.97(.945+.78^2)]<1.54\). The two half-angle cosines are bounded by \(a/.97+1.54/64<.80\), so the arccosine derivative again has absolute value below two. The angular excess is at most \(6.16\epsilon^2\), and the miss distance is bounded by
\[
       (1-m^2)/a+6.16\epsilon^2/a
           <(14/3)\epsilon+(6.16/.75)\epsilon^2
           <6\epsilon={3\over4N^2}.
\]

The [standalone Python checker](off_center_joukowski_check.py) verifies all decimal margins by exact rational comparisons. It reports \(0.57197184\) for the convex Hausdorff lower bound and an unrestricted-component miss distance below \(0.020243\).

**What worked.** Connectedness and the two branch values force one component to run along the full long arc. The root sum controls the only possible loss near the angular endpoints. **Limit of the resolution.** The Hausdorff bound detects even very thin rival material along the arc. It supplies neither an area bound for that material nor equality of the two walls.

## Experiment 5. A frequency range and the outer comparison

The same explicit annulus gives a simpler spectral observation for arbitrary contained rivals. Its inner radius \(r=m^2/a>1\) and width \(w=(1-m^2)/a<0.0202\) imply \(\lambda_1(W) \ge \pi^2/w^2-1/(4r^2)>155.5^2\). In polar coordinates conjugate \(u\) to \(\sqrt{\rho}\,u\), apply the radial Dirichlet interval inequality on the enclosing annulus, retain the potential \(-1/(4\rho^2)\), and drop the nonnegative angular energy. For a strictly buried matching rival the restriction of its physical total to \(W^\circ\setminus K\) is a nonzero Dirichlet state. Zero extension supplies a Dirichlet trial on \(W\). Consequently **no proper contained rival of any shape exists at \(0<k\le155.5\)**. This part uses thinness alone.

For the fixed direction, the [discrete exterior-wall frequency theorem](../scratchpad/fixed-obstacle-discrete-wall-frequencies.md) confines all protruding rivals of the fixed crescent to a locally finite set of positive frequencies. Combining the statements gives arbitrary-location exclusion of all rivals in the indicated geometric classes outside that set, and arbitrary-location full uniqueness below \(155.5\) outside that set. The latter exterior exceptional frequencies have not been located for this particular crescent.

**What worked.** The thin radial coordinate yields a concrete high frequency cutoff in the units of the fixed wall. The branch test applies beyond the cutoff as well. **Limit of the frequency calculation.** It supplies no restriction on an enclosing rival at an untested exterior exceptional frequency.

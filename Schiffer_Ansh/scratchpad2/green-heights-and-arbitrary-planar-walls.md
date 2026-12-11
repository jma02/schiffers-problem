# Equal singular boundary measures for any planar obstacle, and uniqueness without analytic arcs

Fix \(k>0\), one prescribed traveling plane, and an arbitrary bounded nonempty planar sound-soft obstacle \(K\) with one-sided \(C^2\) boundary and connected exterior \(E\). The solid may have several components. Write \(g\) for the exterior Green function with pole at infinity, zero on \(\partial K\) and equal to \(\log|z|+O(1)\) at infinity. Equivalently one may construct it by inversion about a material point and the bounded-domain Dirichlet Green function. It is positive in \(E\).

**Theorem.** If no wall of \(K\) contains a nonempty real analytic open arc, its full complex far field determines it against **all** admissible planar sound-soft rivals. There is no connectedness assumption on either solid and no restriction on size, direction or frequency.

For arbitrary \(K\), including a completely analytic one, we prove an identity for the boundary measures on each continued common zero curve. It isolates the contribution of finite endpoints with one characteristic still free. The proof extends the [single-component argument](nowhere-analytic-one-plane.md).

## 1. The two Green functions on the disk

Suppose the complex total field has a real analytic zero arc in \(E\). In independent complex coordinates \(z=x_1+ix_2,\ w=x_1-ix_2\) continue both real quadratures in the product of the universal covers of \(E,E^*=\{\bar z:z\in E\}\). The layer representation makes these continuations single valued there. Complexify the arc, take the irreducible curve component through an ordinary point on it, normalize the component and take its universal cover. The latter is a disk, since already \(1/(z-a_1)\) is bounded and nonconstant for a fixed interior material point \(a_1\). The choice of an ordinary point is permitted since the leading harmonic polynomial of a nontrivial real quadrature gives isolated critical zeros locally. Both coordinate projections on the disk are nonconstant.

Use \(z,w\) also for these projections into the plane and put
\[
                    H=g(z),\qquad J=g(\bar w).
\]
These are positive harmonic functions on the disk, with finite positive boundary measures. Write \(H_b,J_b\) for their radial values almost everywhere, and \(\mathcal P\) for the Poisson extension from normalized circle measure. We claim, without any assumption on the analytic arcs of \(K\), that
\[
                    H-J=\mathcal P(H_b-J_b).                       \tag{1}
\]
In other words the two measures have identical singular parts.

Choose one point \(a_j\) inside each connected material component, and \(r_j>0\) so small that \(\overline B(a_j,2r_j)\) is in its interior. Use holomorphic logarithms on the disk
\[
       u_j=\log((z-a_j)/r_j),\qquad
       v_j=\log((w-\bar a_j)/r_j).
\]
All real parts are positive and \(\Re u_j=H+O(1)\), \(\Re v_j=J+O(1)\), uniformly by comparison at infinity and boundedness on bounded sets. Put
\[
     P=\sum_j\{\log|1+u_j|+\log|1+v_j|\}.
\]
This is positive harmonic with \(L^2\) boundary density and no singular measure. Indeed each holomorphic logarithm here has bounded imaginary part, so its real part has uniformly bounded \(L^2\) means, by equality of the nonconstant real and imaginary mean squares.

With \(\delta=d_1+id_2\), the two simultaneous zeros imply
\[
         |\Im(\bar\delta z+\delta w)|
                   \le C\{e^{(H+J)/2}+1+P\}.                        \tag{2}
\]
Here and below constants may depend on the fixed curve lift. To verify the winding dependence, in each component compare the continued logarithm of \(z-y\), \(y\) on that wall, with the logarithm of \(z-a_j\). Join \(a_j\) by a path in a compact material core to the inner end of a fixed short inward normal segment at \(y\), then follow that segment to \(y\). The core paths have uniformly bounded length and a common positive distance from the exterior, by a fixed tubular collar, connectedness and compactness. Along the last straight segment the argument varies by at most \(\pi\). Continuation from the initial physical lift therefore gives a bounded difference of imaginary parts, uniformly in \(y\). The real logarithmic singularity is uniformly integrable along the fixed \(C^2\) curve on bounded \(z\)-sets. At infinity the real part is \(O(1+\Re u_j)\). The same estimates hold for \(w\). The Hankel series for either scattered term has argument squared bounded by \(Ce^{H+J}\), with regular and logarithmic coefficients bounded by \(\exp(C e^{(H+J)/2})\). Its integral consequently costs at most that exponential times \(C(1+\sum_j(|u_j|+|v_j|))\). Taking the larger of the two reciprocal incident moduli and then logarithms proves (2).

Set \(h=H-J-P-A\), for \(A\) large. On \(h>0\), divide (2) by \(r_1e^{\Re u_1}\). The term in \(w\) costs \(O(e^{J-H})\), the right side costs \(O(e^{(J-H)/2}+(1+P)e^{-H})\), and the fixed center costs \(O(e^{-H})\). Thus \(|\sin(\Im u_1-\arg\delta)|<1/2\). On each connected component \(O\) of \(h>0\), \(|\Im u_1-c|\le\pi\) for some real \(c\). For \(\epsilon>0\) put
\[
        B_\epsilon=
        [h-\epsilon\{\Re((u_1-ic)^2)+\pi^2\}]_+
                     \quad\text{on }O,
\]
and zero elsewhere. It is subharmonic by pasting, nonnegative and bounded, since \(h\le H\le\Re u_1+C\) and the penalty is at least \(\epsilon(\Re u_1)^2\). Its radial upper limit is at most \(H_b\) almost everywhere. Applying the submean inequality on disks increasing to the unit disk and the upper Fatou inequality for bounded functions gives \(B_\epsilon\le\mathcal P H_b\). Let \(\epsilon\) decrease to zero. We get \(H-J\le P+A+\mathcal P H_b\) throughout the disk. Interchanging the two coordinates gives the reverse inequality with \(J_b\). The singular parts of the representing measures are therefore equal by uniqueness of positive harmonic representation. This proves (1).

## 2. Where the remaining boundary data can occur

Almost every disk radius has finite limits of \(z,w\). Indeed \(1/(z-a_1),1/(w-\bar a_1)\) are nonzero bounded analytic functions and have nonzero radial limits almost everywhere. Both limits cannot be free. In that case each tail lies in one ordinary product chart of the universal covers, hence converges there. The lift in the normalization converges by local properness and finite fibers, since the tail cluster set is connected. A small evenly covered neighborhood in the normalization then makes the original radius converge to an interior point of the disk, impossible.

Thus the density in (1) is supported, up to null sets, on finite endpoints with exactly one coordinate on the physical wall and the other free. The [finite-wall theorem](finite-wall-free-characteristic.md) forces a real analytic open wall arc in each neighborhood of such a wall endpoint. If \(K\) has no analytic open arc, we conclude \(H=J\). In general (1) still holds, but the two boundary densities need not vanish by this argument.

Whenever \(H=J\), the normal derivative of \(g\) vanishes along the original real zero arc. Indeed choose locally a holomorphic \(F\) with \(\Re F=g\). On the common complex curve \(F(z)-F^\#(w)\) has zero real part, hence is a constant imaginary number. On the real arc \(w=\bar z\), this makes \(\Im F(z)\) constant. The Cauchy–Riemann equations give \(\partial_\nu g=0\). This argument is local even in multiply connected exteriors.

In particular, if a regular closed common zero oval lies in \(E\), the two singular measures alone cannot account for all of its boundary data on every local branch. Otherwise \(\partial_\nu g=0\) everywhere by continuity. If the oval encloses any component of \(K\), the integral of \(\partial_\nu g\) with the oval's outward normal is strictly positive, by the divergence theorem in the enclosed fluid and the strict Hopf derivative on each enclosed wall. If it encloses no material, integration by parts inside the oval makes \(g\) constant there, contradicting continuation to infinity. This avoids any assumption about gradient trajectories passing through critical points of a multiply connected Green function.

## 3. Finishing the comparison

Assume now that no wall of \(K\) contains an analytic open arc and let \(D\) match. If \(K\) has a point outside \(D\), join it to infinity in the connected exterior of \(D\). The last exit from \(K\) supplies a patch of \(\partial K\) free of \(D\) adjacent to the unbounded common exterior. Indeed one can take a small ball disjoint from \(D\) and use the connected local fluid side of the \(C^2\) wall. Rellich equality makes the analytic field of \(D\) zero on this patch. A nontrivial real quadrature has locally analytic nodal arcs with distinct tangent lines, so the patch contains an analytic open arc. This is a contradiction. Thus \(K\subseteq D\).

Under containment, touching wall components must agree by [same-sided contact](../scratchpad/contact-audit.md). If \(D\ne K\), some whole boundary component of \(D\) is disjoint from \(K\) and lies in \(E\). Otherwise all components of \(D\) are shared and containment gives equality, since the solids have connected exteriors. On this component the physical field of \(K\) vanishes by exterior agreement. Its regular real nodal portions satisfy the normal-derivative identity of Section 2, and isolated singular points are covered by continuity. The closed-oval contradiction completes the proof.

**Remaining issue.** For a general analytic wall an endpoint with one coordinate free can carry a nonzero density on the right of (1). Removing the singular part does not by itself make those two harmonic functions equal.

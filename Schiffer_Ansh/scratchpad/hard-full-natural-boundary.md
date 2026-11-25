# Every full natural circle gives low-frequency uniqueness for a planar hard obstacle

Let the true solid have a regular real-analytic Jordan wall and normalized exterior conformal map \(f(t)=at+a_0+O(t^{-1})\), \(a>0\). Suppose its continuation to \(r<|t|<\infty\) has the full natural boundary \(|t|=r\), for some \(0<r<1\). Then some \(k_0(D)>0\) works for all incident directions and all \(0<k<k_0(D)\). The one physical plane-wave far field identifies \(D\) among all bounded admissible planar \(C^2\) hard competitors with connected exterior. The values of the inner chart may be unbounded, have essential blowup along some radii, or fail to converge at the boundary.

## Experiment 1. A common static height continues the true chart through a natural boundary

Fix a unit incident direction \(d\), set \(Z=\bar d t+d/t\), and denote the inverse root with \(|t|<1\) by \(t_-(Z)\). The Joukowski map identifies \(r<|t|<1\) with the open ellipse \(E\) of horizontal and vertical semiaxes \(A=r+r^{-1}\), \(B=r^{-1}-r\), minus its focal segment \([-2,2]\). Write \(F(Z)=f(t_-(Z))\), and \(b(Z)=h(t_-(Z))\) with \(h(t)=f^*(1/t)\). The reflected coordinate \(b\) is regular near every point of \(\partial E\), since \(1/r>1\). The real part coefficient at order \(k^2\) is \(Y=-|F|^2/4+\Re H\). Schwarz reflection of the true Neumann condition gives

\[
  2H_Z=F'b-Fb'-c_0(Z),\qquad
  c_0(Z)=2(t^{-2}H_{\mathrm{phys}}'^*(1/t))/Z'(t),\quad t=t_-(Z).
\]

Here the prime in the numerator of \(c_0\) denotes the physical parameter derivative. The function \(c_0\) is regular through every point of \(\partial E\). The physical harmonic derivative is single-valued even when its potential has a logarithm. This is exactly the Schwarz identity in [the rational proof](hard-rational-low-k.md), with no rationality used.

If the first two static fields have a joint Neumann arc at \(\Im Z=c\ne0\), let \(G(Z)=F^*(Z-2ic)\), \(e(Z)=b^*(Z-2ic)\), and \(q(Z)=c_0^*(Z-2ic)\). The streamline identity and its reflected Schwarz formula yield

\[
       (b-G)F'-(b-G)'F=G'e-Ge'+c_0-q.                 \tag{1}
\]

The reflected ellipse is \(E+2ic\). Assume \(c>0\), the case \(c<0\) follows by reflecting the geometry. Both sides of (1) extend throughout the intersection of the ellipses in the open strip \(0<\Im Z<2c\). That set is convex, contains the original arc, and avoids both focal slits. Since the arc is nonempty, \(c<B\). At a height just above \(c\), the unshifted ellipse has the smaller horizontal width while both ellipses have positive width. Thus a nonempty open arc of \(\partial E\) belongs to the interior of the translated ellipse, in the same strip. There \(b,G,e,c_0,q\) are holomorphic through the boundary. If \(b-G\) is nonidentically zero, choose a regular point of that arc where it is nonzero. The holomorphic linear equation (1) continues \(F\) through this point, contrary to the full natural boundary. If \(b=G\) on the connected lens, take a height just below \(c\). The translated ellipse then has the smaller width. Its boundary has an open arc inside \(E\) and within the same strip. The identity \(G=b\) continues \(G\) through this arc, contradicting the reflected full natural boundary. This proves the exclusion of every nonzero joint static height regardless of the size and regularity of \(f\) near its inner circle.

**What worked.** Both reflected harmonic derivatives can be eliminated from the common streamline equation. This exposes a scalar linear ordinary differential equation for the true conformal map across an overlapping portion of a translated ellipse. **Where it stops.** Finding one continuation arc is consistent with an inner circle containing both singular and regular arcs.

## Experiment 2. An exterior second preimage forces contact without global properness

Suppose \(f(t)\) on \(r<|t|<1\) reaches the actual exterior \(E_D\). Choose a small open patch where its image stays there, the parameter is off the incidence diameter, and \(f'\ne0\). Write \(T\) for the true exterior preimage of \(f(t)\), and \(Z_+=\bar dT+d/T\). The inner and physical exterior static imaginary coefficients are \(a\Re Z\) and \(a\Re Z_+\), up to the same constant. They cannot agree on that whole patch. Otherwise \(Z_+=Z-iC\) there with \(C\) real, so that

\[
                 F(Z)=f(t_+(Z-iC)),
\]

where \(t_+\) is the physical root with \(|t_+|>1\). Its right side is holomorphic throughout the plane minus \([-2,2]+iC\). The identity thereby continues the left side through an arc of \(\partial E\). Indeed in the component of \(E\) with both horizontal slits removed containing the patch, take a horizontal line through the patch at a height different from the slits and run to its endpoint on the ellipse. All points along that line stay in the component. Both the right side and the coordinate \(t_-(Z)\) are regular at its endpoint. This contradicts the full natural boundary. Fix an endpoint in the patch where the two real coefficients differ.

For a hypothetical sequence \(k_j\downarrow0\) with unequal rivals and \(d_j\to d\), the fixed-wall low-frequency exterior and collar theorems put every rival strictly inside \(D\), uniformly away from its wall. Connect the true wall to the selected endpoint by a compact regular parameter path in its open half-annulus, avoiding the incidence diameter and the isolated zeros of \(f'\). Such paths exist since either open half-annulus is connected. If a rival misses the physical image of this path, the continued true field on it equals the actual rival field along it by the local physical inverse and analytic uniqueness. At the endpoint the latter is the actual physical true field, because its image belongs to \(E_D\). This is impossible for all sufficiently large \(j\) by the fixed nonzero difference at order \(k_j\) and the compact-path low-frequency expansion (the expansion and its two-derivative version are established in [the rational proof, Experiment 2](hard-rational-low-k.md) on any regular path of fixed analytic germs). The leading zeroth-order field is one on both determinations. All additive normalizations at first order agree at the initial true wall. Its explicit uniform-flow potential is single-valued in the annulus, so there is no additive period along the connecting path.

There is therefore a first wall contact on the compact path. The common true collar and the selected exterior endpoint put any limiting contact away from the endpoints. At this contact the true parameter chart is regular and the first static gradient is nonzero. The two-gradient trajectory argument in the same referenced proof gives a common static Neumann arc at the limiting nonzero height, contradicted by Experiment 1. This proves the result whenever an inner chart value lies in the physical exterior. In particular it treats every unbounded inner chart with a full natural circle. If no inner value lies there, all inner values belong to the bounded closed solid \(\bar D\). The [bounded natural-circle proof](hard-bounded-natural-boundary.md) then applies. Compactness of the direction circle in both arguments gives the direction-uniform threshold.

**What worked.** A compact first-order mismatch forces contact on a fixed path. It does not require an inner pole, a winding loop, an inverse-cover properness theorem, or control of the inner field as its chart blows up. **Where it stops.** The existence of an exterior second preimage alone need not provide this mismatch on a chart possessing regular inner-boundary arcs. The theorem does not yet account for every analytic Jordan wall.

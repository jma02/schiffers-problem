# All collinear arrays of soft and hard balls from one plane wave in every dimension

Fix \(n\ge2\), \(k>0\) and any unit traveling incident direction. A finite array of pairwise positively separated balls whose centers are collinear is identified among **all finite ball arrays** by its one full complex far-field column. The number, centers, radii and all individual hard or soft labels are unknown. The [convex center-hull theorem](hard-ball-arrays.md) forces any competitor to have the identical center segment and hence to be collinear on the same line. A singleton center hull is already fully identified there. In two dimensions the full [planar disk theorem](disk-arrays-from-singular-locations.md) applies even to noncollinear centers. This note treats \(n\ge3\) and a nondegenerate center segment.

The argument starts from the [planar characteristic height proof](collinear-disk-goursat.md). The additional points here are the exact physical meridian projection, a variable-potential characteristic resolvent on separated integration paths, the Neumann-wall derivative kernel, and the sharp complex heights of a projected traveling wave at every incidence including axial. The four-dimensional case has a separate short reduction to the ordinary planar disk theorem. [Four-dimensional proof](collinear-four-dimensional-arrays.md)

## 1. The physical meridian and its measured characteristic traces

Write \(X=(s,y)\), with \(s\) on the center line and \(y\in\mathbb R^{n-1}\) transverse, after a translation and orthogonal change of coordinates common to both possibilities. Put \(r=|y|,\ d=(b,\mathbf h),\ l=|\mathbf h|,\ b^2+l^2=1,\ p=(n-2)/2\). Let \(\bar U\) denote the average of the one physical field over the transverse rotations. All balls and labels are invariant, and averaging equal exterior data needs no other wave. The axisymmetric Helmholtz equation implies that \(V=r^p\bar U\) on \(r>0\) satisfies, for \(z=s+ir,\ w=s-ir\),
\[
 V_{zw}+q(z,w)V=0,\qquad q=k^2/4+p(p-1)/(z-w)^2.
\]
Write \(V=I+W\) for its projected incident and scattered parts. The physical soft condition is \(V=0\). On a physical hard sphere of radius \(a\), \(\partial_\nu V=(p/a)V\). That condition continues holomorphically to the meridian circle with real center \(c\). Put \(Z(w)=c+a^2/(w-c)\). For either label the paired upper and lower points obey
\[
 L_i V=V_w+\sigma Z'(w)V_z+\beta(w)V=0 \quad\text{at }z=Z(w),
\]
with \((\sigma,\beta)=(1,0)\) in the soft case by tangential differentiation and \((-1,-p/(w-c))\) in the hard case. The other orientation exchanges \(w,z\).

By the real continuation-carrier construction in the center-hull theorem, the full scattered field is single-valued off separated closed intervals \(K_i\subset [c_i-b_i,c_i+b_i]\) on the common line, with \(b_i<a_i\) for every physical ball. Its rotational average has the same continuation. More explicitly the nested real convex carriers contract to the line by the inversion iteration, and their first step already lies strictly inside each physical ball. Off the limiting union some finite step covers every given compact neighborhood.

The meridian scattered field \(W\) has a holomorphic continuation to \(\mathbb H^+_z\times\mathbb H^-_w\). Use Green's representation of the singly continued \(n\)-dimensional outgoing field on arbitrarily thin compact tubes about those intervals, and then average, equivalently using rotation-invariant tubes and averaged Cauchy traces. For meridian target \(X=(s,r,0,\ldots,0)\) and source \(Y=(a,u,Y')\), its squared distance is
\[
       (z-a-iu)(w-a+iu)+|Y'|^2.
\]
On any compact boxes in the indicated product and paths from a physical point to those boxes, tubes sufficiently thin make this expression uniformly close to \((z-a)(w-a)\), which is nonzero and avoids the negative real axis since its two factors have opposite open argument signs. The continued kernel with its source normal derivative is therefore holomorphic there. More explicitly, use any exhaustion by nested compact upper and lower rectangles; sufficiently thin tubes work on each product and representation agrees there by holomorphic uniqueness from the physical totally real slice in a common free open set or analytic continuation from such a smaller product. The branch of \(r^p=((z-w)/(2i))^p\) is the one on \(\Re r>0\). For either coordinate approaching a compact real set away from the shrunken intervals, its trace with fixed opposite anchor extends across that real set by the same sufficiently thin tubes. A local logarithm of the distance factor suffices near such real endpoints. If the varying coordinate tends to infinity anywhere in its halfplane and the other coordinate stays at a fixed opposite anchor, \(W\) and its first derivative in that varying coordinate grow at most \(\exp(C\sqrt{1+|z|})\) or its \(w\) counterpart. Indeed one may now take one fixed thin tube, the squared-distance modulus is comparable to the large coordinate in every such direction, and the fixed-order outgoing Hankel kernel on a bounded number of continued sheets grows at most exponentially in its square root. Source and target differentiations and the meridian factor cost only powers. These properties also hold for a first fixed compact piece followed by a large exterior arc within the halfplane.

Take fixed global opposite anchors \(z_0\) high in the upper and \(w_0\) low in the lower halfplane. The two data-determined traces used below are \(P(z)=W_z(z,w_0)\) and \(Q(w)=W_w(z_0,w)\). Set
\[
 A_+(x)=\limsup_{x'\to x,\ \delta\downarrow0}\delta\log^+|P(x'+i\delta)|,\quad
 A_-(x)=\limsup_{x'\to x,\ \delta\downarrow0}\delta\log^+|Q(x'-i\delta)|.
\]
At this stage infinite values are allowed. Both rates vanish off the shrunken intervals. Equality of far columns gives the same two rates for the competing arrays by projection and analytic continuation from their common far exterior.

## 2. The variable-potential characteristic estimate

The pole of \(q\) is the diagonal \(z=w\); each rectangle used below keeps its entire two coordinate paths a fixed distance apart. Let their partial path lengths be denoted by \(L_z,L_w\). If \(|q|\le C\) on the product of the two paths, ordinary characteristic integration produces
\[
 W(z,w)=W_0 B_0(z,w)+\int_{z_0}^{z} C(z,w;s)P(s)\,ds
                         +\int_{w_0}^{w} B(z,w;s)Q(s)\,ds.
\]
Here \(B=1-\int_{z_0}^{z}\int_s^w q B\) with the endpoints in its subrectangle, \(C\) is the interchanged kernel, and \(B_0\) uses the full rectangle. This follows by inserting each boundary increment into \(W=W(z,w_0)+W(z_0,w)-W_0-\int\int qW\); iteration is absolutely convergent. The rectangular ordering gives a bound \(\sum(C L_z L_{sw})^m/(m!)^2\) for \(B\), where \(L_{sw}\) is the path length from \(s\) to \(w\). In particular
\[
 |B|\le e^{C'\sqrt{L_zL_{sw}}},\quad
 |B_z|\le C L_{sw}e^{C'\sqrt{L_zL_{sw}}},\quad
 |B_w|\le C L_ze^{C'\sqrt{L_zL_{sw}}}.
\]
The derivative bounds follow directly from the one terminal integral in the defining Volterra equation, and hold for the interchanged kernel as well. Differentiating the whole solution in \(w\) contributes the standalone \(Q(w)\), because \(B(z,w;w)=1\). Therefore in the wall equation the unknown \(Q\) occurs as that standalone term and an integral with kernel \(B_w+\sigma Z' B_z+\beta B\). This last bound has an extra \(L_{sw}\) in the potentially largest \(Z'\) term.

At a center window let \(w=x-i\delta,\ z=Z(w)\), with \(|x-c|\le\eta,\ \delta\le H\), chosen sufficiently small that \(|Z(w)|\) is outside a fixed very large enclosure. Take the \(w\)-path first at safe fixed heights to \(x-iH\), then vertically to \(x-i\delta\). The \(z\)-path from its fixed high anchor to \(Z(w)\) has length \(O(1+|Z(w)|)\); it can first reach a large exterior semicircle at fixed positive heights and then stay outside the enclosure. All near-real portions of this \(z\)-path stay outside a fixed neighborhood of \(c\); all near-real portions of the \(w\)-path lie in a small neighborhood of \(c\). Thus the separation of the paths is uniform, independently of small \(\delta\), and the \(z\)-trace has square-root growth throughout its long part. For \(\delta\le u\le H\), taking \(s=x-iu\) gives the kernel bound
\[
 \left|B_w+\sigma Z' B_z+\beta B\right|
 \le C\,[\delta^{-1}+\delta^{-2}(u-\delta)]
                   e^{C\sqrt{(u-\delta)/\delta}} .
\]
All terms from the compact \(Q\)-history, the entire \(P\)-history, \(P(Z(w))\) and the fixed-anchor value are bounded by \(\exp(C/\sqrt\delta)\) times a power of \(\delta^{-1}\). This uses the displayed kernel bounds, \(L_z=O(1/\delta)\), and \(L_w=O(1)\).

For any \(b'>0\), the integral of the displayed kernel against \(e^{b'/u-b'/\delta}\,du\) is \(o(1)\). On \(\delta\le u\le2\delta\) the exponential weight is at most \(e^{-b'(u-\delta)/(2\delta^2)}\); integrals of the two polynomial terms are \(O(\delta)\) and \(O(\delta^2)\). At \(u\ge2\delta\) the weight \(e^{-b'/(2\delta)}\) beats the square-root exponential. The estimates are identical with orientations interchanged.

## 3. Both exact physical center heights

At each center \(c\) of radius \(a\) the two rates are
\[
                   A_-(c)=\tfrac14ka^2(1-b),\qquad
                   A_+(c)=\tfrac14ka^2(1+b).
\]
To see the exact incident growth in the first formula put \(x=c+\tau\delta\). Write \(s=(Z(w)+w)/2,\ r=(Z(w)-w)/(2i)\). The projected incident field is
\[
  I=r^p e^{ikbs}\Psi(klr),\qquad
  \Psi(t)=C_n\int_{-1}^1 e^{itv}(1-v^2)^{(n-4)/2}\,dv,\qquad \Psi(0)=1 .
\]
For \(|x-c|\) small the phase of every constituent plane is bounded above by the larger of the two endpoint phases, whose \(\delta\)-scaled growing terms are
\[
          \tfrac12ka^2\,\frac{\pm l\tau-b}{1+\tau^2}+O(\delta).
\]
The maximum over both signs and all real \(\tau\), with their limit zero allowed, is \(ka^2(1-b)/4\). The projected field and the incident forcing \(L_i I\) have this uniform upper exponential rate, up to powers of \(1/\delta\), since each first derivative in the circle relation costs only powers on this large-\(Z\) region.

If \(l>0\), the maximum is positive and attained at a finite nonzero \(\tau\). Along that fixed ray \(|\Im r|\) is comparable to \(|r|\), and exactly one endpoint of the integral for \(\Psi\) dominates. The elementary endpoint Laplace estimate gives a nonzero constant times \(e^{\pm it}(\mp it)^{-p}(1+O(|t|^{-1}))\) up to its constant branch factor. Indeed on that fixed sector one writes \(v\) as the winning endpoint minus the distance to it, Taylor expands the second smooth factor of \((1-v^2)^{p-1}\), and integrates the exponentially decaying Laplace weight; the leading coefficient is nonzero since \(p>0\). The differentiated integral has the same estimate with the endpoint factor \(\pm i\). Multiplication by \(r^p\) therefore leaves a nonzero multiple of the winning planar traveling exponential. Its \(z\)-derivative has leading nonzero multiplier of modulus \(k/2\), whereas \(|Z'|\asymp\delta^{-2}\), and \(\beta=O(\delta^{-1})\). Thus \(L_i I\) attains the stated strictly positive rate without cancellation. For \(l=0\) the field is exactly \(r^p e^{ikbs}\). When the rate is positive take \(\tau=0\), and the \(Z'\)-term differentiating the exponential dominates the derivatives of its power prefactor and all lower wall terms. A zero claimed rate needs only an upper bound.

To pass from forcing to the actual \(Q\), weight the wall equation of §2 by \(e^{-b'/\delta}\) for any \(b'\) exceeding the claimed center rate. The unknown vertical-history factor is \(o(1)\); taking its running supremum first on \(\delta\ge\delta_{\min}>0\) and then letting \(\delta_{\min}\) tend to zero gives the corresponding upper bound for \(Q\) uniformly over the center window. If its intrinsic limsup were smaller than the positive claimed rate, \(Q(x-iu)\) would have rate at most a fixed smaller exponent on a still smaller window, uniformly at all small heights. On a maximizing ray the entire unknown integral would then have this smaller exponent times \(\exp(C/\sqrt\delta)\) and a power; the other scattered terms also have square-root growth. This contradicts the just-proved lower rate of \(L_i I\). Interchanging the upper and lower coordinates reverses the sign of \(b\) in the maximized expression and proves the other formula. In particular their maximum is \(Ba^2\), where \(B=k(1+|b|)/4>0\) is common to all centers and both arrays.

## 4. Noncentral transfer and recovery of every ball

For \(x\) in a shrunken interval about \(c\) with \(0<h=|x-c|<a\), set \(x^*=c+a^2/(x-c)\). Then
\[
 A_-(x)\le(h^2/a^2)A_+(x^*),\qquad
 A_+(x)\le(h^2/a^2)A_-(x^*).
\]
Here \(x^*\ne x\). In small windows about this pair use the same global fixed anchors, joining them at fixed safe heights to the two terminal vertical paths over the disjoint windows. The two path families stay uniformly separated; all the variable-potential kernels, their first derivatives and the circle coefficients are bounded. The inverse upper point \(Z(x'-i\delta)\) has height \(\delta'=a^2\delta/(|x'-c|^2+\delta^2)\). On the long \(P\)-path choose the last vertical descent to this height so that all earlier upper heights are at least \(\delta'\), apart from compact fixed pieces. Gronwall in the unknown vertical \(Q\) history now yields the first height-transfer inequality after letting windows shrink; the second follows by interchanging coordinates. Prior boundedness of the rates can be obtained without circularity: take the supremum \(M(\delta)\) of both trace moduli at heights in \([\delta,H]\) on a long finite interval covering the shrunken carriers and all images of the noncentral windows. Center windows have the bound \(e^{C/\delta}\) just proved. In the other finitely many shrunken-carrier windows the inverse height is at least \(\Lambda\delta\) for one \(\Lambda>1\) owing to the positive margin \(h<a\). Taking suprema in the bounded-kernel Gronwall equations gives \(M(\delta)\le C e^{C/\delta}+C M(\Lambda\delta)\); at heights above \(H\) compact bounds apply. Iteration gives \(\log^+M(\delta)=O(1/\delta)\). Outside the shrunken intervals the traces extend regularly.

Now \(A=\max(A_+,A_-)\) is finite and upper semicontinuous and equals \(Ba_i^2\) at each center. Maximize \(A(x)/(a_i-|x-c_i|)^2\) over the finite closed shrunken intervals. If a positive maximum is attained away from a center, transfer gives a point \(x^*\) of positive rate in another disk \(j\); for \(s=|x^*-c_i|=a_i^2/h\), disjointness and the positive gap give \(a_j-|x^*-c_j|<s-a_i\). Hence \((h/a_i)(a_j-|x^*-c_j|)<a_i-h\), contradicting maximality by the two transfer inequalities. The maximum equals \(B\). Since the same intrinsic rates are available for either rival, at each true center some rival ball must have radius at least the true radius plus the center displacement. Every true ball lies in a rival ball and conversely. Disjointness yields equality of the collections. Opposite true labels at any common ball yield zero Cauchy data for the original \(n\)-dimensional physical total field and are impossible by continuation and the traveling-wave condition at infinity.

**What worked.** The inverse-square meridian potential is singular on the real diagonal but the characteristic paths governing the center heights and their inversions keep a uniform distance from that diagonal. The boundary resolvent retains an endpoint interval-length factor in the large derivative term. The exact exponential rate of the averaged incident wave, including axial illumination, then gives a radius bound at every center even when many centers lie inside the recovered hull. **Limit.** The proof uses a straight common center line to obtain both the rotation average and the pair of globally continued halfplane traces. It makes no general claim for noncollinear three-dimensional arrays or nonspherical rivals.

## 5. Unknown constant Robin coefficients

The geometry and label theorem extends to any independent mixture of Dirichlet and finite constant Robin walls \(\partial_\nu U+\eta_iU=0\), with unknown complex constants, whenever the physical radiating solutions being compared exist. Neumann corresponds to \(\eta_i=0\). There are two details beyond the acoustic labels of the original problem.

First, the [center-carrier reflection](hard-ball-arrays.md), §§1–2, remains valid. For the spherical log-radius unknown of that construction the wall condition becomes \(v_t(0)=\gamma v(0)\) with \(\gamma=p-a\eta_i\). In the transmutation kernel replace the hard-wall initial diagonal value \(-2p\) by \(-2\gamma\), and replace its lower-edge Robin parameter and the exponential integrating factor by their \(\gamma\) versions. The fixed radial potential \(k^2a^2e^{2t}-p^2\) still uses the dimensional \(p\). Picard convergence on every finite triangle uses absolute bounds and holds for complex \(\gamma\). The two integrations by parts proving reflection use only the linear trace equation, and consequently the same real shrunken carriers and convex center-hull enclosure follow. For the reverse center-hull inclusion at an exposed missing vertex, test \((\partial_\nu+\eta_i)U\) on the same complexified spherical cap. The incident radial derivative has a multiplier growing like \(e^{|\Im\theta|}\) on the selected ray, so adding a fixed \(\eta_i\) cannot cancel its large exponential. The same compact source test gives only square-root exponential growth. This proves the center-hull conclusion for any such constant Robin array, independently of an interior self-adjoint eigenfunction argument.

Second, in the meridian proof one now has \(\beta(w)=(a\eta_i-p)/(w-c)\) on that disk. It still costs only \(O(\delta^{-1})\) at its center and is bounded in all its noncentral inversion windows. The characteristic rates, their transfer, and the resulting geometry are unchanged. For a singleton center hull any axis through its known point can be used in §§1–4, with the center itself as its only possible continuation carrier, directly recovering the unknown radius. On recovered spheres distinct Robin constants or a Dirichlet/Robin discrepancy would impose both Cauchy traces zero for the original physical field and are impossible. This extension concerns only constant coefficients on a sphere.

## 6. Numerical check on the physical incident growth

I checked the dominant sign and exponent using a direct angular quadrature independent of the endpoint Bessel asymptotic. Set \(k=a=1,\ c=0\) and use the projected hard wall operator. At each maximizing \(w=\delta(\tau-i)\), evaluate the projected \(L_iI\) by 12,000 midpoint angles \(\theta\in(0,\pi)\), with constituent transverse direction \(\cos\theta\) and weight \(\sin^{n-3}\theta\). Subtract the largest real exponential before summing the complex values. The entries below are \(\delta\log |L_i I|\) with the explicit polynomial factor \(\delta^{-2}\) removed, and an additional \(\delta^{-p}\) removed for axial incidence. These factors contribute zero to the limiting height.

| \(n\) | \(b\) | \(\delta=.01\) | \(\delta=.002\) | \(\delta=.0004\) | Predicted limit |
|---:|---:|---:|---:|---:|---:|
| 3 | .6 | .0688190 | .0937766 | .0987559 | .1 |
| 4 | .6 | .0720336 | .0944449 | .0988906 | .1 |
| 7 | .6 | .0926916 | .0987722 | .0997639 | .1 |
| 3 | −1 | .4895523 | .4979186 | .4995840 | .5 |
| 4 | −1 | .4860871 | .4972254 | .4994454 | .5 |
| 7 | −1 | .4756913 | .4951460 | .4990295 | .5 |

**What worked.** The direct integral approaches the common formula in odd and even dimensions, for an oblique traveling wave and the axial ray on which the lower trace must carry positive height. **Limit.** The calculation tests the incident forcing and the signs in the Robin differentiation; it is not a numerical inversion of scattered fields or a substitute for the characteristic proof.

The radiation audit independently checked §§1–3, including the squared-distance branch on the meridian product, the derivative factor of the variable-potential kernel, and domination of the true projected incident wave at a maximizing ray. The spheroid audit separately checked the four-dimensional proof, and established a stronger result for the original hard/soft labels by a different radial argument on [every supporting hyperplane](mixed-balls-on-projected-hull.md). The constant complex Robin extension in §5 is distinct from that last statement.

# Local square-root inverse stability at every planar hard reference

Let \(D(\theta)\) be any smooth finite-dimensional immersed family of smooth planar sound-hard obstacles, with normal graph coordinates locally about \(\theta_0\in\mathbb R^p\). Immersion means each nonzero parameter velocity has nonzero normal speed as a field on the wall. Fix one prescribed \(k>0,d\). Write \(F(\theta)\) for the full complex angular far field. There are constants \(c,\delta>0\) depending on the fixed reference, wave and parametrization such that

\[
 \|F(\theta)-F(\theta_0)\|_{L^2(S^1)}\ge c|\theta-\theta_0|^2
 \qquad (|\theta-\theta_0|<\delta).
\]

This bound also holds using a finite set of observation angles inside any prescribed nonempty open angular arc. One may choose at most \(r+d_0(d_0+1)/2\) angles, where \(r=\operatorname{rank}(DF(\theta_0))\) and \(d_0=p-r\). For a connected obstacle the number is at most \(p\). No rank hypothesis on the physical far-field derivative is needed.

## Proof

Put \(A=DF(\theta_0)\), \(B=D^2F(\theta_0)\), \(K=\ker A\). For every nonzero \(v\in K\), the [quadratic detection identity](hard-planar-quadratic-detection.md) applied to paths with initial velocity \(v\) and arbitrary acceleration shows \(B[v,v]\notin\operatorname{ran} A\). Indeed an opposite value in that range could be canceled by choosing the parameter acceleration, while immersion makes the initial geometric normal velocity nonzero.

If the displayed lower bound failed, choose \(x_j=\theta_j-\theta_0\to0\) nonzero with \(F(\theta_j)-F(\theta_0)=o(|x_j|^2)\). Taylor expansion and compactness of the unit sphere give, after a subsequence, \(x_j/|x_j|\to v\in K\), \(|v|=1\). The finite-dimensional space \(\operatorname{ran} A\) is closed. Project the Taylor formula to its Banach quotient, divide by \(|x_j|^2\), and pass to the limit. This gives \(B[v,v]\in\operatorname{ran} A\), a contradiction. If \(K=0\), the first Taylor term already gives a linear lower bound.

All elements of the finite-dimensional real span \(V=\operatorname{ran} A+\operatorname{span}\{B[v,w]:v,w\in K\}\) are analytic in the observation angle: the first and second far-field coefficients are those of outgoing Helmholtz fields. In the prescribed open arc, choose an angle where an unmeasured nonzero element of \(V\) does not vanish. Intersect the remaining null space with the kernel of this complex evaluation, and repeat until it is zero. Angular analyticity ensures each choice is possible. At most \(\dim_{\mathbb R}V\le r+d_0(d_0+1)/2\) angles suffice. Evaluating there preserves the dimension of the linear kernel and preserves \(B[v,v]\notin\operatorname{ran} A\). The same Taylor argument in the finite data space proves the bound. For a connected reference the [planar classification](hard-planar-shape-kernel.md) gives \(d_0\le1\). For a compact regular parameter family, every fiber of the full measured column is finite: it is closed and each of its points is isolated by the estimate centered there.

**What worked.** The partial differential equation detects the second-order term modulo every first-order change. In a finite-dimensional parameter family the first-order image is closed, turning that obstruction into a quantitative exponent. Angular analyticity then reduces the required aperture to finitely many directions. **Where it stops.** The constants, neighborhoods, and selected angles may depend on the fixed reference. This is a bound relative to its datum; it does not give uniform pairwise stability across potential branches through nearby nonreference data.

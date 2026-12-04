# Cauchy data on three sides bound all buried capacity in a marked box

Take a piecewise smooth bounded planar box \(D\), possibly depending on a parameter, contained in a fixed rectangle \(D_*\) with \(\lambda_1(D_*)>k_+^2\). Assume its perimeter is uniformly bounded. Let \(0<k\le k_+\). Split its boundary into a native top and the remaining sides. Rival material \(K\) is disjoint from the box boundary. Let \(u\) be a real physical phase on \(D\setminus K\), zero-filled in \(K\), solving Helmholtz there with its native soft condition. Suppose \(u=0\) on the box top. Let \(b\) be a real free reference Helmholtz solution on a neighborhood of the box, with uniformly bounded \(C^1\) norm. Set
\[
 \delta=\|u-b\|_{L^\infty(\partial D)},\qquad
 \eta=\|\partial_n u-\partial_n b\|_{L^\infty(\text{remaining sides})}.
\]
For any compact \(E\subset K\cap D\) where \(b\ge t>\delta\), one has, uniformly over these boxes,
\[
       (t-\delta)^2\operatorname{cap}_{D}(E)
             \le C\big[(1+\delta)\eta+\delta+\delta^2\big].
\]
Here \(\operatorname{cap}_D\) is the Dirichlet energy relative capacity. There is no hypothesis on the number, diameters, or separation of the components of \(K\). Taking \(u,b\) with the opposite sign covers a strictly negative reference phase.

For \(Q(w)=\int_D(|\nabla w|^2-k^2|w|^2)\), integrate \(Q(u)\) on the fluid and integrate the mixed form on the free reference \(b\) throughout \(D\). Inner material contributes zero to the first boundary pairing, and there is no interior boundary in the second. Thus
\[
 Q(u-b)=\int_{\partial D}
       \big[u(\partial_n u-\partial_n b)-(u-b)\partial_n b\big].
\]
This uses the same moving physical box for both terms. In particular, on its native top the integrand is simply \(b\partial_n b\): no estimate whatsoever on the unknown normal derivative along the top is needed. The absolute value of the integral is bounded by \(C[(1+\delta)\eta+\delta]\).

Write \(w=u-b\). The signed truncation \(\operatorname{sgn}(w)(|w|-\delta)_+\) has zero boundary trace, so its \(L^2\) norm is at most \(\lambda_1(D_*)^{-1/2}\|\nabla w\|_2\). Hence \(\|w\|_2\le\lambda_1(D_*)^{-1/2}\|\nabla w\|_2+\delta|D_*|^{1/2}\). The strict gap to \(k_+^2\) gives \(Q(w)\ge c\|\nabla w\|_2^2-C\delta^2\) by Young's inequality. The test \((b-u-\delta)_+/(t-\delta)\) belongs to \(H^1_0(D)\) and is at least one quasi-everywhere on \(E\). Its energy gives the displayed bound.

## Physical scale in a meromorphic marked cell

The top displacement in the [marked box construction](pole-box-component-forcing.md) is \(O(\varepsilon h^{-P})\) for \(\varepsilon=e^{-1/h^2}\) and fixed \(P\). Since \(b\) vanishes on the unperturbed rim and is smoothly continued, its value on the perturbed top is \(O(\varepsilon h^{-P})\). The two unmarked spokes and the inward connector have exponentially accurate Cauchy data from the clean-path continuation and the physical first-contact argument in that construction. Their lengths, the top length and the reference \(C^1\) bound stay uniform. The box width and depth may be fixed sufficiently small to ensure subcriticality before sending \(h\) to zero. These facts give \(\delta+\eta\le C e^{-\beta/h^2}\) with some \(\beta>0\). A positive reference conormal on the selected arc gives \(b\ge ch\) at unperturbed inward depths from \(h/2\) through \(2h\). Thus all material \(E\) in the specified compact depth strip of this cell has
\[
          \operatorname{cap}_{D}(E)\le C h^{-2}e^{-\beta/h^2}.
\]
No sign information on the rival conormal and no a priori bound on its physical energy near a trapped mode enters this estimate.

In the opposite direction, if \(E\) has one-dimensional Hausdorff content at least \(s>0\), then \(\operatorname{cap}_D(E)\ge c/(1+\log(C/s))\). Indeed the quantitative Frostman lemma gives a probability measure on \(E\) with ball masses at most \(\min(1,C r/s)\). The Green kernel of a fixed enclosing disk is bounded above by \(C\log(C/|x-y|)\). Integrating its level sets with the indicated ball masses bounds the probability's Green energy by \(C(1+\log(C/s))\). Testing against its Green potential and applying Cauchy–Schwarz gives the reciprocal capacity bound in the large disk and therefore in \(D\). A connected set of diameter \(s\) suffices as well, since its projection onto a longest chord covers that interval. In particular content \(\gtrsim\sqrt{\varepsilon}\) forces capacity \(\gtrsim h^2\) and energy cost \(\gtrsim h^4\), inconsistent with the upper estimate above. [Quantitative Frostman lemma, Bishop and Peres, Lemma 3.1.1](https://www.math.stonybrook.edu/~bishop/fractalbook.pdf#page=91)

**What worked.** Integrating the mixed form on the reference field eliminates the unknown top derivative. Signed truncation removes the boundary-value error while keeping the coercivity constant uniform on the moving box. **What remains.** The lower bound on material content in the positive-depth strip is a separate analytic continuation and topology statement. The older distance-to-mark result by itself only forces one point near the mark, which has zero planar capacity.

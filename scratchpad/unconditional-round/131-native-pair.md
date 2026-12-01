# Each slit of a matching limiting screen needs a square-root tip

Work in the planar simple-third, two-cell limit for one prescribed traveling plane. The host is a smooth connected solid with connected exterior. Its measured phases at the limiting wave give an entire real field \(f\) and a companion \(b\), free on both open cells of \(f\), with common trace \(g\) on their regular interior interface \(S\). The companion can have different normal derivatives on the two faces. The first result applies to every limiting passive form in [126](126-plateau.md), including limits of solids with unbounded numbers of components.

## The jump cannot tend to zero at both ends of a plateau

Let \(I=(a,b_1)\) be an interval of zero trace, parameterized along \(S\), with both endpoints in the regular interior of \(S\). Write \(r_+,r_-\) for the ratios of the two one-sided conormals of the companion to the conormal of \(f\), all computed in the same normal direction. Count the following points of the *closed* interval:

* an interior point where \(r_+=r_-\);
* an endpoint \(e\) where \(\liminf_{s\to e,\,s\in I}|r_+(s)-r_-(s)|=0\).

**Their total number is at most one.** In particular, at one endpoint the absolute source jump \(|\partial_n f|\,|r_+-r_-|\) stays bounded away from zero on the slit side. If either endpoint has zero lower limit, the jump has a strict constant sign throughout the open interval. These statements require no analytic continuation through either tip and no control of the material on the rest of \(S\).

Indeed, the intervals with endpoints \(r_+(s),r_-(s)\) all contain a common real value \(c_0\). Both ratios are analytic and nonconstant in \(I\). At any interior coincidence both equal \(c_0\) and have nonzero slopes of opposite signs. For a regular level \(c\), the number of its crossings on the two faces of a compact subinterval, plus an indicator at each end where both ratios lie strictly on the same side of \(c\), is at most two. This is the cyclic sign-access inequality (2) of [126](126-plateau.md) for the actual field \(b-cf\).

Suppose two of the listed points were present. Choose disjoint small neighborhoods of them in the closed parameter interval. For an endpoint, choose a fixed interior witness in its neighborhood where neither ratio equals \(c_0\). They strictly straddle \(c_0\) there. Take a regular \(c>c_0\) sufficiently close to preserve that strict straddling and to give one crossing on each face near every selected interior coincidence. An endpoint with zero lower limit has arbitrarily near points at which both ratios are below \(c\), since their bracket always contains \(c_0\). Truncate the interval at one such point beyond the witness. This contributes an endpoint indicator and at least one crossing before the witness. Each selected interior point likewise contributes two crossings. The four contributions are disjoint, contradicting the bound of two on the combined compact subinterval. Any unused truncation endpoint may be chosen to avoid the selected level.

## A source which the measured column must carry on each component

Now let the limiting field be the outgoing sound-soft scattering solution for a nonempty finite union \(\Sigma\) of disjoint analytic slits compactly inside \(S\), and let \(f,b\) span the second Dirichlet doublet in \(W\setminus\Sigma\). These hypotheses follow at the saturation \(\lambda_2(W\setminus\Sigma)=\lambda_3(W)\) in [124](124-slit-saturation.md), even with unbounded material component count. They also follow for a bounded-component accumulating subsequence from [119](119-measured-slit.md). The wall attachments of \(S\) have free neighborhoods by [121](121-interface.md) and [126](126-plateau.md), so the maximal zero slits in this latter case have both ends in the interior.

Every slit has **at least one tip with a nonzero square-root coefficient** in the trace of the measured companion on the adjoining free gap. If a slit has a tip with leading power \(3/2\), its other tip has leading power \(1/2\) and its source density has one strict sign on its open interior. In particular a limiting trace satisfying \(g(e+s)=o(\sqrt{s})\) on the free side at every transition tip excludes bounded-component accumulation. Local \(C^{0,\alpha}\) regularity on \(S\) for any \(\alpha>1/2\) suffices. At saturation it suffices to verify the little-\(o\) condition at both ends of just one proposed slit.

Use the conformal coordinate from [119](119-measured-slit.md) that opens an analytic slit by \(z=w^2\), with its two faces over the real diameter. In physical arclength \(s\) from a tip, distance along the lifted diameter is comparable to \(\sqrt{s}\). The even part of the lifted companion descends to a regular physical solution and contributes exactly the same conormal on both faces. The odd part starts at \(A\,\operatorname{Im}(w^m)\) with \(A\ne0\), and second-mode connectivity gives \(m=1\) or \(3\). Its lifted inward conormals at opposite real points have the same nonzero leading term \(mA|w|^{m-1}\). The inward physical conormals are divided by the conformal stretch, which is a positive constant times \(|w|(1+O(|w|^2))\). They add in the source jump. Thus the physical density is
\[
                 \sigma(s)=C_e s^{(m-2)/2}(1+O(s)),\qquad C_e\ne0.        \tag{1}
\]
The parity and analyticity of the lifted odd part give the indicated remainder. The sign of \(C_e\) uses the chosen source convention. Since \(\partial_n f\ne0\) at the tip, a \(3/2\) tip has a vanishing ratio gap. The first result proves the assertions. No tip atoms occur: the conormal is integrable, the field has finite local energy, and points have zero planar \(H^1\) capacity. Consequently the source density belongs to \(L^p(\Sigma)\) for every \(1\le p<2\), but fails to belong to \(L^2\) on **each individual slit**.

## Reading the tip orders from the far field at the same frequency

Write \(p=e^{ikd\cdot x}\) and choose the unit phase \(\alpha\) so that the rotated physical total is \(f+ib\). For \(L=-\Delta-k^2\) take \(\sigma=Lb\) in the whole plane. Let \(\gamma_k\) be the outgoing fundamental solution's far-field constant. Since \(f\) is entire and \(f+ib-\alpha p\) is outgoing, the observable \(A=\alpha F/(i\gamma_k)\) must equal
\[
             (T h)(\theta)=\int_\Sigma e^{-ik\theta\cdot x}h(x)\,d\ell(x)
             \quad\text{with } h=\sigma.                                  \tag{2}
\]
For each chosen tip \(e\), let \(w_e=1\) near \(e\), equal to the square root of arclength distance near every other tip, and bounded above and below by positive constants away from the tips. Define \(T_e\) by (2) from the complex Hilbert space \(L^2(\Sigma,w_e\,d\ell)\) to the complex angular \(L^2\). Then
\[
        A\in\operatorname{ran} T_e
        \quad\Longleftrightarrow\quad \text{tip }e\text{ has order }3/2 .
                                                                            \tag{3}
\]
At least one of the two range tests must fail on each slit, while the test with square-root weights at every tip must pass. The tests may be taken on any nonempty open receiver aperture.

In fact (2) is injective even on finite complex measures on these arcs. A zero pattern on an aperture vanishes on the circle by analyticity. Rellich uniqueness and the connected complement of the disjoint arcs force its outgoing potential to vanish off the arcs. The logarithmic fundamental solution convolved with a finite compactly supported measure belongs to \(L^1_{\rm loc}\) by local integrability and Fubini. Hence it vanishes distributionally as the arcs have zero area, forcing the measure itself to vanish. Every weighted space above embeds in finite measures by Cauchy–Schwarz and \(\int_\Sigma w_e^{-1}\,d\ell<\infty\). No substitute density can alter the tip regularity required in (3). Integrability with the indicated weights follows from (1).

Each \(T_e\) is Hilbert–Schmidt by the same integrability. With singular values \(s_j>0\) and orthonormal output singular vectors \(v_j\), the exact-data range conditions are \(A\perp\ker T_e^*\) and \(\sum_j |(A,v_j)|^2/s_j^2<\infty\). The closure condition holds for every tip weight for a physical screen source: densities supported away from the tips approximate its integrable density in total variation, hence approximate its output uniformly. Passing or failing the series distinguishes the two orders in (3) in the stated screen setting. There is no noise stability estimate here.

A finite angular rejection is available for a single proposed slit with a measured \(3/2\) tip. For any observation direction \(\theta\) set \(L_\theta=\max_{\Sigma}\theta\cdot x-\min_{\Sigma}\theta\cdot x\). The one-signed density gives
\[
                 |F(\theta)|\ \ge\ \cos(kL_\theta/2)\,
                    \max_{\omega\in S^1}|F(\omega)|,\qquad kL_\theta<\pi .
\]
Rotate the phases in (2) about the midpoint of the projected interval. Their real parts are at least the stated cosine. Integration against \(|\sigma|\) and the triangle inequality give the conclusion; any one other measured angle can replace the maximum. With either tip configuration, \(F(\theta)\ne0\) when \(kL_\theta<\pi\) and the projection along the arc is strictly monotone. For a one-signed source this follows as before. Otherwise its sole interior zero splits opposite signs. Rotating at that point makes the imaginary part of the exponential have opposite strict signs on the two portions, so the two signed integrals reinforce each other. Multiple slit components can cancel each other's angular amplitudes; the range tests (3) still apply to every tip.

The endpoint exclusion uses both physical phases and their two connected sign domains in the limiting pencil. The identifications (2)–(3) also use the outgoing completion for the specified plane. An unsaturated, unbounded-component limit can have sources on the gaps; only the plateau jump result applies in that situation. An exact nested solid at an arbitrary frequency need not produce one entire phase or a second-mode pencil. The unrestricted last pair remains open.

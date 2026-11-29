# Injectivity of the complex wall inside the two-inward-face barrier

For every wall in the [exact-doublet control disk](exact-doublet-at-one-percent-exponential-curvature.md), the map \(t\mapsto (z(t),w(t))\) is injective throughout the closed parameter annulus bounded by the [certified polygon and its reciprocal](counterexample_inward_parameter_barrier.md). This includes every parameter reachable from the physical oval in either selected long native host. Scale and physical rotation preserve injectivity. In particular there is no unequal-modulus node there, including one whose two parameters are related by \(s=1/\bar t\). The shape statement concerns that bounded annulus; it does not establish global injectivity or equality of scattered fields.

At an accessible node with distinct nonzero parameters \(t,s\), a single-valued holomorphic Helmholtz germ vanishing on both branches would force \((s/t)^{2m}=1\) for some positive integer \(m\). Indeed the leading homogeneous Taylor polynomial is \(A Z^m+B W^m\); both tangent slopes \(-1/t^2,-1/s^2\) are finite and nonzero. Substitution gives the stated relation. In these particular geometries, two continuations to the same projected pair through the certified strip have identical layer determinations: the concatenated coordinate projections form loops missing the native boundary and lying in a strip that leaves a point of each connected owner outside. Each loop has zero winding about every source. The injectivity result removes this potential local obstruction.

## Reciprocal-real check on the larger coefficient box

Physical reality gives \(\overline{w(t)}=z(1/\bar t)\). For \(t=rv\) with \(|v|=1\) and \(r>1\),
\[
 v^{-1}[z(rv)-z(v/r)]
 =\int_1^r e^{\Re g(vu)}
 \big[(1+u^{-2})\cos(\Im g(vu))
   +i(1-u^{-2})\sin(\Im g(vu))\big]du.
\]
The real part of the integrand is positive through \(r=1.55\), because \(\sum_{m>0}|A_m|(r^m-r^{-m})<\pi/2\), where \(g(t)=\sum_{m>0}(A_m t^m+\bar A_m t^{-m})\). The [reciprocal interval checker](counterexample_inward_nodes_reciprocal.py) then encloses the whole radial integral on each angle/radius cell by interval rectangular integration, including intermediate radii on that cell. Each frontier chord subtends less than one degree; its radius is bounded by the greater endpoint radius. The checker obtains a rational upper bound in each angular cell by maximizing the knot interpolant within one extra degree at either end. On 17,969 cells beyond the analytic collar the smallest certified modulus is greater than 0.5884. The reflected half follows by reciprocity. This check covers the full earlier curvature coefficient box conditional on closure, including controls outside the narrower exact-doublet disk.

For comparison, floating root finding in the entire circular annulus up to radius 3.028 suggests an off-unit reciprocal-real crossing at \(r\simeq3.02115\), \(\arg t\simeq-38.7252^\circ\). The actual frontier radius there is about 2.605. This numerical crossing is unnecessary for either proof.

## All pairs on the exact-doublet disk

The [pair verifier](counterexample_inward_nodes_pairs.py) uses \(u=\log t=x+i\theta\). It covers \([-9/8,9/8]\times\mathbb R/(2\pi\mathbb Z)\) with 256 by 512 closed rectangles. It retains 114,222 rectangles that might meet the annulus, using the rational frontier bound above on \(\exp |x|\). This overestimates the physically accessible set. The test requires neither flood fill nor Newton iterations.

The exactly closed control center is used for evaluation. Its \((c,d)\) lie within \(2\times10^{-17}\) of the prescribed decimals. The degree-40 Taylor polynomial of \(e^g\) supplies Laurent coefficients of the primitive
\[
 z(t)=\sum_{m\ne\pm1}\widehat\rho_m t^{m+1}/(m+1).
\]
For \(1/3.1\le |t|\le3.1\), put \(Q=\sum_{m>0}|A_m|(3.1^m+3.1^{-m})\). At each radius the weighted absolute coefficient sum of the omitted primitive is at most \(3.1e^Q Q^{41}/41!<10^{-11}\). Integer modes are evaluated at all angle centers by interval radix-two Fourier summation, with interval trigonometric factors and outward-rounded rectangular complex operations. The interval for \(w\) follows by conjugating the opposite radial row.

The parameter uncertainty and spatial variation are enclosed separately. Put \(s=10^{-6}\), \(R=\exp|x|\) and
\[
 d=s[3\cosh(2x)+.216\cosh x],\qquad
 P=\sum_{m>0}\max\{0,\Re(A_m e^{im\theta})(R^m+R^{-m})\}.
\]
The shape-control and closure bounds give \(|\delta g|\le d\) all along the radial access and \(\Re g_0\le P\). At the physical anchor, \(|\delta z|,|\delta w|\le4s\) by the support-function bound. Thus at an outer grid center the two additional errors are at most
\[
   4s+(R-1)d e^{P+d},\qquad 4s+(1-1/R)d e^{P+d}.
\]
At inner centers the errors exchange by reciprocity.

The Euclidean half-diagonal \(h\) of a log-parameter rectangle is less than 0.0076. The logarithmic derivatives of both \(dz/du=t e^g\) and \(dw/du=-t^{-1}e^g\) are bounded throughout a cell by
\[
 M=1+2\sum_{m>0} m\sup|A_m|\cosh(m(|x|+h)),
\]
including the control variation. For example an enclosing radius for the first image of the cell about its exact center is \(h|t|\exp(\Re g_0(t)+d+Mh)\); the opposite radius differs by the factor \(|t|^{-2}\). These estimates give four real coordinate intervals enclosing the entire image of every closed cell for every allowable control.

The last ingredient handles nearby parameters without attempting to separate the diagonal by image boxes. For two log parameters \(u_1,u_2\), choose compatible angle lifts. If \(|u_1-u_2|M_*<\pi\), where \(M_*\) bounds the logarithmic derivative of \(dz/du\) along their straight segment, then \(z(e^{u_1})\ne z(e^{u_2})\) unless they coincide. Indeed the tangent values along the segment deviate in phase from the midpoint tangent by less than \(\pi/2\). Rotating by that phase makes the real part of the derivative positive, so the integral cannot vanish. The maximum absolute radial log coordinate on the segment occurs at an endpoint, allowing the verifier to use the greater endpoint-group bound for \(M_*\).

Finally the verifier recursively pairs rectangular groups in a binary partition of the entire parameter cover. A group pair is discarded when either group is inactive, the groups' image intervals in at least one real coordinate are disjoint, or every pair of parameters in the groups satisfies the local univalence test. Remaining pairs split into all distinct child pairs, including diagonal child pairs where appropriate. In total the verifier visited 52,502 group pairs. It discarded 37,151 as disjoint or inactive and 2,134 by local univalence; the rest were subdivided. No unresolved pair reached the end of the traversal.

~~~sh
python scratchpad/counterexample_inward_nodes_reciprocal.py
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_inward_nodes_pairs.py
~~~

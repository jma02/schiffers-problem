# One measured plane and a prescribed knotted solid torus

In \(\mathbb R^3\) let \(I=e^{ikd\cdot x}\) and use scattered far field \(e^{ikr}F(\omega)/r\). For every smooth embedded closed knot \(\gamma\) and every prescribed incident direction, there are real-analytic sound-soft solids isotopic to a tubular neighborhood of \(\gamma\) that one such traveling plane identifies against *every* admissible \(C^2\) sound-soft competitor with connected exterior. At any prescribed physical \(k>0\) one may dilate the construction. The measured angular quadrature has a positive line density, and provides a connected interior volume before computing the entire wall. The electrical size in this construction is small.

## Compute a compulsory volume from a projected positive line source

Form \(S_c,T_c\) from the measured column and its conjugate at the opposite receiving direction as in [the focal formula](focal-line-measured-solid-core.md). Suppose
\[
 S_c(\omega)=-\int_\gamma e^{-ik\omega\cdot p}\,d\mu(p)
\]
for a positive continuous line density bounded below on the compact connected smooth curve \(\gamma\). There is at most one thin measure with this property, even among distinct proposed smooth knots: its outgoing potential is unique by Rellich, connectedness off the union of the two curves and the distributional source identity. The exact comparison determines the following real quadrature of the true total throughout any competitor's connected exterior away from the curve:
\[
 V(x)=\Re(cI(x))-\int_\gamma {\cos(k|x-p|)\over |x-p|}\,d\mu(p)
 -{k\over4\pi}\int_{S^2} e^{ik\omega\cdot x}T_c(\omega)\,d\omega .
\]
Only the real projected source is assumed to be thin. The other measured quadrature determines the entire last term.

Let \(M=\mu(\gamma)\), \(h=k\|T_c\|_{L^1}/(4\pi)\),
\[
 N(x)=\int_\gamma |x-p|^{-1}d\mu(p),\qquad
 C=1+h+\tfrac12k^2M(M+\operatorname{diam}\gamma).
\]
The open set \(\gamma\cup\{x\notin\gamma:N(x)>C\}\) lies in the material interior of **every** compatible soft generator. Here \(N\to+\infty\) uniformly on approach to the curve by the elementary logarithmic estimate below. For \(N>1\), the distance to \(\gamma\) is below \(M\), and every source distance is thus below \(M+\operatorname{diam}\gamma\). The bound \(1-\cos v\le v^2/2\) gives \(V<0\) on \(N>C\). The support is contained in the closed material by continuation and the line-source identity; a wall contact on \(\gamma\) is impossible by uniform divergence. The augmented superlevel set is connected: a whole uniform tube around the connected curve is in it, while any other bounded component's closure would be disjoint from the curve and force an interior harmonic maximum of \(N\) above its frontier level. It is bounded since \(N\to0\) at infinity. A first contact from the occupied curve to exterior on a path in this open set would give nonzero physical soft trace. This proves the inclusion without any prior on the competitor's topology, volume or location.

The same argument applies to finite connected networks of straight segments with positive line densities bounded below through the vertices. In this case the sum of focal logarithms \(\sum_e m_e\log[(\xi_e+1)/(\xi_e-1)]\) is a data lower bound for \(N\), with \(\xi_e\) the confocal coordinate for edge \(e\) and \(m_e\) its density lower bound. Use the same connected harmonic superlevel argument on this explicit sum.

## Get a regular static wall of exactly the given knot type

Take arclength density \(d\mu=m\,ds\) on any fixed smooth embedded knot. Let \(r\) be Euclidean distance to the curve within its tubular radius, and write \(x=\gamma(s)+r\nu\) with \(\nu\) a unit normal. For unit arclength weight,
\[
 N_1(x)=2\log(1/r)+O(1),\qquad
 \partial_r N_1(x)=-2/r+O(1+|\log r|).
\]
Both errors are uniform in \(s,\nu\). To verify them, separate a small symmetric arc \(|u|<a\) about its foot and use uniform bounded geometry on the compact complement. On that arc,
\[
 |x-\gamma(s+u)|^2=r^2+u^2+O(ru^2+u^4),\qquad
 \nu\cdot(\gamma(s+u)-\gamma(s))=O(u^2).
\]
For small fixed \(r,a\), the squared distances are comparable. Subtracting the corresponding straight-segment kernels \(1/\sqrt{r^2+u^2}\) and \(-r/(r^2+u^2)^{3/2}\) gives bounded integrated value error and at most logarithmic integrated derivative error. For example the normal numerator correction costs \(\int u^2(r^2+u^2)^{-3/2}du=O(1+|\log r|)\). The denominator correction costs \(\int r(ru^2+u^4)(r^2+u^2)^{-5/2}du=O(1+r|\log r|)\).

Choose \(m>0\) sufficiently small. The level \(mN_1=1\) then lies wholly in a uniform normal tube of \(\gamma\) where the radial derivative is strictly negative. Outside that tube the potential is bounded, including at infinity. Every normal ray in the tube crosses the level exactly once. The enclosed regular tube \(D_0=\{mN_1\ge1\}\cup\gamma\) is a solid torus of the knot type of \(\gamma\), with connected exterior and positive exterior conormal for \(1-mN_1\). Its wall is real analytic by the implicit function theorem applied to the harmonic potential, even when the prescribed knot is merely smooth.

## An actual single traveling wave and recovery of the wall

The [real distributed-source construction](soft-distributed-phase-sources.md) applies to this regular wall. For completeness, for a small normal graph let \(s_{h,k}+it_{h,k}\) be the actual wall source from the prescribed plane. The equation requiring the real continued expression to vanish on the graph at \(k=0\) has shape derivative multiplication by the positive static conormal, an isomorphism. The contribution from \(t_{h,k}\) is a smoothing entire sine potential, so the exterior solution's \(C^1\) dependence in energy spaces suffices for the implicit function theorem on \(C^{2,\alpha}\) graphs. The true outgoing conormal uses the \(4\pi\) fundamental-solution normalization; the source prescribed here is \(4\pi\mu\) in that convention. Green's identity and a small-\(k\) bound on the exterior far-field operator imply that the real projected far column is exactly the stipulated transform; the cited construction proves this by injecting the residual imaginary potential as an auxiliary Herglotz wave in the proof. The positive static conormal, outward sign, and invertibility of the truncated exterior Dirichlet problem hold equally for a knotted torus. No multiple illumination is measured. The resulting wall \(\Gamma_k\) is analytic from its regular continued real defining equation and is a small normal deformation of \(\partial D_0\).

For this family \(h=O(k^2)\), since the imaginary wall conormal vanishes at zero and is \(O(k)\) in a fixed trace norm. Thus the certified occupied level \(C\) differs from one by \(O(k^2)\) at fixed \(\gamma,m\). Its connected solid is itself a knotted tube, with Hausdorff and volume deficits from \(D_0\) of order \(O(k^2)\) by the regular level gradient. The same order holds relative to the physical deformed wall, since \(V-(1-N)=O(k^2)\) with its first derivatives on the fixed wall collar.

There are no other compact zero walls on this exact measured real continuation. In a large fixed ball \(V\to1-N\) in \(C^1\) on compact subsets off the knot. Uniform log divergence and the uniform bound on the cosine and Herglotz corrections keep \(V<0\) on a fixed tube about the knot. The strict static signs away from the regular wall and nonvanishing transverse derivative in its collar then leave only its single deformed compact zero surface. Choose the fixed ball large enough that the source potential outside is bounded in modulus by \(1/8\). For sufficiently small \(k\) one has \(|V(x)-\cos(kd\cdot x)|<1/4\) there (choose \(c=1\) for this centered construction). Consequently all other zeros lie in slabs \(|kd\cdot x-(\pi/2+j\pi)|\le\pi/6\). Every point of those slabs has distance at least \(c_0/k\) from the knot for a fixed \(c_0>0\). The source derivative in the \(d\) direction is \(O(k/r+r^{-2})M=O(k^2)\) there and the Herglotz derivative is \(O(k^2)\). Hence \(\partial_d V=-k\sin(kd\cdot x)+O(k^2)\) has strict sign throughout each slab; opposite signs on its faces give a single unbounded regular zero graph over \(d^\perp\). The ball and the remote slabs are disjoint for small \(k\).

For every competitor the entire knot is in its material interior and the measured \(V\) is its physical real phase in the exterior. Each compact \(C^2\) wall must therefore be an open and closed part of a connected component of the regular zero set of \(V\). Its only compact component is \(\Gamma_k\), which forces exactly that solid. This recovers the whole wall even if no toroidal shape or number of components was specified to the inverse test.

**What worked.** The static line singularity has strictly negative normal derivative in every sufficiently small tubular fiber. This makes it possible to prescribe any knot, use a physical one-wave deformation, and read off a positive-volume knotted material core with a uniform confocal analogue for piecewise straight wires.

**Where it stops.** The positive projected source and regular low-frequency branch are hypotheses on this family. A general one-wave far field has no prescribed positive line representation. Inferring a compact charge from its trace on a single frequency sphere can be unstable even when the exact thin representation is unique.

# Every nearby planar hard data fiber has at most two walls per exceptional component

Fix any smooth planar sound-hard reference, one prescribed traveling plane wave at arbitrary \(k>0\), and let \(e\) be the number of its boundary components with nowhere-zero \(W=[U,U_s]\) and identically zero \(E=[U_s,U_{ss}]-k^2W\). A sufficiently small \(C^{4,\alpha}\) normal-graph neighborhood has the following uniform property:

\[
 \#\{D\text{ in this neighborhood with any specified full far field}\}\le 2^e .
\]

In particular for a connected planar obstacle the number is at most **two** at every reference, without any prescribed area or other extra datum. The bound applies to every nearby fiber, not just to the one containing the reference.

## A strictly curved physical Jacobian along one transverse segment

Let \(s\) be reference arclength, \(t\) exterior normal distance, \(\ell=\langle\partial_s\nu,T\rangle\), \(q=1+\ell t\). Write \(u(s,t)\) in the tubular chart. Up to a uniform orientation factor the physical Jacobian is \(J=q^{-1}[u_s,u_t]\). At a hard wall \(u_t=u_{st}=u_{sst}=0\), and the Helmholtz equation is

\[
 u_{tt}+\ell q^{-1}u_t+q^{-2}u_{ss}-t\ell' q^{-3}u_s+k^2u=0 .
\]

It gives \(u_{tt}=-U_{ss}-k^2U\), \(J=0\), and \(J_t=-E\) at zero. Differentiating in \(t\) gives \(u_{ttt}=3\ell U_{ss}+k^2\ell U+\ell' U_s\). Therefore on an exceptional component,

\[
 J_{tt}=2k^2\ell W .
\]

Choose a point with \(\ell\ne0\), which every closed component has. The second physical derivative of \(J\) along the fixed straight transverse direction there has one strict sign on a short exterior segment for the reference. The earlier [fixed-reach proof](hard-finite-reach.md) uses a corresponding second coefficient even at a weak limit wall. Here the reference is smooth and the nearby graphs are \(C^{4,\alpha}\)-close, so the sign persists uniformly along the segment measured from each moving true wall, using its own physical field. Pullback conormal Schauder compactness gives convergence through three spatial derivatives on a fixed-width closed outer collar. The fixed fiber through the base point is transverse to all nearby walls and the physical derivatives of \(J\) transform continuously back to this chart.

## Counting nearby realizations

On all nonexceptional components the [planar local proof](hard-planar-shape-kernel.md) forces coincidence for nearby equal-data graph pairs. On each exceptional component the nonzero tangential derivative persists. As established in [the area lemma](hard-local-fixed-areas.md), any two corresponding graphs with the same far field must be identical or strictly ordered, since transverse crossings would force a vanishing complex gradient and tangential contact propagates equality.

If three distinct component graphs occurred among any set of candidates in one fiber, choose the lowest, middle and highest graphs of those three on this component. The physical Jacobian of the candidate with the lowest graph vanishes at each of the three crossing heights of the chosen fixed transverse segment. At its own height this is its Neumann condition. At each of the two higher heights it follows from exterior equality with the corresponding candidate above their graph maximum and continuity up to its hard wall. Other components stay in their own separated graph tubes. A function with strictly signed second derivative has at most two distinct zeros on this interval. The contradiction bounds the number of possible distinct walls of this component by two. Multiplication over the exceptional components proves the stated estimate, allowing arbitrary configurations of the other components.

**What worked.** The second normal derivative of the physical Jacobian makes one transverse segment enough to count the distinct nested walls. This controls the cardinalities of all fibers in a neighborhood even where the linearized inverse is singular. **Where it stops.** Two distinct nearby walls with a common datum have not been excluded by this argument; the bound does not assert that such a fiber actually occurs for traveling-plane-wave scattering.

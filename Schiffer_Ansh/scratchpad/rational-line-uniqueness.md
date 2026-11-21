# A deterministic one-wave uniqueness class dense in the full shape space

Fix \(k>0\), one incident traveling plane wave, and \(n\ge2\). All obstacles below are bounded, sound-soft and have connected exterior. The comparison family consists of all admissible \(C^2\) obstacles, with arbitrary size and topology.

**Theorem.** In the \(C^2\) topology, a dense countable intersection of open sets of admissible true obstacles consists entirely of obstacles uniquely determined among *all* admissible competitors by this one complex far field. Each obstacle in this class satisfies two deterministic conditions:

1. Its exterior total field has no zero, on any coordinate-parallel line with rational transverse coordinates, at which the derivative along that line is nonzero.
2. Its boundary has no nonempty relatively open \(C^3\) patch.

The first condition alone excludes every rival with a portion outside the true obstacle. The second condition alone excludes every rival that omits a portion of the true obstacle. There are no bounds on \(k\), obstacle size, curvature or component count.

## No regular zero wall in the exterior

Work in any \(C^2\) normal-graph chart over a smooth compact reference wall, with graph size small enough to preserve embeddedness and connected exterior. Such charts cover the admissible shape space by smooth approximation (a compact \(C^2\) embedded boundary has arbitrarily \(C^2\)-close smooth embedded boundaries, and a sufficiently close one gives a normal-graph chart). The chart is an open set in a Banach space. Smooth graphs are dense in the chart.

Select a coordinate direction \(e_j\), a line in that direction whose transverse coordinates are rational, a compact interval \(I\) of that line with rational endpoints, and positive integers \(a,b\). Write \(\mathcal O(I,a,b)\) for the set of graphs whose total field \(U_D\) satisfies

\[
 \nexists x\in I:\quad
 \operatorname{dist}(x,\bar D)\ge 1/a,\quad U_D(x)=0,\quad
 |\partial_{e_j}U_D(x)|\ge 1/b .
\]

This set is open. If a sequence of violating fields corresponded to obstacles converging to a graph in the set, compactness gives a limiting witness. Distances converge uniformly. Fields and their first spatial derivatives converge uniformly on compact subsets of the limiting exterior. For the latter, pull the problem back to a fixed bounded domain with the exact outgoing DtN condition on a large sphere. The variational operators converge in norm on fixed energy spaces under \(C^2\) graph convergence, and the limiting operator is invertible. On compact subsets of the common exterior one may choose the pullback to be the identity; interior estimates then give convergence of spatial derivatives.

The set is also dense. Start with an arbitrarily close smooth true obstacle. The set of witnesses on \(I\) is compact and each witness is an isolated complex line zero because its directional derivative is nonzero. It is finite. For every witness the [local variation theorem](inner-variation.md) provides a fixed line segment through it and a real boundary-perturbation direction giving a nonzero first or second derivative of the corresponding scalar obstruction. A single direction clears all these finitely many segments for every sufficiently small nonzero amplitude, by the finite polynomial argument of that theorem. No other witnesses can appear along a sequence of such small amplitudes converging to zero: a subsequence would converge to an original witness and eventually belong to one of the cleared segments. The perturbed smooth walls may be taken in the prescribed chart neighborhood.

Intersecting these open dense sets over the countable tests gives condition 1. It implies that \(U_D\) has no nonempty \(C^2\) zero hypersurface patch inside its exterior. Indeed, some point of a hypothesized patch has \(\nabla U_D\ne0\), by boundary Cauchy uniqueness applied if both the trace and gradient vanish everywhere on a subpatch. The gradient is complex-normal to the patch. Choose a real coordinate \(e_j\) whose directional derivative there is nonzero. The hypersurface is a graph over an open set of \(e_j^\perp\) near this point. Nearby normal derivatives remain nonzero, and the projected open set contains a rational transverse basepoint. Its line has a forbidden zero at positive distance from the true wall.

## Roughness on every open patch in the original topology

Fix a countable coordinate cover of the smooth reference wall and a countable collection of compact coordinate balls with rational centers and radii forming a neighborhood basis. On each such ball \(B\) and for each positive integer \(M\), the condition that all second coordinate derivatives of the graph function be \(M\)-Lipschitz on \(B\) is closed in \(C^2\). Its interior is empty. At any graph satisfying it, add an arbitrarily small multiple of a cutoff times \(|s_1-s_{0,1}|^{2+\alpha}\), \(0<\alpha<1\), centered in the interior of \(B\), with cutoff one near the center. The new second derivative in the first coordinate fails to be Lipschitz there. Its difference quotients are unbounded despite the original bounded difference quotients.

The intersection of the open dense complements eliminates all \(C^3\) patches. Indeed, graph projection in a fixed smooth normal-graph chart preserves local \(C^3\) regularity; any \(C^3\) open patch would give a smaller compact coordinate ball with bounded third derivatives. Intersect these open dense sets with the line-test open dense sets and apply the Baire theorem in the chart. The test-line conditions were defined directly in physical space; the roughness conclusion is intrinsic to the boundary. This proves the claimed density and yields a dense \(G_\delta\) uniqueness class in every such chart. Globally the line-test class is \(G_\delta\); if desired, the no-\(C^{2,1}\)-patch requirement can be expressed directly with countably many rational Cartesian graph cylinders and Lipschitz bounds, or local \(G_\delta\) descriptions can be combined on a countable smooth atlas.

## Distinct rivals force a prohibited patch

Let \(D,K\) be distinct admissible obstacles with identical data and \(G\) the unbounded component of their common exterior. For either ordered pair \(A,B\) among them with \(A\not\subset B\), regular openness gives a point of \(A\) in \(E_B=\mathbb R^n\setminus\bar B\). Join that point to infinity by a path in the connected exterior \(E_B\), traversed inward from infinity. The first contact with \(\bar A\) selects a boundary point of \(A\) at positive distance from \(\bar B\). In a sufficiently small boundary chart inside \(E_B\) the exterior side of \(A\) is connected and meets the incoming path, hence lies in \(G\). Rellich's lemma and unique continuation identify the fields in \(G\). Consequently \(U_B\) vanishes on this boundary patch of \(A\), across which it is analytic.

If \(K\not\subset D\), choose \(A=K\), \(B=D\) to get a prohibited exterior zero hypersurface of \(U_D\). If \(D\not\subset K\), take \(A=D\), \(B=K\). The gradient of \(U_K\) cannot vanish on the whole patch, by the zero Cauchy data argument above. Rotate its complex phase to obtain a real analytic component with nonzero real gradient at a point. Its zero set is a real-analytic hypersurface there and contains the true boundary patch. The two hypersurfaces have equal dimension, so the true patch agrees locally with an open subset of that analytic hypersurface. This contradicts condition 2. Since distinct regular open domains fail at least one of the two inclusions, the proof is complete.

## Deterministic selection and remaining gap

Every \(C^2\) neighborhood admits a single deterministically specified obstacle with this property. Fix an enumeration of all open dense conditions above, a countable dense set of chart functions and the associated rational-radius closed balls. In the supplied neighborhood choose the first such ball contained in the first open dense condition and in the neighborhood. Inductively choose the first ball of positive radius at most \(2^{-j}\) contained in the interior of its predecessor and the next condition. Their centers converge to a unique graph lying in every selected condition. This is a mathematical selection rule; effective verification of a numerical far field or of whole-ball containment is not established.

**What worked.** A countable set of transverse lines detects every smooth exterior zero hypersurface. On each compact interval only finitely many zeros satisfy the nondegeneracy threshold, and the second-order local lemma clears all of them simultaneously. Working in the \(C^2\) topology makes nowhere-\(C^3\) patches accessible without any analytic regularity theorem for generic smooth functions.

**Where it stops.** The countably many tests and the varying true obstacle enter the proof. These conclusions do not establish injectivity for each prescribed smooth obstacle. The local theorem is a sound-soft shape derivative argument.

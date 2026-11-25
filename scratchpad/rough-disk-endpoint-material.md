# Where a rival can retain capacity at the second dipole threshold

Fix the filled planar disk \(S=\overline B(0,R)\). Let \(T_j\) be arbitrary connected admissible \(C^2\) sound-soft solids converging to \(S\) in filled Hausdorff distance. Frequencies and real traveling-wave directions may vary, with
\[
                    k_jR\longrightarrow j_{1,2}=7.01558\ldots .
\]
If proper \(C^2\) rivals \(K_j\) have the same respective full far fields, then \(|K_j|\to0\), with no component-count or regularity bound. More precisely, on a subsequence there is a diameter \(I\) of the reference disk such that
\[
 \operatorname{Cap}_{H^1}(K_j\cap L)\longrightarrow0
 \quad\text{for every compact }L\subset
 S^\circ\setminus\big(I\cup\{|x|=Rj_{1,1}/j_{1,2}\}\big).
 \tag{1}
\]
Thus for every positive lower bound on rival area there is an open frequency band about \(j_{1,2}/R\) and an ordinary filled-Hausdorff neighborhood of \(S\) on which each single wave separates every connected truth from all distinct rivals obeying that area bound. Every other geometric constraint on those rivals is optional.

There is also such an open band and neighborhood for **every class of rivals consisting of at most \(M\) convex components**, allowing arbitrarily small rival area and arbitrarily small gaps. Here \(M\) is any fixed integer. Both assertions allow arbitrary connected true solids in the neighborhood, including convex truths with no curvature bounds.

## Saturating the disk index with nine chamber trials

Rotate the limiting illumination to a fixed reference axis after extracting a subsequence. The reference disk has connected exterior nonzero set. The [filled-Hausdorff containment and flux ordering theorem](../Schiffer_Ansh/scratchpad/hausdorff-harmonic-signs.md) thus places every proper rival strictly inside \(T_j\) for all sufficiently large \(j\). The signed conormal test at the endpoint has at least seven strict sign changes on the reference semicircle. The [outward-rounded interval certificate](../Schiffer_Ansh/scratchpad/disk_flux_signs.py) proves those sign counts through \(7.0625\); only the earlier containing-disk eigenvalue count was restricted to \(kR<j_{1,2}\). Smooth signed tests supported in disjoint arcs preserve this strict alternating order on the actual true wall, by the harmonic-coordinate test and physical exterior convergence. These arguments are stable along converging illuminations, including incidence angles.

In the strictly buried comparison chamber the corresponding real quadrature therefore visits at least eight distinct nodal domains. Its restrictions to these domains, plus the independent second physical quadrature, span a nine-dimensional subspace of the chamber Dirichlet form with Rayleigh quotients at most \(k_j^2\). The additivity and cross-term identities for the nodal restrictions do not require any assumptions on the inner boundary beyond admissibility. Extend all nine trials by zero to one fixed containing disk.

Set \(\lambda_*=(j_{1,2}/R)^2\). Exactly eight eigenvalues of \(S^\circ\) lie strictly below \(\lambda_*\). Choose an \(L^2\)-normalized linear combination \(e_j\) of the nine trials orthogonal in the containing disk to all eight lower disk eigenmodes, extended by zero from \(S\). The gradients have squared norm at most \(k_j^2\). Along a subsequence the functions converge weakly in \(H^1\) and strongly in \(L^2\) to \(e\). This limit is supported in \(S\), so it belongs to \(H^1_0(S^\circ)\) since the reference boundary is smooth. It remains normalized and orthogonal to the lower modes. The disk variational principle now forces
\[
         \|\nabla e\|_2^2=\lambda_*=\lim_j\|\nabla e_j\|_2^2.
\]
Thus convergence is strong in \(H^1\), and \(e\) belongs to the second radial dipole eigenspace. Its interior nodal set is exactly one diameter and the stated concentric circle.

On any compact \(L\) disjoint from this nodal set in the open disk, \(|e|\) is bounded below on a neighborhood of \(L\). Every \(e_j\) vanishes quasi-everywhere on \(K_j\); hence a smooth cutoff times \(1-e_j/e\), localized on that neighborhood and equal to this quotient difference on \(L\), is a capacity test for \(K_j\cap L\). Its \(H^1\) norm tends to zero. This proves (1). The inner nodal graph and the outer rim have area zero; compact exhaustion, (1) and containment in arbitrarily small enlargements of \(S\) give \(|K_j|\to0\). The exclusion for rivals of area bounded below follows by contradiction and compactness of the illumination directions.

## A bounded number of convex rival components

Extract Hausdorff limits of the at most \(M\) compact convex components individually, repeating a point or a component if necessary. Every nonpoint limit lies in the union of the rim and the interior nodal graph from (1). Indeed a positive-diameter limit component through an ordinary interior point has approximating continua of diameter bounded below inside a small ordinary ball there: follow a segment from points converging to that point toward a second limit point and stop at the first exit. Such continua have uniformly positive relative \(H^1\) capacity in the fixed enclosing disk. For example one coordinate projection has an interval of uniformly positive length, and the fundamental theorem and Cauchy–Schwarz on perpendicular lines give the bound for every smooth capacity test. A convex continuum in this finite union of a diameter and two circles is a straight segment of that diameter. All the resulting segments are collinear; the remaining isolated point limits, wherever located, have zero capacity.

The finite union of limit segments and points has connected exterior. The planar bounded-component Dirichlet Mosco theorem on a larger disk therefore gives convergence of these rival Dirichlet spaces to the space killing their union. For these particular convex components this also follows directly from the planar theorem with the complement count bounded by \(M+1\), including the outside of the truncation disk. The fixed-circle outgoing variational problem has a unique limit: a homogeneous radiating solution is zero on the connected complement by Rellich and continuation. Normalization, compact \(L^2\) convergence, and the real energy identity then bound the rival fields in \(H^1\) on a fixed reporting disk. A weak limit has the exterior disk field by equality with the true sequence. [Planar Mosco and the outgoing argument](../Schiffer_Ansh/scratchpad/hausdorff-near-ellipse.md)

Continue from outside \(S\) down a real cone at the center avoiding the limit diameter and the incident axis, as well as point limits other than the center by making the terminal cone smaller. The reference reflected disk field is single-valued on the real punctured plane. The limiting rival field solves Helmholtz off the segments and points. On their connected complement punctured also at the center, the two coincide by continuation. On every fixed nonaxial ray in the cone the reflected reference solution grows at positive exponential rate in \(1/r\); integration in \(r\) and Tonelli give an infinite \(L^2\) norm in the cone. This contradicts the \(H^1\) limit. [Disk center growth](../Schiffer_Ansh/scratchpad/mixed-balls-on-projected-hull.md) This proves the second band assertion.

The necessary condition (1) does not exclude a sequence of arbitrarily many small components concentrating near the rim or the indicated nodal curves. It also allows individual nonconvex components to approach curved screens there.

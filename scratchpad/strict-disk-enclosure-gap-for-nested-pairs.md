# A uniform interval above the disk dipole for all nested planar pairs

There is a universal \(\epsilon>0\) with the following property. In a known planar disk of radius \(R\), each single traveling wave with
\[
                      0<kR\le j_{1,1}+\epsilon
\]
distinguishes every distinct nested pair of sound-soft \(C^2\) solids if the larger solid is connected and both exteriors are connected. The smaller solid can have any number of components. Both shapes, their positions and the incident direction can vary. The enclosure condition for this nested assertion only concerns the larger solid.

For a connected true solid in the disk, this also gives **uniqueness against every admissible rival in that disk** throughout a uniform interval of this kind under each of the following one-sided assumptions.

- The true solid is a union of at most \(M\) star-shaped sets. The interval can depend on \(M\). In particular a convex true solid has a single universal interval against arbitrary rivals in the disk.
- The perimeter of the true solid is at most \((4\pi-\eta)R\), or the integral of the negative part of its signed curvature is at most \(2\pi-\eta\), for fixed \(\eta>0\). The interval can depend on \(\eta\).

There is also a uniform interval distinguishing any pair of connected solids with connected **joint** exterior in the disk. The individual walls in this class can both be nonconvex and can have any finite perimeter. The conclusions concern the exact full complex far field for the same prescribed wave on the two candidates.

## Filling the disk at spectral saturation

Normalize \(R=1\), write \(B\) for the open reference disk and put \(a=j_{1,1}\). Its third Dirichlet eigenvalue counted with multiplicity is \(a^2\). If a proper nested pair matches, a nonempty discrepancy inside the larger solid \(O\) has its simple ground state and two independent real Dirichlet quadratures at \(k^2\). Thus \(\lambda_3(O^\circ)\le k^2\) by zero extension and min–max. The same discrepancy lies in the exterior of the smaller solid, so it misses an open ball of that solid. Deleting that ball gives strict domain monotonicity relative to \(B\), whence \(k>a\). This argument also applies to nested boundaries that touch wherever a nonempty discrepancy exists. [Two-quadrature discrepancy argument](../Schiffer_Ansh/scratchpad/soft-bare-ball-endpoint-shapes.md)

Suppose there is a sequence of such pairs with \(k_j\downarrow a\). The filled compact solids \(O_j\subset\overline B\) must satisfy \(d_H(O_j,\overline B)\to0\). Otherwise there are \(z_j\in\overline B\) at distance at least \(\delta>0\) from \(O_j\). Passing to a limit of \(z_j\), choose a single closed disk \(L\Subset B\) of positive radius missed by every sufficiently large \(O_j\) on this subsequence. This choice works even when the limiting \(z\) belongs to \(\partial B\), by moving its center a short distance inward. Then
\[
       a^2<\lambda_3(B\setminus L)\le\lambda_3(O_j^\circ)\le k_j^2 .
\]
For strictness, equality at the left would provide a three-dimensional nonpositive trial space for \(-\Delta_B^D-a^2\) consisting of functions vanishing on \(L\). Intersecting with the orthogonal complement of the single disk ground state gives a nonzero vector of zero shifted energy, necessarily a disk dipole, vanishing on an open set. Analytic continuation excludes it. The strict lower bound for this fixed \(L\) contradicts the limit.

The rough-disk uniqueness theorem gives a **filled-solid Hausdorff** neighborhood of \(\overline B\) and a frequency neighborhood of \(a\) on which every connected true solid is determined among all admissible rivals, uniformly over directions. Its sign tests use harmonic measure on the Jordan boundary, and apply even to a narrow deep fjord in the exterior. Thus the just-proved filled-set convergence is precisely the topology required. Applied with \(O_j\) as the true generator, the theorem contradicts the sequence. Scaling and the spectral comparison at and below \(a\) finish the nested assertion. The margin is existential. [Rough-disk theorem uniform on the band](rough-disk-through-second-dipole.md) · [Harmonic-measure proof and sign certificate around the first dipole](../Schiffer_Ansh/scratchpad/hausdorff-harmonic-signs.md)

## Removing the containment hypothesis

For the star-shaped-piece, perimeter and curvature classes, the one-sided disk-endpoint theorem already gives a positive uniform margin on which every matching rival in the disk must be contained in the true solid. Taking the smaller of its margin and the nested margin proves the claimed identifications for arbitrary rivals. In particular a convex true solid needs no condition on the convexity, size of the components or symmetries of the rival beyond the stated common disk and admissibility. [One-sided geometric criteria, Experiments 3 and 4](../Schiffer_Ansh/scratchpad/soft-bare-ball-endpoint-shapes.md)

If two candidates have connected joint exterior and are nonnested, each material difference has a nonempty native discrepancy. The two chosen discrepancies have disjoint interiors since no bounded joint-fluid pocket can belong to both. Each supplies three nonpositive Dirichlet trial vectors. Hence \(\lambda_6(B)\le k^2\), and \(\lambda_6(B)>a^2\) because the first excited level has multiplicity two. Taking the nested margin smaller than \(\sqrt{\lambda_6(B)}-a\) excludes both alternatives for the asserted connected-joint-exterior class. For arbitrary nonnested solids with trapped joint-fluid pockets, the two discrepancies can overlap. This proof leaves that case open outside the one-sided geometric classes. [Disjoint-room proof](finite-list-spectral-budget-review.md)

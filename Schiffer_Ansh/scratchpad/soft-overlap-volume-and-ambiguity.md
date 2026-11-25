# Counting equal-data candidates with overlapping analytic continuations

Use one traveling plane wave at fixed \(k>0\) and the full complex far field. Assume sound-soft \(C^2\) obstacles with connected exterior in dimension \(n\ge2\). Let \(A_\infty\) be the common unbounded complex-nonzero chamber reached from infinity, and let \(G_0=B\setminus\overline{A_\infty}\) with \(B\) a common ball enclosing its complement up to the unbounded free part. Write \(v_k=2\omega_n(j_{n/2-1,1}/k)^n\) for the volume cost of a bounded complex-nonzero chamber and \(m=m_k(G_0)\) for the maximum disjoint spectral packing. [Chamber and packing estimates](soft-fiber-binary-bound.md) · [How to determine the finite candidate list](soft-binary-reconstruction-tree.md)

## Experiment 1. An exact identity separates volume differences from discrepancies between analytic continuations

Take two generators \(D_1,D_2\), their connected open exteriors \(E_i\) and their physical total fields \(U_i\). Define \(P_{12}\) to be the union of the connected components of \(E_1\cap E_2\) on which the two fields differ as analytic functions. These are bounded components, since the fields agree on the unbounded component. Let \(\mathcal A_i\) be the collection of full physical nonzero chambers with their germs. A member of each collection is the same object when its domain and analytic germ agree. Then
\[
 \sum_{A\in\mathcal A_1\setminus\mathcal A_2}|A|
       = |D_2\setminus D_1|+|P_{12}|,\qquad
 \sum_{A\in\mathcal A_2\setminus\mathcal A_1}|A|
       = |D_1\setminus D_2|+|P_{12}|.
\]
There is no infinite volume in these sums since the unbounded chamber is shared. Each sum is independently bounded below by \(v_k\) times its number of terms.

For the identity, at a complex-nonzero point of a matched overlap, take the chamber through that point in each configuration. The local germs coincide and their maximal nonzero continuations coincide in both configurations. Indeed along any path inside the first chamber a first hit of the second wall would require the continued nonzero value to be zero there. If the path stays in the second exterior, its continued field agrees throughout by interior uniqueness. Interchanging the roles gives equality of the entire chambers with germs. Conversely, on a common chamber the fields agree locally, so any open component of the joint exterior meeting it is matched. Remove the measure-zero walls and physical zero sets; then the unmatched part of the first exterior consists exactly of its points in the second solid and in \(P_{12}\). The same proof applies to the reverse difference. This does not require regularity of the boundary of any joint fluid pocket.

Consequently any two incomparable candidates obey
\[
    |D_1\triangle D_2|+2|P_{12}|\ \ge\ 2v_k .
\]
Both directional differences then contain an open set and each unmatched family is nonempty. For distinct nested candidates the entire joint exterior is connected, there is no discrepancy between continuations on it, and the volume difference is at least \(v_k\). If two incomparable obstacles have equal volume \(V\), each one's volume missing from the other is at least \(v_k-|P_{12}|\). If \(m=1\), an incomparable pair necessarily has \(P_{12}\ne\varnothing\), since a chamber on each side must overlap in positive volume. More explicitly, if \(|G_0|<2v_k\) then \(|P_{12}|\ge 2v_k-|G_0|\) for any incomparable pair. Indeed the two chosen unmatched chambers have total volume at least \(2v_k\), and their intersection, an open subset of \(P_{12}\), has at least that much excess over \(|G_0|\).

**What worked.** A whole nonzero chamber is fixed by one matching germ anywhere in its interior. This gives an exact volume accounting even when the two continuations disagree behind both obstacles. **Limit.** The inequalities alone do not bound the volume of such a disagreement from above. They also allow a strictly nested pair with a large discrepancy chamber.

## Experiment 2. A Boolean representation and a prescribed-volume bound without smooth intersections

Consider any subfamily for which all pairwise overlap components have matching fields. This holds for every family with connected pairwise joint exteriors. In particular it holds for all the convex candidates of any one datum: any two have overlapping interiors by the [overlap theorem](fiber-extrema.md); their union is star-shaped about an interior common point, so its exterior is connected. The full smooth fiber is finite, hence so is every subfamily.

Collect all distinct bounded complex-nonzero chambers occurring in these realizations. Two members of this collection with spatial intersection agree by the matching-germ argument. There are therefore \(s\le m\) distinct chambers \(A_1,\ldots,A_s\), with disjoint interiors, carrying fixed analytic germs. Each generator is encoded by the subset \(J\) of those chambers that it leaves free. Its exterior is precisely \(\operatorname{int}\overline{A_\infty\cup\bigcup_{j\in J}A_j}\), since the physical nonzero set is dense and the physical exterior is regular open. For any pair \(J,L\), the identity of Experiment 1 yields
\[
 \left|D_J\triangle D_L\right|
     =\sum_{j\in J\triangle L}|A_j|,\qquad
 |D_J|-|D_L|
     =\sum_{j\in L\setminus J}|A_j|-\sum_{j\in J\setminus L}|A_j|.
\]
Thus two distinct candidates with equal volume have symmetric-difference volume at least \(2v_k\), without any condition on their conormals or a common smooth inner or outer generator. Prescribed volume cuts out an antichain in this Boolean family; by the permutation proof of Sperner's inequality it contains at most \({s\choose\lfloor s/2\rfloor}\) members. In particular, if \(m\le1\) then any such equal-volume candidate is unique among the subfamily. Examples include the entire convex subfamily with known volume, or an arbitrary full family when the exact reconstruction verifies that every overlapping germ is compatible. If the \(s\) chamber volumes have distinct subset sums then the volume determines *every* member of the family. These conclusions continue to hold when the set of realized subsets is a proper subset of the Boolean cube.

**What worked.** Sector contacts and smoothness of Boolean combinations need no analysis for this bound. Only realized physical chambers and agreement on overlaps enter. It extends the [volume test for collared lattices](soft-volume-lattice-and-remote-radiation.md) to families where no union or intersection of competing solids is known to be admissible. **Limit.** For an arbitrary family, the same spatial chamber may be approached by incompatible sheets of analytic continuation in a bounded fluid pocket. Ordinary spatial packing across different candidates is justified here only after the overlap agreement test.

## Experiment 3. The topology necessary for disagreement behind a pair of solids

Write \(K_i=\overline D_i\). Use reduced Čech cohomology on compact sets and reduced singular homology on the open complements, with real coefficients. Compactify at infinity in \(S^n\). The number of bounded components of the joint exterior is the dimension of
\[
 \operatorname{coker}\big[
 \widetilde{\check H}^{\,n-2}(K_1)\oplus\widetilde{\check H}^{\,n-2}(K_2)
 \longrightarrow \widetilde{\check H}^{\,n-2}(K_1\cap K_2)\big].
\]
The arrow takes the difference of restrictions. Indeed the cokernel is \(\widetilde{\check H}^{n-1}(K_1\cup K_2)\) by the compact-set Mayer–Vietoris sequence, since the individual exteriors are connected and therefore \(\widetilde{\check H}^{n-1}(K_i)=0\). Alexander duality identifies the result with reduced degree-zero homology of the joint exterior. Working with Čech theory avoids any local-contractibility assumption on the intersection of the two smooth solids. This counts all bounded overlap components; disagreement can occupy any subset allowed by the PDE. [Compact-set duality and exact sequence, §3.1](https://www.math.stonybrook.edu/~jpardon/manuscripts/08_hilbertsmith.pdf)

For connected planar solids this cokernel is \(\widetilde{\check H}^0(K_1\cap K_2)\). Thus *any two nonconvex connected planar candidates with connected intersection* have matching fields on all overlap components. If the initial spectral packing budget is one, distinct members of such a pair must be strictly nested and differ in area by at least \(v_k\). Equivalently, incomparable connected planar candidates in that regime require a disconnected closed intersection. In three dimensions a nonzero new first-cohomology class in the intersection, outside the images from the two solids, is necessary for such an incomparable pair. For all \(n\ge3\), families in which each obstacle is a finite union of disjoint convex components also satisfy the matching condition: intersections split into finitely many disjoint compact convex pair-intersections, whose positive-degree Čech groups vanish. Component counts can vary. In two dimensions multiple convex components may produce cycles of overlaps and must be tested separately. [Related componentwise-convex core result](compulsory-common-core.md)

**What worked.** The cohomology of the intersection detects exactly when joint fluid pockets are topologically available. Combined with the volume identity, a low-budget incomparable pair requires both an intersection cohomology obstruction and a genuinely differing continued field. **Limit.** A nonzero cokernel does not guarantee differing fields there. This argument does not resolve strictly nested candidates.

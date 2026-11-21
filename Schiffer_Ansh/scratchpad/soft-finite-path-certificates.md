# Finite path certificates for all sound-soft generators, in every dimension

Fix the exact one-wave datum, a large connected open seed outside the common enclosing ball \(B\) where the total field is nonzero, and one rational base point in the seed. Allow exact analytic continuation of the measured total along a compact path, and saturation of a nonzero germ only along paths where it stays nonzero. Fix once and for all an enumeration of polygonal paths from the base point with finitely many rational vertices and rational endpoint. These choices depend on no unknown generator. Let \(M\) be the enclosure packing bound for the number of bounded complex-nonzero chambers of any admissible sound-soft generator, for example the explicit volume bound below. Here \(n\ge2\), wall regularity is \(C^2\), and the physical exterior is connected.

## Experiment 1. A candidate is completely specified by at most \(M\) integers

Starting from the far seed, compute its single-valued nonzero chamber \(A_0\). For path number \(j\) try ordinary analytic continuation **across any encountered zeros** along the given polygon. Retain the terminal germ only when this continuation exists and its value is nonzero. From that germ continue along every path on which the field stays nonzero. Retain the resulting open chamber \(A_j\) only if the continuations are single-valued on its projection and it is bounded inside \(B\). A failed continuation discards that path; two different paths can give the same chamber. No actual boundary parametrization, including a parametrization of a nodal set, enters this list.

For every admissible generator \(K\) there exist distinct indices \(j_1,\ldots,j_s\), \(s\le M\), such that
\[
      E_K=\operatorname{int}\overline{A_0\cup A_{j_1}\cup\cdots\cup A_{j_s}} .
\]
Indeed in its physical exterior choose any rational point in each bounded component of \(\{U_K\ne0\}\). Join the base point to it by a polygonal path with rational vertices lying in \(E_K\). Such paths exist by openness and connectedness, with positive clearance on the fixed compact path. The ordinary continuation along it yields that physical germ even when it crosses an unknown zero wall. From that germ any nonzero analytic path stays in \(E_K\) because a first physical wall would have zero trace, contradicting the nonzero continuation there. Conversely the given physical nonzero chamber is path connected and supplies all its germs. So the saturation is exactly that one physical chamber, and it is single-valued. Its volume is at least \(2\omega_n(j_{n/2-1,1}/k)^n\), since two independent real Dirichlet phases at \(k^2\) imply a sign-changing real eigenfunction and its two signs meet the Faber–Krahn bound. Thus one may use the integer part of the ratio of \(|B|\) to this last volume for \(M\). There is a single unbounded nonzero chamber. The union of all actual nonzero chambers is dense in \(E_K\) by analyticity; regular openness gives the formula. [Finite list and chamber bounds](finitely-many.md)

A proposed tuple is verified by constructing the complementary filled set from this formula, checking that it is an admissible nonempty solid, and comparing its forward far field with the input. The indices plus the exact germ operations and this check certify its geometry. It is harmless for an unphysical trial path to have continued through some candidate's material: the saturation it gives must still pass the full candidate check for any entry to be reported.

**What worked.** There is a countable path family chosen in advance, yet every compatible geometry needs only a bounded number of path indices. In particular no input trial shapes or bound on their boundary complexity is required. **Limit.** The largest index used by a real certificate has no bound here in terms of \(M\). The ordinary continuation and maximal nonzero chamber are exact continuum operations.

## Experiment 2. Monotone lists which eventually recover the entire fiber

For each \(N\), form all tuples of at most \(M\) indices in \(1,\ldots,N\) and keep the verified obstacles. The lists are nested by construction, and each list is finite. Every true generator eventually occurs by Experiment 1. Moreover the known soft finiteness theorem gives a **single finite \(N_*(F)\)** after which all of these lists are exactly the true fiber: take the maximum of the finitely many path indices in one certificate per generator. This enumeration gives no general detectable stopping index. A different finite tree terminates in every dimension using stronger exact frontier operations. The planar regular-arc method gives an alternative there. [All-dimensional finite search](soft-singular-frontier-cone-search.md) · [Planar terminating search](planar-soft-chamber-search.md)

The physical intermediate states of a chamber-at-a-time search also have an a priori combinatorial bound. If a known soft cardinality bound is \(L\), there are at most \(L\,2^M\) distinct realized unions of the initial and some bounded chambers, each union carrying its physical field. There are at most \(LM\) distinct bounded chamber germs with their full domains across all generators. These bounds count realized objects after identifying duplicates. They place no bound on how many inconsistent paths may be tried before obtaining them all. [Sharper bounds on \(L\)](soft-fiber-binary-bound.md)

**What worked.** Finiteness converts individual finite path witnesses into eventual exactness of a deterministic, shape-free exhaustion for every physical datum. **Limit.** Equality of two successive finite lists need not signal completion. No assertion here replaces the uniqueness question by choosing a preferred member of the list.

## Experiment 3. A disk continuation that fails despite every finite fit existing

The [Fourier-mode check](soft-path-continuation-mass.py) uses a genuine Helmholtz germ with angular modes
\[
  m!(2/k)^m J_m(kr)e^{im\theta}/\rho^m,\quad m=0,1,\ldots .
\]
On the source disk of radius smaller than \(\rho\) the series and its derivatives converge on compact subsets. A single-valued full-disk continuation must have exactly these modes by unique continuation and circular orthogonality. For a trial disk of radius \(R\) with \(kR<2\), the squared \(L^2\) mass of mode \(m\) lies between
\[
 \frac{\pi R^2}{m+1}(R/\rho)^{2m}
 \left(1-\frac{k^2R^2}{4(m+1)}\right)^2
 \quad\hbox{and}\quad
 \frac{\pi R^2}{m+1}(R/\rho)^{2m}.
\]
This follows from the alternating Bessel series after removing its first monomial and is an analytic inequality. The script evaluates the first 81 terms at \(k=\rho=1\). For \(R=0.75\) the resulting mass interval was [2.04179, 2.59709], while at \(R=1.25\) its lower end already exceeded \(5.46\times10^{14}\). For \(R<\rho\) the mass is bounded. At \(R=\rho\) it diverges logarithmically, while \(R>\rho\) gives exponential divergence. Every finite list of mode specifications still has a regular finite-sum solution. An extension through a compact path may be sought on a slightly larger open tube, so the full-disk endpoint does not impose an artificial boundedness condition at the edge of the final working tube. The example tests the analytic continuation operation; it is not assumed to be scattering data from a physical obstacle.

**What worked.** The increasing minimum norm detects a failure missed by exact solvability of every individual finite truncation. **Limit.** A large finite norm indicates cost, and by itself cannot certify divergence when no prior mass bound is available.

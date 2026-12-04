# Audit of the three-edge quantitative dipole argument

Let \(v\) be the fixed \(L^2\)-unit chamber quasimode in the unit disk. Its zero extension is zero on a radius-\(0.001\) ball in one dipole cell, and the chosen normalized protected dipole determines the same four canonical cells for all subsequent estimates. Starting at that cell, use the connected graph of physical links from the [spanning-link estimate](dipole-interface-links.md). This audit checks how the [interior continuation rate](dipole-interior-propagation.md) and [edge estimate](dipole-live-flux.md) compose. The input \(\delta\) is the excess of the *squared* chamber frequency over \(j_{1,2}^2\).

## 1. A uniform sufficient inverse rate inside a cell

For an integer \(p\ge1\) the desired whole-cell \(L^2\) norm is at most \(\tau=10^{-p}\). Suppose the seed has physical radius and center clearance at least \(10^{-42}\). The true starting ball satisfies this, and every link returns a new seed with this same lower bound independently of its requested mass. The interior formula takes \(d=10^{-2p-4}\). Set
\[
 L=\max(42,2p+4),\quad A(p)=10^{\,10^{4p+100}} .
\]
Then \(D\ge10^{-L}\), \(r=D/16\ge10^{-L-2}\), \(H=10^{-6}(D/2)^3\ge10^{-7-3L}\), and \(N=\lceil5/r\rceil\le81\,10^L\). The required \(\epsilon=\min(r,\tau/64)\) equals \(r\), since \(r\le d/16\). With \(T=(\tau/3000)^{2^N}\) we have \(\log_{10}(1/T)<(p+4)2^N\).

To apply the inverse interior estimate it is enough that the seed norm \(s\le rT/4\), and that \(\delta\le(TH^2r/600000)^2\). Both are implied if \(s,\delta\le10^{-A(p)}\). In fact both required inverse base-ten exponents are at most
\[
                   2(p+4)2^N+14L+44 < A(p).
\]
For a direct comparison, the left-hand side is at most \(30(p+L+4)2^N\). Its logarithm is less than \(N+2+ p+L\), which is below \(10^{L+3}\) and hence \(10^{4p+100}\). This also checks the placement of the two exponentiations in \(A\).

## 2. A uniform sufficient inverse rate across one link

For desired next-seed norm \(s=10^{-q}\), the link formula requests \(E=10^{-1100000}s^{1000}\), old whole-cell norm \(\le10^{-50}E^2\), and \(\delta\le10^{-600}E^{18}\). These respectively require inverse logarithms \(2\,200\,050+2000q\) and \(19\,800\,600+18000q\). Thus
\[
                        B(q)=20\,000\,000+20000q
\]
suffices for both. The output seed always has radius \(10^{-42}\), regardless of \(q,\delta\), the trace location, the orientation of the real dipole, or the direction in which the link was crossed. Analytic continuation in the conformal edge estimate enlarges the bound on the **amplitude** in a fixed chart disk. It introduces no tolerance-dependent shrinkage of the disk. The central circle and all straight arms have the same stated physical chart scale and endpoint clearance after a rigid rotation.

## 3. Count the stages, the total mass and the initial accesses

Let \(p_0=1\), \(p_{i+1}=B(A(p_i))\) for \(i=0,1,2\). Use the single spectral excess upper bound \(\delta\le10^{-A(p_3)}\), together with the standing endpoint regime. The true zero seed gives an old whole-cell norm below \(10^{-p_3}\). If a reached cell has norm at most \(10^{-p_j}\) with \(j\ge1\), ask an outgoing live edge for a seed of norm \(10^{-A(p_{j-1})}\). The old-cell exponent required is \(B(A(p_{j-1}))=p_j\), and the global \(\delta\) is smaller than both required excess bounds. Applying the interior rate to the returned seed gives whole-cell norm below \(10^{-p_{j-1}}\). Thus at most three crossings and four interior applications along any one rooted path suffice for a connected graph on four cells. The eigenfunction witnessing an edge can change from edge to edge. The quasimode \(v\) and protected dipole cannot change and do not change in this construction.

All four cells now have \(L^2\) norm at most \(0.1\). Their mutually disjoint union covers \(B\) up to sets of planar measure zero. Thus \(\|v\|_2^2\le4(0.1)^2=0.04\), contradicting \(\|v\|_2=1\).

**Initial access.** Fourteen strict cyclic conormal signs for one phase give eight distinct boundary-accessible nodal cells. There is also a sufficient version using only the twelve-sign tests for every phase. [Parity](rotating-wall-winding.md) supplies a phase with at least eight nodal domains and the strict twelve-sign test supplies seven distinct outer sign sectors in distinct cells of that phase. Faber–Krahn bounds the total by eight in the endpoint regime. If one cell lacks a known outer access, discard precisely that cell in constructing \(v\). Every retained cell then has a strict outer sector giving a path to infinity avoiding the discarded closure. Thus it avoids the filled discarded set, where the quasimode vanishes, as required by the [initial-ball argument](dipole-quasimode-transmission.md). The same reasoning does not follow from abstract lower nodal-domain counts without the physical outer accesses.

**What worked.** Backward selection of three targets fixes every spatial scale and amplitude tolerance before choosing \(\delta\). The norm contradiction is independent of the root, spanning tree, and orientation.

**Scope.** The composition gives a finite parametric expression for a positive squared-frequency interval. Its extremely small width should be kept as that expression. The Hausdorff tolerance used to transfer the physical boundary signs to true hosts is a separate existence constant.

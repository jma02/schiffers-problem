# A single wave separates a large rough enclosure and a buried disk limit on every bounded frequency band

Fix a smooth bounded planar reference solid \(Q\) with strictly positive boundary curvature and \(0\in Q^\circ\). There is a constant \(C_Q\) with this property. Choose a scale \(a>0\) and an interior disk \(B_r(c)\Subset aQ^\circ\) with \(a/r\ge C_Q\). Let \(D_j\) be smooth Jordan solids converging as filled compact sets in Hausdorff distance to \(aQ\). Let \(K_j\Subset D_j^\circ\) be smooth sound-soft solids with connected exterior. On a common ball suppose the zero-extended Dirichlet spaces of the chambers \(L_j=D_j^\circ\setminus K_j\) converge in Mosco sense to \(H^1_0(B_r(c))\).

**For every finite \(K>0\), all sufficiently large \(j\) have distinct full complex far fields for every single plane wave at every \(0<k\le K\) and every incident direction.** The scale requirement \(C_Q\) is independent of \(K\). The index after which separation holds can depend on \(K\) and the sequence. The disk may be perforated, the material may be disconnected and the enclosing walls may fold with unbounded curvature and length. The outer reference and limiting disk need no common symmetry. No rate of convergence or positive lower bound on the far-field difference is asserted.

## A single scale works at all limiting doublets

For every direction \(d\), on the positively curved reference wall choose the arc whose outward normals make angles between \(\pi/6\) and \(\pi/3\) on a specified side of \(-d\). Here \(-d\cdot\nu\ge1/2\) and \(|d\cdot\tau|\ge1/2\). The coordinate \(d\cdot x\) is monotone and sweeps width at least \(w=\pi/(12\max_{\partial Q}\kappa)>0\). On this compact family of strictly illuminated arcs the total-field conormal of \(Q\) at frequency \(t\) obeys
\[
 q_Q(x;t,d)=t e^{it d\cdot x}\big(2i\,d\cdot\nu(x)+o(1)\big).
\]
The error tends to zero uniformly in \(d\) as \(t\to\infty\). Fix \(t_0(Q)\) making its absolute value less than \(1/2\) after factoring out \(t e^{itd\cdot x}\). Sampling successive extrema of any projected leading oscillation gives a cyclically alternating list of even length at least \(tw/\pi-3\), by dropping endpoints if needed. The scale relation for \(aQ\) gives the same signs there at physical frequency \(k=t/a\). [Melrose and Taylor](https://www.sciencedirect.com/science/article/pii/0001870885900933) · [Illuminated-wall sign calculation](measured-wall-signs-at-a-hidden-disk-resonance.md)

At any disk doublet write \(kr=j_{\ell,b}\) with \(\ell\ge1\). Then \(kr\ge j_{1,1}\) and \(\ell<kr\), the latter by the polar Dirichlet energy of a mode of order \(\ell\). It suffices to take
\[
         C_Q=\max\{t_0(Q)/j_{1,1},\,4\pi/w\}.
\]
Indeed \(ka\ge t_0(Q)\) and \(kaw/\pi-3\ge4kr-3>2\ell\) at every disk doublet. Thus the smooth limiting enclosure supplies at least \(2\ell+2\) strictly alternating samples even at the first such level. The optical threshold in this expression is qualitative.

## Maintaining the order on folded walls

Suppose there are matches along a subsequence with \(0<k_j\le K\). Pass to \(k_j\to k\) and \(d_j\to d\). At every match there are two independent real Dirichlet chamber modes at \(k_j^2\). Their orthonormalized zero extensions converge strongly in \(H^1\) on a subsequence to an orthonormal disk pair by Mosco compactness and their energy identities. This excludes \(k=0\) and every simple or nonresonant limit. At the remaining \(kr=j_{\ell,b}\), the current of the two modes gives a loop in the actual fluid forcing every physical wall phase to have at most \(2\ell\) strict alternations for all large \(j\). [Proof for moving enclosing walls](all-wall-phases-for-a-perforated-disk-limit.md)

For detail on the exterior step, let \(g_j\) map the outside of \(D_j\) conformally onto the outside of the unit disk, with the usual positive normalization at infinity, and let \(g\) be the limiting map for \(aQ\). Filled Hausdorff convergence of these Jordan solids gives exterior kernel convergence and locally smooth convergence of the maps. Exterior Dirichlet spaces also converge in Mosco sense on a fixed truncation ball. The planar complementary Hausdorff stability theorem applies because each solid is connected. One may use homogeneous Dirichlet conditions at the truncation circle in that theorem, then use a cutoff equal to one near the obstacles to obtain the version allowing free traces at the truncation circle. For a two-sided tubular sandwich the same conclusion follows directly from the trace and test-recovery conditions. The exterior variational equation with its outgoing Dirichlet-to-Neumann condition then gives strong \(L^2\) convergence of the zero-extended totals \(U_j\) to \(U\) in a fixed observation ball and \(C^1\) convergence on its wall, taking the truncation circle farther out. [Planar domain stability](https://arxiv.org/abs/1311.6757) · [Outgoing exterior compactness](mosco-stability-of-nonzero-chambers.md)

For a smooth angular test \(h\) lift its bounded harmonic Poisson extension to the physical exteriors as \(b_j=P[h]\circ g_j\). Green's second identity on the observation ball \(B\) gives
\[
 \int_{\partial D_j} h(g_j)\,q_j\,ds
 =\int_{\partial B}(b_j\partial_r U_j-U_j\partial_r b_j)\,ds
       + k_j^2\int_{B\setminus D_j}b_jU_j\,dx .
\]
The reporting-circle terms converge, and \(|b_j|\le\|h\|_\infty\). In the volume term replace \(U_j\) by the extended \(U\), with an \(L^1\)-small error. On compact subsets of the limiting exterior the harmonic tests converge to \(P[h]\circ g\). Exhaustion of the remainder uses the integrability of \(U\) and its zero value in the limiting solid. Thus the actual conormal integrals converge to the corresponding reference integrals. Choose nonnegative tests on disjoint ordered angular intervals around the \(2\ell+2\) reference signs. Each test integral has the required strict sign for all large \(j\), so its physical interval contains a point of that sign. The conformal boundary maps are homeomorphisms and preserve the cyclic order through every fold. This contradicts the shell bound and proves separation on the entire bounded band. [Earlier proof of order preservation](../Schiffer_Ansh/scratchpad/hausdorff-harmonic-signs.md) · [Variation-norm version](strong-conormal-convergence-in-exterior-harmonic-coordinates.md)

The linear estimate \(2\ell<2kr\) is what permits a fixed scale ratio at arbitrarily high radial indices and across all angular orders. A nodal-domain bound using the full number of disk eigenvalues below \(k^2\) grows quadratically in \(kr\). For examples of oscillatory outer walls and perforated pockets with an actual double eigenvalue, the cell construction works with the radius-two outer circle replaced by any fixed larger circle. [Exact resonant examples](rough-enclosures-with-perforated-resonant-pockets.md)

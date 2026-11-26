# Wall sign changes for several buried disk resonators

Let \(D\) be a bounded smooth planar Jordan solid. Let \(B_i=B_{r_i}(c_i)\), \(1\le i\le m\), have disjoint closures compactly contained in its interior. For smooth sound-soft solids \(K_j\Subset D^\circ\) with connected exteriors, set \(L_j=D^\circ\setminus K_j\). Assume
\[
 B_{r_i-\eta_j}(c_i)\subset L_j\quad(1\le i\le m),\qquad
 \left|L_j\setminus\bigcup_iB_i\right|\longrightarrow0,\qquad
 \eta_j\downarrow0 .
\]
Suppose the full complex far fields of \(D\) and \(K_j\) agree for a traveling plane wave with \((k_j,d_j)\to(k,d)\), \(k>0\). Let \(q_D\) be the outer normal derivative of the physical total of \(D\) at \((k,d)\). For a real boundary function let \(\operatorname{var}\) be the supremum of the even sizes of its strictly alternating cyclic sample lists, with value zero for a function of one sign.

Fix any real quadrature \(\Re(e^{-i\alpha}q_D)\). There is a nonempty set \(A\) of disks resonant at \(k\) for which
\[
 \operatorname{var}_{\partial D}\Re(e^{-i\alpha}q_D)
 \ \le\ 2\sum_{i\in A} l_i+2(|A|-1)+2\sum_{i\notin A} C_i .
 \tag{1}
\]
Here \(k r_i=j_{l_i,b_i}\) on \(A\), including \(l_i=0\) for radial modes, and
\[
 C_i=\min\!\left\{N_i(k^2),\
       \left\lfloor\frac{k^2r_i^2}{j_{0,1}^2}\right\rfloor\right\},
\]
where \(N_i\) counts Dirichlet eigenvalues of \(B_i\) at or below its argument with multiplicity. The set \(A\) is the support in disks of a subsequential limit of this quadrature after one normalization on the whole shell. Different phases may have different supports. Maximizing (1) over nonempty subsets of the resonant disks gives a test from the radii alone. If the full union has fewer than two modes at \(k^2\), the two independent shell quadratures already exclude a match.

At the first dipole of **\(m\) equal disks**, every real quadrature has **at most \(4m-2\) cyclic sign changes**. Indeed \(l_i=1\) on each active disk and \(C_i\le 2\) on every other disk, since \(j_{1,1}=3.83170\ldots\) and \(j_{0,1}=2.40483\ldots\). Thus \(4m\) strictly alternating samples of a single quadrature exclude a match, even if its mass tends to zero on several disks. For two equal disks the test needs eight samples. Any number of additional disks with \(kr_i<j_{0,1}\) costs zero. More generally one arbitrary disk doublet of order \(l\), with every other disk below its ground frequency, retains the bound \(2l\) at every radial index. [Bessel zero tables](https://www.usna.edu/MathDept/_files/documents/resources/usna-mathtables.pdf)

## Cuts in the disks with nonzero limiting amplitude

At a match, the true total field of \(K_j\) vanishes on both the enclosing and material walls. Normalize its chosen real phase \(u_j\) in \(L^2(L_j)\) and extend by zero to \(D\). Its Dirichlet energy is \(k_j^2\). The underlying real and imaginary fields are independent on the shell by unique continuation and the traveling incident wave at infinity. Bounded energy gives strong subsequential \(L^2(D)\) convergence to \(u\) of mass one. The area hypothesis and strong convergence force \(u=0\) outside the disks. Its restriction belongs to \(H^1_0(B_i)\) on each disk, by the trace theorem. Each compact interior test eventually lies in the fluid, so \(u|_{B_i}\) solves the Dirichlet eigenproblem at \(k^2\), with smooth local convergence. The same compactness applied to an orthonormal shell pair gives the multiplicity condition. On every disk with nonzero limit, separation of variables and the absence of common positive zeros of distinct integer Bessel orders give the single angular order \(l_i\). [Single-disk compactness and phase normalization](measured-wall-signs-at-a-hidden-disk-resonance.md) · [Bessel zeros](https://dlmf.nist.gov/10.21)

For each \(i\in A\) choose \(s_i<r_i\) close enough to \(r_i\) that \(J_{l_i}(k s_i)\ne0\), and the annulus \(s_i<|x-c_i|<r_i\) has first Dirichlet eigenvalue strictly above \(k^2\). The latter follows from its area tending to zero and Faber–Krahn. On the circle of radius \(s_i\), the limiting mode is a nonzero multiple of \(\cos(l_i\theta-\beta_i)\) for \(l_i>0\), and a nonzero constant for \(l_i=0\). Local \(C^1\) convergence bounds the strict sign variation of \(u_j\) on this circle by \(2l_i\) for all sufficiently large \(j\). Cut out these closed inner disks, leaving \(R_j\). The other disks need no cut.

## Counting sign domains that miss every cut

Consider a connected component of \(\{u_j>0\}\) or \(\{u_j<0\}\) in \(R_j\). If its closure reaches a nonzero point of a cut, that sign component has access to a same-sign open interval of the cut, by local continuity and the free collar there. Every other such component \(V\) has zero boundary values on its whole frontier. Then \(|u_j|\mathbf1_V\) is a nonnegative Dirichlet function on \(R_j\). Truncation at positive levels gives the zero extension across the frontier, and the eigenfunction identity tested on this restriction gives Rayleigh quotient \(k_j^2\).

At most \(\sum_{i\notin A} C_i\) components of the latter type occur for all sufficiently large indices of this subsequence. Otherwise select that number plus one along a further subsequence, and normalize each signed restriction to a nonnegative function of mass one. These functions have disjoint supports up to null sets and bounded energies \(k_j^2\). Their strong \(L^2(D)\) limits are still nonnegative, pairwise disjoint almost everywhere, of mass one, and have energy at most \(k^2\). Each belongs to the direct sum of the Dirichlet spaces on the uncut disks and on the thin annuli of the cut disks. Indeed its zero extension vanishes on all the removed cores and outside the limiting disk union, and all limiting boundaries are smooth and separated.

For each limit, at least one uncut disk with positive mass has local Rayleigh quotient at most \(k^2\), by summing the component energies and using the strictly larger annulus ground energies. Assign the limit to one such disk. In any one disk the assigned restrictions have disjoint nonzero sets. Their gradients are disjoint almost everywhere as well, since a Sobolev gradient vanishes almost everywhere on the zero set of its function. Their span has Rayleigh quotient at most \(k^2\), giving the upper count \(N_i(k^2)\) by min–max. Also every assigned function has nonzero set of area at least \(\pi j_{0,1}^2/k^2\), by symmetric decreasing rearrangement of its zero extension. These areas fit inside \(\pi r_i^2\), giving the floor in \(C_i\). This proves the asserted count. The amplitude of \(u_j\) in an uncut disk may decay arbitrarily fast relative to its global normalization. The energy identity used here is for restrictions with zero data on their entire frontiers. [Faber–Krahn and rearrangement](https://talus.maths.usyd.edu.au/u/daners/publ/abstracts/krahn/krahn.pdf)

## Routing to several inner boundaries

Take any finite cyclic list of strictly alternating nonzero wall samples at the limit. For large \(j\) these signs persist in the conormal at \((k_j,d_j)\) by continuity for the fixed enclosing obstacle. At a match the normal derivative of \(u_j\) there is a positive multiple of that physical quadrature. Hence the samples enter the corresponding sign domains in \(R_j\), up to the one overall reversal from the inward direction.

Route each wall entrance to a target. A sign domain reaching a cut uses an open interval of one such cut. For each incident sign domain missing the cuts choose a tiny closed disk in its interior as an additional target of constant sign. The paths can be taken disjoint. Within each sign domain join its finitely many entrances to one target interval by a tree, then run disjoint parallel arcs to distinct target points in a small regular neighborhood. For an additional disk one can first form the tree with a single interior stem and place its tip at that disk. Different sign domains are disjoint, and their target intervals on any one cut can be chosen disjoint. [Detailed single-target construction](sign-changes-from-a-pocket-to-the-measured-wall.md)

Suppose \(h\) distinct target disks are used. The wall samples assigned to them form a noncrossing partition of the cyclic list. In fact the routes for any one disk can be joined through the filled disk, and the resulting connected sets for different disks are disjoint. Interlacing wall terminals for two disks would contradict planar separation. For each disk, its subsequence of wall terminals has the same cyclic order up to reversal as the target endpoints on its rim. This follows by filling the other target disks and cutting the resulting annulus along one spanning arc.

For any signed cyclic word partitioned into \(h\) noncrossing blocks, its number of sign changes is at most the sum of the cyclic sign changes within the blocks plus \(2(h-1)\). For \(h>1\) there is a block consecutive in the remaining cyclic order. To see this, cut the list at any gap and take a block with smallest linear span. A block occupying a gap between its consecutive elements would lie completely in that gap by noncrossing, contradicting minimality. Deleting the consecutive block loses at most its own cyclic variation plus the two transitions to its neighbors. Induction proves the bound, including for singleton and constant-sign blocks. Two constant blocks of opposite sign already need the additive two.

Each used cut contributes at most \(2l_i\) internal changes. The additional constant-sign targets contribute zero, and \(h\le |A|+\sum_{i\notin A}C_i\). Applying the word bound gives (1). On compact positive frequency bands the exclusion from a strict sample violation transfers to sufficiently advanced pairs by the usual subsequence argument, whenever the test rejects every allowed limiting frequency and direction.

## Perforations inside several disks

Replace the geometric hypotheses by Mosco convergence of \(H^1_0(L_j)\) to the Dirichlet space on the disk union, using zero extensions in \(H^1_0(D^\circ)\). **The same \(4m-2\) bound at the first dipole of \(m\) equal disks holds for every physical phase.** In fact one can leave all disks uncut. The count of sign domains missing the cuts then applies to every wall-incident sign domain. Its proof uses only the weak Mosco condition to place each unit-mass limit in the limiting disk union. The assignment by Rayleigh quotients puts at most two such domains on each equal disk and zero on each subthreshold satellite. Treat all the domains as individual constant-sign targets. The noncrossing estimate gives at most \(2(2m-1)\) alternating samples.

At general disk levels there is also a common bound on all phases. Take the two strong \(H^1\) limits of an orthonormal shell pair, and let \(P\) be the indices of the disks on which the two restrictions are linearly independent. The equality of energies giving strong convergence follows by the Mosco eigenfunction argument. Then
\[
 \sup_\alpha \operatorname{var}_{\partial D}\Re(e^{-i\alpha}q_D)
 \le 2\sum_{i\in P}l_i+2(|P|-1)+2\sum_{i\notin P}C_i.
 \tag{2}
\]
For each \(i\in P\) a fixed invertible real change of the two basis functions expresses its limiting pair locally as \(g_i(\rho)(\cos(l_i\theta),\sin(l_i\theta))\). The stream-function construction for a perforated disk is local to a thin annulus, and therefore gives a fluid Jordan curve there on which every real quadrature has at most \(2l_i\) zeros. It encloses a fixed smaller concentric disk and the reference annulus remaining outside that smaller disk has ground energy above \(k^2\). One may use a different change of basis at each disk since each curve controls every combination of the original pair. After finitely many subselections all cuts exist simultaneously. Normalized sign domains missing all these cuts have weak limits supported on the uncut disks and on the thin fixed annuli of the cut disks, by the weak Mosco condition and vanishing on the enclosed smaller disks. The preceding assignment and routing then give (2), including \(P=\varnothing\). A one-dimensional projection of the physical mode plane onto a disk is permitted and that disk enters through \(C_i\). If only one disk is resonant and all others are subthreshold, its projected plane has rank two, so the \(2l\) test at every radial index persists under these perforations. [Stream functions and the winding estimate](all-wall-phases-for-a-perforated-disk-limit.md)

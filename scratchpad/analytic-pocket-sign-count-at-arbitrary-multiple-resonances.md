# Wall sign changes at arbitrary multiple eigenvalues of an analytic pocket

Let \(P\) be a bounded planar Jordan domain with regular real analytic boundary. Let \(D_j\) be smooth Jordan enclosures in a common ball \(B\), and let \(K_j\Subset D_j^\circ\) be smooth sound-soft solids with connected exterior. Put \(L_j=D_j^\circ\setminus K_j\). Assume the zero-extended spaces \(H^1_0(L_j)\) converge in Mosco sense in \(H^1_0(B)\) to \(H^1_0(P)\). Assume also that every compact subset of \(P\) lies in \(L_j\) for all sufficiently large \(j\).

Suppose there are full complex far-field matches of \(K_j,D_j\) for one traveling plane wave per experiment, with \(k_j\to k>0\) and arbitrary incident directions. Then \(k^2\) is a multiple Dirichlet eigenvalue of \(P\). For its real eigenspace \(E\) define
\[
  Z(P,k)=\max_{0\ne f\in E}
     \sum_{s\in\partial P:\,\partial_\nu f(s)=0}
                   \operatorname{ord}_s(\partial_\nu f).
\]
The order is the vanishing order in an arclength parameter on the boundary circle. For every sufficiently large \(j\), **every real phase of the actual enclosing conormal** obeys
\[
 \operatorname{var}_{\partial D_j}\Re(e^{-i\alpha}q_{D_j}(\cdot;k_j,d_j))
           \le Z(P,k)\le C_P k.                                      \tag{1}
\]
Here variation is the largest even number of cyclically ordered, strictly alternating nonzero samples, with value zero for a field of one sign. A single exterior quadrature exceeding the bound excludes a match. The estimate concerns the limiting frequency \(k\); it uses no convergence of the enclosing walls or of their conormals.

## The Dirichlet conormal with multiplicities

An eigenfunction of the analytic pocket has an analytic conormal \(h=\partial_\nu f\). Boundary Cauchy uniqueness gives \(h\not\equiv0\). Toth and Zelditch bound the number of complex zeros of its analytic continuation to a fixed small annulus around the parameter circle by \(C_P k\). Section 7 applies their holomorphic growth estimate and Proposition 10 directly to the Dirichlet normal derivative. The auxiliary hypothesis in their treatment of Neumann boundary critical points is specific to a tangential derivative. The proof of Proposition 10, equations (4.2)–(4.5), uses the zero measure of \(\log |h^{\mathbb C}|\). A zero of order \(m\) contributes mass \(m\) in the usual normalization. Thus the real zeros counted with their **full multiplicities** satisfy the same bound. The growth estimate is homogeneous in the boundary data, with constants depending on the domain, so it applies to every real linear combination within a multiple eigenspace. The integer maximum defining \(Z(P,k)\) exists. [Toth and Zelditch, *Counting nodal lines which touch the boundary of an analytic domain*, §§4 and 7](https://sites.math.northwestern.edu/zelditch/Preprints/NevanbdyzerosJDGrev.pdf)

## A separate inner curve may be chosen for each limiting phase

At a match the native field of \(K_j\) has zero Dirichlet data on both walls of \(L_j\). Its two real quadratures are independent shell eigenfunctions. A vanishing real combination in an open fluid set would continue throughout the connected exterior of \(K_j\), contradicting the incident traveling wave and decay of the scattered field at infinity. Normalizing any chosen physical quadrature \(u_j\) to have shell mass one therefore makes sense and preserves its conormal signs. The extensions have energy \(k_j^2\). Compactness in \(L^2(B)\), weak Mosco closure, and the eigenfunction equation tested with strong Mosco recovery sequences give a subsequential limit \(f\in E\) of mass one. Applying this to an orthonormal basis of the physical two-plane gives two orthonormal pocket modes. On every compact subset of \(P\), eventual fluid inclusion and interior elliptic estimates give \(u_j\to f\) in all \(C^m\) norms along the chosen subsequence.

Parametrize the pocket wall by periodic arclength \(\gamma(s)\), and let \(\Gamma_t\) be its inner parallel \(\gamma_t(s)=\gamma(s)-t\nu(s)\). For all sufficiently small positive \(t\), this is a smooth Jordan curve bounding a core \(P_t\Subset P\). As \(t\downarrow0\),
\[
                 t^{-1}f(\gamma_t(s))\longrightarrow -h(s)
                 \qquad\text{in every }C^m(\mathbb R/|\partial P|\mathbb Z).
\]
Choose the origin of arclength away from all zeros. Around each zero of order \(m\), take a small closed interval on which \(h^{(m)}\) has a strict sign, with the zero in its interior and the intervals disjoint. On the remaining compact arcs \(|h|\) has a positive lower bound. First choose a sufficiently small fixed \(t\), then take \(j\) large on this subsequence. The corresponding strict inequalities then hold for \(t^{-1}u_j(\gamma_t)\) with the signs of \(-h\). On an interval associated to order \(m\), more than \(m\) distinct zeros would force a zero of the \(m\)-th derivative by Rolle's theorem. On the remaining arcs there are no zeros. This proves
\[
          \#\{s:u_j(\gamma_t(s))=0\}
             \le \sum_{h(s)=0}\operatorname{ord}_s h.
\]
A double zero may split into two, both of which this bound includes. The periodic seam contributes no extra endpoint. If \(h\) has no zeros, the fixed parallel has one sign throughout.

### Transverse parallels for the reference mode

In fact every sufficiently small inward parallel cuts the nodal set of \(f\) in exactly \(\sum_s\operatorname{ord}_s h\) transverse points. To see this, use analytic boundary regularity and extend the analytic germ across the wall, equivalently by analytic Cauchy data in boundary coordinates. At a zero place the tangent on the real axis with the inward normal pointing up. If the first nonzero homogeneous Taylor term of \(f\) has degree \(d\), the Helmholtz equation makes it harmonic. The zero boundary trace makes it vanish on the tangent axis, so it is \(c\,\Im (x+iy)^d\), with \(c\ne0\). Its normal derivative on the curved wall has leading term \(\pm cd\,s^{d-1}\). Corrections from the curved wall, rotating normal, and higher Taylor terms are all \(O(s^d)\). Thus \(d=m+1\) at a zero of conormal order \(m\).

In polar coordinates the analytic extension of \(r^{-d}f(r\cos\theta,r\sin\theta)\) to \(r=0\) has value \(c\sin(d\theta)\). All its angular zeros are simple. The implicit function theorem gives one smooth nodal arc at each limiting ray, and uniform nonvanishing away from the rays accounts for every root near the point. The two arcs tangent to the wall coincide with its two Dirichlet arcs by uniqueness of the angular root. The \(m\) interior arcs depart at angles \(a\pi/(m+1)\), \(1\le a\le m\). Inward distance to the curved wall increases along each arc with initial radial derivative \(\sin(a\pi/(m+1))>0\). Each therefore crosses every sufficiently close inner parallel once, transversely, at a regular zero of \(f\). Away from these finitely many germs the nonzero conormal gives a zero-free inner collar locally, uniformly on compact arcs. This accounts for the entire parallel. In particular the pocket collar outside such a core contains no interior singular nodal points. Local \(C^1\) convergence on a fixed such parallel suffices for the clear-core trace count.

## From the curve to the measured wall

Choose \(t\) above small enough that \(\lambda_1(P\setminus\overline P_t)>k^2\), by Faber–Krahn and the vanishing collar area. Compact survival puts the curve and its core in the actual fluid eventually. Write \(R_j=L_j\setminus\overline P_t\). Then
\[
            \liminf_{j\to\infty}\lambda_1(R_j)
                         \ge\lambda_1(P\setminus\overline P_t)>k^2.
\]
Indeed, unit-mass bounded-energy nearly minimizing tests extend by zero into \(H^1_0(L_j)\). A strong \(L^2(B)\), weak \(H^1(B)\) limit belongs to \(H^1_0(P)\) by Mosco closure, and vanishes on \(P_t\). The smooth core and outer pocket give zero traces for its restriction to the collar. Lower semicontinuity proves the inequality.

A nonzero outer conormal sample enters a nodal domain of the physical quadrature of opposite sign in \(R_j\). That domain must reach an open interval of its sign on \(\Gamma_t\). Otherwise its signed restriction, extended by zero, belongs to \(H^1_0(R_j)\) by truncation at positive levels and has Rayleigh quotient \(k_j^2\), contradicting the strict gap. Route a finite alternating list to distinct matching points of \(\Gamma_t\) by disjoint arcs within these domains. For several entrances in one domain join them to one accessible target interval by an embedded tree and run disjoint paths in a small regular neighborhood of the tree. Disjoint spanning arcs in the annulus between \(\partial D_j\) and \(\Gamma_t\) preserve cyclic order up to reversal. Hence the outer list forces at least as many distinct zeros on the closed inner curve. [Detailed sign-routing argument](sign-changes-from-a-pocket-to-the-measured-wall.md)

If (1) failed for infinitely many indices, select a violating phase at each of them before taking the normalized eigenfunction subsequence. The preceding argument contradicts those violations. It permits the limiting eigenfunction and the inner parallel to depend on that subsequence.

## Compact bands and scaling

On any fixed compact positive frequency band \(I\), the set of multiple pocket frequencies in \(I\) is finite. If it is empty, all sufficiently advanced pairs are distinguished throughout \(I\). Otherwise their matching experiments in \(I\) eventually satisfy (1) with the maximum of \(Z(P,\kappa)\) over these frequencies. This follows by taking a converging subsequence of any contrary sequence of wavenumbers. For \(P=c+aP_0\), similarity gives \(Z(P,k)=Z(P_0,ak)\le C_{P_0}ak\). Thus the linear coefficient scales with the pocket.

For a smooth Jordan pocket there is a second estimate available from its spectrum,
\[
                    Z(P,k)\le 2\,\#\{n:\lambda_n(P)<k^2\},
\]
where the Dirichlet eigenvalues in the count repeat according to multiplicity. The boundary nodal structure theorem gives exactly \(m\) interior nodal half-arcs at each conormal zero of order \(m\), with distinct nontangential directions. Thus the transverse parallel argument and the first inequality of (1) also hold for a \(C^\infty\) pocket. For a single mode, add the pocket wall to its nodal graph and count its faces. If \(F\) is its number of nodal domains and \(b\) is the number of components of that graph including the wall, Euler's formula gives \(F=b+\tfrac12\sum_v(\deg(v)-2)\). At a boundary zero the degree is \(m+2\), and every interior vertex has degree at least two. Consequently the sum of conormal orders is at most \(2(F-1)\). Courant bounds \(F\) by the first spectral index at the eigenvalue, proving the estimate. At any double second eigenvalue this gives two strict cyclic alternations directly. [Hoffmann-Ostenhof, Michor and Nadirashvili, *Bounds on the multiplicity of eigenvalues for fixed membranes*, §§2.1, 2.2, 2.5 and Proposition 2.8](https://www.mat.univie.ac.at/~michor/eigenval.pdf)

The fixed-curve argument uses survival of compact interior sets to obtain high tangential derivative control on the curve. Pure Mosco convergence can allow holes to cross any particular parallel. For a smooth Jordan pocket, one can transfer each transverse crossing by constructing an arc in the fluid with a local auxiliary Helmholtz solution. This extends the bound by \(Z(P,k)\) to arbitrary Mosco approximants. [Transfer by local currents](transferring-nodal-crossings-through-perforated-planar-pockets.md)

## A purely spectral bound for rough or disconnected Mosco limits

Let \(P\) now be any bounded open set with the same Mosco convergence in a common ball. Its components can have rough boundaries. Write \(N_<\) for the number of Dirichlet eigenvalues of \(P\) strictly below \(k^2\), with multiplicity, and \(r\) for the number of its connected components having \(k^2\) as a Dirichlet eigenvalue. Compact resolvent in the ball makes both numbers finite, even if there are infinitely many components. Along a sequence of matches, the two-plane compactness argument gives \(r\ge1\). Every sufficiently late actual wall phase satisfies
\[
             \operatorname{var}_{\partial D_j}\Re(e^{-i\alpha}q_{D_j})
                         \le 2(N_<+r-1).
\]
For a connected limit this is \(2N_<\). The estimate uses only the weak Mosco condition for its nodal-domain tests. It allows the eigenvalues in a multiple cluster to split as the chambers vary.

Indeed, \(2p\) strictly alternating cyclic wall samples enter at least \(M=p+1\) distinct nodal domains. The partition of the samples by their nodal domains is noncrossing on the Jordan wall, since connecting arcs in separate domains cannot cross. For a direct count, connect each block by noncrossing monochromatic diagonals forming a tree in the cyclic polygon. With \(b\) blocks the forest cuts the polygon into \(1+2p-b\) faces. Each face contains at least one polygon edge, since the diagonals form a forest, and the number of polygon edges on that face is even, since exactly these edges reverse sign. Thus \(2p\ge2(1+2p-b)\). For \(p=1\) the two opposite signs already give two domains. [Planar wall alternations and the noncrossing count](../Schiffer_Ansh/scratchpad/planar-sign-changes-and-angular-leakage.md)

Suppose a fixed \(2p\) occurs infinitely often, allowing the physical phase to vary. Choose \(M\) of those nodal domains on each member, and independently normalize the unsigned restrictions of its real shell mode on them to have mass one. A nodal restriction extended by zero has Dirichlet energy \(k_j^2\), by truncation and testing the eigenfunction identity. After subselection these restrictions converge weakly in \(H^1\), strongly in \(L^2\) and almost everywhere to nonnegative unit functions \(w_1,\ldots,w_M\) in \(H^1_0(P)\). Their nonzero sets are pairwise disjoint up to null sets. Their gradients have zero pairwise products almost everywhere, since a Sobolev function has zero gradient almost everywhere on its zero set. Consequently every member of \(W=\operatorname{span}\{w_1,\ldots,w_M\}\) has Rayleigh quotient at most \(k^2\).

Let \(V\) be the subspace of \(W\) orthogonal to the entire spectral subspace below \(k^2\). Then \(\dim V\ge M-N_<\). The spectral expansion forces every member of \(V\) to be a \(k^2\) eigenfunction. On each resonant component of \(P\), the restriction of \(V\) has dimension at most one. In fact, take \(v=\sum a_i w_i\) nonzero there, and choose \(i\) with \(a_i\ne0\) and \(w_i>0\) on a set of positive measure in this component. For every \(z=\sum b_iw_i\in V\), the eigenfunction \(a_i z-b_i v\) vanishes on that set. Interior analyticity forces it to vanish throughout the component. On all nonresonant components every member of \(V\) vanishes. Hence \(\dim V\le r\), and \(p+1\le N_<+r\), as claimed. Taking a fixed violating even sample count proves the eventual bound simultaneously in every phase.

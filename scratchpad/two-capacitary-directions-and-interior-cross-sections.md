# Two capacitary directions are necessary for a buried rival

Let \(H\) be a bounded connected Lipschitz domain with connected exterior in \(\mathbb R^n\), \(n\ge2\). Fix \(k>0\) and any one incident traveling plane wave. The data are its full complex sound-soft far field. Let \((\lambda_i,\phi_i)\), \(1\le i\le N\), be all real \(L^2\)-orthonormal Dirichlet modes of \(H\) **strictly below** \(k^2\). Eigenvalues at \(k^2\), of any multiplicity, do not enter.

For a relatively closed mask \(F\subset H\), let \(h_i^F\) minimize Dirichlet energy in \(\phi_i+H^1_0(H\setminus F)\), with functions extended by zero. This uses the physical vanishing condition quasi-everywhere. Form the real positive semidefinite matrix
\[
 w_i^2=\lambda_i(1-\lambda_i/k^2),\qquad
 M(F)_{ij}=\frac{\int_H\nabla h_i^F\cdot\nabla h_j^F}{w_iw_j}.
 \tag{1}
\]
If a nonempty regular closed solid \(K\subsetneq\bar H\) with connected exterior matches the filled \(\bar H\), **at least two eigenvalues of \(M(K\cap H)\) exceed one strictly**. In particular a mask with second largest eigenvalue at most one excludes every such \(K\) satisfying \(K\cap H\subset F\). With \(N<2\) this necessary condition is impossible. The static problems in (1) may be solved once for a whole family of buried candidates. The largest eigenvalue of the mask can be arbitrarily large in this test.

Put \(D=H\setminus K\). A bounded connected discrepancy component carries two independent real Dirichlet eigenfunctions at \(k^2\), the quadratures of the smaller obstacle's native total. Its zero extensions give two modes of \(D\), since the discrepancy components for this nested pair are components of \(D\). This argument includes irregular native boundaries. Every Dirichlet eigenvalue of \(D\) is strictly above the same indexed eigenvalue of \(H\). At equality, some nonzero combination of the first extended modes of \(D\), orthogonal to the lower \(H\) modes, would be an \(H\) eigenfunction vanishing on an open ball of \(K\). Connected-domain continuation excludes this. Thus \(D\) has at most \(N\) eigenvalues at or below \(k^2\), and at most \(N-2\) strictly below it. [Variational discrepancy proof](finite-waves-for-arbitrary-regular-closed-solids.md) · [Strict eigenvalue comparison](one-wave-for-walls-in-an-inward-collar-at-any-frequency.md)

Let \(R_D\) be the inverse Dirichlet Laplacian of \(D\) extended by zero to \(L^2(H)\). With \(h_i=h_i^{K\cap H}\), energy orthogonality gives \(R_D\phi_i=(\phi_i-h_i)/\lambda_i\). Also \(\lambda_j(\phi_j,h_i)=(\nabla h_j,\nabla h_i)\). Therefore the compression of \(R_D-k^{-2}I\) to the \(N\) modes in (1) has matrix
\[
 {\rm diag}(\lambda_i^{-1}-k^{-2})
 -\left(\frac{(\nabla h_i,\nabla h_j)}{\lambda_i\lambda_j}\right)_{ij}.
\]
Congruence by \({\rm diag}((\lambda_i^{-1}-k^{-2})^{-1/2})\) turns this matrix into \(I-M(K\cap H)\). Even a nonnegative subspace of the compression has dimension at most \(N-2\). Otherwise some nonzero vector of that subspace is orthogonal to the strictly positive spectral subspace of \(R_D-k^{-2}I\), whose dimension is at most \(N-2\). Its Rayleigh form must vanish, making it a full \(R_D\) eigenvector at \(k^{-2}\). In particular it vanishes in the open native material. But it is a finite sum of the real analytic interior modes of \(H\), so that is impossible. This proves the strict threshold. The quadratic form of \(M(F)\) at \(b\in\mathbb R^N\) is the minimum extension energy of \(u_b=\sum b_i\phi_i/w_i\) from \(F\), and hence increases with the mask in form order. The same proof requires \(p\) matrix eigenvalues strictly above one whenever the measured native fields supply \(p\) independent real chamber modes.

## An explicit allowance for wall displacement and additional material

Take a closed carrier \(S\subset\bar H\), possibly of positive capacity in the middle of \(H\). If the restrictions of the lower modes to \(S\cap H\) have span of dimension at most one in the quasi-everywhere sense, then \(M(S\cap H)\) has rank at most one. For the following numerical estimate take Lipschitz zero-extended modes and assume their restrictions have rank at most one pointwise on \(S\). Choose a coefficient subspace \(V\) of codimension at most one on which every \(u_b\) vanishes everywhere on \(S\). Let \(B_0,B_1\) bound the uniform norm and global Lipschitz constant of all \(u_b\) for \(b\in V\), \(|b|=1\). Bounds using the sums of squared norms of the scaled modes suffice. Write \(S_0=S\cup\partial H\) and \(T_t=\{x\in H:\operatorname{dist}(x,S_0)\le t\}\). Take a ball \(Q\) strictly containing \(\bar H\), with \(C_Q=\lambda_1(Q)^{-1/2}\).

Every buried solid \(K\) satisfying \(K\cap H\subset T_h\cup A\) is distinguished from \(\bar H\) if
\[
 9 B_1^2 |T_{2h}|+(B_0+C_Q B_1)^2 {\rm cap}_Q(A)\le1.             \tag{2}
\]
Here \(A\subset Q\) may be any compact set. In particular a zero-volume interior carrier of positive capacity can have an entire fixed-width neighborhood available, with an additional explicitly bounded capacitary error.

Indeed take \(0\le\eta\le1\) equal to one on \(T_h\), zero beyond \(T_{2h}\), with Lipschitz constant \(1/h\). On \(T_{2h}\) one has \(|u_b|\le2hB_1\). For a condenser cutoff \(0\le\zeta\le1\) with value one on \(A\), use \(u_b\max(\eta,\zeta)\) as the extension on the mask. Its energy is bounded by the sum of the energies of \(\eta u_b\) and \(\zeta u_b\), by the Sobolev chain rule. The first is at most \(9B_1^2|T_{2h}|\). For the second, Poincaré on \(Q\) bounds the gradient norm by \((B_0+C_Q B_1)\|\nabla\zeta\|_2\). Infimize over cutoffs and apply the min–max characterization of the second largest eigenvalue on \(V\). When the carrier is just the external boundary the same formula works with \(V=\mathbb R^N\).

## One macroscopic internal cross-section with unknown filling on both sides

There is also a two-candidate statement allowing either solid to fill whole parts of the enclosure. Take \(H=(0,L)\times T\), with \(T\subset\mathbb R^{n-1}\) a bounded connected smooth cross-section and \(H\) having connected exterior. In the plane \(T\) is an interval. Let \(\mu_1<\mu_2\) be the first two Dirichlet eigenvalues on \(T\), counting multiplicity, and fix \(0<a<L\). Allow candidate walls in the \(h\)-neighborhood of
\[
 \partial H\ \cup\ (\{a\}\times\bar T),
 \qquad K\subset\bar H .
\]
At every prescribed \(0<k^2\le\mu_2+\pi^2/L^2\), for sufficiently small \(h>0\), **each traveling wave distinguishes all members of this class**. Some candidates can fill the left core, others the right core, both, or neither. The entire interior cross-section may be covered except for arbitrarily small openings. The longitudinal extent in wavelengths is unbounded over examples. The thickness is chosen for the given length, section and frequency. It also works throughout a small closed frequency interval immediately below the prescribed value.

Here is a finite spectral test for wall-free cores that proves the claim. In any enclosure \(H\) as above let \(P_1,\ldots,P_s\Subset H\) be pairwise disjoint connected Lipschitz cores with disjoint closures. For \(J\subset\{1,\ldots,s\}\) put
\[
 P_J=\bigcup_{j\in J}P_j,\qquad D_J=H\setminus\bigcup_{j\notin J}\bar P_j .
\]
A matching pair with both walls avoiding the cores has a discrepancy component \(C\) with two modes at \(k^2\). Each core is wholly in \(C\) or disjoint from it since the chamber frontier misses the core. For the occupied set \(J\), \(P_J\subset C\subset D_J\). If \(J\) is nonempty at least two indices must satisfy
\[
 \lambda_i(D_J)\le k^2\le\lambda_i(P_J).                         \tag{3}
\]
For all cores occupied the first inequality is strict, since the chamber misses an open ball of the nonempty native obstacle. For \(J\) empty, \(\lambda_3(D_\varnothing)\le k^2\) is necessary, since the ground state in \(C\) is simple. An empty candidate is distinguished by its nowhere-zero native plane. These tests can be evaluated on the fixed cores before either candidate is known.

For the single cross-section exhaust the two open half cylinders by nested connected interior cores. With neither core occupied the volume of \(D_\varnothing\) tends to zero, excluding this case by Faber–Krahn. With just one occupied, the inner and outer spectra in (3) converge to the spectrum of that same half cylinder. For the outer convergence, any bounded-energy sequence of zero extensions has a subsequential weak \(H^1_0(H)\) and strong \(L^2\) limit vanishing almost everywhere throughout the other open half. By the Lipschitz trace characterization it is a Dirichlet function on the retained half. Interior smooth tests give the reverse comparison. Min–max gives convergence of each level. At the prescribed energy at most one mode of a half cylinder is possible, since its length is strictly shorter than \(L\) and only the first transverse factor can enter. The bounded indices in a contrary sequence would yield two at that energy.

With both cores occupied the outer enclosure is \(H\). On its full strictly lower eigenspace only the first transverse factor occurs. Imposing zero trace at \(a\) costs at most one scalar condition, since every such trace is proportional to the transverse ground state. The resulting space of dimension at least \(N-1\) is strictly subcritical on the disjoint union of the two open halves. For large enough cores this union of cores likewise has at least \(N-1\) strictly subcritical modes, by exhaustion. Thus the strict form of (3) can have at most one index. If \(N\le1\), the strict lower inequality already gives the assertion. This includes an exact resonance of \(H\), even at the threshold for its first excited transverse factor. The same sequential proof for frequencies approaching \(k\) from below uses only indices strictly below the fixed \(H\) threshold in the both-occupied case.

## Arbitrarily many internal cross-sections at a prescribed frequency

Fix \(\mu_1<k^2<\mu_2\) and divide the cylinder into finitely many consecutive cells of lengths \(\ell_j\). Choose these lengths with
\[
 \ell_j\sqrt{k^2-\mu_1}/\pi=m_j+\epsilon_j,\qquad
 m_j\in\{0,1,\ldots\},\quad \epsilon_j>0,\quad \sum_j\epsilon_j<1 . \tag{4}
\]
All candidate walls may now range in a sufficiently thin neighborhood of the exterior boundary and every dividing cross-section. Every traveling wave distinguishes every pair at \(k\) and throughout an open frequency interval containing it. Material may occupy any choice of the deep cell interiors. There is no bound on the number of internal cross-sections or on the integers \(m_j\) over examples.

Choose a nested exhaustion core in each cell. For any nonempty occupancy set \(J\), the inner limit in (3) is the disjoint union of the individual occupied cells. The outer limit is the disjoint union of the cylinders for the maximal consecutive blocks of occupied cells. Indeed a bounded-energy weak limit vanishes in the unoccupied open cells, has zero trace at each interface to them, and hence restricts to a Dirichlet function on each retained block. Smooth tests compactly supported in the blocks give recovery. If every cell is occupied the single outer block is \(H\). By separation of variables and (4), each block has exactly \(\sum_{j\ {\rm in\ block}}m_j\) eigenvalues below \(k^2\) and none at it. The count for the disconnected individual cells is identical. Therefore no index survives (3) at the limit, even with its non-strict inequalities. Empty occupancy is excluded by the volume bound. There are finitely many occupancy sets and finitely many relevant indices, giving a positive thickness and a two-sided frequency interval simultaneously. These comparisons concern candidates in the stated class. The static mask test separately handles a filled outer candidate and arbitrarily shaped buried material in a certified mask.

Both cylinder theorems also allow the portion of each physical wall at distance at least \(h\) from the permitted union of faces to have condenser capacity at most \(\alpha\), for some \(h,\alpha>0\). To verify this, suppose collisions persist with both parameters tending to zero and the frequencies tending to the prescribed one from the allowed sides. On each compact subset of each open cell the capacity of the discrepancy frontier tends to zero, by subadditivity and containment in the physical walls. After taking a subsequence its characteristic functions therefore converge locally in \(L^2\) to a constant in \(\{0,1\}\) on each cell. For this step cancel the frontier locally by small-energy cutoffs and use Poincaré on overlapping balls. At least one cell is occupied by the Faber–Krahn lower volume bound and the zero volume of the union of faces. [Detailed local cutoff and occupancy argument](one-wave-for-walls-in-an-inward-collar-at-any-frequency.md)

Every smooth test supported compactly in one occupied cell has a strongly convergent chamber recovery, by multiplying it by the chamber characteristic and one minus a cutoff for the frontier near its support. This gives the same upper eigenvalue bounds as the disjoint occupied cells. For the lower bounds, bounded-energy zero-extended chamber modes have subsequential strong \(L^2(H)\) limits, all vanishing in the unoccupied open cells. This follows from convergence of the indicators to zero there and \(L^2\) compactness of the modes. The trace characterization puts each limit in the Dirichlet space of the retained blocks. Simultaneous limits of orthonormal low modes remain orthonormal and min–max gives the required lower eigenvalue bounds. For full occupancy retain the strict comparison with \(H\) at every finite stage. Hence the same one-cut and multiple-cut spectral contradictions apply.

## Two separated interior wall charges when only the true wall is localized

In the one-cross-section theorem the thickness \(h>0\), capacity tolerance \(\alpha>0\) and left frequency interval can be chosen uniformly for **all** cut locations \(0\le a\le L\). Indeed, from any contrary sequence extract \(a_j\to a\). On compact subsets of the open limiting cells the frontier capacities still tend to zero. The preceding proof then applies with the limiting cut. If \(a\) is an endpoint, there is just one open cell \(H\), and the single-cell exhaustion and strict comparison exclude a match at or below the prescribed frequency.

Suppose only the true obstacle satisfies \({\rm cap}_Q(\partial K_{\rm true}\cap\{\operatorname{dist}(x,\partial H)\ge h\})\le\alpha\). Let \(K\) be any distinct matching regular closed rival in the enclosure \(H\), without a wall, material, or component-count restriction inside that enclosure. Put \(E=\partial K\cap\{\operatorname{dist}(x,\partial H)\ge h\}\). At every \(a\in[0,L]\) the uniform one-cross-section test gives
\[
 {\rm cap}_Q\big(E\cap\{|x_1-a|\ge h\}\big)>\alpha .
 \tag{5}
\]
Indeed if it failed, both walls would satisfy the capacity test for that very cut. In particular, divide \([0,L]\) in advance into \(M\) closed intervals of length at most \(h/4\) with disjoint interiors. **Two intervals at axial distance at least \(5h/8\) must each carry more than \(\alpha/M\) of the rival's interior wall capacity.** For the first choose any interval carrying more than \(\alpha/M\), by subadditivity and (5). Apply (5) at its midpoint and use the same finite cover to select the second interval meeting the distant part and carrying more than \(\alpha/M\) there. Its distance to the first interval is at least \(h-h/8-h/4\). This finite collection of side tests uses only the location hypothesis on the truth. In particular it applies to crossing rivals and to the fully filled truth \(\bar H\).

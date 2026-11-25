# One prescribed wave for walls in an inward collar at any prescribed frequency

Let \(H\subset\mathbb R^n\), \(n\ge2\), be a bounded connected Lipschitz domain with connected exterior. Candidates are compact regular closed sound-soft solids \(K\subset\bar H\) with connected exterior, with the variational Dirichlet condition. Their boundaries can be rough and the solids can have arbitrarily many components. Fix any \(k_0>0\), including a Dirichlet eigenfrequency of \(H\) of arbitrary multiplicity.

**Theorem.** There exist \(h>0\) and \(\tau>0\) such that every single incident traveling plane wave identifies every member of the class
\[
    K\subset\bar H,\qquad
    \partial K\subset\{x:\operatorname{dist}(x,\partial H)\le h\}
\]
among all members, simultaneously for \(k_0-\tau\le k\le k_0\), \(k>0\). The core may be fluid for one candidate and filled material for another. There is no lower bound on how much of the reference wall any candidate covers. More generally there are \(h,\alpha,\tau>0\) for which the same holds with the wall condition relaxed to
\[
 {\rm cap}_Q\big(\partial K\cap\{x\in H:
                   \operatorname{dist}(x,\partial H)\ge h\}\big)\le\alpha ,
 \tag{1}
\]
where \(Q\) is any fixed ball strictly containing \(\bar H\). If \(k_0^2\) is simple or off the spectrum, the frequency interval can extend to both sides of \(k_0\). The thickness and the capacity tolerance may depend on the enclosure and frequency.

The distinction from a local theorem for perturbations of a filled obstacle matters. For example a solid equal to \(\bar H\), a few small separated pieces near its wall, and two almost closed shells with complementary openings can belong to the same class. A pair of such shells can trap essentially all the core in its joint exterior's complement even though the material volume of either tends to zero. Stefanov and Uhlmann proved local uniqueness for filled solids between two prescribed obstacles whose volume difference is sufficiently small. Our proof also has to treat a large discrepancy filling the core. [Stefanov and Uhlmann, Theorem 1](https://www.math.purdue.edu/~stefanop/publications/obst.pdf)

## A finite spectral test for a known core

Let \(P\Subset H\) be a connected Lipschitz open set and suppose that both candidate walls miss \(P\). Write \(\lambda_j(W)\) for Dirichlet eigenvalues counted with multiplicity. A sufficient criterion for uniqueness at \(k\) is
\[
  k^2<\lambda_3(H\setminus\bar P),\qquad
  \#\{j:\lambda_j(H)<k^2\le\lambda_j(P)\}<2.                      \tag{2}
\]
The first test may be evaluated with a lower bound for the first eigenvalue of the layer. For the second test only finitely many indices satisfy the first strict inequality.

For distinct nonempty matching solids, orient them so the second has a material ball outside the first \(K\). Let \(G\) be their unbounded joint exterior. A bounded connected component \(C\) of \((\mathbb R^n\setminus K)\setminus\bar G\) containing such a ball is contained in \(H\). Its boundary lies in the union of the two physical boundaries. In fact \(\partial C\) is contained in \(K\cup\partial G\), and points in the interior of either material cannot be frontier points of the joint exterior. The real and imaginary parts of the native total give two independent elements of \(H^1_0(C)\) with eigenvalue \(k^2\). On the connected chamber the ground state is simple and has strictly lower eigenvalue. These facts hold at irregular boundaries by projection to the joint exterior and truncation of each real phase above positive levels. An empty obstacle cannot match a nonempty solid because its traveling plane wave never vanishes. [Rough chamber and variational traces](finite-waves-for-arbitrary-regular-closed-solids.md) · [Independence of traveling quadratures](prescribed-waves-in-a-higher-dimensional-ball.md)

As \(\partial C\) misses the connected \(P\), either \(C\) misses \(P\), in which case \(C\subset H\setminus\bar P\), or \(P\subset C\). In the first case \(\lambda_3(H\setminus\bar P)\le k^2\). In the second case min–max and strict monotonicity give
\[
                  \lambda_j(H)<\lambda_j(C)\le\lambda_j(P)
                  \quad(j\ge1).
\]
Strictness follows because \(C\) misses the open native material inside \(H\). Indeed, at equality extend the first \(j\) chamber eigenfunctions by zero, and take a nonzero combination orthogonal to all the \(H\)-eigenfunctions strictly below \(\lambda_j(H)\). Equality in the Rayleigh bound makes this an \(H\)-eigenfunction vanishing on that open material, contradicting continuation in connected \(H\). Two distinct indices at the common chamber eigenvalue now contradict (2).

Take connected interior cores \(P\) exhausting \(H\) from within. One can use connected smooth subdomains containing larger and larger compact subsets, by connecting finitely many balls with compact paths before smoothing. Then \(\lambda_j(P)\downarrow\lambda_j(H)\) by variational density and \(|H\setminus\bar P|\to0\). The Faber–Krahn bound makes the first test hold. Every \(\lambda_j(H)\) strictly below \(k_0^2\) is separated from it by a positive gap and there are finitely many such \(j\). Choose \(P\) so that all the corresponding \(\lambda_j(P)\) are still strictly below \(k_0^2\). For \(k\) in a sufficiently short closed interval ending at \(k_0\), the count in (2) is then zero. For \(k\) slightly above it only indices at \(k_0^2\) can enter the count, giving the two-sided extension at multiplicity at most one. Any \(h<\operatorname{dist}(\bar P,\partial H)\) works for walls in the collar.

## Small-capacity incursions of the walls into the core

If (1) failed to give such constants, take distinct colliding pairs with \(h_j,\alpha_j\downarrow0\), \(k_j\to k_0\), \(k_j\le k_0\). The two-sided case permits either sign. Denote a chosen discrepancy by \(C_j\). The capacity in \(Q\) of the two physical walls, and hence of \(\partial C_j\), tends to zero on every compact subset of \(H\). Each \(C_j\) has volume bounded below by the first eigenvalue and Faber–Krahn.

On any fixed ball \(L\Subset H\) choose cutoffs \(0\le\theta_j\le1\), equal to one on a neighborhood of the part of \(\partial C_j\) in a slightly larger closed ball and tending to zero in \(H^1(Q)\). This is possible by outer regularity of condenser capacity. On \(L\) the functions \((1-\theta_j)\mathbf1_{C_j}\) are in \(H^1\); they vanish near the local frontier. Their gradients tend to zero and their difference from \(\mathbf1_{C_j}\) tends to zero in \(L^2\). Poincaré, a subsequence and overlapping balls therefore give a binary constant limit of the indicators on compact subsets of connected \(H\). The constant is one by the volume lower bound, since the volume of a boundary collar of \(H\) tends to zero. [Related chamber occupancy proof with separately convergent obstacles](mosco-limits-of-hidden-cavities.md)

In fact \(H^1_0(C_j)\to H^1_0(H)\) in Mosco sense after extraction. The weak inclusion follows from \(C_j\subset H\). For a smooth \(\phi\) compactly supported in \(H\), use cutoffs for the frontier in a neighborhood of its support. Then \(\phi(1-\theta_j)\mathbf1_{C_j}\) is supported compactly in \(C_j\) and converges strongly to \(\phi\) in \(H^1\) by the local occupancy and cutoff estimates. Density gives recovery. It follows from min–max and the common compact Sobolev embedding that \(\lambda_i(C_j)\to\lambda_i(H)\) for each \(i\). Alternatively for the upper bound recover a basis of the first \(i\) eigenfunctions simultaneously; the lower bound already follows from inclusion.

At least two indices of \(C_j\) equal \(k_j^2\), and all their indices stay bounded by the eigenvalue count of \(H\) on a fixed band. Pass to fixed indices. They both converge to \(k_0^2=\lambda_i(H)\). At every such index strict domain monotonicity gives \(k_j^2=\lambda_i(C_j)>\lambda_i(H)=k_0^2\), contradicting \(k_j\le k_0\). A simple or absent reference eigenvalue rules out two limiting indices from either side. This proves (1) without any assumptions about the capacity or volume of the material filling the core.

## A computable collar at arbitrarily large electrical size

Take a square \(H\) of side \(L\) and a concentric square \(P\) of side \(\theta L\). For any integer \(N\ge2\), prescribe \(kL=\pi\sqrt N\) and \(\theta=\sqrt{1-1/(2N)}\). Then **any** single incident direction identifies all the candidates in the square whose walls miss \(P\). The regular closed candidates may have arbitrarily many components or be smooth annular strips with narrow openings. Indeed the square eigenvalues, in units \(\pi^2/L^2\), are positive integers \(m^2+\ell^2\) for \(m,\ell\ge1\). Every reference level below \(N\) is at most \(N-1<N\theta^2\), so the count in (2) vanishes. Also \(k^2|H\setminus\bar P|=\pi^2/2<\pi j_{0,1}^2\), which by Faber–Krahn puts even the first layer eigenvalue above the measured frequency. The example includes multiply resonant squares and arbitrary electrical side length along the stated sequence.

For the concentric ball test let \(H=B_R,\ P=B_r\), and \(z_-\) be the largest unit-ball Dirichlet eigenfrequency strictly below \(kR\), taking zero if there is none. The count is zero whenever \(kr>z_-\). With \(h=R-r\), the other test holds, for example, if \(kh<\pi(r/R)^{(n-1)/2}\). Indeed along each radial segment in the annulus the ordinary one-dimensional Dirichlet Poincaré inequality gives a weighted Rayleigh lower bound \((r/R)^{n-1}\pi^2/h^2\). In particular arbitrarily high angular or radial multiplicities at \(kR\) itself need no angular nondegeneracy assumption.

## Exterior collars and many independent possible locations

There is a reversed one-sided test. Let \(P\) be a fixed bounded smooth connected domain with connected exterior. At any \(k_0>0\), every wave distinguishes all candidates whose walls are in the open outer collar \(0<\operatorname{dist}(x,\bar P)\le h\) and whose material is contained in the closed outer parallel body of width \(h\), for all sufficiently small \(h\) and uniformly on a short interval \(k_0\le k\le k_0+\tau\). Either candidate may fill \(P\). Choose an offset enclosing domain \(H\) slightly larger than the whole collar. A chamber confined to the small layer is impossible as before. Otherwise \(P\subset C\), and \(\partial C\) is disjoint from \(\bar P\) since each wall is compact and disjoint from \(\bar P\). Hence \(C\) contains an open ball outside \(\bar P\). Strict monotonicity now also gives \(\lambda_j(C)<\lambda_j(P)\). As \(H\) decreases to \(P\), \(\lambda_j(H)\uparrow\lambda_j(P)\) by the smooth boundary and compact Sobolev embedding. For small \(h,\tau\), no index satisfies \(\lambda_j(H)\le k^2<\lambda_j(P)\) on that interval: the first reference level strictly above \(k_0^2\) stays strictly above the entire interval even after enlarging the domain. It is also enough to allow wall contact with \(\partial P\) if both solids are confined entirely to \(\mathbb R^n\setminus P\); the material ball of the rival used to select \(C\) then supplies the ball of \(C\) outside \(\bar P\).

For the inward theorem, at any prescribed \(k_0\) take an arbitrary finite list of pairwise disjoint rigid copies of \(\bar H\) whose joint exterior is connected. This last condition holds, for example, for disjoint closed balls or boxes. Candidates may occupy any selection of the cells. Within each occupied cell require compact containment of the material in the **open** cell, and walls in its prescribed inward collar. The same \(h,\tau\) from the single-cell test work for every finite list, with arbitrary locations, rotations, mutual distances, component counts and choices of empty cells. Indeed the unbounded exterior of the entire collection of cells belongs to the unbounded joint fluid. Every discrepancy lies in one cell. For each fixed pair the actual material stays a positive distance from that cell's outer wall, so the chamber misses an open part of the cell even when the native obstacle occupies only other cells. More explicitly a boundary neighborhood in the material-free gap connects to infinity through the cell exterior. The strict upper-enclosure eigenvalue comparison in (2) therefore survives independently of which cells are occupied. This is a support assumption on the comparison class; no estimate of the interaction of remote scatterers or separation distance enters. The same argument works if material can touch the outer wall but every candidate has open material in every cell.

## Exact identification can coexist with arbitrarily close data

For a ball \(B_R\) there is a single sequence of connected smooth solids \(K_j\) with connected exterior, all of whose walls lie in inward collars of thickness tending to zero, such that
\[
  |K_j|\longrightarrow0,\qquad
  d_{\rm H}(K_j,\overline B_R)\longrightarrow R,\qquad
  \sup_{d,\hat x}|u^\infty_{K_j}(\hat x;k,d)-u^\infty_{\overline B_R}(\hat x;k,d)|
       \longrightarrow0
\]
at **each fixed** \(k>0\), even at ball eigenfrequencies of arbitrary multiplicity. The collision exclusion above is exact, and the error can be arbitrarily small for solids that differ throughout almost the entire ball.

Fix \(0<r<R\). Write \(x=\rho\omega\), \(s=(r+R)/2\), and choose a unit vector \(e\). For \(0<\delta<(R-r)^2/2\) use the closed solid
\[
   K_\delta=\{r\le\rho\le R:\;(\rho-r)(R-\rho)(1-\omega\cdot e)\ge\delta\}.
\]
The only positive critical value of the defining function is its maximum. The material has smooth boundary and is connected because every nonempty radial interval contains \(s\), and the angular support is a connected cap. Fluid inside the middle sphere connects radially to the cavity, fluid outside it connects radially to infinity, and the open passage about \(\omega=e\) connects the two. As \(\delta\downarrow0\) the solids exhaust the open annulus except on that one ray. A weak \(H^1\) limit of zero-extended admissible functions vanishes almost everywhere on the open annulus and has zero traces on both bounding spheres. Conversely every function in this limiting Dirichlet space is admissible for every \(K_\delta\).

On any compact positive frequency set missing the Dirichlet eigenfrequencies of \(B_r\), the limiting interior cavity and the radiating exterior have a unique solution. The exterior solution is the full ball's total field and the cavity field is zero. For clarity, truncate on a larger fixed sphere with its outgoing Dirichlet-to-Neumann condition. If the \(H^1\) norms diverged along a sequence of frequencies and incident directions, divide by these norms. Compact volume convergence, the two admissibility observations and continuous dependence of the truncation operator give a solution of the homogeneous limit problem. Its vanishing and the uniform Gårding estimate contradict unit norm. The original bounded sequence then has the stated unique limit, with smooth convergence on an exterior observation sphere, hence uniform convergence of the far fields in both angles.

For a single sequence at all fixed frequencies, let \(T_j\) consist of the points of \([1/j,j]\) at distance at least \(1/j\) from the ball's eigenfrequencies, together with its eigenfrequencies in this interval. Only finitely many eigenfrequencies enter a bounded interval and they scale as \(1/r\). Choose \(r_j\uparrow R\) so close to \(R\) that the \(B_{r_j}\) eigenfrequencies miss \(T_j\), including its finitely many isolated reference levels. Then choose \(\delta_j\) small enough for data error at most \(1/j\) on \(T_j\). Every fixed positive frequency belongs to all sufficiently late sets \(T_j\). The volume is bounded by that of the shrinking annulus. The distance from the origin to \(K_j\) is at least \(r_j\); the Hausdorff upper bound tends to \(R\) since we can also require \(\delta_j/(R-r_j)^2\to0\), making the omitted cap on \(\partial B_{s_j}\) shrink to a point.

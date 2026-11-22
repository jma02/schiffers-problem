# What a measured planar vortex forces in the Dirichlet spectrum

Let \(C\) be a bounded connected planar Dirichlet chamber supporting the two independent real phases of a single physical complex wave \(U\) at \(k^2\). Use \(N_<,N_\le\) for the strict and nonstrict counts on \(C\). The arguments also apply to an arbitrary complex Dirichlet eigenfunction with independent real and imaginary parts. Zeros inside the physical open chamber may be inspected by analytic continuation.

## 1. A collection of vortices with nontrivial local degrees

Let \(x_1,\ldots,x_r\) be finitely many isolated zeros of \(U\), with nonzero local degrees \(q_j=\operatorname{wind}(U(\partial B_\epsilon(x_j)),0)\). Then
\[
 N_<(C)\ \ge\ 1+\sum_{j=1}^r(|q_j|-1),\qquad
 N_\le(C)\ \ge\ 3+\sum_{j=1}^r(|q_j|-1).                          \tag{1}
\]
One can replace \(|q_j|\) by the vanishing order \(p_j\) of any *single fixed* nontrivial real projection of the field at these sites. Interior analyticity and the Helmholtz equation give a leading homogeneous harmonic polynomial of degree \(p_j\). For sufficiently small circles its restriction has exactly \(2p_j\) simple zeros: the normalized trace converges in \(C^1\) to a nonzero sinusoid of frequency \(p_j\). The image of such a circle under \(U\) crosses the line where the chosen real projection is zero transversely at these points. Signed counting on the two opposite rays of that line requires at least \(|q_j|\) crossings on each. Thus \(p_j\ge|q_j|\).

Here is the planar nodal count, including when the domain has holes. Mark one fixed interior test point in each of the \(2p_j\) alternating sign sectors near \(x_j\). In each global sign domain incident to a marked sector, choose a finite embedded tree connecting its marked points, by choosing polygonal paths in the connected open domain and pruning their finite union. All the trees are disjoint because their sign domains are disjoint. Shrink the little disks about the \(x_j\) so they avoid all these compact trees. Draw a short spoke from each \(x_j\) through each sector to its marked point, choosing these stars in the original disjoint local disks and truncating each spoke at its first encounter with that sign domain's tree. Different spokes remain disjoint except at their own center, and each spoke meets only its assigned tree. Contract every tree to a vertex in the resulting finite planar graph. This gives a planar bipartite multigraph with \(r\) center vertices, \(b\) sign-domain vertices, and \(2\sum_j p_j\) edges. Each center's cyclically ordered spokes alternate between positive and negative sign-domain vertices.

Every connected component has at least three vertices. In the induced spherical embedding of that component every face has boundary length at least four, counted with multiplicity. A two-edge face using distinct parallel edges would have consecutive spokes at their center with the same sign-domain endpoint. A two-edge face consisting of one bridge traversed twice would require both endpoints to have degree one, impossible for a center. There are also no odd-length faces in a bipartite graph. Thus Euler's formula gives \(e\le 2v-4\) separately per component. If the graph has \(c\ge1\) components,
\[
 b\ \ge\ 2c+\sum_j(p_j-1).
\]
These \(b\) vertices represent distinct nodal domains of the same real phase. Any chosen real eigenfunction in the \(k^2\) eigenspace can occupy its *first* position \(N_<+1\) in an ordered orthonormal eigenbasis. Courant's nodal theorem at that position gives \(b\le N_<+1\). If desired its elementary proof uses the disjoint nodal-domain restrictions, each of Rayleigh quotient \(k^2\); more than \(N_<+1\) restrictions would allow a linear combination omitted on one open nodal domain and orthogonal to all modes below \(k^2\). The resulting eigenfunction would vanish identically by unique continuation. The two physical phases supply at least two eigenfunctions at \(k^2\), proving (1).

**What worked.** Interior alternation and a planar incidence graph aggregate arbitrarily many measured local degrees, regardless of other periods or holes. **What stopped.** Many separate simple vortices each have \(|q|=1\). These yield no additive term in (1). A loop enclosing several singularities only records their total signed degree without locating an individual high-order zero.

## 2. At the first doublet, the winding on any interior Jordan loop is at most one

Assume in this section that \(C\) is simply connected and \(k^2=\lambda_2(C)\). For any smooth Jordan loop \(\Gamma\Subset C\) avoiding the joint zero set,
\[
                       |\operatorname{wind}(U(\Gamma),0)|\le1 .     \tag{2}
\]
In fact there is at most one common zero of positive degree and at most one of negative degree, and every common zero is simple. Consequently any measured loop of absolute winding at least two, or two disjoint isolated vortices of the same degree sign, forces \(\lambda_2(C)<k^2\) and \(\lambda_4(C)\le k^2\). No assumption about periods around other vortices is needed.

Every nontrivial rotated real phase \(f_\alpha=\Re(e^{-i\alpha}U)\) has exactly two nodal domains: it can be placed second in the eigenbasis, and orthogonality to the positive ground state forces both signs. The interior sign-sector graph proof of §1 for one point applies to *any* zero of \(f_\alpha\), without requiring it to be a zero of \(U\). Any vanishing order at least two would give at least three nodal domains, impossible. Thus the interior zero set \(N_\alpha\) is a regular embedded smooth one-manifold without boundary. If \(U(x)=0\) then \(\nabla\Re U(x),\nabla\Im U(x)\) are linearly independent: otherwise some \(f_\alpha\) would have an interior critical zero there. Hence every joint zero is isolated, with degree \(+1\) or \(-1\).

Every connected component of \(N_\alpha\) is closed in the open domain \(C\). It is therefore a properly embedded line or a compact embedded circle, each separating \(C\) because the simply connected open planar domain is homeomorphic to the plane. For a proper line, extend it by its common infinity point in the one-point compactification to get a Jordan curve on the sphere. Two different components would give at least three complementary regions: the second lies on one side of the first and locally separates that side into parts on its two globally different sides. Each of these regions contains a point outside all the remaining nodal components since \(f_\alpha\) has no open zero set. This contradicts exactly two sign domains. Thus \(N_\alpha\) consists of one oriented simple line or circle, oriented continuously by \(\nabla^\perp f_\alpha\). No finiteness or analyticity on the boundary of \(C\) is used here.

Suppose there are three distinct common zeros \(p,q,r\). Each \(N_\alpha\) contains all three. On a closed curve use its oriented cyclic order; on a line use the cyclic order after identifying both ends at infinity. This order is locally constant as \(\alpha\) varies. Namely there is a compact interior subarc containing the three in their cyclic order, choosing a cyclic permutation to put the outside gap beyond its endpoints. A finite tubular cover and the implicit function theorem track that subarc for neighboring \(\alpha\). Equivalently perturb it on a fixed narrow compact tube by a smooth normal graph, extending slightly past the endpoints; the three common zeros stay the same points on the varied arc. Their order persists because the orientation varies continuously. But \(f_{\alpha+\pi}=-f_\alpha\) leaves the same curve with opposite orientation. Its cyclic order on three labeled points reverses, a contradiction.

If there are exactly two common zeros and every \(N_\alpha\) is a line, the same argument uses the *linear* order of the two along the oriented unique line. The compact segment between the two persists locally in every case; the order reverses after a half-turn. Thus some \(N_\alpha\) is a compact simple circle. A companion independent real phase restricted to that circle has exactly the two common zeros there, both simple along the circle by the nonzero Jacobian. Traversing the oriented circle, signs of the two tangential derivatives alternate. These signs are the local Jacobian signs of \(U\) up to a common fixed orientation factor. Therefore the two local degrees are opposite. This proves (2) by the ordinary degree formula on the Jordan interior, which lies in \(C\) by simple connectivity. When a separate geometric theorem ensures \(N_\alpha\) is always a proper arc, at most one common zero exists.

**What worked.** Rotating the real phase by a half-turn reverses the oriented nodal line, while the cyclic order of three fixed interior common zeros cannot change. The remaining two can only have opposite degrees. **What stopped.** Multiple holes permit several disjoint proper nodal arcs with two sign domains, and the single-curve order proof does not cover them. The result specifically excludes a *first* doublet. It does not rule out a physically continued higher eigenspace.

## 3. Model tests

On the disk, \(U=J_m(kr)e^{im\varphi}\) with the first radial Dirichlet boundary exhibits one order-\(m\) vortex at the origin. Its unit winding can lift on the punctured disk to the \(m\)th cover, giving the separate stronger mode bound if the full winding subgroup is known. [Winding, energy and measured cuts](soft-angular-cut-mass-and-saturation.md)

On the square \((0,\pi)^2\), take \(a=\sin(3x)\sin y\), \(b=\sin x\sin(3y)\). They form a Dirichlet eigenpair at \(k^2=10\). Their four interior common zeros at \((j\pi/3,l\pi/3)\), \(j,l\in\{1,2\}\), have Jacobian signs \((-1)^{j+l}\). The boundary of a thin neighborhood of an interior simple arc joining just the two positive zeros while avoiding the negatives has winding \(+2\). Its underlying winding subgroup is primitive because the individual zeros are simple. As predicted by (2), this pair is above the first doublet; the four strictly lower modes have eigenvalues \(2,5,5,8\). This is an interior spectral check, not a scattering collision.

**What worked.** The square distinguishes the Jordan-loop certificate from a high local vortex order or nonprimitive winding subgroup. **What stopped.** Interior model pairs do not by themselves determine which vortex configurations a global incident plane plus outgoing scattered field can realize on a closed nodal wall.

## 4. Measured conormal oscillations on the true wall

For a directly accessible version of the planar incidence graph, take a smooth true soft obstacle and a strictly enclosing soft rival. Along every connected true wall \(\Gamma_j\) there is a full exterior collar inside the rival, forming part of one fluid discrepancy chamber. In the planar connected-exterior setting each true solid component bounds its Jordan disk. Its complex outward conormal \(q_j=\partial_{\nu_D}U\) is determined by the fixed true shape and one incident column. On a fixed real projection, suppose \(2p_j\) cyclically ordered points have alternating strict conormal signs, with \(p_j\ge1\). For instance a nonzero complex conormal of winding \(w_j\ne0\) supplies at least \(2|w_j|\) such alternating points for any fixed projection: along a continuous lifted argument with net increment \(2\pi w_j\), choose successive visits to the positive and negative real projection axes. No transversality of the intervening conormal zeros is needed.

Put a vertex in the interior of each selected solid disk. Draw disjoint spokes from it to the \(2p_j\) samples in their cyclic order inside the disk (a Jordan disk is homeomorphic to the round disk). Extending each spoke slightly into the physical exterior yields true points with the prescribed alternating signs of the same real phase, by its nonzero normal derivative and the zero wall trace. The sign-domain connecting trees from §1 live in the fluid, disjoint from all the solid disks. As before take narrow distinct sectors and truncate spokes at the first encounter with their assigned tree. Compactness permits shrinking all exterior spoke extensions near the walls after trees have been chosen, or attaching them via the same sign paths. This gives precisely the same planar graph without using the unknown outer wall. The argument also works with additional interior vortex stars in the same chamber.

Thus for each chamber \(C\) containing at least one such wall or interior star, letting \(P\) sum \(p_j-1\) over the assigned stars, there are at least \(2+P\) distinct nodal domains of the measured quadrature and
\[
       N_<(C)\ge 1+P,\quad N_\le(C)\ge3+P,\quad
       |C|\ge (2+P)\,\pi(j_{0,1}/k)^2 .                              \tag{3}
\]
The volume follows by Faber–Krahn on the distinct sign domains: the real eigenfunction restricted to each has zero trace and Rayleigh quotient \(k^2\). The latter follows, including on irregular nodal domains, by cutting off its modulus below \(\epsilon\) and testing its weak equation. Summing (3) over occupied chambers gives a lower bound on the *total added area* of a strictly enclosing rival. No width, symmetry, boundary complexity or number of components of the rival is prescribed. If one has a geometric candidate container, subtracting the known true area gives an upper bound for comparison to (3).

### A disk and widely separated arrays

Choose a disk of radius \(a=2/k\) with plane incidence along the first coordinate. Up to a single common nonzero complex factor the true wall conormal is
\[
     q(\vartheta)=\sum_{n\ge0}(2-\delta_{n0})
              \frac{i^n\cos(n\vartheta)}{H_n^{(1)}(2)} .
\]
Indeed the radial combination is \(J_n(kr)-J_n(2)H_n^{(1)}(kr)/H_n^{(1)}(2)\); its derivative at \(a\) gives the same Wronskian factor for every \(n\). The [rational interval calculation](soft-planar-conormal-sign-check.py) bounds the real part in this common phase convention at the angles \(0,\pi/3,\pi/2,\pi\), respectively, inside
\[
 (0.262,0.275),\quad(-0.750,-0.739),\quad(2.124,2.127),\quad(-1.607,-1.593).
\]
Reflection about the incidence axis gives six cyclically alternating samples, so \(p=3\). The checker uses the alternating integer-Bessel series at argument two, the logarithmic series for \(Y_0\) and its differentiated value \(Y_1\), and their order recurrence. All endpoint operations use bounded rational intervals. It obtains \(\pi\) from Machin's formula and bounds Euler's constant between \(H_{1024}-\log 1024-1/1024\) and \(H_{1024}-\log1024\) by integral comparison, with \(\log2\) bounded by its \(\operatorname{arctanh}(1/3)\) series. The remaining reciprocal Hankel tail is bounded geometrically from \(Y_{10}<Y_9<0\) and \(Y_{n+1}=nY_n-Y_{n-1}\).

For each fixed \(N\), place \(N\) such disks on a perpendicular line with spacing \(L\). Translations perpendicular to the incident direction retain exactly the same phase. As \(L\to\infty\), their true conormals converge uniformly on all walls to the translated isolated conormal. To see this, use the bounded isolated disk response from smooth neighborhood incidence to its conormal. Free propagation to each other fixed-size disk is \(O(L^{-1/2})\) in every fixed derivative norm by the outgoing layer representation and differentiated Hankel asymptotic; for fixed \(N\) the resulting off-diagonal operator has norm \(O(NL^{-1/2})<1\). Its Neumann series gives the convergence. The strict six signs persist for sufficiently large \(L(N)\). Every strictly enclosing matching soft rival must therefore add at least
\[
             (2N+2)\,\pi(j_{0,1}/k)^2
\]
of fluid discrepancy area, even when the walls are distributed among different discrepancy chambers: each such chamber contributes an additional base count of two. The true solid contributes its own \(4N\pi/k^2\) of area. This argument provides a gap for all strictly enclosing possibilities; it does not assert one of them actually exists.

**What worked.** Real conormal signs at finitely many measured points make the planar topological count applicable to the actual obstacle, without finding any interior vortex. Physical disk arrays realize an unbounded count with one fixed incidence. **What stopped.** The area budget grows with the footprints of the optional containers. Without an upper bound for a rival's possible added area, the lower bound alone does not force equality.

## 5. A current test on an interior loop

On any planar room at the first doublet, simple connectivity is unnecessary for this local implication. At a nonzero point, \(J=0\) would make the projection perpendicular to \(U(x)\) have a critical zero, ruled out by the one-point nodal graph argument. At a joint zero \(x_0\) the true linear differential \(L=D(a,b)(x_0)\) is invertible. Thus
\[
 J(x)=\det(L)\,\mathcal R(x-x_0)+O(|x-x_0|^2),
\]
where \(\mathcal R(x_1,x_2)=(-x_2,x_1)\). In particular the current has index \(+1\) at *every* vortex, independent of the sign of its field degree. For any measured Jordan loop \(\Gamma\) bounding a disk entirely in \(C\) with \(J,U\ne0\) on the loop, the numbers \(w=\operatorname{wind}U(\Gamma)\) and \(j=\operatorname{wind}J(\Gamma)\) must satisfy
\[
                     j\ge |w|,\qquad j-w\in 2\mathbb Z .
\]
Indeed \(j\) counts all enclosed vortices, whereas \(w\) counts them with their field signs. In a simply connected chamber §2 also gives \(j\le2\), and \(j=2\) implies \(w=0\). The loop's complex Cauchy data determine \(J\) and the two windings there. Failure excludes the first doublet even when the field's own signed winding is zero.

**What worked.** A single current-vector rotation detects the unsigned vortex count when the first-doublet condition is imposed. **What stopped.** At higher eigenvalues there may be nonvortex current zeros at which a real phase has a critical nodal crossing; the index of \(J\) need not then count vortices alone.

## 6. Total conormal phase variation on the true wall

For a nowhere-zero \(C^1\) true conormal \(q_j\), let \(V_j=\int_{\Gamma_j}|\partial_s\arg q_j|\,ds\) and let \(L_j\in[0,\pi]\) be the length of its phase image modulo \(\pi\), using the circumference-\(\pi\) circle. Then for the chamber adjacent to the designated true walls,
\[
 N_<(C)\ \ge\ 1+
       \left\lceil\sum_j\left(\frac{V_j}{2\pi}-\frac{L_j}{\pi}\right)\right\rceil.   \tag{4}
\]
For almost every real projection angle \(\alpha\), the conormal's sign changes on wall \(j\) are exactly the regular crossings of a specified angle modulo \(\pi\); there are \(2p_j(\alpha)\) crossings if nonempty, and put \(p_j=0\) outside the attained angles. Coarea in arclength gives \(\int_0^\pi 2p_j(\alpha)\,d\alpha=V_j\). The set of angles with \(p_j>0\) has length \(L_j\), with critical values negligible (the one-dimensional area formula). Thus the average of \((p_j-1)_+\) is \(V_j/(2\pi)-L_j/\pi\). The count for one *common* projection angle in §4 is at least the ceiling of this summed average. Empty selections are covered by \(N_<\ge1\).

In particular, at a possible first doublet every regular projective-angle value on each true wall has at most two preimages, and no choice of samples can have four alternating signs. If the full conormal winding \(w\ne0\), the projective map has degree \(2w\); it follows that \(|w|=1\), that its real argument along the oriented wall is monotone up to its orientation, and that \(V_j=2\pi\). Indeed a regular value can have at most two preimages, so both must have the orientation of \(w\), and coarea then gives total variation equal to the signed period. If \(w=0\), a real lift has maximum \(M\) and minimum \(m\). Its oscillation cannot exceed \(\pi\): otherwise an interval of regular projective values occurs at two distinct real lifts, each with at least two crossings on the closed wall. In this case coarea likewise gives \(V_j=2(M-m)\), so its real lift rises monotonically from one minimizer to a maximizer on one intervening arc and decreases monotonically on the other. For the conclusion choose any minimum and maximum in cyclic order and use equality in the two elementary total-variation inequalities. This includes constant portions. A degree-zero conormal whose values lie in no closed half-plane thus already excludes the first doublet without reconstructing its interior.

**What worked.** Averages over one projection angle convert arbitrarily many simultaneous signed-wall tests into a bound on phase variation that needs no discrete choice of probes. **What stopped.** The conormal must stay nonzero for this angle formula; §4's finite sign tests remain valid across zeros.

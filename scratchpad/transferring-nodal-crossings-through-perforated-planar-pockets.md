# Transferring nodal crossings through arbitrarily perforated planar pockets

Let the open chambers \(L_j=D_j^\circ\setminus K_j\) lie in a common ball. Assume the zero-extended Dirichlet spaces converge in Mosco sense to \(H^1_0(P)\) for a bounded smooth planar Jordan pocket \(P\). The smooth enclosing walls \(\partial D_j\) are Jordan curves and the compactly buried sound-soft obstacles \(K_j\) have connected exteriors. Material may meet every fixed open subset of \(P\) eventually.

For a matching one-wave sequence with \(k_j\to k>0\), choose any real phase at each index, normalize its chamber restriction \(u_j\) to mass one and extend by zero. Along a subsequence \(u_j\to u\) strongly in \(H^1\), with \(u\) a real normalized Dirichlet eigenfunction of \(P\) at \(k^2\). This follows from compact \(L^2\) convergence, the two Mosco conditions and equality of the limiting energy. Applying this to an orthonormal basis of the physical two-plane also gives multiplicity at least two. The two modes are independent by unique continuation to the incident traveling plane wave.

Suppose a smooth Jordan curve \(\gamma\Subset P\) meets the zeros of \(u\) transversely at \(N\) points and surrounds a compact smooth Jordan core \(G\) with \(\lambda_1(P\setminus\overline G)>k^2\), with positive clearance between \(G\) and \(\gamma\). **On that subsequence, after further subselection, the chosen actual wall phases have at most \(N\) strictly alternating cyclic samples for all sufficiently large indices.** A loop in the actual fluid with at most \(N\) zeros proves this even when material intersects the entire family of proposed reference curves. Each loop is chosen for its scalar phase. Choosing an offending phase before taking the subsequence gives uniform eventual bounds wherever \(N\) can be bounded independently of the limiting mode.

## A replacement arc at one transverse crossing

Take small mutually disjoint balls \(B\Subset P\) centered at the crossings, clear of \(\overline G\), with \(\lambda_1(B)>\sup_j k_j^2\) after discarding initial indices. In each ball choose a smooth nonnegative nonzero function \(F\) supported away from its center. Solve
\[
 (-\Delta-k_j^2)v_j=F \quad\text{on }B\cap L_j,\qquad
 v_j\in H^1_0(B\cap L_j).
\]
The Dirichlet problem is uniformly coercive. The localized spaces converge to \(H^1_0(B)\). For a smooth compactly supported test in \(B\), multiply its global Mosco recovery sequence by a smooth cutoff compactly supported in \(B\) and equal to one on the test's support. Weak limits follow by zero extension across \(\partial B\) and its trace theorem. The energy identities thus give strong \(H^1\) convergence \(v_j\to v\), the solution on \(B\) at \(k\). Testing the negative part gives \(v_j\ge0\) and \(v\ge0\). Since \(-\Delta v=F+k^2v\ge0\) and \(F\) is nonzero, \(v>0\) in \(B\).

On a smaller disk around the crossing where \(F=0\), the zero-extended current
\[
                   J_j=v_j\nabla u_j-u_j\nabla v_j
\]
has zero distributional divergence. For a smooth test supported there, use its products with the opposite solution in the respective weak equations and subtract. This works across material and across any moving enclosing wall. Choose local stream functions with \(\nabla^\perp H_j=J_j\), normalized by their mean on the smaller disk. Strong \(H^1\) convergence of both functions gives strong \(L^{4/3}\) current convergence and strong \(W^{1,4/3}\) stream convergence. For fixed \(j\) the current extends continuously by zero because both solutions vanish on smooth walls. The local stream is \(C^1\), smooth in the fluid and constant on each neighboring arc of a zero wall.

At the reference crossing, \(J=v\nabla u\ne0\). Hence \(x=u,\ y=H-H(p)\) are smooth coordinates in a neighborhood of \(p\), where \(p\) is the crossing. Their Jacobian has absolute value \(v|\nabla u|^2\) at \(p\). The reference curve is a graph \(y=g(x)\) by transversality. Choose a small coordinate rectangle around the crossing. Take its \(x\)-width small enough that \(\gamma\) and all sufficiently close parallel curves enter and leave once through its two vertical sides, with clearance from its top and bottom. Keep every rectangle in its own crossing ball.

Allow the four side coordinates to vary over small disjoint intervals preserving these properties. By Fubini and subselection, \(H_j-H\) converges uniformly to zero on almost every horizontal side and \(u_j-u\) uniformly to zero on almost every vertical side. Indeed the one-dimensional \(W^{1,4/3}\) and \(H^1\) norms respectively tend to zero on almost all such slices after subselection. Use fixed good sides. The top and bottom stream values now uniformly bracket a common open interval of heights for all large \(j\), and \(u_j\) is strictly negative on the entire left side and strictly positive on the entire right side. In particular the vertical sides lie in fluid.

For each such \(j\), take a regular stream height inside the bracket, regular also for the restrictions to the two vertical sides. Exclude heights of constant wall arcs and of the complementary open regions. These are at most countably many locally, using countable coordinate charts on the individual smooth walls and countably many connected open components. Interior critical values are null by Sard's theorem. The level inside the closed rectangle is a compact smooth one-manifold with boundary on the vertical sides. The endpoints on each vertical side number an odd integer, since its endpoint heights bracket the regular value. Pairing endpoints of the interval components therefore gives at least one **left-to-right arc**. It is simple, lies in fluid, and has no side contact except its endpoints.

Along the arc \(J_j\ne0\). At an interior zero of the nonnegative smooth \(v_j\), its gradient would vanish, and so would \(J_j\). Hence \(v_j>0\) along the arc. Oriented along \(J_j\), the derivative of \(u_j/v_j\) with respect to arclength is \(|J_j|/v_j^2>0\). The opposite signs on the two vertical sides imply **exactly one zero** of \(u_j\) on this replacement arc.

## Closing the curve and propagating its sign bound

Choose one close parallel of \(\gamma\) from a smooth tubular family. On almost every such parallel the zero-extended \(u_j\) converges uniformly to \(u\) after a further subsequence, by the same one-dimensional slicing argument. Take the family thin enough that the only possible zeros lie strictly inside the crossing rectangles and that all parallels surround \(\overline G\). The portions of the chosen parallel outside the open rectangles are compact and have one strict sign on each component, uniformly for all large \(j\). They therefore lie in fluid.

Delete the portion inside each rectangle. Follow a vertical side from the parallel's entrance to the selected stream arc, traverse the arc, and follow the opposite side to the parallel's exit. These side segments are strictly signed throughout. The replacement intersects the rest of the parallel only at the endpoints. Disjointness of the rectangles gives one piecewise smooth simple closed fluid curve. Each replacement is homotopic relative to its endpoints to the removed arc inside the rectangle, so the new curve still encloses \(G\). It has exactly \(N\) zeros of \(u_j\). With \(N=0\), a single good parallel already has the stated properties.

The part of \(L_j\) outside this loop has ground energy strictly above \(k_j^2\) for large \(j\). A unit low-energy test there extends by zero to \(H^1_0(L_j)\) and vanishes on \(G\). Mosco closure and compactness would give a unit limit in \(H^1_0(P\setminus\overline G)\) with energy at most \(k^2\), contrary to the choice of \(G\). Each sign domain entered from a strict wall sample must therefore reach an open same-sign interval on the selected loop. Otherwise truncation of its signed restriction gives a nonzero Dirichlet test in the outside region with quotient \(k_j^2\). Route any finite alternating list to the loop by disjoint paths in those sign domains. Since the loop lies inside the Jordan wall \(\partial D_j\), the cyclic order is preserved in the annulus and all the samples require distinct zeros. [Detailed disjoint-path construction](sign-changes-from-a-pocket-to-the-measured-wall.md)

## Arbitrary analytic pockets on a full frequency band

For an analytic Jordan \(P\), at each limiting mode \(u\) one can choose sufficiently close inward parallels with precisely
\[
       N=\sum_{s:\partial_\nu u(s)=0}\operatorname{ord}_s(\partial_\nu u)
\]
transverse crossings. At a conormal zero of order \(m\) the leading homogeneous harmonic term has degree \(m+1\). The \(m\) inward nodal arcs meet all sufficiently close parallels transversely. The other wall arcs have a zero-free inner collar. Taking \(\overline G\) just inside the selected parallel gives the required ground-energy gap by Faber–Krahn. Toth and Zelditch's analytic boundary zero estimate gives \(N\le C_P k\) uniformly in the entire eigenspace. Thus **every real phase of any matching sequence eventually has at most \(Z(P,k)\le C_P k\) cyclic sign changes**, where \(Z\) is the largest multiplicity sum among real eigenfunctions of \(P\) at the limiting frequency. This conclusion allows arbitrary interior perforations, any spectral multiplicity, varying smooth enclosing walls and arbitrary relative amplitudes of the physical quadratures. [Reference nodal germs and the multiplicity count](analytic-pocket-sign-count-at-arbitrary-multiple-resonances.md) · [Toth and Zelditch, §§4 and 7](https://sites.math.northwestern.edu/zelditch/Preprints/NevanbdyzerosJDGrev.pdf)

Fix any analytic Jordan template \(P_0\) and a positively curved smooth enclosing template \(Q\). Let \(P=c+rP_0\Subset aQ^\circ\) and assume in addition that \(D_j\to aQ\) as filled sets in Hausdorff distance. There is a size ratio \(A(P_0,Q)\), **independent of the frequency ceiling**, such that if \(a/r\ge A(P_0,Q)\), then for every finite \(K\) all sufficiently large \(j\) are distinguished by every single incident direction throughout \(0<k\le K\).

Indeed a putative limiting match has \(kr\ge b_0=\sqrt{\lambda_1(P_0)}>0\) and \(Z(P,k)=Z(P_0,kr)\le C_{P_0}kr\). On a strictly illuminated arc of \(Q\) let \(w>0\) be a uniform lower bound for its projected width in all directions, and \(t_0\) the optical threshold in the bounded-band disk proof. At physical frequency \(k\) the enclosing template supplies an even alternating list of length at least \(kaw/\pi-3\) when \(ka\ge t_0\). Choose \(a/r\) so that \((a/r)b_0\ge t_0\) and \((a/r)w/\pi>C_{P_0}+3/b_0\). The exterior count is strictly greater than the pocket bound. Conformal harmonic coordinates transfer these ordered signs to the actual moving walls by weak conormal convergence. The compactness contradiction, including \(k_j\to0\), is exactly as for the disk. The constants and the required convergence stage are qualitative. [Exterior sign transfer and full band quantifiers](a-large-rough-enclosure-separates-a-buried-disk-on-every-bounded-band.md)

## A neighborhood for individual candidate pairs

Fix the two scaled reference shapes, the common ball \(B_*\) and the ceiling \(K\). In \(H=H^1_0(B_*)\), with its energy-plus-mass inner product, take any fixed sequence \(e_i\) dense in the unit ball. Let \(\Pi_S\) be the orthogonal projection onto the zero-extended \(H^1_0(S)\). There exist an integer \(M\) and a tolerance \(\delta>0\) such that the following **finite geometric conditions on one actual pair** \(K'\Subset D^\circ\), \(L=D^\circ\setminus K'\), suffice for separation throughout \(0<k\le K\):
\[
 d_H(D,aQ)<\delta,\qquad
 \|(\Pi_L-\Pi_P)e_i\|_H<\delta\quad (1\le i\le M).
\]
Each projection is obtained by solving a coercive Dirichlet problem on the indicated geometry. To see existence, otherwise take a matching pair for each \(M=j,\delta=1/j\). Projections are contractions, so density gives strong convergence \(\Pi_{L_j}h\to\Pi_Ph\) for every \(h\in H\). Projecting a limit-space test provides its recovery sequence. For weakly converging \(v_j\in H^1_0(L_j)\), taking inner products with \(\Pi_{L_j}h\) shows its weak limit is orthogonal to every \(h\perp H^1_0(P)\). This proves the weak Mosco condition as well and contradicts the band theorem.

If every unordered pair on a finite candidate list satisfies such a comparison, allowing the reference shapes to vary by pair, then every single prescribed plane wave in the band selects at most one member of that list. The finite projection tests concern the given geometries and require no additional scattering illuminations. The argument gives existence of \(M,\delta\) without furnishing numerical values.

## An area condition with no regularity on the limiting fluid

There is a weaker bounded-band conclusion for an arbitrary measurable set \(E\) of area \(A>0\). Assume only that every weak \(H^1\) limit of a bounded sequence of zero-extended shell tests, along any subsequence, vanishes almost everywhere outside \(E\). There is no recovery hypothesis. Retain the filled Hausdorff convergence of the Jordan enclosures to \(aQ\). With \(c_0=\pi j_{0,1}^2\) the following sufficient conditions imply eventual one-wave separation for all \(0<k\le K\) and every direction:
\[
 a\sqrt{c_0/A}\ \ge\ \max\{t_0,4\pi/w\},\qquad
                 aw/\pi\ \ge\ 4AK/c_0 .
\]
This area condition depends on the frequency ceiling. In particular it applies when the shell remains perforated over a region of positive area outside \(E\) but all bounded-energy mass vanishes there.

For a hypothetical sequence of matches, compactness of unit shell modes and planar Faber–Krahn by rearrangement give \(k^2\ge c_0/A\) at the frequency limit. Hence the outer arc is in its controlled optical regime. A cyclic list of \(2p\) strict alternations on the moving wall forces at least \(p+1\) distinct nodal domains of that real phase by planar noncrossing. Normalize their signed restrictions separately to nonnegative unit functions. Strong \(L^2\) compactness gives pairwise disjoint limits supported in \(E\), each of energy at most \(k^2\). Faber–Krahn for a Sobolev function in the plane says each of these nonzero sets has area at least \(c_0/k^2\). Thus \(2p\le 2Ak^2/c_0-2\). The outer wall carries a limiting list of length at least \(kaw/\pi-3\), which persists by harmonic coordinates. The stated scale conditions imply
\[
        k(aw/\pi-2Ak/c_0)\ \ge\ kaw/(2\pi)\ \ge\ 2 ,
\]
so the outer list exceeds the area bound. The case \(A=0\) already contradicts compactness of one normalized mode. The noncrossing count and a spectral refinement for disconnected limits are proved in the [rough-pocket index bound](analytic-pocket-sign-count-at-arbitrary-multiple-resonances.md).

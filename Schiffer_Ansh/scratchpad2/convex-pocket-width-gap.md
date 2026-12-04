# A width bound for sealed pockets of convex acoustic scatterers

At a fixed positive wavenumber \(k_0\), the one-wave aperture gap for a marked smooth sound-soft wall extends to **any fixed finite number of convex rival pieces** satisfying

\[
 k_0\sum_i \operatorname{diam} C_i\ \le\ 2n j_{n/2-1,1}.
 \tag{1}
\]

Here \(n\ge2\) and \(j_{\nu,1}\) is the first positive zero of \(J_\nu\). The individual pieces may move arbitrarily far apart. Their orientations, thicknesses and separations need no positive lower bounds. A width condition in one direction can replace (1) for long thin pieces with a fixed upper diameter bound. For at most \(n\) pieces the earlier result applies at every positive \(k_0\). [Escaping convex pieces](escaping-convex-pieces.md)

Precisely, assume the bounded smooth reference solid \(D\) has connected exterior and its total field for the one fixed illumination \((k_0,d_0)\) has no exterior joint nodal hypersurface. Fix a finite set \(P_*\) of smooth nonanalytic boundary germs. Suppose their locations cannot be covered by \(m\) convex sets contained in \(D\). For example, \(m+1\) such germs suffice if every joining segment between a distinct pair enters the true exterior. Then on every nonempty open observation aperture there are finitely many fixed cap averages of the complex far field and a positive margin in their maximum discrepancy. They separate every rival with at most \(m\) pieces satisfying (1) from every physical host in a sufficiently narrow two-sided parallel squeeze about \(D\), uniformly for \(k,d\) near \(k_0,d_0\). If the rival supports also lie in a fixed ball, finitely many raw directions suffice. The statement concerns the distance from the rival class to these particular measured data.

## 1. Projections count the pieces that seal a pocket

Let \(K=\bigcup_i C_i\) be a finite union of compact convex sets, and let \(P\) be a bounded connected component of \(\mathbb R^n\setminus K\). For a unit vector \(e\), write \(w_e\) for the diameter of the projection on the \(e\)-axis. Then

\[
 n\,w_e(P)\ \le\ \sum_i w_e(C_i),\qquad
 \operatorname{diam} P\ \le\ n^{-1}\sum_i\operatorname{diam} C_i .
 \tag{2}
\]

For each \(s\) in the projection of \(P\), choose \(x\in P\) on the slice \(e\cdot x=s\). In this \((n-1)\)-dimensional hyperplane, the point \(x\) has no free ray to infinity. If the hyperplane meets at most \(n-1\) pieces, strictly separate \(x\) from each of their compact convex sections, writing \(a_i\cdot(y-x)>0\) on each. Rank deficiency of the normals gives a perpendicular escape ray. At full rank there are exactly \(n-1\) linearly independent normals, and the solution of \(a_i\cdot v=-1\) gives an escape ray. With no sections every ray works. The contradiction shows at least \(n\) pieces meet the slice. The projection of the connected open \(P\) is an interval, so integration in \(s\) proves the first inequality. Supremum over \(e\) gives the second.

Writing \(\omega_n=|B_1|\), isodiametry and Faber–Krahn now give

\[
 |P|<\omega_n\left(\frac{\sum_i\operatorname{diam} C_i}{2n}\right)^n,
 \qquad
 \lambda_1^{\mathrm D}(P)>
 \left(\frac{2n j_{n/2-1,1}}{\sum_i\operatorname{diam} C_i}\right)^2 .
 \tag{3}
\]

The strict inequality in volume holds even when a smooth-looking pocket contains slits. Equality in the isodiametric inequality requires equality almost everywhere with an open ball \(B\). Openness of \(P\) then gives \(\overline P=\overline B\), so \(\partial B\subset\partial P\subset K\). The finite closed cover of \(\partial B\) by the \(C_i\) must have a member containing a relatively open spherical patch. Such a patch contains \(n+1\) affinely independent points, and the interior of their simplex lies in \(B\cap C_i\). Its positive volume contradicts \(P\cap C_i=\varnothing\) and \(|B\setminus P|=0\). This excludes the whole equality class, including a ball with capacity-positive, measure-zero material in its interior.

One anisotropic replacement is \(k_0\sum_i w_e(C_i)\le n\pi\) in some common direction \(e\). Indeed for every orthonormal frame \((e_a)_{a=1}^n\) the enclosing rectangular box gives

\[
 \lambda_1^{\mathrm D}(P)\ \ge\
 \pi^2\sum_{a=1}^{n}\frac{1}{w_{e_a}(P)^2}
 \ \ge\ n^2\pi^2\sum_{a=1}^{n}\frac{1}{(\sum_i w_{e_a}(C_i))^2}.
\]

If a width sum is zero, no bounded open pocket exists. Otherwise the contributions from the other \(n-1\) independent directions are strictly positive. Thus equality in the single-direction cutoff still gives \(\lambda_1^{\mathrm D}(P)>k_0^2\). Each configuration may select its own certificate direction, since those directions have a convergent subsequence. The original fixed upper bound on individual diameters is retained when (1) is replaced by the width test. Another bound follows from the support functions of the Minkowski difference bodies:

\[
 n(\operatorname{conv}P-\operatorname{conv}P)
 \subset\sum_i(C_i-C_i),\qquad
 |P|\le(2n)^{-n}\left|\sum_i(C_i-C_i)\right|.
\]

The second inequality uses Brunn–Minkowski applied to \(\operatorname{conv}P\) and its negative. Both tests use only the shapes of individual pieces up to translation. Dropping pieces from a cluster can only reduce their right-hand bounds.

## 2. The filled limit and the visible acoustic response

Track pieces by their centers. For a convergent parameter sequence, pass to classes of pieces separated by bounded relative distances, with distinct classes escaping each other. In each recentered class take Hausdorff limits piece by piece. The local Dirichlet spaces converge in the Mosco sense, including at flat positive-capacity limits. Delete all limiting pieces of affine dimension at most \(n-2\), which have zero Sobolev capacity. Call the remaining actual union \(L\). Its **exterior fill** is

\[
 \widehat L=\mathbb R^n\setminus E_\infty(L),
\]

where \(E_\infty(L)\) is the unbounded component of the complement. Each open pocket of \(\widehat L\setminus L\) is included in the fill. Formula (3) applies to these pockets of the effective set after deletion. Piece diameters and widths pass to each local Hausdorff limit.

In a fixed reporting ball use the outgoing sphere Dirichlet-to-Neumann form. A homogeneous solution vanishes in \(E_\infty(L)\) by the radiation identity and Rellich's lemma. Its restriction to each bounded pocket \(P\) belongs to \(H^1_0(P)\). Indeed the zero-extended variational field vanishes quasi-everywhere on \(\partial P\subset L\); equivalently, approximate a compactly localized field in the Dirichlet space by smooth functions supported off \(L\), restrict to the component, and pass to the \(H^1\) limit. The energy identity excludes a nonzero restriction because \(\lambda_1^{\mathrm D}(P)>k_0^2\). This gives uniqueness for the local limiting form on the full space, including its otherwise invisible bounded components. Endpoint equality in (1) is allowed because the limiting inequalities in (3) are strict.

Suppose the recentered local resolvents on arbitrary bounded incoming waves were unbounded. Normalize their solutions to \(H^1\) norm one with residuals tending to zero. Weak Mosco closure, strong test recovery and sphere Dirichlet-to-Neumann continuity pass to the homogeneous limit equation. Its only solution is zero. Strong \(L^2\) compactness and the uniform Gårding estimate contradict normalization. The translated acoustic interaction between two fixed reporting balls costs \(O(\mathrm{distance}^{-(n-1)/2})\) in the local incoming \(H^1\) norm by differentiated free Green kernels. Thus the finite interaction system converges to the isolated cluster systems. Translated escaping columns tend weakly to zero on the aperture. Only the bounded class can match the true column weakly. This uses the proof of the escaping-piece decomposition with the above pocket uniqueness in place of the connected-exterior hypothesis. [Compactness and finite measurements](escaping-convex-pieces.md)

## 3. Nonanalytic marks lie in actual pieces

For a hypothetical match let \(L\) be the bounded cluster limit, including the possibility that all its effective pieces have disappeared. Its exterior field lives on \(E_\infty(L)=\mathbb R^n\setminus\widehat L\). Every point of \(\partial\widehat L\) belongs to \(L\) and is regular for the variational zero Dirichlet condition. Indeed a retained convex piece through that point contains at each small scale a comparable dilate of a fixed positive-capacity subset of an \((n-1)\)-disk. This supplies the relative-capacity lower bound in Wiener's criterion, also in dimension two. For Helmholtz, Kato's inequality and local boundedness for \(-\Delta|u|\le k_0^2|u|\) give a bounded local right-hand side. Subtracting its continuous Newtonian potential reduces boundary continuity of each quadrature to harmonic Wiener regularity. [Boundary regularity for variational solutions](https://ems.press/journals/aihpc/articles/4076898)

The physical nonzero set in the exterior of \(D\) is path connected, since its excluded analytic common zero set has local real dimension at most \(n-2\). Equality on the aperture implies equality in the unbounded common exterior. A path from infinity inside the native nonzero exterior cannot first hit \(\widehat L\). Up to first contact it stays in the unbounded common exterior, and at the contact point the variational field has limit zero. It follows that \(\widehat L\cap E_D\) consists entirely of native common zeros.

No **open** pocket can meet \(E_D\), since its intersection there would be a nonempty open set of zeros. No actual retained piece can meet \(E_D\) either, since any protrusion would contain a relatively open portion of dimension at least \(n-1\) in the joint zero set. Thus \(\widehat L\subset D\). A missing marked point has a ball outside \(\widehat L\), on which the rival solution is analytic and vanishes on the smooth true wall germ. The smooth graph theorem implies that this wall germ is analytic, a contradiction. Finally a mark on \(\partial D\) cannot be in an open pocket of \(\widehat L\), since no open neighborhood of the mark lies in \(D\). Therefore **each mark belongs to \(L\) itself**, and assigning marks to positive-capacity convex pieces contradicts the assumed convex cover number. The empty bounded cluster is excluded directly by the nonzero native far field. [Smooth nonanalytic marker theorem](../scratchpad/nodal-marker-regularity.md)

If finitely many cap averages did not separate nearby data uniformly, choose a sequence with squeeze and parameter errors tending to zero and the first \(j\) cap averages in a countable angular basis agreeing within \(1/j\). The smooth reference squeeze gives convergence of the host data. Weak cluster compactness gives a bounded cluster agreeing on every cap. This gives equality across the aperture by differentiation and then on the sphere by analytic continuation, contrary to the preceding paragraph.

## 4. A shorter planar enclosing polygon

In dimension two every bounded complementary pocket lies inside a convex polygon with at most \(m\) vertices and perimeter at most \(S=\sum_i\operatorname{diam} C_i\). For \(m\ge3\) this gives the stronger inclusive cutoff

\[
 k_0 S \ \le\ 2j_{0,1}\sqrt{\pi m\tan(\pi/m)} .
 \tag{4}
\]

The right side tends to \(2\pi j_{0,1}\) as the number of pieces increases. With fewer than three pieces there are no bounded pockets.

Fix \(y\) in a bounded pocket \(P\) and \(0<\epsilon<\operatorname{dist}(y,K)/2\). A loop in \(\bigcup_i (C_i+B_\epsilon)\) has nonzero winding about \(y\). To construct it, take a translated square grid with cell diameter \(<\epsilon\) such that \(y\) lies in a cell interior. Mark all closed cells hitting \(K\). The unmarked cell of \(y\) has a finite edge-connected component of unmarked cells. Otherwise paths through the interiors of these cells and the midpoints of shared free edges would escape the bounded \(P\). Sum the positively oriented boundaries of those cells. Interior edges cancel. Each remaining edge belongs to an adjacent marked cell and lies in the open \(\epsilon\)-neighborhood of \(K\). The sum has winding one about \(y\). Its finite directed cycles therefore include a loop with nonzero winding.

Cover that loop by the open convex sets \(C_i+B_\epsilon\), subdivide its parametrization using a Lebesgue number, and replace each subarc by its chord inside the same piece. Winding about \(y\) is unchanged. If the polygon visits some piece twice, write its two designated edges as \(a\to b\) and \(c\to d\), with intervening paths \(b\leadsto c\) and \(d\leadsto a\). Close those two paths separately by the straight chords \(c\to b\) and \(a\to d\). The difference of the old cycle and the two new cycles is the cycle \(a\to b\to c\to d\to a\) in one thickened convex piece and has zero winding. Keep a new cycle of nonzero winding. It has fewer edges; adjacent repeated labels can also be combined directly by one chord. Iteration gives a polygonal loop with each edge in a different thickened piece. Its length is at most \(S+2m\epsilon\).

Take a sequence \(\epsilon\downarrow0\) and pass to subsequences with fixed cyclic labels and convergent vertices. Limiting edges lie in their actual convex pieces. The limiting loop lies in \(K\), and its winding about \(y\) remains nonzero by uniform convergence and the positive distance of \(y\) from \(K\). Its winding is constant on all of the connected pocket \(P\), which therefore lies in the convex hull of this loop. The hull perimeter is at most the loop length, even if the loop crosses itself. Indeed, in each direction the total projected variation of a closed loop is at least twice the width of its convex hull. Integration in angle gives the bound by the planar Cauchy perimeter formula.

A convex polygon of perimeter at most \(S\) with at most \(m\) vertices has area at most \(S^2/(4m\tan(\pi/m))\). For completeness, a maximizer exists by compactness after fixing one vertex and uses full perimeter. Let \(q\) be its count of extreme vertices. At this strictly convex \(q\)-gon, varying its vertices with the perimeter constraint gives the stationarity of area. Write \(t_-,t_+\) for consecutive unit edges, of lengths \(\ell_-,\ell_+\), at one vertex. The area gradient is a perpendicular rotation of \((\ell_-t_-+\ell_+t_+)/2\), and the perimeter gradient is \(t_--t_+\). Orthogonality of the area gradient to \(t_-+t_+\) forces \(\ell_-=\ell_+\). Taking magnitudes in the multiplier relation then gives a common value of the cotangent of half the turning angle at every vertex. Thus the maximizer is a regular \(q\)-gon. Its area is \(S^2/(4q\tan(\pi/q))\), increasing with \(q\ge3\).

Faber–Krahn and the preceding area estimate give \(\lambda_1^{\mathrm D}(P)>(2j_{0,1}\sqrt{\pi m\tan(\pi/m)}/S)^2\). For strictness, the compact convex polygonal hull attaining the maximal permitted area is not a disk. Equivalently, equality in Faber–Krahn would require equality almost everywhere with a disk, excluded directly in Section 1 even when the pocket contains slits. The area estimate itself is attained by a regular polygonal screen made of individual edges.

**What worked.** The slice bound controls acoustic resonances that could otherwise appear when several convex pieces meet in the limit. In the plane a short cycle in the pieces captures an entire pocket and improves the cutoff. Mark capture uses the exterior fill for propagation and actual nonpolar pieces for the convex covering contradiction.

**Limit.** The exterior field by itself sees the fill. This proof gives a positive gap for the specified marked-wall class. It does not identify the volume of material behind an unseen closed boundary or prove ellipsoid material recovery for limits with hidden pockets. A pocket resonance allowed above the size or width threshold can obstruct the uniform bound on the local solution operators.

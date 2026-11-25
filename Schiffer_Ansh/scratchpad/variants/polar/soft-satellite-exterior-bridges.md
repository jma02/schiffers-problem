# An ordinary exterior ball opens the nonzero exterior of a prescribed obstacle

Let \(D\subset\mathbb R^n\), \(n\ge2\), be an arbitrary bounded admissible sound-soft solid with \(C^2\) wall and connected exterior. Prescribe a traveling plane wave \(e^{ikd\cdot x}\). In **every exterior open patch** there are centers \(y\) such that for **every sufficiently small** \(\rho>0\), the nonzero exterior of
\[
                    D_\rho=D\cup B_\rho(y)
\]
is connected. The eligible centers include an open dense subset of the exterior. One can use the **same center and the same upper radius bound** for all \(k\) in any prescribed compact positive band with \(d\) fixed. Thus a single far-field column of the augmented solid places every admissible sound-soft rival inside that solid, including at exceptional frequencies of the bare \(D\). This theorem concerns actual small sound-soft balls under a single illumination, with \(D\) itself kept fixed.

## 1. The field produced by the ball

Write \(U(k,x)\) for the bare total field, \(G_k(x,y)\) for the reciprocal outgoing exterior Dirichlet Green function for \(-\Delta-k^2\), and set
\[
 c_\rho=(n-2)|S^{n-1}|\rho^{n-2}\ (n>2),\qquad
 c_\rho=2\pi/|\log\rho|\ (n=2).
\]
On each compact set in the exterior away from \(y\),
\[
 U_\rho(k,x)=U(k,x)-c_\rho U(k,y)G_k(x,y)+o(c_\rho).       \tag{1}
\]
The expansion holds in \(C^1\), uniformly on compact positive \(k\)-bands and compact center sets separated from the observations and \(D\). It holds also for the scattered far-field correction. The convergence retains uniform radiating decay outside a common large ball by Green representation on a fixed enclosing sphere.

Here is a direct layer proof. Integrate \(G_k(x,y+\rho\eta)\) against a density \(\sigma(\eta)dS_\eta\) on the *unit* sphere to cancel the incident total trace \(U(k,y+\rho\xi)\). In \(n>2\) scale the boundary operator by \(\rho^{n-2}\); it converges from \(H^{-1/2}\) to \(H^{1/2}\) in norm to the Newton single layer on the unit sphere. The smooth reflection term scaled by \(\rho^{n-2}\) tends to zero. For the free term put \(t=k\rho,\ r=|\xi-\eta|\le2\). The small-argument fundamental solution, after subtraction of the Newton term, together with its first spatial derivatives, is bounded for \(0<t<1/4\) by \(C t(1+|\log r|)(1+r^{3-n})\). Indeed in \(n=3\) expand \(e^{itr}/(4\pi r)\); in \(n=4\) the first remainder is logarithmic with coefficient \(O(t^2)\); in \(n>4\) the first correction is \(O(t^2r^{4-n})\), and all later powers and even-dimensional logarithms obey the displayed majorant (including \(t^2|\log t|\le Ct\)). This majorant is integrable on the \((n-1)\)-sphere uniformly in its center. Schur's test gives \(O(t)\) from \(L^2\) to \(H^1\), symmetry gives the dual bound, and interpolation gives the claimed operator norm. The static operator has eigenvalue \(1/(2l+n-2)\) at each spherical degree \(l\). Consequently \(\sigma=-\rho^{n-2}[(n-2)U(k,y)+o(1)]\) in \(H^{-1/2}\).

In \(n=2\), the scaled operator is the sum of \((|\log\rho|/(2\pi)+a_k(y))\int\sigma\), the static circular logarithmic layer (zero on constants, eigenvalue \(1/(2|l|)\) at \(l\ne0\)), and a remainder of operator norm \(O(\rho+\rho^2|\log\rho|)\). The smooth reflected part has a constant leading kernel; the small-argument Hankel expansion supplies the other term. The right side is \(-U(k,y)+O(\rho)\). Splitting the mean and mean-zero equations gives \(\int\sigma=-c_\rho U(k,y)+o(c_\rho)\) and mean-zero density \(O(\rho)=o(c_\rho)\). Inserting these densities into the observation kernel, smooth in \(\eta\) away from \(y\), gives (1). Small-diameter ball interior eigenvalues are above the band, so the constructed layer solves the ordinary physical scattering problem. The three-dimensional capacitance law also appears in [Ramm's small-body scattering analysis](https://arxiv.org/abs/0707.3041), and the planar scaling in [the two-dimensional soft-disk Foldy–Lax analysis](https://www.sciencedirect.com/science/article/pii/S0165212512000765).

## 2. Independent phase movements at arbitrary distinct exterior points

At \(k=k_*\), for pairwise distinct points \(x_j\) in the exterior and arbitrary fixed nonzero complex coefficients \(a_j\), the real-analytic functions of \(y\)
\[
                  \Im\{a_jU(k_*,y)G_{k_*}(x_j,y)\}           \tag{2}
\]
are real-linearly independent on every exterior open patch away from the \(x_j\). Indeed a nonzero real relation would make \(U(k_*,y)W(y)\) real by analytic continuation on the connected punctured exterior, where \(W=\sum b_ja_jG_{k_*}(x_j,\cdot)\) is outgoing. Its far-field pattern is nonzero, by Rellich and the distinct point poles. Choose an observation direction \(\omega\) in its nonzero open set with \(1+d\cdot\omega\ne0\). On that ray,
\[
 r^{(n-1)/2}U(k_*,r\omega)W(r\omega)
       =W^\infty(\omega)e^{ik_*r(1+d\cdot\omega)}+o(1).
\]
Its imaginary part cannot vanish for all \(r\). This argument uses the prescribed traveling plane rather than extra conductors or adjustable source phases.

## 3. Finite witnesses in a bounded region

Choose \(R\) beyond which \(U\), and subsequently \(U_\rho\), is nonzero throughout the band, using uniform radiation decay. Let \(M\) be the volume of a ball whose first Dirichlet eigenvalue is the square of the upper band endpoint. Omit a closed small center ball \(P\Subset E_D\) inside any prescribed center patch, with volume \(<M/4\). At fixed \(k_*\), choose finitely many compact balls where \(U\ne0\), avoiding \(P\), that cover \(B_R\cap E_D\) up to total omitted volume \(<M\), with strict slack. This is possible by inner regularity, as the analytic field's zero set has zero volume. Connect their centers to the far exterior along compact paths in \(E_D\) that avoid \(P\). Removing an interior closed ball preserves path-connectedness, by detours around a slightly larger concentric sphere. Paths can be taken transverse to the regular zeros of \(v=\Re U\), off the codimension-two singular locus, with finitely many crossings and with endpoints having \(v\ne0\). A different regular point in a target ball can be used as needed. The auxiliary ball then misses every witness path and target ball.

At a common zero \(x\) on such a path, \(dv/ds\ne0\). If the imaginary component does not vanish identically on the local analytic regular sheet \(v=0\), move the crossing slightly to pass where \(U\ne0\). Otherwise the sheet is a genuine complex wall there. Select two distinct nearby points \(x_1,x_2\) on the sheet and two short analytic transverse straight tracks across it in the same chart. Both track endpoints on each respective side can be joined locally to the original path in \(v>0\) or \(v<0\). These connectors, all path portions outside the crossings, and the target balls have a uniformly positive bare field modulus. Choose mutually distinct track points over all crossings. With \(\rho\) small these compact portions persist. The two tracks act as alternatives at each single passage.

Whenever the resulting paths all reach the far exterior for \(U_\rho\), its full nonzero exterior is connected. Any other component \(\Omega\) of \(\{U_\rho\ne0\}\) would be bounded and disjoint from every protected ball. It has zero trace, including on the physical walls, and a nontrivial real phase belongs to \(H^1_0(\Omega)\) with Rayleigh quotient \(k^2\). For an arbitrary boundary this follows by zero extension and truncating the positive/negative real parts at levels \(\pm\epsilon\), which removes a neighborhood of their zeros. Faber–Krahn gives \(|\Omega|\ge M\), contradicting the strict omitted-volume bound. This step also allows the topology and count of all resulting unobserved components to vary with the radius.

## 4. Two openings at each crossing work uniformly in frequency

Use a fixed analytic parametrization \(x_j(s)\) of track \(j\) with \(x_j(0)=x_j\). For \(|k-k_*|\) small let \(s_j(k)\) solve \(\Re U(k,x_j(s))=0\) near zero. The implicit solution and
\[
 f_j(k)=\Im U(k,x_j(s_j(k)))
\]
are real analytic by analytic dependence of physical scattering on \(k>0\). Strict monotonicity of the real part along the short track, plus (1), gives a unique perturbed real zero. Its imaginary value is
\[
              f_j(k)+c_\rho[B_j(y)+o(1)]\quad
                  \text{as }(\rho,k)\longrightarrow(0,k_*),   \tag{3}
\]
where, with \(d_j=\partial_sU(k_*,x_j(0))\),
\[
 B_j(y)=-\Im\{\overline {d_j}U(k_*,y)G_{k_*}(x_j,y)\}/\Re d_j.
\]
Indeed the shift of the real zero is \(c_\rho\Re(UG)/\Re d_j+o(c_\rho)\), and adding \(\Im d_j\) times that shift yields (3). In this formula the unperturbed \(f_j(k)\) is kept exact even along paths with \(|k-k_*|\gg c_\rho\).

For each pair choose \(y\) with \(B_1 B_2\ne0\). If the analytic vector \(f=(f_1,f_2)\) has a first nonzero Taylor term \(a(k-k_*)^h\), also require \(B=(B_1,B_2)\) not parallel to \(a\). These are complements of proper real-analytic zero sets by §2. If \(f\equiv0\), either track opens. Otherwise any sequence closing both tracks would have \(|k-k_*|^h/c_\rho\) bounded above and away from zero by (3), and a subsequential signed limit would put \(B\) on the line spanned by \(a\). Both choices thus give a neighborhood of \(k_*\) and an upper bound on \(\rho\) such that at least one track opens at each crossing. The same conclusion is stable on a sufficiently small closed neighborhood of an eligible center, by uniformity in (1) and the strict algebraic tests.

For a single \(k\) one track with \(B_j\ne0\) already suffices. For a compact band, the [fixed-obstacle discrete exterior-wall theorem](../../fixed-obstacle-discrete-wall-frequencies.md) leaves only finitely many exceptional \(k_*\) for the bare \(D\) at the prescribed \(d\). Choose the above finite tests at all of them simultaneously in \(P^\circ\). On the compact remainder of the band the bare nonzero exterior is connected. For a chosen center \(y\), it stays path connected after deletion of that *single point*, in any \(n\ge2\). Choose finitely many bare nonzero target balls away from \(y\) covering all but \(<M\), then connecting paths in this punctured nonzero set. Their positive margins persist on a frequency neighborhood, for all close centers, and for all sufficiently small radii; a finite subcover suffices. This last step uses no detour through a prescribed ball inside the nonzero set. The construction works in a smaller open subset of every prescribed center patch. The union of the resulting center neighborhoods is open dense. A finite list of prescribed directions or prescribed frequency bands is allowed by simultaneous finite selection.

## 5. What the one augmented column identifies

By nonzero analytic continuation the connected nonzero exterior fixes its occupied complement, the **largest compatible solid**. Every soft rival for the augmented column lies in \(D_\rho\). On each original component one may impose either of the following independent inner-rival tests.

* A \(C^\infty\) nonanalytic wall germ forces contact, since an unmatched wall would lie in a real-analytic Helmholtz zero set. A smooth submanifold contained in a real-analytic set of the same dimension is analytic. Nested same-side contact propagates over the entire wall component. The finite-regularity alternatives in the [contact and nonanalytic-marker proof](../../connected-field-review.md) also apply.
* For a true component \(D_i\), if \(\lambda_3(D_i)>k^2\), no rival can leave any fluid open room in \(D_i\). Such a room supports both real quadratures, independent by physical unique continuation. Its Dirichlet eigenvalue \(k^2\) has multiplicity at least two and its simple ground state is strictly lower. Zero extension of the resulting three-dimensional trial space contradicts the specified \(\lambda_3\). This includes the case of completely deleting that component. See the [componentwise spectral argument](../../fixed-maximum-support-audit.md).

The satellite itself passes even its first-eigenvalue test for small enough \(\rho\), uniformly over the band. Hence if every original component passes the marker or the spectral test (using the upper band endpoint for the latter), **one augmented column fully identifies \(D_\rho\) against unrestricted admissible sound-soft rivals**. In particular, \(D\) may be any connected obstacle with one smooth nonanalytic germ. The auxiliary ball can then be removed algebraically if its position and radius were specified by the experimenter.

The marker can in fact be **any single nonanalytic \(C^2\) point per original component**, in every dimension. Fix such a point \(p\), and let \(q_p(k)=\partial_{\nu_p}U(k,p)\). Its positive-frequency dependence is real analytic and the capacitary small-\(k\) Hopf limit makes it nonzero for sufficiently small \(k\). Thus there are finitely many zeros on the chosen band. In (1) a boundary normal derivative at \(p\) is permitted, since the source is separated and local Dirichlet \(W^{2,r}\) estimates for \(r>n\) give boundary \(C^1\) control. At each zero \(k_*\), write \(q_p(k)=a(k-k_*)^h+O(|k-k_*|^{h+1})\), \(a\ne0\), and add the scalar center condition
\[
          \Im\{\bar a U(k_*,y)\partial_{\nu_p}G_{k_*}(p,y)\}\ne0.
\]
The conormal Green function, outgoing in \(y\), has nonzero far pattern. Otherwise it would vanish by Rellich, so the normal derivative at \(p\) of every exterior compactly supported smooth-source solution would vanish. Approximate in \(L^r\) the source of a cut-off signed-distance function at \(p\) by such sources. Their fields converge in \(C^1\) on a smaller boundary chart by truncated-exterior resolvent bounds and local Dirichlet \(W^{2,r}\) bootstrapping. The test function has unit normal derivative there. This contradiction and the ray oscillation of §2 make the added scalar condition dense in every center patch. All prescribed wall points and their finitely many zeros can be handled simultaneously. The same one-variable leading-vector argument as in §4 removes every perturbed conormal zero on the full band. An unmatched true wall would therefore be locally the unique regular real-analytic zero graph of a nontrivial physical quadrature at \(p\), contradicting the \(C^2\) nonanalytic germ. [Pointwise conormal and boundary-source proof](../../soft-exposed-seam-direction-test.md)

## 6. Testing a fixed candidate for an interior analytic sheet

There is a further identification experiment for completely arbitrary \(C^2\) true walls, including wholly analytic ones. Acquire two physical columns at *the same* \(k,d\): first for the bare obstacle, then with a single known small ball in the common data-determined exterior. The [finite soft list](../../soft-singular-frontier-cone-search.md) of compatible bare obstacles is \(D_1,\ldots,D_N\). All have the same \(U(k,y)\) on the accessible exterior. Pick any far-exterior patch or any patch reached from it inside the common fluid. For two different candidates \(D_i,D_j\), the difference of the Green far-field columns \(G_{i,k}^\infty(\cdot,y)-G_{j,k}^\infty(\cdot,y)\) cannot vanish throughout that patch. Otherwise Rellich in the receiver variable and reciprocity/continuation in the source variable give equal Green kernels on the unbounded common exterior, off the diagonal (the free poles in their difference cancel).

To see the contradiction, pick an exposed wall point of one obstacle lying in the other's fluid. Such an open patch exists for distinct admissible obstacles: follow a path in the latter's connected exterior from infinity to the interior of the former outside the latter, and use first contact. At an exposed boundary point \(p\), take the two equal kernels to the receiver boundary: the Dirichlet kernel for the obstacle with wall at \(p\) vanishes, whereas the other's kernel \(G(p,y)\) has the free singularity as \(y\to p\) through that common exterior. Thus the bad center set is contained in a proper real-analytic zero set (take one nonidentically-zero scalar receiver projection). Choose \(y\) avoiding these finitely many closed tests and \(U(k,y)=0\). By (1) the difference of augmented columns for each pair is
\[
 -c_\rho U(k,y)\,[G_{i,k}^\infty(\cdot,y)-G_{j,k}^\infty(\cdot,y)]+o(c_\rho).
\]
All pairs separate for all sufficiently small \(\rho>0\). A single further complex receiver suffices at any generic direction because each nonzero far difference is analytic in that direction, and there are finitely many pairs. Thus a calibrated physical probe separates every *original* candidate, including strictly inner analytic candidates. The bare column and the one additional physical reading are distinct acquisitions.

**What worked.** Reciprocal Green poles give independent aperture-free movements of two nearby tracks by moving one ordinary ball. Two track choices prevent a frequency shift from closing the same passage and yield a bandwise one-configuration containment theorem. The same response distinguishes a finite bare candidate list with one additional configuration, even when all walls are analytic.

**Where the argument stops.** At a wholly analytic large component, containment for the augmented column alone still allows a strictly smaller frequency- and radius-dependent rival. The exterior Green formula for \(x\in E_D\) supplies no continuation through the full interior of an arbitrary analytic wall; even the free Green kernel of a ball plus its reflected field can have interior continuation singularities. A fixed bare rival test in §6 does not control a moving rival having a different bare column. Neither (2) nor its two-track version establishes uniformity over an unrestricted multiparameter set of incidences.

## 7. Partial-wave and exact-rank control

In three-dimensional free space use \(d=e_1,\ k=\pi\), two real-axis observations \(x=0,e_1\), and centers \(y=r e_1\), \(r=5/4,9/4\). Then the two rows of \(4\pi\Im(UG)\) are \((4/5,-4)\) and \((4/9,-4/5)\), whose determinant is \(256/225\). For an already present isolated sufficiently small sound-soft ball, separated from these sites, this determinant remains nonzero by the layer argument, applied both to plane incidence and either fixed-source Green field. The calculation tests the independent response coefficients at physical sample locations; no bare common wall is asserted for this example. The [partial-wave verifier](../../soft-satellite-phase-check.py) follows each exact small-ball response through six radius halvings and checks convergence to these four coefficients. Moving the free-space sites to \(r=3/2,5/2\) instead makes their four imaginary coefficients all zero, a control showing why the center choice matters.

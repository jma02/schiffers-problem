# A closed limiting screen forces exponentially large fields in two real phases

Fix a real-analytic filled Jordan domain \(E\) (in particular any filled ellipse or disk), \(k>0\), and one traveling plane wave. Suppose distinct nested soft Jordan obstacles \(K_j\Subset D_j\) produce exactly the same far field at this wave, \(\overline D_j\to E\) and \(\overline K_j\to K\) in the filled-set Hausdorff metric, and the filled hull of \(K\) is \(E\). The latter means \(K\) contains \(\partial E\) and is contained in \(E\). The smoothness required of the individual obstacles is \(C^2\). Their curvature and the number or width of channels can vary without bound. Let \(S_j=D_j\setminus\overline K_j\), let \(U_j\) be the total field of \(K_j\), and let \(\Phi_j\) be its normalized exterior conformal coordinate. Write
\[
  \eta_j=\sup_{S_j}\log|\Phi_j|,\qquad
  \epsilon_j=d_H(\overline K_j,K)+d_H(\overline D_j,E).
\]
Then \(\eta_j\le C\sqrt{\epsilon_j}\to0\). There exist \(b,c>0\) independent of sufficiently large \(j\) such that
\[
       \min_{\alpha\in\mathbb R}
       \|\Re(e^{i\alpha}U_j)\|_{L^2(S_j)}
          \ \ge\ b\exp(c/\eta_j).                                      \tag{1}
\]
In addition \(k^2\) must have Dirichlet multiplicity at least two in the disjoint union of the bounded components of \(\mathbb C\setminus K\). This rules out a limiting unfilled screen with just one resonant chamber of multiplicity one, regardless of how complicated the openings were or how often the outer obstacle developed slits. In particular \(K=\partial E\) is excluded whenever the Dirichlet multiplicity of \(k^2\) in \(E^\circ\) is at most one.

## 1. All channels fit into one thin conformal annulus

Write \(g_j=\Phi_j^{-1}\), with \(g_j(t)=a_j t+O(1)\) at infinity, \(a_j>0\). The capacities \(a_j\) are bounded above and below independently of \(j\): the solids lie in a fixed disk and their diameters are bounded below, so Koebe's quarter theorem gives \(a_j\ge\operatorname{diam}K_j/4\). For \(p\in\overline K_j\) the normalized univalent disk function \(a_j/(g_j(1/\zeta)-p)\) has modulus at most \(|\zeta|/(1-|\zeta|)^2\) by the Koebe growth theorem. Consequently at any exterior \(z\), with \(r=|\Phi_j(z)|^{-1}\),
\[
              \operatorname{dist}(z,\overline K_j)\ge a_j(1-r)^2/r.
\]
This bounds the exterior Green function \(G_j=\log|\Phi_j|\) by \(C\sqrt{\operatorname{dist}(z,\overline K_j)}\) when the distance is small. Extend \(G_j\) by zero through the solid, giving a continuous subharmonic function. On \(K\), \(G_j=O(\sqrt{\epsilon_j})\), and the maximum principle gives the same throughout each bounded component of its complement. All points of \(D_j\) outside \(E\) are within \(\epsilon_j\) of \(\partial E\subset K\), which proves the bound on \(\eta_j\).

On compact subsets of the exterior of \(E\), \(\Phi_j\to\Phi_E\) with derivatives. One way to verify this is to apply the preceding Green bound near \(\partial E\) to identify the unique harmonic limit of \(G_j\); the coefficient of \(\log|z|\) at infinity is one by compact containment and the uniform capacity bounds. Conjugate harmonic derivatives and the positive normalization at infinity identify the normalized holomorphic maps. In every bounded chamber \(C\) of \(\mathbb C\setminus K\), each compact subset is eventually exterior to \(K_j\) and \(1\le|\Phi_j|\le e^{O(\sqrt{\epsilon_j})}\). Montel's theorem and the open mapping theorem show that on a subsequence \(\Phi_j\) converges in \(C\) to a single constant of modulus one. A diagonal subsequence works for all the countably many chambers.

**What worked.** Physical chambers can have macroscopic diameters and areas. Connectivity of the inner obstacle nevertheless forces the whole physical shell into \(0<s<\eta_j\) in the conformal coordinates \(s=\log|\Phi_j|,\ \beta=\arg\Phi_j\).

**Where it stops.** A chamber's limiting angle records its coordinate as seen from infinity. Geometry alone does not identify it with any zero of the limiting outer normal derivative.

## 2. The measured outer flux stays spread around the angular circle

Let \(q_j\) be the outer-obstacle total normal derivative on \(\partial D_j\), with the fixed convention pointing into the exterior, and let \(q_E\) denote the analogous trace. The following weak convergence of complex measures on the angular circle requires no pointwise convergence of \(\Phi_j\) on the moving walls:
\[
   (\arg\Phi_j)_*(q_j\,d\ell|_{\partial D_j})
       \ \rightharpoonup\
   (\arg\Phi_E)_*(q_E\,d\ell|_{\partial E}).                         \tag{2}
\]
In fact the zero extensions of the outer total fields converge strongly in \(H^1\) on a fixed enclosing disk to the zero extension of the field of \(E\). Planar Dirichlet Mosco convergence applies to the connected \(\overline D_j\), and the limit has connected exterior. The exterior variational proof is in [the filled-ellipse Hausdorff argument](hausdorff-near-ellipse.md). For strong convergence, the compact \(L^2\) convergence, the real parts of the variational identities, and smooth Cauchy convergence on an outer measurement circle give convergence of gradient norms as well as weak convergence.

There is a uniform total variation bound \(\int_{\partial D_j}|q_j|\le C\). On a truncated exterior apply \(\Delta |v|\ge-k^2|v|\) to each of the two real parts \(v\) of the physical outer field. At the inner boundary the outward normal derivative of \(|v|\) is \(-|\partial_\nu v|\). The resulting absolute boundary integral is bounded by the integral of \(|\partial_\nu v|\) on the fixed measurement circle plus \(k^2\int|v|\). This also follows by regularizing the absolute value before taking the boundary limit, or integrating on superlevel and sublevel sets before sending the levels to zero.

For integer \(n\ge 1\), use the exterior test \(T_j=\Phi_j^{-n}\) or its complex conjugate times a fixed smooth enclosing cutoff equal to one on the obstacles. The bare \(T_j\) has modulus at most one and Dirichlet energy independent of \(j\), by conformal invariance and the corresponding calculation for \(t^{-n}\) on \(|t|>1\). Integrate by parts in the physical exterior of \(D_j\) to express \(\int_{\partial D_j}q_j T_j\) as the usual gradient and mass pairings. On fixed compact subsets outside \(E\) the test converges smoothly to its counterpart for \(E\). All remaining gradient errors are small by Cauchy–Schwarz: the zero-extended physical fields converge strongly in \(H^1\), their limit has zero energy inside \(E\), and its energy in a shrinking collar of \(\partial E\) tends to zero. The mass errors have the same conclusion. The constant test with cutoff treats \(n=0\). On the moving wall \(|\Phi_j|^{-n}=1+O_n(\eta_j)\) and the total variation is uniformly bounded. These Fourier moments imply (2).

For each \(\alpha\), the signed limiting measure for \(\Re(e^{i\alpha}q_j)\) has a nonzero restriction to *every open angular interval*. The outer true field's real phase has zero Dirichlet data. Its normal derivative cannot vanish on any open wall arc by boundary Cauchy uniqueness and because the far-field physical asymptotic of this real phase is an oscillating cosine of amplitude one. The analytic exterior map parametrizes the wall diffeomorphically. In any fixed finite family of angular intervals with nonempty interiors, the total absolute flux on each interval is consequently bounded below by a common positive constant for all large \(j\) and *all* \(\alpha\). Indeed any violating sequence has a convergent phase subsequence, contrary to (2) and the lower semicontinuity of its variation on open intervals.

**What worked.** Univalence gives a sequence of bounded-energy Fourier tests on the moving domains. Thus the measured flux has a diffuse weak limit even if the moving wall is extremely wrinkled and its pointwise angular coordinates cannot be compared.

**Where it stops.** Weak convergence of the flux allows arbitrarily fine oscillations and gives no upper bound on the field stored behind the screen.

## 3. A low-area angular interval transmits exponentially little normalized flux

For a real Dirichlet eigenfunction \(v\) on \(S_j\) at eigenvalue \(k^2\), write \(A(I)\) for the physical Dirichlet energy in the angular interval \(I\), or equivalently the flat Dirichlet energy of its conformal pullback there. Extend that pullback by zero through the rest of the cylinder \(0<s<\eta_j\). Choose a fixed finite partition into \(M\) equal angular intervals with \(M\) so large that at least one interval \(I\) has physical shell area less than \(\pi j_{0,1}^2/(2k^2)\). This is possible uniformly since the shells lie in a fixed physical disk. Any angular cutoff supported in \(I\) then has the Faber–Krahn estimate
\[
           2k^2\int \chi^2 v^2\,dx\ \le\ \int|\nabla(\chi v)|^2\,dx .
\]
For the distance \(\ell\) collar of each angular endpoint use a piecewise linear cutoff rising to one with \(|\chi'|\le1/\ell\). The eigenfunction cutoff identity and the Dirichlet Poincaré estimate in \(0<s<\eta_j\) give
\[
\begin{split}
\int|\nabla(\chi v)|^2\,dx
 &\le 2\int |\nabla\chi|^2 |v|^2\,dx
  =2\int |\chi'(\beta)|^2 |\widetilde v|^2\,ds\,d\beta \\
 &\le 2\bigl(\eta_j/(\pi\ell)\bigr)^2 A(I).
\end{split}
\]
The left side bounds \(A(I')\) on the shrunken interval where \(\chi=1\). Set \(\ell=2\eta_j\), and iterate on subintervals, all having the same Faber–Krahn bound. The middle half of \(I\), denoted \(J\), therefore has both gradient energy and squared physical \(L^2\) mass bounded by \(C e^{-c/\eta_j}\|v\|_{L^2(S_j)}^2\). For the mass bound retain one final cutoff around \(J\) and use the first displayed inequality.

Let \(I_0\) be the middle quarter of \(I\). Let \(H\) be harmonic in \(S_j\), zero on the inner obstacle, with smooth outer data between zero and one supported at angles in \(I_0\). At a point whose angle lies outside \(J\), the maximum principle in conformal coordinates gives
\[
                      H\le C e^{-c/\eta_j}.
\]
Indeed such a point is an angular distance at least \(|I|/8\) from the support. In the rectangle spanning that much angular distance to either side of the point, \(H\) is bounded above by the harmonic function on the full flat strip rectangle equal to one on its vertical sides and zero on its horizontal sides. On extra physical walls within the rectangle the actual \(H\) is zero. At the middle angular line the sine expansion for the harmonic majorant is bounded by the sum of \(4/(\pi n\cosh(n\pi |I|/(8\eta_j)))\) over positive odd \(n\). This proves the bound. If a corner of the comparison rectangle meets the wall, bounded harmonic approximation gives the same estimate.

Green's identity and the absolute-value subsolution give
\[
             \int_{\partial D_j} H |\partial_\nu v|\,d\ell
                       \le k^2\int_{S_j} H |v|\,dx .
\]
For example approximate separately the positive and negative parts of \(v\), keeping the nonnegative interior nodal measure in the absolute-value identity. On \(J\) use its preceding \(L^2\) bound; off \(J\) use the harmonic bound and uniform area. Approximating the indicator on the open interval \(I_0\) by admissible outer data yields
\[
        \int_{\partial D_j:\,\beta\in I_0}|\partial_\nu v|\,d\ell
             \le C e^{-c/\eta_j}\|v\|_{L^2(S_j)} .                  \tag{3}
\]
Take \(v=\Re(e^{i\alpha}U_j)\). Exact far-field equality implies its outer Dirichlet trace is zero and its normal trace is the measured \(\Re(e^{i\alpha}q_j)\), up to the harmless orientation sign. Experiment 2 gives a common positive lower bound on the left of (3), even as the selected interval varies among the fixed \(M\) choices. This proves (1).

More generally a weak limit of the angular pushforwards of physical shell area has at most finitely many atoms of mass \(\ge\pi j_{0,1}^2/(2k^2)\). Every other angle has a neighborhood where the cutoff proof applies on a fixed interval, by taking its closure within a small-area interval. Consequently every weak limit of the *absolute* outer flux of \(L^2\)-normalized real shell eigenfunctions is supported on those finitely many angles. The variation bound follows directly from the same Green calculation with harmonic boundary data bounded by one. This is a statement about the normalized resonances. The unnormalized measured normal data have the different weak limit in (2).

**What worked.** Transverse Poincaré controls the angular cutoff cost in the thin conformal strip, while physical Faber–Krahn controls the spectral term. This estimate needs neither a straight physical neck, an upper bound on physical gradients, nor a sign on the unknown eigenfunction.

**Where it stops.** Equation (1) is a necessary amplification rate for a collision. With no quantitative geometric restriction on the rival, trapped resonances can have uncontrolled amplitudes, and this proof supplies no contradictory upper estimate for all rivals.

## 4. The actual trapped chambers need two resonances

For each \(j\) diagonalize the real \(2\times2\) Gram matrix in \(L^2(S_j)\) of \(\Re U_j,\Im U_j\). By (1) both eigenvalues diverge. Normalize their two orthogonal phase combinations to unit shell \(L^2\) norm and extend each into the physical exterior of \(D_j\) using the corresponding normalized real combination there. Set them zero on \(\overline K_j\). The two functions have shell Dirichlet energy \(k^2\) each. Their portions outside \(D_j\) tend to zero in \(H^1\) on a fixed enclosing disk, since the unnormalized outer fields are bounded there. Each normalized field satisfies the homogeneous Helmholtz equation weakly against tests vanishing on \(\overline K_j\) and compactly supported in the enclosing disk. The outer wall is an internal nodal wall across which the two physical pieces match with their first derivatives.

Take a common weak \(H^1\), strong \(L^2\) subsequence on the disk. The limits are orthonormal in \(L^2\), vanish outside \(E\), and vanish quasi-everywhere on \(K\) by planar Dirichlet Mosco convergence for the single connected solids \(\overline K_j\to K\). Approximating tests by the same convergence, or simply testing on each compactly supported smooth function off \(K\), gives \(-\Delta v=k^2v\) in every chamber. Vanishing quasi-everywhere on \(K\) and outside a compact subset of the enclosing disk gives Dirichlet \(H^1_0\) membership on the union of bounded chambers. Accordingly the claimed sum of chamber eigenspace dimensions is at least two. Only finitely many chambers can resonate at \(k^2\) by their Faber–Krahn area lower bounds.

**What worked.** Normalizing both independent physical phases removes the entire exterior forcing in the limit. The only fixed Dirichlet constraint in this last argument is the smaller obstacle. Thus additional slits developed by the outer shapes do not create fictitious resonances in the criterion.

**Where it stops.** Two distinct resonant chambers or one multiple chamber eigenvalue satisfy this necessary index condition. The argument does not show that any limiting harmonic-measure angle must be a zero of \(q_E\), or remove every continuum with \(\operatorname{fill}K=E\).

## 5. A nested countersequence near an ellipse needs at least one trapped resonance even when its limiting hull is unknown

Specialize to \(E\) an ellipse or disk. Keep strict nesting and connectedness of both solids, but drop the assumption \(\operatorname{fill}K=E\). Then \(\|U_j\|_{L^2(S_j)}\to\infty\), and some bounded component of \(\mathbb C\setminus K\) has a Dirichlet eigenfunction at \(k^2\).

To see this, if any subsequence of complex shell norms remained bounded, the shell eigenfunction identity and the uniform outer energy would bound the entire physical \(H^1\) norm on an enclosing disk. A weak limit vanishes quasi-everywhere on \(K\) by Mosco, and solves the equations off \(K\). In the unbounded complementary component it has the ellipse far field by the known exterior convergence. Its restriction to that component extends by zero through \(\operatorname{fill}K\) as an \(H^1\) field: the limit is in the Dirichlet space away from \(K\) after localization, and the Dirichlet space of a disconnected open set splits as the orthogonal sum for its components. Thus the nonseparating continuum \(\operatorname{fill}K\) produces the ellipse far field. Experiment 2 of [the continuum identification argument](hausdorff-near-ellipse.md) implies \(\operatorname{fill}K=E\). The singleton case has zero capacity and gives no scattered wave. Equation (1) now contradicts boundedness.

Normalize a diverging real phase to unit shell norm as in experiment 4 and pass to the limit. The exterior beyond \(E\) is zero by normalization, and unique continuation makes the limit zero on the entire unbounded complementary component of \(K\). The surviving unit mass is a Dirichlet mode of the bounded complementary chambers. In particular any closed class of connected smaller rivals whose reachable limiting enclosed chambers are all nonresonant at the prescribed \(k\) is excluded in a sufficiently small filled Hausdorff neighborhood of the ellipse. This allows limiting chambers of unrestricted topology and size subject to that spectral condition.

**What worked.** A bounded physical field permits the exterior limit across a pinched geometry to be identified even if uniqueness fails inside an enclosed chamber. The forced hull then invokes the quantitative screen obstruction.

**Where it stops.** Without the hull identification, the boundedness of just *one* real phase would identify only a real standing-wave boundary value. Two-mode divergence was proved above under the full-hull hypothesis.

## 6. In the single boundary-screen case, intrusions of the outer wall have finitely many possible attachment points

Suppose \(K=\partial E\). Pass to a subsequence for which the two normalized phase limits of experiment 4 are fixed independent real Dirichlet eigenfunctions \(v,w\) on \(E^\circ\). On every compact subset of \(E^\circ\) the actual normalized fields of \(K_j\) converge to \(v,w\) smoothly: the sources lie in neighborhoods of \(\partial E\), the fields solve Helmholtz on free compact subsets, and the strong \(L^2\) convergence upgrades there by interior estimates. If \(\partial D_j\) converges in the Hausdorff metric to \(\Gamma\), then
\[
           \Gamma\cap E^\circ\subset\{v=w=0\}.
\]
Both physical phases vanish exactly on \(\partial D_j\). The compact continuum \(\Gamma\) contains \(\partial E\): for each boundary point the filled Hausdorff convergence puts solid points nearby and exterior points arbitrarily close on its exterior side, and the intermediate crossing yields boundary points converging to it. At a boundary point where either of \(\partial_\nu v,\partial_\nu w\) is nonzero, neither the interior common zero set nor \(\Gamma\cap E^\circ\) can approach, because the corresponding Dirichlet eigenfunction factors there as a smooth signed boundary distance times a nonzero factor. The possible attachment set
\[
       \{p\in\partial E:\partial_\nu v(p)=\partial_\nu w(p)=0\}
\]
is finite by analytic boundary regularity and Cauchy uniqueness. Thus deep intrusions of the *outer* wall have to attach through common boundary normal zeros of the trapped modes. This statement concerns the outer wall, rather than assigning zeros of the measured \(q_E\) to the mouths of \(K_j\).

If the selected two modes have no common boundary normal zero, compactness gives a whole inner collar in which \(\Gamma\) is empty. Connectivity of \(\Gamma\) then forces \(\Gamma=\partial E\). In particular the original outer walls converge to the true ellipse boundary whenever this nonvanishing property holds for every pair of surviving modes. For a disk every nonradial eigenspace is the sine/cosine pair of its unique angular order, and the radial derivative at the boundary is nonzero. Bourget's theorem excludes equal positive Bessel zeros of different integral orders. The angular pair has no common normal zero. A radial eigenspace is already excluded by experiment 4. [NIST DLMF on Bessel zeros](https://dlmf.nist.gov/10.21.i)

A further exact exclusion holds if \(D_j\subset E\) and \(\partial D_j\to\partial E\). Together with \(\overline K_j\to\partial E\) and filled convergence of \(D_j\), these imply \(E_{-\delta_j}\subset S_j\subset E^\circ\) for some \(\delta_j\to0\), where \(E_{-\delta}\) is the inner parallel open set. Indeed the connected eroded ellipse is disjoint from both walls and contains a point of \(D_j\) by filled convergence; it is disjoint from \(K_j\) by its boundary-screen limit. Strict Dirichlet domain monotonicity and exhaustion now give for every fixed index \(n\)
\[
     \lambda_n(E)<\lambda_n(S_j)
                \le\lambda_n(E_{-\delta_j})\longrightarrow\lambda_n(E).
\]
The lower inequality is strict since \(K_j\) removes a nonempty open subset from the connected \(E^\circ\). For fixed \(k^2\), only finitely many indices can fall below it. Indices whose ellipse values equal \(k^2\) approach strictly from above, and all others stay separated. Thus \(S_j\) eventually has no eigenvalue at \(k^2\). For a disk approached from inside this rules out a pure boundary screen at **every frequency**, even allowing the outer boundaries to develop arbitrary slits before taking the limit. For an ellipse it holds also assuming just boundary Hausdorff convergence or the no-common-normal-zero property just derived.

**What worked.** A screen leaves every fixed interior compact genuinely source-free. The normalized trapped modes can therefore see the moving outer wall there, and rule out a slit crossing a common-zero-free collar.

**Where it stops.** An outer wall approaching an ellipse from both sides need not satisfy the monotone spectral bound. The finite attachment set controls outer-wall incursions when \(K=\partial E\), not all openings of an arbitrary smaller solid.

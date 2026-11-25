# A shrinking forward aperture detects missing projected area

Let \(O\subset\mathbb R^n\), \(n\ge2\), be a fixed smooth convex solid with positive principal curvatures. Fix a unit incident direction \(d\) and a compact enclosure \(H\). Write \(m=n-1\), \(E=d^\perp\), \(P=\pi_E O\), \(K=\pi_E H\), and use Lebesgue measure on \(E\). The rivals are all smooth compact sound-soft solids \(D\subset H\) star-shaped about some point. Both the rival and its star center may vary with the wavenumber. Use the incident wave \(e^{ikd\cdot x}\), the far-field convention \(u^s(r\omega)=r^{-m/2}e^{ikr}(F(\omega,d)+o(1))\), and ordinary surface measure on \(S^m\).

Suppose \(|P\setminus K|>0\). For **every** bounded nonempty open \(V\subset E\), define
\[
 \omega_k(v)=\frac{d+v/k}{(1+|v|^2/k^2)^{1/2}},\qquad A_k(V)=\omega_k(V).
\]
There is a uniform gap in the unnormalized physical measurement,
\[
 \liminf_{k\to\infty}\ \inf_{D\subset H}
 \|F_O(\cdot,d)-F_D(\cdot,d)\|_{L^2(A_k(V))}>0.                 \tag{1}
\]
Here and below the infimum runs over the stated star-shaped class. \(V\) may omit the forward point \(v=0\). Its fixed size and position affect the constant. The proof also works for any bounded measurable \(V\) of positive measure.

There is an explicit bound when the window includes arbitrarily large fixed balls in the scaled coordinates. For any \(L(k)\to\infty\),
\[
 \liminf_{k\to\infty}\ \inf_{D\subset H}
 \int_{A_k(B_{L(k)}(0))}|F_O-F_D|^2\,d\omega
 \ \ge\ |P\setminus K|.                                         \tag{2}
\]
This includes shrinking apertures with \(L(k)=o(k)\). On the full sphere the optical theorem improves the squared lower bound to
\[
 |P\setminus K|+\big(\sqrt{|P\cup K|}-\sqrt{|K|}\big)^2 .                \tag{2a}
\]
The geometric condition permits holes in \(\pi_E H\), even when its convex hull contains \(P\).

## The forward profile of the reference

Use the unitary Fourier transform \(\widehat g(v)=(2\pi)^{-m/2}\int_E e^{-iv\cdot z}g(z)\,dz\), and put \(\zeta_m=-e^{-i\pi m/4}\). For each obstacle \(X\) write
\[
 G_{X,k}(v)=\overline{\zeta_m}\,k^{-m/2}F_X(\omega_k(v),d).
\]
Then \(G_{O,k}\to\widehat{1_P}\) locally uniformly on \(E\).

To check the constant, the outgoing kernel for \(-\Delta-k^2\) is \((i/4)(k/(2\pi r))^{(n-2)/2}H^{(1)}_{(n-2)/2}(kr)\). Its far coefficient at the origin is \(c_m k^{m/2-1}\), where \(c_m=i e^{-i\pi m/4}/[2(2\pi)^{m/2}]\). The single-layer density of the scattered wave is \(-q_k\), where \(q_k=\partial_\nu U_O\) is the total-field derivative in the outward obstacle normal. [Hankel expansion, (10.17.5)](https://dlmf.nist.gov/10.17.E5)

On compact strictly illuminated boundary patches, geometric optics gives \(k^{-1}e^{-ikd\cdot y}q_k\to 2i\,d\cdot\nu\) uniformly. The same normalized total conormal tends to zero on compact deep-shadow patches. A global \(L^2(\partial O)\) bound on \(q_k/k\) suffices at grazing. Indeed choose an interior-ball center \(a\), so \((y-a)\cdot\nu\ge b>0\) on \(\partial O\). Subtract from the total a cut-off incident wave vanishing in a neighborhood of \(O\) and equal to the incident wave at infinity. The resulting homogeneous-Dirichlet outgoing field has compact forcing \(O(k)\) in \(L^2\). The radial multiplier estimate, retaining the nonnegative wall term, bounds \(\int_{\partial O}((y-a)\cdot\nu)|q_k|^2\) by \(Ck^2\). The grazing set \(\{d\cdot\nu=0\}\) has surface measure zero by the regular Gauss map. Cauchy–Schwarz on its shrinking neighborhoods now gives \(L^1(\partial O)\) convergence of the demodulated conormal to \(2i(d\cdot\nu)1_{\{d\cdot\nu<0\}}\). [All-dimensional exterior construction on illuminated and shadow patches](simplex-illuminations-for-a-positively-curved-wall.md) · [Galkowski, Appendix C, exterior Dirichlet parametrix](https://www.homepages.ucl.ac.uk/~ucahalk/ScatteringByThinBarriers.pdf#page=167) · [Radial multiplier with boundary flux](convex-silhouettes-without-curvature-bounds.md)

For bounded \(v\), \(k(\omega_k(v)-d)=v+O_V(k^{-1})\). Projection along \(d\) maps the strictly illuminated face bijectively onto \(P^\circ\) with Jacobian \(-d\cdot\nu\). The phase-corrected layer formula therefore yields
\[
 k^{-m/2}F_O(\omega_k(v),d)
   \longrightarrow 2i c_m\int_P e^{-iv\cdot z}\,dz
   =\zeta_m\widehat{1_P}(v).
\]
This diffraction profile is classical. Majda and Taylor analyzed the forward diffraction peak and Melrose and Taylor derived uniform asymptotics near it. The argument above uses only the leading conormal away from tangency. In three dimensions it gives \(k^{-1}F_O(d,d)\to i|P|/(2\pi)\) in the stated convention. [Majda and Taylor, 1977](https://doi.org/10.1002/cpa.3160300507) · [Melrose and Taylor, 1985](https://doi.org/10.1016/0001-8708(85)90093-3)

## Every limiting rival profile comes from its projected enclosure

Fix \(\epsilon>0\) and a smooth cutoff \(\chi\) vanishing near \(H\) and equal to one outside \(H_\epsilon=\{x:\operatorname{dist}(x,H)<\epsilon\}\). The zero extension of \(\chi u_D^s\) is the free outgoing solution with compact source
\[
 f_{D,k}=-(\Delta+k^2)(\chi u_D^s)=-[\Delta,\chi]u_D^s,\qquad
 \operatorname{supp} f_{D,k}\subset\overline{H_\epsilon}.
\]
Uniformly in \(D\) and \(k\ge1\), \(\|f_{D,k}\|_2\le C_\epsilon k\). To see this, subtract the same type of cut-off incident wave as above from \(U_D\), using a fixed large ball containing \(H\). In any fixed containing ball the outgoing Dirichlet estimate bounds \(\|\nabla u_D^s\|_2+k\|u_D^s\|_2\) in the fluid by \(Ck\), after adding the incident cutoff correction. The multiplier uses the chosen star center and discards the wall term with \((y-a)\cdot\nu_D\ge0\). The containing radius about \(a\in H\) is uniformly bounded, so the estimate needs no common inradius or bound on wall slopes. [Graham, Pembery and Spence, Theorem 2.5, dimensions two and three](https://arxiv.org/abs/1801.08095) · [Multiplier calculation in all dimensions](convex-silhouettes-without-curvature-bounds.md)

Introduce the projected source density on \(E\),
\[
 g^\epsilon_{D,k}(z)=\frac{-i}{2k}\int_{\mathbb R}e^{-ikt}
                   f_{D,k}(z+td)\,dt .
\]
It has support in \(K+\overline B_\epsilon^E\) and \(\|g^\epsilon_{D,k}\|_2\le M_\epsilon\), by Cauchy–Schwarz on lines of bounded intersection length with a ball containing \(H_\epsilon\). The free far-field formula and the phase expansion above give on each compact \(B\subset E\)
\[
 \sup_B|G_{D,k}-\widehat{g^\epsilon_{D,k}}|\le C_{\epsilon,B}/k.          \tag{3}
\]
The remainder uses \(k^{-1}\|f_{D,k}\|_1=O_\epsilon(1)\). This step puts no bound on the surface area of the rival.

Take any \(k_j\to\infty\) and allowed \(D_j\). Use a coarse cutoff with \(\epsilon=1\) and pass to a weak \(L^2\) limit \(g\) of \(g^1_{D_j,k_j}\). Fourier transforms converge locally uniformly since the densities have common compact support and bounded \(L^2\) norm. Thus \(G_{D_j,k_j}\to\widehat g\) locally uniformly, with \(\|g\|_2\le M_1\). For each smaller fixed \(\epsilon>0\), take a further weakly convergent subsequence for that cutoff. By (3) its Fourier transform must equal \(\widehat g\) on \(E\), hence its density is \(g\). Thus \(\operatorname{supp}g\subset K+\overline B_\epsilon^E\) for every \(\epsilon>0\), giving
\[
        \operatorname{supp}g\subset K,\qquad \|g\|_2\le M_1 .              \tag{4}
\]
The uniform bound in (4) comes from the coarse cutoff, so the behavior of \(C_\epsilon\) as \(\epsilon\downarrow0\) is immaterial.

## The aperture gap and the area bound

The change of variables on the forward hemisphere gives
\[
 d\omega=k^{-m}(1+|v|^2/k^2)^{-(m+1)/2}\,dv .
\]
Consequently the physical squared error on \(A_k(V)\) converges along the extracted subsequence to \(\|\widehat{1_P}-\widehat g\|_{L^2(V)}^2\). The optical theorem in this normalization reads
\[
 \|F_X(\cdot,d)\|_2^2=2(2\pi)^{m/2}\operatorname{Re}G_{X,k}(0).
\]
Indeed the total flux of \(k^{-1}\operatorname{Im}(\overline U\nabla U)\) through a large sphere vanishes by the Dirichlet condition. The pure incident flux integrates to zero, and the scattered flux tends to \(\|F_X\|_2^2\). In the mixed flux, stationary phase for \(e^{ikr(1-\omega\cdot d)}\) at \(\omega=d\) contributes \(2(2\pi/k)^{m/2}\operatorname{Re}(e^{i\pi m/4}F_X(d,d))\). The factor \(1+\omega\cdot d\) kills the leading antipodal term. [Boya and Murray, all-dimensional flux calculation, (5)–(9)](https://lss.fnal.gov/archive/other/doe-er-40757-027.pdf)

Along the extracted sequence the total rival power thus converges to \(2\operatorname{Re}\int_K g\). The power in every fixed scaled ball tends to \(\int_{B_L}|\widehat g|^2\). Let \(L\to\infty\) and apply Plancherel to obtain
\[
 \|g\|_2^2\le 2\operatorname{Re}\int_K g,\qquad
                    \|g-1_K\|_2^2\le |K|.                               \tag{5}
\]
In particular the aperture constant can be specified using only \(P,K,V\). Consider the compact convex set
\[
 \mathcal C_V=
 \{\,\widehat g|_V:\operatorname{supp}g\subset K,\ \|g-1_K\|_2\le\sqrt{|K|}\,\}
       \subset L^2(V).
\]
Its compactness follows from weak compactness of the ball and compactness of the integral operator with bounded kernel on \(V\times K\). The Fourier transforms of these compactly supported densities are real analytic on \(E\). Agreement with \(\widehat{1_P}\) on a positive-measure set would give equality everywhere by real analyticity, then \(g=1_P\) by Fourier injectivity. This contradicts \(|P\setminus K|>0\). In particular
\[
 \delta_V=\operatorname{dist}_{L^2(V)}(\widehat{1_P}|_V,\mathcal C_V)>0,
\]
and every sequence as above has limiting error at least \(\delta_V\) after extraction. This proves (1).

For (2), take a sequence approaching the limit inferior, extract one \(g\) as in (4), and first integrate over a fixed \(v\)-ball. Let its radius increase to infinity after the subsequential limit. Plancherel gives
\[
 \liminf\int_{A_{k_j}(B_{L(k_j)})}|F_O-F_{D_j}|^2\,d\omega
 \ \ge\ \|\widehat{1_P}-\widehat g\|_2^2
 =\|1_P-g\|_2^2\ \ge\ |P\setminus K|.
\]
Equivalently, any test \(\varphi\in C_c^\infty(E\setminus K)\) has \(\langle\widehat{1_P}-\widehat g,\widehat\varphi\rangle=\int_P\overline\varphi\). Truncate \(\widehat\varphi\) to fixed \(v\)-balls, take the subsequential limit there, and then remove the truncation. Taking the supremum over unit \(L^2\) tests gives \(|P\setminus K|^{1/2}\) by density on the open complement of \(K\).

For (2a), split the full-sphere squared error into the part on \(A_k(B_L)\) and the part on its complement. Bound the second part below by the square of the difference of the two individual norms on the complement. First take \(k_j\to\infty\), then \(L\to\infty\). The reference total power tends to \(2|P|\) by the optical theorem, and its forward profile contributes \(|P|\). The rival total power tends to \(2\operatorname{Re}\int_K g\), and its forward profile contributes \(\|g\|_2^2\). The resulting full-sphere lower bound is
\[
 \|1_P-g\|_2^2+
 \big(\sqrt{|P|}-\sqrt{|K|-\|g-1_K\|_2^2}\big)^2 .
\]
Split off \(|P\setminus K|\) in the first term. What remains is the squared distance in \(L^2(K)\oplus\mathbb R\) between
\[
  (1_{P\cap K}-1_K,\sqrt{|P|})
  \quad\text{and}\quad
  (g-1_K,\sqrt{|K|-\|g-1_K\|_2^2}).
\]
Their norms are \(\sqrt{|P\cup K|}\) and \(\sqrt{|K|}\), respectively. The reverse triangle inequality proves (2a).

Equation (5) also gives \(|\int_K g|\le 2|K|\). Consequently, when \(|P|>2|K|\), even one exactly forward **magnitude** measurement separates the whole class,
\[
 \liminf_{k\to\infty}\inf_D k^{-m/2}
 \big( |F_O(d,d)|-|F_D(d,d)|\big)
 \ \ge\ (2\pi)^{-m/2}(|P|-2|K|)>0 .
\]
The same bound on the integral recovers the four-geometrical-cross-sections upper bound \(4|K|\) for the limsup of the total rival power, uniformly over this class. Lakshtanov and Vainberg proved the factor four in three dimensions for each fixed smooth nontrapping obstacle and a frequency-averaged version for fixed Lipschitz obstacles. [Lakshtanov and Vainberg, Theorem 4](https://arxiv.org/pdf/1011.5261#page=5)

One coherent receiver suffices for (1). Let \(p\) be the nearest point of \(\mathcal C_V\) to \(t=\widehat{1_P}|_V\). Then \(h=(t-p)/\delta_V\) has unit norm and \(\operatorname{Re}\langle t-g',h\rangle\ge\delta_V\) for every \(g'\in\mathcal C_V\), by the Hilbert-space projection inequality. Equations (3)–(4) imply
\[
 \liminf_{k\to\infty}\inf_D
   \operatorname{Re}\int_V (G_{O,k}-G_{D,k})\,\overline h\,dv\ge\delta_V .
\]
The receiver weight depends only on \(P,K,V\) and is fixed in the scaled coordinates. For open \(V\), finitely many complex point measurements also suffice. Approximate \(h\) in \(L^2(V)\) by a smooth compactly supported weight, losing less than \(\delta_V/4\) in the pairing by the common local bounds. Approximate that integral by a fixed Riemann sum, losing another \(\delta_V/4\). The profiles have a common Lipschitz bound on bounded \(v\)-sets since differentiation of the exact volume-source phase \(k\omega_k(v)\cdot y\) costs \(O(|y|)\) there, while \(k^{-1}\|f_{D,k}\|_1\) is bounded using the coarse cutoff. The same holds for \(O\). The corresponding finitely many offsets and weights are independent of \(D,k\).

The [reflected-ray gap](reflected-rays-and-buried-rival-far-field-gaps.md) uses an escaping specular line and allows general trapping rivals under a near-field growth alternative. The [concentric-ball partial-wave bound](buried-rivals-ball-partial-wave-gap.md) captures twice the missing projected area on the full sphere for that geometry. Formula (2) counts the energy visible in the forward diffraction profile alone. Equation (1) gives positive separation inside any prescribed \(1/k\)-scale forward window, uniformly in the star-shaped rivals.

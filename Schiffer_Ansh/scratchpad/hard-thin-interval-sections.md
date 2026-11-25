# One-plane-wave identification of thin hard planar obstacles with interval sections

Let \(S\) be a fixed finite line segment parallel to \(d\), let \(0<k_-\le k_+<\infty\), and let \(D\) be a filled \(C^2\) Jordan obstacle with the sound-hard boundary condition. Assume every line perpendicular to \(d\) meets \(\bar D\) in an interval, a point, or the empty set. There is a tube width \(\epsilon>0\), depending only on \(S,[k_-,k_+]\), for which the following hold whenever \(\bar D\) lies in the \(\epsilon\)-neighborhood of \(S\).

1. At every \(k\in[k_-,k_+]\), every equal-data smooth rival lies inside \(\bar D\). The rival may have several components with different Dirichlet and Neumann conditions.
2. The single datum at any such \(k\) determines \(D\) among all hard Jordan obstacles with the interval-section property in the same direction. The rival has no a priori diameter, width, curvature or slope bound.
3. If the true wall has one nonanalytic germ, the same single datum determines it against unrestricted admissible smooth rivals.

The result remains meaningful when the segment contains arbitrarily many wavelengths. Its width threshold depends on the prescribed segment and band. No curvature estimate, exterior reach or uniform boundary-chart regularity enters this proof. Write \(d=(1,0)\) and \(I_j(x,y)=e^{ik_jx}\).

## Experiment 1. A uniform finite-energy estimate in the shrinking tube

Take any sequence \(D_j\) in widths \(\epsilon_j\to0\) and extract a subsequence with \(k_j\to k\) and \(\bar D_j\to K\) in Hausdorff distance. Connectedness makes \(K\) a subsegment of \(S\), possibly a singleton. Translate the segment to \(y=0\). Fix a large outer circle \(\partial B_R\) so a closed rectangular neighborhood of \(S\) is in \(B_R\), with room above and below it. Write \(\Omega_j=B_R\setminus\bar D_j\). Suppose \(A_j=\|U_j\|_{H^1(\Omega_j)}\to\infty\), and set \(V_j=U_j/A_j\). A subsequence converges weakly in \(H^1\) and strongly in \(L^2\) on each fixed compact subdomain away from \(K\), including a fixed collar up to \(\partial B_R\). Its limit \(V\) has finite energy in \(B_R\setminus K\).

There is no concentration of \(L^2\) mass near \(K\). Take a fixed horizontal interval \(L\) covering the projection of \(S\) in its interior, and fix \(h_0>0\) with \(L\times[-2h_0,2h_0]\Subset B_R\). If \(0<h<h_0\) and \(j\) is large enough, every point of an exterior vertical slice with \(|y|<h\) can travel on that slice to every height \(s\in[h_0,2h_0]\) or to every height \(s\in[-2h_0,-h_0]\). This uses the interval-section hypothesis and \(\epsilon_j<h_0\). Apply
\[
 |V_j(x,y)|^2\le 2|V_j(x,s)|^2+
                   6h_0\int_{\text{path}}|\partial_yV_j(x,t)|^2\,dt .
\]
Averaging \(s\) in the appropriate fixed interval and integrating over the slice of total length at most \(2h\), then over \(x\in L\), gives
\[
 \int_{\Omega_j\cap (L\times[-h,h])}|V_j|^2\le C(h_0)h\|V_j\|_{H^1(\Omega_j)}^2 .
\]
All other parts are fixed away from \(K\) once \(h\) is fixed. The global \(L^2\) norms therefore converge to the norm of \(V\) on the slit domain.

The limiting weak boundary condition is Neumann separately on the two lips. On a compact \(x\)-interval strictly inside the projection of positive-length \(K\), all the vertical solid sections are present for sufficiently large \(j\), since \(\operatorname{proj}_x\bar D_j\) is an interval and converges to \(\operatorname{proj}_xK\). The exterior there splits into two disjoint relatively open sets above and below those sections. For a smooth half-strip test supported away from the interval endpoints, extend it smoothly across \(y=0\), use it on the upper component, and put zero on the lower. This is an admissible \(H^1(\Omega_j)\) test, even when the upper endpoint graph has jumps. The gradient contribution from the strip \(|y|<h\) is bounded by \(C\sqrt h\) by Cauchy–Schwarz and the uniform energy. The potential contribution satisfies the same bound. Passing first \(j\to\infty\) and then \(h\to0\) gives the desired weak formula on the upper lip. The lower lip follows by the same construction.

At either tip, or at a singleton \(K\), a logarithmic radial cutoff vanishing in a neighborhood of the point and tending to one has gradient energy tending to zero. Multiplication by these cutoffs converges in \(H^1\) for bounded finite-energy tests, and bounded truncations are dense among finite-energy tests. Local smooth tests on each open lip are dense by reflection in its straight line. Together with tests away from \(K\) this proves the full weak formula with no additional source at the tips. On the fixed outer circle the normalized incident forcing tends to zero. The circular outgoing Dirichlet-to-Neumann maps \(T_{k_j}:H^{1/2}\to H^{-1/2}\) converge in operator norm to \(T_k\), from the Fourier multipliers \(k(H_n^{(1)})'(kR)/H_n^{(1)}(kR)\) and their uniform large-order expansion on compact positive \(k\)-intervals. The limit thus radiates with no incidence. Taking its own conjugate as weak test and using imaginary outgoing flux gives zero far field; Rellich's theorem and unique continuation give \(V=0\) on the connected exterior of \(K\).

It follows that \(\|V_j\|_{L^2(\Omega_j)}\to0\). In the real part of the weak energy identity the circle DtN term has nonpositive real part. Indeed \(|H_n^{(1)}(t)|^2=J_n(t)^2+Y_n(t)^2\) decreases for \(t>0\) by Nicholson's integral for \(K_0\), so \(\Re((H_n^{(1)})'/H_n^{(1)})\le0\). The normalized forcing paired against the uniformly bounded outer trace is \(O(A_j^{-1})\). Consequently
\[
 \|\nabla V_j\|_{L^2(\Omega_j)}^2\le k_j^2\|V_j\|_{L^2(\Omega_j)}^2+O(A_j^{-1})\to0,
\]
contradicting normalization. [Nicholson's integral, DLMF 10.9.30](https://dlmf.nist.gov/10.9.E30)

We have obtained a uniform \(H^1\) bound. Repeat the compactness proof with the actual, unscaled incident forcing. The limit is \(I=e^{ikx}\), since this plane wave satisfies Neumann on both lips and uniqueness follows by the same outgoing energy proof. Interior elliptic estimates then give \(U_j-I_j\to0\) smoothly on compact sets away from \(K\). Convergence is uniform also outside a fixed large circle: apply the outgoing Green formula on a smaller fixed circle to \(U_j-I_j\), whose Cauchy data there tend uniformly to zero. The kernels are uniformly bounded at a fixed positive separation for \(k_j\in[k_-,k_+]\).

**What worked.** The two lips can carry independent limiting tests. Vertical access bounds the mass in a narrow layer without controlling arc length or an extension operator. A point limit follows in the same proof.

**What failed.** Compactness away from the slit alone gives no estimate on the phase at the actual wall. Global \(H^1\) control alone cannot give a uniform pointwise estimate in two dimensions.

## Experiment 2. Recovering the phase up to an irregular wall

For any fixed \(0<\theta<\pi/4\) choose a mesh length \(\ell>0\) so small that \(2k_+\ell<\theta/8\). Place finitely many disjoint divider windows of width \(\ell/4\) on the \(x\)-axis with centers \(\ell\) apart; the two outermost windows lie strictly beyond the projection of \(S\), and all the windows lie inside the interval \(L\) used above. Take a small fixed \(h>0\). Uniform convergence on the two horizontal lines \(y=\pm h\), over this finite interval, follows from Experiment 1. The strip estimates below concern large \(j\) so that \(\epsilon_j<h\).

In each window choose a divider \(x_q\) where
\[
 \int_{\{(x_q,y)\in\Omega_j:\,|y|<h\}}|\partial_yU_j|^2\,dy\le C/\ell
\]
by Fubini and the uniform energy estimate. Every exterior point of this line within the strip has a clear vertical path of length at most \(2h\) to one of the two horizontal lines. Thus along all the dividers
\[
              |U_j(x_q,y)-I_j(x_q,y)|\le o_j(1)+\sqrt{2hC/\ell}.
\]
The \(o_j(1)\) is for fixed \(h,\ell\). Fix \(h\ll\ell\) so this square root is substantially smaller than \(\sin(\theta/8)\) and \(2hk_+<1\). Choose \(j\) sufficiently large after the choice of \(h\). Since each field is continuous up to its own smooth wall, the same estimates hold at endpoints accessible along the divider. If a divider contains a vertical wall segment with the solid on one side, avoid that divider: vertical wall segments occur at only countably many \(x\), and regular values of the wall projection have full measure by Sard's theorem. Choose the Fubini dividers among these regular values (enlarging \(C\) if necessary).

Work in the rectangle between two dividers and between \(y=-h,h\), with center abscissa \(x_c\). On every exterior artificial side of this cell the phase of \(e^{-ik_j x_c}U_j\) is within \(\theta/4\) of zero by the divider and horizontal-side estimates. In particular, both
\[
             w_\pm=\Re\!\left[e^{\pm i(\pi/2-\theta/2)}e^{-ik_jx_c}U_j\right]
\]
are strictly positive there, with a positive margin. For either choice, let \(g=(-w_\pm)_+\) on the exterior cell and extend it by zero across its artificial sides. Positivity in a neighborhood of the artificial boundary inside the closed exterior makes this an admissible compactly supported \(H^1\) test of the total real Helmholtz equation. The obstacle carries homogeneous Neumann data. Testing gives
\[
              \int|\nabla g|^2=k_j^2\int g^2 .
\]
On almost every vertical line in this cell every component of the exterior slice reaches either \(-h\) or \(h\), with \(g=0\) there. One-dimensional Cauchy–Schwarz and integration give
\[
             \int g^2\le 4h^2\int|\partial_y g|^2 .
\]
Therefore \(g=0\). Both real fields are nonnegative, superharmonic, and strictly positive on the artificial sides. Each exterior-cell component reaches one of the horizontal sides by a vertical segment. The strong minimum principle and Hopf's boundary lemma at an interior portion of the \(C^2\) Neumann wall give strict positivity there and inside. At the artificial sides we already have strict positivity. Hence throughout the closed exterior portion of the cell
\[
          |\arg(e^{-ik_jx_c}U_j)|<\theta/2 .
\]
Replacing \(x_c\) by \(x\) adds at most \(2k_+\ell<\theta/8\). Outside these cells the field ratio tends uniformly to one, since the remainder is uniformly away from \(K\), including at infinity. The compactness/subsequence argument establishes the following uniform conclusion as the tube width tends to zero:
\[
 U\ne0,\qquad
       \sup_{\overline E_D}\big|\operatorname{Arg}(e^{-ikx}U)\big|\longrightarrow0 .
\]
Here \(\operatorname{Arg}\) is the single-valued principal argument on the open right half-plane once the width is small.

**What worked.** Sampling the vertical derivative on a finite family of dividers bounds its whole line integral. In each short cell the two rotated real fields satisfy a weak maximum principle with the actual, possibly quite corrugated, hard wall.

**Where it stops.** This argument controls the phase. It does not yield a uniform upper bound tending to one for the modulus inside the shrinking layer. A vertical slice with a trapped exterior interval breaks both the strip-mass estimate and the cell Poincaré argument.

## Experiment 3. Inclusion and uniqueness for one datum

The single-valued exterior phase is \(\varphi=kx+\operatorname{Arg}(e^{-ikx}U)\). The Helmholtz current \(J=\Im(\bar U\nabla U)=|U|^2\nabla\varphi\) is divergence-free. If \(G\) is the unbounded exterior common to the true and rival configurations, equality of their one-wave data identifies their fields on \(G\). Comparing the identity \(\operatorname{div}(\varphi J)=|U|^2|\nabla\varphi|^2\) on \(E_D\) and \(G\) gives vanishing of \(\int_{E_D\setminus G}|U|^2|\nabla\varphi|^2\). On either type of physical wall the normal current is zero. The distance-cutoff justification for touching and intersecting walls is in [the exterior phase-flux proof](hard-low-frequency-ovals.md). Any protrusion would contain an open set where \(U\) has constant phase, contradicting unique continuation and the incident plane wave at infinity. Thus every rival lies in \(\bar D\).

If a hard Jordan rival has interval sections as above, inclusion puts it in the original tube; the same theorem applies in reverse. If the true wall has one nonanalytic germ, any rival strictly inside that is disjoint from the true wall would continue the field across the full wall, contradicting [continued planar boundary-germ analyticity](planar-wall-germs.md). A tangent hard component coincides with the true Jordan wall by the planar same-type contact theorem. A tangent soft component is impossible: the shared exterior cone gives the same leading harmonic polynomial for both fields, whereas an even Neumann and an odd Dirichlet homogeneous harmonic polynomial about the same tangent line cannot agree unless zero. This last boundary expansion at a smooth wall is detailed in [the nested-wall note](hard-nested-vortex-pairs.md). Once a rival component coincides with the true solid, disjointness precludes another component inside it.

**What worked.** The uniform width threshold applies to a competitor only after the first inclusion, which removes any a priori size bound on the competitor. A nonanalytic true-wall germ removes the rival's interval-section assumption.

**Where it stops.** For a wholly analytic true wall, inclusion leaves possible interior rivals with multiply intersecting vertical lines. For arbitrarily shaped, thick obstacles the transparent-segment limit is unavailable.

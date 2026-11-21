# Weak one-wave scattering by a convex hard solid excludes every purely soft rival

Fix a dimension \(n\ge2\), an enclosure \(B_R\) and a compact positive wave-number band \(I\). There exists \(\eta(n,R,I)>0\) such that the complex far field of any convex \(C^2\) sound-hard solid \(D\subset B_R\) with \(\|F\|_2<\eta\), at any one incident direction, cannot be produced by any purely sound-soft admissible competitor, regardless of its geometry, size and number of components. Combined with [hard projected-area confinement](hard-projected-area.md), this identifies \(D\) in the class consisting of all purely soft obstacles and all convex hard obstacles. The true wall can be analytic, and the dimensionless diameter has no a priori smallness requirement.

## Experiment 1. A thin convex body converts outer trace control into volume control

Suppose the assertion fails along a sequence with \(\|F\|_2\to0\). Write \(k\in I\), \(e(x)=e^{ikd\cdot x}\), suppress sequence indices, and let \(K\) be a same-data soft rival. The compactness and phase-current results in the cited note give \(K\subset D\) up to closure, \(\delta=\sup_{E_D}|U_D-e|\to0\), and \(P_d(D)\to0\). Here \(P_a\) is the \((n-1)\)-volume of orthogonal projection perpendicular to a unit vector \(a\). For small enough \(\delta\), the true trace stays nonzero everywhere. A soft competitor cannot touch \(\partial D\): both fields agree in the exterior of \(D\) and are continuous up to the point, where the traces would be nonzero and zero respectively. Thus \(\bar K\subset D\).

Extend the rival's total field by zero in its soft interior and call its restriction to \(D\) after extension \(v\). Its zero trace makes \(v\in H^1(D)\). On the shell the original field has homogeneous Dirichlet condition on \(\partial K\) and Neumann on \(\partial D\). For every constant unit vector \(a\) Green's formula and the imaginary part of the weak equation tested with \((a\cdot x)v\) give
\[
  \int_D |\nabla v|^2=k^2\int_D |v|^2,\qquad
  \int_D\operatorname{Im}(\bar v\,\partial_a v)=0.
\tag{1}
\]
Each line parallel to a direction \(b\) of minimum width \(w\) cuts the convex \(D\) in an interval of length at most \(w\). Integrating the fundamental theorem on a slice from its upper endpoint, with outer trace error at most \(\delta\), gives by Minkowski and Cauchy–Schwarz
\[
 \|v-e\|_{L^2(D)}\le\delta |D|^{1/2}+w\|\nabla(v-e)\|_{L^2(D)}.
\tag{2}
\]
The endpoint trace holds on almost all slices by charts on the two graphs of the convex body; tangent lines are negligible. Since \(|D|\le2R P_d(D)\to0\), the minimum width tends to zero: a John ellipsoid \(E\subset D\subset c+n(E-c)\) centered at \(c\) has shortest semiaxis tending to zero and the width of \(D\) along that axis is at most \(2n\) times the semiaxis. Using (1) in (2) and absorbing \(k w\) on the left proves
\[
  \|v-e\|_2=o(|D|^{1/2}),\quad
  \|v\|_2=(1+o(1))|D|^{1/2},\quad
  \|\nabla v\|_2=O(|D|^{1/2}).
\tag{3}
\]

**What worked.** Soft zero extension permits an ordinary convex one-dimensional slice estimate even with deep fjords or many components in the inner obstacle. The wave number can be large within the chosen compact band because the absorbed term uses only the minimum width.

## Experiment 2. Two ways to detect the incident phase on the shell

Take a John principal direction \(a\) with semiaxis \(\ell\). The inclusions of ellipsoids give \(P_a(D)/|D|\le C_n/\ell\) by their explicit projection and volume formulas. If the true incident phase span \(k\operatorname{width}_{d}D\) is bounded below along a subsequence, the upper John inclusion yields
\[
 \operatorname{width}_{d}D\le 2n\left(\sum_j \ell_j^2|a_j\cdot d|^2\right)^{1/2}.
\]
Consequently some principal direction \(a\) along this subsequence has both \(\ell\ge c>0\) and \(|a\cdot d|\ge c>0\), since all semiaxes are at most \(R\). By (3), replacing \(\bar v\) by \(\bar e\) in the current of (1) costs \(o(|D|)\). Integration by parts gives
\[
 \int_D \bar e\,\partial_a v=ik(a\cdot d)\int_D\bar e v
       +\int_{\partial D}\bar e v\,(a\cdot\nu).
\]
Since \(|v-e|\le\delta\) on the outer wall and \(\int_{\partial D}a\cdot\nu=0\), the last term is bounded by \(2\delta P_a(D)=o(|D|)\). Thus the normalized current equals \(k(a\cdot d)+o(1)\), contradicting (1).

In the remaining possible subsequence the incident phase span tends to zero. Rotate the field by a constant unit phase so \(\operatorname{Re}v>1/2\) on \(\partial D\). The negative part of \(\operatorname{Re}v\) is zero on \(\partial D\cup\partial K\); zero extension gives a Dirichlet test on \(D\) whose Rayleigh quotient would equal \(k^2\) if nonzero. The thin slice estimate with zero endpoint trace bounds this quotient below by \(1/w^2>k^2\). Thus \(\operatorname{Re}v\ge0\) throughout the shell and is positive there by the strong minimum principle. The shell is connected: its outer collar is connected for a convex true solid and every shell point reaches that collar by an exterior-of-\(K\) path to infinity. (One only needs the component adjoining \(\partial D\).) Its original field has bounded single-valued phase \(\theta\in(-\pi/2,\pi/2)\). Since \(J=\operatorname{Im}(\bar v\nabla v)\) is divergence-free with zero normal flux on both walls, integration gives \(\int |v|^2|\nabla\theta|^2=0\). At a soft wall justify this by a cutoff in its distance \(\epsilon\): \(J=O(\epsilon)\) due to the zero trace and bounded first derivatives, the fixed smooth wall's collar has volume \(O(\epsilon)\), and \(\theta\) is bounded. The outer boundary term vanishes by Neumann data. Thus a real phase of the total field is identically zero in an open shell subset, contrary to analytic continuation through the rival exterior and the nonconstant traveling wave at infinity. The subsequence dichotomy proves the theorem.

**What worked.** Volume current conservation detects a plane wave with any enduring longitudinal oscillation. When this oscillation disappears, the thin direction instead gives a positive real part and hence globally accessible phase on the shell. Merely counting two eigenfunctions on \(D\) loses both mechanisms at high frequency.

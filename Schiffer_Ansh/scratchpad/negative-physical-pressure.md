# A physical plane-wave obstacle with a negative pressure tensor in every direction

Fix any \(n\ge2\), any \(k_*>0\), and any single unit incidence \(d_*\). There exist smooth connected bounded sound-soft solids \(K_j\), with connected exterior and uniformly bounded diameter, on which the physical one-wave conormal \(q_j\) satisfies

\[
 \sup_{\substack{|e|=1\\c\in B_T}}
 \int_{\partial K_j}((x-c)\cdot e)(\nu_j\cdot e)|q_j|^2\,dS
 \longrightarrow-\infty .
\]

Here \(B_T\) can be any fixed bounded ball of centers. The construction also gives unbounded total-field mass in a cavity relative to the mass on an observation annulus separated from the material. This tests a possible [positive-pressure shortcut](buried-affine-multipliers.md) on actual scattered fields. It does not assert equality of the columns of two obstacles.

## Experiment 1. A connected exterior whose limiting resolvent contains a cavity pole

Fix \(0<r<R\) and a unit vector \(v\). In \(r\le\rho=|x|\le R\), \(\omega=x/\rho\), let \(K_\delta\) be the closed superlevel set

\[
 (\rho^2-r^2)(R^2-\rho^2)(1-\omega\cdot v)\ge\delta.
\]

For all sufficiently small \(\delta>0\) its boundary is smooth: a positive critical value could only occur at the unique radial maximum and angular maximum \(\omega=-v\), and has the full maximum value. The solid is connected since its radial sections are intervals containing the maximizing radius and the allowed directions are a connected closed spherical cap (also in dimension two). The exterior is connected: failed radial sections connect to the inner or outer free ball end, and the positive \(v\)-ray joins the two. As \(\delta\downarrow0\) the solids increase. In the common ambient space of zero extensions their limiting closed Dirichlet form domain is exactly

\[
 H^1_0(B_r)\oplus H^1_0(\mathbb R^n\setminus\bar B_R).
\]

A function in the intersection vanishes a.e. on the whole thick shell since the omitted radial segment has zero volume, and the two spherical interfaces are smooth. Conversely all these functions lie in every form domain. The shifted resolvents converge strongly as operators on zero-extended \(L^2\) from their minimization, equivalently orthogonal projection onto decreasing closed subspaces in the \(\int(|\nabla w|^2+|w|^2)\) norm. By the spectral theorem this gives strong convergence of spectral projections on compact intervals whose endpoints are not atoms of the limiting operator. One can apply continuous functional calculus to the zero-extended resolvents before approximating indicator functions.

Let \(\phi\) be an \(L^2\)-unit cavity eigenfunction of eigenvalue \(\lambda_0>0\), zero outside \(B_r\). Let \(E_\delta(I)\) denote the exterior Dirichlet spectral projection onto a positive energy interval \(I\). Each fixed small neighborhood \(I\) of \(\lambda_0\) whose endpoints avoid the cavity eigenvalues satisfies \(\langle \phi,E_\delta(I)\phi\rangle\to1\). On compactly supported exterior tests in \(\{|x|>R\}\), the limiting spectral measures have no atom at \(\lambda_0\) by exterior Rellich uniqueness.

## Experiment 2. Select a single real frequency and a single incident direction

For each connected smooth obstacle the exterior Dirichlet spectral resolution on a compact positive energy interval is that of its distorted traveling planes \(U_\delta(k,d,x)\), with nonnegative measure \(d\sigma=(2\pi)^{-n}k^{n-1}dk\,dS(d)\). Thus \(\langle f,E_\delta(I)f\rangle=\int_{k^2\in I}|\langle U_\delta(k,d),f\rangle|^2d\sigma\) for real \(f\), using the unit plane-wave normalization. One direct derivation uses Green's identity on the outgoing solution with source \(f\), giving the imaginary part of its resolvent pairing as the far-field squared norm. Mixed reciprocity identifies that far field with the plain Fourier pairing against \(U_\delta(k,-d)\); Stone's formula gives the stated density, with the constant as in the free case. The positive-energy exterior limiting absorption principle has no real pole. [Obstacle distorted plane waves](https://numdam.org/item/SEDP_1978-1979____A23_0.pdf) · [Exterior spectral representations](https://ems.press/content/serial-article-files/41809).

Choose an exterior annulus \(O\) outside \(\bar B_R\) containing an eventual measurement sphere and cut-off transition, with positive clearance. Write \(m_O=\int_O|U_\delta|^2\), \(m_C=\int_{B_r}|U_\delta|^2\). A locally integrated version of the preceding spectral limit is needed for the denominator. Here are its details.

Fix an energy band \(I_0\Subset(0,\infty)\) around \(\lambda_0\), and a smooth compact cutoff \(\chi\) in the free exterior equal to one on \(\bar O\). For any fixed bounded free neighborhood \(O'\) of its support,

\[
 \int_{k^2\in I_0}\int_{O'} |U_\delta|^2\,dx\,d\sigma
 \le e^{t\sup I_0}(4\pi t)^{-n/2}|O'|,\qquad t>0.
\]

Indeed the local spectral-projection trace is at most the corresponding heat trace times the exponential factor, and the free heat kernel dominates the Dirichlet one by the parabolic maximum principle. The identity for the local trace follows by expanding in any real \(L^2(O')\) orthonormal basis. Caccioppoli then uniformly bounds \(\int_{I_0}\|\chi U_\delta\|_{H^1}^2d\sigma\). Project \(\chi U_\delta\) onto the first \(N\) Dirichlet modes of a fixed box containing its support. The integrated squared remainder is \(O(1/\lambda_{N+1}(\mathrm{box}))\), uniformly in \(\delta\). Each of the finitely many coefficients is a fixed exterior test (the corresponding real box mode times \(\chi\)). For those finite tests, first shrinking \(I\) in the limiting exterior field and then passing to sufficiently small \(\delta\) makes their band-integrated norms arbitrarily small.

It follows by a diagonal selection of \(I_j\downarrow\{\lambda_0\}\), \(\delta_j\downarrow0\), that \(\int_{I_j}(1+m_O)d\sigma<1/(4j)\), while the cavity projection gives \(\int_{I_j}m_C\,d\sigma\ge\langle\phi,E_{\delta_j}(I_j)\phi\rangle>1/2\) by spatial Cauchy–Schwarz. The integrals denote \(k^2\in I_j\), all directions. Consequently some **single** \((k_j,d_j)\) obeys \(m_C>j(1+m_O)\). This deterministic integral contradiction selects an actual incident plane. It uses no probabilistic uniqueness assumption and no superposition of different incidences in the resulting experiment.

## Experiment 3. Negative stress for the actual scatterer

Put \(K=K_{\delta_j}\) and \(U=U_{\delta_j}(k_j,d_j)\). Enclose the material by a fixed sphere \(S=\partial B_s\) passing through the interior of \(O\). By choosing \(O\) wide enough, a cutoff \(\eta\) supported in \(B_s\) equals one throughout \(B_R\), with \(\nabla\eta\) supported compactly in \(O\). Extend \(\eta U\) by zero through \(K\). For every unit \(e\), slab Poincaré and the product rule give

\[
 \int_{B_s\setminus K}|\partial_e U|^2
 \ge \frac12\Big(\frac{\pi}{2s}\Big)^2m_C-Cm_O .
\]

Use the directional stress current in the [affine multiplier calculation](buried-affine-multipliers.md) on \(B_s\setminus K\), now retaining **all** outer flux terms since the field does not vanish on \(S\). The absolute outer flux is at most \(C_Tm_O\), uniformly over \(e,c\in B_T\): interior Helmholtz estimates on \(O\) and the trace theorem control both \(U\) and \(\nabla U\) on \(S\), and the frequencies stay in a fixed compact band. After summing the real quadratures, the inner flux is exactly the claimed pressure. Thus

\[
 P_{\partial K}(e,c)\le C'_T m_O-(\pi/(2s))^2m_C
\]

uniformly. The selected mass ratio proves divergence to \(-\infty\).

To prescribe \(k_*,d_*\) beforehand, rotate \(d_j\) to \(d_*\) and dilate the rotated solid by \(k_j/k_*\). The physical field follows by change of variables and uniqueness. Sizes stay uniformly bounded above and below on this sequence, and the pressure integrals gain only the factor \((k_j/k_*)^{n-2}\), with centers transformed by the inverse similarity. Thus the conclusion holds at the prescribed one-wave parameters.

**What worked.** A genuine limiting cavity eigenvalue contributes finite spectral weight to the cavity and none to the exterior observation region at that energy. An integral contradiction forces a single physical plane with arbitrarily large cavity mass. Directional localization makes all eigenvalues of its actual pressure tensor negative simultaneously.

**What failed.** The topology of a connected physical exterior and a pure traveling incidence do not guarantee any direction with nonnegative pressure, even after optimizing the center over a bounded set. The construction has no second equal-data obstacle and gives no counterexample to uniqueness.

## Experiment 4. Unbounded hidden mass with a whole far field approaching one fixed outer ball

The previous proof selected a peak without controlling its far field. An intermediate-value selection gives a stronger near-equality conclusion. Fix once and for all the desired \(k_*,d_*\). Take \(r\) with \(\lambda_1(B_r)=k_*^2\), a fixed \(R_*>r\), and \(s>R_*+1\). There exist smooth connected \(K_j\Subset B_{R_*}\) with connected exterior, uniformly positive Hausdorff distance from \(\bar B_{R_*}\), and

\[
 F_{K_j}(\,\cdot\,;k_*,d_*)\longrightarrow F_{B_{R_*}}(\,\cdot\,;k_*,d_*)
\]

in every \(C^m\) far-angle norm, while their cavity mass tends to infinity and their pressure tensors have the strict negativity of the theorem. No rate or equality for any one \(j\) is asserted.

Here are the compactness details. First fix the closed-shell outer radius \(R\in(r,R_*)\) and a target total mass \(M\) exceeding the mass of the closed-ball exterior field on \(B_s\) by a fixed margin. At a fixed nonresonant cavity frequency \(\bar k\) near \(k_*\), the physical \(B_s\) masses for the open channels converge as \(\delta\downarrow0\) uniformly in incidence direction to the corresponding exterior-ball values, with zero limiting cavity field. To verify, if the masses were unbounded normalize the fields to have unit \(B_s\) mass and vanishing incident amplitude. Cutoffs and Caccioppoli, tested with the zero-extended Dirichlet fields, bound their \(H^1\) norms locally inside \(B_s\). The Rellich compactness theorem gives strong \(L^2\) convergence on smaller balls, and the limit vanishes throughout the thick shell. It solves the two limiting Helmholtz equations separately and has zero trace on both spherical walls. Outgoing behavior and uniform bounds up to and beyond \(\partial B_s\) follow by Green representation of the scattered field on a smaller fixed exterior sphere: interior Helmholtz estimates give compact \(C^m\) Cauchy traces there, and the outgoing kernel is smooth on every separated compact evaluation set and sphere of angles at infinity. Hence the normalized fields converge strongly throughout \(B_s\). Exterior uniqueness and cavity nonresonance would make their limit zero, a contradiction. With bounded mass the identical unnormalized argument gives the stated exterior and cavity limits. Compactness of incident directions proves uniformity. For \(\bar k\) tending to \(k_*\) the closed-ball exterior masses stay bounded by ordinary regularity of the scattering problem.

Take nonresonant baseline frequencies \(\bar k_j\to k_*\). For each \(j\), take \(\delta_j\) sufficiently small to make the baseline masses close to the bounded exterior ones uniformly in \(d\), and to obtain the spectral peak of Experiment 2 in a small interval about \(k_*\). Both requirements hold for all sufficiently small \(\delta_j\) after fixing that interval: the spectral estimates used convergence of spectral projections. Keep the direction of the peak and vary its frequency continuously from \(\bar k_j\) to the peak. For large \(j\) some intermediate \(k'_j\to k_*\) has total \(B_s\) mass exactly \(M\). At this fixed \(M\), the compactness argument applies again. The exterior limit is the physical closed-ball scattering field; the cavity limit can be a nonzero eigenfunction. The far fields converge in every finite angular norm to those of the closed ball at the corresponding parameters, and the limiting cavity mass is at least \(M-C\), with \(C\) uniformly bounded by the closed-ball exterior mass. The observation-annulus masses stay bounded, also on its outer portions by the Green representation. One may pass to a convergent subsequence of directions when making these statements.

Finally choose \(R_i\uparrow R_*\) and \(M_i\uparrow\infty\). For each fixed \(i\) run the preceding intermediate-mass sequence with \(R_i,M_i\). Choose one sufficiently late term that the far discrepancy with its closed sphere is \(<1/i\) in \(C^i\), the exterior annulus mass is uniformly bounded, and \(k'_jR_i/k_*<R_*\). Rotate the solid to incidence \(d_*\) and dilate it by \(k'_j/k_*\), taken arbitrarily close to one. The resulting competitor lies strictly inside the single fixed \(B_{R_*}\), misses a ball about zero with radius bounded below, and the reference-ball column converges to that of \(B_{R_*}\) by continuity of its explicit solution. The same similarities preserve arbitrarily large negative physical pressure by Experiment 3.

**What worked.** Continuity in a real frequency detunes the resonator to a prescribed finite mass. Compactness at that mass controls the full far-angle pattern. A second diagonal selection makes the stored mass grow while keeping the outer reference and final wave fixed.

**Limit.** The admissible sequence loses uniform channel width. It disproves a uniform inverse-stability or interior-energy upper bound on that broad class, without giving two equal complete columns.

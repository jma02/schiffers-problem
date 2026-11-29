# Passive control disks in the native exterior

Fix \(k>0\), the native sound-soft solid \(K\), its outgoing Dirichlet Green function \(G=\Phi+H\), \(\Phi(x,y)=(i/4)H^{(1)}_0(k|x-y|)\), and the native total field \(U\). All centers \(z_i\) are fixed in free fluid, mutually distinct and away from the measurement curve and native material. The number of centers is finite. Constants below depend on those separations, \(k\), and the native resolvent, and need not be uniform when the number grows or a center approaches the wall being measured.

## Joint monopole system with the exact disk response

For a disk of radius \(a_i\) sufficiently small use the real positive control
\[
 \beta_i=-4J_0(ka_i)/Y_0(ka_i),\qquad
 d_i=\frac{iH^{(1)}_0(ka_i)}{4J_0(ka_i)}=\beta_i^{-1}+i/4 .
\]
Here \(\beta_i\) increases strictly with radius because \((\beta_i^{-1})'=-1/(2\pi a_i J_0(ka_i)^2)\). At zero strength set \(a_i=0\) and omit the disk. As \(\beta_i\downarrow0\),
\[
             a_i=\frac{2e^{-\gamma}}{k}
                     \exp(-2\pi/\beta_i)\,[1+O(a_i^2)].
\]
Define \(B_{ii}=d_i+H(z_i,z_i)\), \(B_{ij}=G(z_i,z_j)\) for \(i\ne j\), and solve \(B Q=-[U(z_i)]_i\). The monopole field is \(U^{\rm m}=U+\sum_i Q_i G(\cdot,z_i)\). This retains the exact logarithmic disk response including its outgoing imaginary part and the full interactions in the *native* exterior. [Bessel series](https://dlmf.nist.gov/10.8) · [Wronskians](https://dlmf.nist.gov/10.5)

The Hermitian imaginary part of \(B\) is strictly positive definite for distinct centers. In fact its quadratic form is \(k\) times the squared far-field norm of the outgoing superposition \(\sum_i Q_i G(\cdot,z_i)\), in the normalization \(v=e^{ikr}r^{-1/2}(v^\infty+o(1))\). Green's identity outside small circles uses the real logarithmic singularity at each center and its regular imaginary value \(1/4+\operatorname{Im}H(z_i,z_i)\). If the far field vanished, Rellich and continuation in the connected exterior minus the finite sites would make all logarithmic strengths zero. This proves invertibility for real \(\beta_i>0\), although near dependence of the radiated fields can make the matrix ill-conditioned. As all strengths tend to zero one also has \(\|B^{-1}\|=O(\max_i\beta_i)\) by diagonal dominance.

For any fixed region \(E\) with positive clearance from the sites and the old walls, and fixed \(l\), the actual enlarged-obstacle field obeys
\[
       \|U^{\rm disk}-U^{\rm m}\|_{C^l(E)}\le C_{E,l}\max_i a_i^2            \tag{1}
\]
on compact \(E\), for sufficiently small radii. The same estimate holds for the far-field difference. It includes arbitrary ratios between the radii.

To prove this, represent the exact correction by single layers of \(G\) on the little circles, using normalized angular measure \(dt/(2\pi)\). For small disks \(k^2\) is below every interior Dirichlet eigenvalue, so the usual single-layer representation is uniquely solvable, also in the presence of \(K\). Split each density into its mean and a mean-zero \(b_i\). In the exterior of that disk the constant layer equals an exact point monopole of strength \(P_i=J_0(ka_i)\) times its mean, by the Helmholtz circle average in the source variable. On its own boundary the constant free-space trace is \(P_i\Phi(a_i)\). Averaging the boundary equations in the target variable and dividing by \(J_0(ka_i)\) gives the exact equations
\[
                     B P=-[U(z_i)]_i+O\!\left(\sum_j a_j\|b_j\|_2\right).
\]
The free-space self layer of a mean-zero density has zero mean. All other kernels in the mean equation are smooth in the source variable on the relevant disks, so subtracting the value at the center supplies the factor \(a_j\).

On mean-zero functions the self free-space trace maps \(L^2_0(S^1)\) invertibly to \(H^1_0(S^1)\), here the subscript denotes zero mean. Its inverse norm is uniform for small \(ka_i\). Indeed the leading logarithmic kernel on the unit circle has multipliers \(1/(4\pi|m|)\) for \(m\ne0\). After subtracting it and the constant, the operator norm of the remainder is \(O((ka_i)^2(1+|\log(ka_i)|))\) from \(L^2\) to \(H^1\) by the Bessel series. Terms \(|e^{it}-e^{is}|^2\log|e^{it}-e^{is}|\) have bounded first angular derivative. Equivalently the exact nonconstant free multipliers are \((i/4)J_{|m|}(ka_i)H_{|m|}^{(1)}(ka_i)\). The mean-zero projection of the smooth incident and interacting fields on circle \(i\) is bounded in \(H^1\) by
\[
 C a_i\left(1+\sum_j|P_j|+\sum_j a_j\|b_j\|_2\right).
\]
This follows by a target derivative and the zero source mean, also for \(H\) at the same site. The constant free self trace again drops out. Invert, multiply by \(a_i\), and sum; the last term is absorbed for sufficiently small radii. The mean equations then give bounded \(P\), \(P-Q=O(\|B^{-1}\|\max a_i^2)\), and \(\sum_i a_i\|b_i\|_2=O(\max a_i^2)\). Subtraction at the source center gives (1) for the mean-zero layers, including differentiated observation kernels and the far-field kernels. At fixed separations this is an absolute field bound, not an error estimate relative to a small difference of fields. [Graf addition theorem](https://dlmf.nist.gov/10.23)

For a numerical normalization check, take \(K=\varnothing\), \(k=1\), a single centered disk, and unit plane incidence. Comparing the exact separated circular scattered field on \(r=2\) (orders through 28, 501 observation angles) with \(Q\Phi\) gave maximum differences divided by \(a^2\) of \(0.91855,0.92055,0.92114,0.92131\) at \(a=0.04,0.02,0.01,0.005\). The dipole terms generally prevent improving (1) to \(o(a^2)\). This check also distinguishes the exact complex monopole amplitude from a real leading-log approximation.

## A positive null profile and full finite-dimensional span for any exact doublet

Let \(P\) be a smooth Jordan domain disjoint from \(K\). The exterior of \(K\cup\overline P\) is assumed connected. Suppose the real Dirichlet eigenspace of \(P\) at \(k^2\) is exactly a doublet. Choose an interior complex eigenfunction \(v=v_1+i v_2\) with independent real parts \(v_1,v_2\), and write \(q=q_1+iq_2=\partial_\nu v\) on \(\Gamma=\partial P\), with \(\nu\) outward from \(P\). This is a **reference calculation for any disjoint native \(K\)**. It does not assume that the actual native total \(U\) agrees with \(v\).

Place prospective probes just outside at \(y_\epsilon=y+\epsilon\nu(y)\). If the native field realized this wall and conormal, \(U(y_\epsilon)/\epsilon\to q(y)\). The linear response of the negative outgoing normal current per arclength to a unit weak disk is \(\operatorname{Im}(\bar q V)\) with \(V=-U(y_\epsilon)G(\cdot,y_\epsilon)\). Thus define the reference operator on real arclength profiles \(h\) by
\[
       L h(x)=-\operatorname{Im}\{\overline{q(x)}S(hq)(x)\},\qquad
       S f(x)=\int_{\Gamma}G(x,y)f(y)\,ds_y,\qquad x\in\Gamma .              \tag{2}
\]
The uniform strictly positive profile is an exact null. Green representation gives \(S q=v\) inside \(P\) and zero outside, so its trace is zero. For every real smooth \(h\),
\[
          -\int_\Gamma h Lh\,ds
           =\operatorname{Im}\int_\Gamma\overline{hq}\,S(hq)\,ds
           =k\|(S(hq))^\infty\|_{L^2(S^1)}^2\ \ge0 .                      \tag{3}
\]
The second equality is the outgoing flux identity in the presence of the native Dirichlet obstacle. It holds for this interior resonance: the radiated field of a prescribed layer density is unambiguous.

Equality in (3) forces the layer to vanish outside \(\Gamma\) in the connected native fluid there. Its trace is then zero and its interior is a Dirichlet eigenfunction. The normal jump shows \(h q\in\operatorname{span}_{\mathbb C}\{q_1,q_2\}\). Taking real and imaginary parts makes \((q_1,q_2)^T\) an eigenvector with eigenvalue \(h(x)\) of one fixed real \(2\times2\) matrix on the set where \(q\ne0\). The latter set is dense by boundary Cauchy uniqueness. The continuous real \(h\) therefore takes values in a set of at most two numbers, and connectedness gives a constant. If \(v\) is used with the polar minimizing-wall diagnostic, additionally require transversality \(\inf_\Gamma|q|>0\); (2)–(3) themselves do not require it.

Let \(\phi_1,\ldots,\phi_d\) be independent real smooth tests whose span contains no nonzero constant; the cosine/sine modes \(1,\ldots,N\) on a radial graph are one choice. Set \(L_{ij}=\int_\Gamma \phi_i L\phi_j\,ds\). The symmetric part of \(-L_{ij}\) is strictly positive definite by (3). In particular the reference controls \(1+\sum_j c_j\phi_j\) are positive for all small real \(c\), and their outputs fill a neighborhood of zero in the finite moment space. There is no unattainable sign in that space. The true Fourier mean remains the exact conservation law when current is measured per unit angle.

The assertion already holds for finitely many fixed probe sites, with strictly positive weights. To see this, let \(b(y)\) be the vector of unit point columns from (2) after testing in \(x\). It is continuous on the wall, since the weak logarithmic singularity is integrable. Indeed its real-singular part is multiplied by \(\operatorname{Im}(\bar q(x)q(y))=O(|x-y|)\). Take fine positive arclength quadrature weights \(w_j\) and sites \(y_j\). Then \(\sum w_j b(y_j)\to0\) and \(\sum w_j b(y_j)\phi_\ell(y_j)\to L_{\cdot\ell}\). Invert the second matrix and subtract the small first residual by adjusting the weights multiplicatively. This gives an exact strictly positive null vector and full row rank for the discrete reference columns. The equivalent convex-hull statement is \(0\) in the ordinary interior of the convex hull of the columns. These two conclusions persist under a sufficiently small perturbation of the finitely many columns. Neither the required margin nor the number of sites is claimed uniform as \(N\to\infty\).

## Comparing the reference with the actual measured wave

At fixed sites \(y_{\epsilon,j}\), the actual first derivative in real \(\beta_j\) at zero is the exact physical field \(-U(y_{\epsilon,j})G(\cdot,y_{\epsilon,j})\), by (1) and the finite system. It is not \(-\epsilon q(y_j)G\) unless that approximation has been checked. With uniform \(C^2\) field bounds in the collar, define
\[
 \delta_0=\|U|_\Gamma\|_\infty,\qquad
 \delta_1=\|\partial_\nu U-q\|_{L^\infty(\Gamma)}.
\]
Taylor's theorem gives
\[
    |U(y_\epsilon)/\epsilon-q(y)|
        \le \delta_0/\epsilon+\delta_1+C\epsilon .                          \tag{4}
\]
Arbitrary rescaling of the reference eigenfunction to satisfy this comparison must fit both physical quadratures.

The difference of each tested column is usefully assessed **after division by \(\epsilon\)**. For columns on the fixed curve with leading current weight \(q\), the extra Green-source displacement term is at most a constant times
\(\sup_y\int_\Gamma|G(x,y_\epsilon)-G(x,y)|\,ds_x\), tending to zero. Splitting the integral at arclength distance \(2\epsilon\) and using the logarithmic kernel outside gives the sufficient bound \(O(\epsilon(1+|\log\epsilon|))\). The regular part is smooth.

For the true *moving* graph, use the full shape derivative of current, including its graph-motion term, in the [real-control calculation](real-owner-controls-and-mean-zero-current-moments.md). For example assume its \(C^1\) parametrization differs from \(\Gamma\) by at most \(\eta\le c\epsilon\) with sufficiently small \(c\) preserving clearance; \(C^2\) collar bounds, a uniformly nonzero radial slope, and a uniform lower bound for the radial-minimum Hessian hold. Assume also \(\delta_0\le c\epsilon,\ \delta_1=O(1)\). The change in the leading first variation against a fixed \(C^1\) angular test is bounded, after division by \(\epsilon\), by a constant times
\[
 \delta_0/\epsilon+\delta_1+\epsilon
           +(\epsilon+\eta)(1+|\log\epsilon|).                             \tag{5}
\]
Here fixed-curve comparison of \(\partial_\nu U\) costs \(\delta_1\), and its movement to the measured graph costs \(O(\eta)\). The moving graph changes the tested Green logarithm by an arclength integral \(O(\eta(1+|\log\epsilon|))\). The exact derivative terms containing the nonzero trace on the graph cost \(O((\delta_0+\eta)(1+|\log\epsilon|))\), absorbed in (5): the normalized perturbation is a bounded multiple of \(G\); the boundary integrals of \(|G|\) and \(|\nabla G|\) are bounded by \(C\) and \(C(1+|\log\epsilon|)\), respectively. The implicit radial derivative costs \(O(|G|+(\delta_0+\eta)|\nabla G|)\). These estimates follow by comparing distances to \((s^2+\epsilon^2)^{1/2}\) on a fixed tubular arc. Constants depend on the fixed geometry, normal graph bounds and test functions. For a graph defined by rays at a changed parameter angle the pullback of each test and arclength must also be included; a \(C^1\)-small change costs \(O(\eta)\).

One may instead compute the true normalized columns directly and compare their finite matrix and positive null margin. At the certified thirteen-owner insertion there is a nearby true doublet to which (2)–(3) apply. A quantitative conormal comparison, clearance to the moving graph, and finite margin exceeding (5) would connect that result to the physical native input. The small trace alone does not supply those checks.

## A single separated positive circle in the Bessel model

For an explicit finite-offset verification, take free \(G\), \(ka=j_{1,1}\), \(a<R<j_{2,1}/k\), and \(v=J_1(kr)D(\theta)\) with \(D=Ae^{i\theta}+Be^{-i\theta}\) and independent quadratures. Here \(q=kJ_1'(ka)D\). The exciting field on the probe circle is exactly \(J_1(kR)D(\varphi)\). The constant angular probe profile has zero response on the measured circle because only multipoles \(m=\pm1\) are emitted inward and \(J_1(ka)=0\).

For real \(h\) the symmetric quadratic form of the current response is, up to a fixed nonzero scalar,
\[
   \sum_{m\in\mathbb Z}J_{|m|}(ka)J_{|m|}(kR)
                   \left|\widehat{Dh}(m)\right|^2.                          \tag{6}
\]
Indeed the Green trace is an even kernel of the angular difference. The real part paired with \(\operatorname{Im}(\bar D(\theta)D(\varphi))\) is skew and integrates to zero. The imaginary part has Fourier multipliers \(J_{|m|}(ka)J_{|m|}(kR)/4\) by Graf addition. The products are positive except for \(m=\pm1\), where they vanish. For \(m=0\), both values are negative up to \(j_{2,1}<j_{0,2}\); for \(|m|\ge2\) use the order monotonicity of the first Bessel zero. A nonconstant real trigonometric polynomial \(h\) has at least one extreme harmonic in \(Dh\) of absolute order greater than one. Therefore (6) is strictly definite on any finite band excluding constants. For modes \(1,\ldots,N\), more than \(2N+2\) equispaced probes reproduce the required continuous moments for densities of degree at most \(N\), since the two factors \(D\) shift angular modes by at most two in total. Thus this explicit one-ring model has both a positive null and full finite-band control. The source circle can be disjoint at a finite distance; extension to the actual native Green function at that distance needs a matrix comparison. [Bessel zeros](https://dlmf.nist.gov/10.21) · [Graf addition theorem](https://dlmf.nist.gov/10.23)

## Two degree transfers to physical smooth disks

For any finite regular set of wall moments and guards whose evaluation is continuous under the relevant interior field derivatives, (1) bounds the difference between the exact disk and monopole output maps by \(C\max a_i^2\) on a small box of positive controls. If the monopole map has a regular positive root, restrict to a transverse square-dimensional disk around it lying entirely inside the positive orthant. Whenever the true error bound is smaller than the norm of the monopole residual at every point of its boundary, homotopy invariance of Brouwer degree supplies an **exact root for ordinary positive-radius smooth disks**. This is a check on a concrete root and box, not a consequence of just finding a numerically regular matrix.

Alternatively let \(F(0)\) be the actual baseline moment residual, \(L\) its first strength derivative, \(Lw=0\) with every \(w_i>0\), and \(LR=I\) for a real right inverse \(R\). Parameterize \(\beta=t w+R x\), \(|x|\le c t\), where \(c\|R\|<\min w_i\). All controls are strictly positive. The finite system and (1) give
\[
            F_{\rm disk}(\beta)=F(0)+x+O(t^2)
                                      +O\big(\exp(-c'/t)\big).
\]
The quadratic term uses a nondegenerate measured graph on the control neighborhood (or a fixed smooth observation functional). If \(|F(0)|+Ct^2+C'\exp(-c'/t)<ct\), the homotopy to \(x\mapsto x\) has no boundary zero and has degree one. The resulting exact finite-band match uses real sound-soft disks at fixed centers and retains any specified guard conditions included in \(F\). Positivity (3) covers wall moments only: any additional guard rows require their own joint rank and positive-null test. The constants deteriorate when sources merge, approach the measured wall, or when more Fourier moments are imposed. No conclusion about an infinite bank or an exactly silent whole wall follows from a single finite root.

## Physical sign and rank check on the thirteen-body assembly

For the stored dipole-tuned insert, a combined-layer computation evaluated the reference matrix on its boundary and the actual passive point-response matrix on sites displaced outward by 0.002 along the normal. The projected moments are the imaginary parts of the native trace paired against the complex dipole conormal times the sine and cosine tests. This is a fixed-wall linear test. On a freely moving wall the normal-current equation also accounts for the graph motion. [Collar calculation](counterexample_collar_moment_matrix.py)

For the band 1–13, the reference matrix had smallest singular value 0.54290. On 128 evenly spaced sites the physical matrix had smallest singular value 0.54009. A strictly positive profile with sampled range 0.634 to 1.595 gave zero linear response in the band, to numerical precision. Increasing the target quadrature from 1,024 to 2,048 points and the owner mesh from 82 to 96 points changed that range by less than 0.00001. Lifting the collar offset to 0.006 makes the constant-plus-Fourier null profile used here change sign. Other profiles can still be tested at that offset.

The joint positive monopole solve brought the largest tested fixed-wall moment from \(3.08\times10^{-4}\) to below \(10^{-15}\). On the same geometry the complete fixed-wall RMS grew to 0.00184 and the interior field's quadrature ratio fell to 0.087. Thus this particular projected root sacrifices the two-phase field in the cavity and leaves a large untested trace. Its strongest positive parameter was about 0.04166, giving a largest physical disk radius on the order of \(10^{-67}\) by the exact log-response relation above. These numbers are from the point-interaction model. They provide no certified zero of the finite-disk scattering problem. The archive and commands for the separate tests on radially adjusted graphs are given with those experiments.

# A sharp finite jet identifies the point poles of a measured scattering quadrature

In dimension three, suppose the known real-phase combination of a measured far-field column satisfies
\[
 A(\omega)=-\frac{cF(\omega)+\overline{cF(-\omega)}}2
           =\sum_{j=1}^{r}a_j e^{-ik\omega\cdot p_j},\qquad
 p_j\in\mathbb R^3,\quad p_i\ne p_j,\quad a_j\ne0,\quad r\le M .
\]
For the physical real-pole construction the \(a_j\) are real and can all be positive. The uniqueness calculation also permits arbitrary complex weights. A jet of \(A\) at \(n\) uses only the corresponding angular jets of the *same* measured column \(F\) at the two antipodal observation directions \(n,-n\). All derivatives here are on the unit observation sphere.

## 1. One fixed direction, with a sharp worst-case bound

**Theorem.** The jet of \(A\) through total order \(4M-2\) at any one preassigned real direction \(n\) uniquely determines the sites and weights within the class of at most \(M\) atoms. The order cannot be decreased even for positive real weights in both alternatives.

To prove it, first bound the possible order of vanishing of any nonzero sum with \(P\) distinct atoms. Complete \(n\) to an orthonormal basis \(e_1,e_2,n\) and put \(\zeta=e_1+i e_2\). The complex bilinear dot product gives \(\zeta\cdot\zeta=0,\ \zeta\cdot\bar\zeta=2\). Use the local holomorphic sphere chart
\[
 \omega(t,s)=\frac{(1-ts)n+t\zeta+s\bar\zeta}{1+ts}.
\]
It satisfies \(\omega\cdot\omega=1\). The real sphere near \(n\) is recovered by \(s=\bar t\). Consequently its real spherical jet determines every mixed complex chart derivative of the same total order, by polarization in the two real tangent coordinates.

For an atom let \(z=\zeta\cdot p,\ h=n\cdot p,\ b=a e^{-ikh}\). Group the list by its \(J\) different complex transverse coordinates \(z_g\). Within one group the depths are distinct. A Vandermonde matrix in those depths implies that its sums \(\sum_{j\in g}b_j h_j^m\) cannot vanish for all \(0\le m<\#g\). Let \(m\) be the smallest nonnegative index for which any group has nonzero such moment. Then \(m\le P-J\), and *all* lower moments vanish within every group. At \(s=0\) we have \(\omega(t,0)=n+t\zeta\) and \(\partial_s\omega(t,0)=\bar\zeta-2t n-t^2\zeta\). Differentiating one exponential \(m\) times in \(s\) yields \(b e^{-ikz t}\) times a polynomial in the depth \(h\) of degree at most \(m\); the coefficient of \(h^m\) is \((2ikt)^m\). Indeed that highest power uses \(m\) first derivatives of the phase, and all higher derivative partitions contain fewer linear-in-depth factors. Within a fixed group all lower coefficients are common functions of \(t,z_g,\bar z_g\). The vanishing lower moments therefore give the exact identity
\[
 \partial_s^m A(t,0)=(2ik t)^m
       \sum_g e^{-ikz_g t}\sum_{j\in g}b_j h_j^m.
\]
The distinct exponents in this last nonzero sum form another Vandermonde system. Some \(t\) derivative of the sum of order \(\ell\le J-1\) is nonzero at zero. Taking the least such \(\ell\), the mixed coefficient of \(s^m t^{m+\ell}\) in the original chart is nonzero. Its total degree obeys
\[
 2m+\ell\le 2(P-J)+J-1\le 2P-2.
\]
Subtract two representations with at most \(M\) atoms each and merge equal sites. If their difference is nonzero it has \(P\le2M\), so some derivative through order \(4M-2\) distinguishes them. This proves uniqueness without selecting a favorable observation direction.

For sharpness use the \(2M\) sites \(p_j=(2\pi j/k)n\), \(0\le j\le2M-1\). Put binomial masses \({2M-1\choose j}\) on the even sites for the first positive measure and on the odd sites for the second. Each has exactly \(M\) atoms. The difference of their sphere transforms is
\[
 (1-e^{-2\pi i n\cdot\omega})^{2M-1}.
\]
Near \(\omega=n\), \(1-n\cdot\omega\) has vanishing order exactly two with a nonzero definite tangential Hessian. Thus the transform difference vanishes to order exactly \(4M-2\). Jets through \(4M-3\) cannot distinguish these positive alternatives. This sharpness is for the finite-source class. It does not assert the two example sources generate otherwise identical jets of a complete physical far field at finite angles.

## 2. An explicit reconstruction at a transverse viewing direction

When the \(z_j=\zeta\cdot p_j\) are distinct, put \(\lambda_j=-ik z_j\). Along the ruling \(s=0\),
\[
 m_v=\partial_t^v A(0,0)=\sum_j b_j\lambda_j^v .
\]
For \(r\) atoms use \(0\le v\le 2r-1\). The Hankel matrix \((m_{u+v})_{0\le u,v<r}\) factors as \(V\operatorname{diag}(b)V^\top\) with an invertible square Vandermonde \(V\). Solve its system with right side \(-(m_r,\dots,m_{2r-1})\) for \(c_0,\ldots,c_{r-1}\). The roots of \(\lambda^r+\sum_{v<r}c_v\lambda^v\) are the distinct \(\lambda_j\). Recover \(b_j\) from the first \(r\) moments by Vandermonde inversion, and \(z_j=\lambda_j/(-ik)\).

Let \(d_q=\partial_t^q\partial_s A(0,0)\), \(1\le q\le r\). The derivative of the chart used above gives
\[
 \sum_j b_j h_j\lambda_j^{q-1}
  =\frac{1}{2q}\left[
  \sum_j b_j\bar z_j\lambda_j^q
  -q(q-1)\sum_j b_j z_j\lambda_j^{q-2}
  -\frac{d_q}{-ik}\right].
\]
When \(q=1\) omit the term with \(q(q-1)\), including if an exponent vanishes. Solve one more \(r\)-by-\(r\) Vandermonde system for \(b_jh_j\). This recovers the real depths \(h_j\) without a wavelength ambiguity, \(p_j=(\Re z_j)e_1+(\Im z_j)e_2+h_j n\), and \(a_j=b_je^{ikh_j}\). The largest total jet order required is \(\max(2r-1,r+1)\).

If only an upper bound \(M\) is known, choose more than \({M\choose2}\) preassigned pairwise nonparallel real viewing axes. For a particular true atom list at most \({M\choose2}\) axes can be parallel to a site difference, the only way two transverse coordinates coincide. For each direction compute the rank of the \(M\)-by-\(M\) ruling Hankel matrix from the available moments; the largest rank equals \(r\). In fact a rectangular matrix of distinct exponent powers with \(M\ge r\) has full column rank, and merging or cancelling any repeated transverse exponent reduces the rank. Any maximizing axis therefore has all projections distinct. This is a finite deterministic procedure using jets at known directions under the source-count bound.

**What worked.** A complex sphere ruling retrieves both transverse coordinates by a single ordinary moment inversion, and the second chart direction retrieves longitudinal depth. Higher mixed derivatives handle even an exact collinearity along an arbitrarily preassigned observation axis.

**Where it stops.** An arbitrary physical far field need not have an atomic real quadrature. The finite jet reconstructs a source within the declared finite-source class and cannot by itself certify that an unrestricted input agrees with that source on the whole sphere. When the count bound is only a proposed model, the reconstructed transform can be checked against the full measured \(A\). The second measured angular combination is still used for the regular part of the real field and the nodal reconstruction.

## 3. Four-pole reconstruction and the sharp binomial example

The deterministic checker soft-atomic-jet-check.py synthesizes the ruling and mixed derivatives for four positive sources, solves the Hankel and depth systems, and compares the recovered positions and weights. The chosen depths include two separated by two full wavelengths with the same circular phase, and one transverse exponent is exactly zero. The largest coordinate discrepancy was \(5.70\times10^{-14}\) and the largest weight discrepancy was \(2.45\times10^{-15}\) in double precision. Independent exact integer sums verified vanishing of the first \(2M-1\) binomial depth moments and nonvanishing of the next moment for \(M=1,\ldots,8\). This tests the formulas on exact synthetic angular derivatives; it does not estimate derivatives from noisy far-field measurements.

## 4. The sharp fixed-axis jet also has a locally Lipschitz inverse

The injective jet map of Section 1 is an immersion at every distinct-site configuration with nonzero weights, including perfect axial alignment. Consider a variation of the \(P\le M\) positions and weights. At the given base configuration use the same \(J\) transverse groups as in Section 1. They are used only to collect terms of the derivative; the varying transverse coordinates may move as independent sites. Set
\[
 B_{gm}=\sum_{j\in g} b_j h_j^m,\quad Z_{gm}=\sum_{j\in g} b_j\,\dot z_j h_j^m,\quad
 W_{gm}=\sum_{j\in g} b_j\,\dot{\bar z}_j h_j^m .
\]
Here \(\dot B_{gm}=\sum_{j\in g}[\dot b_j h_j^m+m b_j h_j^{m-1}\dot h_j]\), with the second term omitted if \(m=0\), and \(\dot b_j=e^{-ikh_j}(\dot a_j-ik a_j\dot h_j)\).

For a nonzero variation there is a least \(m\) for which one of \(\dot B_{gm}, Z_{gm}, W_{gm}\) is nonzero. Indeed ordinary Vandermonde at the distinct depths forces each \(\dot z_j\) to vanish if all \(Z_{gm}=0\). With transverse coordinates fixed, the \(\dot B_{gm}\) are the moments of point-value and first-derivative evaluations at those depths, with coefficients \(\dot b_j,b_j\dot h_j\). Hermite interpolation at \(r\) distinct complex numbers makes those \(2r\) functionals independent on polynomials of degree at most \(2r-1\). Thus vanishing of all moments also forces \(\dot h_j,\dot b_j,\dot a_j\) to vanish.

At this least \(m\), differentiation of the ruling moment calculation of Section 1 gives
\[
 \partial_s^m\dot A(t,0)=(2ikt)^m
   \sum_g e^{-ikz_gt}\,[\dot B_{gm}-ik t Z_{gm}].
\]
In detail, the polynomial in depth from \(\partial_s^m\) has leading coefficient \((2ikt)^m\), independent of \(z_g,\bar z_g\). All lower terms and their transverse coefficient derivatives contribute only the lower \(\dot B,Z,W\), which vanish. The exponential derivative contributes the displayed \(Z_{gm}\) at the top degree. Interchanging \(t,s\) gives the same formula with \(\bar z_g,W_{gm}\) in place of \(z_g,Z_{gm}\). At least one of these two exponential polynomials is nonzero by its definition and independence of \(e^{\lambda_g t},t e^{\lambda_g t}\).

If \(m\le P-J\), the exponential polynomial after dividing out \(t^m\) has a nonzero Taylor coefficient of degree at most \(2J-1\), again by Hermite interpolation, now at the transverse exponents. The total order at which \(\dot A\) is detected is therefore at most \(2m+2J-1\le2P-1\). If \(m>P-J\), all transverse velocities have already vanished: each group has \(r_g\le P-J+1\) members, and its first \(r_g\) transverse moments were zero. The nonzero ruling sum has no degree-one exponential factors, so needs at most \(J-1\) further derivatives. Also \(m\le 2(P-J+1)-1\) by the Hermite bound on the axial moments within each group. The total degree is then at most \(2m+J-1\le4P-3J+1\le4P-2\). In both cases the fixed spherical jet through \(4M-2\) has nonzero differential on the given parameter variation.

Consequently on every compact class with a bounded source region, a positive lower bound on pairwise separation, and weights with absolute values bounded above and away from zero, the inverse from these fixed-axis jets is uniformly Lipschitz up to permutation of the sites. For a fixed count, the injective differential gives a local inverse with a bounded derivative by selecting a square nonsingular minor in the real output coordinates; separated sites allow locally consistent labels. A finite cover of the compact parameter set supplies uniform control for nearby pairs. For parameter pairs a fixed distance apart modulo permutations, compactness and the injectivity in Section 1 give a positive minimum output gap. If the counts vary in \(\{0,\ldots,M\}\), the resulting finitely many compact jet images for different counts are disjoint and have a positive mutual distance. These constants depend on the compact class, \(k\) and the jet norm; no uniform assertion is made as two sources merge or a weight tends to zero.

## 5. Explicit finite reconstruction at the single preassigned axis

The sharp injectivity bound from Section 1 can be realized by a sequence of univariate moment inversions even when multiple sites project onto the same \(z\), including groups with zero net coefficient along the initial ruling. The algorithm uses the known bound \(M\), not the group sizes or a viewing-direction selection.

Write \(B_{gv}=\sum_{j\in g}b_j h_j^v\). The exact chart identity
\[
 \omega(t,s)\cdot p=h+t z+\frac{s}{1+ts}(\bar z-2th-t^2z)
\]
makes the needed subtraction explicit. For \(m\ge1\) put
\[
 Q_m(t,z,\bar z,h)=m!\sum_{\ell=1}^m
 \frac{(-ik)^\ell}{\ell!}{m-1\choose\ell-1}(-t)^{m-\ell}
          (\bar z-2t h-t^2z)^\ell .
\]
This is the \(m\)-th \(s\) derivative at zero of the excess exponential after removing \(b_j e^{-ik z t}\). It is a polynomial in \(h\) with top coefficient \((2ikt)^m\). For \(m=0\) use \(Q_0=1\). Suppose the groups with some nonzero \(B_{gv}\) at \(v<m\) and all these lower moments are already known. From the Taylor series of \(\partial_s^m A(t,0)\) subtract
\[
 \sum_{\text{known }g}e^{-ik z_gt}\sum_{v<m}[h^v]Q_m(t,z_g,\bar z_g,h)\,B_{gv}.
\]
Every as-yet unidentified group has zero lower moments and contributes nothing to this subtraction. Divide by \((2ikt)^m\), by shifting Taylor coefficients at \(t=0\), to obtain the desired finite jet of
\[
 G_m(t)=\sum_g B_{gm}\,e^{-ikz_g t}.
\]
Obtaining the order-\(u\) coefficient in \(G_m\) uses total jet order \(2m+u\) of the original \(A\).

First take \(m=0,\ldots,M-1\). At each step all \(u\le2M-1\) are available, since \(2m+u\le4M-3\). By Hankel rank and Prony with upper bound \(M\) as in Section 2, recover every transverse exponent with \(B_{gm}\ne0\) and its weight \(B_{gm}\). A zero Hankel rank means \(G_m\equiv0\) within the promised class. Merge the lists of \(z_g\) across stages, using zero for moments from stages where that group did not appear. Every true group has appeared by the last stage, since its distinct-depth Vandermonde forbids vanishing of all its first \(\#g\) moments. The empty list gives the empty measure.

Let \(J\) be the number of groups found and \(r_{\max}=M-J+1\), an upper bound on every group size. If needed continue the same subtraction for \(M\le m\le2r_{\max}-1\). Now all transverse coordinates are known, so a single linear Vandermonde inversion using \(u=0,\ldots,J-1\) yields all \(B_{gm}\), including zeros. The largest required angular order is
\[
 2(2r_{\max}-1)+J-1=4M-3J+1\le4M-2 .
\]
Finally invert the depth sequence \((B_{g0},\ldots,B_{g,2r_{\max}-1})\) separately in each group, again by Hankel rank and Prony. Its distinct exponents are simply the real \(h_j\) and its coefficients are the nonzero \(b_j\). The resulting \(z_g,h_j,b_j\) give all positions and original \(a_j\) by the formulas in Section 2.

This fixed-axis procedure uses only finite algebra and polynomial roots after the jet is supplied. It can pass through an initially invisible group: for instance three positive masses \(1,2,1\) at depths \(0,\pi/k,2\pi/k\) with a common transverse site have coefficients \(1,-2,1\), so the group appears for the first time in \(G_2\). Omitting the mixed derivatives would discard it completely. Individual Prony stages contain rank decisions and need not themselves be stable when transverse sites merge; the complete jet's inverse on compact separated *spatial* sets has the Lipschitz bound of Section 4.

## 6. A finite angular stencil on compact source classes

On the compact separated source classes from Section 4 one may replace angular derivatives with finitely many actual real-angle observations. Let \(D=4M-2\). Fix any smooth real-analytic coordinate chart \(\kappa\) at the prescribed \(n\), \(\kappa(0)=n\), and consider the triangular set of directions
\[
 \omega_{ij}=\kappa(h i,h j),\qquad i,j\ge0,\quad i+j\le D.
\]
For all sufficiently small positive \(h\), the values \(A(\omega_{ij})\) uniquely determine all the atoms on that compact class, with a Lipschitz inverse for each such fixed \(h\). The stencil and its antipodal copy use at most \((D+1)(D+2)\) real observation directions of the one physical column \(F\). By decreasing \(h\) they can lie in any prescribed pair of antipodal open caps. This statement concerns actual angular values even though the proof uses a jet bound.

Indeed the triangular grid at scale one is unisolvent for bivariate polynomials of total degree at most \(D\). To see this, a vanishing polynomial on the grid restricts to zero on the entire first row by univariate interpolation. Divide out its horizontal coordinate factor defining that row, shift to the next row, and induct on degree. On the scaled grid interpolate \(A\circ\kappa\) and take the derivatives at the origin of the interpolated polynomial. Denote the resulting surrogate jet by \(J_h\). The linear stencil for a derivative of order \(r\) has coefficients bounded by a constant times \(h^{-r}\), by scaling from the fixed grid. Taylor's formula through order \(D\) then bounds its error by \(C h^{D+1-r}\), uniformly on bounded source-parameter neighborhoods. The same estimate holds after a first source-parameter differentiation, since the finite exponential formula and its spatial and parameter derivatives are uniformly bounded there. Thus \(J_h\) approaches the exact \(D\)-jet with \(O(h)\) error in both value and parameter derivative.

The local co-Lipschitz estimates from Section 4 survive sufficiently small \(C^1\) perturbations. For example choose a square output minor with invertible derivative on a local labeled parameter ball and shrink the ball so that its differential stays close to the center matrix. Integrating along segments gives a lower Lipschitz bound there for the corresponding \(J_h\) minor as well. Compactness supplies uniform choices for sufficiently nearby parameter pairs modulo permutation. The remaining pairs have a strict compact jet gap, preserved by the uniform value estimate. Therefore the approximate jet, and hence the actual raw sample list from which it is a fixed linear function, determine the complete source list. The admissible \(h\) depends on the source bounds and separation. The norm of derivative extraction from noisy raw values can grow as \(h^{-D}\), so decreasing \(h\) need not improve a noisy experiment.

The staged checker also reconstructs a four-site configuration in which three positive sites of weights \(1,2,1\) share the chosen axis and have both first group moments zero, while a fourth site has a distinct transverse projection. The complete fixed-axis algorithm gave \(2.27\times10^{-14}\) maximum error across site coordinates and weights.

## 7. Sharp improvement for real weights in a depth interval shorter than half a wavelength

Suppose the weights are real and all sites of the admissible class have \(h=n\cdot p\) in one fixed interval \(I\) of length strictly less than \(\pi/k\). Then a jet of order **\(2M-1\)** at this same arbitrarily preassigned direction \(n\) is sufficient, and sharp. This refinement uses shell_bifurcation's independent audit and its Chebyshev-space argument.

For \(s\ge1\) the real span of \(h^j\cos(kh),h^j\sin(kh)\), \(0\le j<s\), is the \(2s\)-dimensional solution space of \((D_h^2+k^2)^s u=0\). On \(I\) it is an extended Chebyshev space: every nonzero member has at most \(2s-1\) zeros counted with multiplicity. Indeed \(y(h)=\cos(k(h-\operatorname{mid}I))>0\), and
\[
 (D_h^2+k^2)u=y^{-1}D_h\big(y^2 D_h(u/y)\big).
\]
Composing this formula \(s\) times factors the operator into \(2s\) derivatives interspersed with strictly positive multipliers. Repeated Rolle with multiplicities shows that a member of its kernel with \(2s\) zeros vanishes: after \(2s-1\) differentiations the weighted function still has a zero and its last derivative is zero; working back through the positive factors gives identically zero at every stage. Thus evaluation or Hermite evaluation with any prescribed total of \(2s\) point conditions, using consecutive derivative orders at each node, is invertible. Fewer such conditions are independent by completing the node list.

For a group of \(r\) distinct depths with nonzero real coefficients \(a_j\), the first \(\lceil r/2\rceil\) complex moments \(\sum a_j e^{-ikh_j}h_j^m\) cannot all vanish. Their real and imaginary parts would annihilate a Chebyshev space of dimension at least \(r\) by a nonzero real combination of the \(r\) independent evaluations. In the proof of Section 1 this improves the least nonzero moment index to \(m\le\lfloor(P-J)/2\rfloor\). The detected spherical order is at most \(2m+J-1\le P-1\), hence at most \(2M-1\) for the difference of two positive or signed real \(M\)-atom models.

For sharpness put \(2M\) sites on a short line in the transverse \(e_1\) direction at common depth zero and uniformly spaced by \(\delta>0\). As in Section 1, the even and odd binomial weights give two positive \(M\)-atom alternatives. Their transform difference is \((1-e^{-ik\delta\,\omega\cdot e_1})^{2M-1}\). Since \(\omega\cdot e_1\) has a nonzero tangent derivative at \(n\), this has order exactly \(2M-1\). All sites can be taken arbitrarily close to each other. They can also be made positive-pole input lists for the physical matching construction by shrinking the configuration and giving both alternatives the same mass normalization. Their projected quadratures have the stated matching jets; the complete complex far fields are not asserted to have the same finite jets.

The order \(2M-1\) also detects every nonzero first parameter variation in the short-depth real-weight class. In Section 4, if all \(Z_{gm},W_{gm}\) vanish up to a given degree, the real and imaginary transverse velocities supply two independent **real** signed lists with weights \(a_j\Re\dot z_j\) and \(a_j\Im\dot z_j\) annihilating that moment space. Thus if the least index \(m>\lfloor(P-J)/2\rfloor\), every transverse velocity is zero. For the remaining amplitude and axial derivatives, \(\dot B_{gm}\) arises by testing \(h^m e^{-ikh}\) against a real combination of point values and first derivatives with coefficients \(\dot a_j\) and \(a_j\dot h_j\). For a group of size \(r\) the first \(r\) complex moments supply \(2r\) real functions, and the repeated-node Chebyshev interpolation above forces all these \(2r\) real coefficients to vanish if the moments are zero. Hence a nontrivial variation in this case has \(m\le P-J\) and some derivative by order \(2m+J-1\le2P-2\). In the alternate case \(m\le\lfloor(P-J)/2\rfloor\), the degree-one transverse exponential-polynomial test of Section 4 detects it by \(2m+2J-1\le P+J-1\le2P-1\). Thus the compact-class Lipschitz conclusion and the finite real-angle stencil of Section 6 apply also with \(D=2M-1\) under the depth and real-weight hypotheses.

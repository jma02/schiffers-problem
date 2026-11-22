# Finite-displacement costs for two sound-soft solids in every dimension

Fix the exact full far field \(F\) of one traveling plane wave, \(k>0\), incident direction \(d\), in \(\mathbb R^n,\ n\ge2\). Write \(U=u+iv\) and use the convention \(U^s=r^{-(n-1)/2}e^{ikr}(F+O(1/r))\). Define the real two-form \(B=du\wedge dv\), with norm squared \(\sum_{i<j}B_{ij}^2\). Define
\[
 T=k^3\int_{S^{n-1}}(\theta\theta^t-dd^t)|F|^2\,d\theta,\qquad L=\|T\|_*=2|\lambda_{\min}(T)|>0 .
\]
The nuclear norm is the sum of the absolute eigenvalues. The flux proof shows \(T\) has one negative and \(n-1\) positive eigenvalues. [Measured momentum tensor](plane-wave-wall-momentum-tensors.md) · [Planar hard-shell predecessor](hard-shell-jacobian-budget.md) · [Independent endpoint proof and rank-one hard extension](all-dimensional-wall-jacobian-debit.md)

## 1. The cost of an entire soft wall

On a soft wall, \(B=0\). If \(q=\partial_\nu U\) and \(J=\Im(\bar q\nabla_\Gamma q)\), where \(\nu\) points from the solid to the fluid, direct differentiation gives \(\partial_\nu B=\nu^\flat\wedge J^\flat\). Tangential Hessian components of the two quadratures enter here only through the tangential derivatives of their conormals. The tensor identity is \(T=\int_{\partial D}\operatorname{sym}(\nu\otimes J)\). The symmetric matrix in the integral has eigenvalues \(\pm|J|/2\) and zeros, so each generator satisfies
\[
                  \int_{\partial D} |\partial_\nu B|\ge L .
\]
One may instead use the lower-dimensional real field \(Y=\iota_eB\), contracting with a unit negative eigenvector \(e\) of \(T\). The endpoint again costs \(L\), since \(|\iota_e(\nu^\flat\wedge J^\flat)|\ge2|(e\cdot\nu)(e\cdot J)|\). This is the inequality \(\sqrt{\alpha^2+\beta^2}\ge2|\alpha\beta|\) for \(\alpha^2+\beta^2\le1\). For a soft wall the inequalities are strict. On an open patch around a support point with \(\nu=e\) the angular inequality is strict wherever \(J\ne0\), and \(J\) cannot vanish on an open patch: a real quadrature would have zero Cauchy data there. The summed tensor uses all boundary components of the same solid.

At a \(C^2\) native wall these formulas can be read by approximation. On smooth \(C^2\)-converging domains the physical solutions converge locally in \(C^1\) up to the wall with uniform \(W^{2,p}\) bounds for each finite \(p\), from the homogeneous Dirichlet problem on uniformly \(C^{1,1}\) charts. The Cartesian components of \(B\) themselves have zero Dirichlet values and \(\Delta B=-2k^2B+2\sum_j d(\partial_j u)\wedge d(\partial_j v)\), bounded in \(L^p\) by the \(W^{2,2p}\) estimates. The same boundary estimates yield uniform \(W^{2,p}\) for \(B\) and convergence of its first derivatives, so the non-strict lower bounds pass. For strictness and the local conormal quotient argument see the independent endpoint proof.

## 2. Vector Kato inequality in the actual discrepancy fluids

For \(Y=B\) or \(\iota_eB\), write \(b=|Y|\) and \(\widehat Y=Y/b\) where \(b>0\). On this set,
\[
 -\Delta b=-\widehat Y\cdot\Delta Y-b|\nabla\widehat Y|^2,\qquad
 Q_Y=[-\widehat Y\cdot\Delta Y-b|\nabla\widehat Y|^2]_+ .
\]
Set \(Q_Y=0\) where \(b=0\); always \(0\le Q_Y\le|\Delta Y|\). For a bounded open region \(\Omega\) with \(b\) continuous and zero on the whole boundary, extend \(b|_\Omega\) by zero. Then \(\Delta\widetilde b+1_\Omega Q_Y\) is a nonnegative measure. Indeed \((b-\epsilon)_+\) has compact support in \(\Omega\) and the convex truncation inequality gives \(\Delta(b-\epsilon)_+\ge-1_{\{b>\epsilon\}}Q_Y\) on all space. Passing to zero proves the assertion even on an irregular boundary. Its total mass is \(\int_\Omega Q_Y\) by testing with a cutoff equal to one on the closure. On every smooth boundary patch with a one-sided \(C^1\) field, its boundary part equals \(|\partial_\nu Y|\,dS\) wherever the derivative is nonzero. This follows by integrating across a thin collar, since \(b=t|\partial_\nu Y|+o(t)\) at inward distance \(t\); where the derivative is zero there is no charge to count.

For \(N\ge2\) strictly nested solid generators, suppose the physical field of the innermost extends all the way to the outermost through the actual fluid and has the other walls' Cauchy traces. In particular this is automatic for nested connected soft solids with connected exterior and disjoint successive walls: continuation identifies the fields on the exterior of each smaller/larger pair's union. Apply the measure estimate on each successive shell \(\Omega_j\). The two endpoints of every gap each cost at least \(L\), so
\[
 2L(N-1)\le\int_{\cup_j\Omega_j} Q_Y
 \le \int_{\cup_j\Omega_j}|\Delta Y|
 \le \int_{\cup_j\Omega_j}(2k^2|B|+|D^2U|^2).
\]
For a known smooth bounding collar \(A\), use \(\int_A Q_Y\) if its single-valued continuation agrees with the physical field on a putative shell contained there. The sharper endpoint measured on a known outer wall is \(\int_{\partial D}|\partial_\nu Y|\) itself. Taking the positive part is essential for using a containing test region of unknown occupied volume.

Here is the extension to unordered obstacles. Set \(E_i=\mathbb R^n\setminus\bar D_i\), let \(G\) be the unbounded component of \(E_1\cap E_2\), and put \(\Omega_i=E_i\setminus\overline G\). Use the native field \(U_i\) on each such bounded region. The two fields agree on \(G\). The trace of \(B_i\) vanishes everywhere on \(\partial\Omega_i\), by the native soft condition or by approach from \(G\) to the other soft wall in \(E_i\). Each wall point in \(\partial D_i\setminus\partial D_j\) has a small smooth-sided chart. If its exterior half belongs locally to \(G\), it is a regular boundary of \(\Omega_j\) and the exterior derivative from \(G\) agrees across that wall with the smoothly defined field of obstacle \(j\). Otherwise it is a regular boundary of \(\Omega_i\) on its native fluid side. This covers hidden wall portions lying inside the other solid as well. Distinct patches contributing to the same measure have disjoint area up to the excluded intersections. Thus
\[
 \sum_i\int_{\Omega_i} Q_{Y_i}
 \ \ge\ \sum_{i=1}^2 \int_{\partial D_i\setminus\partial D_j}|\partial_\nu Y_i|\,dS,\qquad j=3-i .
\]
If the common wall set has zero surface area, the right side is at least \(2L\), without any nesting, convexity, joint-exterior connectivity, or angle-of-intersection assumption. This includes distinct connected real analytic boundaries, since a positive-area intersection of two connected embedded analytic hypersurfaces forces their equality by analytic continuation. For partially shared wall components the displayed integral specifies precisely what was counted.

**What worked.** A zero boundary value for the whole exterior product converts a far-field momentum moment into a cost in the actual discrepancy volume. Zero-extension of a convex truncation avoids any boundary-smoothness assumption on the joint exterior. **What remains.** A large enough budget is only a necessary condition. Computing a shell budget from exterior data requires a compatible measured continuation through the proposed test region. General hard walls in dimension at least three can carry two linearly independent tangential gradients.

## 3. An estimate at each individual point of a known exterior wall

Consider a smooth guard \(A\) with outer boundary \(\Gamma=\partial D\), and an unknown shell \(\Omega\subset A\) reaching \(\Gamma\). Suppose the same measured branch supplies \(Y\) on \(A\). Let \(w\) solve \(-\Delta w=Q_Y\) in \(A\) with zero Dirichlet values on its boundary. It is nonnegative. Since \(\widetilde b\) is a subsolution and vanishes on \(\partial A\), the comparison principle gives \(0\le\widetilde b\le w\). The inward derivative at each regular point \(p\in\Gamma\) then implies
\[
 |\partial_\nu Y(p)|\le \partial_{\rm in}w(p)
      =\int_A P_A(y,p)Q_Y(y)\,dy ,
\]
where \(P_A\) is the Laplace Poisson kernel. The derivative on the left is the magnitude along either orientation. Any one strict violation excludes every rival consistent with this guard. This admits nonuniform cavities and locally weak forcing near a high-current point of the known wall. With only \(L^p\) regularity use \(p>n\) for the source and the continuous normal derivative of its Dirichlet solution.

## 4. A physical three-dimensional sphere check

The sphere experiment uses the actual partial waves for Dirichlet incidence, computing the far matrix and the annular source independently. For \(U=U(r,\theta)\), \(B=\beta e_r^\flat\wedge e_\theta^\flat\); on \(\{\beta\ne0\}\) the orientation term is \(|\beta|/(r\sin\theta)^2\). Radial derivatives use the spherical Bessel equation and the angular derivatives use the Legendre equation. All rows have \(k=1\). Ratios below compare the whole annular integral to \(2L\). [Reproducible experiment](soft-shell-two-form-sphere.py)

| Outer \(a\), inner \(b\) | Hessian upper bound | \(|\Delta B|\) | Positive signed bound before orientation | \(Q_B\) |
|---|---:|---:|---:|---:|
| 1, 0.9 | 1.91635 | 1.39790 | 0 | 0 |
| 2, 1.5 | 7.06315 | 5.36613 | 0 | 0 |
| \(\pi\), 2.8 | 1.40494 | 0.88509 | 0 | 0 |
| 4, 3.5 | 1.91134 | 1.03918 | 0 | 0 |
| 6, 5.5 | 1.23672 | 0.46543 | 0.00319 | 0.00136 |

**What worked.** The signed test can exclude shells whose unsigned Hessian budget is much larger than the required cost. At \(a=6,b=5.5\) accounting for the variation of two-form direction further reduced the positive signed integral. The computation compares angular orders 23 and 32 and two quadrature rules. **What failed.** Direct quadrature in \(\cos\theta\) converged more slowly on terms with \(\sin\theta\) at the poles. Polar-angle quadrature resolved the difference. A zero in the table means the sampled positive part vanished. The values are numerical, and the general inequalities are proved independently.

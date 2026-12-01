# An exact weak multiplier test for a local interaction on the nodal interface

At the first possible simple filled threshold, positivity of the companion's measured local work against **every nonnegative smooth multiplier** is sufficient to realize a passive local screen. The test allows rough conormal jumps, unbounded surface coefficients and hard Dirichlet subsets. With one hidden nodal cell, a single violating multiplier can reject every choice of its unobservable eigenfunction coefficient. A screen passing the test has a unique outgoing solution, including inside the hidden region. This characterizes the relaxed interface problem; realizing the same column by an ordinary strictly buried smooth solid remains open.

## A local representation for two Sobolev phases

Let \(L=-\Delta-t\), \(t>0\), and let \(u_1,u_2\) be real \(H^1_{\rm loc}(\mathbb R^n)\) fields, \(n\ge2\). Suppose \(q_i=-Lu_i\) are compactly supported \(H^{-1}\) distributions on an allowed compact set \(S\) of zero volume. A passive local interaction on \(S\) means a nonnegative penalty \(\int |\tilde v|^2\,dm\), allowing an additional hard condition \(\tilde v=0\) quasi-everywhere on a subset of \(S\). Tildes denote quasi-continuous Sobolev representatives. Measures in such forms ignore sets of zero \(H^1\)-capacity. The field is required to have finite local penalty and to satisfy \(q_i(v)=\int\tilde u_i\tilde v\,dm\) on all compactly supported admissible tests. This is the usual weak form of \((L+m)u_i=0\), with reactions on the hard set absorbed by its zero test trace. [Capacitary Dirichlet relaxation](https://archive.numdam.org/item/ASNSP_1987_4_14_3_423_0/) · [Perforated-domain approximation](https://arxiv.org/abs/funct-an/9303004)

**Criterion.** A single passive local interaction realizes both fields if and only if for every \(\eta\in C_c^\infty(\mathbb R^n)\), \(\eta\ge0\), and \(c\in\mathbb R^2\),
\[
                     q_c(\eta u_c)\ \ge\ 0,\qquad
             u_c=c_1u_1+c_2u_2,\quad q_c=c_1q_1+c_2q_2.           \tag{1}
\]
Rational \(c\) suffice by continuity. Each quantity in (1) is the distributional observation
\[
 q_c(\eta u_c)
    =\tfrac12\int u_c^2\Delta\eta-\int\eta(|\nabla u_c|^2-tu_c^2).
\]
In particular no product of a general \(H^{-1}\) distribution with a pointwise trace is required to perform the test. Necessity follows by taking the admissible test \(\eta u_c\) in the local form. We prove sufficiency below.

Put \(\rho^2=u_1^2+u_2^2\). The nonnegative distribution
\(\lambda(\eta)=\sum_i q_i(\eta u_i)\) is a finite positive measure on \(S\). Under (1) it ignores polar sets and gives zero mass to \(\{\tilde\rho=0\}\). One realizing interaction has
\[
       dm=\mathbf1_{\{\tilde\rho>0\}}\tilde\rho^{-2}\,d\lambda ,
       \qquad D=S\cap\{\tilde\rho=0\}\quad\text{as the hard set}.   \tag{2}
\]
Any realizing penalty agrees with (2) on \(\{\tilde\rho>0\}\) in the sense of measures. On the common zero set (2) chooses the full hard condition, which can be stronger than needed. To retain a certified free open patch require both sources to vanish there, and use \(S=\operatorname{supp}q_1\cup\operatorname{supp}q_2\) in (2).

### Why the directional tests give a common positive measure

Write \(M_{ij}(\eta)=q_i(\eta u_j)\) and \(A=(M+M^{\mathsf T})/2\). By polarization, (1) makes \(A\) a symmetric positive matrix of finite measures, with \(\lambda=\operatorname{tr}A\). Each entry is dominated in variation by \(\lambda\). The diagonal identities imply \((\Delta+2t)u_i^2\ge0\). The lift \(e^{\sqrt{2t}\,s}u_i(x)^2\) is distributionally subharmonic in \((x,s)\). The ball mean inequality applied to mollifications bounds \(u_i\) locally from its local \(L^2\) norm. Thus local boundedness follows from (1).

Each positive \(A_{ii}\) ignores polar sets. For a compact polar set take compactly supported smooth cutoffs \(0\le\eta_j\le1\) equal to one near that set with \(\|\eta_j\|_{H^1}\to0\). Along an almost-everywhere convergent subsequence, \(\eta_j u_i\to0\) strongly in \(H^1\), using boundedness of \(u_i\) and dominated convergence against \(|\nabla u_i|^2\). Inner regularity gives the claim for Borel polar sets. The identities for the measures \(A_{ij}\) extend to bounded compactly supported \(H^1\) multipliers, evaluated quasi-continuously: mollify with a common sup bound, take strong \(H^1\) convergence and a quasi-everywhere convergent subsequence, and pass to both sides. Moreover \(A_{ii}(\{\tilde u_i=0\})=0\). Use a smooth cutoff of \(u_i/\epsilon\) equal to one at zero and supported in \([-1,1]\), times a spatial cutoff equal to one near \(S\). The product of this multiplier with \(u_i\) tends to zero in \(H^1\). Its gradient is bounded by a constant times \(|\nabla u_i|\) on \(\{|u_i|\le\epsilon\}\), and \(\nabla u_i=0\) almost everywhere on \(\{u_i=0\}\). In particular \(\lambda(\{\tilde\rho=0\})=0\).

The antisymmetric part has not been assumed to be a measure. For each smooth compactly supported \(\eta\), expansion of the definitions gives
\[
 M_{ij}\!\left(\frac{\eta\rho^2}{\rho^2+\epsilon}\right)
   =2\sum_l A_{il}\!\left(\frac{\eta u_j u_l}{\rho^2+\epsilon}\right)
       -\sum_l A_{ll}\!\left(\frac{\eta u_i u_j}{\rho^2+\epsilon}\right).
\]
The bounded \(H^1\) multipliers on the right are admissible in the preceding measure identities. On the left the product \(\eta u_j\epsilon/(\rho^2+\epsilon)\) tends to zero strongly in \(H^1\). Its differentiated denominator term is controlled by \(2|\eta||\nabla\rho|\), and the remaining gradient term tends to zero since \(\nabla u_j=0\) almost everywhere on the common zero set. Letting \(\epsilon\downarrow0\) proves all the \(M_{ij}\) are measures absolutely continuous with respect to \(\lambda\). Their identities now extend to bounded \(H^1\) multipliers by the same approximation. Product commutation gives \(\tilde u_l M_{ij}=\tilde u_j M_{il}\). Consequently the matrix of densities of \(M\) has the form \(a\tilde u^{\mathsf T}\) at \(\lambda\)-almost every point. Its symmetric part is positive. The product \((c\cdot a)(c\cdot\tilde u)\) can be nonnegative for every \(c\) only when \(a\) is a nonnegative multiple of \(\tilde u\). Taking the trace fixes that multiple. We obtain
\[
                 M_{ij}=\frac{\tilde u_i\tilde u_j}{\tilde\rho^2}
                           \,d\lambda .                              \tag{3}
\]
Thus even the local symmetry \(M_{12}=M_{21}\), equivalently zero distributional divergence of the phase current, follows from the scalar tests (1).

### Why all admissible tests satisfy the field equations

The form (2) is closed in the energy-plus-mass norm. Strong Sobolev convergence has a quasi-everywhere convergent subsequence, which preserves both its hard condition and the weighted \(L^2\) limit. Its domain is dense in volume \(L^2\), since smooth tests away from \(S\) are dense there. The fields themselves satisfy the hard condition and \(\int_S|\tilde u_i|^2\,dm\le\lambda(S)\).

Set \(s(x)=\min(1,\operatorname{dist}(x,S))\), \(g=(\rho^2+s^2)^{1/2}\). First use a bounded compactly supported admissible \(w\) with \(|\tilde w|\le C\tilde g\) quasi-everywhere. Then \(w_\epsilon=w g^2/(g^2+\epsilon)\to w\) strongly in \(H^1\). Indeed the differentiated denominator term is controlled by \(2C|\nabla g|\) and tends to zero almost everywhere; \(w\) and its gradient vanish almost everywhere on \(\{g=0\}\). Express \(w_\epsilon\) as the sum of \(u_j[w u_j/(g^2+\epsilon)]\) and \(s[w s/(g^2+\epsilon)]\). The latter term vanishes quasi-everywhere on \(S\), so \(q_i\) annihilates it by the zero-extension characterization of \(H^1_0(\mathbb R^n\setminus S)\). Apply (3) to the other terms. Since \(s=0\) on \(S\), their sum gives
\[
                 q_i(w_\epsilon)
                       =\int\frac{\tilde w\tilde u_i}{\tilde\rho^2+\epsilon}
                                \,d\lambda
                 \ \longrightarrow\ \int\tilde w\tilde u_i\,dm .
\]
The integrable majorant \(|\tilde w|/\tilde\rho\) follows from Cauchy–Schwarz and finite mass of \(\lambda\).

Those \(w\) are dense among compactly supported form tests in \(H^1+L^2(m)\), using the corresponding sum of norms. First truncate a test \(v\) to be bounded and then truncate away its values of magnitude at most \(\delta\), writing \(v_\delta=\operatorname{sgn}(v)(|v|-\delta)_+\). Both truncations converge in the two norms as their cutoffs are removed. Outside open sets of arbitrarily small capacity, \(\tilde v,\tilde g\) are continuous on a fixed compact set containing the support, and the exceptional polar set of the hard condition can be included in those opens. On the remaining compact portion where \(|\tilde v|\ge\delta\), \(\tilde g\) has a strictly positive minimum. Multiply \(v_\delta\) by one minus a capacitary cutoff, valued between zero and one and equal to one quasi-everywhere on the exceptional open. The resulting function is bounded by a constant times \(\tilde g\). Choosing cutoffs with norms tending to zero gives convergence to \(v_\delta\) in \(H^1\) by boundedness of \(v_\delta\) and, along a quasi-everywhere convergent subsequence, in \(L^2(m)\) by domination by \(|v|\). This proves density and completes the sufficiency proof.

## The first-threshold test, including a hidden cell

Let a connected smooth host \(B\) have \(\lambda_2(B)<t=\lambda_3(B)<\lambda_4(B)\), and take the possibly deficient single incident plane at \(k=\sqrt t\). Its extended real phase \(f\) is entire and has two nodal cells in \(B\). Let \(S\) be the compact closure of the internal nodal interface. Suppose the exterior companion has a global \(H^1_{\rm loc}\) lift \(b\) that is free on the two cells, has zero outer trace and the required measured continuation at the outer wall, with \(q=-Lb\in H^{-1}\) supported on \(S\). These are separate, data-dependent requirements. For putative accumulating strictly buried matches such lifts and their possible differences are specified by the [radiating source test](92-first-pair.md).

Because \(f\) is free and vanishes on \(S\), \(q(\eta f)=0\) and the full two-phase test reduces exactly to \(q(\eta b)\ge0\) for all smooth \(\eta\ge0\). The work uses the global glued fields. Equivalently the interior integral can be used, since the exterior free phase has zero trace on \(\partial B\) and contributes zero to \(Q(b,\eta b)\). Formula (2) then gives the local screen, including reactions at a hard subset. The earlier [smooth face test](../exterior-cauchy-data-for-a-passive-nodal-screen.md) evaluated the same sign by ordinary jumps. Here neither piecewise \(H^2\) regularity nor surface-measure conormals are needed.

If one cell \(C\) is hidden, choose \(w=\pm f\mathbf1_C\ge0\), extended by zero globally. All possible lifts are \(b_a=b_0+a w\), with any fixed reference lift \(b_0\). Define
\[
 \tau=-Lw,\qquad \nu(\eta)=\tau(\eta b_0),\qquad
 \lambda_0(\eta)=(-Lb_0)(\eta b_0).
\]
Here \(\tau\) is a positive finite \(H^{-1}\) measure carried by \(S\). To see positivity, use \(\eta\min(w/\epsilon,1)\) as a Dirichlet test for the ground-state equation in \(C\) for smooth \(\eta\ge0\); passing to the limit gives \(-Q(w,\eta)\ge0\). Support in \(S\) also follows from the hidden-cell kernel in [92](92-first-pair.md). Thus \(\nu=\tilde b_0\,d\tau\) is a finite signed measure even before the passivity test, since a positive \(H^{-1}\) measure integrates the absolute value of a compactly cut-off \(H^1\) function. We have \(\nu(1)=0\) from \(Q(w,b_0)=Q(b_0,w)=0\), since \(w=0\) quasi-everywhere on \(S\). In integrals against compactly supported distributions the notation \(1\) denotes any smooth cutoff equal to one near their supports.

The measure \(\nu\) is nonzero. At every regular interior interface patch \(\tau=|\nabla f|\,dS\) by Green's formula. If \(\nu=0\), the Sobolev trace of \(b_0\) would vanish on each such patch, hence quasi-everywhere there. The remaining interior critical nodal set is locally stratified in codimension at least two and is polar. With its zero outer trace, the restriction of \(b_0\) to the visible cell would be in its zero-trace Dirichlet space. Since \(t\) is the cell's simple ground energy it would be proportional to \(f\) there, contradicting the measured independent germs on a free collar. Consequently \(\nu\) has both signs. Neither \(\nu\) nor the trace of \(b_0\) on \(S\) depends on the choice of lift.

The defect for lift \(a\) is \(\lambda_a=\lambda_0+a\nu\). Indeed all terms tested against \(\eta w\) vanish, since \(w=0\) quasi-everywhere on the common source support. Hence a local passive model exists for **some** lift if and only if
\[
         \lambda_0(\eta)\ge0
       \quad\hbox{for every }0\le\eta\in C_c^\infty(\mathbb R^n)
                                     \hbox{ with }\nu(\eta)=0.         \tag{4}
\]
Necessity is immediate. For sufficiency take smooth nonnegative tests of positive and negative \(\nu\)-mass, both of which exist. A positive combination with cancelling \(\nu\)-mass shows that each lower bound \(-\lambda_0(\eta)/\nu(\eta)\) from a positive-mass test lies below each upper bound from a negative-mass test. Fixed tests of opposite signs ensure the interval has finite admissible points. Any \(a\) in this closed interval makes \(\lambda_a\) a positive distribution. The representation theorem applies. Restrictions on the source vanishing on additional independently certified free patches must also be imposed on the selected lift.

This also yields a scalar quantitative rejection test. Unless \(\lambda_0\) is a finite signed measure, no choice of \(a\) can work. Otherwise put \(E=\lambda_0(1)\). Then (4) is equivalent to
\[
                  \min_{a\in\mathbb R}
                  \|\lambda_0+a\nu\|_{\rm TV}=E .                    \tag{5}
\]
The minimum exists by coercivity since \(\nu\ne0\). Every candidate measure in (5) has total mass \(E\), and excess over \(E\) is twice its negative-part mass. Both sides are invariant under changing the reference lift. In the decomposition \(\lambda_0=\lambda_s+p|\nu|\), \(\lambda_s\perp|\nu|\), a minimizing \(a\) is any median of \(-p\,d\nu/d|\nu|\) for \(|\nu|\). Thus a strictly positive excess in (5), or a single violating multiplier in (4), rules out accumulation of exact strictly buried smooth matches. The quantifier is a neighborhood of this fixed host's threshold frequency and direction, as in the [two-cell compactness result](../two-and-three-nodal-domains-at-the-exceptional-direction.md).

Finally, every accepted local model has \(\lambda_1<t=\lambda_2=\lambda_3<\lambda_4\) in its filled Dirichlet restriction. The min–max lower bound on \(\lambda_4\) comes from the ordinary fourth eigenvalue, and \(f,b_a\) are two independent states at \(t\). If \(t\) were the ground energy, the positive part of \(b_a-c f\) would be a ground eigenfunction whenever nonzero, by the positive and negative energy decompositions in a local capacitary form. On a visible cell \(b_a/f\) takes at least two values by independence and analyticity. Choosing \(c\) between them gives a positive part zero on an open patch but positive on another. It would have to solve free Helmholtz throughout that cell, a contradiction. The threshold eigenspace is therefore exactly \(\operatorname{span}\{f,b_a\}\). For any homogeneous outgoing solution, the real surface form gives zero radiated flux. Rellich gives zero exterior, hence zero on a free inner collar at a regular outer-wall point. Its interior restriction belongs to that two-dimensional eigenspace and no nonzero member vanishes on the collar. This proves uniqueness throughout the fluid and the possibly hidden cell.

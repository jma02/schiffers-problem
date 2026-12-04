# Leading spectral splitting for separated shrinking pocket openings

Let \(O\subset\Omega_j\) be the fixed smooth planar pocket and vanishing-area enlargement of the [multi-opening audit](multi-opening-spectral-audit.md). Assume a fixed finite number of gates, each confined to a parent interval \(I_l\) of arclength at most \(2Ah_l\), with a free crossing ball of radius \(bh_l\). Their centers \(p_{l,j}\) have **distinct limits**, and \(h=\max_lh_l\to0\). No convergence of the rescaled gate profiles is assumed. This result resolves some doublets whose two shifts are both of order \(h^2\), where a two-sided comparison by singular values alone does not prove a gap.

Fix a pocket eigenvalue \(\lambda\) of multiplicity \(M\). In a fixed orthonormal real basis of its eigenspace \(E\), let \(q(p)\in\mathbb R^M\) be the vector of conormals. The downward shifts of its enlarged-shell eigenvalue cluster are the ordered eigenvalues of
\[
       H_j=\sum_l a_{l,j}q(p_{l,j})q(p_{l,j})^T+o(h^2),
       \qquad   c h_l^2\le a_{l,j}\le C h_l^2 .                     \tag{1}
\]
The remainder is in operator norm on the fixed \(M\)-dimensional space. The coefficients have the variational formula below and need not converge after division by \(h_l^2\). If first conormal values do not produce a spectral gap of order \(h^2\), smaller branches can still be estimated with the separate full-jet argument.

## The compliance between different gates tends to zero

Use the positive inner product \(a_+(u,v)=\int_{\Omega_j}(\nabla u\cdot\nabla v+uv)\) on \(H_0^1(\Omega_j)\). Write \(L_l(v)=h_l^{-1}\int_{I_l}\operatorname{Tr}_{\partial O} v\,ds\) and let \(V_l\) be its \(a_+\)-Riesz representative. On the retained portions of the old wall the trace is zero, so this formula does not assign artificial flux to them. The localized trace inequality in the linked audit gives \(\|V_l\|_{a_+}\le C\); a nonnegative fixed-scale bump inside the crossing disk with nonzero wall average gives \(\|V_l\|_{a_+}\ge c>0\). These constants depend on \(A,b,O\), uniformly for the finite set of gates and all small widths.

After zero extension, each \(V_l\to0\) strongly in \(L^2\). In fact energy is bounded in a common box and any strong \(L^2\) limit is in \(H_0^1(O)\) by vanishing volume of the enlargement, the uniform planar \(L^4\) bound, and smoothness of \(O\). For each test compactly supported inside \(O\), the trace functional vanishes exactly. The limit therefore has zero \(a_+\) pairing against every test in \(H_0^1(O)\) by density, so it is zero.

For distinct \(l,m\) choose a fixed smooth cutoff \(\chi=1\) near the limit center of \(m\), supported away from that of \(l\). Testing the Riesz equation of \(V_l\) with \(\chi^2 V_l\) yields \(\|\chi V_l\|_{a_+}^2=\int |\nabla\chi|^2|V_l|^2=o(1)\). Consequently
\[
         a_+(V_l,V_m)=L_m(V_l)=L_m(\chi V_l)=o(1),\qquad l\ne m .  \tag{2}
\]
This uses localization of the positive-energy Riesz representatives, not geometric disjointness or small interaction of the free fluid appendages themselves. The number and macroscopic separation assumptions make the error common over the gate pairs.

## Recovering the signed cluster shift from the positive representatives

For \(u\in E\), extended by zero, define \(r_u\) by \(a_+(r_u,v)=Q_\lambda(u,v)\), where \(Q_\lambda(u,v)=\int(\nabla u\cdot\nabla v-\lambda uv)\). Taylor at the gate centers and the localized trace inequality give
\[
        r_u=\sum_l h_l q_u(p_{l,j})V_l+O_{H^1}(h^2\|u\|_2),
        \qquad \|r_u\|_{L^2}=o(h)\|u\|_2.                          \tag{3}
\]
Indeed the integrated residual after replacing \(q_u\) by its value at \(p_{l,j}\) costs \(O(h_l^2)\|u\|_2\|v\|_{H^1}\) per gate, and the number is fixed. Equations (2) and (3) give
\[
 a_+(r_u,r_v)=\sum_l h_l^2\|V_l\|_{a_+}^2q_u(p_{l,j})q_v(p_{l,j})
                         +o(h^2)\|u\|_2\|v\|_2.                    \tag{4}
\]

Let \(P_j\) be the enlarged-shell spectral projection onto the fixed isolated interval about \(\lambda\). The elementary pocket compactness proves convergence of eigenvalues and that the interval eventually contains exactly \(M\) of them. In a shell eigenbasis, for an eigenvalue \(\mu\) the coefficients satisfy \((r_u)_\mu=(\mu-\lambda)u_\mu/(1+\mu)\). Away from the interval, \((1+\mu)/|\mu-\lambda|\) is bounded uniformly. Thus the form \(Q_\lambda((1-P_j)u,(1-P_j)v)\) differs from \(a_+((1-P_j)r_u,(1-P_j)r_v)\) by \(o(h^2)\|u\|_2\|v\|_2\): in the \(r\)-coefficients the difference multiplier is \((1+\lambda)(1+\mu)/(\mu-\lambda)\), uniformly bounded, and (3) supplies the small \(L^2\) norm. The omitted term \(a_+(P_jr_u,P_jr_v)\) also has this size since the interval is bounded. As \(Q_\lambda(u,v)=0\) on the fixed pocket eigenspace, spectral orthogonality now yields
\[
             -Q_\lambda(P_ju,P_jv)=a_+(r_u,r_v)+o(h^2)\|u\|_2\|v\|_2.
\]
The \(L^2\) Gram matrix of the projected pocket basis tends to the identity. More precisely the off-cluster coefficient formula and (3) give \(\|(1-P_j)u\|_2=o(h)\|u\|_2\). The projections of that basis span the cluster. Conjugation by the inverse square root of their Gram matrix consequently preserves (4) up to \(o(h^2)\). This proves (1) with \(a_{l,j}=h_l^2\|V_l\|_{a_+}^2\).

## Any two disk gates apart from explicit orthogonal phases

For a disk pocket of radius \(R\), each doublet of angular order \(n\ge1\) has \(q(\theta)=d_{n,\lambda}(\cos n\theta,\sin n\theta)^T\) in an orthonormal basis, with \(d_{n,\lambda}\ne0\). For exactly two gates at limiting angles \(\theta_1,\theta_2\) let \(\delta=\theta_2-\theta_1\). Their leading two-rank-one matrix in (1), up to the common positive factor, has eigenvalue gap
\[
              \sqrt{(a_1-a_2)^2+4a_1 a_2\cos^2(n(\theta_{1,j}-\theta_{2,j}))}
               \ \ge\ |\cos(n(\theta_{1,j}-\theta_{2,j}))|(a_1+a_2).
\]
Consequently **\(\cos(n\delta)\ne0\) forces a split of at least \(c h^2\)** for every pair of widths, all allowable mouth shapes, and arbitrary external attachments of vanishing area. The only angular separations omitted for this order are \(\delta=(2r+1)\pi/(2n)\) modulo \(2\pi\). Even at those angles a comparable-scale imbalance \(|a_1-a_2|\ge c h^2\) still suffices. Conversely (1) does not show equality when equal strengths cancel the leading gap. The earlier all-orders antipodal condition is one admissible configuration, and the new condition allows a fixed nonzero angular mismatch. In any bounded frequency band only finitely many \(n\) occur. Avoiding their finite union of disallowed separations gives simple enlarged-shell spectrum on the whole band and thus excludes an equal-data buried rival using any one incidence. Radial disk modes are simple and remain isolated. Positive \(ch^2\) gaps persist under a common ambient bi-Lipschitz distortion \(1+o(h^2)\).

For more gates the leading gap of a disk doublet, after division by \(d_{n,\lambda}^2\), is \(\big|\sum_l a_{l,j}e^{2in\theta_{l,j}}\big|\). A sufficient condition independent of the unknown strengths is that the finitely many limiting doubled angles lie in a fixed open semicircle. Projection onto its inward midpoint direction gives the lower bound by \(c\sum_l a_{l,j}\). For a nonround pocket with a doublet, exactly the same two-vector test holds with the two real conormal vectors in the chosen real orthonormal basis. If both marked limit vectors are nonzero and their dot product is nonzero, all width ratios produce a \(ch^2\) gap. These conditions and the dot product are basis invariant. No sign condition on the choice of conormal normal is necessary.

**What worked.** The local trace lifts have bounded energy and vanishing mass. This makes separated gates orthogonal to leading order and makes the signed spectral displacement equal to a positive finite matrix with a smaller-order remainder. The phase between its two vectors can force a gap even when both individual eigenvalues shift by the same asymptotic order.

**Where it stops.** An increasing number of potentially neighboring gates does not automatically have uniformly negligible interactions; the sum of many off-diagonal errors needs a separate estimate. At exactly orthogonal phases with nearly equal strengths the displayed leading matrix leaves the smaller splitting unresolved. Retuning the underlying pocket changes the comparison problem.

## Positive effective weights even for a growing number of neighboring gates

Assume the enlarged parent intervals of the [growing-mouth audit](multi-opening-spectral-audit.md) are pairwise disjoint, with no macroscopic separation or bound on the count. Write \(S=\sum_lh_l^2\), so \(h^2\le S\le Ch\to0\). Now the actual cluster shifts, uniformly in the fixed finite eigenspace, are the ordered eigenvalues of
\[
                 \sum_l A_l q(p_{l,j})q(p_{l,j})^T+o(S),               \tag{5}
\]
where the nonnegative coefficients come from **one** real boundary load on the enlarged shell. In particular a common open semicircle of doubled disk phases, with a fixed positive margin, ensures a gap of at least \(cS\), even if its angular spread does not shrink. Gates outside that semicircle are allowed if their total squared widths are \(o(S)\).

For a smooth real wall function \(f\) define \(R(f)\) by \(a_+(R(f),v)=L_f(v)=\int_{\partial O}f\operatorname{Tr}v\,ds\), and set \(V=R(1)\). Disjoint trace bounds give \(\|R(f)\|_{a_+}\le C\sqrt S\|f\|_\infty\). Disjoint crossing bumps with trace a nonnegative cutoff give \(\|V\|_{a_+}\ge c\sqrt S\): choose the bump at gate \(l\) with coefficient \(h_l\), so its load has positive size \(\gtrsim S\) and its energy norm is \(O(\sqrt S)\). As in the finite-gate proof, \(V/\sqrt S\to0\) in \(L^2\). This needs no uniform localization near individual gate centers since every compactly supported interior test has exactly zero trace on the whole old wall.

Let \(F\) be a fixed smooth extension of \(f\) to the reporting box. Multiplication by \(F\) preserves the Dirichlet space. Direct integration by parts of the zero extensions gives
\[
 a_+(FV,v)-a_+(V,Fv)
     =\int V(2\nabla F\cdot\nabla v+v\Delta F),\qquad
 a_+(V,Fv)=L_f(v).
\]
There is no edge term in the integration of \(v\nabla V\cdot\nabla F\) because both factors extend to the common box with zero Dirichlet trace on the shell. Thus \(\|R(f)-FV\|_{a_+}=o(\sqrt S)\). In particular \(\|R(f)\|_2=o(\sqrt S)\) for every fixed smooth \(f\), uniformly on each fixed finite-dimensional span. With \(g\) another smooth function, apply the last estimate to its lift in the \(a_+\) norm and use \(\|L_f\|\le C\sqrt S\). It follows that
\[
       a_+(R(f),R(g))=L_f(R(g))
          =\int_{\partial O}fg\operatorname{Tr}V\,ds+o(S).           \tag{6}
\]
Testing the equation of \(V\) with its negative part gives \(V\ge0\). Define \(A_l=\int_{I_l}\operatorname{Tr}V\,ds\). They have sum \(\sum_lA_l=\|V\|_{a_+}^2\asymp S\). On each gate the difference of \(fg\) from its value at the gate center is \(O(h)\). Nonnegativity makes the total center-replacement error at most \(ChS=o(S)\). In the signed cluster-compression calculation preceding (4), replace \(r_u\) by its exact expression \(R(q_u)\). Its \(L^2\) norm is now \(o(\sqrt S)\|u\|_2\). The bounded off-cluster multiplier argument and Gram correction give the remainder \(o(S)\). Equation (6) then proves (5).

The weights obey two direct controls. The lift of each individual positive gate load is nonnegative, and is dominated by their sum \(V\) by the same negative-part test. Its pairing with its own gate is its squared energy norm, bounded below by \(c h_l^2\) by the crossing bump. Thus \(A_l\ge c h_l^2\) for every gate. For any subset \(J\), its load applied to \(V\) obeys
\[
       \sum_{l\in J} A_l\le C\sqrt{S_J S},\qquad S_J=\sum_{l\in J}h_l^2,
\]
by the disjoint trace upper bound on that subset. These estimates avoid claiming that each possibly tiny gate has a uniform individual upper bound by its own squared width when nearby much larger gates participate.

There is also a limiting measure description. If the empirical probabilities \(\rho_j=S^{-1}\sum_lh_l^2\delta_{p_{l,j}}\) and positive measures \(\nu_j=S^{-1}\sum_lA_l\delta_{p_{l,j}}\) converge weakly to \(\rho,\nu\) on a subsequence, then \(c\rho\le\nu\le C\rho\). The lower bound follows from the individual one. For the upper bound use (6) with \(g=f\) and the weighted trace estimate \(\|R(f)\|_{a_+}^2\le C\sum_lh_l^2(|f(p_{l,j})|+Ch\|f'\|_\infty)^2\). Taking the limit gives \(\int f^2d\nu\le C\int f^2d\rho\); continuous nonnegative tests follow by approximation of their square roots.

For disk order \(n\), (5) gives the actual gap up to \(o(S)\) as \(d_{n,\lambda}^2|\sum_lA_le^{2in\theta_{l,j}}|\). The sum of the projections onto the midpoint of any permitted semicircle is \(\gtrsim S\), once all but \(o(S)\) of the squared widths lie strictly inside it with common angular margin. The possible exceptional effective weight is \(o(S)\) by the subset estimate. In particular two arbitrarily populated clusters converging to two macroscopic centers split the level whenever \(\cos(n(\theta_1-\theta_2))\ne0\). All estimates transfer to a prescribed finite frequency band by taking the relevant finite set of disk orders. A metric distortion \(1+o(S)\) preserves a \(cS\) gap. Identical semicircle tests apply to nonround doublets when the conormal vector directions and magnitudes are used and the contributing vectors stay bounded away from zero.

**Additional outcome.** Local multiplication of the total positive-load lift replaces any need to sum many pairwise small interactions. It yields genuine positive weights and an angular splitting test at the total scale \(S\). A balanced distribution whose doubled-angle vector sum tends to zero still leaves the subleading gap undecided.

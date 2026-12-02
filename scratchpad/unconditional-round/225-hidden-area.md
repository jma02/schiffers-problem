# An area bound for each component of the measured hidden region

Fix the complete complex far field of one traveling plane wave of wavenumber \(k>0\) for an admissible planar sound-soft obstacle. Write \(O_F\) for the common unbounded nonzero chamber and \(H_F=\mathbb R^2\setminus O_F\). We regard material \(D\) as a regular closed solid. Let \(G\) run over components of \(\operatorname{int} H_F\). If \(b_G(D)\) counts the bounded nonzero chambers of a matching field in \(G\), then
\[
       12\pi b_G(D)<k^2|G|,\qquad
       m_G=\left\lceil\frac{k^2|G|}{12\pi}\right\rceil-1 .
       \tag{1}
\]
Thus the entire list has at most \(2^{\sum_G m_G}\) members, of which at most \(1+\sum_G m_G\) are connected. Every \(G\) with \(k^2|G|\le12\pi\) is filled by material in **every** matching solid. If each \(G\) satisfies the test even when their total area is large, the unique solid is \(\overline{\operatorname{int}H_F}\). These are exact-data statements at every native size. The area inequality uses Theorem 1.2 of the October 2026 Tang–Wang preprint. [Tang and Wang, *Strict Dirichlet Pólya Inequality for Simply Connected Planar Domains*](https://arxiv.org/html/2610.13139)

## Why the planar theorem applies to the measured region

In the Riemann sphere let \(K=\overline{O_F}^{\,S^2}\). It is compact, connected and contains infinity. The components of \(S^2\setminus K\) are precisely the \(G\)'s. Each has connected spherical complement. Indeed, the boundary of every other component is a nonempty subset of \(K\), so adjoining that component to \(K\) preserves connectedness, also after taking the union over all other components. The connected-complement criterion for a planar domain makes each \(G\) simply connected. Every bounded nonzero chamber \(C\) of a candidate is open, lies in \(H_F\), and hence belongs to one such \(G\). This reasoning permits holes in \(C\), including regions of material.

Let \(N_V^{\le}(E)\) count Dirichlet eigenvalues through \(E\), with multiplicity. On each \(C\) the two real quadratures of the pressure are independent Dirichlet eigenfunctions at \(k^2\). A positive ground state lies strictly below them. Extending the three functions by zero and doing this for each chamber in \(G\) gives a \(3b_G(D)\)-dimensional subspace of \(H^1_0(G)\) of Rayleigh quotient at most \(k^2\). The energy and mass cross terms between different chambers vanish. Tang and Wang give \(N_G^{\le}(E)<|G|E/(4\pi)\) for bounded simply connected planar domains with arbitrary boundary. This proves (1), including its strict integer endpoints. In fact (1) bounds the number of arbitrary pairwise disjoint connected open sets in \(G\) whose third Dirichlet eigenvalue is at most \(k^2\). [Chamber eigenfunctions and the counting tree](../../finite_list_short.tex) · [Earlier room packing bound](../finite-list-room-count-review.md)

If a \(G\) containing no bounded chamber of \(D\) had a point outside \(D\), the open fluid near that point would contain a nonzero point by unique continuation. Its chamber would be bounded and contained in \(G\), a contradiction. The reconstruction formula when all the components have this property follows from \(D=\overline{\operatorname{int}D}\) and \(D\subset H_F\).

Only finitely many \(m_G\) are positive since \(H_F\) has finite area. The splitting tree puts the witnesses for every step of a path into one matching field. Its connected-candidate version puts at least \(L_c-1\) witnesses into one field. This gives the stated list bounds. In particular \(m=\sum_G m_G<k^2|H_F|/(12\pi)\), because the strict inequalities can be summed over the finitely many rooms of positive budget. For \(m=0\), use the positive area of any matching solid. The explicit sixth-power area estimate therefore gives
\[
        \log_2 L < 1.414\cdot10^{19}\max(1,kR)^6 .
\]
This coefficient uses the rational area majorant before it was rounded to \(5.4\cdot10^{20}\). [Uniform area estimate](194-current-area.md) · [Exact arithmetic](225-hidden-area.py)

## Accounting for known material

For each \(G\) one may remove a finite union \(M\) of compact connected material sets each meeting \(S^2\setminus G\). The enlarged spherical complement \((S^2\setminus G)\cup M\) stays compact and connected. Its complementary components \(V\) are simply connected by the same argument. Each chamber in \(G\) is contained in one of them. The area available in their combined bounds drops by the whole \(|G\cap M|\). Detached material can also contribute. For open \(W\subset V\cap\operatorname{int}D\), min–max on disjointly supported spaces gives
\[
       3b_V(D)+N_W^{\le}(k^2)
           \ \le\ N_V^{\le}(k^2)\ <\frac{k^2|V|}{4\pi}.
       \tag{2}
\]
For a uniform list certificate the chosen sets may be material common to all candidates. Candidate-dependent choices still give a uniform list bound if the resulting upper bound holds for each potential path witness. A disk of radius \(j_{0,1}/k\) contained in \(W\), for example, reserves one mode even at exact resonance.

## A disk where the area test changes the candidate count

For a true disk of scaled radius \(69/20\) the exterior pressure is zero-free by the disk certificate, so \(H_F\) is its closed disk. Its scaled area lies strictly between the previous two-sign lower bound \(2\pi j_{0,1}^2\) and \(12\pi\). The earlier area test alone allows one bounded chamber and two candidates. Equation (1) gives zero chambers and one candidate. Uniqueness of this disk datum was also known from the disk spectrum. The example distinguishes the area tests. The universal native-radius endpoint remains a separate question. [Soft-disk zero-free certificate](../soft-disk-2d.md)

A second scalar budget uses the Dirichlet torsional rigidity of each component. It applies in every dimension and can improve when both physical quadrature means are small. [Torsion and the two physical quadratures](225-chamber-torsion.md)

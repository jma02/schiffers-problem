# Prescribed traveling waves determine the full Dirichlet trace at a smooth cavity resonance

Let \(D_1,\ldots,D_N\subset\mathbb R^n\), \(n\ge2\), be bounded connected smooth domains with pairwise disjoint closures. Put \(D=\bigcup_b D_b\), \(S=\bigcup_b\partial D_b\), and assume that \(E=\mathbb R^n\setminus\overline D\) is connected. Choose a ball \(Q\) containing \(\overline D\) in its interior. For compact \(F\subset Q\), let \(V_F=H^1_0(Q\setminus F)\), extended by zero to \(Q\), and use the Dirichlet condenser capacity \(\operatorname{cap}_Q\).

Suppose compact variational sound-soft scatterers \(K_j\) lie in shrinking neighborhoods of \(\overline D\), and \(\operatorname{cap}_Q(K_j\cap L)\to0\) for each compact \(L\Subset Q\setminus S\). For \(p\) prescribed traveling plane waves, take \(k_j\to k>0\) and incidences \(d_{sj}\to d_s\), \(1\le s\le p\). Assume their total fields \(U_{sj}\) converge in \(C^1\) on exterior compact sets in \(E\) to the respective sound-soft totals \(U_s\) of \(\overline D\). Write \(m_b\) for the real multiplicity of \(k^2\) in the interior Dirichlet spectrum of \(D_b\), taking zero off the spectrum, and set \(m=\max_b m_b\).

**Theorem.** The spaces \(V_{K_j}\) converge to \(V_S\) in the sense of Mosco in \(H^1_0(Q)\) under either of the following illumination counts.

* The \(d_s\) are distinct modulo antipodes and \(2p>m\).
* The \(d_s\) are distinct and \(p>m\).

In particular, one prescribed traveling wave suffices whenever each resonant component has a simple eigenvalue, even if the same eigenfrequency occurs in several components. For a compact positive frequency band either count can use the largest component multiplicity on the band. The conclusion means that every weak limit of energy-bounded admissible functions has zero trace on all of \(S\), and each zero-trace function has a strongly convergent admissible recovery sequence. [Screen convergence for an analytic boundary](full-screen-limit-at-the-ball-dipole.md)

## Boundary uniqueness for the real quadratures

Let a nonzero real Helmholtz solution vanish on a relatively open smooth wall patch. Its normal derivative is nonzero surface-almost-everywhere on the patch. Indeed \(e^{ky}u(x)\) is harmonic in one more dimension. On the product of the patch with an interval it has zero boundary data, and its normal derivative is \(e^{ky}\partial_\nu u(x)\). A positive-measure zero set for the latter would give one for the harmonic lift. Tolsa's boundary unique continuation theorem applied locally forces the lift to vanish, and interior continuation gives the assertion on the connected domain. Smooth boundary regularity gives the required continuity up to the patch. The same assertion for a nonzero complex solution follows by choosing a nonzero real quadrature. [Tolsa, boundary unique continuation in \(C^1\) domains](https://arxiv.org/abs/2004.10721)

For distinct \(d_s\), the exterior totals \(U_s\) are complex-linearly independent. For directions distinct modulo antipodes, the \(2p\) real fields \(\Re U_s,\Im U_s\) are real-linearly independent. Indeed a vanishing exterior combination would make its incident combination tend to zero at infinity by scattered-field decay. A finite sum of plane waves at distinct wave vectors has mean squared modulus on expanding balls tending to the sum of squared coefficient magnitudes. In the real-quadrature assertion the wave vectors are \(\pm k d_s\). Thus every coefficient vanishes. Boundary uniqueness applies to every nonzero combination, on each component of \(S\).

## Normalization on a single component

Strong recovery for \(V_S\) follows first for smooth tests supported away from \(S\) by multiplying by one minus a capacitary cutoff for the negligible portion of \(K_j\) in their support. Density and diagonalization give recovery for all \(V_S\).

To prove the weak limit condition, fix any real \(z_j\in V_{K_j}\) with \(z_j\rightharpoonup z\) in \(H^1_0(Q)\). Fix a component \(D_b\) and take a real smooth cutoff \(\chi\) equal to one around \(\overline D_b\), compactly supported in \(Q\) away from all other component closures. For each field put
\[
 t_{sj}=1/\max(1,\|\chi U_{sj}\|_{L^2(Q)}),\qquad
 w_{sj}=t_{sj}\chi U_{sj}.
\]
Use the native zero extensions in these formulas. In \(V_{K_j}\), \((-\Delta+1)w_{sj}=f_{sj}\), where
\[
 f_{sj}=(1+k_j^2)w_{sj}
       -t_{sj}(2\nabla\chi\cdot\nabla U_{sj}+U_{sj}\Delta\chi).
\]
The commutator is supported in a fixed compact subset of \(E\). The energy identity gives a uniform \(H^1_0(Q)\) bound. On a common subsequence \(t_{sj}\to t_s\), \(w_{sj}\rightharpoonup w_s\) in \(H^1_0(Q)\), and \(w_{sj},f_{sj}\) converge strongly in \(L^2(Q)\). In \(E\), \(w_s=t_s\chi U_s\). It follows that \(w_s\) has zero trace on \(S\) and belongs to \(V_S\). Testing with \(w_{sj}\) minus a strong recovery of \(w_s\) gives strong \(H^1_0(Q)\) convergence. Interior test recovery in \(D_b\) shows that \(v_s=w_s|_{D_b}\) belongs to the complexified Dirichlet eigenspace at \(k^2\), understood as the zero space off the spectrum.

Test the same equation against \(\psi z_j\), where \(\psi\) is real smooth and supported in the neighborhood of \(\partial D_b\) where \(\chi=1\). The strong convergence of the fields and the weak convergence of the tests give, by integration by parts on both sides,
\[
 (\partial_\nu v_s-t_s\partial_\nu U_s)\,
             \operatorname{Tr}_{\partial D_b}z=0
 \quad\text{surface-almost-everywhere}.
\]
Here both derivatives point out of \(D_b\). If \(t_s=0\) for any column, then \(\|w_s\|_{L^2}=1\) by normalization and \(w_s\) vanishes outside \(\overline D_b\). The nonzero interior eigenfunction \(v_s\) therefore forces \(\operatorname{Tr}_{\partial D_b}z=0\) by boundary uniqueness.

If all \(t_s>0\), divide each identity by \(t_s\). Under the first illumination count, the \(2p\) interior real quadratures of the \(v_s/t_s\) admit a nontrivial real linear relation. The corresponding exterior combination is nonzero by independence. Its conormal kills \(\operatorname{Tr}_{\partial D_b}z\), so this trace vanishes. Under the second count use a complex linear relation among the \(p\) interior fields in their \(m_b\)-dimensional complex eigenspace, and apply the same argument to the complex exterior combination. The component cutoffs allow different columns to diverge on different components. Applying the argument on each component gives the required full trace. Real and imaginary parts give the weak condition for complex test functions as well.

The same reasoning puts a measure bound on any finite list of prescribed directions at a fixed component and frequency. For distinct \(d_s\), choose any complex interior eigenfunctions \(v_s\), and let \(A_s\subset\partial D_b\) be the set where \(\partial_\nu U_s=\partial_\nu v_s\). Every \(m_b+1\) of the \(A_s\) have null intersection by the complex linear relation and boundary uniqueness. Consequently \(\sum_s |A_s|\le m_b|\partial D_b|\), where bars denote surface measure. For directions distinct modulo antipodes the real quadrature count improves the factor to \(\lfloor m_b/2\rfloor\).

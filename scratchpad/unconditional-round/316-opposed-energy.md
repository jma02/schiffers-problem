# One scattered quadrature pays half the chamber phase energy on the opposed semicircle

Let \(p=e^{ikd\cdot x}\), \(k>0\), \(|d|=1\), and let \(U=p+w\) be the physical total field. Take a bounded component \(C\) of its nonzero set in the native exterior. Write \(\rho=|U|\), \(J=\operatorname{Im}(\bar U\nabla U)\), and
\[
                     E_\theta=\int_C |J|^2/\rho^2 .
\]
For each constant \(\alpha\), set \(a+ib=e^{-i\alpha}\bar p U\), and \(A_\alpha=C\cap\{a<0\}\). Then
\[
 \boxed{\displaystyle
   \int_{A_\alpha}|\nabla\operatorname{Im}(e^{-i\alpha}\bar p w)|^2
      =\frac{E_\theta}{2}+\int_{A_\alpha}|\nabla\rho|^2 .}             \tag{1}
\]
The identity holds separately on the opposite semicircle \(\{a>0\}\) by replacing \(\alpha\) with \(\alpha+\pi\). At \(\alpha=0\), \(A_0=C\cap\{\operatorname{Re}(\bar p w)<-1\}\) is contained in \(\{|w|>1\}\). Thus **the gradient energy of the imaginary quadrature of \(\bar p w\) on this smaller excursion is strictly greater than \(E_\theta/2\)**. This statement holds in every dimension \(n\ge2\) and at every size. It needs only the independent weak Dirichlet quadratures \(u=\operatorname{Re}U,v=\operatorname{Im}U\) in \(H^1_0(C)\), as provided also by a variational compact obstacle. The physical normalization uses unit incident amplitude.

The signed phase pushforward for a spatially varying phase and its \(E_\theta/4\) lower bound for the **full** scattered gradient on \(A_0\) were proved previously. Global equipartition of the two demodulated gradient energies is also known. The half-energy identity resolves that budget separately on each opposed semicircle, in a single quadrature. [Signed phase flux and previous excursion estimate](../signed-phase-flux-in-scattered-excursions.md) · [Global quadrature identity](169-chamber-phase-mass.md) · [Variable-rotation sign tests](316-rotated-sectors.md)

## The relative phase and the sign test

Put \(\chi=\arg(e^{-i\alpha}\bar p U)\pmod {2\pi}\), with gradient taken in local charts. The signed density \(q=J\cdot\nabla\chi\) is integrable. Its pushforward by \(\chi\) is \(E_\theta\,ds/(2\pi)\). Indeed \(J\) extended by zero off \(C\) has distributional divergence zero by subtracting the two real weak equations tested against \(u\zeta,v\zeta\) in the opposite equations. Thus \(\int_C J\cdot d=0\); test with a compact smooth function equal to \(d\cdot x\) near \(\overline C\). Since \(\nabla\chi=J/\rho^2-kd\), this gives \(\int_C q=E_\theta\).

For a smooth periodic \(h\), test conservation with \(\eta_\epsilon(\rho)h(\chi)\), with \(\eta_\epsilon=0\) through \(\epsilon\), one above \(2\epsilon\), and \(|\eta_\epsilon'|\le2/\epsilon\). It is in \(H^1_0(C)\) by Lipschitz composition of the zero-extended Dirichlet pair, including the smooth plane factor. Dirichlet heat semigroup domination makes \(u,v\) bounded, hence \(J\in L^2(C)\) and such weak tests are permissible. The cutoff derivative costs at most \(4\|h\|_\infty\int_{\{0<\rho<2\epsilon\}}|\nabla U|^2\to0\). The remaining term converges by dominated convergence to \(\int_C h'(\chi)q\), which is therefore zero. A finite signed measure on the circle annihilating all such derivatives is constant. In particular \(\int_{A_\alpha} q=E_\theta/2\).

Let \(j=a\nabla b-b\nabla a=\rho^2\nabla\chi\). The constant phase rotation does not change \(j\). Direct differentiation gives
\[
                q=\rho^2|\nabla\chi|^2+k\,d\cdot j,\qquad
                \Delta a=2k\,\partial_d b .
\]
Both \(a,b\) lie in \(H^1_0(C)\), and the second equation holds weakly there. Test it with \(a_-=\min(a,0)\). The zero extension of \(a_-b\) is in \(W^{1,1}\) with bounded support. Integrating its directional derivative gives \(\int_{A_\alpha}b\,\partial_d a=-\int_{A_\alpha}a\,\partial_d b\). Hence
\[
   k\int_{A_\alpha} d\cdot j
       =2k\int_{A_\alpha}a\,\partial_d b
       =-\int_{A_\alpha}|\nabla a|^2 .
\]
Combining these formulas gives \(\int_{A_\alpha}\rho^2|\nabla\chi|^2=E_\theta/2+\int_{A_\alpha}|\nabla a|^2\). The pointwise polar identity \(|\nabla a|^2+|\nabla b|^2=|\nabla\rho|^2+\rho^2|\nabla\chi|^2\) now gives (1), because \(b-\operatorname{Im}(e^{-i\alpha}\bar p w)\) is constant. Independence of the two physical quadratures gives \(E_\theta>0\), so \(A_\alpha\) is a nonempty open set. If \(\rho\) were constant on any open subset then analyticity of \(|U|^2\) would make it constant throughout \(C\). A nonzero constant cannot belong to \(H^1_0(C)\), whereas \(\rho\) does. This proves strictness. The Sobolev tests use no regularity of the chamber frontier.

If the chamber winding subgroup is \(g\mathbb Z\), the same equality splits into \(g\) simultaneous ones. Lift \(\chi\) to the circle of length \(2\pi g\) and take any single lift of the opposed semicircle. Denote its full preimage by \(S\). Repeating the periodic test on the lifted circle gives \(\int_S q=E_\theta/(2g)\). For a rough chamber the cutoff test is locally smooth away from \(\rho=0\); to see it is Dirichlet, multiply an \(H^1_0(C)\) approximation of an amplitude cutoff by the smooth bounded angular factor, using a second cutoff away from zero and bounded approximants converging almost everywhere. The angular derivative on that support is controlled by \(\epsilon^{-1}|\nabla U|+k\). The set \(S\) is a union of components of \(\{a<0\}\) in \(C\). The quasi-continuous negative part \(a_-\) vanishes quasi-everywhere off that open sign set, so it belongs to its Dirichlet space. Projecting to the chosen components by restriction and zero extension preserves that space. Test the real equation with \(a_-\mathbf1_S\), then integrate the derivative of \((a_-\mathbf1_S)b\) exactly as before. This proves
\[
 \int_S|\nabla\operatorname{Im}(e^{-i\alpha}\bar p w)|^2
       =\frac{E_\theta}{2g}+\int_S|\nabla\rho|^2 .
\]
The choice of lift permutes these \(g\) sets and need not be known to apply (1). [Lifted phase pushforward and component splitting](../signed-phase-flux-in-scattered-excursions.md)

## Accounting for an unobserved subcritical disk

In the plane suppose the native obstacle lies inside a reporting circle \(\partial B_r\) in known free fluid, with \(kr<j_{0,1}\). Its measured exterior supplies \(U,\partial_\nu U\). For a proposed bounded chamber let \(I\) assign the relatively open nonzero intervals of the circle belonging to it. Write \(Y=\mathbf1_C U\) with Dirichlet zero extension, \(f=\mathbf1_I U\) on the circle, and \(H\) for the regular empty-disk Helmholtz lift of \(f\). Set
\[
 \lambda=j_{0,1}^2/r^2,\qquad
 D_I=\operatorname{Re}\int_I\bar U\,\partial_\nu U
        -\int_{B_r}(|\nabla H|^2-k^2|H|^2),\qquad
 c_r=\frac{\sqrt\lambda+k}{\sqrt{\lambda-k^2}} .
\]
For an actual assignment, the disk identity gives \(D_I=\|\nabla(Y-H)\|_2^2-k^2\|Y-H\|_2^2\ge0\). A negative \(D_I\) rejects the assignment. Since \(Y-H\in H^1_0(B_r)\), Poincaré bounds \(\|(\nabla-ikd)(Y-H)\|_2\le c_r\sqrt{D_I}\). Taking just the observed scalar quadrature thus gives the computable budget
\[
 \int_{B_r}\left|\nabla\operatorname{Im}(e^{-i\alpha}\bar pY)\right|^2
 \le B_{I,\alpha}:=
 \left(\left\|\nabla\operatorname{Im}(e^{-i\alpha}\bar pH)\right\|_{L^2(B_r)}
         +c_r\sqrt{D_I}\right)^2 .                                   \tag{2}
\]
This is the scalar version of the full demodulated-gradient budget in equation (3) of the earlier trace estimate. [Disk budget](314-winding-energy.md#accounting-for-the-unobserved-disk) · [Reporting-circle trace identity](311-chamber-traces.md)

Let \(X\) be a certified exterior superset of \(C\setminus B_r\), and \(P\subset C\setminus B_r\) a certified measurable subset for the proposed assignment. Set \(E_P=\int_P |J|^2/\rho^2\), available from the measured exterior. With \(b_w=\operatorname{Im}(e^{-i\alpha}\bar p w)\), one necessary inequality is
\[
 B_{I,\alpha}
  +\int_{X\cap\{a<0\}}[\,|\nabla b_w|^2-|\nabla\rho|^2\,]_+\,dx
                   \ \ge\ \tfrac12 E_P.                              \tag{3}
\]
Indeed (1) integrates the signed difference over the real chamber excursion. Inside the disk discard the negative modulus term and use (2). In the measured portion retain the positive part before enlarging to \(X\). One can also test \(B_{I,\alpha}+\int_{X\cap\{a<0\}}|\nabla b_w|^2\ge E_P/2+\int_{P\cap\{a<0\}}|\nabla\rho|^2\). For example, an exterior patch of known membership and varying physical phase supplies \(E_P>0\); the small-radius opposite-cap construction supplies such patches and an enclosing polygon. If several assignments or mask components remain feasible, a rejection of the rival requires rejecting each. [Exterior masks and observed patches](310-opposite-caps.md)

The exact identity gives a necessary cost in a strong scattered-field excursion. Without a verified chamber subset or another lower bound on \(E_\theta\), the measured version can be inconclusive. No size-independent contradiction for a last rival follows from (1).

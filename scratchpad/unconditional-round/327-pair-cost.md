# Testing the two candidates in a minimal enclosure at the original incidence

Fix one prescribed plane wave in any dimension \(n\ge2\), at any positive wavenumber. If two admissible sound-soft obstacles match, let \(W\) be their filled union. This adds to their union the bounded components of its complement. The unbounded exterior of \(W\) carries the common field, and the variational Dirichlet condition on its frontier makes \(W\) a match. For the one-sided \(C^{1,\mathrm{Dini}}\) class, the filled union of a matching pair has Lipschitz frontier. Consequently each candidate \(K\) properly contained in \(W\) can be compared to the **same** \(W\) by the direct volume barrier below. For crossing candidates there are two separate necessary inequalities. For a nested pair only the smaller member needs the comparison. [Filled union](../../finite-list/finite_list.tex#L2640) · [Frontier at a matching join](../../finite-list/finite_list.tex#L3958) · [Volume barrier proof](327-nested-barrier.md)

Here is an explicit positive margin in that comparison. Write \(V=W^\circ\setminus K\). On \(L^2(V)\), let \(G\) be the outgoing Dirichlet resolvent of the inner obstacle \(K\) at \(k^2\), compressed to \(V\). The map \(F\) sends an incoming square-integrable angular density to its total field in \(V\), with probability measure on the incidence sphere. Let \(u\) be the native total field for the actual plane restricted to \(V\), normalized to unit \(L^2(V)\) norm. This norm is positive by unique continuation. Choose bounds \(M\ge\|F\|\), \(m\ge\|G\|>0\), and a unit angular density \(h\) with
\[
                 g=\|Fh\|^2-\|F^*u\|^2>0 .
\]
There always is such a density. The strict comparison at coupling zero in the volume barrier proof gives \(\|F^*u\|<\|F\|\). Any positive lower bound for \(g\) works in the formulas below.

Let \(S_t\) be the scattering operator after adding \(t1_V\) to the exterior of \(K\), put \(B_t=iS_t^*\partial_t S_t\), and let \(c_k\) be the positive flux normalization in \(B_t=c_kF_t^*F_t\). Define \(T=\int_0^\infty\|B_t\|\,dt\). If the original plane gives the same far field for \(K\) and \(W\), then
\[
            T\ \ge\ 2\pi+\frac{c_k g^2}{96mM^2}.                       \tag{1}
\]
All quantities in the extra term come from the **inner obstacle at zero added potential**. The operator cost \(T\) still requires information about the chosen shell. Each comparison in a minimal two-candidate enclosure uses (1) with that candidate's own inner fields and its own added region.

To prove (1), put \(L_t=(I+tG)^{-1}\), \(F_t=L_tF\), \(u_t=L_tu/\|L_tu\|\). The difference between the operator speed and the one-plane speed used in the area inequality is exactly
\[
           c_k\big(\|F_t\|^2-\|F_t^*u_t\|^2\big)\ge0.
\]
For \(tm\le1/2\) let \(e=2tm\). The Neumann series gives \(\|L_t-I\|\le e\), and normalization gives \(\|u_t-u\|\le2e\). Thus \(\|F_t-F\|\le eM\), \(\|F_t^*u_t-F^*u\|\le3eM\), and both perturbed norms are at most \((1+e)M\). Taking differences of squares shows that the quantity in parentheses is at least \(g-4(2+e)eM^2\ge g-24tmM^2\). It is therefore at least \(g/2\) for \(0\le t\le g/(48mM^2)\). Integrating on that interval proves the extra term. For a collision the one-plane speed integrates to at least \(2\pi\), by the signed-area inequality applied to the closed far-field curve. [Closed-curve inequality](327-nested-column.md)

## A check with an explicit incoming field

For a normalization check take a free inner background in three dimensions, \(k=1\), and \(V\) the unit ball. This example checks the positive margin with a kernel available in closed form. In (1) the inner obstacle may be nonempty and need not have spherical geometry.

Write \(v=4\pi/3\). The constant unit angular density gives \(Fh=\sin(r)/r\), and \(u=e^{id\cdot x}/\sqrt v\). Thus
\[
\|Fh\|^2=4\pi\int_0^1\sin^2 r\,dr,\qquad
\|F^*u\|^2=\tfrac v2\int_0^2 s\,\left[3(\sin s-s\cos s)/s^3\right]^2ds .
\]
The plane kernel gives \(M^2=v\) by the Hilbert–Schmidt bound. Newton's formula for the potential of a uniform ball and the Schur test give \(m=1/2\) from the absolute value \(1/(4\pi|x-y|)\) of the free outgoing kernel. The rational verifier checks \(g>1/2\) and \(c_k g^2/(96mM^2)>1/5200\) with \(c_1=1/(2\pi)\). [Exact calculation](327-pair-cost.py)

## Why the operator cost cannot settle the last pair by a universal upper bound

Take two nonempty concentric sound-soft Dirichlet balls in three dimensions, of radii \(a<b\). On their shell use the same constant barrier \(t\) as in (1). Then
\[
                       T\ge 2k(b-a).
\]
The bound can be arbitrarily large even when the original plane distinguishes the balls. The reason is visible in a single angular channel.

For the spherical mode of degree zero, multiply the radial pressure by the radius. The resulting one-dimensional solution with value zero and derivative one at \(a\) is \(\psi(r)=\sin(\kappa(r-a))/\kappa\) when \(\kappa=\sqrt{k^2-t}>0\). At and above \(k^2\) take the linear and hyperbolic continuations. Matching at \(b\) gives the unit scattering eigenvalue
\[
 s_0(t)=e^{-2ikb}\,z(t)/\overline{z(t)},\qquad z(t)=\psi'(b)+ik\psi(b).
\]
The lifted argument of \(z\) starts at \(k(b-a)\) and tends to zero. Indeed below \(k^2\) its real and imaginary parts are \(\cos(\kappa(b-a))\) and \((k/\kappa)\sin(\kappa(b-a))\). The positive factor preserves every quadrant and each passage through the real axis. Above \(k^2\) both parts are positive and their ratio tends to zero. The net clockwise change of the eigenvalue is therefore \(2k(b-a)\). Its fixed angular eigenvector has unit norm, so the integral of the operator norm dominates this change.

In particular, take \(k(b-a)=m\pi\) for any positive integer \(m\). The two Dirichlet balls have exactly equal degree-zero scattering coefficients. Their degree-one coefficients are different: for a Dirichlet ball with scaled radius \(x\) the coefficient is \(-e^{-2ix}(x-i)/(x+i)\). The exponential agrees at both radii and the rational factor is injective for real \(x>0\). A single traveling plane has a nonzero degree-one projection, so it distinguishes this pair. The example shows exactly how a positive barrier can accrue \(m\) full turns in one channel while the measured endpoint columns differ.

The filled-union reduction makes (1) applicable to every possible last pair in this class, including crossing obstacles. To exclude all such pairs, the argument would need an input specific to their common physical column beyond the lower bound on operator cost.

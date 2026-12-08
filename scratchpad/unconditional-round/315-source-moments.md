# Positive boundary sources of individual real nodal domains

Suppose a planar native sound-soft obstacle with connected exterior gives the prescribed traveling-plane total field \(U\). Let \(C\) be a bounded connected component of its nonzero exterior. For any \(\alpha\), the real pressure \(q=\Re(e^{-i\alpha}U)\) takes both signs on \(C\): its two physical quadratures there are independent Dirichlet modes at \(k^2\), so both are orthogonal to the positive ground state. Let \(P\) be a connected component of \(\{sq>0\}\) in \(C\), with \(s=+1\) or \(-1\). It is an entire nodal domain of the native real pressure, since a path of that strict sign cannot leave the complex-nonzero chamber. A possible last rival at \(kR\le2.367\) forces such a \(C\) in the certified polygon \(Q\), with at least one domain of each sign for **every** \(\alpha\). Use the one-sided \(C^{1,\mathrm{Dini}}\) true and rival class of that enclosure. [Planar enclosure](231-list-two.md) · [Chambers and real sign volumes](314-exterior-phase-volume.md)

## The source on one sign domain

The zero extension \(z=\mathbf1_P\,s q\ge0\) belongs to \(H^1_0(P)\) after restriction and to \(H^1(\mathbb R^2)\) globally. Nodal truncation gives this from the chamber Dirichlet condition. The distribution
\[
             \mu_P=(\Delta+k^2)z
\]
is a positive finite measure on \(\partial P\), with total mass \(k^2\int_P|q|\). Indeed, insert \(\zeta\min(z/\epsilon,1)\) into the weak eigenfunction equation on \(P\), where \(\zeta\) is a nonnegative smooth test. Passing to the limit gives \(\langle\mu_P,\zeta\rangle\ge0\) from the nonnegative term involving \(|\nabla z|^2/\epsilon\). Testing with a cutoff equal to one near \(\overline P\) gives the mass. For every entire Helmholtz solution \(h\) at \(k\),
\[
                       \int h\,d\mu_P=0.                              \tag{1}
\]
This follows by testing the compactly supported distribution against \(h\) times that same kind of cutoff. In particular its plane-wave Fourier transform vanishes on the entire frequency circle. On a regular exterior zero arc adjacent to \(P\), integration by parts gives the **positive** density \(|\nabla q|\,ds\), independently of \(s\). The isolated singular zeros in a compact free collar carry no mass: the measure is locally \(H^{-1}\), and a point has zero planar \(H^1\) capacity. This argument leaves the material-wall contribution inside the native disk unspecified. [Weak sign-domain source](191-all-size-planar-list.md#which-sign-domains-can-carry-a-large-normal-derivative) · [Nodal radiation of the prescribed wave](../radiation-of-the-nodal-set-in-a-nested-shell.md)

## Exact completion by a positive measure in a disk

Choose a circle of radius \(b\) strictly enclosing the native obstacle with \(kb<j_{0,1}\), the first positive root of \(J_0\). For a proposed exterior part \(M=P\setminus\overline B_b\), take \(\mu_{\rm out}\) to have the density just described on the real zero arcs bounding \(M\) strictly outside \(B_b\). There is no artificial source on the reporting circle in \(\mu_{\rm out}\). Compute from it the complex numbers
\[
 t_n=-\frac{1}{J_{|n|}(kb)}
       \int J_{|n|}(k|x|)e^{-in\arg x}\,d\mu_{\rm out}(x),
           \qquad n\in\mathbb Z.                                      \tag{2}
\]
The denominators are positive since the disk is below its first Dirichlet resonance. Then a nonnegative finite measure on the **closed** disk can complete (1) for all plane waves if and only if
\[
                       (t_{j-\ell})_{0\le j,\ell\le N}\succeq0
                       \qquad\text{for every }N\ge0 .                 \tag{3}
\]
For instance \(t_0\ge0\) and \(|t_n|\le t_0\) are required. High modes in (2) constrain how the observed arcs can add: their unnormalized order-\(n\) moment is at most \(t_0 J_{|n|}(kb)\) in modulus.

To prove necessity, solve the regular disk Helmholtz problem with a continuous nonnegative boundary value. Its solution is nonnegative by the subcritical maximum principle, obtained by testing the equation with the negative part. The value at a point of the disk is therefore a positive functional of the boundary data. The constant-one boundary value has a bounded lift \(J_0(k|x|)/J_0(kb)\), so integration against any finite positive interior measure gives a bounded positive functional and hence a positive measure on the circle. Mass already on the circle is kept there. The lift of \(e^{-in\theta}\) is \(J_{|n|}(k|x|)e^{-in\arg x}/J_{|n|}(kb)\). Thus the moments of the swept measure must be exactly (2); testing \(|\sum_{j=0}^N a_j e^{ij\theta}|^2\) gives (3). Conversely (3) is the trigonometric moment criterion for a positive measure on the circle. Indeed every nonnegative trigonometric polynomial is the modulus square of a polynomial on the unit circle. The resulting moment functional is positive, bounded by \(t_0\) times the supremum norm, and extends to continuous functions. Its representing measure, used as the missing source, cancels all regular Bessel moments. The normally convergent Fourier expansion of any plane wave on the bounded supports then gives (1) for every incident direction. This proves exactness for the positive-measure completion problem. The actual missing source has additional support and nodal-domain constraints.

There is an equivalent test that only uses Cauchy data on the reporting circle once the mask is chosen. Let \(f\) be \(s q\) on the assigned base intervals and zero on the rest, and let \(p\) be \(s\partial_r q\) on the same intervals and zero on the rest. Write \(\Lambda_b f\) for the outward derivative of the regular empty-disk lift. The swept measure is the distribution \((p-\Lambda_b f)\,ds\). In fact for each entire test \(h\), Green's identity on the exterior sign pieces gives
\[
             -\int h\,d\mu_{\rm out}
                    =\int_{\partial B_b}(h p-f\,\partial_r h)\,ds.
\]
The sign comes from the inward-pointing normal of the exterior region at its inner circle. The \(\Lambda_b\) pairing is symmetric, and the restrictions of the regular Bessel modes span the trigonometric polynomials there. This proves the distributional formula and an equivalent requirement of positivity against all nonnegative smooth circle tests. The cut identity also follows by smoothing the radial step: the native quadrature is smooth in the reporting collar, and the selected side is locally constant around each point of nonzero trace. The finitely many zero trace points do not affect the integral. A domain wholly outside \(B_b\) gives \(f=p=0\) and must supply zero exterior moments itself. [Disk lift and cut traces](311-chamber-traces.md)

For a genuine domain meeting the reporting circle on a strict-sign interval, **every matrix in (3) is positive definite**. The source has positive mass in the open disk: otherwise \(z\) solves Helmholtz throughout that disk, yet vanishes on the open native material and is positive near the interval. Every nonzero modulus-square trigonometric polynomial has a strictly positive lift throughout the disk by the strong maximum principle. Its integral against the open-disk source is strictly positive. Thus a singular finite matrix already rejects an assignment with nonzero trace. As a sign check, take the positive mode \(J_0(|x-(1.1,0)|)\) on its first nodal disk and \(b=2.38\). Integrating its constant density \(J_1(j_{0,1})\) on the part of the nodal circle outside \(B_b\) gives \(t_0\simeq96.2559\) by (2), with the same value from the cut formula; the order-eight matrix has smallest eigenvalue about \(92.3925\). This is an eigenfunction check of the formulas.

## A lower bound for measured nodal flux at \(kR\le2.367\)

Use scaled lengths \(k=1\) in the rest of the note, center the native disk at zero and set \(b=2.38\). For \(t=|x|\), \(\theta=\arg x\) and \(\eta=1/100\), use the four entire real probes
\[
 J_0(t)\pm\eta J_1(t)\cos\theta,\qquad
 J_0(t)\pm\eta J_1(t)\sin\theta .
\]
Their values at the origin are one. Denote them by \(h_j\) and put \(g(x)=\sum_j(-h_j(x))_+\). All four are strictly positive on \(\overline B_b\), because \(J_0\) decreases there, \(J_0(2.38)>0.012\) and \(|J_1|\le1\) by the plane-wave integral. The largest squared vertex radius of \(Q\) is \(80647480225/1073741824<81\), attained at \((65535/8192,\pm109225/32768)\), so \(Q\subset B_9\). Put \(a=|J_0(t)|,\ c=\eta|J_1(t)|\). The sum of the four absolute values is at least \(\max(4a,2c)\ge\sqrt2\,\eta\sqrt{J_0(t)^2+J_1(t)^2}\). The squared Bessel sum decreases, with derivative \(-2J_1(t)^2/t\), and \(J_1(9)>6/25\). In particular \(\tfrac12\sum_j|h_j|>1/600\) on \(Q\). Both numerical Bessel bounds follow from consecutive exact rational partial sums of
\(\sum_{l\ge0}(-1)^l(t/2)^{2l+n}/(l!(l+n)!)\): upper indices 9 and 10 for \((n,t)=(0,119/50)\), 24 and 25 for \((1,9)\). The succeeding term ratios are below one and decreasing. The first pair is contained in \((0.01295,0.01296)\), the second in \((0.24531,0.24532)\). [Polygon vertices and the radius-nine bound](311-circle-cut.py)

Applying (1) separately to the four probes gives
\[
 \boxed{\quad
       \int_{\partial P\setminus\overline B_b}
                     g\,|\nabla q|\,ds
        =\tfrac12\int\sum_j |h_j|\,d\mu_P
        >\tfrac1{600}\int_P |q|\,dx .
       \quad}                                                        \tag{4}
\]
Only the negative-lobe parts of the observed zero arcs contribute on the left. The right side can be bounded from below by the observed integral on \(M\) or without choosing a particular mask. Indeed \(P\) has a positive Dirichlet eigenfunction at one, so Faber–Krahn gives
\[
 |M|\ge m=\pi(j_{0,1}^2-2.38^2)>0.373 .
\]
Let \(L_\alpha\) be the integral of the smallest \(m\) units of area of \(|q|\) in \(Q\setminus\overline B_b\), equivalently the infimum of \(\int_S|q|\) over measurable subsets there of area \(m\). Then \(L_\alpha>0\), because \(q\) is a nontrivial real analytic field on that compact exterior collar and its zero set has area zero. It cannot vanish identically: continuation to infinity leaves its nondecaying incident standing wave. In fact \(L_\alpha\) is bounded below uniformly over the true obstacles in the radius-2.367 class and all unit quadratures. Otherwise compactness on the collar would give a limiting plane-plus-outgoing field and a limiting quadrature vanishing on a set of area at least \(m\), again impossible by continuation to infinity. This yields a strictly positive exterior flux requirement for **each** sign domain, even when none of its interior boundary in the native disk has been identified. [Native compactness on strict exterior collars](191-all-size-planar-list.md#compactness-on-any-fixed-exterior-collar)

## Rejecting a last rival

For a fixed quadrature and a known center, choose \(L>9\) with \(q|_{\partial B_L}\) not identically zero. Such radii exist in every open interval of radii outside \(9\), by analyticity. The trace on \(\partial B_b\) cannot vanish identically: the native zero extension would have zero disk trace and zero shifted energy there, and disk coercivity would make the quadrature vanish on an open fluid annulus. In the compact annulus \(b\le|x|\le L\), the real nodal set has finitely many analytic arcs and vertices, including possible complete loops. This follows from its local finite analytic nodal branches, the isolated critical zeros, and the finite intersections with the two circles. Hence there are finitely many strict-sign pieces. An actual \(M\) is a union of whole pieces of the chosen sign. Discard pieces meeting the exterior of \(Q\) or meeting the known unbounded component of the observed complex-nonzero field; this includes every piece connected to infinity with its strict real sign. Arcs bounding the selected pieces give the exterior measure in (2); the artificial inner and outer circles contribute none. Intersections with the reporting circle are finite and carry no point mass.

A rival requires at least one nonempty surviving positive mask and at least one nonempty surviving negative mask for every chosen quadrature. Each must meet the area and flux conditions in (4) and all the positivity conditions in (3). A single quadrature and sign with every possible mask rejected suffices for uniqueness. Each regular real zero arc has at most one adjacent piece of a given sign, so fluxes for different same-sign domains can be added without double counting. The two opposite signs can use the two sides of the same arc. An upper bound on the total available \(g|\nabla q|\) on one sign's eligible arc sides below or equal to \(L_\alpha/600\) already suffices, with no enumeration. These are tests on a measured field. No exclusion of all assignments for all attainable fields at \(2.367\) has been established.

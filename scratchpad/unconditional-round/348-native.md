# Bounding every planar rival from the size of the true scatterer

## A. Verdict

The [area paper](../../finite-list/one_wave_native.pdf) and its [editable source](../../finite-list/one_wave_native.tex) give a proof argument for a smaller uniform exponent. The list deduction also uses the comparison tree in the [finite-list paper](../../finite_list_short.pdf). There is partial formal verification. The analytic proof is a research draft for specialist review. No claim of literature priority is intended.

## B. Statement

Fix \(k>0\), \(d\in S^1\), the unit plane \(e^{ikd\cdot x}\) and every complex far-field value at that input. Let \(L\) count all bounded nonempty sound-soft obstacles with one-sided \(C^{1,\mathrm{Dini}}\) boundary and connected exterior yielding the specified data. Let the true obstacle fit in a disk of radius \(R\). There is no size or component bound on rivals. Write \(A=\max(1,kR)\), \(O\) for the unbounded connected component of the nonzero set of the total field in the true fluid, and \(H=\mathbb R^2\setminus O\). With an absolute \(C\),
\[
       k^2|H|+\log_2 L\le C A^{14/3}.
\]
The true scatterer can even be any compact set in that disk with connected complement, with a variational Dirichlet total field as in Appendix B. Use \(\log_2\max(1,L)\) if it has no matching regular rival.

For the outgoing expansion about the disk center let \(b_n\) multiply \(H_{|n|}^{(1)}(kr)e^{in\theta}\). If \(F\) multiplies \(r^{-1/2}e^{ikr}\) in the far field, put
\[
 S=1+\sum |b_n|^2=1+\frac{k}{4}\int_0^{2\pi}|F|^2\,d\theta .
\]
For every integer \(m\ge\max(100,A)\) satisfying
\[
 |b_{\pm(m+j)}|\le e^{-m}(m/100)^j m!/(m+j)!\quad(j\ge1)
\]
the stronger upper bound is \(C(m^2+m^{5/3}S^{2/3})\le C'm^{7/3}\). The uniform cutoff is \(m=O(A^2)\). The [fixed smooth shape estimate](340-area.md#a-smaller-exponent-for-every-fixed-smooth-native-shape) and [spectral gap test](340-guard-spectrum.md) give \(O(A^{7/3})\) in their respective regimes by supplying a cutoff \(O(A)\). The fixed-shape application uses a separate exterior resolvent estimate. None of these optional estimates enters the uniform proof.

## C. Argument and dependencies

1. Scale to \(k=1\), with coordinates \(x,y\) along and across incidence. The [sign-domain and moment estimate](191-all-size-planar-list.md), reproduced in Appendix A, gives the cutoff. Flux on a circle gives \(S\le Cm\). No bound on the near field in a narrow passage enters.
2. Set \(J=\Im(\overline U\nabla U)\), \(\nabla\Psi=(-J_y,J_x)\) and \(V=e^{-ix}U\). The current restricted to each open component \(G\) of the interior of \(H\), extended by zero, is divergence free. Its stream is constant on \(O\). Subtracting the two streams gives a constant throughout \(G\). Consequently all accessible parts of its boundary have one value \(c_G\). Outside a disk of radius \(Cm\), \(|\Psi-y|\le Cm\). Each such region lies there in \(|y-c_G|\le Cm\). These arguments use [stream displacement](202-stream-width.md) and [localization of remote walls](241-remote-zero-width.md).
3. Testing the restricted current with a radial cutoff times \(\min(x,X_0)\) bounds the area behind \(X_0\) by \(C(m^2+SX_0)\) for \(X_0\ge Cm^{4/3}\). In a strip \(X<x<2X\) group the regions by \(|c_G|\) of order \(Y\), with a central group at \(Y\) of order \(m\). Off axis, [zero current across each interval](238-transverse-flux.md) bounds their area by \(CSm^2X/Y^2\).
4. The other bound on this area is \(CYH_0^2\), with \(H_0=C(\log m+mY/X)\). In parabolic coordinates \(x=(s^2-t^2)/2,\ y=st\), the phase \(r-x=t^2\). A complex enlargement of each box of widths comparable to \(\sqrt X,m/\sqrt X\) costs \(\exp(H_0)\) for \(V,\Psi\). Cover each group with \(O(Y/m)\) boxes. On vertical intervals of length comparable to \(2^{-j}m\), analytic continuation from a point outside the band forces a stream excursion of at least \(4h\), where \(h=\exp[-CH_0(1+j)]\).
5. Approximate \(V,\Psi\) by polynomials \(P,Q\) of degree \(n=O(H_0(1+j))\). Each full vertical interval contains a downward crossing of one of \(Q=c_G\pm\tau\), \(h<\tau<2h\). Averaging the offset bounds the total projection of crossings with small derivative by \(O(1)\). On the others the oriented level moves left and \(\mathrm d\arg P>-\mathrm dx\). The area formula bounds its projected length by integrated phase change.
6. For a generic angle \(\beta\), split the curve \(\Im(e^{-i\beta}P)=0\) at its boundary and critical points for \(Q\). A generic perturbation, Bézout's theorem and transversality give \(O(n^2)\) arcs. On any increasing arc a visit at the positive offset cannot exit its region to the right. A negative one must reach the left end. Thus **at most two intersections on the arc across every region together**. Integrating in \(\beta\) bounds the projected length by \(O(n^2)\). Multiply by the interval width and sum over \(j\) and the boxes.
7. Split at \(Y_*=S^{1/5}X^{3/5}\). The total strip bound is \(O(m^2 S^{3/5}X^{-1/5})\). Sum from \(X_0=Cm^{5/3}S^{-1/3}\) and combine with step 3. Every matching obstacle has its unbounded nonzero chamber containing \(O\), by continuation from infinity along nonzero paths. The comparison tree gives at least \(\lceil\log_2 L\rceil\) disjoint bounded chambers for one matching candidate. Faber–Krahn charges a positive scaled area for each.

The companion paper also applies the improved bound to [the component partition](340-two.md). For regular true material the counts with at most one or two components remain \(O(A^2)\) and \(O(A^6\log(2+A))\), respectively. For fixed \(s\ge3\) the count with at most \(s\) components is \(O_s(A^{(14s-10)/3})\). The largest term comes from a single component owning the returning arcs. Its area distribution gives \(m^3(m^{7/3})^{s-2}\), with \(m\) comparable to \(A^2\).

## D. Verification record

Separate derivations checked the stream on multiply bounded regions, the two projections, the analytic enlargement and the angular moment argument. A fresh reconstruction of the crossing count used its hypotheses alone. Further adversarial readings of the draft checked generic perturbations, simultaneous offsets, the coordinate Jacobian, constants for bounded \(m\), the vertical excursion, and the flux test for a rough scatterer. A separate pass checked the component-count recurrence. The proof keeps the small derivative crossings by averaging their contribution.

[OneWaveStream.lean](../../verification/lean/OneWaveStream.lean) verifies the topological implication on an increasing arc and the current and phase inequalities under their stated hypotheses. The [replay script](../../verification/check_lean.sh) succeeded on 13 modules and reported only standard axioms for 57 named declarations, including the five in this module. This does not formalize the estimates, algebraic curve count, scattering theory or full list theorem.

## E. Rejected routes and controls

* A global area estimate for the points of backward current cannot be substituted for a bound on projections. Zero flux allows weak forward current on a long interval to balance stronger backward current on a small part.
* Counting rooms separately loses the result. A returning lobe can also occur for more than one candidate. Summing overlapping areas over the list is unjustified.
* A universal linear count of isolated phase singularities per polynomial degree is implausible even with forward propagation. For \(0<q<1\), \(U=e^{ix}+2e^{i\sqrt{1-q^2}x}\cos(qy)\) has quadratically many simple zeros on a box with linearly many periods in each of \(x,y\). They do not supply open chambers. This is a local Helmholtz control, not an outgoing one-plane scattering construction.
* A point of zero Dirichlet capacity can be added to a rough scatterer without changing its variational solution. The rough extension counts regular rivals only.

## F. Consequences

The older upper powers were \(5\) for the full logarithmic count and \(38/7\) for hidden area. The new estimate treats both quantities together and also retains the measured scattered power. No part of it asserts a list of length one. The [packing examples](346-packing.md) give full lists with logarithm of order \(A^2\).

## G. Remaining uncertainty

An external review should prioritize the uniform angular cutoff and the simultaneous crossing estimate in Sections 4–5. A smaller exponent for a fixed shape additionally needs the shape-dependent coefficient input. The correct worst-case order with only the true scatterer confined is open in this work.

## H. Next discriminating tests

Seek an angular cutoff smaller than \(O(A^2)\) without a resolvent hypothesis, or control the number of complete intervals using the fact that their endpoints lie on zero walls. A count of arbitrary phase zeros does not make that distinction. The estimates in this note give an upper bound for the unrestricted list and give no evidence that the quadratic lower power can be exceeded.

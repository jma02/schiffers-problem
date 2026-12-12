# What has to arrive on the other ends of a continued physical plane

Let \(p\) be the scattered column of one unit traveling plane \(P=e^{ikd\cdot x}\) for a nonempty planar sound-soft solid at \(k>0\). Use probability angular measure, the free-identity normalization \(S=I+F\), and the same Euclidean coordinates at every end. Consider a proposed continuation of the measured total on a connected finite branched cover of the real plane, of degree \(q\ge2\), with finitely many branch values and the pullback Euclidean metric. Assume that the preimage of a sufficiently large exterior disk complement consists of \(q\) ordinary Euclidean ends. Require the continued field to solve the source-free Friedrichs Helmholtz equation through the cone vertices, with locally finite energy. These are conditions on a continuation model. On the original end impose its actual one-plane incident and outgoing scattered field. Nothing in the physical exterior problem prescribes incidence on the other ends.

Suppose on those \(q-1\) ends the incidents are Herglotz fields with \(L^2\) densities \(g_j\) and the remainders are outgoing, with normalized far patterns \(f_j\). Then
\[
 \sum_{j=1}^{q-1}\|g_j\|_2^2 \ \ge\ \frac{\|p\|_2^2}{4(q-1)} >0.       \tag{1}
\]
For two sheets one also has the exact measured pairing \(2\Re\langle g_1,p\rangle=\|p\|_2^2\). A two-sheet model permitting only outgoing radiation on the other end is therefore impossible, for a single physical obstacle already. If \(q>2\) and the cover represents distinct continuation germs, (1) is strict. The proof uses flux on the whole cover and the actual physical optical balance on the original end. The earlier twisted-index test uses parallel sections in individual candidate exteriors. [Twisted index](../continuation-monodromy-and-the-twisted-one-wave-index.md) · [Finite-energy scattering and sheet averaging in a specific cover](../remote-branch-points-and-a-traveling-plane-on-a-fermat-cover.md)

## Trace and flux

The sum \(H\) of all sheet values descends to a Helmholtz field off the finite branch values. It is locally \(H^1\) on the base, since Cauchy–Schwarz bounds both its mass and its gradient energy on punctured disks by \(q\) times those on the cover and planar points have zero \(H^1\) capacity. Testing away from the points and using the same capacity argument extends the weak equation across them. On the far exterior its difference from \(P+\sum_j H_{g_j}\) is outgoing. Entire outgoing uniqueness therefore gives
\[
 H=P+\sum_j H_{g_j},\qquad \sum_j f_j=-p .                              \tag{2}
\]
Here \(H_g(x)=\int e^{ik\omega\cdot x}g(\omega)\,d\sigma(\omega)\). This argument allows \(L^1\) densities throughout when only (2) is needed.

The imaginary Green identity on the truncated cover has no contribution from the cone vertices by the Friedrichs condition. On its original end the total current has zero net flux because it agrees there with an actual sound-soft total. This latter assertion follows by the weak Dirichlet equation tested against a radial cutoff times the total and therefore covers regular-closed variational obstacles as well. On each of the other ends the flux is the same positive normalization constant times \(\|g_j+f_j\|^2-\|g_j\|^2\), by the incoming and outgoing spherical-wave Wronskians. For \(L^2\) densities one can first truncate the regular angular modes and pass to the limit in the flux pairing, since the Herglotz fields and their derivatives converge on the reporting circle. Consequently
\[
 \sum_j \bigl(\|f_j\|^2+2\Re\langle g_j,f_j\rangle\bigr)=0 .
\]
Completing squares and using (2) gives the exact excess in (1),
\[
 \sum_j\|g_j\|^2-\frac{\|p\|^2}{4(q-1)}
 =\sum_j\|g_j+f_j/2\|^2+
       \frac14\sum_j\big\|f_j+p/(q-1)\big\|^2 .
\]
The physical \(p\) is nonzero because an unscattered traveling plane cannot satisfy the wall condition. For equality all hidden ends would have the identical incidence \(g_j=p/[2(q-1)]\) and the identical scattered pattern \(f_j=-p/(q-1)\). By Rellich they give the same far germ. With two or more hidden ends this contradicts distinctness of the sheets of the germ cover.

## An exact test from the specified cover and the measured column

For a known cover one can test a finite energy budget \(M\) on the other ends without continuing the measured field numerically to those ends. Form the lossless scattering matrix of the cover alone in the same free-identity angular coordinates. Write its first row as \((A,B)\), where \(B\) maps the direct sum of the hidden angular \(L^2\) spaces to the original end. Let \(p_*\) be the scattered pattern on that end when the prescribed plane alone illuminates the cover and all other incident amplitudes are zero. The cover problem exists by truncation at large circles and the outgoing Dirichlet-to-Neumann condition. The compact core has compact form embedding, as seen in the local cone coordinates; the imaginary Green identity, Rellich on the ends, and unique continuation give uniqueness. Green's identity gives isometry on \(L^2\) incoming amplitudes, and conjugation gives the inverse scattering problem and hence unitarity. [Cone-coordinate variational argument](../remote-branch-points-and-a-traveling-plane-on-a-fermat-cover.md)

There is a continuation on this cover with the specified physical exterior and \(\sum_{j>0}\|g_j\|^2\le M\) **if and only if** every \(y\in L^2(S^1)\) satisfies
\[
  |\langle p-p_*,y\rangle|^2
           \ \le\ M\bigl(\|y\|^2-\|A^*y\|^2\bigr).                   \tag{3}
\]
Indeed the equation is \(B g=p-p_*\), and \(BB^*=I-AA^*\) by unitarity. Cauchy–Schwarz gives necessity. Conversely (3) defines a bounded functional on \({\rm Ran}\,B^*\) by \(B^*y\mapsto\langle p-p_*,y\rangle\), with the convention that the second argument is linear. Extend it by continuity and zero on the orthogonal complement; its Riesz vector solves the equation with norm at most \(\sqrt M\). Rellich identifies the resulting exterior germ with the measured one on the original end. Furthermore \(B\) is injective: with zero incidence and zero far field on the original end the difference field vanishes on that end, hence on the connected cover and on every hidden end. A single test \(y\) violating (3) excludes the specified model and budget. Passing every such test certifies the radiating continuation with this budget, while the zero walls of a proposed second obstacle still require separate verification.

## A shared pocket wall cannot use both sheets

For arbitrary \(q\), assume here only that each hidden end has an \(L^1\) Herglotz incident and an outgoing remainder. At any regular point where **all** the local determinations vanish, the entire trace \(H\) vanishes. By (2) it is exactly one nonzero traveling atom plus an \(L^1\) spherical density. Its real zero set in the plane is finite. In particular there is no nontrivial wall arc on which all the determinations vanish. The underlying zero-set theorem even excludes every open piece of a real \(C^1\) hypersurface in arbitrary dimension; we use its planar version on the base of the specified cover. The wall itself need not be analytic. [Traveling-atom zero-set theorem](../traveling-atom-range.md)

Now take \(q=2\) and two matching \(C^2\) candidates. Suppose their walls coincide on an open arc with the same fluid side, bordering one connected joint-fluid pocket. If the walls containing this arc are different connected boundary components as geometric sets, this two-sheet model with an \(L^1\) other incident is impossible. Indeed choose a smaller arc avoiding the finite branch values and the finite real zeros of \(H\), and a simply connected regular ball there. On the pocket side, the two native germs are obtained along their respective exterior paths from infinity, which can avoid the branch values. Each thereby selects a sheet on the smaller ball. If they selected different sheets, both analytic sheet values would be zero all along the subarc by continuity of the native Dirichlet traces. This would make \(H\) vanish there. They therefore select the same germ and agree throughout the pocket by unique continuation. The same-side patch propagation argument, applied on this connected agreeing joint-fluid component, now identifies the full two boundary components, contrary to hypothesis. At each limit of the patch the fluid above the maximum of the two local graphs is connected and meets this same pocket, as required in the proof. [Patch propagation](../../finite-list/finite_list.tex#L374) · [Application in a bounded joint-fluid component](../../finite-list/finite_list.tex#L7422)

This applies to two distinct Jordan walls sharing a retained inner rim as in the opposite-gate geometry, without using a flat face, an exchanging isometry, or any spectral multiplicity. The construction with a half-turn already has an independent four-quadrature obstruction at its tuned room doublet. A strictly nested pair with disjoint walls supplies no shared arc; the end-flux test (1) still applies to every proposed cover for its physical column. Existence of a finite cover of this type, regular incoming densities on its hidden ends, and a common pocket wall for arbitrary crossing pairs remain additional hypotheses. [Opposite-gate construction](336-opposite-gates.md) · [Half-turn obstruction](../two-crossing-walls-with-simultaneously-resonant-lobes.md)

# A finite set of closest wall offsets from one planar mixed scattering column

Let the true nonempty solid \(D\) have finitely many regular real-analytic Jordan boundary components, each sound-soft or sound-hard. Fix one positive \(k\) and one incident traveling plane wave. Let \(u\) be its physical total field. Fix a sufficiently narrow tubular collar of the entire true boundary in which its signed distance \(s\) and the continued \(u\) are real analytic. Analytic boundary regularity for either homogeneous condition gives such a collar by compactness and unique continuation. Consider same-column \(C^2\) rivals \(K\) with connected exterior and any componentwise soft/hard labels. For either strict inclusion \(\overline K\subset D\) or \(\overline D\subset K\), there is a uniform positive lower bound for the distance between the two boundaries. More precisely, for every fixed smaller closed collar, the possible nonzero closest distances inside it belong to a finite set defined by the true geometry and this single wave.

## 1. Two fixed analytic curves and their critical offsets

Use the two real analytic functions

\[
 S=|u|^2,\qquad J=\det\nabla(\Re u,\Im u)=\Im(\overline{u_x}u_y).
\]

Neither is identically zero in any collar patch. For \(S\) this follows directly by unique continuation. For \(J\) the planar radiation expansion in any direction \(\omega\) is

\[
 J(r\omega)=\frac{k^2\det(d,\omega)}{\sqrt r}
          \Im\!\left(e^{ikr(1-d\cdot\omega)} F(\omega)\right)+O(r^{-1}),
\]

using the convention \(u^s=e^{ikr}F(\omega)/\sqrt r+O(r^{-3/2})\) and its differentiated form. A zero entire far pattern would leave precisely the incident field: that cannot vanish on a soft component, and its normal derivative cannot vanish everywhere on any compact hard Jordan component (use an extremum in direction \(d\)). Choose a nonaxial \(\omega\) where \(F(\omega)\ne0\). Phases of the leading oscillation with nonzero imaginary part recur arbitrarily far out. Thus \(J\not\equiv0\) and the analytic identity theorem gives the collar claim.

If the closest distance is attained by true \(p\) and rival \(q\) within the collar, then \(\partial K\) is tangent to the parallel \(s=s(q)\) there. On its whole local wall germ the continued \(u\) agrees to first exterior order with the rival field. For an inner rival follow the shortest free segment from \(p\) to \(q\) through the collar, beginning in the known exterior; continue in the connected smooth exterior half-neighborhood at \(q\). For a containing rival its exterior lies in the native true exterior already. Therefore the rival wall germ is contained in \(S^{-1}(0)\) for a soft wall, and in \(J^{-1}(0)\) for a hard wall, since both real gradients are tangent to the line. This part uses smoothness only of the actual rival wall and does not postulate that it is analytic.

On a compact subcollar these two real analytic zero sets consist locally of finitely many real analytic half-branches and isolated points, with ordinary analytic parametrizations allowed to vanish to a finite order at a singular point (the planar local Puiseux theorem). On each branch the analytic signed distance is either constant or has a first nonconstant power in its parameter. In the latter case its derivative has no zero in a sufficiently small punctured neighborhood of the basepoint. Thus there are only finitely many distinct values of \(s\) at singular points, on constant-distance branches, or at critical points on the regular branches, on the compact subcollar. Indeed each ambient point admits a neighborhood contributing at most finitely many values, and a finite covering suffices. At any ordinary minimizer the derivative along a branch must vanish. At a singular minimizer include its own value. This yields the asserted finite set, including zero if required. The least positive absolute value, truncated to the chosen collar width and interpreted as that width if none exist, gives the uniform clearance. The description is an exact analytic criterion; it supplies no oracle for certifying all zeros from noisy samples.

**Experiment outcome.** A fixed analytic collar suffices even for a fully prescribed exceptional incidence, unknown component labels, and a sequence of rivals with unbounded curvature. A normal distance assigned to an arbitrary point of the rival wall has no such restriction; the argument uses a closest pair.

## 2. Finitely many marked spatial points or a whole exact parallel candidate

At each nonzero candidate signed offset \(s_0\), restrict \(u\) and \(\partial_su\) to each compact analytic parallel wall. A soft minimizer must satisfy \(u=0\); a hard minimizer must satisfy \(\partial_su=0\), since its normal line is the true normal at a closest pair. The possible points are finite unless the corresponding restriction vanishes identically on the entire parallel. Thus a finite marked spatial set tests every nested rival entering the collar, up to these expressly identified parallel-wall alternatives.

For a single-component true solid, an identically satisfying parallel inside the chosen collar yields an actual exact equal-data candidate, with the indicated label. On an outer parallel restrict the native field to its exterior. On an inner parallel use the known single-valued collar continuation in the intervening annulus and its native exterior field outside. Either construction gives the corresponding radiating solution with the same incident wave. For several true components in positive separation take the collar sufficiently small and replace just the corresponding component by its parallel, keeping the other components and their labels; the same gluing works. This is a test for one actual rival or finitely many closest marks. It does not assert that the whole-parallel alternative ever occurs at positive offset.

**Experiment outcome.** After the critical offsets are known, the normal derivative reduces the false hard marks admitted by the Jacobian to a one-dimensional real analytic trace test. If any marked locus at a nonzero offset is infinite, the corresponding full parallel itself solves the actual scattering comparison.

## 3. What changes outside the uniform tubular neighborhood

For a pair of smooth strictly nested walls, with the rival lying inside, the nearest point \(q\) on the rival has a unique nearest true point \(p\). Every active true nearest point defines a supporting inward normal constraint at \(q\), and the smooth rival interior must lie on its inward side. All these normal vectors agree, so \(p=q-r\nu\) is unique. Equivalently first variation on the rival wall forces the chord normal to it, and its direction is fixed by the rival interior. The chord is nonfocal on both surfaces even when its length exceeds the global reach. In common unit tangent coordinates, the Hessian of \(|p(t)-q(u)|^2/2\) at a closest pair is positive semidefinite and its mixed derivative is \(-1\). Each diagonal entry must therefore be strictly positive. The true diagonal is \(1+(p-q)\cdot p''\), exactly the strict nonfocal condition along this normal. The candidate diagonal also has this property. The minimizing segment up to its endpoint passes through unique ordinary normal coordinates. If a sequence of inner minimizing endpoints tends to a focal point of the true wall, its fellow rival curvatures must diverge, since the two diagonal entries have product at least one.

The finite-offset proof can be repeated on any compact portion of this enlarged normal chart where the true one-wave germ has single-valued analytic continuation. The true inward field may have singularities there or before the medial axis. The nearest-chord observation supplies no such continuation, and gives no uniform gap from the focal set without additional hypotheses.

**Experiment outcome.** Failure of a fixed global normal chart does not invalidate a single minimizing segment. Sequences of varying rivals can still approach the normal cut locus, where compact analytic control used by the finite catalogue may be lost.

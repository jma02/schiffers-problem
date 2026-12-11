# A single algebraic arc fixes the principal wall

Fix one positive frequency, one prescribed incident traveling plane and a planar sound-soft Jordan host \(D\) with regular univalent exterior map
\[
 f(t)=a t+a_0+\sum_{j=1}^m b_j t^{-j},\qquad |t|\ge1,\qquad a b_m\ne0,\quad m\ge2 .
\]
For any matching admissible \(C^2\) rival, **a boundary component containing even one open algebraic arc must be the original wall \(\partial D\)**. Hence a distinct connected rival has no algebraic arc, without any assumption that the whole rival is analytic or semialgebraic. A disconnected rival containing such an arc consists of the host and additional silent components. For disks and ellipses the existing results already give full uniqueness.

More quantitatively, for each fixed degree bound \(d\) there is a finite number \(M(D,k,\text{incidence},d)\) such that every matching boundary component different from \(\partial D\) meets the zero set of **any** nonzero real polynomial of degree at most \(d\) in at most \(M\) points. In particular infinitely many distinct points on one fixed algebraic curve suffice to identify the original component.

## Proof

Let \(V(t)\) be the real-analytic native lift on \(\mathbb C^*\). It agrees with the physical total in \(|t|>1\) and solves
\[
                       \Delta V+k^2|f'(t)|^2 V=0
\]
even at critical parameters. By the [principal inverse and optional oval description](essential-cycles-and-optional-ovals.md), every matching wall has a continuous injective lift in this zero set, using the branch reached from infinity. The [algebraic-arc theorem, Sections 5–8](two-lift-compatibility.md) makes the lift of each open algebraic wall arc a circle arc \(|t|=r\). Analyticity of \(V\) on the parameter cylinder makes its trace zero on the whole circle of radius \(r\).

This last step concerns the parameter circle alone. The image \(f(r\mathbb S^1)\) might a priori be singular or overlap itself. For every \(R>0\), \(V\) is bounded on \(|t|\ge R\), by the physical bound at infinity and compact continuity on any intervening closed annulus. If \(r\ne1\), rescale \(\min(r,1)\) to 1 and set \(L=|\log r|\). The lifted solution then satisfies exactly equation (1) and the two zero traces in the [Fourier commutator proof](finite-level-commutator.md). All its estimates starting with that equation use only the cylinder equation, boundedness, and the two traces. No inverse or nonzero derivative of \(f\) at the smaller or larger level is required. This gives the same contradiction, hence \(r=1\).

The lifted arc is therefore on the regular true rim. At a limit point of such a shared arc, the inverse chart is again regular and the lifted rival is \(C^2\). The local zero branches of a nontrivial real phase of \(V\) through the point are analytic with distinct tangent lines. Indeed the leading homogeneous Taylor term is harmonic. After division by the appropriate power of signed radius, its angular roots are simple, and the analytic implicit function theorem gives one branch for each unoriented tangent. A \(C^1\) continuation of a rim arc must stay on that same branch. Thus the shared arc propagates around the connected component. An optional component cannot lift to the rim since its lift is contractible in \(\mathbb C^*\). This proves the assertion.

For the intersection count, use the [finite common-zero graph](native-laurent-rival-graph.md) in a compact parameter annulus containing all matching walls. Alternatively cover the compact lift of each of the finitely many matching walls by finitely many of the local branch charts just described. The leading harmonic argument applies also at the critical parameters. In each such chart the portion of a lifted wall lies on finitely many compact subarcs admitting real-analytic parametrizations on larger open intervals. Take only branches used on open portions of that wall. This is possible since the branches intersect only at the center after shrinking the chart, and a lifted Jordan curve through the center follows one branch on each side. Include their endpoints.

On any of these subarcs, composed with \(f\), the restrictions of polynomials of degree at most \(d\) form a finite-dimensional family of real-analytic functions. No nonzero polynomial restricts identically to zero if the wall differs from \(\partial D\), by the first assertion. Normalize the coefficients to Euclidean norm one. If the counts were unbounded, take a convergent coefficient subsequence. Its nonzero limit has only finitely many zeros on the compact subarc. Near each zero its derivative of the first nonzero order stays away from zero, also for the approximants. Rolle's theorem bounds their zero counts there by that order, and uniform convergence excludes zeros on the remaining compact set. This contradiction gives a finite bound per subarc. Sum over the finite covers and the finite list of matching components.

The intersection bound is qualitative. It does not supply a computed degree threshold or exclude a wholly nonalgebraic closed zero curve.

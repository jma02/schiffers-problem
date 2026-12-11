# One prescribed traveling wave distinguishes a finite Laurent host from every semialgebraic rival

Fix \(k>0\) and a single \(d\in S^1\). Let \(D\) be a planar sound-soft Jordan solid whose exterior has a regular univalent conformal parametrization
\[
        f(t)=at+a_0+\sum_{\ell=1}^m b_\ell t^{-\ell},\qquad |t|\ge1,
        \qquad a\ne0 .
\]
Let \(K\) be any bounded nonempty regular closed semialgebraic sound-soft solid with one-sided \(C^2\) boundary and connected exterior. The number of its components is free. Then
\[
             F_K(\cdot,d;k)=F_D(\cdot,d;k)\quad\Longrightarrow\quad K=D.
\]
In particular the result holds when both proposed exteriors have finite Laurent parametrizations of independently chosen degrees. The plane, orientation, frequency and both solids stay fixed throughout. The observation is the full complex column.

## Proof

Remove any terminal zero coefficients. For \(m=0,1\) use the [disk](../scratchpad/soft-disk-angular-fibers.md) and [ellipse](../scratchpad/soft-ellipse-all-k.md) proofs against arbitrary rivals. Suppose \(m\ge2\).

The [algebraic arc theorem, Sections 5–8](two-lift-compatibility.md) makes every open algebraic arc of a proposed matching wall a circle-level arc in the specific inverse branch reached from infinity. The crucial step excludes algebraic arcs on which the measured Herglotz period vanishes. At a simultaneous pole the two characteristic orders must agree and each is simple on the physical normalization. The resulting permutation on inverse roots leaves a unique omitted partner for every root. Equality of their divisors reduces that alternative to a straight line, which is impossible for this physical wave.

By the [principal component and optional oval theorem](essential-cycles-and-optional-ovals.md) there is a principal component generating the entire column. Every other component has a lift contractible in the punctured plane. It cannot contain even one algebraic arc, since a level arc continues to a whole circle on such an oval. Every semialgebraic boundary component does contain such an arc. Thus only the principal component remains. Its exterior inverse is continuous and injective on the wall. Its modulus is constant separately on finitely many open algebraic arcs covering the wall except for finitely many points. Continuity and connectedness make this a single constant \(r>0\). Consequently its lifted boundary is the entire circle of radius \(r\), and its exterior maps to the outside of that circle. Boundary critical points are impossible by the local opening-angle argument of the algebraic arc theorem. This gives a regular univalent second level.

If \(r\ne1\), take the field of the smaller level. Rellich and continuation give zero trace at the larger level, while the field is a bounded, nonzero exterior solution on and outside the smaller level. The [Fourier commutator theorem](finite-level-commutator.md) excludes exactly this situation for \(m\ge2\). Hence \(r=1\) and the two filled solids agree.

## What the proof does and does not use

* A second regular level is excluded even when the shell has arbitrarily high multiplicity. The contradiction comes from the exponential rate of high angular coefficients after factorial normalization. The [ordered path proof](two-level-fourier-obstruction.md) gives an independent check for one negative term. At \(m=1\) the commutator loses its strict sign, consistent with bounded standing waves on confocal ellipses.
* If a rival is connected and real analytic, one algebraic arc suffices because its polynomial identity continues around the entire connected wall. A regular real analytic Jordan component contained in a real algebraic curve is semialgebraic by the finite branch decomposition.
* For unrestricted rivals of this same host, every optional component must be entirely free of algebraic arcs. If the principal wall is analytic and has even one algebraic arc, its component must equal \(D\). A distinct principal wall can be nonalgebraic. For example a lifted analytic closed zero curve need not have constant radius by topology alone.
* This does not prove the arbitrary \(C^2\) conjecture. Approximating arbitrary obstacles by algebraic ones need not preserve an exact equality of two columns. Even an approximating sequence of strictly different patterns can converge to equal ones.

## Checks

The two principal proofs were checked separately. For the algebraic reduction the checks included unequal-order Hankel estimates, compatibility of the two Hermite expansions at a balanced end, the real involution on the joint orbit, and the omitted-root argument. For the commutator they included the boundary sign, the index-shift terms, the treatment of subleading coefficients with the full adjoints, and the two endpoint weights. These are written mathematical arguments with independent internal review. No formal verification or external peer review is claimed.

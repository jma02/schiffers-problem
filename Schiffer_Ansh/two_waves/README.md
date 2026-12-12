# Two incident plane waves chosen in advance

Fix $k>0$ and two distinct incident directions $d_1,d_2$ before measuring anything. Suppose two sound-soft obstacles $D_1,D_2$ have connected exteriors. Write

$$
F(\hat x,d)=u^\infty_{D_1}(\hat x,d)-u^\infty_{D_2}(\hat x,d).
$$

Does $F(\hat x,d_1)=F(\hat x,d_2)=0$ for **every** observation direction $\hat x$ force $D_1=D_2$? The results here leave that question undecided. The [adaptive argument](../two_wave.tex) uses the first pattern to select a second direction.

## One complete pattern and finitely many linear measurements of the second

In the plane, even **arbitrary bounded linear measurements** of the second pattern can be matched exactly if only finitely many are chosen in advance. These may include Fourier coefficients, integrals over arcs or point evaluations in any combination. The same result holds simultaneously for any finite list of additional incident waves. The [proof for finite linear measurements](finite-linear-measurements.md) uses a small translation and an estimate for illumination away from the selected directions.

In the plane, take **any** $k>0$, **any** pair $d_1\ne d_2$ (including opposite directions), **any** finite set $E\subset S^1$ and **any** $\epsilon>0$. There are two distinct sound-soft obstacles such that

$$
\begin{aligned}
F(\hat x,d_1)&=0 &&\text{for every }\hat x\in S^1,\\
F(\hat x,d_2)&=0 &&\text{for every }\hat x\in E,\\
0&<\sup_{\hat x\in S^1}|F(\hat x,d_2)|<\epsilon .
\end{aligned}
$$

Both have real analytic boundaries and connected exteriors. They consist of the same finite array of small disks and one central component. The two central components are strictly convex, one strictly inside the other. Their difference in area stays bounded away from zero as $\epsilon$ decreases for fixed directions and $E$.

The strict lower bound in the last line matters. For each pair constructed here, at least one observation of the second wave distinguishes the obstacles. Enlarging $E$ or decreasing $\epsilon$ changes the construction. There is no common bound on how far away the auxiliary disks may be. Analyticity would give equality on the entire circle if a **single fixed pair** agreed on an infinite set with an accumulation point.

* [Proof for finite sets of observations](two-prescribed-finite-receivers.md) gives the original point-sample construction and the observation formula used in the generalization.
* [Arrays of small disks](two-prescribed-array.md) proves the approximation and uniform estimates used in that proof.

## Restrictions on an exact counterexample

* [Two zero traces at an essential singularity](two-zeros-at-an-essential-end.md) excludes matching for even one wave when the common annulus map is holomorphic on the punctured plane and meromorphic at **either** end. This includes $F(t)=t+h(1/t)$ with $h$ an arbitrary entire function, without a growth restriction, and permits common obstacles outside the two walls. The proof uses a finite Laplace integral and the change in the physical field after one complex turn.
* [Counting exposed crossings from exterior fields](crossings-from-exterior-fields.md) bounds the sum of the denominators of the crossing angles, in units of $\pi$, over all matching competitors. For a convex obstacle in a disk of radius $R$ about an interior point, both the number of crossing points and the largest denominator are $O((1+kR)^{5/3})$, with no size bound on competitors.
* [Four nodal domains forced by two prescribed waves](four-nodal-domains.md) proves that a real combination of the two measured fields has at least four nodal domains in every planar region of disagreement. Each region has area greater than $(4+10^{-17})\pi j_{0,1}^2/k^2$, including for opposite waves and regions with holes. [Check the constants](check_four_nodal_domains.py)
* [Annulus maps with an arbitrary entire positive part](annulus-with-an-entire-positive-part.md) excludes even a single matching plane wave at every frequency when the annulus map extends holomorphically to the punctured plane with at most a pole at zero. It may have infinitely many positive powers of arbitrary growth. The common exterior obstacles are unrestricted apart from the separation and admissibility hypotheses.
* [One component must produce all the fields](one-component-of-a-continued-annulus.md) treats annulus maps holomorphic everywhere except possibly at zero and infinity, allowing essential singularities at both. The same single component must produce all measured patterns. This rules out every nonempty common array of disks, even for one plane wave.
* [Two walls given by one finite Laurent map](finite-laurent-annulus-exclusion.md) excludes every annulus in the nonsymmetric four-dimensional construction for even one prescribed plane wave at any frequency, with arbitrary common obstacles outside. Near the circular crossing these exclusions are dense even when the fourfold eigenvalue is kept exactly fixed.
* [Symmetries of moving walls](moving-wall-symmetries.md) rules out every common nonidentity symmetry of the two central walls near the circular inputs when the auxiliary obstacles have small angular coverage. For distant disk arrays of arbitrary angular coverage, rotations are still excluded and reflections require opposite incident directions normal to the mirror. The array itself may be asymmetric.
* [Recovering the outer disks from a fixed region](outer-disks-from-the-fixed-region.md) removes the radius and component-count bounds for sufficiently distant auxiliary disk arrays. At multiplicity four, if the inner obstacle fits in $B_r$ and all disks lie beyond $7r$, the incident axes and the disks at the exposed vertices of the hull of centers are fixed. Only finitely many arrays and direction pairs can work.
* [A forced center value](forced-center-value.md) uses two Fourier coefficients of the first local input to determine, to first order, the value of the second local input at the center. This excludes certain narrow angular averages even when other changes to the second input are much larger than those to the first. [Interval verification](check_center_value.py)
* [Angular spread and measured error](angular-spread-and-measured-error.md) gives a lower bound on the complete second pattern difference when the first matches and a common array produces the specified positive angular averages with small return to the center. For symmetric averages of width $\eta$, examples with actual sound-soft disks attain order $\eta^2$.
* [Choosing the angle in advance](fixed-region-varying-arrays.md#4-what-survives-at-higher-multiplicity) works outside a countable set of angles when a region of disagreement must belong to a countable list up to translation, rotation and scaling. For a finite list under the frequency, multiplicity and component bounds in the proof, every sufficiently small positive angle works uniformly.
* [Sending an entire array away from fixed walls](disjoint-auxiliary-arrays.md) is impossible even for a single matching direction, at every finite multiplicity. For two prescribed waves, each sufficiently distant array in a disjoint collection requires four independent real solutions. If all arrays are drawn from a common collection of disjoint components, only finitely many arrays and directions can work, with no radius bound.
* [Fixed region and varying auxiliary obstacles](fixed-region-varying-arrays.md) proves that if the fixed region has exactly four independent real Dirichlet eigenfunctions at the measured frequency, only finitely many configurations can work under either a radius bound or a bound on the number of boundary components. Both directions and both patterns can vary. Without either bound there are at most countably many. If a common path to infinity stays clear, the signed directions and both patterns are unique whenever they exist.
* [Interior tests for strictly nested obstacles](shell-translation-forms.md) include a rank-four test using derivatives through order three in all dimensions. Two matches also force linear dependencies among the integrals of higher derivatives. Both sets of dependencies can fail even when the planar region between the walls retains exactly four independent Dirichlet eigenfunctions. [Numerical checks](check_shell_translation.py)
* [Right-angle crossings](orthogonal-crossing.md) classifies the two curves whenever four independent real Helmholtz solutions vanish on both. Any two prescribed plane waves distinguish two bounded planar obstacles at an exposed right-angle crossing if both wall components are analytic throughout, or if both tangents support their respective obstacles. [Exact symbolic checks](check_orthogonal_crossing.py)
* [60-degree crossings](sixty-degree-crossing.md) gives necessary curvature identities at the crossing. Two prescribed waves distinguish the obstacles whenever the two arcs are locally symmetric about their respective normals and at least one has nonzero curvature. [Exact symbolic checks](check_sixty_degree_crossing.py)
* [Arrays moving to infinity](escaping-arrays-and-diffraction.md) treats two physical plane waves near the four-dimensional circular example. Exact agreement forces moment conditions on the radiation used to cancel each incident wave. With bounded source strength, angular width of order $R^{-1/2}$ and the stated approximation of the remaining field, these conditions contradict one another. For a single distant ring the proof gives a finite test.
* [Trying to turn the two circular inputs into plane waves](plane-wave-terms-at-the-crossing.md) rules out any first-order change containing an individual plane wave, even with exterior layers under the geometric condition in that note. In particular, adding finitely many sufficiently small disks at fixed centers satisfying the nonvanishing condition cannot preserve exact agreement as the illumination starts to change. The proof allows both walls to move. [Algebra checks](check_crossing_identities.py)
* [Continuation through the inner wall](continuation-through-the-inner-wall.md) shows that near the circular example, any two matching walls must depend on the first local input alone if they work for two inputs close to the specified circular waves. This removes the earlier extra assumption on continuation of the scattered wave inside the smaller obstacle.
* [Symmetry and the one-wave examples](two-prescribed-symmetries.md) shows that every distinct second direction distinguishes the members of the small-inner-radius sound-soft examples in every dimension $n\ge 2$. Applying this to all possible competitors for those patterns uses the exhaustive lists in the [one-wave construction](../../counterexample/README.md).
* [Four independent real solutions and the earlier area bound](two-prescribed-eigenspaces.md) proves independence in every dimension, including for opposite directions. The new four-domain proof uses its near-disk estimate.

## Other approaches

* [Nonsymmetric annuli](two-prescribed-annulus.md) constructs two different walls on which four independent real solutions vanish. The two incident fields are specified locally. The [finite Laurent exclusion](finite-laurent-annulus-exclusion.md) explains why the same walls cannot be used for a plane-wave counterexample.
* [Changing the inner components](two-prescribed-interior-controls.md) explains why a continuous construction for every nearby pair of local fields cannot use only finitely many shape parameters on either side. A construction for a particular pair could still work.
* [Continuation of a common zero arc](two-prescribed-continuation.md) derives growth estimates for nonparallel directions. A bounded common zero curve remains possible under these estimates.

# Dense analytic planar obstacles identifiable throughout an entire frequency band

Fix any finite \(K>0\). Among connected planar sound-soft obstacles, there are regular polynomial lemniscates arbitrarily close to any admissible \(C^m\) reference, in the \(C^m\) shape topology for any finite \(m\ge2\), with the following property. **Each such single obstacle is identified against every admissible rival by any prescribed traveling plane wave with any direction and any \(0<k\le K\).** The approximation can also be made in any specified neighborhood of a smooth reference in the smooth topology. The actual walls constructed are real algebraic. This result concerns the approximating obstacles; it does not establish uniqueness for the reference itself.

The proof combines the existing [deterministic simultaneous exterior-field argument](all-waves-soft.md) and [root-confinement test](joint-exterior-winding.md) with an approximation that keeps arbitrarily prescribed interior nodes as actual roots.

## Experiment 1. Make the exclusion of protrusions uniform in incidence and frequency

Given the prescribed shape neighborhood, first approximate the reference by a smooth embedded wall, then take a smooth reference \(A\) in that neighborhood whose *nonzero exterior total field is connected for every positive frequency and direction*. Such a deterministic choice in every smooth neighborhood is supplied by Experiment 4 of the simultaneous exterior-field argument. For one fixed wave the simpler [density of the connected-field property](connected-field.md) suffices. Work in a small shape neighborhood about \(A\) whose closures lie in a common disk \(B_b\) and preserve connectedness of the true wall.

There is a single smaller \(C^2\) neighborhood such that no equal-data rival protrudes for any \(k\) in a compact interval \([k_0,K]\), \(k_0>0\), and any incident direction. For if this fails, take convergent shapes tending to \(A\) and waves tending to \((k_*,d_*)\) in the compact parameter set. The scattered fields converge with gradients on compact exterior subsets, and the scattered tails are uniformly small outside a sufficiently large disk. These statements follow from the fixed-disk outgoing variational problem and continuous dependence of its invertible operator on the wave and the smooth pullback. Every point in the nonzero exterior of \(A\) has an exterior path to infinity along which the limit field is bounded away from zero on its compact part. The path persists for the sequence. First contact on such a path precludes the corresponding rival, and the same path places the point outside the filled union of the pair. The exterior zero set of the nontrivial limit field has planar measure zero. Dominated convergence and the common enclosure show that the filled union outside \(A\) has area tending to zero. Also \(|A\setminus D_j|\to0\) for the nearby true solids. Any rival protrusion would give a nonempty bounded discrepancy in the true exterior, with a Dirichlet eigenfunction at \(k_j^2\) on an area converging to zero. Faber–Krahn excludes it. This is the compact-wave version of the [Hausdorff proof](planar-hausdorff-nonzero.md).

Choose \(k_0\) sufficiently small that every true obstacle in this neighborhood already has unrestricted planar one-sided radius uniqueness for \(0<k\le k_0\), for instance \(k_0 b\le0.9\). The argument therefore supplies a neighborhood in which it suffices to exclude strictly smaller rivals, simultaneously for the full prescribed band. Planar tangential contact of a nested equal-data pair fixes the entire touching wall; since the outer true solid is a Jordan domain with connected exterior, contact already forces equality. [Small-radius proof](soft-enclosure-modes.md) · [Contact theorem](contact-audit.md)

**What worked.** Smooth-reference density is needed only to obtain a neighborhood excluding protrusions, so the final obstacle can be analytic everywhere. Using the compact family of waves gives one shape that works throughout the band.

## Experiment 2. Approximate a prescribed analytic oval while planting interior roots

Inside the selected neighborhood choose a real-analytic Jordan domain \(B\). Such domains approximate smooth Jordan walls in any fixed finite derivative norm by trigonometric polynomial approximation of an embedding, with regularity and embeddedness preserved. Let \(\Phi\) be the normalized exterior conformal map onto \(\{|w|>1\}\). For a real-analytic embedded wall its inverse extends univalently to \(|w|>r_0\) for some \(r_0<1\), by local Schwarz reflection in boundary charts and compactness. Write \(\Gamma_r=\{|\Phi|=r\}\) in this collar.

Select a finite set of distinct interior points that form a \(\delta/2\)-net of \(\overline B\) and let \(Q\) be the product of their linear factors. Choose \(r_0<r_a<r_b<1\) such that all these points lie inside \(\Gamma_{r_a}\). For \(n>\deg Q\), take the polynomial part at infinity \([\Phi^n/Q]_+\) and define

\[
 P_n=Q[\Phi^n/Q]_+.
\]

It is a polynomial of degree \(n\) and contains every prescribed root exactly as a zero (with any accidental additional multiplicity allowed). On \(\Gamma_{r_b}\) the negative Laurent part of \(\Phi^n/Q\) is bounded by \(C r_a^n\). Indeed it has the exterior Cauchy integral expression over \(\Gamma_{r_a}\), where \(Q\) is bounded away from zero. Multiplying by \(Q\) and dividing by \(\Phi^n\) gives a relative error \(O((r_a/r_b)^n)\) on \(\Gamma_{r_b}\). The quotient \(P_n/\Phi^n-1\) is holomorphic in the whole exterior of that curve and vanishes at infinity, so the same bound holds throughout this exterior by the maximum principle. Cauchy estimates on a slightly smaller fixed collar about \(\partial B\) give exponential convergence of all fixed-order derivatives there. This is the polynomial-part construction underlying Faber approximation. [Faber polynomial background](https://arxiv.org/abs/0706.1806)

On a fixed collar about \(\partial B\),

\[
 n^{-1}\log|P_n|=\log|\Phi|+O(\eta^n),\qquad 0<\eta<1,
\]

with all fixed derivatives after a harmless enlargement of \(\eta\). Hence \(|P_n|=1\) is a single regular normal graph there, tending to \(\partial B\) in every fixed \(C^m\) norm. The entire region inside \(\Gamma_{r_b}\) has \(|P_n|<1\) by the maximum principle on that curve. The relative exterior estimate shows \(|P_n|>1\) outside any sufficiently close fixed outer curve \(\Gamma_{1+\epsilon}\) once \(n\) is large. The positive radial derivative of \(n^{-1}\log|P_n|\) in the intervening collar (or the quotient estimate away from the level) excludes other level components. Thus \(D_n=\{|P_n|<1\}\) is a bounded Jordan solid with a regular algebraic wall. Once \(n\) is large, its prescribed roots form a \(\delta\)-net of \(\overline D_n\), and \(D_n\) belongs to the selected shape neighborhood.

**What worked.** Multiplying back by \(Q\) preserves all chosen nodes, while taking the polynomial part after division by \(Q\) preserves exponential boundary approximation. The nodes can be chosen independently of the exterior conformal map.

## Experiment 3. Exclude the remaining nested rival

Fix a common disk containing all sufficiently late \(D_n\). Let \(T=1+N_{B_b}(K^2)\), where \(N_{B_b}\) counts Dirichlet eigenvalues with multiplicity. The [lemniscate monodromy theorem](joint-exterior-winding.md) implies that all prescribed roots belong to a strictly smaller matching rival, with at most \(T\) root-containing connected components. It gives the quantitative necessary condition

\[
 1\le C k^2 (T+1)^3\delta^2.
\]

In particular this bound need not absorb an unknown or growing rival component count. Choose \(\delta\) small enough that the right side is below one at \(k=K\), **before** the polynomial-part approximation. Now every sufficiently late \(D_n\) in Experiment 2 satisfies the claimed uniqueness conclusion. At fixed degree, nearby polynomial coefficients preserving the regular collar and the fine root net give the same conclusion: roots move continuously as multisets, and both exclusions have a strict margin.

**What worked.** Nodal exterior connectivity controls a rival extending outside the true obstacle; logarithmic monodromy of the actual outgoing kernel, followed by the connected-component Poincaré estimate, controls a rival entirely inside it. Their conditions can be imposed on one and the same real-algebraic shape. **Remaining issue.** The chosen root mesh depends on the upper frequency, and this construction does not designate arbitrary analytic reference shapes themselves as unique.

## Experiment 4. Test whether exponential approximation carries root constraints to the original oval

Take the unit circle, a real \(0<p<1\), and \(P_n(z)=z^n-p^n\). Its unit lemniscate approaches the circle exponentially and has a prescribed interior root at \(p\). The entire function \(G(z,w)=zw-1\) vanishes on the complexified limiting circle. On the real approximating oval its maximum modulus is

\[
 \max\{(1+p^n)^{2/n}-1,\ 1-(1-p^n)^{2/n}\}.
\]

Yet on the complexification \((z^n-p^n)(w^n-p^n)=1\), set \(z_*=2/p\) and \(w_n=(p^n+(z_*^n-p^n)^{-1})^{1/n}\). Here \(G(z_*,w_n)\to1\). At \(p=0.7\) the real defects for \(n=8,16,32,64\) are respectively \(1.4734\cdot10^{-2},4.1602\cdot10^{-4},6.9027\cdot10^{-7},3.8118\cdot10^{-12}\), whereas the values on the displayed branch stay at least one.

**What worked.** The elementary polynomial example exhibits the precise loss in transporting exponentially accurate physical traces to the part of a growing-degree complex curve that detects a planted root. **Where it stops.** It tests analytic continuation estimates, rather than furnishing a physical equal-data pair. A proof for a given analytic reference would need more than uniform boundary approximation by these algebraic obstacles.

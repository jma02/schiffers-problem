# Independent check of the localized chamber emission

This checks [first-branch-phase-measure.md](first-branch-phase-measure.md), sections 6–8.

## 1. Recovering a boundary threshold from the field in a chamber

For a maximal connected nonzero branch \(A\), the smooth cutoff \(P(U)=\chi(|U|)U\) is zero below \(a\) and linear above \(b\). When the interior compactly supported volume source has zero on-shell transform, its outgoing volume potential \(G\) vanishes in the unbounded exterior by Rellich. The ordinary free entrance where both the candidate field and the source are small makes \(G=0=P(U)\) on an *interior open set*. Then \(G=P(U)\) throughout \(A\) by uniqueness for the homogeneous difference. At a boundary limit with amplitude strictly greater than \(b\), continuity of \(G\) and \(|P(U)|\le|U|\) force \(U=G\) on every point of \(A\) in a small full ball; the sources vanish on that ball including its frontier, by their zero-extension definition. This gives the forbidden consistent nonzero extension. Without the initial source-free entrance the identification \(G=P(U)\) need not follow from silence.

## 2. An arbitrary fixed synthetic receiver

For \(b=|U|^2U\), set \(W=\mathbf1_A b,\ J=\mathbf1_A\nabla b,\ g^0=\mathbf1_A(\Delta+k^2)b\). Vanishing of all localized emissions about a point for the fixed receiver \(\omega\) gives, distributionally,
\[
 g^0-2\operatorname{div}J+\Delta W-k^2W-2ik\omega\cdot(\nabla W-J)=0 .
\]
The first elliptic bootstrap is valid: a bounded vector field inside a divergence and a bounded scalar in \(\Delta W\) imply \(W\in W^{1,p}_{\rm loc}\) for every finite \(p>1\). The gradients vanish almost everywhere on the measurable zero set of either corresponding real component outside \(A\), so \(\nabla W=J\) including on a possibly positive-measure frontier. A second elliptic estimate for \((\Delta+k^2)W=g^0\) gives \(W^{2,p}_{\rm loc}\). In a ball where \(W\ne0\), \(A\) has full measure since \(W\) is its zero extension. The smooth inverse \(W/|W|^{2/3}\) solves the Helmholtz equation almost everywhere there and hence throughout the ball. This supplies a consistent continuation of \(U\). All estimates only require the boundedness hypotheses on the spatial testing neighborhood.

For the physical ellipse, a consistently glueable open focal subsegment would force agreement with the deck transform throughout the elliptic cylinder. Boundedness at the foci would remove the only two singularities of the descended scattered field, contradicting the nonzero scattering of a soft ellipse. The uniqueness of the complete zero radius excludes zero data on the entire focal slit and supplies a nonzero lip value at an ordinary point. The \(O(|x-x_f|^{-1/2})\) gradient bound at each endpoint suffices for the global volume-potential test because one can choose \(2<p<4\). For the fixed-receiver localized test choose a neighborhood of the ordinary nonzero lip point disjoint from the foci; all derivatives needed there are bounded up to each lip. Thus a nonzero localized emission exists for *any preassigned receiver* on this actual inward sheet.

**What worked.** The first bootstrap eliminates a potential first-order distribution even across arbitrary irregular boundary sets. The ellipse realizes a branch detected by spatially localized testing with any prescribed receiver. **Limit.** The needed spatial tests apply to the continued interior field. A single scalar sample of the measured physical far pattern does not provide these integrals.

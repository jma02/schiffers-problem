# A weighted exterior-product bound for nested soft walls and rank-one hard traces

Take a fixed incident plane wave in dimension \(n\ge2\), and write \(U=u+iv\), \(B=du\wedge dv\). The norms of alternating forms are Euclidean, with unit norm for a wedge of two orthonormal vectors. Let \(D_o\) and \(D_i\) be same-column obstacles with \(\bar D_i\subset D_o\). The total on the shell \(G=D_o\setminus\bar D_i\) is the **physical field of the inner obstacle**: by Rellich and continuation on the connected exterior of the outer obstacle, it agrees with the measured outer field there and satisfies the outer-wall condition on the entire outer wall. This resolves accessibility throughout an actual nested shell, allowing disconnected shell interiors. Assume smooth fields up to each wall from the shell side, as holds for smooth walls or a measured continuation through the tested walls with \(C^2\) geometry. The proof needs enough regularity for the normal traces and the stated integrals.

Let \(T=k^3\int(\theta\theta^t-dd^t)|F(\theta)|^2\,d\theta\), using the physical outgoing normalization. It has one negative eigenvalue and trace zero, and \(\|T\|_*=2|\lambda_{\min}(T)|\). The one-wave [momentum identity](plane-wave-wall-momentum-tensors.md) says \(T=\operatorname{sym}\int_{\partial D}\nu\otimes J\) on each complete generator, summing according to its component labels. On a soft wall \(J=J_S=p\nabla_\Gamma q-q\nabla_\Gamma p\) with \(p=\partial_\nu u,q=\partial_\nu v\). On a hard wall,

\[
 J=J_H=k^2(u\nabla_\Gamma v-v\nabla_\Gamma u)-\operatorname{Hess}_\Gamma v(\nabla_\Gamma u)+\operatorname{Hess}_\Gamma u(\nabla_\Gamma v).
\]

## Experiment 1. The endpoint forms

On a soft wall \(B=0\) since \(du=p\nu^\flat,dv=q\nu^\flat\). Differentiating, \(\nabla_\nu B=\nu^\flat\wedge J_S^\flat\): only tangential derivatives of the two conormals survive. All normals here point out of the respective solid.

Suppose instead a whole hard wall satisfies \(\operatorname{rank}d_\Gamma(u,v)\le1\) everywhere. At a rank-one point take a local unit tangent field \(t\) and real scalar functions \(a,b\) such that \(\nabla u=a t,\ \nabla v=b t\). The Neumann wall has \(\nabla^2u(\nu)_\top=-aS t\) and \(u_{\nu\nu}=-\Delta_\Gamma u-k^2u\), where \(S=\nabla_\Gamma\nu\); the corresponding expressions hold for \(v\). The terms \((-aS t)\wedge bt+at\wedge(-bS t)\) cancel. The remaining term in \(\nabla_\nu B\) is

\[
 \nu^\flat\wedge t^\flat[\,a\Delta_\Gamma v-b\Delta_\Gamma u+k^2(av-bu)\,].
\]

Differentiating the exact forms \(du=a t^\flat,dv=b t^\flat\) on the wall gives \((a\,db-b\,da)\wedge t^\flat=0\). Hence \(a\nabla_\Gamma b-b\nabla_\Gamma a=(a\,t(b)-b\,t(a))t\). The two divergence terms involving \(\operatorname{div}_\Gamma t\) cancel in \(a\Delta_\Gamma v-b\Delta_\Gamma u\). In the Hessian term defining \(J_H\), symmetry of the Hessian and the unit length of \(t\) give \(\operatorname{Hess}_\Gamma v(\nabla_\Gamma u)=a\nabla_\Gamma b\). This proves the hard identity

\[
 B=0,\qquad \nabla_\nu B=-\nu^\flat\wedge J_H^\flat .
\]

At rank zero both sides vanish pointwise. The hard identity therefore holds on the entire wall, with no choice of global tangent field. In dimension two the rank condition holds automatically. In every dimension it holds on every component of **every** hard or componentwise mixed obstacle generating a column zonal about a real incidence axis. The [rotational symmetry result](zonal-data.md) applies componentwise to the fixed label; away from the axis the tangential gradients are both in the one-dimensional meridian profile. Closure covers any axis points. Hard components with real-analytic trace whose rank is at most one on any relatively open patch satisfy the condition everywhere by analytic continuation on the component.

## Experiment 2. A smaller differential expression retains the full measured threshold

Choose a unit negative eigenvector \(e\) of \(T\). Let \(Y=\iota_e B\), the one-form \(Y(\cdot)=B(e,\cdot)\). On any of the soft or rank-one hard wall patches above it vanishes. In a point with \(J\ne0\) write \(\alpha=e\cdot\nu,\ \beta=e\cdot J/|J|\). The wall normal and unit tangent current are orthonormal, so \(\alpha^2+\beta^2\le1\). Consequently

\[
 |\nabla_\nu Y|=|J|\sqrt{\alpha^2+\beta^2}\ \ge\ 2|(e\cdot\nu)(e\cdot J)|.
\]

After summing wall components, \(\int_{\partial D}|\nabla_\nu Y|\ge2|e^tT e|=\|T\|_*\). Full \(Y=B\) works as well since \(|\nabla_\nu B|=|J|\) and \(\|\operatorname{sym}(\nu\otimes J)\|_*=|J|\). On either wall bounding the shell the outward conormal derivative of the scalar norm \(|Y|\) is \(-|\nabla_\nu Y|\), independent of the orientation used at that wall. Distributionally in the shell \(\Delta |Y|\ge\langle\widehat Y,\Delta Y\rangle\) with \(\widehat Y=Y/|Y|\) at nonzeros and zero elsewhere. One can first prove this by differentiating \(\sqrt{|Y|^2+\delta^2}\), then use interior cutoffs approaching the boundary, since the exterior one-sided quotient of \(|Y|\) has the displayed trace. One must take the norm regularization limit **before** sending the boundary cutoffs to the wall; the regularized norm has zero derivative on the wall for each positive regularization.

Thus each neighboring pair consumes

\[
 2\|T\|_*\ \le\ -\int_G\langle\widehat Y,\Delta Y\rangle\ \le\ \int_G|\Delta Y|.
\]

On any measured envelope containing all of \(G\), the nonnegative density \([-\langle\widehat Y,\Delta Y\rangle]_+\) is an upper bound after integration. Every one of \(N-1\) disjoint gaps in a nested chain can be charged independently. The projected quantity \(|\Delta\iota_e B|\) never exceeds \(|\Delta B|\); the signed truncated indicators for the two choices need not be pointwise ordered. The computable bulk wedge is \(\Delta B=-2k^2B+2\sum_l d(\partial_lu)\wedge d(\partial_lv)\).

## Experiment 3. The endpoint bound for ordinary \(C^2\) generators

For pure soft walls in every dimension, planar componentwise mixed walls, and axial hard or mixed walls as above in every dimension, the integral debit holds for ordinary \(C^2\) generators. One can pass the endpoint inequality for each separate obstacle by approximation; paired approximants need not have equal data. Approximate each obstacle in \(C^2\) by smooth obstacles carrying its labels. For a rotationally invariant obstacle use rotationally invariant mollification of its signed distance in an invariant collar and take a regular zero level; the implicit function theorem gives \(C^2\) convergence. Every corresponding smooth generator has \(B_j=0\) on its walls. In the rotational case its physical field has the symmetry since its geometry and incidence do.

The usual exterior variational problem truncated on a fixed sphere is uniformly invertible under these \(C^2\)-convergent pullbacks, by norm convergence on \(H^1\) and well-posedness at the limit, so the local \(H^1\) norms stay bounded and the fields and far amplitudes converge. Local boundary \(W^{2,p}\) estimates, with nested cutoffs and Sobolev bootstrapping starting from \(H^1\), bound the pulled-back \(U_j\) uniformly in \(W^{2,p}\) for each finite \(p>1\). The wall charts have uniform \(C^{1,1}\) bounds and the Neumann or Dirichlet condition on each is homogeneous. The Laplacians of the ambient components of \(B_j\) are then uniformly \(L^p\), using \(W^{2,2p}\) for \(U_j\). These components have zero Dirichlet trace, so a second application of the localized boundary estimates bounds them uniformly in \(W^{2,p}\) up to the smooth approximating boundary. On fixed coordinates they converge along subsequences in \(C^1\), including their one-sided wall derivatives, to \(B\), whose interior values identify the limit uniquely. The area elements, normals and far tensors converge. Apply the smooth endpoint inequality with the **fixed limiting** eigenvector, using \(2|e^tT_j e|\), and pass to the limit. This avoids products of boundary distributions in the definition of \(J_H\) or \(J_S\) for \(C^2\) walls. For the original two-generator shell this regularity is sufficient for the vector Kato calculation. [Grisvard, regular second-order boundary problems](https://epubs.siam.org/doi/10.1137/1.9781611972030.ch2)

For an ordinary \(C^2\) pure soft generator the measured endpoint inequality is **strict**. Here are the boundary details. Its combination \(J=(\iota_\nu\nabla_\nu B)^\sharp\) is continuous; by the same approximation it obeys the full momentum identity. On a smaller patch where \(p=u_\nu\) stays away from zero, put \(R_t=v/u\) on the parallel wall at exterior distance \(t\). Then \(R_t\to q/p\), \(u/t\to p\), and \(u_\nu\to p\) uniformly. For a unit parallel-wall tangent \(\tau\), the identity

\[
 B(\nu,\tau)=u_\nu u\,\partial_\tau R_t+(u_\nu R_t-v_\nu)\partial_\tau u
\]

has last term \(O(t^{2\alpha})\) because \(\nabla U\in C^{0,\alpha}\) up to the wall, for any fixed \(1/2<\alpha<1\). Divide by \(t\) and use differentiability of \(B\). After pulling back the parallel tangents one obtains uniform convergence of the tangential derivatives of \(R_t\) to \(J/p^2\). In particular \(q/p\) is differentiable and \(J=p^2\nabla_\Gamma(q/p)\). Where the other conormal is nonzero interchange the two phases, and at their simultaneous zeros \(B=O(t^{2\alpha})\) gives \(\nabla_\nu B=0\). No open soft wall patch can have \(J\equiv0\): first restrict to a smaller patch with nonzero conormal of one real phase, since both conormals identically zero on the original patch would already contradict Cauchy uniqueness. Constant ratio on a connected smaller patch then produces a nonzero real projection with zero Dirichlet and Neumann data, again impossible for a traveling plane wave. Equality in the pointwise projection bound at \(J\ne0\) requires \(|e\cdot\nu|=1/\sqrt2\). A support point in direction \(e\) has a neighboring open patch with \(|e\cdot\nu|>1/\sqrt2\), and \(J\) is nonzero somewhere on that patch. Thus \(\int_{\partial D}|\nabla_\nu Y|>\|T\|_*\), and two pure soft endpoints yield a strict shell bound.

## Experiment 4. Can the projected form vanish on higher-rank hard walls?

Let a connected real-analytic hard wall have rank two somewhere. Its rank-two points are dense by analytic continuation. If \(\iota_e B\) vanished on the entire wall then \(\partial_eu=\partial_ev=0\) at all rank-two points and by continuity everywhere. When \(e\cdot d=0\), \(\partial_e U\) is outgoing and has zero Dirichlet trace. It would vanish identically, contradicting its nonzero far amplitude \(ik(\theta\cdot e)F_H(\theta)\). Otherwise \(V=(ik\,e\cdot d)^{-1}\partial_e U\) would be the physical **soft** total for the same filled solid and incident plane wave, with \(F_V(\theta)=(\theta\cdot e)F_H(\theta)/(d\cdot e)\). The two forward amplitudes coincide, so their optical identities force \(e^tT_H e=0\). In particular the projected form cannot vanish on the whole higher-rank wall for the negative eigenvector used in the sharp debit. The same reasoning applies to a smooth connected wall with a dense rank-two set. This distinguishes a structural restriction of the method from any choice of estimates in the shell.

**What worked.** The calibrated projection retains the entire measured endpoint cost using only \(n-1\) components of a two-form. Neumann traces of rank at most one satisfy the same geometric identity up to sign, giving finite-displacement bounds for arbitrary soft/rank-one-hard combinations, including all axial-illumination real-zonal data in every dimension.

**What failed.** An unrestricted higher-dimensional hard wall can carry two independent tangential gradients. Then \(B\) is generally a nonzero tangential two-form on the wall, and the norm has no required one-sided boundary sign. Full higher-dimensional hard uniqueness or a comparable universal debit cannot be inferred from this wedge test.

## Experiment 5. A rank-two hard-wall bound for arbitrary separable level geometries

Let the trial walls be whole compact regular levels of a known smooth submersion, oriented with outward unit normal field \(N\). They may carry two independent tangential gradients on open patches. This time choose \(Y=\iota_N B\) throughout the continuation region, allowing \(N\) to vary. On a hard wall the form \(B\) is tangential, so \(Y=0\). With the Euclidean codifferential \((\delta B)_j=-\partial_i B_{ij}\), the Helmholtz equation gives on the wall

\[
 J_H=(\delta B)_\top=\delta_\Gamma B_\Gamma-(\nabla_\nu B)(\nu,\cdot)_\top .
\]

The normal curvature terms in the tangential codifferential vanish since \(B(\nu,\cdot)=0\) on the wall. For a constant unit \(e\) write \(\alpha=e\cdot\nu\), \(e_T=e-\alpha\nu\). Integration of the intrinsic divergence term against \(\alpha e_T^\flat\) gives \(\int_\Gamma B(S e_T,e_T)\), since \(e_T^\flat=d_\Gamma(x\cdot e)\) and \(\nabla_\Gamma\alpha=S e_T\). The product rule for \(\nabla_\nu(\iota_NB)\) adds \(\alpha\nabla_\nu N\) to \(S e_T\) in the remaining boundary correction. Together the two vectors are \(\nabla_eN\). Hence the contribution of the hard wall to \(e^tTe\) is exactly

\[
 -\int_\Gamma\alpha\,(\nabla_\nu Y)(e)\ +\ \int_\Gamma B(\nabla_e N,e).
\]

The one-form \(\nabla_\nu Y\) is tangential there. On a soft wall \(B=0\) and \(\nabla_\nu Y=J_S^\flat\), so its contribution simply has the opposite sign on the first integral and no geometric correction. All formulas allow reversing the chosen global unit normal on a whole closed component, using \(|\nabla_\nu Y|\) for the debit.

If \(\nabla_eN\in\operatorname{span}(e,N)\) on the trial walls, the correction vanishes pointwise, since \(B\) is tangential. It follows from \(2|\alpha(e\cdot v)|\le|v|\) for tangent vectors \(v\) that every full candidate costs \(\int_{\partial D}|\nabla_\nu Y|\ge2|e^tTe|\), and the actual shell between two such walls satisfies

\[
 4|e^tT e|\le-\int_G\langle\widehat Y,\Delta Y\rangle.
\]

For other foliations keep the two absolute geometric correction integrals on the right, each multiplied by two. The derivatives of the known normal field enter \(\Delta Y\) by the product rule. The resulting test is computable on any known compact collection of regular levels. It requires the measured continuation throughout the trial gap or a measured envelope of it.

An explicit broad example is any regular compact level of

\[
 \phi(x)=g(x-(e\cdot x)e)+h(e\cdot x)
\]

for arbitrary smooth functions \(g:e^\perp\to\mathbb R\), \(h:\mathbb R\to\mathbb R\). Here \(\nabla_e N=h''(e\cdot x)(e-(e\cdot N)N)/|\nabla\phi|\). The level geometry can be nonsymmetric, nonconvex, and unrelated to a body of revolution. For incidence parallel to \(e\) or perpendicular to \(e\) the measured quadratic form \(e^tTe\) is always nonzero. Every sufficiently thin regular shell of a fixed such analytic reference has a budget below threshold and excludes a distinct wall on any tested level, independent of the rank of its hard trace. This construction uses a prescribed foliation. In contrast the rank-one result above needs no foliation prior.

**A physical rank-two check.** In three dimensions take two true hard balls of equal radius \(a\) with centers \(0,-Lb\), where \(b\perp d=e\) is unit, and fix small \(z=ka>0\). They are components of one compact regular level of \(g(x_\perp)+(e\cdot x)^2\): near either component choose \(g\) equal to the squared transverse distance to its center and interpolate above the relevant level off those neighborhoods. Each perturbed level in a fixed small interval is a pair of concentric offsets. Write \(G(\eta\cdot n)\) for the trace on an isolated hard sphere centered at zero due to \(e^{ik\eta\cdot x}\). At fixed radius the field on the first sphere has the expansion in the angular \(C^1\) norm

\[
 G(d\cdot n)+L^{-1}e^{ikL}F_a(b,d)G(b\cdot n)+O(L^{-2}).
\]

Indeed the field scattered by the second isolated ball in a fixed neighborhood of the first is \(L^{-1}e^{ikL}F_a(b,d)e^{ik b\cdot x}+O_{C^m}(L^{-2})\) for each fixed \(m\). The original incidence at the second center has phase one. Multiple scattering corrects this source field there by \(O_{C^m}(L^{-2})\): transfer between the two fixed-size balls has operator norm \(O(L^{-1})\) by the kernel bounds, and the isolated-ball boundary solution operators are bounded. The convergent geometric series of transfers justifies the stated fixed-order error, including scattering of the additional local plane by the first ball.

For completeness, the isolated sphere's scattered coefficients in the spherical Bessel basis are \(-(2l+1)i^l j_l'(z)/h_l^{(1)\prime}(z)\). The far amplitude at \(b\cdot d=0\) is \(F_a(b,d)=-z^3/(3k)+O(z^5/k)\) since the dipole vanishes there. The Wronskian gives the trace coefficients \((2l+1)i^l i/(z^2h_l^{(1)\prime}(z))\); hence \(G'(0)=3iz/2+O(z^3)\). The usual convergent power series at zero and the fixed-small-argument factorial large-order bounds justify these leading terms. Both coefficients are nonzero for all sufficiently small fixed \(z\).

At a point with \(n\perp b,d\) the two angular derivative directions of the traces are \(d\) and \(b\). Thus the tangential two-form has leading coefficient \(L^{-1}|G'(0)|^2\Im(e^{ikL}F_a(b,d))\) in the corresponding angular frame. Select arbitrarily large \(L\) with this imaginary part equal to \(|F_a(b,d)|\). For every sufficiently large member of this deterministic sequence the actual two-ball physical wall has rank two on an open patch. The level-set result therefore covers actual higher-rank hard data beyond the hypotheses of Experiment 1.

## Experiment 6. An unrestricted signed matrix for nested hard and soft labels

The ambient one-form \(W=\delta B\) is divergence free and tangent to every soft or hard wall, independent of trace rank. On every hard wall its tangential projection is \(J_H\) by the Helmholtz product identity. Its normal component is zero: the normal term \((\nabla_\nu B)(\nu,\nu)\) vanishes, and the remaining contraction is \(\sum_i B(t_i,S t_i)=0\) in an orthonormal principal frame since \(B\) is tangential there. On a soft wall \(B\) vanishes there and \(\partial_\nu B=\nu^\flat\wedge J_S^\flat\), giving \(W=-J_S^\flat\). Consequently the **same ambient vector**, computed from the continued field, gives oppositely signed measured moments:

\[
 \operatorname{sym}\int_{\partial D}\nu\otimes W=\sigma_D T,\qquad
 \sigma_D=+1\ \text{for a purely hard obstacle},\quad
 \sigma_D=-1\ \text{for a purely soft obstacle}.
\]

The divergence theorem in an actual nested shell now gives the full signed matrix

\[
 \int_G\operatorname{sym}D W=(\sigma_o-\sigma_i)T .
\]

This is valid at arbitrary trace rank and in every dimension for smooth-up-to-wall solutions, including arbitrary tested \(C^2\) walls in a measured smooth continuation region. Ordinary \(C^2\) obstacles also suffice when the inner obstacle is soft: its zero-trace two-form has \(W^{2,p}\) up to that wall as above, while the common field from the inner obstacle is smooth across the outer wall. For a general high-rank merely \(C^2\) hard inner obstacle the classical bulk assertion requires separate integrability of \(DW\) or appropriate conormal limits; the smooth-collar theorem avoids this issue entirely.

In particular \(N_{\mathrm{switch}}\) changes of homogeneous type in a nested chain require \(2N_{\mathrm{switch}}\|T\|_*\le\int\|\operatorname{sym}D W\|_*\) over the disjoint shells. Choosing the sign of a symmetric test matrix and using the positive part of its contraction can sharpen the test for a known order of labels. Every sufficiently thin measured smooth collar of a pure reference excludes every opposite-label buried rival that contains its inner core. Same-label comparisons instead furnish all the zero integral constraints \(\int_G\operatorname{sym}D W=0\), including hard walls of fully unrestricted rank. Thus a measured region on which some fixed contraction of this strain has a strict sign cannot contain an entire same-label discrepancy shell. These are finite-displacement restrictions.

## Experiment 7. Counting arbitrary higher-rank hard walls on a measured analytic set

On a componentwise mixed competitor, taking absolute values wall by wall in the measured tensor gives \(\int_{\partial D}|W|\,dS\ge\|T\|_*\). Let an arbitrary compact region \(M\) of the measured regular continuation admit a nontrivial analytic scalar \(P\) which vanishes on each tested wall. For every collection of \(N\) pairwise disjoint entire matching boundaries inside \(M\),

\[
 N\|T\|_*\le\int_{M\cap\{P=0\}}|\delta(du\wedge dv)|\,d\mathcal H^{n-1}.
\]

This measure is finite on compact subsets of the region of analyticity: analytic zero sets have locally finite \((n-1)\)-dimensional measure, also obtainable from compact subanalytic stratification and the local volume bounds for compact subanalytic sets. Singular points require no division by \(|\nabla P|\). In dimension two choose the determinant. In dimension three the [Frobenius and real-zonal alternatives](hard-analytic-collar-finiteness.md) give such a scalar for *all* physical mixed columns as explained in the [one-sided isolation proof](one-sided-wall-distance-isolation.md). Thus the count in three dimensions requires neither a prescribed foliation nor a rank condition on the walls. In any dimension use \(P=\Re U\) for soft-only rivals. For general labels one can also test the measured Lie algebra of \(\nabla u,\nabla v\): if some \(n\) finite iterated Lie brackets (including the two original fields) are independent somewhere, their analytic determinant times \(|B|^2\) is nontrivial and vanishes on all hard and soft walls. All iterated brackets of ambient smooth fields tangent on a \(C^2\) wall are tangent, inductively by the local defining function or tangent flows. On soft walls the wedge factor vanishes. This gives a data-selected all-dimensional condition and the same explicit fixed-frequency count.

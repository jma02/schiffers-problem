# Countably many planar Jordan obstacles for one fixed pattern

**Theorem.** For either the sound-hard or the sound-soft boundary condition, fix \(k>0\), one incident plane wave \(e^{ikx\cdot d}\), and one exact complex far-field pattern on \(S^1\). The family of bounded \(C^2\) planar Jordan obstacles giving that pattern is at most countable. For this conclusion no common radius, curvature bound, or phase hypothesis is needed.

## Experiment 1. Encode candidates in countably many chart intervals

First take a class of candidate curves that are single normal graphs in one thin tube about a common \(C^2\) Jordan curve. Denote the heights by \(h\), with the obstacle below its graph in the tube. Pointwise maxima describe the exterior boundary of unions. The exterior of two such obstacles is connected outside their union, since the maximum graph bounds a Jordan obstacle. Thus for two candidates with equal data their fields agree throughout the common exterior.

Fix a candidate \(j\), with exterior \(E_j\) and field \(u_j\). Introduce one real-analytic function \(f_j\) on \(E_j\). For Dirichlet take \(f_j=\operatorname{Re}u_j\); it is nontrivial by the plane-wave asymptotic. For Neumann take

\[
f_j=\det\big(\nabla\operatorname{Re}u_j,\nabla\operatorname{Im}u_j\big).
\]

This determinant is nontrivial. To see it, write \(u_j=e^{ikx\cdot d}+u_j^s\) and denote the far field by \(F\), absorbing its normalization in the leading outgoing term. If \(F\) vanished identically then Rellich would make \(u_j\) a plane wave, incompatible with the Neumann condition at a support maximum in direction \(d\). Choose \(\omega\ne\pm d\) with \(F(\omega)\ne0\). The outgoing expansion and its first derivative give

\[
f_j(r\omega)=k^2r^{-1/2}\operatorname{Im}\big(e^{ikr(1-\omega\cdot d)}F(\omega)\big)
                   \det(d,\omega)+O(r^{-1}).
\]

This has nonzero values along a sequence. The derivative expansion follows from differentiating the outgoing layer representation on a fixed enclosing circle. The far-field normalization and determinant calculation are also given in [the exposed-patch experiment](exposed-patches.md).

If another candidate \(h\) has \(h>h_j\) somewhere, its boundary contains an open arc in \(E_j\) where \(f_j=0\), by equality in the common exterior and the homogeneous boundary condition. In the Neumann case both real gradients are tangent to the arc. We encode every candidate having such an arc by one of countably many labels.

On the open arc choose a point \(p\) where \(f_j\) has the least vanishing order \(a\) along the arc. Analyticity and nontriviality ensure \(1\le a<\infty\). Every derivative of order less than \(a\) vanishes all along the arc. There is a multi-index \(\beta\) of order \(a-1\) with \(g=\partial^\beta f_j\) satisfying \(\nabla g(p)\ne0\). The arc near \(p\) contains a relatively open interval of

\[
M_{j,\beta}=\{x\in E_j:g(x)=0,\ \nabla g(x)\ne0\}.
\]

Indeed this is an embedded one-manifold near every one of its points, and the candidate arc has the same dimension. Fix a countable basis of relatively open intervals on each such one-manifold, using second countability. The arc contains one of the basis intervals. For fixed \(j\) there are countably many labels \((\beta,\text{basis interval})\).

Two candidates containing the same basis interval coincide there with the same interior side, since both are normal graphs over the same curve. Their common exterior is connected and touches the coincident interval. The [planar contact and propagation lemma, section 1](hard.md) now implies that these two Jordan obstacles agree everywhere. Choosing the first label in a fixed enumeration that a candidate contains therefore injects the candidates higher than \(j\) somewhere into a countable set.

**What worked.** The basis of the regular derivative level sets counts arcs even for a determinant having repeated factors or singular points.

**Where a simpler count fails.** Smooth curves themselves form an uncountable class. Local containment in a regular analytic arc becomes a countable label only after shared arcs have been proved to determine a whole candidate in this graph chart.

## Experiment 2. Count all the candidates and all the charts

In one tube let \(\mathcal H\) be all heights giving the prescribed far field. As a subspace of the separable metric space \(C^0(S^1)\), it has a countable dense subset \(\{h_j\}\) if nonempty. Every \(h\in\mathcal H\) other than a pointwise least element satisfies \(h(s)>h'(s)\) for some \(s\) and \(h'\in\mathcal H\). Approximating \(h'\) in the uniform metric gives some \(h_j\) with \(h(s)>h_j(s)\). Experiment 1 counts every such \(h\). The pointwise least element, if it exists, is unique. The fibre within the chart is countable.

For the global statement, consider counterclockwise regular \(C^2\) embeddings \(S^1\to\mathbb R^2\) with the \(C^2\) metric. This space is second countable by separability of ambient \(C^2\), for example using trigonometric polynomial approximations. Each embedding has a thin tubular neighborhood with \(C^1\) nearest-point projection. For a sufficiently small \(C^1\) perturbation of the embedding, projection onto the original curve is still an orientation-preserving local diffeomorphism of degree one, and hence a global diffeomorphism. The perturbed curve is a single graph in that tube after reparametrization. Such graph neighborhoods are open in the \(C^2\) topology and cover all the regular embeddings. Lindelöf's theorem gives a countable subcover. Each image curve in the family belongs to one of the resulting countably many chart families.

**What worked.** Counting within graph charts controls exposure even when global pairs of Jordan curves have trapped common-exterior components. Separability then removes the common-chart assumption.

**Where it stops.** Two distinct isolated obstacles, including a strictly nested pair, are consistent with countability. The theorem gives no procedure for enumerating the candidates from noisy data. The planar propagation lemma and the dimension of the real-gradient determinant zero set both matter.

## Experiment 3. A deterministic second incident direction

For any two distinct members of this countable family, all-direction obstacle uniqueness and analytic dependence on the incident and observation angles imply there is an observation direction at which the far-field difference as a function of incident angle is nontrivial. This real-analytic function on the compact circle has finitely many zero angles. Hence the incident directions that fail to distinguish this pair form a finite set. Taking the union over all pairs gives a countable exceptional set. One additional incident direction outside this set distinguishes *all* candidates for the first pattern simultaneously.

Existence can be seen by a deterministic nested-interval construction. Given an enumeration of the exceptional angles, recursively choose a closed rational subinterval of the preceding interval's interior with diameter at most \(2^{-n}\) that avoids the \(n\)-th angle; the common point avoids them all. For a finite or empty set the choice is immediate. This is an existence argument depending on the first data fibre and its exceptional angles. It provides neither their effective enumeration nor a fixed pair of incidences valid for every possible first pattern.

**What worked.** Countability turns separation of each pair by all-direction data into simultaneous separation by one additional direction. No distribution on shapes or angles enters.

**Where it stops.** The first measurement alone has only been shown to have a countable fibre, and the second direction here depends on that fibre.

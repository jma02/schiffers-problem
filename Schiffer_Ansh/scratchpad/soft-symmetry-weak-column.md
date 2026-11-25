# One weak column for symmetric sound-soft solids in any dimension

Let bounded Lipschitz \(W\subset\mathbb R^N\), \(N\ge2\), have connected exterior. Enclose the closures of the actual admissible sound-soft solids \(D_j\) in \(\bar W\). Neither their boundary regularity constants nor their number of components need be bounded. Let \(k_j\to k>0\), \(d_j\to d\), and suppose the angular \(L^2\) norms of their respective measured single-plane-wave far fields tend to zero.

## Experiment 1. A spectral gap in one symmetry type suffices

Suppose \(W\) and every \(D_j\) are invariant under a fixed finite group \(G\) of Euclidean isometries. Translate its fixed point to the origin. Let \(P_\chi\) be the orthogonal projection onto one complex irreducible isotypic component under this group, formed by the usual finite character average. Assume
\[
 \Phi=P_\chi e^{ikd\cdot x}\not\equiv0,\qquad
 \lambda_{1,\chi}^{D}(W):=
 \inf_{\substack{0\ne v\in H^1_0(W)\\P_\chi v=v}}
 \frac{\|\nabla v\|_2^2}{\|v\|_2^2}>k^2 .
\]
Then \(\operatorname{cap}(\bar D_j)\to0\). Thus a sufficiently weak single column identifies the true obstacle among all admissible sound-soft rivals, by [small-capacity uniqueness](capacity-all-dimensions.md). The rival need not have any group symmetry or lie in the stated enclosure. The threshold is uniform on a compact positive band and closed set of directions on which the two strict hypotheses hold at every limiting pair.

Write \(I_j=e^{ik_j d_j\cdot x}\) and \(\tilde U_j\) for the zero-extended Dirichlet totals. The physical scattered correction for any group copy of the incidence is the same isometric copy of the original correction. Consequently each of the finitely many group copies has the same vanishing far-field norm. Their fixed linear combinations are radiating corrections with small far-field norm, for their own entire incident combinations. This holds, in particular, for \(P_\chi\tilde U_j-P_\chi I_j\) and its finite orbit. Each projected total is still zero on the same actual solids and solves the physical variational equation.

On a sufficiently large group-invariant ball \(B_T\) write \(w_j=P_\chi(\tilde U_j-I_j)\). If \(w_j\) were unbounded in \(H^1(B_T)\), its unit normalization would have a weak limit \(w=0\) in the connected exterior of \(W\), by compactness on the free outer collar, small outgoing far field and Rellich. Since \(W\) is Lipschitz, \(w\in H^1_0(W)\) after zero extension; also \(P_\chi w=w\). The total's exact quadratic energy on \(B_T\) equals its real outer boundary flux, tending to zero after normalization. The normalized entire incident part tends strongly to zero, so lower semicontinuity gives \(Q_k(w)=\|\nabla w\|_2^2-k^2\|w\|_2^2\le0\). The sector gap forces \(w=0\). Strong \(L^2\) compactness and the same vanishing normalized energy contradict unit \(H^1\) norm.

For the bounded sequence the weak correction again vanishes in the exterior. Its outer Cauchy data converge to zero by elliptic compactness on a free collar and propagation to the chosen outer sphere. The identity for the projected Dirichlet total and the cross terms against the entire projected incident then give \(Q_{k_j}(w_j)\to0\). Its weak limit must vanish by the same gap, and its \(H^1\) norm tends to zero. These outer compactness and energy steps are given explicitly in [the separating-carrier audit](soft-separating-carrier-audit.md). Thus each isometric copy of the projected physical total converges strongly on \(B_T\) to the corresponding copy of \(\Phi\).

Define the compact common zero set
\[
 C=\bar W\ \cap\ \bigcap_{g\in G}\{x:(g\Phi)(x)=0\}.
\]
It is group invariant and has zero volume, since \(\Phi\) is nontrivial analytic. Off \(C\) the solids locally have capacity tending to zero. On any compact subset of \(\bar W\) avoiding \(C\) the vector of orbit incidents is bounded away from zero. Use the Euclidean norm of the vector of their strongly vanishing total-minus-limit differences, divided by that positive lower bound and cut off around the compact, as a capacity test; the physical total vector vanishes on \(\bar D_j\). Truncate the cutoff at one.

The complement of \(C\) is connected. To see this, assume it has a bounded component, and let \(A\) be the union of all its bounded components. It is bounded, \(G\)-invariant, contained in \(\bar W\), and \(\partial A\subset C\). The function \(f=\Phi\) on \(A\), zero elsewhere, is compactly supported and \(H^1\). Indeed \(\Phi\) is smooth and zero on \(\partial A\), so its zero extension is Lipschitz on a bounding ball by taking the first boundary point along a segment joining an interior to an exterior point. It belongs to \(H^1_0(W)\) since it vanishes outside \(\bar W\) and \(W\) is Lipschitz. Because multiplication by \(\mathbf1_A\) commutes with the group, \(P_\chi f=f\). Testing the global Helmholtz equation of \(\Phi\) by \(f\) gives \(Q_k(f)=0\), since \(\nabla f=\mathbf1_A\nabla\Phi\) almost everywhere. It is nonzero on an open component by analyticity. This contradicts the very same sector gap.

For the full original fields an unbounded normalization now has a weak limit satisfying Helmholtz through every compact subset of \(\mathbb R^N\setminus C\). To pass the physical weak equation to the limit there, multiply each fixed smooth test by one minus a local physical capacity cutoff of \(H^1\) norm tending to zero. The limit vanishes in the exterior of \(W\) and hence throughout the connected complement of \(C\) by unique continuation. It vanishes almost everywhere since \(|C|=0\). Strong \(L^2\) compactness and the physical flux identity contradict unit normalization. The bounded full fields similarly limit to the nonvanishing incident plane wave almost everywhere on the ball. The full energy identity gives strong \(H^1\) convergence. A final capacity cutoff formed from \(|I-\tilde U_j|\), with \(|I|=1\) on every solid, proves the assertion.

**What worked.** The symmetry-sector gap first recovers a projected physical wave throughout the enclosure. The same gap also excludes every bounded component potentially hidden behind the common nodal set of the recovered waves. **Where it stops.** If the incident wave has zero projection into all gapped sectors, this argument provides no information from those sectors.

## Experiment 2. Explicit cyclic threshold and continuous rotations

Suppose a cyclic rotation of order \(p\ge2\) acts in a two-dimensional coordinate plane and fixes its orthogonal complement. For a ball of radius \(R\) centered on that fixed set take angular character \(m=\lfloor p/2\rfloor\). Its least permissible absolute angular order is \(m\). The least admissible spherical-harmonic degree is therefore \(m\). This is attained by the harmonic homogeneous polynomial \((x_1+i x_2)^m\) or its conjugate according to character sign. Separation in the Dirichlet ball gives its first sector eigenvalue
\[
           \lambda_{1,\chi}^{D}(B_R)=j_{m+(N-2)/2,1}^2/R^2 .
\]
For any incidence with nonzero projection into the rotation plane, the character projection is nonzero. Its finite character average is a finite combination of distinct exponential plane waves whose coefficients are all nonzero. The sufficient single-wave criterion is consequently
\[
            kR<j_{\lfloor p/2\rfloor+(N-2)/2,1}.
\]
It is uniform on positive compact bands under a fixed strict gap and on compact sets of directions away from the fixed subspace. No prior size, symmetry, shape or component count enters on the soft rival. Continuous rotational symmetry of the actual solid supplies arbitrarily large \(p\), hence this conclusion for **any** fixed ball and **any** compact positive frequency band for incidence with nonzero rotating-plane component.

**What worked.** An explicit high angular character sees the plane wave throughout the permitted incidence set. Its first Dirichlet eigenvalue grows without bound with symmetry order. **Where it stops.** Incidence in the fixed subspace populates only the trivial character.

## Experiment 3. A group-free higher-index enclosure criterion

Suppose \(q\) distinct directional axes modulo sign supply weak columns on the sequence, through symmetry or independent measurements. If \(\lambda_{q+1}^{D}(W)>k^2\), with eigenvalues counted with multiplicities, then \(\operatorname{cap}(\bar D_j)\to0\), also in any \(N\ge2\). The \(q=1\) case is the [second-eigenvalue enclosure criterion](soft-planar-weak-column-topology.md).

Among the \(2q\) corresponding real standing corrections, choose at least \(q\) orthonormal coefficient vectors making the correction orthogonal in \(L^2(W)\) to the first \(q\) Dirichlet eigenfunctions of \(W\). Extract their independent limits. For each such standing correction the preceding normalized and bounded arguments apply using this orthogonal complement's spectral gap. A real part of an outgoing wave is an outgoing wave with small far field plus an entire correction with vanishing local \(C^1\) norm, by the real spherical-harmonic expansion in the separating-carrier audit. We obtain strong convergence to \(q\) independent real incidences spanning a space \(L\) of finite plane-wave combinations. The bounded common zero set \(C\) in \(\bar W\) of this space has zero volume and leaves only locally vanishing capacity away from it.

If \(\mathbb R^N\setminus C\) had a bounded open component \(A\), \(s\mathbf1_A\) would be compactly supported \(H^1\) for every \(s\in L\), by the boundary vanishing used in Experiment 1. The coordinate-multiplier argument of [Experiment 10 in the planar study](soft-planar-weak-column-topology.md) now excludes \(\dim L=q\) independently of dimension. Choose generic directions \(v,w\) so the ratios \((w\cdot d_l)/(v\cdot d_l)\) are distinct and all denominators and numerators are nonzero. This is possible for every finite set of pairwise nonparallel axes: after choosing admissible \(v\), the bad \(w\) are in finitely many proper hyperplanes. The slab indicator argument for a single standing plane wave applies unchanged in \(N\ge2\). The remaining proof of full-field boundedness and small capacity is that of Experiment 1.

**What worked.** Several strong standing phases have a common zero set whose bounded portions cannot enclose any open set once their dimension reaches the number of incident axes. **Where it stops.** A fixed enclosure is used to obtain the strong projected corrections even for planar sequences with arbitrarily many obstacle components.

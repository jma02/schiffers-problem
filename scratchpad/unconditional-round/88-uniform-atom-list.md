# One enclosure for a traveling plane with a bounded family of diffuse illuminations

Fix a nonempty bounded sound-soft \(C^2\) solid \(K\subset\mathbb R^n\), \(n\ge2\), with connected exterior. Use normalized surface measure \(\sigma\) on \(S^{n-1}\). Let \(0<k_-\le k\le k_+<\infty\), \(d\in S^{n-1}\), and prescribe the incident field
\[
 p(x)=e^{ikd\cdot x}+
       \int e^{ik\theta\cdot x}g(\theta)\,d\sigma(\theta)
       +\int e^{ik\theta\cdot x}\,d\nu(\theta).
 \tag{1}
\]
Here \(g\) ranges over a bounded, uniformly integrable family in \(L^1(\sigma)\), and \(\nu\) is any complex measure with \(\|\nu\|_{\rm TV}\le q\) for a fixed \(q<1\). For example \(g\) can range over an arbitrary fixed \(L^2\) ball. Uniform integrability means that \(\sup_g\int_S |g|\,d\sigma\to0\) as \(\sigma(S)\to0\). The diffuse term can have norm larger than the traveling atom.

There is one finite \(R\), depending only on \(K,[k_-,k_+],q\) and the bounds on the density family, with all the following properties.

* The native total \(U_K=p+w_K\) has no \(C^1\) zero hypersurface patch in \(\{|x|>R\}\). This includes patches of arbitrarily small diameter.
* For the single calibrated experiment \((k,p,F_K)\), every matching admissible obstacle and every bounded nonzero chamber of every such obstacle lie in \(\overline B_R\). The same \(R\) works for all inputs in (1).
* Write \(v_k\) for the volume of a ball with first Dirichlet eigenvalue \(k^2\) and \(N_{B}^{<}(t)\) for the strict Dirichlet count of \(B\). Choose \(B=B_{R+1}\). For the full list \(L\) and its connected members \(L_c\),
  \[
  L\le 2^m,\qquad L_c\le 1+m,\qquad
  m=\min\left\{\left\lceil\frac{|B_R|}{2v_{k_+}}\right\rceil-1,\
               \left\lfloor\frac{N_B^{<}(k_+^2)}3\right\rfloor\right\}.
  \tag{2}
  \]
  The sharper single-chamber volume \(W_{n,k_+}>2v_{k_+}\) can replace \(2v_{k_+}\). The estimate counts obstacles matching each particular illumination and its own column. Moreover, the physical far-field norms \(\|F_K\|_{L^2(S^{n-1})}\) have a positive lower bound throughout this entire family.

For each individual smooth-density correction without an extra measure, decay of its spherical Fourier transform already gives a zero-free exterior depending on that input. The uniform enclosure in (2) requires a different argument. Even uniformly bounded smooth angular densities can produce real zeros escaping to infinity, as shown below. A previous many-plane argument treated escaping wall patches by a local polar-set test. [Earlier confinement argument, section “Recovering a zero wall without assuming the rival has one”](../finite-waves-for-arbitrary-regular-closed-solids.md) The earlier entire-wave theorem excludes an incident zero wall; here a translated limit transfers that exclusion to remote *physical total* walls of the fixed host. [Entire traveling-atom range theorem](../traveling-atom-range.md) · [Single-carrier finite-list proof](../../finite_list_short.tex) · [Third-eigenvalue chamber volume](../third-dirichlet-eigenvalue-finite-list.md)

## Compact limits at distant points

Suppose \(x_j\to\infty\) in norm and take arbitrary allowed experiments indexed by \(j\). Translate by \(x_j\) and multiply the total by \(e^{-ik_j d_j\cdot x_j}\). The traveling part becomes \(e^{ik_jd_j\cdot Z}\). The diffuse densities acquire a unimodular multiplier and keep their uniform integrability. The extra measures acquire the same type of multiplier and keep their variation bound. Pass to a subsequence with \(k_j\to k\), \(d_j\to d\). The modulated densities times \(\sigma\) converge weak-* as measures to \(g_*\,d\sigma\), with \(g_*\in L^1(\sigma)\). Indeed take simultaneous weak-* limits of the measures and of their variations. The variation limit dominates the variation of the first limit. Its mass on any open set of sufficiently small surface measure is uniformly small, by the open-set inequality for positive weak convergence and uniform integrability. Outer regularity implies absolute continuity. The extra measures have a weak-* limit \(\nu_*\) with \(\|\nu_*\|_{\rm TV}\le q\). The integral kernels and their spatial derivatives form compact families of continuous functions of \(\theta\) for \(Z\) in compact subsets of \(\mathbb C^n\) and \(k\) in the chosen band. Thus the translated incident fields converge locally uniformly in complex space.

The translated scattered fields tend locally uniformly to zero, including on every fixed complex ball. Here one uses that the **host** is fixed. On any fixed real ball the incident fields have uniform bounds on every spatial derivative, since the angular measures have bounded variation. The exterior Dirichlet solution operator for the smooth host is continuous locally in \(k>0\) and the incident trace. For instance the outgoing combined-layer boundary operator with nonzero real coupling is invertible at every positive real \(k\) and varies continuously there; compactness gives a uniform inverse bound on the band. Consequently on a fixed sphere strictly enclosing \(K\) the scattered Cauchy data are uniformly bounded. Represent the scattered wave outside this sphere by its Green integral there. For bounded complex \(Z\) and a source point \(s\) on the sphere, the outgoing kernel at \(x_j+Z-s\) has the holomorphic distance branch
\[
 \left[(x_j+Z-s)\cdot(x_j+Z-s)\right]^{1/2}
    =|x_j|+O(1),\qquad |\Im (\cdots)^{1/2}|=O(1).
\]
The large-positive-argument Hankel estimate therefore bounds the kernel and its first source derivatives by \(O(|x_j|^{-(n-1)/2})\), uniformly on each fixed complex ball and the compact positive band. This proves the assertion, and also gives the real uniform scattered decay used below.

Write \(V_j\) for the translated, rephased totals. Their local holomorphic limit and its reflection are
\[
 V(Z)=e^{ikd\cdot Z}+\int e^{ik\theta\cdot Z}g_*\,d\sigma+
                         \int e^{ik\theta\cdot Z}\,d\nu_*,
 \qquad V^\#(Z)=\overline{V(\bar Z)}.
 \tag{3}
\]
The reflected \(V_j^\#\) converge on the same compact sets. No modulus of continuity of the original angular densities or of their modulations is used.

## Why even shrinking hypersurface patches are excluded

In coordinates \(Z=y+td\), the joint complex zeros of (3) have finite fibers over \(y\), and their projection lies in a proper complex analytic subset of the connected tube \(|\Im y|<M\), for some \(M>0\). Recall the proof. Take \(M\) small enough that \(q e^{kM}<1\). At each \(t\) take whichever of \(V,V^\#\) has growing atom, of modulus \(e^{k|\Im t|}\). The extra measure costs at most \(q e^{kM}\) times that modulus. The similarly normalized diffuse term tends uniformly to zero as \(|\Im t|\to\infty\) by dominated convergence against \(|g_*|\) at the axial direction. Thus joint roots have bounded imaginary \(t\) on the tube. With imaginary parts bounded, the diffuse transform decays at real infinity, uniformly for the compact family of imaginary shifts, by smooth approximation in \(L^1\) and spherical stationary phase. The same choice of growing atom still dominates the extra measure. The joint zeros in the tube therefore also have bounded real parts. Projection to the tube is proper and has finite fibers (a compact analytic subset of a complex line is finite). Its image is analytic by the proper mapping theorem and misses real \(y\) of large norm. Also neither axial restriction \(V(0,t)\) nor \(V^\#(0,t)\) vanishes identically, by growth at its own end. [Proper projection proof with extra measures](../traveling-atom-range.md)

If the uniform radius failed, choose \(x_j\) on zero patches at distances tending to infinity. In particular \(V_j(0)=0\), whence \(V(0)=0\). Choose \(r>0\) so that \(V(0,t)\) and \(V^\#(0,t)\) are nonzero on \(|t|=r\). On the cylinder \(|y|<s,\ |t|=r\) this remains true with a common positive lower bound after taking \(s>0\) sufficiently small. Choose \(s<M\). It remains true for both perturbed functions for all large \(j\). Fix \(y_*\) with \(|y_*|<s\) outside the proper projected analytic set for the limit. On \(\{y_*\}\times\{|t|\le r\}\) the limit pair has no common root, a condition that persists by compactness and uniform convergence.

For each \(j\) form two monic polynomials in \(t\) whose roots, with multiplicity, are the zeros of \(V_j(y,\cdot)\) and \(V_j^\#(y,\cdot)\) in \(|t|<r\). Their degrees are constant over \(|y|<s\) by the argument principle. Their coefficients are holomorphic in \(y\), since contour integrals of \(t^\ell\partial_t V_j/V_j\) give the power sums and likewise for the reflection. Their resultant is therefore holomorphic and nonzero at \(y_*\).

The translated real wall patch through zero can be restricted to the interior of this cylinder. If it is transverse to \(d\) anywhere, its projection contains a real open subset of the base, and the resultant vanishes there. The identity theorem would make it vanish also at \(y_*\). If \(d\) is tangent everywhere on the patch, the patch locally contains a straight segment parallel to \(d\). In a \(C^1\) wall chart solved for a coordinate perpendicular to \(d\), tangency says its derivative in the \(d\) direction is zero throughout. Such a segment is incompatible with the finite roots on that vertical fiber. These contradictions do not use any lower bound on the radius or on the curvature scale of the patches.

## Passing from the native field to every member of the list

Increase \(R\) to enclose \(K\) strictly. In \(O=\{|x|>R\}\) the real joint zero set of \(U_K\) is real analytic. Its locally finite smooth strata have dimension at most \(n-2\), since a stratum of dimension \(n-1\) would itself supply a forbidden patch and the total cannot vanish on an open ball. Its complement in \(O\) is path connected. For instance in any ball compactly inside \(O\), two nonzero points can be joined through a generic third point by two straight segments: for either endpoint, the cones on the zero strata have \(n\)-dimensional measure zero. Overlapping balls along a path in \(O\) give the general assertion.

For each fixed experiment its diffuse transform tends to zero uniformly at real infinity, its extra measure contributes at most \(q\), and its scattered wave decays. Thus the region sufficiently far out is nonzero. All nonzero points of \(O\) are in the unbounded chamber of \(K\). For a rival \(D\) with the same incidence and far field, Rellich gives equality on the unbounded common exterior. A nonzero path starting beyond both obstacles in the native unbounded chamber cannot first hit \(D\), where the Dirichlet value is zero. Interchanging the candidates identifies their unbounded chambers. Hence \(D\) avoids the dense nonzero portion of \(O\). Regular closedness gives \(D\subseteq\overline B_R\). Both fields now agree on \(O\), and every nonzero point of \(O\) is in their common unbounded chamber. **All** bounded nonzero chambers of every member consequently stay inside \(\overline B_R\). Individual zero points in \(O\) can still belong to the closed complement \(H_F\); they have measure zero there.

The two real quadratures of the total for any member remain independent on every open subset of its connected exterior. Otherwise \(\Re(\gamma U_D)=0\) there for a unit complex \(\gamma\), hence everywhere in the exterior by unique continuation. Take \(x=t_m d\), \(t_m\to\infty\) with \(\Re(\gamma e^{ikt_m})=1\). The diffuse and scattered terms tend to zero while the extra measure contributes at most \(q<1\), a contradiction.

In particular each bounded chamber supports independent real Dirichlet modes at \(k^2\) and a strictly lower ground state. The signed truncation, min–max and Faber–Krahn arguments give \(\lambda_3\le k^2\) and a volume of at least \(2v_k\). All these disjoint chambers and the nonempty material fit inside \(\overline B_R\). Their three-dimensional trial spaces extend by zero to \(B\). Projection of their direct sum onto the strictly lower eigenspaces of \(B\) is injective: a kernel vector would be an enclosure eigenfunction vanishing in the candidate's open material. These facts give both integer budgets in (2). The comparison-tree and connected-list proofs apply to this incidence unchanged: their exterior input is equality on common accessible fluid and a common nonzero chamber at infinity, their interior input is the two independent phases, and each assembled obstacle has the same nonzero scattered pattern. Thus they charge a path of depth \(h\) to \(h\) distinct bounded chambers of one matching carrier. This accounts also for chambers contributed by a discarded candidate during a replacement. [Single-carrier and connected bounds](../../finite_list_short.tex)

To check that the pattern is nonzero uniformly, suppose \(\|F_{K,j}\|_2\to0\). Use the compactness argument at the *fixed* origin, without translating, to obtain convergence on a neighborhood of \(K\) of the incident waves and their derivatives to another field of the form (3). By continuity of the fixed-host direct problem on the compact positive band, the far fields converge to that limit experiment's pattern. Rellich would force its scattered wave to vanish everywhere in the exterior. Its entire incident field would then vanish on a \(C^2\) wall of \(K\), contrary to the entire-wave projection theorem. This proves the positive lower bound.

## Sharp distinctions

Uniform zero-free radius fails for these fixed hosts even with smooth diffuse densities uniformly bounded in \(L^\infty\). Fix \(k,d\), take any \(|x_j|\to\infty\) and set \(h_j(\theta)=e^{-ik\theta\cdot x_j}\). Its incident value at \(x_j\) is one, and the uniform real scattered decay above gives \(U_K[h_j](x_j)=1+o(1)\). For the fixed plane \(U_K[\delta_d](x_j)=e^{ikd\cdot x_j}+o(1)\). By linearity choose
\[
 g_j=-\frac{U_K[\delta_d](x_j)}{U_K[h_j](x_j)}\,h_j .
\]
The native total for \(\delta_d+g_j\,\sigma\) vanishes at \(x_j\) exactly, with \(\|g_j\|_\infty\to1\). Thus codimension and connectedness in the remote region are essential.

At \(q=1\) even the remote hypersurface assertion can fail for a fixed nonempty smooth host. A ball centered at the origin and the odd illumination \(e^{ikd\cdot x}-e^{-ikd\cdot x}\) are symmetric and antisymmetric, respectively, under reflection through \(d^\perp\). The physical total is odd by uniqueness, and hence zero on that entire hyperplane outside the ball. A family of extra measures merely satisfying \(\|\nu\|<1\) individually can lose the needed strict margin upon passage to a weak-* limit. The proof above uses a common \(q<1\). Pure smooth Herglotz incidence can even give infinitely many selectable convex walls and a nonzero physical dipole for one fixed host. [Smooth-density infinite list](87-list-count.md)

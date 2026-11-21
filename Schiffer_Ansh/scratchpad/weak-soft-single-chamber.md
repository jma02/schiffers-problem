# A weak soft column excludes a perforated closed chamber even at a simple interior resonance

Fix a bounded connected Lipschitz domain \(\Omega\subset\mathbb R^n,\ n\ge2\), with connected exterior and \(\Sigma=\partial\Omega\). Suppose in a compact positive frequency band all Dirichlet eigenspaces of \(\Omega\) at \(k^2\) have real dimension at most one. For some \(h,\eta>0\), every admissible smooth sound-soft obstacle lying within distance \(h\) of \(\Sigma\) and producing one prescribed plane-wave column of \(L^2\) norm below \(\eta\) is identified among all admissible sound-soft competitors. No bound on the rivals is required. The same \(h,\eta\) apply to all incidence directions in the band.

The quantitative content behind the threshold is a sequential implication: if the tube widths and measured norms tend to zero, the relative \(H^1\) capacities of the true obstacles tend to zero in a fixed containing ball. The [small-capacity uniqueness theorem](capacity.md) then gives the assertion. The constants here are existential. The carrier encloses its entire chamber and has positive capacity. The true obstacle can be disconnected or porous, and its geometry need not converge to the full carrier.

An explicit all-frequency carrier is the boundary of *any* rectangular box whose inverse squared side lengths are rationally independent. Its Dirichlet eigenvalues are the sums \(\pi^2\sum_i m_i^2/L_i^2,\ m_i\ge1\), each simple. The box can have arbitrarily large electrical dimensions, and no restrictions on incidence relative to its faces occur.

There is a symmetry refinement: when the chamber and all true obstacles possess a common orthogonal symmetry group that fixes the incident plane wave, it is enough that the chamber eigenspace *invariant under this group* has dimension at most one. The normalized physical phases in Experiment 1 are invariant. For example, for a planar circular chamber, reflection in a diameter parallel to incidence retains only the cosine from each nonradial angular pair. The radial modes are simple, and distinct integral Bessel orders have no common positive zero. Thus arbitrary mirror-symmetric perforations of a closed circular carrier permit the same one-column smallness certificate at every finite frequency, against unrestricted soft rivals. Place the reflection center at the chosen disk center; it fixes the traveling wave without any constant phase change.

## Experiment 1. A bounded real phase at a simple resonance

Take a candidate sequence \(K_j\) in neighborhoods of \(\Sigma\) with widths going to zero and with \(\|F_j\|_2\to0\). After subsequences suppose \(k_j\to k,\ d_j\to d\), and let \(u_j\) be the zero-extended physical total fields. On a measuring ball \(B\) whose boundary has a fixed free collar form the real two-by-two \(H^1(B)\) Gram matrix of \(\Re u_j,\Im u_j\).

Each real linear combination \(v_j=\Re(c_j u_j)\) individually has a radiating representation with a small entire correction to its known incident standing wave. In the normalization \(F_j(\omega)=\widehat q_j(k_j\omega)\) of the physical Dirichlet single-layer charge, put \(c_j q_j=a_j+i b_j\) with real densities. Then \(\|\widehat a_j(k_j\cdot)\|_2+\|\widehat b_j(k_j\cdot)\|_2\le2|c_j|\|F_j\|_2\), by antipodal conjugation. The exterior identity is
\[
 v_j=\Re(c_j I_j)+ i\,\Im S a_j+\Im S b_j - S a_j .
\]
Here \(\Im S a_j,\Im S b_j\) are real regular Herglotz fields with all their local derivatives bounded by \(C|c_j|\|F_j\|_2\) through the smooth kernel \(\Im\Phi_k\). The outgoing term has the same order in far-field norm. This decomposition avoids assuming bounds for the unused real quadrature when passing to limits of a single phase.

If the smaller Gram eigenvalue diverged, diagonalize and normalize the two phases to \(H^1(B)\)-orthonormality. Both complex coefficients \(c_j\) would tend to zero. Their weak global \(H^1(B)\), strong \(L^2(B)\) limits are zero in the unbounded complement of \(\Sigma\): in a fixed free collar the representation above supplies bounded outgoing extensions, the limiting far field is zero, and Rellich and continuation apply. The same representation and free elliptic regularity on a two-sided fixed collar give smooth convergence of the Cauchy data on the measuring sphere. The limits solve Helmholtz in \(\Omega\) since every compact interior subset is eventually clear of the obstacles. Their restrictions lie in \(H^1_0(\Omega)\), by global \(H^1\) and zero exterior trace at the Lipschitz wall.

Testing each real phase with itself and polarizing gives, for the zero extensions,
\[
 \int_B\nabla v_j\cdot\nabla w_j
   = k_j^2\int_B v_jw_j+\int_{\partial B}w_j\,\partial_r v_j .
\]
The corresponding orthonormal Gram matrix therefore converges to \((1+k^2)\) times the real \(L^2(\Omega)\) Gram matrix of the limits. It follows that they are independent Dirichlet eigenfunctions of \(\Omega\) at \(k^2\), contrary to the assumed multiplicity. Thus there is a sequence of unit \(c_j\to c\) whose phases \(v_j\) stay bounded in \(H^1(B)\). Formally, one extracts this subsequence on any subsequence on which capacity is allegedly bounded below; if the smaller Gram eigenvalues have no bounded subsequence, they diverge. The bounded phase limit \(v\) agrees with \(i=\Re(c e^{ikd\cdot x})\) in the exterior and has trace \(i\) on \(\Sigma\).

**What worked.** A real phase can be re-expressed as one outgoing component plus an incident standing wave and an explicitly bounded Herglotz correction. This allows the two physical phases to have completely different amplification factors.

## Experiment 2. A one-phase positive energy defect on the separating sheet

Put \(T=(\Delta+k^2)v\) as a distribution on \(B\). It belongs to \(H^{-1}\) locally and is supported on \(\Sigma\), since \(v\) solves the free equation on both open sides. For every real nonnegative compactly supported smooth \(\chi\),
\[
                      \langle T,\chi v\rangle\ \ge 0 .
\]
Indeed \(\chi v_j\) is an admissible Dirichlet test in the physical exterior, and
\[
 \int\chi(|\nabla v_j|^2-k_j^2 v_j^2)
                  =-\int v_j\nabla\chi\cdot\nabla v_j .
\]
The right side converges by local strong \(L^2\) and weak \(H^1\) convergence. Subtract the weak-limit energy and apply lower semicontinuity to the gradient square. The resulting distribution in \(\chi\) is positive. In this pairing \(v\) can be replaced by \(i\): their difference vanishes outside \(\Omega\), has zero trace on \(\Sigma\), and its interior restriction can be approximated in \(H^1_0(\Omega)\) by compactly supported smooth functions which \(T\) annihilates.

Choose a cutoff equal to one near \(\overline\Omega\). The total mass of this positive measure \(\chi\mapsto\langle T,\chi i\rangle\) is zero, since \(T=(\Delta+k^2)(v-i)\), \(v-i\) is supported in \(\overline\Omega\) and \(i\) is entire Helmholtz. Hence \(T=0\) on every open set where \(i\ne0\). Some relatively open part of \(\Sigma\) has \(i\ne0\): the boundary of a bounded full-dimensional open set cannot be confined to locally finitely many parallel nodal hyperplanes. For example, on each incident-parallel line above an open transverse projection its endpoints would have to lie in those planes; if this happened everywhere, a connected component of the whole boundary would lie in one plane by continuity, impossible for a compact Lipschitz hypersurface. Equivalently, on a connected compact boundary its incidence coordinate takes an interval of positive length. Across a nonzero-trace patch, \(v-i\) solves the free distributional equation and vanishes on its exterior side. Unique continuation across the patch and in the connected chamber gives \(v=i\) everywhere. This step tolerates flat patches where \(i=0\), of positive surface measure and capacity.

The real boundary energy identity for \(v_j\), strong volume \(L^2\) convergence and smooth convergence of the measuring-sphere Cauchy data now give strong \(H^1(B)\) convergence to \(i\). For every fixed \(\epsilon>0\),
\[
     \operatorname{cap}_{B}\big(\overline K_j\cap\{|i|\ge\epsilon\}\big)
                           \longrightarrow0 .                            \tag{1}
\]
Indeed \(v_j=0\) on \(\overline K_j\) and \(v_j-i\to0\) strongly. A smooth compact spatial cutoff equal to one near the obstacles, times \(\min(1,2|v_j-i|/\epsilon)\), is a small-energy trial cutoff equal to one on a neighborhood of the displayed compact set. Individual fields are continuous up to their smooth walls.

**What worked.** The bounded standing phase has the same trace on the entire limiting sheet as its free incident field. The forward Green identity annihilates the total positive defect measure against that trace, then continuation removes the possible interior eigenfunction. This recovers strong convergence of one quadrature even though its partner may initially be unbounded.

## Experiment 3. Material of positive capacity on the nodal planes

Inside a fixed ball containing all supports let \(S\) be the union of the finitely many truncated parallel nodal hyperplanes of \(i\), using truncations outside a slightly larger ball to provide a margin. This compact set has zero volume and connected complement, although its capacity need not vanish. On any compact \(L\) outside \(S\) the obstacles have vanishing capacity locally: at points in the fixed support ball this follows from (1) since the minimum of \(|i|\) on a compact neighborhood missing its zeros is positive.

This capacitary form of concentration suffices for the [nonseparating-carrier argument](soft-small-column-capacity.md). For clarity, if the full complex fields had unbounded \(H^1(B)\), normalize by that norm; otherwise use the unscaled sequence. Weak \(H^1\) and strong \(L^2\) limits satisfy the free Helmholtz equation off \(S\). For any fixed smooth test supported there, multiply it by one minus a capacitary cutoff for the portion of \(\bar K_j\) in a slightly larger compact neighborhood. The modified Dirichlet tests converge in \(H^1\) to the original one. On the outer fixed collar, the limiting incident coefficient and outgoing radiation are known from the representation and the measured vanishing columns. Thus the normalized limit is zero in the connected exterior of \(S\), and is zero almost everywhere since \(S\) has zero volume. As before the energy identity then contradicts norm one. The full physical sequence is consequently bounded. Its weak limit equals \(I=e^{ikd\cdot x}\) outside \(S\) and almost everywhere, and the sphere energy identity gives strong \(H^1\) convergence. A cutoff times \(\Re(1-\bar I_j u_j)\) is one on the solids and has norm tending to zero; the usual small positive rescaling and truncation makes it a capacity test on a neighborhood.

All allegedly capacity-bounded-below subsequences lead to this contradiction. No fixed minimum aperture, perimeter, number of perforations or placement on one particular side of the enclosing wall was used.

**What worked.** The first bounded phase localizes any residual capacity to a finite set of parallel nodal planes. Local capacitary cutoffs then recover a second independent incident quadrature without needing the residual parts to vanish geometrically.

**Where it stops.** If the enclosing chamber has a repeated eigenspace, the two incident quadratures may both blow up along independent trapped eigenmodes. If the material fills an open region, the two traces of a bounded phase need not agree there with its free standing wave. The proof establishes neither a transparent positive volume potential nor its general impossibility.

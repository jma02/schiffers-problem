# Physical discrepancy chambers in a known material shell

Fix one traveling plane wave at \(t=k^2>0\) in any \(n\ge2\). Let two distinct sound-soft solids have bounded smooth walls, connected exteriors \(E_1,E_2\), and the same entire complex far-field column. Write \(U_i\) for their total fields. Both solids are contained in \(\bar W\setminus V\), with \(W\) bounded, connected, Lipschitz and with connected exterior. Initially let \(V\Subset W\) be bounded, connected and Lipschitz. Write \(N_O^{<}(t),N_O^{\le}(t)\) for Dirichlet eigenvalue counts with multiplicities.

## 1. Removing all matching germs gives the chambers needed for a free core

Let \(G\) be the union of **all** connected open components of \(E_1\cap E_2\) on which \(U_1=U_2\) as analytic functions. Rellich ensures that its unbounded component belongs to \(G\). On side \(i\) use the connected open components \(C\) of \(E_i\setminus\bar G\). Every such \(C\) is in \(W\): the open connected exterior of \(W\) is in \(G\), and an open \(C\) cannot meet its Lipschitz boundary without reaching the exterior. Each boundary point of \(C\) lies in one of the closed solids. Indeed any joint fluid point has a neighborhood either in \(G\) or in a single mismatched component. The real and imaginary parts of \(U_i\) vanish on \(\partial C\), by zero physical trace on its own wall or by continuity of matching fields approaching the other wall. Both are nonzero independent real weak Dirichlet eigenfunctions at \(t\) on \(C\). Independence follows by unique continuation in \(E_i\) to the traveling plane wave at infinity. For the \(H_0^1(C)\) assertion, extend by zero into its own solid for finite local \(H^1\) energy. For a real component, the levels \((u-\epsilon)_+\), \((-u-\epsilon)_+\) restricted to \(C\) are compactly supported there by continuity and boundedness, and their difference tends to \(u|_C\) in \(H^1(C)\). Thus the third Dirichlet eigenvalue of \(C\) is at most \(t\), since the connected-domain ground state is simple. Taking individual complex-nonzero chambers here could introduce nodal boundaries inside the proposed free core.

At least one side has a nonempty chamber: an open material difference supplies a ball in one exterior and the other solid, outside \(\bar G\). If \(\lambda_3(W\setminus\bar V)>t\), every existing \(C\) meets \(V\), as otherwise monotonicity would force \(\lambda_3(C)>t\). Since \(\partial C\) is in material, connected \(V\) then lies entirely in \(C\). It is in a single **mismatched component** \(H\) of the joint exterior. Consequently both sides have exactly one chamber, each containing \(V\), and the pair is incomparable. A nested pair has connected joint exterior and no mismatched pocket. The earlier matched-germ volume account is compatible with this proof but integrates physical nonzero chambers instead. [Overlap volume identity](soft-overlap-volume-and-ambiguity.md).

Both spectral inclusions \(V\subset C\subset W\) are strict in the sense needed for *every* eigenvalue. There is an open own-material set in \(W\setminus\bar C\). To get an open subset of \(C\setminus\bar V\), follow a path in connected \(E_i\) from a point of \(H\) to infinity and take its first departure point \(p\in\partial H\cap E_i\). It belongs to the other wall. A sufficiently small smooth-wall chart about \(p\) lies in \(E_i\) and its other-side fluid half is connected, hence lies in \(H\). The chart misses all matched overlap components. A smaller chart thus lies in \(C\), and the other-body material half gives the required open subset, disjoint also from \(\bar V\) by openness. Strict Dirichlet monotonicity for a connected larger domain follows by min-max and unique continuation when the smaller competitor omits an open ball. It applies to nonsmooth and disconnected smaller competitors as well. Hence

\[
           N_W^{<}(t)\ \ge N_C^{\le}(t)\ \ge N_C^<(t)+2
                     \ \ge N_V^{\le}(t)+2.                    \tag{1}
\]

If \(W\setminus\bar V\) is connected, \(\lambda_3(W\setminus\bar V)\ge t\) already forces capture. A \(C\) avoiding \(V\) would be a subdomain of this connected shell omitting an open own-material ball, and hence its third eigenvalue would be strictly higher. Connectedness of the shell matters for this particular endpoint improvement. A shell component empty of own material is possible for a disconnected shell.

## 2. Multiple connected free cores and chamber partitions

Let \(V=\bigsqcup_{j=1}^s V_j\) with disjoint compact closures. Assume \(\lambda_3(W\setminus\bar V)>t\), with equality again allowed for a connected shell. Each physical chamber on either side contains a nonempty collection of complete cores. A core is active just when it lies in a mismatched joint component, independently of the side. For side \(i\), its chambers partition the active indices into nonempty blocks \(S\) of whole cores. The two partitions need not agree. Every chamber \(C_S\) holds opposite open material by the same exit argument for a mismatched component containing one of its cores. Thus

\[
   N_{C_S}^<(t)\ge\max\left(1,\sum_{j\in S} N_{V_j}^{\le}(t)\right).
\]

Adjoin the inactive cores themselves to the union of all chambers on this side. This disjoint open union is inside \(W\) and omits its entire open own material, so its \(\le t\) count is bounded by \(N_W^<(t)\). Adding the individual counts yields for either side, with \(r_i\) chambers,

\[
 N_W^{<}(t)-\sum_{j=1}^sN_{V_j}^{\le}(t)
 \ \ge 2r_i+\#\{S:\ \sum_{j\in S} N_{V_j}^{\le}(t)=0\}.    \tag{2}
\]

For individual block screening let \(W_S\) be the connected component of \(W\setminus\bigcup_{j\notin S}\bar V_j\) containing \(C_S\). If no such component contains every core in \(S\), that block is impossible. The chamber count also requires \(N_{W_S}^{\le}(t)\ge 2+\max(1,\sum_{j\in S}N_{V_j}^{\le}(t))\). Here the upper endpoint uses \(\le\) unless the connected \(W_S\) is known to contain an open subset missed by \(C_S\), in which case \(<\) applies. Among several free cores this can exclude particular candidate partitions even when the global count permits a collision.

## 3. Band stability near whole walls and a fully explicit large-box family

For a smooth bounded connected domain \(\Omega\) with connected exterior take outer and inner parallel wall offsets \(W_\epsilon,V_\epsilon\). For sufficiently small \(\epsilon\) these retain the required topology. The volume of the shell tends to zero, so its first eigenvalue tends to infinity by Faber–Krahn. Its two bounding domains have individual Dirichlet eigenvalues converging to those of \(\Omega\), for example by the near-identity collar diffeomorphisms transporting Rayleigh quotients. Equation (1) requires an integer \(j\ge1\) with

\[
                      \lambda_{j+1}(W_\epsilon)<t<\lambda_j(V_\epsilon).
\tag{3}
\]

Indeed take \(j=N_{V_\epsilon}^{\le}(t)+1\). Thus if the spectrum of \(\Omega\) has no eigenvalue of multiplicity at least two in the closed prescribed band, no collision is possible for sufficiently small \(\epsilon\), simultaneously throughout this band. There are only finitely many relevant indices. For a disjoint union of separated filled components with connected exterior, a chamber is confined to one connected outer offset, and the argument applies there componentwise (strictness is unnecessary in the compactness limit). A repeated eigenvalue from two separate reference components alone does not obstruct this application. For an arbitrary domain whose exterior has a bounded hole, the hole is not automatically attached to the measured component; use instead a filled outer enclosure and the free-core partition analysis. Merely quoting its own simple Dirichlet spectrum in that case skips a topological step.

For a centered star-shaped \(\Omega\) with positive radial function bounded by \(R\), homothetic offsets \(W=(1+s)\Omega,V=(1-s)\Omega\) make (3) particularly simple. Two consecutive Dirichlet levels of \(\Omega\) must lie in the open interval \(((1-s)^2t,(1+s)^2t)\). On radial segments of the shell, the one-dimensional Dirichlet Poincaré inequality with comparison of the extreme weights \(r^{n-1}\) gives

\[
       \lambda_1(W\setminus\bar V)\ \ge
       \frac{\pi^2}{4s^2R^2}\left(\frac{1-s}{1+s}\right)^{n-1}.
\tag{4}
\]

As a concrete Lipschitz reference choose the rectangular box with sides \(L_j=L\alpha^{-(j-1)/2}\), \(\alpha=2^{1/n}\). Its eigenvalues, in units \(\pi^2/L^2\), are \(\mu_m=\sum_{j=1}^n m_j^2\alpha^{j-1}\), \(m_j=1,2,\dots\). They are all simple by irreducibility of \(X^n-2\). For \(T=(KL/\pi)^2\), two distinct levels \(\le3T\) differ in those units by at least \(A^{-(n-1)}\), \(A=\max(1,6T)\). The difference is a nonzero algebraic integer, whose other \(n-1\) conjugates have absolute value at most the sum of the two levels, hence at most \(A\); its integer norm has modulus at least one. For \(s\le1/2\) every level permitted by (3) is \(\le3T\) and their separation is strictly less than \(4sT\). Consequently the explicit bound

\[
 0<s\le\min\left\{\frac1{2A^n},\
        \frac1{2\sqrt{n\,3^{n-1}(1+T)}}\right\}                  \tag{5}
\]

rules out every collision for every individual wave up to \(K\). Indeed \(4sT\le A^{-(n-1)}/3\) by the first bound and (4) exceeds \(K^2\) by the second since \(R\le L\sqrt n/2\). No aperture or component-count restrictions are used. The measured obstacles in this box-wall tube remain arbitrary admissible smooth solids. Exact low-order enumeration can replace the coarse algebraic-integer spacing in (5) by an appreciably larger certified width.

The [planar enumeration](soft-wall-box-spectrum-check.py) uses integer sign comparisons for \(a+b\sqrt2\). It enumerates all levels through \(9T/4\), then checks (3) for each adjacent pair throughout the band and (4) for the shell. The following are the largest certified widths on a grid of step \(10^{-10}\) for these two particular tests, using the conservative circumference-radius bound \(R\le L\sqrt2/2\).

| \(KL/\pi\) | Levels checked | Homothety parameter \(s\) |
| ---: | ---: | ---: |
| 5 | 31 | 0.0008190414 |
| 10 | 135 | 0.0000849391 |
| 20 | 568 | 0.0000122795 |
| 40 | 2324 | 0.0000013763 |

**What worked.** Both endpoints in the spectral count are strict in the favorable direction. The mismatched overlap supplies an open opposite-material region inside each chamber, even when the physical fields disagree behind several contacts. Core partitions give an independent necessary condition per chamber, and quantitative spectral gaps produce pairwise identification at unbounded electrical sizes with a decreasing guaranteed tube thickness.

**Limits.** These are pairwise theorems within the specified material shell. At a limiting genuine doublet the two physical quadratures can occupy exactly the available two-dimensional space. Counting alone does not rule out that limiting case, nor are arbitrary single-wave rivals known from this argument to lie in the prior shell.

## 4. Single-sided layers at an arbitrary prescribed frequency, including exact multiple resonances

For each fixed positive \(t\), *every* smooth filled \(\Omega\) as in §3 admits a thin enough inner layer and a thin enough outer layer which are each pairwise one-wave injective for all incident directions. This includes the case where \(t\) is a Dirichlet eigenvalue of \(\Omega\) of any multiplicity. For the inner layer use \(W=\Omega,V=\Omega_{-\epsilon}\). Every eigenvalue of the inner offset exceeds its counterpart for \(\Omega\) by strict domain monotonicity and converges to it as \(\epsilon\downarrow0\). Hence \(N_V^{\le}(t)=N_\Omega^<(t)=N_W^<(t)\) eventually. For the outer layer use \(W=\Omega_{+\epsilon},V=\Omega\). Every eigenvalue of the outer offset is strictly smaller and converges to the corresponding eigenvalue of \(\Omega\), so \(N_W^<(t)=N_\Omega^{\le}(t)=N_V^{\le}(t)\) eventually. Either equality contradicts the necessary gap (1). The layer-only shell eigenvalue condition is uniform by its vanishing volume. A finite set of wavenumbers is covered by taking the smallest width.

The same prior permits the side to be unknown if each whole candidate lies on one side. A candidate entirely inside the wall and one entirely outside it have disjoint interiors and cannot generate the same nonzero plane-wave column. Indeed if two closed solids have disjoint interiors and the same exterior field, each individually smooth wall in the other fluid can be crossed using the other candidate's analytic field. The rigorous overlap theorem includes boundary contact and proves that equal-data candidates have overlapping interiors. The same-side cases were just proved. [Soft overlap theorem](fiber-extrema.md).

For a full continuous band the distinction reappears. For an inward-only layer (3) reads \(\lambda_{j+1}(\Omega)<t<\lambda_j(\Omega_{-\epsilon})\); near an isolated limiting doublet only the frequencies strictly *above* it can satisfy the test for sufficiently small \(\epsilon\). For an outward-only layer the potential frequencies are strictly *below* it. The doublet frequency itself is excluded on both one-sided priors, although the two-sided prior from §3 can straddle it.

## 5. Linearly thick films near every reference throughout a whole band

Fix a bounded positive-frequency band up to \(K\). For **every** smooth filled connected reference \(\Omega\), including those with high-multiplicity Dirichlet eigenvalues in the band, there exists a smooth sign-changing real wall velocity \(g\) and \(\eta>0\) with the following property. For every sufficiently small \(\epsilon>0\), allow all physical material anywhere in the film between the two normal graphs of heights \(\epsilon(g-\eta)\) and \(\epsilon(g+\eta)\) over the original boundary. The one-wave map on that entire material class is injective for each \(0<k\le K\) and all incident directions. Both its width and the displacement of its center are of order \(\epsilon\); any fixed reference doublets are split at that same first-order scale. The actual candidates require no normal graphs, fixed count, or thickness lower bound. The film graph can be made analytically parametrized when the original boundary is analytic by approximating the single smooth speed in a finite smooth norm.

For a Dirichlet eigenvalue \(\lambda\) of multiplicity \(m\), take a real orthonormal eigenbasis and its conormal vector \(q(p)\in\mathbb R^m\) on the boundary. The matrix of first eigenvalue variations at a normal displacement \(f\) is

\[
            H_\lambda(f)=-\int_{\partial\Omega} f(p)q(p)q(p)^T\,dS(p).
\]

This Hadamard identity follows by differentiating the Dirichlet boundary condition, with field derivative trace \(-f\partial_\nu u\), then applying Green's identity against each unperturbed eigenmode; finite-rank spectral projection gives the cluster's first derivative eigenvalues. Smooth wall deformations linear in \(\epsilon\) have analytic pullback quadratic forms in \(\epsilon\) on the fixed space, so every sorted finite cluster has the expansion \(\lambda+\epsilon\mu_j(H_\lambda(f))+O(\epsilon^2)\) for \(\epsilon\downarrow0\). For a fixed resonant \(t\) and prescribed bounding velocities \(a\le b\) with nonsingular \(H_t(a),H_t(b)\), the necessary gap (1) therefore equals \(n_-(H_t(b))-n_-(H_t(a))\) for small positive \(\epsilon\). For the planar unit disk first angular doublet take \(g(\theta)=\cos(2\theta)\) and \(0<\eta<1/2\). The conormals are equal multiples of \(\cos\theta,\sin\theta\). Both matrices for \(g\pm\eta\) have one positive and one negative eigenvalue, so this film crossing both sides of the original circle has gap zero at the exact doublet. Its full-band version below uses a speed splitting every relevant cluster.

There exists one \(g\) making \(H_\lambda(g)\) simple for every cluster in a fixed finite list. Start with any smooth sign-changing \(g_0\). If some repeated eigenvalue of its matrix has eigenspace \(S\) of dimension at least two, project \(q(p)\) onto \(S\). Those projections cannot vanish everywhere on any open boundary patch by boundary Cauchy uniqueness for eigenfunctions of connected \(\Omega\). Select a point with nonzero projection. Its rank-one square is nonscalar on \(S\), so the compression of \(H_\lambda(f)\) is nonscalar for a smooth bump velocity supported close to that point. A sufficiently small nonzero perturbation by \(f\) splits that block into at least two groups while preserving all existing intergroup gaps at all finitely many clusters. Repeat finitely often. The initial strict signs at two chosen points may be preserved throughout. Velocities can even be supported in an arbitrary boundary patch for the splitting stages.

Include all unperturbed clusters through \(K^2\) and the next distinct cluster in this finite construction. Choose \(\eta\) so small that at every repeated cluster, every gap between consecutive eigenvalues of \(H_\lambda(g)\) is larger than \(2\eta\|H_\lambda(1)\|\). Weyl's finite-dimensional bound gives \(\mu_{j+1}(H_\lambda(g+\eta))>\mu_j(H_\lambda(g-\eta))\). Thus for all small \(\epsilon>0\), the \((j+1)\)st level of the outer bounding domain strictly exceeds the \(j\)th of the inner one for these consecutive former cluster levels, with a positive gap of order \(\epsilon\). The same condition for levels originally separated by a nonzero gap follows directly by continuity. The shell's volume tends to zero, and (3) is impossible anywhere in the entire band. This proves the statement.

**Scope.** The speeds \(g\) and the relative thickness \(\eta\) may depend on \(\Omega,K\). The spectral derivatives are calculated entirely at the prescribed reference and no data from additional incidences or frequencies are required to apply the pairwise theorem.

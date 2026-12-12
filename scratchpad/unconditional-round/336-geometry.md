# Two sides of a matching pair must give the same change of a cavity doublet

Suppose two distinct compact regular-closed sound-soft solids with connected exteriors give the same full far field for one prescribed traveling plane at \(k>0\) in dimension \(n\ge2\). In the crossing alternative choose a bounded discrepancy \(Q_i\) for each owner, namely a component of its exterior minus the closure of the unbounded joint exterior containing private material of the other owner. Each supports two independent real Dirichlet eigenfunctions at \(k^2\), the two native quadratures. An open set \(P\subset Q_1\cap Q_2\) can be tested on **both sides at once**. For example \(P\) may be one whole trapped common-fluid component contained in both discrepancies. No smoothness of these sets is needed for the first test, and there is no size bound. Near a screen with one limiting cavity, both discrepancies and a single trapped pocket converge in Dirichlet space to that cavity. An inclusion-minimal pair enclosure can have other, unchanged material components. They do not enter the following comparison. [Discrepancies](312-rough-recovery.md) · [Single-cavity reduction](335-screen-list.md) · [Minimal pair enclosure](../../finite-list/finite_list.tex#L9385)

## A relative matrix inequality on the actual geometry

Fix \(\kappa>0\). On a common enclosing ball's real \(L^2\) space let \(T_V=(-\Delta_V^D+\kappa^2)^{-1}\), extended by zero off \(V\). Use two orthonormal Dirichlet modes of \(P\) spanning a reducing space \(X\) of \(T_P\), and write \(\Pi\) for its orthogonal projection, \(S=I-\Pi\), \(r=(k^2+\kappa^2)^{-1}\). For each side put
\[
 D_i=T_{Q_i}-T_P\succeq0,\qquad A_i=\Pi D_i\Pi|_X,\qquad
 \delta_i=\|D_i\|,\qquad g=\operatorname{dist}(r,\sigma(T_P|_{X^\perp})).
\]
If \(\delta_i<g\), set \(\eta_i=\delta_i/(g-\delta_i)\). A match requires the **same** matrix to satisfy
\[
 (1-\eta_i)A_i\ \preceq\ r I_X-T_P|_X\ \preceq\ (1+\eta_i)A_i
 \qquad (i=1,2).                                                     \tag{1}
\]
For instance, a vector \(v\in X\) with \((1-\eta_1)(v,A_1v)>(1+\eta_2)(v,A_2v)\) excludes the pair. The two \(A_i\) require two screened Poisson loads per discrepancy. The torsion row bound \(\delta_i\le\|(T_{Q_i}-T_P)1\|_\infty\) follows from the positive symmetric difference kernel and Schur's test. When \(P\) consists of the whole common fluid in a discrepancy, its screened-potential upper bound also applies. [Scalar pocket window and row bounds](335-pocket-window.md)

Indeed \(D_i\succeq0\) by the variational principle for nested spaces. The operator \(r-ST_{Q_i}S\) on \(X^\perp\) is invertible with inverse \(B_i\) of norm at most \(1/(g-\delta_i)\). On the \(r\)-eigenspace of \(T_{Q_i}\), projection onto \(X\) is injective by the complementary block equation, and is onto since its domain has dimension at least two. Substitution in the other block gives the exact identity
\[
              rI_X-T_P|_X=A_i+\Pi D_i S B_i S D_i\Pi|_X.             \tag{2}
\]
For \(v\in X\), \(\|SD_iv\|^2\le(v,D_i^2 v)\le\delta_i(v,A_iv)\). This proves (1), including directions where the response is small. The identity (2) only needs invertibility of the complementary block. These statements also test a single discrepancy with a specified core.

## An exclusion from the locations of opposite openings

Consider a sequence with \(k_j^2\to t>0\), all rooms in a fixed ball. Suppose both \(Q_{ij}\) and a common core \(P_j\subset Q_{1j}\cap Q_{2j}\) converge in zero-extended Dirichlet spaces (Mosco) to the same bounded connected room \(P_0\). Suppose \(t\) is an isolated double Dirichlet eigenvalue of \(P_0\). For the opening-location result assume \(P_j\) are smooth images of a smooth \(P_0\) under diffeomorphisms tending to the identity in \(C^3\) on a neighborhood of its closure. There is no requirement of symmetry or bound relating the two rates of convergence or the opening sizes. The open mouths \(Q_{ij}\cap\partial P_j\) may be arbitrarily distributed or numerous; assume they are nonempty. The discrepancy beyond them may have rough boundary. If the original solids also converge in Hausdorff distance to the screen, every compact subset of its sole open cavity eventually misses both solids. A fixed connected smooth inner offset of a smooth cavity then lies in the dominant common pocket by its occupancy on an interior ball. Taking successive offsets sufficiently slowly gives smooth moving cores for the matrix comparison; localizing their mouths is a further geometric condition.

On \(H^1_0(Q_{ij})\) with energy inner product \(b(u,v)=\int(\nabla u\cdot\nabla v+\kappa^2uv)\), let \(u_{ij}\) be the Riesz representative of \(F_{ij}(v)=\int_{\partial P_j}v\,dS\). Off the mouths the trace vanishes, by approximation with smooth tests compactly supported in \(Q_{ij}\). Nonnegative loads and a negative-part test give \(u_{ij}\ge0\). Put \(w_{ij}=b(u_{ij},u_{ij})=F_{ij}(u_{ij})>0\). Pulling back \(u_{ij}\,dS/w_{ij}\) from \(\partial P_j\) gives a **probability measure** \(\mu_{ij}\) on \(\partial P_0\). Take simultaneous weak limits \(\mu_i\) along any subsequence where these exist. In an orthonormal basis of the limiting doublet put
\[
 q(p)=(\partial_\nu f_1(p),\partial_\nu f_2(p))^t,\qquad
 M_i=\int_{\partial P_0}q(p)q(p)^t\,d\mu_i(p).
\]
If both \(M_i\) have positive trace, persistence of matches requires
\[
      \frac{M_1}{\operatorname{tr}M_1}
          =\frac{M_2}{\operatorname{tr}M_2},
 \qquad
     \frac{w_{1j}\operatorname{tr}M_1}{w_{2j}\operatorname{tr}M_2}\longrightarrow 1.       \tag{3}
\]
In particular the closed convex hulls of \(q q^t/|q|^2\) over the two respective limiting sets of mouths, omitting zero conormals, must intersect. Each normalized \(M_i\) belongs to its hull by integration with weights \(|q|^2\). With each owner's mouths shrinking toward one point with nonzero conormal vector, the two sites must give parallel vectors. Thus distinct conormal lines exclude a pair even when the closed-core doublet splits at an independently varying rate. This compares separate attachments. Earlier results estimate the splitting caused by one owner's attachment or by several mouths in a single attachment. [Moving cavity doublets](../moving-pocket-doublets-and-the-direction-of-an-opening.md) · [Separated mouths in one domain](../separated-openings-split-circular-cavity-doublets.md)

For the proof, take the two core eigenfunctions \(f_{bj}\) in the cluster, with eigenvalues \(t_{bj}\). Subselect to obtain a common limiting orthonormal basis and convergence of their conormals uniformly in the boundary charts, by elliptic boundary estimates. Mosco convergence gives norm convergence of all the screened resolvents in the guard ball: weakly convergent unit loads have strongly convergent solutions in \(L^2\) by the common \(H^1_0\) bound, compact embedding and the weak variational equation against recovered tests. Hence \(\delta_{ij}\to0\), while the distance of \(r_j=(k_j^2+\kappa^2)^{-1}\) from the remaining core spectrum stays positive. By (1), the two positive matrices satisfy \(\|A_{1j}-A_{2j}\|=o(\|A_{1j}\|+\|A_{2j}\|)\).

The measures recover the two responses to leading order. Suppress the indices \(i,j\) on \(u,w,F\). The normalized \(u/\sqrt w\) is bounded in the guard's \(H^1_0\). Any weak limit belongs to \(H^1_0(P_0)\) by Mosco and solves the homogeneous screened equation on \(P_0\), by testing with functions compactly supported there, eventually separated from the core walls. Hence \(\|u\|_2=o(\sqrt w)\). The same proof works for arbitrary distributions of mouths along the wall.

For any fixed smooth real \(h\) on the guard let \(u_h\) represent \(v\mapsto F(hv)\). The form obeys
\[
 b(hu-u_h,v)=b(hu,v)-b(u,hv)
            =\int \left(2u\nabla h\cdot\nabla v+uv\,\Delta h\right).
\]
Integration by parts uses the zero-extended functions. It follows that \(\|hu-u_h\|_b=o(\sqrt w)\). In particular \(b(u_h,u_g)=F(hgu)+o(w)\) for fixed smooth \(h,g\), since \(F(|v|)\le\sqrt w\|v\|_b\). For the varying core conormals, choose fixed smooth extensions of the limiting conormals from the smooth wall. Uniform convergence in the charts and the absolute-value bound give \(o(\sqrt w)\) error in each Riesz vector. All of this is valid for a convergent core eigenbasis subsequence.

Finally with \(v_b=(T_{Q_{ij}}-T_{P_j})f_{bj}\), Galerkin orthogonality gives \((A_{ij})_{bc}=b(v_b,v_c)\). Green's formula on \(P_j\) says \(-(t_{bj}+\kappa^2)v_b\) is the Riesz vector of trace integration weighted by \(\partial_\nu f_{bj}\). It follows that
\[
 A_{ij}=(t+\kappa^2)^{-2}\,w_{ij}
     \left(\int_{\partial P_0}q(p)q(p)^t\,d\mu_{ij}(p)+o(1)\right).      \tag{4}
\]
The common basis and the relative estimate after (2) now give (3), independently of the initial relative sizes of \(w_{1j},w_{2j}\). A basis change conjugates both matrices by the same orthogonal matrix.

For one opening per owner, nonparallel conormal pairs are open and dense among pairs of boundary points on any smooth limiting doublet. No nonzero linear combination of the modes can have vanishing conormal on an open wall patch, by zero Dirichlet data and boundary unique continuation. Thus every open patch supplies a nonzero \(q\), and any other open patch supplies one outside its line. In a planar disk an angular-order \(m\) doublet has \(q(\theta)=c(\cos m\theta,\sin m\theta)^t\); the exceptional separations are exactly multiples of \(\pi/m\) for the conormal-line test. An irrational multiple of \(\pi\) excludes simultaneous doublets through every fixed bounded frequency band for sufficiently late indices. For general distributions of mouths at this disk resonance, (3) requires \(w_{1j}/w_{2j}\to1\) and \(\int e^{2im\theta}d\mu_1=\int e^{2im\theta}d\mu_2\), since \(|q|\) is constant. Simple limiting levels cannot support a collision, and the other disk levels have multiplicity two by the integer-order Bessel zero theorem. [NIST, zeros of Bessel functions](https://dlmf.nist.gov/10.21.i)

The parallel case occurs in the actual spectral geometry. Take the shrinking cap at \((1,0)\) attached to the disk and the small vertical stretch that retunes its first angular doublet to exact equality, as in the moving-cavity construction. Reflect this enlarged room across the vertical diameter. The two rooms have the same stretched core, disjoint opposite mouths, and exactly the same repeated eigenvalue at every stage. Their spectra illustrate the remaining case; no equality of scattering data follows. The existence of a common trapped pocket near a general screen does not by itself imply the existence of a smooth moving common core with the stated geometric information on its openings. [Exact retuning construction](../moving-pocket-doublets-and-the-direction-of-an-opening.md)

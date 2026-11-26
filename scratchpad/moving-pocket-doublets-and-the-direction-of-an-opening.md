# A narrow opening can close a pre-existing spectral gap only in one direction

Consider a planar sound-soft discrepancy chamber containing a fluid pocket whose shape may vary along with an opening in its wall. Even if the closed pocket already has two different but nearly equal eigenvalues, a sufficient condition rules out a one-wave match. At the center of the opening both normalized closed-pocket eigenfunctions must have normal derivatives bounded away from zero. The estimate below allows the original eigenvalue gap and opening to shrink independently.

Here is one geometric consequence. Fix a finite band \(0<k\le k_+\), the unit disk as reference, and an axis through its center. Consider smooth pockets \(P\) invariant under reflection across this axis, sufficiently close to the disk as \(C^3\) radial graphs. This includes eccentric ellipses with one axis on the chosen line. The enclosing chamber \(L\) need have no symmetry and may vary with \(P\). Suppose it contains \(P\), meets \(\partial P\) in a nonempty subset of one arc of length at most \(\epsilon\), and on \(O=L\setminus\overline P\) satisfies
\[
        \int_O|\nabla v|^2\ge\mu\int_O |v|^2 \qquad(v\in H^1_0(L)),
        \qquad \mu>k_+^2 .                                           \tag{1}
\]
Assume \(L\) bounded, open, and connected. For each positive disk angular order \(l\) occurring below or at \(k_+^2\), keep the polar angle \(\theta\) of the arc center, measured from the reflection axis, away from the finitely many directions \(\sin(2l\theta)=0\). For sufficiently small \(\epsilon\) and sufficiently small \(C^3\) distance from the disk, the spectrum of \(L\) through \(k_+^2\) is simple. The two smallness thresholds are independent. In particular the pocket's eccentricity may be much larger than the opening strength. The conclusion excludes this chamber from every collision for a single traveling plane wave throughout the band. The two independent real quadratures would require a multiple Dirichlet eigenvalue on \(L\).

## The matrix for a moving pair of pocket eigenvalues

Let \(P\) tend in smooth \(C^3\) boundary charts to a fixed bounded smooth connected pocket \(P_0\). More precisely the charts are induced by diffeomorphisms converging to the identity in \(C^3\) on a fixed neighborhood. Let \(\lambda_0<\mu\) be an isolated double Dirichlet eigenvalue of \(P_0\). Write \(\lambda_1^P\le\lambda_2^P\) for the two levels of \(P\) converging to \(\lambda_0\). At an equality choose any real orthonormal basis in this eigenspace. Otherwise use \(L^2(P)\)-normalized real eigenvectors \(f_1,f_2\) at the respective levels. In both cases let \(q_i=\partial_\nu f_i(p)\) at the center \(p\) of the arc, and put \(q=(q_1,q_2)^{\mathsf T}\).

Write \(\Gamma\) for the carrier arc of length at most \(\epsilon\). Give \(V=H^1_0(L)\) the energy inner product \(b(u,v)=\int_L(\nabla u\cdot\nabla v+uv)\). The strength of the actual opening is
\[
                     w=\left\|v\mapsto\int_{\Gamma}v\,ds\right\|_{V'}^2>0 .
\]
There is no lower width condition. All traces are taken from the pocket. As \(P\to P_0\) and \(\epsilon\to0\), the two eigenvalues of \(L\) in this cluster, in increasing order, are the ordered eigenvalues of the real symmetric matrix
\[
        \begin{pmatrix}\lambda_1^P&0\\0&\lambda_2^P\end{pmatrix}
                             -w\,q q^{\mathsf T}                         \tag{2}
\]
up to additive \(o(w)\) errors. This absolute error remains \(o(w)\) even when \(\lambda_2^P-\lambda_1^P\) is much larger than \(w\). The outside energy bound (1) is uniform. The claim is sequentially uniform in the choice of pocket, arc and attachment under these hypotheses.

For the proof, Dirichlet bracketing on the pocket and a lower comparison with its mixed problem (free on the short arc) and (1) isolate the two levels and give a uniform gap to the rest. For moving pockets pull each mixed problem back to \(P_0\); the energy and mass coefficients converge uniformly. Along a convergent sequence of arc centers, a weak \(H^1\) limit has zero trace away from the limiting point, hence zero trace on the entire boundary. Strong volume compactness and min-max give convergence of each mixed eigenvalue to its Dirichlet value. Direct Dirichlet upper bounds come from zero-extended pocket tests. This argument also works for the first level above any cutoff strictly below \(\mu\) and off the reference spectrum. Boundary elliptic estimates on the charts bound the conormals of the two modes and give them a common modulus of continuity. For example homogeneous Dirichlet boundary estimates and \(C^3\) chart bounds give uniform \(C^{1,\alpha}\) bounds for the fields for some \(0<\alpha<1\).

Let \(U\) be the \(b\)-Riesz vector of unweighted integration on the arc and \(g_i\) that of integration against \(\partial_\nu f_i\). Then \(\|U\|_b=\sqrt w\), and
\[
      \|g_i-q_i U\|_b=o(\sqrt w),\qquad
      b(g_i,g_j)=wq_iq_j+o(w),\qquad
      \|g_i\|_{L^2(L)}=o(\sqrt w).                                   \tag{3}
\]
The first estimate follows by testing absolute values in \(V\) and using conormal continuity. For the last estimate, the positive unit-energy vector \(U/\sqrt w\), extended by zero, is a weak subsolution of \(1-\Delta\) away from the arc. Its \(L^2\) norm is \(O(1/\sqrt{\log(1/\epsilon)})\). This is the planar cutoff estimate in the [separated-opening proof](separated-openings-split-circular-cavity-doublets.md): it uses only that the source lies in a ball of radius \(O(\epsilon)\), a condition preserved in the moving boundary charts. The trace theorem gives \(w=O(\epsilon)\) uniformly.

Extend each \(f_i\) by zero and set \(x_i=f_i-g_i\). With \(Q_a=b-(1+a)(\,\cdot\,,\,\cdot\,)_{L^2(L)}\), Green's formula gives
\[
       Q_{\lambda_i^P}(x_i,v)=(1+\lambda_i^P)(g_i,v),\qquad
       (f_i,g_j)=-b(g_i,g_j)/(1+\lambda_i^P).
\]
In particular if \(\Pi\) is the \(b\)-orthogonal projection onto the actual two-mode cluster of \(L\), the gap and (3) give \(\|(I-\Pi)x_i\|_b=o(\sqrt w)\). Projection onto the cluster changes the \(Q_{\lambda_0}\) and mass matrices of these two vectors by \(o(w)\), by orthogonality for both forms. Before projection their mass matrix is \(I+O(w)\). Their shifted energy matrix has entries
\[
 (\lambda_i^P-\lambda_0)\delta_{ij}
 +\left[1-(1+\lambda_0)\left(\frac1{1+\lambda_i^P}
                           +\frac1{1+\lambda_j^P}\right)\right]b(g_i,g_j)
 -(1+\lambda_0)(g_i,g_j).
\]
The bracket tends to \(-1\). Conjugating the shifted matrix by the inverse square root of the projected mass costs \(O(w)(\max_i|\lambda_i^P-\lambda_0|+O(w))=o(w)\). The projected vectors span the cluster because their mass matrix tends to the identity. Formula (2) follows.

## A condition on every surviving rival

The leading separation in (2) is
\[
 \sqrt{\big[\lambda_2^P-\lambda_1^P-w(q_2^2-q_1^2)\big]^2
                                       +4w^2q_1^2q_2^2}.
\]
Thus \(|q_1q_2|\ge a>0\) separates the two levels uniformly, even when the existing gap and the opening have comparable effects. If the two actual levels coincide, (2) instead requires
\[
          q_1q_2=o(1),\qquad
          \lambda_2^P-\lambda_1^P=w(q_2^2-q_1^2)+o(w).
\]
If \(|q|\) is bounded below along such a sequence, the conormal of the lower closed-pocket mode must tend to zero at the opening, the upper conormal must stay bounded away from zero, and the common value is \(\lambda_1^P+o(w)\). These are simultaneous requirements on a proposed equal-data geometry. On an exactly double closed pocket one can choose a basis making both conormals nonzero whenever the evaluation functional is nonzero.

For the reflection-invariant pockets above, the limiting cosine and sine modes span different parity subspaces. On each such subspace the disk eigenvalue of angular order \(l\ge1\) is simple. Compactness under the reflection-preserving radial parametrizations gives \(C^1\) convergence of the normalized even and odd modes up to signs along subsequences. Their conormals at the opening tend to nonzero constant multiples of \(\cos(l\theta)\) and \(\sin(l\theta)\), respectively. This includes either possible ordering of the two levels. Equation (2) gives uniform splitting at the indicated angles. Simple disk levels stay in one-dimensional clusters by bracketing. There are only finitely many clusters to test on the band.

The energy condition (1) permits arbitrary geometry past the opening. For example, in a buried rival shaped like a nearly closed ring the fluid pocket may be a near-circular ellipse. A sufficiently thin surrounding fluid collar with a Dirichlet outer endpoint on each normal gives (1) by the one-dimensional mixed Poincaré inequality in normal coordinates. The physical obstacle itself need have no reflection symmetry. If the mouth lies at a vanishing conormal of the lower pocket mode, the two scalar alignment conditions above can both hold, and the simplicity proof then leaves that case open.

The exceptional alignment can produce an exact chamber doublet even with a single opening centered at a fixed physical point. At \(p=(1,0)\) take \(B\cup B_t(p)\), where \(B\) is the unit disk and \(t\downarrow0\). Apply the vertical stretch \((x,y)\mapsto(x,(1+s)y)\) to both the pocket and the cap. Reflection preserves even and odd subspaces separately, \(p\) stays fixed, and the thin outside part has an above-band mixed lower bound by radial Poincaré and the near-identity stretch. For an angular-order-one doublet write its circle conormals \(c\cos\theta,c\sin\theta\) in the normalized parity basis. Hadamard's formula on each simple parity branch uses normal velocity \(\sin^2\theta\) and gives the derivative of the closed-pocket odd-minus-even gap as \(-\pi c^2/2\) at \(s=0\). The mouth strength \(w(s,t)\) is \((1+O(s))w(0,t)\): pull back its energy inner product and the arc integration, using nonnegative tests for the norm of the latter. In (2) the correction on the odd branch vanishes to first order because its conormal at \(p\) is zero. For the two parity eigenvalues of the chamber the signed gap is therefore
\[
       -\pi c^2s/2+c^2w(0,t)+o(s+w(0,t)).
\]
This follows in each one-dimensional parity subspace by the same projections as in (2). The gap has opposite signs at \(s=0\) and \(s=Mw(0,t)\) for fixed \(M>2/\pi\). The affine pullback makes each parity eigenvalue continuous in \(s\), so there is an actual crossing at \(s=(2/\pi)w(0,t)+o(w(0,t))\). This is a spectral example. The [three-control construction](three-local-wall-controls-retune-a-single-opening.md) realizes exact doublets in asymmetric physical shells whose one-wave data are demonstrably distinct.

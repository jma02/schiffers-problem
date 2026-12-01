# What vanishing scattering would require at the second enclosure eigenvalue

Let \(W\Subset B\) be a bounded connected \(C^2\) enclosure with connected exterior, inside a ball \(B\subset\mathbb R^n\), \(n\ge2\). The true solids \(K_j\subset\bar W\) are admissible and may have several components. Send one unit traveling plane wave at \(k_j>0\), with possibly varying direction, and measure the full complex patterns \(F_j\). Write \(t=\lambda_2^D(W)\), counting multiplicities. Suppose \(k_j^2\to t\) and \(\|F_j\|_2\to0\). For relative Dirichlet capacity in \(B\),
\[
 \operatorname{dist}\big(\operatorname{cap}_B K_j,
                \{0,\operatorname{cap}_B\bar W\}\big)\longrightarrow0,
 \qquad |K_j|\longrightarrow0.                                      \tag{1}
\]
On any subsequence with capacity bounded below the equilibrium potentials converge strongly to that of the entire enclosure. If \(t\) is simple, a further subsequence of the Dirichlet energy spaces converges to the space obtained by imposing zero trace both on \(\partial W\) and on the interior nodal set of its second mode. The two nodal domains each trap a ground state. These are necessary conditions for a hypothetical sequence.

Consequently, fix a positive lower frequency below \(\sqrt t\). If the true solid has either capacity bounded away from the full enclosure capacity or volume bounded below by a positive constant, sufficiently small one-wave data give uniqueness up to \(k^2\le t+\delta\) for some \(\delta>0\). In the volume case sufficiently small data in this band do not occur. The capacity bound applies only to the enclosed generator; the identification allows all admissible rivals. To prove these uniform assertions take any sequence contradicting them with \(\delta\downarrow0\) and far norms tending to zero. A subsequential frequency limit below \(t\) is covered by the strict second-eigenvalue theorem. At \(t\) use (1) and the small-capacity one-wave uniqueness theorem, uniform on compact positive frequency bands. Positive volume itself precludes vanishing capacity by the Dirichlet Poincaré inequality in \(B\). [Strict band](../../Schiffer_Ansh/scratchpad/soft-planar-weak-column-topology.md) · [Small-capacity identification](../../Schiffer_Ansh/scratchpad/capacity-all-dimensions.md)

## From one normalized phase to the capacity of the whole wall

Pass to a subsequence with capacity bounded below. Rotating the real phase of the incident wave to remove the first enclosure mode and normalizing its native total field in \(H^1(B)\) gives an admissible real field \(v_j\) converging strongly to \(\psi^0\), the zero extension of one nonzero real Dirichlet second eigenfunction of \(W\). This uses the first-mode orthogonality, equality in the second Rayleigh inequality and the inward-dent argument excluding a bounded rotated phase. In particular \(\operatorname{cap}_B(K_j\cap L)\to0\) on every compact \(L\Subset W\cap\{\psi\ne0\}\). Also \(\int_{K_j}|\psi|^2\to0\), since \(v_j=0\) there. An interior eigenfunction has zero set of volume zero, which gives \(|K_j|\to0\). Subsequences with capacity tending to zero have vanishing volume by Poincaré. [Derivation of the phase and its interior concentration](107-first-resonance.md)

On compact interior tests the residuals \(\ell_j=(-\Delta-k_j^2)v_j\) converge strongly in \(H^{-1}\) to
\[
                \ell=(\partial_\nu\psi)\,dS\big|_{\partial W}.
\]
The source in the moving problem annihilates every compactly supported \(H^1\) test vanishing quasi-everywhere on \(K_j\). Take *any* bounded admissible sequence \(z_j\rightharpoonup z\) in \(H^1(B)\). Testing with \(\chi z_j\) for arbitrary \(\chi\in C_c^\infty(B)\) gives \((\partial_\nu\psi)\operatorname{Tr}z=0\) almost everywhere on the wall. The conormal is nonzero surface-almost-everywhere. Indeed \(e^{\sqrt t s}\psi(x)\) is harmonic and Dirichlet on the product wall. Its boundary critical set includes the product of the conormal-zero set with any bounded interval in \(s\); the Kenig–Zhao bound in dimension \(n+1\) gives that product locally finite \((n-1)\)-dimensional measure, hence zero \(n\)-dimensional surface measure. Thus **every such weak limit has zero trace on the whole wall**. [Kenig and Zhao, boundary singular set estimate](https://arxiv.org/abs/2102.07281)

Let \(p_j,p_W\) be the equilibrium potentials of \(K_j,\bar W\) relative to \(B\), equal to one quasi-everywhere on their conductors and zero on \(\partial B\). The bounded admissible functions \(1-p_j\) show that any weak limit of \(p_j\) has trace one on \(\partial W\). Its exterior Dirichlet energy is at least \(\operatorname{cap}_B\bar W\), since one may fill the inside with the constant one. The reverse inequality holds for each \(p_j\) by inclusion. In fact
\[
  \|\nabla(p_W-p_j)\|_2^2=\operatorname{cap}_B\bar W-\operatorname{cap}_B K_j,
\]
by equilibrium orthogonality since \(p_W-p_j=0\) on \(K_j\). This proves (1) and strong convergence. Locally, let \(P\Subset B\) be an open ball meeting the wall. Repeat the residual test with cutoffs supported in \(P\) and the equilibrium potentials of \(K_j\cap\bar P\). Their weak limits equal one in trace on \(P\cap\partial W\), hence quasi-everywhere there by the local zero-trace characterization on a smooth hypersurface. For every compact \(T\subset P\cap\partial W\),
\[
           \liminf_j\operatorname{cap}_B(K_j\cap\bar P)
                                  \ge\operatorname{cap}_B T .
\]
The earlier hard-screen argument for collisions in a ball uses a related test of native fields against arbitrary admissible sequences. Here the strongly convergent normalized second mode supplies a nonzero conormal on the full \(C^2\) enclosure even though the prescribed far field tends to zero. [Earlier ball collision and screen limit](../full-screen-limit-at-the-ball-dipole.md)

## An energy estimate for arbitrary pattern strength

There is also an estimate for patterns of arbitrary size. Given a fixed deficit \(\operatorname{cap}_B K\le\operatorname{cap}_B\bar W-\eta\), with \(\eta>0\), there exist \(C,\delta>0\) such that
\[
  \min_{|c|=1}\|\Re(cU_K)\|_{H^1(B)}\le C(1+\|F_K\|_2)
  \qquad (|k^2-\lambda_2(W)|<\delta).
\]
Indeed, if both phase norms divided by \(1+\|F_K\|_2\) diverged uniformly over unit rotations along a sequence approaching the threshold, take the rotation that kills the first-mode coefficient of the correction. Normalize by its field norm. Its rescaled far norm and incident amplitude both tend to zero, so the exterior limit is zero. The energy identity and orthogonality in note 107 give strong convergence to a nonzero second mode. The residual argument forces full capacity and contradicts the deficit. Around \(\lambda_1(W)\) the same reasoning bounds the full complex norm by \(C(1+\|F_K\|_2)\): a diverging real phase already has a normalized ground-mode limit, without any orthogonality condition. These estimates control energy and by themselves give no list-length reduction for a general measured pattern.

## The two interior regions at a simple second eigenvalue

Return to the weak-column sequence and assume \(t=\lambda_2(W)<\lambda_3(W)\). Every unit real rotation of the native total must diverge in \(H^1(B)\), uniformly in the rotation along the failing subsequence. Otherwise a bounded rotation would have a weak limit equal to its incident standing wave outside \(W\), by the exterior convergence in note 107. Such a wave is nonzero on some patch of \(\partial W\), contradicting the zero trace just proved.

Diagonalize the \(H^1(B)\) Gram matrix of the two real physical phases and normalize the two orthogonal outputs, obtaining \(a_{1j},a_{2j}\). Their incident amplitudes tend to zero. Their exterior limits are zero, their Cauchy traces tend smoothly to zero on the reporting sphere, and the shifted energy form \(Q_j(u,v)=\int_B(\nabla u\cdot\nabla v-k_j^2uv)\) tends to zero on all four pairs by the native Green identity. Along a subsequence their weak limits \(a_1,a_2\) lie in \(H^1_0(W)\). Compactness in \(L^2\) and their orthonormal \(H^1\) Gram matrix give
\[
             (1+t)(a_i,a_l)_{L^2(W)}=\delta_{il}.
\]

Consider any real \(z_j\rightharpoonup z\) as above. Suppose \(z\) has nonzero trace on a regular interior patch of \(\{\psi=0\}\). Select a nonnegative smooth cutoff \(\chi\) supported in a regular interface chart where this happens. The positive part \(v_j^+\) converges strongly in \(H^1(B)\) to \((\psi^0)^+\). Fix \(\rho\in C_c^\infty(B)\) equal to one near \(\bar W\). Integration by parts on the positive nodal domain gives
\[
    Q_t((\psi^0)^+,\chi|z|)
      =-\int_{\{\psi=0\}} |\nabla\psi|\,\chi\,|\operatorname{Tr}z|\,dS<0.
\]
Here \(|z_j|\rightharpoonup |z|\) after extraction, by the uniform energy bound and strong \(L^2\) convergence. It follows that for sufficiently small fixed \(\epsilon>0\),
\[
      g_j=\rho v_j^++\epsilon\chi|z_j|,\qquad
      \limsup Q_j(g_j,g_j)<0.
\]
Indeed the first term has limiting shifted energy zero, the mixed term has strictly negative limit and the last term is bounded times \(\epsilon^2\). The compactly supported \(g_j\) is admissible, so \(Q_j(a_{ij},g_j)=0\) exactly. Its weak limit \(g\) lies in \(H^1_0(W)\), since its two limit terms are supported there. If \(g\) were a combination of the \(a_i\), subtracting that combination at finite \(j\) would give a sequence tending to zero in \(L^2\) with strictly negative limiting upper energy, impossible. The three independent limits would span a nonpositive three-dimensional subspace by lower semicontinuity applied to every fixed combination. This contradicts \(\lambda_3(W)>t\). Thus every bounded admissible weak limit has zero trace also on the regular interior nodal wall.

Put \(S=\partial W\cup\{x\in W:\psi(x)=0\}\). The interior critical nodal set is polar, being locally stratified in codimension at least two by interior analyticity and the harmonic leading term. The zero traces imply zero quasi-everywhere on \(S\). This is the weak-limit condition for Mosco convergence of \(H^1_0(B\setminus K_j)\) to \(H^1_0(B\setminus S)\). For strong recovery first take a smooth compact test avoiding \(S\). The material in its support has vanishing capacity by the first part, so multiplying by one minus a small capacitary cutoff gives admissible strong approximants. Density and diagonal selection give recovery for every element of the limiting space.

The two normalized limiting phases vanish outside \(W\) and on the nodal interface. The two nodal domains of \(\psi\) have first eigenvalue \(t\); \(\psi\) changes sign by orthogonality to the first mode and has only two nodal domains by Courant. Nonpositive shifted energy on their direct sum is therefore zero, so the two phase limits span exactly \(\operatorname{span}\{\psi^+,\psi^-\}\). Equality of the Dirichlet energies gives strong \(H^1(B)\) convergence for both normalized phases.

The enclosure hypothesis and the limit of weak far fields matter. Even this precise description leaves open whether an incident plane can excite both trapped modes while its outgoing pattern tends to zero. It gives no exclusion for an arbitrary nonzero common far field of a hypothetical last pair.

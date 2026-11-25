# A ball and small-capacity additions anywhere in space

Let \(C\) denote inhomogeneous \(H^1(\mathbb R^n)\) capacity, \(n\ge2\). For each \(A<\infty\) there is \(c(n,A)>0\) with the following property. A bounded admissible sound-soft solid \(D\) contains a closed ball \(S\) of radius \(a>0\). Write \(L=\overline{D\setminus S}\). Then
\[
                ka\le A,\qquad C(kL)<c(n,A)
\]
imply that \(D\) is determined among all admissible sound-soft rivals by the complex far field for each single plane wave of wavenumber \(k>0\). The location, diameter, count and clearance of the additions are arbitrary. The additions may be attached to the ball, provided the complete solid is admissible. In particular, for two disjoint balls of bounded electrical radii the smaller electrical radius can be bounded by a positive constant that works for all separations and directions. For an arbitrary number of balls, it suffices that the sum of the capacities of all but the primary, in wavelength-scaled coordinates, is sufficiently small.

For example, if the other balls have scaled radii \(r_i=ka_i<1/2\), one sufficient bound depending only on \(n,A\) is smallness of
\[
       \sum_{i\ne 0}\frac{1}{\log(1/r_i)} \quad(n=2),\qquad
       \sum_{i\ne 0} r_i^{\,n-2}\quad(n\ge3).
\]
This follows from finite subadditivity of capacity. In the plane a logarithmic cutoff decreasing from one at \(r_i\) to zero at \(\sqrt{r_i}\) costs \(O(1/\log(1/r_i))\) in squared \(H^1\) norm. In higher dimensions a smooth cutoff on the ball of twice the radius costs \(O(r_i^{n-2})\).

We use the [global outgoing/Yukawa resolvent decomposition](../Schiffer_Ansh/scratchpad/capacity-all-dimensions.md) and the [radial maximal estimate and local ball reflection](disk-with-small-capacity-additions.md). The latter note proves the bounded-enclosure case without a global background resolvent calculation.

## Small perturbation of the physical field uniformly in satellite location

Normalize \(k=1\) and translate the primary to the origin. In a contrary sequence \(C(L_j)\to0\), pass to convergent radii and directions. If \(a_j\to0\) then \(C(D_j)\le C(S_j)+C(L_j)\to0\), already covered by the diameter-free small-obstacle theorem. Otherwise rescale by \(a_j\) to one fixed ball \(S\) and frequencies \(k_j\to k_*>0\); the bounded rescalings preserve vanishing \(H^1\) capacity. Denote the incident by \(I_j\), the bare ball total by \(V_j\), and the total for \(D_j\) by \(U_j\), extending totals by zero into their own solids.

Set \(Y=(1-\Delta)^{-1}\). With \(k_j\) in a fixed compact positive interval the outgoing free resolvent has a decomposition \(R_j^+=Y+A_j+B_j\). The symbol of \(Y^{-1}A_j\) is
\[
               (1+k_j^2)\int_0^T e^{t(k_j^2-|\xi|^2)}\,dt .
\]
Take \(T>0\) small enough that \(\|A_j\|_{H^{-1}\to H^1}\le1/3\). The symmetric real multipliers \(Y^{-1}A_j\) converge in operator norm as \(k_j\to k_*\). The \(B_j\) are convolutions with the kernels of \(R_j^+-Y\) smoothed by \(e^{Tk_j^2}\) times the heat kernel at \(T\). Their kernels have uniformly bounded derivatives of every fixed order everywhere, converging with derivatives on compact sets. This follows by the Gaussian convolution with the outgoing kernels, locally integrable at the origin and uniformly bounded outside a fixed ball on the compact positive frequency interval. [Resolvent split and kernel estimates](../Schiffer_Ansh/scratchpad/capacity-all-dimensions.md)

For a compact solid \(K\), take the closed Hilbert subspace \(X_K\) of **all** \(H^{-1}\) distributions supported in \(K\), with scalar product given by \(Y\). Write \(X_{D_j}=X_S\oplus M_j\) for its orthogonal decomposition. For \(\tau\in M_j\), every smooth bounded \(f\) with bounded derivatives through order two obeys
\[
       |\langle\tau,f\rangle|\le C_S C(L_j)^{1/2}
                    \|\tau\|_{H^{-1}}\,\|f\|_{C_b^2}.                \tag{1}
\]
To see this, let \(h=f\) on \(S\) and take the exterior decaying solution of \((1-\Delta)h=0\) with that trace. Then \(h\in H^1\), \(Y^{-1}h\in X_S\), and \(h\) is bounded and globally Lipschitz with norm controlled by \(C_S\|f\|_{C_b^2}\). The bound follows from ordinary fixed smooth-sphere Dirichlet estimates, the maximum principle and the free exterior gradient estimate. Orthogonality gives \(\langle\tau,h\rangle=0\). A capacitary cutoff \(\chi_j=1\) near \(L_j\) has \(H^1\) norm at most \(2\sqrt{C(L_j)}\). Test \(\tau\) against \(\chi_j(f-h)\): its pairing equals that against \(f-h\), because their difference vanishes near \(L_j\) and on the whole of \(S\). More explicitly first cut off near infinity outside the compact support of \(\tau\), then cut out a shrinking neighborhood of \(S\). The second approximation converges in \(H^1\) since the Lipschitz difference vanishes on \(S\) and is \(O(\operatorname{dist}(x,S))\). The product estimate gives (1).

In the form \(\langle\tau,R_j^+\sigma\rangle\) on \(X_{D_j}\) the \(Y\)-part is the identity. The two off-diagonal blocks of \(A_j\) tend to zero in operator norm. Indeed the \(H^{-1}\) projections onto \(M_j\) tend strongly to zero on every fixed vector, first for smooth compact test representatives by (1), then by density. The multiplier \(Y^{-1}A_*\) restricted to \(X_S\) is compact: its symbol tends to zero at high Fourier frequency, while the Fourier transforms of the unit ball of compactly supported \(H^{-1}\) distributions in \(X_S\) are uniformly bounded and equicontinuous on every compact frequency ball by cutoff exponential testing. Compactness and norm convergence give the assertion in one direction, and self-adjointness gives the other.

The \(B_j\) off-diagonal blocks also tend to zero, and their \(M_j\)-diagonal block tends to zero. In fact (1) applied to the translated smooth kernels and their first two derivatives gives \(\|B_j\tau\|_{C_b^2}\le C\sqrt{C(L_j)}\|\tau\|\) for \(\tau\in M_j\), using four bounded kernel derivatives. On \(X_S\) a fixed support cutoff gives \(\|B_j\sigma\|_{C_b^2}\le C_S\|\sigma\|\). Testing these two estimates on \(X_S\) by that cutoff and on \(M_j\) by (1) proves the three block claims.

The \(X_S\)-diagonal block is uniformly invertible. At \(k_*\) it is identity plus compact: compactness for the \(A\)-part was just proved, and the smooth integral kernel on the fixed support gives compactness for \(B\). If a charge lies in its kernel, its outgoing potential vanishes in the **whole interior** of \(S\) by testing against supported smooth volume functions. Its \(H^1_{\rm loc}\) trace therefore vanishes, and exterior Dirichlet uniqueness implies its potential is zero everywhere. Applying \(-\Delta-k_*^2\) gives zero charge. This proves invertibility by Fredholm theory even at interior eigenfrequencies. Norm continuity of this fixed-support block follows from the multiplier and local smooth-kernel convergence. The \(M_j\) diagonal block has gap at least \(1-1/3-o(1)\). The two small off-diagonal blocks now give invertibility on \(X_{D_j}\) for large \(j\).

Solve the form equation \(\langle\tau,R_j^+\sigma_j+I_j\rangle=0\) on \(X_{D_j}\). Tests throughout the solid make the total vanish there, and its exterior is the physical solution by outgoing uniqueness. Similarly let \(\sigma_j^S\) denote the bounded bare-ball charges. The incident functional on \(M_j\) tends to zero by (1). Block inversion and the off-diagonal estimates therefore imply \(\|\sigma_j-\sigma_j^S\|_{H^{-1}}\to0\). On all of space we have
\[
          U_j-V_j=H_j+g_j,\qquad
          \|H_j\|_{H^1(\mathbb R^n)}+\|g_j\|_{C_b^1}\longrightarrow0. \tag{2}
\]
Here \(H_j=(Y+A_j)(\sigma_j-\sigma_j^S)\), \(g_j=B_j(\sigma_j-\sigma_j^S)\). The latter bound uses its separate \(X_S\) and \(M_j\) estimates. This gives local \(H^1\) convergence uniformly on every fixed ball while controlling the nonsummable radiating part by its global supremum.

For fixed smooth \(S\) and a compact positive wave band the error in (2) is in fact \(O(\sqrt{C(L_j)})\). The block argument bounds the inverse uniformly. The residual when its equation is tested on the bare charge is the bare total \(V_j\), globally Lipschitz after zero extension, with bounds uniform in illuminations, and zero on all of \(S\). For \(\tau\in X_{D_j}\) test instead against \(\chi_j V_j\), using the same vanishing-on-\(S\) approximation as in (1). This gives residual norm \(O(\sqrt{C(L_j)})\) and hence the same \(H^{-1}\) bound for \(\tau_j=\sigma_j-\sigma_j^S\).

In particular the far-field change is \(O(C(L_j))\), uniformly in the incident direction and receiving direction \(\theta\). Use bilinear distributional pairing here. The far-field difference is the dimensional normalization times \(\langle\tau_j,e^{-ik_j\theta\cdot x}\rangle_{\rm bil}\). The potential \(R_j^+\tau_j\) vanishes on the primary in the weak \(X_S\) sense. Pairing it with the bare charge on \(S\) for reciprocal incidence \(-\theta\), then transposing the symmetric outgoing kernel, gives zero pairing of \(\tau_j\) with that bare scattered field. One can therefore replace the incoming exponential in the Fourier test by the **bare total** for incidence \(-\theta\), which vanishes on \(S\) and has bounded global Lipschitz norm. Multiplication by \(\chi_j\) gives a second factor \(O(\sqrt{C(L_j)})\).

## Hidden volume away from the primary

For a matching \(K_j\), let \(G_j\) be the unbounded joint exterior and \(F_j=\mathbb R^n\setminus G_j\), compact for each \(j\). On \(\partial G_j\) the extended \(U_j\) vanishes by exterior comparison. Fix \(R_1\) so large that \(|V_j|\ge3/4\) for \(|x|>R_1\); the bare-ball far bounds are uniform. There \(|H_j|>1/2\) along \(\partial G_j\) for large \(j\) by (2). On \(|x|>R_1\) set \(\zeta_j=1\) in \(F_j\) and \(\zeta_j=\min(1,3|H_j|)\) in \(G_j\). The exterior formula equals one in a neighborhood of each exposed boundary point because the fields and \(g_j\) are continuous. The bounded function \(\zeta_j^2\) is integrable there and
\[
        \|\nabla(\zeta_j^2)\|_{L^1(|x|>R_1)}
                 \le 18\|H_j\|_{L^2}\|\nabla H_j\|_{L^2}=o(1).
\]
Extend it into the ball by Kelvin inversion in \(|x|=R_1\). The interior gradient integral is bounded by the exterior one, since under the change to the exterior variable \(y\) the extra weight is \((R_1/|y|)^{2(n-1)}\le1\). The traces agree on the sphere; the bounded extension has no distributional point defect at the origin by an elementary shrinking cutoff for \(W^{1,1}\), \(n\ge2\). The whole-space \(W^{1,1}\) Sobolev inequality yields
\[
                         |F_j\setminus B_{R_1}|\longrightarrow0.      \tag{3}
\]

For fixed \(S\) on a compact positive band, the rate after (2) gives the explicit power \(|F_j\setminus B_{R_1}|\le C\,C(L_j)^{\,n/(n-1)}\). The constant can depend on the primary and the band.

If \(K_j\) protrudes, some bounded discrepancy \(C_j\subset F_j\) in the true fluid has a nontrivial Dirichlet mode \(U_j|_{C_j}\). Normalize its zero extension \(e_j=1_{C_j}U_j/a_j\) to \(\|e_j\|_2=1\). Then \(\|\nabla e_j\|_2=k_j\), and \(a_j\) is bounded by (2), (3) and the bounded bare totals. The \(L^2\) norms of \(e_j\) outside \(B_{R_1}\) tend to zero by (3) and the uniform Sobolev embedding bound in some \(L^p,\ p>2\). Hence after subselection \(e_j\to e\) strongly in global \(L^2\), with \(e\) supported in the fixed reporting ball and vanishing in \(S\). The product \(e_j(a_je_j-U_j)=0\) and (2) give \(e(ae-V)=0\) on the bare exterior. If \(a=0\), the bare total \(V\) is nonzero almost everywhere. If \(a>0\), \(ae/V\) is locally \(H^1\) and takes values 0 and 1 on the connected nonzero exterior of the limiting ball; compact support forces it to be zero. Both alternatives contradict normalization. Thus \(K_j\subset D_j\). [Normalized chamber proof](disk-with-small-capacity-additions.md)

If the primary component is shared, the remaining mismatch would support a Dirichlet mode within material of volume at most \(|L_j|\to0\), contradicting Faber–Krahn. Otherwise the nested contact lemma excludes any contact of the rival with that component's wall.

## Local radial comparison without any enclosing sphere

In each fixed annulus \(R<|x|<T_1\), \(R\) the radius of \(S\), the total variation of the physical surface source tends to zero. Indeed test the modulus Kato inequality by \(\eta\chi_j\) with a fixed cutoff \(\eta=1\) throughout this annulus. The norm of \(\eta\chi_j\) tends to zero, and the true fields have a uniform \(H^1\) bound on its fixed support by (2). The annular Poisson source of \(W_j=U_j-V_j\) has small mass as before. The outer trace of \(W_j\) on \(|x|=T_1\) tends to zero in \(L^1\) by (2) and the \(H^1\) trace theorem. Uniform convergence there is unnecessary. On each smaller annulus \(R<|x|<T_2<T_1\), the harmonic extension of the outer trace with zero inner trace is \(o(1)(|x|-R)\) uniformly: its outer-boundary Poisson kernel is smooth away from that boundary and vanishes on the inner sphere. Thus the angular Green maximal bound in the [fixed-enclosure proof](disk-with-small-capacity-additions.md) gives
\[
     \int_{\mathbb S^{n-1}}\sup_{R<s<T_2}
                \frac{|W_j(s\omega)|}{s-R}\,d\omega\ \longrightarrow0.
\]
The angular projection of \(L_j\cap\{R\le|x|\le T_2\}\) has surface measure \(o(1)\) by the radial \(H^1\) cutoff estimate. Use a countable exhaustion in \(T_2\) and diagonal subselection. For almost every direction the required compact segments are eventually ordinary, the exterior quotients converge uniformly there, and no bare divided zero is met on the interior radius. Compact-interval spherical reflection and first-contact exclusion from the unshared wall now give convergence of the physical rival field \(Z_j(r\omega)\to V^*(r\omega)\) for almost every interior point, exactly as in the fixed-enclosure argument. A single segment to a fixed \(r>0\) never needs data from infinity.

There is a global energy identity avoiding any common exterior reporting surface for the rivals. Let \(b_j=Z_j-U_j\), with both totals extended by zero on their respective solids. By containment \(b_j\in H^1(\mathbb R^n)\) has compact support in \(D_j\subset S\cup L_j\). Testing the physical rival weak equation by \(b_j\) gives
\[
                      \|\nabla b_j\|_2^2=k_j^2\|b_j\|_2^2.           \tag{4}
\]
Indeed \(b_j\) vanishes on \(K_j\), and \(U_j=0\) with zero weak gradient almost everywhere on \(D_j\). If \(\|b_j\|_2\) diverges, its unit normalizations are \(H^1\)-bounded and have vanishing \(L^2\) norm off \(S\) by their \(L^p\) bound and \(|L_j|\to0\). In \(S\) they tend to zero almost everywhere by the finite radial comparisons. Rellich compactness contradicts unit norm. Thus (4) yields a globally weakly \(H^1\)-convergent subsequence whose interior limit agrees almost everywhere with \(V^*\) in the punctured ball. Its center is removable for the weak Helmholtz equation by point capacity. This would furnish an entire continuation of the isolated-ball total whose scattered part is entire outgoing, impossible on its Dirichlet sphere. The contradiction establishes the theorem.

## A general reference with a spectral gap

For any fixed admissible smooth reference \(S\) whose bare nonzero exterior is connected at the prescribed wave, (1)–(3) and the normalized chamber argument prove containment of **every** matching rival for all sufficiently small \(C(\overline{D\setminus S})\), regardless of the diameter of the additions. The Yukawa extension in (1) uses the fixed smooth walls of \(S\); the cutoff approximation and fixed-support Fredholm argument are unchanged. The bare far field has the same uniform decay, and the connected nonzero exterior is precisely the condition used in the quotient proof. This part needs no continuation across a wall.

If \(k^2<\lambda_3(S^\circ)\), this containment gives full uniqueness. Indeed an unmatched buried chamber has independent real Dirichlet quadratures at \(k^2\) on a connected domain and a simple ground state; extension by zero gives \(\lambda_3(D^\circ)\le k^2\). In a contrary sequence with vanishing added capacity, \(\lambda_3(D_j^\circ)\to\lambda_3(S^\circ)\). The upper inequality is domain monotonicity. For the lower inequality extract three orthonormal low-energy eigenfunctions, extended by zero. Their \(H^1\) bounds and the vanishing volume of \(D_j\setminus S\) give strong \(L^2\) compactness and weak limits in \(H^1_0(S^\circ)\), by tightness and the smooth boundary. Their three-dimensional span and lower semicontinuity give the reverse min–max bound. The argument is uniform on a compact positive set of wavenumbers and directions if every bare nonzero exterior is connected and every wavenumber lies strictly below the stated spectral threshold.

The threshold depends on the dimension and the upper electrical radius and is qualitative. The proof does not give an all-size criterion for two comparable balls at arbitrary separation.

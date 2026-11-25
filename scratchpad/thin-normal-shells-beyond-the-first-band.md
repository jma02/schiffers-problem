# A matching thin normal shell must contain unboundedly many wavelengths across its width

Let \(K\) be a fixed bounded planar sound-soft Jordan solid with \(C^\infty\) wall, parametrized by arclength \(\gamma(s)\), \(s\in\mathbb R/L\mathbb Z\), with outward unit normal \(\nu\). Let \(D_h\) strictly enclose it with outer boundary
\[
 \gamma(s)+H_h(s)\nu(s),\qquad H_h=h+h^3 W_h(s),
\]
where \(h\downarrow0\) and the periodic \(W_h\) are bounded in each \(C^j\) norm. Then any exact equality of the full complex far fields of \(D_h,K\) for one traveling plane wave of wavenumber \(k_h\) requires \(k_h h\to\infty\). Equivalently, for each fixed \(B<\infty\), all sufficiently small shells in such a family are distinguished from \(K\) by every single wave with \(0<kh\le B\). Directions can vary freely. The fixed inner obstacle may be nonconvex and trapping.

The proof uses finitely many transverse sine modes for each \(B\). Their tangential frequencies can be of order \(1/h\). Thus the assertion includes an unbounded number of ordered shell eigenvalues. For example the min–max principle with the first transverse sine mode and tangential Fourier modes of order at most \(c/h\) places order \(1/h\) shell eigenvalues below \(B^2/h^2\) for any \(B>\pi\).

## Shell reduction to scalar equations with bounded errors

Suppose, to the contrary, a matching sequence satisfies \(kh\le B\). In the shell the physical total of \(K\) has zero trace on both walls by equality with the exterior field of \(D_h\). Normalize this nonzero complex shell eigenfunction to unit \(L^2\) norm. In coordinates \(\gamma(s)+t H(s)\nu(s)\), \(0<t<1\), let \(A=1+\kappa(s)Ht\), using the convention \(\nu'=\kappa\gamma'\). Multiplication of the physical field by \(\sqrt{HA}\) transfers it unitarily to a function \(w\) in the flat cylinder with Dirichlet ends. The transformed Dirichlet form is
\[
 \int A^{-2}\left|w_s-t(H'/H)w_t-
      \left(\frac{H'}{2H}+\frac{tH\kappa'}{2A}\right)w\right|^2
     +H^{-2}|w_t|^2-\frac{\kappa^2}{4A^2}|w|^2 .
\]
Indeed, at fixed physical distance \(r=Ht\), longitudinal differentiation is \(\partial_s-t(H'/H)\partial_t\); the normal derivative term gives the curvature potential by integration by parts and the homogeneous traces.

Put \(D_s=-ih\partial_s\), \(E=(kh)^2\), and \(P_0=D_s^2-\partial_t^2\). For the transformed operator multiplied by \(h^2\) the form gives the differential expression
\[
 P_h=P_0+hD_s T D_s+h^2 R_h,\qquad T=-2\kappa(s)t .
\]
Here \(R_h\) has uniformly bounded coefficients, together with all their unscaled \(s,t\) derivatives, on monomials in \(D_s,\partial_t\) of total order at most two. This follows by expanding \(A^{-2}=1-2h\kappa t+O(h^2)\), \(h^2/H^2=1+O(h^2)\), \(H'/H=O(h^2)\). The curvature multiplication term is \(O(h^2)\) after scaling. Let \(\mathcal H_h^2\) use the \(L^2\) norms of these monomials. Fourier series in \(s\) and the Dirichlet sine series in \(t\) give \(\|w\|_{\mathcal H_h^2}\le C(\|P_0w\|+\|w\|)\). Since \(P_hw=Ew\), absorption for small \(h\) gives a uniform \(\mathcal H_h^2\) bound, and \(\operatorname{dist}(E,\sigma(P_0))\le Ch\). In particular \(kh\ge\pi-o(1)\). The same bound on \(\|D_s^j w\|_{\mathcal H_h^2}\) holds for each fixed \(j\) by differentiating the equation, using the previous lower derivative bounds and absorbing the \(O(h)\) perturbation. For the inductive \(L^2\) term of \(D_s^jw\), use the preceding \(\mathcal H_h^2\) bound. All these estimates concern unit-normalized shell states and require no resolvent bound for scattering outside \(K\).

Choose \(M\) with \(\Lambda_{M+1}=(M+1)^2\pi^2>B^2+1\). Write \(e_m(t)=\sqrt2\sin(m\pi t)\), \(\Lambda_m=m^2\pi^2\), and denote the transverse projection onto modes \(m>M\) by \(Q\). In these modes \(P_0-E\) has uniformly bounded \(L^2\)-to-\(\mathcal H_h^2\) inverse. Applying the projection to \((P_0-E)w=-(hD_sTD_s+h^2R_h)w\) gives \(\|D_s^jQw\|_{\mathcal H_h^2}\le C_jh\), including the \(L^2_s\) trace of its first normal derivative. The trace bound follows from the ordinary one-dimensional \(H^2_t\) inequality. Let \(u_m=\langle w,e_m\rangle_t\) and regard \(u=(u_1,\ldots,u_M)\) as a column. Then
\[
 (D_s^2+\Lambda-E)u+hD_s T_L(s)D_s u=O_{L^2}(h^2),\qquad
 (T_L)_{mn}=-2\kappa(s)\int_0^1t e_m e_n .
\]
This remainder has the same bound after any fixed number of \(D_s\) derivatives, by the tail estimates. \(\Lambda\) here is the diagonal matrix of the \(\Lambda_m\).

Define \(Z_{mm}=0\), \(Z_{mn}=(T_L)_{mn}/(\Lambda_m-\Lambda_n)\) for \(m\ne n\) and put \(v=u+h ZD_s^2u\). This is only a change of approximate amplitudes, for which \(\|D_s^j(v-u)\|=O_j(h)\). The identity \([\Lambda,Z]=(T_L)_{\rm off}\) cancels the off-diagonal first-order term. Indeed \([D_s^2,Z]D_s^2u=O(h)\), and \(D_s^2(D_s^2+\Lambda-E)u=O(h)\) by the preceding equation. Replacing \(D_sTD_s\) by \(TD_s^2\) inside an \(h\)-term costs \(O(h^2)\). The diagonal of \(T_L\) is \(-\kappa(s)\) for every \(m\). Thus each entry solves
\[
 -(a_h v_m')'-p_{m,h}^2 v_m=O_{L^2}(1),\qquad
 a_h=1-h\kappa(s),\qquad p_{m,h}^2=k^2-\Lambda_m/h^2 .
\]
The actual outward conormal of the unit-normalized physical shell field at its inner wall, using the **solid** outward normal, satisfies
\[
 g_h:=h^{3/2}\partial_\nu U_{\mathrm{norm}}\big|_{\partial K}
   =\sqrt2\pi\sum_{m=1}^M m v_m+O_{L^2_s}(h).
\]
Indeed \(w=0\) there, so the multiplier for \(w_t(s,0)\) is \((h/H)^{3/2}\), and the tail trace is \(O(h)\).

## What the interior plane wave detects

There is an open arc of strict support points of positive curvature on \(\partial K\). Choose a farthest point of \(K\) from an interior point. Its enclosing circle supplies a strict supporting tangent and gives curvature at least the reciprocal radius at contact. Local strict curvature and the strict support gap off that local patch give an open arc with the same properties. This uses no global convexity.

Here is the probing property needed on a sufficiently short subarc \(J\) of it. Write \(\tau=\gamma'\). Let real boundary phases \(\psi_{0,h}\) have \(\zeta_h=\psi_{0,h}'\) and its derivatives uniformly bounded on \(J\), \(|\zeta_h|\le1-\epsilon\). Assume \(|d_h\cdot\tau-\zeta_h|\ge\epsilon'\) there. For every \(f\in C_c^\infty(J)\),
\[
                  \int_{\partial K}g_h(s) f(s)e^{-ik\psi_{0,h}(s)}\,ds
                      = O_f(k^{-1}) .
\]
To prove it, the outgoing single-layer potential of \(g_h\) equals \(c_h e^{ikd_h\cdot x}\) throughout \(K^\circ\) by the interior Green representation for the sound-soft total. The fixed interior-point large-argument Hankel estimate and \(\|g_h\|_{L^2}=O(1)\) give \(|c_h|\le Ck^{-1/2}\). For \(s\in J\) set
\[
 a=\zeta_h\tau-\sqrt{1-\zeta_h^2}\,\nu,\quad
 X(s,t)=\gamma(s)+ta(s),\quad \psi(X(s,t))=\psi_{0,h}(s)+t .
\]
Here \(t\) denotes physical ray distance just for this construction. The map is a diffeomorphism in a short fixed collar, \(0<t<t_0\), over a smaller fixed interval, and \(\nabla\psi=a\). Uniformity follows from the positive normal component in modulus and the derivative bounds. Points \(X(s,t)\) lie inside \(K\), while the continuation backwards beyond \(\gamma(s)\) lies strictly outside its supporting half-plane. Thus the only \(y\in\partial K\) on the backward ray from \(X(s,t)\) in direction \(-a(s)\) is \(\gamma(s)\).

Pair the layer with \(\chi(X)e^{-ik\psi(X)}\) compactly supported in this tube, with \(t\) in a fixed compact subinterval of \((0,t_0)\). The plane-wave side is \(O(k^{-N})\) for each \(N\) by integration by parts, owing to the tangential separation and uniform symbol bounds. On the layer side integrate first in \(x=X(s,t)\) against \(\Phi_k^+(x-y)\). The stationary equation for the phase \(|X-y|-\psi(X)\) is exactly the backward-ray condition. For \(y=\gamma(s_0)\) its stationary set is \(s=s_0\), and the phase there is \(-\psi_{0,h}(s_0)\). Write \(n\) for the unit vector perpendicular to \(a\) with \(c=n\cdot\tau=\sqrt{1-\zeta_h^2}>0\). With \(J_t=n\cdot X_s>0\), the second derivative in \(s\) there equals \(cJ_t/t\). Indeed it is \(J_t^2/t-a'\cdot X_s\) and \(J_t=c+t\,n\cdot a'\). The coordinate Jacobian is \(J_t\). Stationary phase in \(s\) and the outgoing Hankel expansion consequently give the inner integral as
\[
 \frac{i}{2k}e^{-ik\psi_{0,h}(s_0)}
       \int\chi(X(s_0,t))\sqrt{J_t/c}\,dt+O(k^{-2}).
\]
Use stationary phase near this set and integration by parts in both \(s,t\) off it. The constants are uniform on the compact integration set, including the source variable \(y\) and the phases used below (which converge smoothly after extraction). Outside the enlarged source arc the inner integral is rapidly decreasing. Taking \(\chi(X(s,t))=f(s)\eta(t)\sqrt{c/J_t}\) with \(\int\eta=1\) gives the stated bound after pairing with the \(L^2\)-bounded density. This directly tests material conormals even for trapping true obstacles.

In fact this calculation gives an \(L^2\) phase-space restriction on the physical conormal of **any one** fixed smooth obstacle, independently of whether it has a rival. Normalize \(g=q/\|q\|_2\) on its boundary. In a local arclength coordinate take a rectangle \(J_0\times I\) whose closure satisfies \(|\eta|<1\) and \(\eta\ne d\cdot\tau(s)\) throughout. Use the linear real phases \(\psi_0(s)=\eta s,\ \eta\in I\). All charts, nonstationary bounds and stationary expansions above are uniform on smaller rectangles. At every order the stationary coefficient on the wall is a smooth function of \(\eta,s\), supported at the feet of the amplitude, times \(e^{-ik\eta s}\). The leading coefficient map has the displayed right inverse. Successively correcting the volume test by powers of \(k^{-1}\) cancels any prescribed number of higher coefficients, uniformly in \(\eta\). The incident factor for this normalization is at most \(C k^{-1/2}\) by the interior Green representation. Thus, for any \(f\in C_c^\infty(J_0)\),
\[
  \sup_{\eta\in I}\left|\int f(s)g(s)e^{-ik\eta s}\,ds\right|
       =O_{N,f}(k^{-N})\qquad\text{for each }N.
\]
By Plancherel the same rapid \(L^2\) estimate holds after applying any tangential Fourier multiplier supported in \(I\) to \(f g\), in the frequency variable divided by \(k\). The factor \(k^{1/2}\) is absorbed by taking one more order. In particular any limiting semiclassical measure of the normalized conormal on a strictly exposed patch, in the open propagating region \(|\eta|<1\), is supported on \(\eta=d\cdot\tau(s)\) for limiting incidence \(d\). No bound on the magnitude of the unnormalized exterior scattering resolvent enters.

## Separating all of the propagating modes

Extract a subsequence so \(kh\) and \(d_h\) converge and each \(p_{m,h}^2\) has a limit in the extended real line. If \(p_{m,h}^2\to-\infty\), testing its scalar equation with \(v_m\) gives \(\|v_m\|\to0\). A channel with \(p_{m,h}^2\) bounded has a uniform ordinary \(H^2_s\) bound by the same equation. At most one channel can have bounded \(p_{m,h}^2\).

For \(p_{m,h}\to+\infty\) (positive square root), set \(\sigma_h(s)=\int_0^s a_h(r)^{-1/2}\,dr\). The elementary Liouville transform and variation of constants on \([0,L]\) give
\[
 v_m(s)=a_h(s)^{-1/4}
       (A_{m,h}^+e^{ip_{m,h}\sigma_h(s)}
           +A_{m,h}^-e^{-ip_{m,h}\sigma_h(s)})+O(p_{m,h}^{-1})
\]
uniformly in \(s\). In fact \(a_h^{1/4}v_m\) in the \(\sigma_h\) coordinate solves the constant-coefficient oscillator with \(L^1\)-bounded forcing, including the bounded geometrical potential times \(v_m\). Its forced solution with zero initial data has sup norm \(O(1/p_{m,h})\). The two coefficients of the homogeneous solution are bounded by \(\|v_m\|=O(1)\), since the two exponentials have uniformly positive Gram minimum on a full interval for large \(p_{m,h}\).

If some fast coefficient stays nonzero in modulus, extract its limit and select the phase \(\psi_{0,h}=\pm p_{m,h}\sigma_h/k\) for that sign. Its tangential slope is uniformly bounded away from one in modulus, since \(p_{m,h}^2/k^2=1-\Lambda_m/(kh)^2\) and \(kh\le B\). Choose a compact subarc inside the strictly curved support arc where the limiting slope differs from \(d_*\cdot\tau(s)\); the latter is nonconstant on every open subarc. The probe integral then selects the limit of that coefficient times \(\sqrt2\pi m\int f\). All other fast phases oscillate away: the opposite sign of the same mode costs \(2p_{m,h}\to\infty\), and the positive frequencies of different fast modes are separated by at least \(c_B/h\), by subtracting their squares. The bounded channel is precompact in \(C^0_s\) and also oscillates away, and evanescent channels vanish in norm. This contradicts the probe estimate with \(\int f\ne0\).

The only remaining possibility is that a single bounded channel \(m\) carries asymptotically all the norm. Its amplitude \(v_m\) tends in \(C^0\), after extraction, to some \(v_*\) of \(L^2\) norm one. In flat \(L^2\) the full eigenfunction converges to \(v_*(s)e_m(t)\). Along a further subsequence \(W_h\to W_*\) smoothly and \(p_{m,h}^2\to p_*^2\in\mathbb R\). Test the original **unscaled** Dirichlet form against \(\phi(s)e_m(t)\). The transverse part after subtracting \(k^2\) is the pairing with \((\Lambda_m/H^2-k^2)\phi e_m\). In the tangential form integrate derivatives off \(w\) onto the smooth test and coefficients, with no boundary term since \(w\) has zero end traces. Its limit is the pairing with \(-\phi''e_m\). This gives
\[
 -v_*''+\left(-2\Lambda_m W_*-\frac{\kappa^2}{4}\right)v_*
        =p_*^2v_* .
\]
Hence \(v_*\) does not vanish on any open interval. The unmodulated test \(\psi_{0,h}=0\) on an exposed arc with \(d_*\cdot\tau\ne0\) now contradicts the conormal convergence \(g_h\to\sqrt2\pi m v_*\) in \(L^2\). This proves the theorem. The proof gives no uniform cutoff when \(kh\) itself grows without bound or when the shell width has an unrestricted leading arclength profile.

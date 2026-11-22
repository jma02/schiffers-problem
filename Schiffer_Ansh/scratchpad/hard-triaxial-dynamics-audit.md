# Audit of the hard triaxial far-angle transport

This checks Experiments 5–6 in [the hard oblique construction](hard-oblique-spheroid-frobenius.md) for the triaxial substitution in [the ellipsoid theorem](hard-ellipsoid-three-dimensions.md). The input includes the separated continuation and linear angular exponential-type estimates on the far exterior sheet, the finite-angle backward and forward exclusions of Experiments 2–4, and the angular trace lemma. The result is conditional on the three measured tests in the ellipsoid theorem. The audit does not eliminate their exceptional frequencies.

## Experiment 1. Compute the lifted gradient even at a complex focal degeneracy

Write \(x=Q(r)\omega,\ \omega\cdot\omega=1,\ Q_i^2=r^2+\beta_i,\ QQ_\ell=r^2 I,\ \partial_\ell=r\partial_r,\ s=d\cdot x,\ q=(I-dd^T)x,\ B=1+|\omega|\). Vector products in derivatives are complex bilinear; all inequalities use Hermitian norms. Put \(W=\omega\cdot Q^{-2}\omega,\ D=r^4W\). For an angular ambient extension \(P(\ell,\omega)\), solve for the Cartesian gradient by requiring its product with \(X_\ell=Q_\ell\omega\) to be \(P_\ell\), and its product with \(Qv\) for \(v\perp\omega\) to be \(P_\omega\cdot v\). This gives
\[
       G=D\nabla_x P=P_\ell X_\ell+r^4\{WQ^{-1}P_\omega
                   -(Q^{-1}\omega)(\omega\cdot Q^{-2}P_\omega)\}.
\]
In particular adding \(c\omega\) to \(P_\omega\) has no effect. The pullback of the scaled gradient vector \(G\) to \((r,\omega)\) has components
\[
       \dot r=rP_\ell,\qquad
       \dot\omega=Q^{-1}\big(G-Q_r\omega\,rP_\ell\big).
\]
These satisfy \(\omega\cdot\dot\omega=0\) identically by holomorphic continuation from \(D\ne0\). Both formulas remain regular at \(D=0\) as long as the \(Q_i\) are nonzero, always so in the far exterior sectors. An analytic vector field tangent on the generic smooth locus of a reduced irreducible component preserves the component under its flow, by the holomorphic vanishing ideal. Crossing \(D=0\) is therefore legitimate, independent of whether physical Cartesian coordinates themselves are valid there.

For \(P=U_\sigma\), \(\sigma=\pm1\), set \(E=e^{\sigma i(s-r)}\). Divide all derivatives by \(e^{\sigma is}\). Angular and log-radial Cauchy estimates on the slightly larger known sector give \(|(P^{sc})_\ell|\le e^{CB}/|E|\), \(|(P^{sc})_\omega|\le |r|^{-1}e^{CB}/|E|\) in this normalization. Since \(Q=rI+O(r^{-1})\), \(X_\ell=r\omega+O(B/r)\), and \(W=r^{-2}+O(B^2/r^4)\), the normalized scattered part of \(G\) is bounded by \(C(|r|B+1+B^2)e^{CB}/|E|\). The incident part is exactly \(\sigma i Dd\). Wherever \(|s_\ell|\asymp |r|B\) and \(|E|\gg e^{CB}\), \(\dot r\ne0\). Projection perpendicular to \(d\) then gives
\[
   |dq/dr|\le |r|^{-1}e^{C'B}/|E| .
\]
Also \(ds/dr=D/(r s_\ell)+O(|r|^{-1}e^{C'B}/|E|)\); the denominator perturbation is absorbed using \(|D|\le C(|r|^2+B^2)\). Consequently for \(\zeta=s-r\) one has
\[
  dr/d\zeta=-1+O(B^{-1}+B/|r|^2+|r|^{-1}e^{C'B}/|E|)
\]
when the error is small. These calculations use no equality among the \(\beta_i\).

**What worked.** The scaled angular velocity itself is regular at \(D=0\); bounding the Cartesian numerator alone would not justify lifting the characteristic.

## Experiment 2. Verify both long characteristic segments

On a fixed real trial meridian \(\omega=bd+he\), \(h^2=1-b^2\). Bounded \(b\) along \(|r|\to\infty\) is excluded by the recorded finite-angle theorems: a forward limit on this meridian has transverse impact \(rh e+O(1/r)\), bounded or uniformly nonisotropic when unbounded. Thus \(B_0\to\infty\). One has \(s_0=r_0 b+O(B_0/|r_0|),\ q_0=r_0 he+O(B_0/|r_0|)\), so \(|s_0|\asymp |q_0|\asymp |r_0|B_0\) and \(|q_0\cdot q_0|\ge c|q_0|^2\). To contradict \(|\Im(s_0-r_0)|>M B_0\) take the sign with \(|E_0|>e^{M B_0}\).

If \(B_0/|r_0|^2>\delta\), move \(r\) horizontally to the right until \(|r|=H=(K|q_0|/\delta)^{1/3}\). Choose \(K\) large enough that \(H>|r_0|\). In the bootstrap \(|q-q_0|<1\), nonisotropy persists. The exact equation with \(x=sd+q\) is a scalar quadratic with matrix \(r^2Q^{-2}=I+O(r^{-2})\). Its two roots are uniformly separated by \(\asymp |q_0|\), with
\[
    s=\pm i\sqrt{q\cdot q}+O(|q_0|/|r|^2+|r|^2/|q_0|).
\]
The same sign persists along the segment. The square-root displacement is \(O(|q-q_0|)\) by nonisotropy. Thus \(s-s_0=O(1+|q_0|/|r_0|^2+H^2/|q_0|)=o(B_0)\); since \(\Im r\) is fixed there is still an exponential margin. The Hermitian norm of \(sd+q\) gives \(B\asymp |q_0|/|r|\) and \(|s_\ell-s|=O(B/|r|)\), hence \(|s_\ell|\asymp |r|B\). Integration of the first slope improves \(|q-q_0|<1\) to \(o(1)\) for \(M\) large, since \(H\) is polynomial in \(B_0\) in this case. The endpoint satisfies \(B_1/|r_1|^2\le C\delta/K,\ B_1\to\infty,\ |r_1|/|q_0|\to0\). When the first stage was unnecessary these last two properties follow directly from \(B_0\to\infty\).

Now use \(\zeta=\zeta_1-v,\ 0\le v\le\epsilon|\zeta_1|\) with \(v\) real, so \(|E|\) is fixed. Bootstrap \(|r-r_1-v|\le v/4,\ |q|\le C|q_0|\). The initial sector and horizontal first move give \(\Re r\ge c(|r_1|+v)\); in particular \(|r|\gtrsim|r_1|\). Also \(s=\zeta+r=s_1+O(v/4)\) has magnitude comparable to \(|q_0|\), since \(|\zeta_1|\asymp |q_0|\). Consequently
\[
 B\asymp |q_0|/|r|,\quad B\gtrsim1/\epsilon,\quad
 B/|r|^2\le C\delta,\quad |s_\ell|\asymp |r|B.
\]
The second slope gives \(|dr/dv-1|<1/5\) with \(\epsilon,\delta\) sufficiently small and \(M\) large. The first slope integrates to \(O(e^{-cB_0}\log(1+|q_0|/|r_1|))=o(1)\), since \(|q_0|/|r_1|\le C B_0\). The path stays inside the slightly widened far sector. It ends at \(|r|\asymp\epsilon|\zeta_1|\) with bounded \(\omega\). There \(R^2=x\cdot x=r^2+\sum_i\beta_i\omega_i^2\), so \(R/r=1+O_\epsilon(r^{-2})\) on the exterior determination, and \(|1-s/R|\gtrsim1/\epsilon\). The backward finite-angle exclusion applies. This verifies the claimed bound on physical phase for the original angular-meridian fibers.

**What worked.** The first path controls the physical incident coordinate through a separated quadratic while retaining its imaginary part. The second path leaves the original meridian, but controls both transverse Cartesian components and reaches a genuine bounded physical angular direction.

## Experiment 3. Anchor, angular projection, and return to the rival wall

For triaxial \(Q\) take a sufficiently large fixed power of \((\prod_i Q_i)D\) to clear the finite number of inverse-metric factors in the Frobenius determinant and its first differentiated gradients. On the regular radial cover choose an index with \(\beta_i>0\); multiplying by \(Q_i^{-5M}\) normalizes this factor to one at far bounded angles on the exterior branch. At \(r=0\), when that point is regular on the signed cover, all explicit Cartesian inverse powers of \(r\) can be cleared by the \(Q_i=r\) factors with \(\beta_i=0\). Multiplication only introduces extra divisor components, and the component through the physical curved wall has \(D\ne0\) and \(r\ne0\) on a real patch. The chosen irreducible component survives independently of those factors.

At a fixed meridian anchor \(b_0>1\) near one, \(F_+\ne0\). The two section lifts correspond to signed complex polar angles. A nonidentically vanishing cleared Frobenius symbol admits a nonzero anchor on both lifts after excluding the discrete set of exceptional real meridians and their opposites: choose a Taylor coefficient in polar angle that is nontrivial as an analytic azimuth function, and avoid its zeros. On this anchor and the tilted far strip, normalizing the gradients costs \(\asymp R^{-2} e^{2i(R-s)}\) with nonzero amplitude, their azimuthal bracket component costs \(R^{-3}\) with nonzero coefficient, and the cylindrical-to-Cartesian volume Jacobian contributes \(\rho\asymp R\). Thus \(e^{2i(s-r)}r^4LJ\) has nonzero far limit, since \(R-r=O(1/r)\). The resulting order-one angular Jensen count is unaffected by triaxiality. The actual roots escape bounded angles. At them
\[
  |\Im(r(b-b_0))|/|r(b-b_0)|\le C/|r|+C/|b|=o(1),
\]
using the stage-two bound and the harmless \(O(B/|r|)\) error in \(s-rb\). Hence their inverse squares lie in the shrinking positive-real cone used by the angular trace lemma.

If an irreducible pulled-back divisor contains a real open curved wall piece, its gradient tangencies extend holomorphically from an ordinary maximally totally real patch. If its meridional azimuth were constant on that entire patch it would contain the holomorphic parameter meridian and hence the large forward line, excluded already. Otherwise choose an azimuth-submersive subpatch away from the discrete exceptional directions. For each fixed azimuth its analytic slice curves have constant \(r\); continuity and local finiteness of analytic curve germs give one radial level on each connected real slice. A nonconstant continuous variation of these levels over azimuth would again give the entire forward line by the one-variable identity theorem. Thus \(r\) is constant on the subpatch. The confocal separated Neumann shell test then identifies this level with the true one. Finally, every relatively open patch of nonzero curvature contains a subpiece of the true ellipsoid. Closedness of that ellipsoid puts every nonzero-curvature rival point on it. Local equality of the embedded equal-dimensional surfaces bounds the curvature norm there away from zero, so this locus is closed and open on each compact wall component, forcing full equality.

**Outcome.** The two unbounded-angular transport stages, the degeneracy crossing, and the fixed-meridian normalization all pass after substituting the triaxial confocal metric. This audit assumes the separated continuation and the previously checked finite-angle and trace lemmas. It makes no assertion for the discrete frequencies failing a required measured test.

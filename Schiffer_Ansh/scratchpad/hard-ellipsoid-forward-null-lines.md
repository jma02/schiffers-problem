# A higher-order forward test at exceptional hard-ellipsoid frequencies

Fix the same prescribed incident wave, with \(k=1\) after scaling, and center transverse Cartesian coordinates at the real optical center \(q_0=-\Im(\nabla_\perp F(d)/i)/\Im F(d)\) used in [the oblique Frobenius argument](hard-oblique-spheroid-frobenius.md). Thus the new \(F\) below includes that transverse translation of the center; \(F_-(\omega)=\overline{F_+(\bar\omega)}\), \(F_+=F\). Define the holomorphic coefficientwise real part \(G=(F_++F_-)/2\) on the unit quadric. For a real orthonormal pair \(e_1,e_2\perp d\), put \(h_\pm=(e_1\pm i e_2)/2\). Then \(d+v h_\pm\) are complex unit directions for every \(v\in\mathbb C\).

**Improved fixed-frequency theorem.** In the [three-dimensional hard ellipsoid result](hard-ellipsoid-three-dimensions.md), the nonscalar forward real Hessian hypothesis may be replaced by the weaker condition
\[
             v\longmapsto G(d+v h_+)\quad\text{is nonconstant}. \tag{1}
\]
The conjugate null line has the same property. The other hypotheses (nonzero backscatter and failure of the complex-translated zonal form) are as before. This tests arbitrary finite angular order at the forward pole using the one given measured column. A nonzero quadratic harmonic was sufficient in the earlier result. In particular, a scalar forward Hessian and a nonzero harmonic of any higher order along this ruling still certify the same individual frequency. This conclusion does not establish that (1) holds at every nonspherical frequency.

## Experiment 1. Continue a null terminal line at a large transverse impact

Every ordinary forward bounded-impact piece \(C\) invariant under both total gradients has, in the coordinates of Experiment 4 of the cited Frobenius argument, a terminal transverse line \(L\) through the optical center. This was obtained solely from \(\Im F(d)\ne0\), before using any Hessian condition. Any **nonisotropic** line is already excluded by pumping the phase to a bounded nonforward angular limit as in that experiment. Suppose therefore \(L\) is isotropic; it suffices to treat its equation \(P=q_1+iq_2=0\). Write \(Q=q_1-iq_2\), so \(q=Qh_++P h_-\) and the physical polar radius satisfies \(R^2=s^2+P Q\). Choose \(R\sim s\) at the forward pole. The holomorphic tangency equations with \(s\) as parameter are
\[
 \frac{dP}{ds}=\frac{2(U_\sigma)_Q}{(U_\sigma)_s},\qquad
 \frac{dQ}{ds}=\frac{2(U_\sigma)_P}{(U_\sigma)_s}.
\tag{2}
\]
All derivatives in (2) hold the other physical Cartesian variables fixed.

For each bounded terminal transverse set the characteristic equations are regular in \(t=1/s\) at \(t=0\), owing to the convergent three-dimensional physical scattering expansion and nonzero normalized incident denominator. The graphs obtained by launching the two signs from \(P=0\) at \(t=0\), with \(Q\) free on \(L\), must coincide near the initial regular portion of \(C\). Indeed both fields are tangent to that same regular analytic branch. The opposite characteristic ODE in the first sign's terminal coordinates is regular at \(t=0\), and maps \(\Gamma=L\) into itself there and for all small \(t\), so both characteristics carrying the same terminal line produce the same local surface. Explicitly, the terminal transverse maps have identity derivative at \(t=0\), so both parametrized surfaces are graphs \(P=P_\sigma(t,Q)\) near each finite \(Q\). Equality as holomorphic germs in \(t\) for the initial open interval of terminal \(Q\) extends to every finite \(Q\): each Taylor coefficient of \(P_\sigma(t,Q)\) is an entire polynomial of \(Q\). This follows successively from the bounded-Cartesian compact-kernel expansion (all its coefficients are polynomials in \(P,Q\)), the regular terminal ODE, and the inverse map's derivative one at \(t=0\). Equivalently use holomorphic continuation through overlapping bounded transverse neighborhoods.

Take \(M\to+\infty\) and choose an initial terminal label \(Q=M+\delta\), with bounded \(\delta\). To examine the surface at \(s=M/v\), put \(s=M/u\) and continue along the segment \(u\) from zero to any fixed small complex \(v\). Initially \(P=0,\ Q=M+\delta\). Uniformly on that segment one has
\[
 P=O(1/M),\qquad Q=M+O(1),\qquad
 \omega=x/R=d+u h_++O(1/M),\qquad R-s=O(1/M).
\tag{3}
\]
Here are estimates proving the continuation. For \(|P|\le C/M,\ |Q-M|\le C_1\), expand \(R=s(1+PQ/s^2)^{1/2}\) on its forward branch. On a fixed small \(u\)-disk the physical angular parameter is bounded and \(|e^{\sigma i(R-s)}|\) is uniformly bounded above and below. The compact kernel and its first derivatives give \((U_\sigma)_s/e^{\sigma i s}=\sigma i+O(1/|s|)\). Differentiating in \(Q\) uses \(R_Q=P/(2R)\) and \(\omega_Q=(h_+-\omega R_Q)/R\). Thus \(|(U_\sigma)_Q/e^{\sigma i s}|\le C(1+|P|)/|s|^2\). Similarly \(|(U_\sigma)_P/e^{\sigma i s}|\le C(1+|Q|)/|s|^2\). After multiplication by \(|ds/du|=M/|u|^2\), integration gives \(|P|\le C'|u|/M,\ |Q-Q(0)|\le C'|u|\). Taking fixed bootstrap margins and a small enough disk closes (3), including the analytic endpoint at zero. The estimates work uniformly for \(|Q(0)/M-1|\) below a small fixed constant (replace \(d+u h_+\) in that case by \(d+u Q(0)h_+/M+O(1/M)\)). Consequently the map \(Q(0)\mapsto Q(u)\) differs from the identity by \(O(1)\) on a disk of radius \(cM\) about \(M\), and its derivative differs from one by \(O(1/M)\) on a smaller disk by Cauchy. For each fixed small \(u\) the terminal label \(M+O(1)\) giving the chosen endpoint \(Q=M\) therefore exists and is locally holomorphic in \(u\), by Rouché or holomorphic inversion. This justifies using \(P_\sigma(u/M,M)\) as the same graph throughout the segment. Equality for the two signs follows from the previously established equality near \(t=0\) and one-variable analytic continuation.

More precisely, using (3) in the compact differentiated expansion and \(R_Q=P/(2R)\), the derivative in the first ODE becomes
\[
 \frac{dP}{du}=-\frac{2}{\sigma i M}
       \left[
       \frac{d}{dv}F_\sigma(d+v h_+)\big|_{v=u}
       +O(M^{-1})
       \right].
\]
The possible leading radial-phase derivative contributes \(\sigma i P F_\sigma/2=O(M^{-1})\) inside the brackets. All approximations are uniform for bounded terminal shifts \(\delta\) and for the entire segment at fixed \(v\). It follows that
\[
 M P_\sigma(v/M,M)
 =-\frac2{\sigma i}\big[F_\sigma(d+v h_+)-F_\sigma(d)\big]+O(M^{-1}).
\]
The same endpoint graph for both signs now forces \(G(d+v h_+)=G(d)\) on a complex neighborhood of the origin and hence on the entire null ruling. The other isotropic possibility gives the conjugate condition by coefficient reflection. This proves (1) rules out every isotropic terminal branch, and finishes the replacement in the previous proof. The older test follows by taking the second derivative in \(v\): a real symmetric \(2\times2\) matrix \(K\) annihilates both null quadratic evaluations \(h_\pm^T K h_\pm\) exactly when it is scalar. The first derivative vanishes by the optical centering.

**What worked.** The terminal variable can be increased in a *complex isotropic* direction while the angle stays bounded and both incident denominators remain nonzero. Comparing the two resulting analytic graphs probes the whole forward null ruling and uses every order of the angular Taylor expansion.

## Experiment 2. A geometric sufficient test using the projected support

Assume the true obstacle is a centered ellipsoid and that its real optical transverse shift \(q_0\) lies strictly outside its closed transverse projection \(K_0=\operatorname{proj}_{d^\perp}\overline D\) in the true-centered coordinates. Then (1) necessarily holds, regardless of the value of the forward Hessian. Here is an independent proof from the physical layer. Work at the shifted transverse origin, with \(K=K_0-q_0\); by central symmetry and convexity \(K\) and \(-K\) are disjoint compact convex sets, neither containing zero. For either sign the null-line restriction is an entire function of \(v\) representable as a finite sum of integrals
\[
 F_\sigma(d+v h_+)=
  \int_{\partial D}(a_\sigma(x)+v b_\sigma(x))\exp[-\sigma i v h_+\cdot q(x)]\,dS_x ,
\]
where all fixed longitudinal phases are absorbed in the integrable densities. This is the Green far formula, and remains valid for a bounded smooth nonempty physical hard scatterer. The two compact sets of possible values of \(-\sigma i h_+\cdot q(x)\) lie in disjoint convex sets \(K_\sigma\) in the complex plane, since \(q\mapsto ih_+\cdot q\) is a real-linear isomorphism, and \(0\notin K_\sigma\). For \(H(v)=\sum a_n v^n/n!\) define its exterior Borel transform \(\mathcal B H(w)=\sum a_n w^{-n-1}\). The displayed integrals transform into sums of Cauchy kernels \((w-\lambda)^{-1}\) and \((w-\lambda)^{-2}\), integrated over \(K_\sigma\). Thus each \(\mathcal B F_\sigma\) is holomorphic in the complement of its own set and decays at infinity.

If \(F_++F_-\) were constant then \(\mathcal B F_++\mathcal B F_-=\text{constant}/w\) on the common exterior. Its complement of the two disjoint convex sets and zero is connected. Hence the identity holds there; near \(K_+\) the right side and \(\mathcal B F_-\) are holomorphic and extend \(\mathcal B F_+\) across the whole excluded set \(K_+\). It is now entire and decaying at infinity, so zero identically, contrary to \(F_+(d)\ne0\). This contradicts constancy on the null ruling.

**What worked.** Exterior complex moments of two disjointly translated source projections cannot cancel into a constant. **Remaining case.** The argument leaves open a measured ruling on which the optically centered coefficientwise real angular pattern is exactly constant and the optical center lies inside the projected ellipsoid. The condition \(F(-d)\ne0\) also remains in the global proof.

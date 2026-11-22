# A single forward quadrature distinguishes a soft obstacle from a star-shaped hard one

Use the physical normalization \(U=e^{ikd\cdot x}+e^{ikr}F(\omega,d)/r+O(r^{-2})\) in three dimensions. A proposed sound-soft obstacle can have arbitrary smooth geometry within a ball of radius \(R_s\). A proposed sound-hard obstacle is star-shaped about the center of its own ball of radius \(R_h\). The centers may differ and need not be known. Put \(x_s=kR_s,\ x_h=kR_h\), and let \(x_* \in(\pi/2,\pi)\) solve \(x_*\cot x_*=-1\), approximately 2.02876. If
\[
   x_h<x_*,\qquad x_s+x_h<\pi ,
\]
choose any \(-\cot x_s<t<\cot x_h\). The single real reading \(\Re F(d,d)-t\Im F(d,d)\) is strictly negative for every eligible nonempty soft obstacle and strictly positive for every eligible hard obstacle. In particular an unrotated real forward value works when both electrical radii are below \(\pi/2\). This concerns the homogeneous wall law for these two classes. It does not require the two shapes to be ordered or share an axis.

**Soft calculation.** On the support of the conormal charge \(\sigma=\partial_\nu U\,dS\), the outgoing single layer satisfies \(S_k\sigma=e^{ikd\cdot x}\). Thus \(\int (S_k\sigma)\bar\sigma=-4\pi\overline{F(d,d)}\). On a ball supporting the charge the rotated form \(\Re S_k+t\Im S_k\) is strictly positive for \(x_s<\pi,\ t>-\cot x_s\). To see the constant, separate the interior zero-boundary nonradiating source, of positive Dirichlet energy, from the equivalent boundary density. On each degree \(\ell\) the ratio of the real correction to the imaginary form is \(-y_\ell(x_s)/j_\ell(x_s)\). The regular functions \(j_\ell(x_s)>0\) and the adjacent Wronskian make \(y_\ell/j_\ell\) largest at \(\ell=0\) with value \(-\cot x_s\). The physical source is nonzero by the incident boundary condition. [Ball rotation proof](native-nested-pressure-rotation-and-slab.md)

**Hard calculation.** Write \(w=U-I\), \(\Omega=B_{R_h}\setminus\bar K\). For the outgoing sphere DtN \(\Lambda\), Green's formula gives
\[
 4\pi\overline{F(d,d)}
 =\int_\Omega (|\nabla w|^2-k^2|w|^2)-\int_{\partial B_{R_h}}(\Lambda w)\bar w .
\]
Indeed its inner term is \(\int_{\partial K}\partial_\nu I\,\bar w\), and the omitted plane self term is \(ik\int_{\partial K}d\cdot\nu=0\). First argue in a strictly larger ball, which the strict parameter hypotheses permit. For each round harmonic put \(x=x_h\), \(P_\ell=x^2|h_\ell^{(1)}(x)|^2=\sum_{j=0}^\ell c_{\ell j}x^{-2j}\), \(c_{\ell0}=1,\ c_{\ell j}>0\). The spherical Hankel square identity gives \(-R_h\Re\Lambda_\ell=1+\sum j c_{\ell j}x^{-2j}/P_\ell\), and the flux Wronskian gives \(R_h\Im\Lambda_\ell=x/P_\ell\). Hence
\[
 -R_h(\Re\Lambda_\ell+t\Im\Lambda_\ell)\ge1+\min(-t x,1).
\]
Indeed the added term on the left is at least \((P_\ell-1-tx)/P_\ell\), a weighted mean of \(1\) and \(-tx\). The finite polynomial identity follows directly from the spherical Hankel product formula, with \(c_{\ell j}=(\ell+j)!(2j)!/[2^{2j}(j!)^2(\ell-j)!]\).

Along a ray, the fluid interval is \(a<r<R_h\). Set \(z=rw\), extend it to \((0,a)\) by \(r w(a)\), and discard the nonnegative tangential gradient. The boundary term \(R_h|w(R_h)|^2\) added to the radial gradient exactly produces \(\int_0^{R_h}|z'|^2\), and the extended mass contributes an additional nonnegative \(k^2a^3|w(a)|^2/3\) when subtracted. For \(x<\pi\), subtract the sine lift \(z(R_h)\sin(kr)/\sin(x)\) and use the first Dirichlet eigenvalue on the interval to obtain
\[
 \int_0^{R_h}(|z'|^2-k^2|z|^2)\ge k\cot x\,|z(R_h)|^2 .
\]
The resulting coefficient \(x\cot x+\min(-tx,1)\) is strictly positive for the choices above. A nonzero scattered field has nonzero trace on the exterior reporting sphere by outgoing uniqueness. Zero scattering would give \(d\cdot\nu=0\) on the entire hard wall, contradicted by a point maximizing \(d\cdot x\). Forward amplitudes are translation invariant. This proves the strict sign.

**What worked.** The two model classes need different controlling lengths. For example \(x_s=2.25,\ x_h=.75,\ t=.9\) and \(x_s=1.1,\ x_h=1.9,\ t=-.43\) both work. The second allows the hard object to exceed the unrotated interval. **Scope.** Radial control of the hard fluid interval is used in the proof. No such geometry is imposed on the soft body. The numerical boundary \(x_*\) comes from a uniform lower bound over the degree of the outgoing wave. Retaining those degrees separately yields stronger regions. [Exact modal refinement](mixed-forward-angular-sectors.md)

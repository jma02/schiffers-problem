# A moving central Dirichlet wall in a nearly sealed dipole cavity

## An exact test on the open seven-piece ring

Let a planar ring of disjoint sound-soft solids have connected exterior and be invariant under rotation by \(2\pi/7\). Suppose inserting a detached central Jordan solid \(K\) leaves one traveling plane wave's full complex far field unchanged. If the central solid is also invariant under this rotation, its interior Dirichlet eigenvalue \(k^2\) has complex multiplicity at least seven.

Indeed the field of the ring extends regularly across \(K\), and vanishes on \(\partial K\) by far-field equality and continuation from the unbounded joint exterior. The joint exterior is connected for disjoint Jordan solids. Rotation supplies the same equality for all seven different incident directions. Their total fields restricted to \(K^\circ\) are complex-linearly independent. A vanishing combination continues throughout the connected exterior of the original ring. The corresponding finite sum of distinct plane waves would be outgoing, hence zero by entire outgoing uniqueness, which forces all the coefficients to vanish. Thus the seven restrictions are seven independent Dirichlet modes.

At the proposed central disk \(k r=j_{1,1}\), this eigenvalue is double and isolated. Every sufficiently small perturbation of the disk in radial sup norm has at most two eigenvalues near this threshold, by min-max bracketing between concentric disks. In fact the third and fourth ordered disk eigenvalues are \(j_{1,1}^2/r^2\) and \(j_{2,1}^2/r^2\), and the first is strictly lower. This excludes every nearby sevenfold-symmetric central shape, including the scalloped ones, at *finite* opening width. The same conclusion holds for any common cyclic symmetry of order at least three, with that order in place of seven. An asymmetric central wall remains possible under this test.

The real eigenspace gives a stronger obstruction for the actual experiment. Any one common symmetry sending \(d\) to a different direction \(d'\) forces real multiplicity at least three. If \(d'\ne-d\), the two real quadratures of each of the two total fields give four independent real eigenfunctions. Indeed a vanishing real combination continues through the connected exterior of the original ring. Its incident part is a finite exponential sum supported at the four distinct frequencies \(\pm kd,\pm kd'\). It decays at infinity because the scattered parts decay there. Restrict to a real ray with all four projected frequencies distinct and average its squared modulus over a long interval to see that all coefficients vanish. More generally the seven rotations of a plane incidence actually give fourteen independent real modes, because the orbit of odd order has no antipodes.

If \(d'=-d\), rank two would put \(U_{-d}=\alpha U_d+\beta\overline{U_d}\) on the central chamber and hence throughout the ring exterior. The same ray test on the two incident frequencies gives \(\alpha=0,\ \beta=1\). Then \(U_{-d}^s=\overline{U_d^s}\) would be both incoming and outgoing. This forces it to vanish by the two radiation conditions and Rellich's lemma, contradicting the nonvanishing incident trace on a ring component. Thus a double eigenvalue cannot admit even these two directions. For the seven-disk ring illuminated at angle \(0.19\) radians, no dihedral reflection fixes the incidence. Every sufficiently nearby central wall satisfying exact equality would have to break **every** reflection of the ring as well as every nonidentity rotation.

## A distributional leakage test, allowing a fully asymmetric central wall

Here the **sealed cavity is circular**. The result also allows a nearby frequency and does not require differentiability in the aperture parameter. Let \(k_j\to k\), and fix \(0<a<b\) with \(ka\) and \(kb\) two different positive zeros of \(J_1\). Assume \(J_m(kb)\ne0\) for every integer \(m\ge0\) other than \(1\), as holds at these dipole roots by Bourget's theorem. Let \(U_j\) be complex Helmholtz solutions regular throughout the disk \(r<b\), with boundary traces \(g_j\), and allow multiplication by a single complex scalar at each index when normalizing both. Their actual first angular harmonic is
\[
 J_1(k_jr)D_j(\theta),\qquad
 D_j=A_j e^{i\theta}+B_j e^{-i\theta}\longrightarrow
 D=A e^{i\theta}+B e^{-i\theta},\quad |A|\ne|B|.
\]
This includes every dipole doublet whose two real components are independent. Assume there is \(s_j\downarrow0\) for which \(g_j/s_j\) converges in distributions on the outer circle to
\[
    g=f+\sum_{\ell=1}^{N}\sum_{p=0}^{P}
                           c_{\ell,p}\delta_{\theta_\ell}^{(p)}
\]
with distinct \(\theta_\ell\), a smooth periodic \(f\), and at least one nonzero point coefficient. Then the zero set of \(U_j\) cannot contain radial graphs \(r_j(\theta)\to a\) uniformly along a subsequence. Uniform convergence of the graph suffices. In particular its positive-opening shape may deform without any symmetry constraint.

For the proof put \(\rho=a/b\). For \(|m|\ne1\) the regular Fourier solution propagates the outer Fourier coefficient to radius \(a\) by
\[
       t_{|m|}=\frac{J_{|m|}(ka)}{J_{|m|}(kb)},\qquad
       \frac{t_{m+1}}{t_{m-1}}\longrightarrow\rho^2 .
\]
This follows directly from the power series \(J_m(x)=(x/2)^m/m!\,(1+O(1/m))\), uniformly on bounded \(x\)-sets. Omitting the first harmonics, the regular fields \((U_j-J_1(k_jr)D_j)/s_j\) converge in \(C^1\) on a fixed collar about \(a\) to a field \(V\) whose trace there has Fourier coefficients \(t_{|m|}\widehat g(m)\) for \(|m|\ne1\) and zero for \(|m|=1\). For this convergence, distributional convergence bounds the boundary coefficients uniformly by one polynomial in \(|m|\), while the radial transfer quotients and their derivatives on the collar decay exponentially in \(|m|\), uniformly in \(j\). [NIST DLMF, Bessel power series](https://dlmf.nist.gov/10.2.E2)

At a root of \(U_j(r_j(\theta),\theta)\), multiply by \(\overline{D_j(\theta)}\) and take the imaginary part. This removes the entire resonant term at the *actual* displaced radius, because \(J_1\) on the real axis is real. Division by \(s_j\) and uniform collar convergence now give
\[
                    \overline D V(a,\cdot)-D\overline{V(a,\cdot)}=0.       \tag{1}
\]
Thus no assumed rate of central displacement or small parameter expansion of the regular part is needed.

Choose \(P\) to be the highest point derivative with a nonzero coefficient, and set \(c_\ell=c_{\ell,P}\), allowing zeros. Use the Fourier convention \(\widehat g(m)=(2\pi)^{-1}\langle g,e^{-im\theta}\rangle\). Put \(X_\ell=\bar A c_\ell-B\bar c_\ell\). The positive \(m\)-th Fourier coefficient in (1) is
\[
 t_{m+1}\big(\bar A\widehat g(m+1)-B\widehat{\bar g}(m+1)\big)
 +t_{m-1}\big(\bar B\widehat g(m-1)-A\widehat{\bar g}(m-1)\big)=0 .
\]
Divide by \(t_{m-1}(im)^P/(2\pi)\). Using the ratio limit, rapid Fourier decay for \(f\), and lower degree for other delta derivatives, this implies
\[
 \sum_\ell e^{-im\theta_\ell}
     [\,\rho^2 e^{-i\theta_\ell}X_\ell-e^{i\theta_\ell}\bar X_\ell\,]=o(1).
\]
The Cesàro mean of its absolute square tends to the sum of the squares of the bracketed coefficients, by distinctness of the points. Each bracket must vanish. Since \(\rho<1\) this gives \(X_\ell=0\), and \(|A|\ne|B|\) gives \(c_\ell=0\) for every \(\ell\), a contradiction.

For example, suppose the trace of a perforated circular screen after dipole normalization is supported in a fixed finite number of shrinking arcs with distinct limiting centers, and \(\|g_j\|_{L^1}=s_j\to0\). If the sum of the magnitudes of its integrals over the individual arcs is bounded below by \(c s_j\) for some \(c>0\), compactness of the normalized measures gives a nonzero atomic limit after a subsequence. The test then excludes every central wall approaching the first dipole node, even for apertures of unequal widths and positions depending on \(j\). When opposed phases cancel within each aperture, the theorem also applies if some rescaling instead has a nonzero finite distributional limit supported at the centers. It does not establish the existence of such a rescaling for all physical traces. The circular propagation formula does not apply to the finite-curvature scalloped cavity formed by seven touching disks.

## Numerical check of the Fourier obstruction

With \(ka=j_{1,1}\), \(kb=j_{1,2}\), \(A=1+0.31i\), \(B=0.23-0.11i\), take \(\theta=(-0.45,1.17,2.83)\) and \(c=(0.8+0.3i,-0.6+0.9i,0.5-0.7i)\). For \(P=0\), compute the mean square of the exact left side after the division above, over \(N\le m<2N\). The values at \(N=50,500,5000\) were \(3.108760,\ 3.116329,\ 3.115319\). The predicted limit, the sum of squared bracket magnitudes, is \(3.115011\). The ratios were evaluated using the scaled Bessel series \(m!(2/x)^m J_m(x)\) to avoid underflow. These values check the two mode shifts and the conjugation in (1).

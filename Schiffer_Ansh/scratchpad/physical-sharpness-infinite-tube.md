# Physical sharpness of the forward-phase tube bound

At fixed frequency \(k>0\), smooth connected convex sound-soft solids can have their true transverse radius recovered to relative error \(o(1)\) by the scalar cylinder bound as \(kb\downarrow0\). This holds for every tube codimension \(2\le p\le n\). It uses the same transverse incident plane for the whole family. The stronger intermediate result is an exact dimension-reduction limit for the physical forward amplitude per unit longitudinal volume at each fixed transverse subcritical radius.

## 1. Audit of the dimension-dependent layer inequality

Use the notation and outgoing-fundamental-solution normalization \(P=-\widehat q(k\omega)\) of [the tube proof](forward-tube-bound-all-dimensions.md). Put \(s=n-p\). After the partial Fourier transform in the \(s\) longitudinal variables the outgoing transverse resolvent has frequency \(\alpha=\sqrt{k^2-|\xi|^2}\) with nonnegative imaginary part. Let \(\nu=p/2-1,\ h=l+\nu,\ J=J_h,\ H=H_h^{(1)}\). With radial volume \(r^{p-1}dr\) and angular projector for surface measure on the **unit** sphere, its degree-\(l\) radial kernel is
\[
 \frac{\pi i}{2}(rr')^{-\nu}J(\alpha r_<)H(\alpha r_>).
\]
Indeed the radial value is continuous and the negative jump in \(r^{p-1}\partial_r\) across \(r=r'\) is one, by \(JH'-J'H=2i/(\pi\alpha r)\) and \(p-1-2\nu=1\). Thus the imaginary kernel has coefficient \(\pi/2\), and the real kernel contributes \(-Y_h(\alpha b)/J_h(\alpha b)\) in that normalization upon subtracting the interior Dirichlet resolvent. There is no further factor of \(\alpha^{p-2}\) since the regular functions here use \(r^{-\nu}\) rather than \((\alpha r)^{-\nu}\). The neighboring-order and differentiation Wronskians give the stated negative order difference and strictly positive derivative. [Bessel Wronskians](https://dlmf.nist.gov/10.5) · [Recurrences](https://dlmf.nist.gov/10.6)

In one transverse dimension the free kernel is \(ie^{i\alpha|r-r'|}/(2\alpha)\). Its imaginary part splits into \((\cos(\alpha r)\cos(\alpha r')+\sin(\alpha r)\sin(\alpha r'))/(2\alpha)\). Evaluating the real kernel at \(r=b\) and \(r=-b\) gives the coefficients relative to these even/odd kernels as \(-\tan(\alpha b)\) and \(+\cot(\alpha b)\); the interior Dirichlet Green term vanishes on both ends. The choice \(M=\tan(kb)\) therefore works for \(kb<\pi/2\), including the proper behavior at zero of the even ratio. At \(|\xi|=k\) the worst singularities are inverse square root for \(p=1\) and logarithmic for \(p=2\). Both are locally integrable in \(\xi\), also when \(s=1\).

A compact physical \(C^2\) surface charge is in \(H^{-1}_{\rm comp}\) by the trace theorem. Ambient mollification converges in that norm, including for a wall touching the cylinder. Compactly localized outgoing resolvent maps continuously to \(H^1_{\rm loc}\). For instance subtract a Yukawa resolvent and use local elliptic gain and radiation away from the sources. Thus both sides of the energy inequality pass to the limit in a slightly enlarged tube, then its radius decreases to the actual radius. The optional strictness for \(s>0\) follows by retaining a compact propagating subband of \(0<|\xi|<k\) on which the far pattern is nonzero; the zeroth order ratio there is strictly smaller than at \(k\). Mollification preserves its strictly positive imaginary spectral mass.

There is also strictness for a physical ball enclosure when \(p=n\). If the physical charge is nonzero as a distribution in the open enclosing ball, a test function compactly supported there with nonzero pairing gives a strictly positive lower bound in the Dirichlet Green term by the inverse energy variational principle. This remains in the enlarged-ball mollification argument. Otherwise the whole true wall lies on the enclosing sphere, since the normal derivative cannot vanish on an open wall patch. A nonempty smooth closed hypersurface lying in this sphere is the entire sphere, and the true solid is the ball. Its incident plane excites the \(l=1\) outgoing mode with nonzero size before the first \(J_\nu\) zero, giving a strict angular-mode gap. Consequently physical equality at a finite subcritical radius fails even though the layer bound can be approached.

## 2. A uniform coercivity margin for solids in a strictly smaller tube

Let \(0<b<b'<j_{\nu,1}/k\), or \(b'<\pi/(2k)\) for \(p=1\), and let \(M\) be the zeroth modal ratio at \(kb'\). Denote the larger infinite tube by \(T'\). Its Dirichlet Laplacian has spectrum bounded below by the first transverse Dirichlet eigenvalue, strictly larger than \(k^2\). The partial-wave decomposition from §1 retains the positive transverse Dirichlet term. For evanescent \(|\xi|>k\), the unrestricted positive Yukawa inverse dominates its Dirichlet restriction by the variational principle. Hence for every compact \(H^{-1}\) charge \(q\) in the closed smaller tube,
\[
 \operatorname{Re}\langle q,R_k^+q\rangle+
       M\operatorname{Im}\langle q,R_k^+q\rangle
 \ge \langle q,(-\Delta^D_{T'}-k^2)^{-1}q\rangle
 \ge c\|q\|_{H^{-1}(\mathbb R^n)}^2.                                   \tag{1}
\]
The last constant is independent of longitudinal extent and wall geometry. Choose a smooth transverse cutoff \(\eta\) equal to one near the closed radius-\(b\) ball and supported in the radius-\(b'\) ball. For any full-space \(H^1\) test \(v\), \(\langle q,v\rangle=\langle q,\eta v\rangle\) and the positive Dirichlet Helmholtz energy of \(\eta v\) is at most \(C\|v\|_{H^1}^2\). Supremizing proves the comparison. For a surface charge supported on a wall inside the small tube, (1) gives
\[
 \|q\|_{H^{-1}}\le C\|\text{any ambient }H^1\text{ extension of }(R_k^+q)|_\Gamma\|_{H^1},
\]
by pairing the extension with \(q\) and using \(|\operatorname{Re}z+M\operatorname{Im}z|\le\sqrt{1+M^2}|z|\).

## 3. Limit of physical convex cylinders with smooth ends

Fix \(s=n-p\ge1\), and \(d\in\mathbb S^{p-1}\) identified with \((d,0)\in\mathbb S^{n-1}\). Write transverse coordinates \(y\in\mathbb R^p\) and longitudinal ones \(z\in\mathbb R^s\). For a smooth convex nondecreasing \(g\) equal to zero on \((-\infty,0]\), strictly increasing to infinity on \((0,\infty)\), define
\[
 K_L=\{|y|^2+g(|z|-L)\le b^2\}.
\]
For example take \(g''(u)=e^{-1/u}\) for \(u>0,\ g(0)=g'(0)=0\). The solids are bounded, connected, convex and smooth (at \(y=0\) on the cap, \(g'>0\)). Each has true transverse radius \(b\). For each fixed \(kb<j_{\nu,1}\),
\[
 \lim_{L\to\infty}\frac{P_{n,K_L}(d)}{|B_L^s|}
              =P_{p,B_b^p}(d).                                          \tag{2}
\]
For \(p=1\) replace the threshold as in §1. The normalization on both sides is \(P=-\widehat q(kd)\), removing dimension-dependent far prefactors.

Let \(\tau\) be the physical transverse soft-ball charge in \(p\) dimensions for \(I(y)=e^{ikd\cdot y}\), and \(V_0=R_{k,p}^+\tau\). We have \(V_0=I\) throughout \(\bar B_b^p\) by the zero extension of the total solution, or interior Dirichlet uniqueness. Fix \(\epsilon>0\); choose \(0\le\chi\le1\), smooth supported in \(B_1^s\), equal to one on \(B_{1-\epsilon}^s\). The trial surface charge \(\tau(y)\chi(z/L)\) lies on the exact cylindrical portion of the true boundary. Its layer field \(W_L\) has partial Fourier transform \(L^s\widehat\chi(L\xi)V_\xi(y)\), where \(V_\xi=R^+_{\sqrt{k^2-|\xi|^2},p}\tau\).

For each fixed transverse observation ball \(B_C^p\), uniformly in \(z\),
\[
 \begin{split}
 \|W_L(\cdot,z)-\chi(z/L)V_0\|_{H^1(B_C^p)}&=o(1),\\
 \|\partial_{z_i}[W_L(\cdot,z)-\chi(z/L)V_0]\|_{L^2(B_C^p)}&=o(1).
 \end{split}                                                            \tag{3}
\]
For the first estimate bound the inverse Fourier integral by a constant times
\(\int|\widehat\chi(\zeta)|\,\|V_{\zeta/L}-V_0\|_{H^1(B_C)}\,d\zeta\). For \(|\zeta|<kL/2\) the local layer norm is uniformly bounded and continuous near zero, giving convergence by dominated convergence. In the remaining integral put \(\zeta=L\xi\) and use arbitrary Schwartz decay of \(\hat\chi\). The norm of \(V_\xi\) is bounded at high \(|\xi|\) by the coercive whole-space Yukawa energy applied to the fixed \(H^{-1}\) source \(\tau\). It is bounded on compact frequency intervals away from threshold by local resolvent continuity. Near \(|\xi|=k\) the compact-space layer has at worst a logarithmic singularity for \(p=2\), a \(1/\sqrt{||\xi|-k|}\) singularity for \(p=1\), and is bounded for \(p>2\). These local bounds follow by the small-argument Bessel expansion: after the static kernel and a spatially constant (possibly divergent) term are removed, the remaining kernels gain local derivatives and have bounded \(H^1\) single-layer potentials. In one dimension they follow directly from the exponential kernel. Thus the needed first power of the layer norm is integrable in \(\xi\), which suffices even for \(p=1\). For the longitudinal derivative insert the additional factor \(|\zeta|/L\); the same split proves its estimate. [Small-argument Bessel asymptotics](https://dlmf.nist.gov/10.7)

The difference \(\chi(z/L)V_0-W_L\), restricted to a fixed transverse ball and \(|z|\lesssim L\) by smooth cutoffs equal to one near \(K_L\), has ambient \(H^1\) norm \(o_\epsilon(L^{s/2})\) by (3). The remaining wall residual equals \((1-\chi(z/L))I(y)\) everywhere on \(\partial K_L\). Multiply it by the fixed transverse cutoff and an axial radial cutoff equal to one through \(L+C_b\) and zero after \(L+C_b+1\), where \(C_b=g^{-1}(b^2)\). The resulting \(H^1\) norm is at most \(C\sqrt\epsilon\, L^{s/2}+o_\epsilon(L^{s/2})\). Indeed the longitudinal support has volume \(O(\epsilon L^s+L^{s-1})\); the outer cutoff derivative costs \(O(L^{(s-1)/2})\) and the derivative of \(\chi(z/L)\) is \(O_\epsilon(1/L)\). The constant before \(\sqrt\epsilon\) is independent of \(\epsilon\). These two cutoffs together give a lift of \(I-W_L\) on the true entire wall.

Applying (1) to the actual charge minus the trial bounds its \(H^{-1}\) norm by the same right side times a fixed constant. The plane trace on \(K_L\) has an ambient \(H^1\) lift of norm \(O(L^{s/2})\) by the same cutoffs. Thus the error in the physical forward scalar divided by \(|B_L^s|\) has limsup at most \(C\sqrt\epsilon\). The explicit trial scalar divided by \(|B_L^s|\) equals \(P_{p,B_b^p}(d)\int\chi/|B_1^s|\), which approaches \(P_{p,B_b^p}(d)\) as \(\epsilon\downarrow0\). This proves (2).

## 4. Relative sharpness at small transverse radius

For a physical transverse ball put \(x=kb,\ M_l(x)=Y_{\nu+l}(x)/J_{\nu+l}(x)\). Let \(D_l\) be the multiplicity of spherical harmonic degree \(l\), with \(D_0=1\). Plane-wave separation gives
\[
 r_{\rm ball}(x)=\frac{\operatorname{Re}P_{p,B_b^p}(d)}
                       {\operatorname{Im}P_{p,B_b^p}(d)}
 =\frac{\sum_{l\ge0}D_l M_l/(1+M_l^2)}
        {\sum_{l\ge0}D_l/(1+M_l^2)} .
\]
In fact the normalized forward coefficient is a positive constant times \(i\sum_l D_l J_{\nu+l}/H^{(1)}_{\nu+l}\), by the regular plane expansion, outgoing radiation phase, and spherical-harmonic addition formula. At the selected \(k,b\) the denominator is positive.

For \(p\ge3\), \(M_0(x)\sim-c_p x^{-(p-2)}\), and \(r_{\rm ball}=M_0(1+O_p(x^2))\). For \(p=2\), \(M_0=(2/\pi)(\log(x/2)+\gamma)+O(x^2)\), and
\[
                  r_{\rm disk}(x)=M_0(x)+O(x^2|\log x|^2).
\]
For example the \(l\ge1\) reciprocal ratio contributions in the real numerator are \(O_p(x^{2\nu+2})\) and those in the imaginary denominator \(O_p(x^{4\nu+4})\). For a uniform tail proof take \(x\) small enough that \(Y_{\nu+2},Y_{\nu+1}<0,\ |Y_{\nu+2}|>|Y_{\nu+1}|\). The outward order recurrence yields \(|Y_{\nu+l+1}|\ge((2(\nu+l)/x)-1)|Y_{\nu+l}|\) for \(l\ge2\). Combine this with the Sonine bound for \(J_{\nu+l}\); the fixed polynomial multiplicities do not affect summability. The first two orders have the ordinary fixed-order expansions. [Bessel bounds](https://dlmf.nist.gov/10.14)

Take any \(b_j\downarrow0\). From (2), for each \(j\) choose finite \(L_j\) with the physical forward ratio of \(K_{L_j}\) differing from that of the \(p\)-ball by less than \(1/j\). For \(p=n\) just take the actual balls. In dimensions \(p\ge3\) the power-law asymptotic of \(M_0\) implies that the root of \(M_0(x_*)=r_{K_{L_j}}\) satisfies \(x_*/(k b_j)\to1\). For \(p=2\) the additive error tends to zero and the displayed logarithmic law gives the same multiplicative conclusion. In particular no uniform enlargement by a fixed relative factor \(1+c\) is possible at arbitrarily small transverse size in this class of smooth connected physical solids. For fixed positive \(kb\) the physical transverse plane excites higher angular modes, so (2) alone does not produce equality with \(M_0(kb)\) at that radius. For \(p=1\), normal incidence on the limiting interval has \(P_{1,[-b,b]}=2ik\); (2) then gives ratio zero and supplies no positive-\(\tan(kb)\) saturation.

In fact one can retain the first correction. For \(p=2\), the \(l=1\) contribution dominates the difference, with multiplicity two and \(1/M_1\sim-\pi x^2/4\). Thus \(r_{\rm disk}-M_0\sim-(\pi/2)x^2(1+M_0^2)\), and \(xM'_0\to2/\pi\). For \(p>2\), \(D_1=p\), \((1/M_1)/(1/M_0)\sim x^2/[4\nu(\nu+1)]\), while the relative correction in the positive denominator is \(O(x^4)\). Here \(xM'_0/M_0\to-2\nu\). Taking the exhaustion error at each \(x\) to be \(o(|r_{\rm ball}-M_0|)\), the actual physical bodies above satisfy
\[
             1-\frac{x_*}{x}\sim
             \begin{cases}
                  x^2\log^2x,&p=2,\\
                  x^2/(p-2)^2,&p>2 .
             \end{cases}
\]
Any such finite smooth convex example can be replaced by a strictly convex analytic solid at the desired precision. Convolve the convex defining function \(|y|^2+g(|z|-L)\), of at most quadratic growth, by a Gaussian approximate identity and add \(\eta(|y|^2+|z|^2)\) with \(\eta\downarrow0\). Its regular sublevel at \(b^2\) is strongly convex and real analytic. The defining functions converge locally in \(C^2\), their near-boundary level surfaces are small normal graphs over the original compact regular level, and the physical forward value converges by the fixed-annulus Dirichlet pullback. For each \(j\), choose the smoothing small enough to retain the stated nonzero asymptotic gap as well as the true radius to any needed relative precision. The original body contains a radius-\(b\) ball when \(L>b\), so arbitrary reorientation cannot reduce the best tube radius below \(b\); after smoothing this best radius changes by \(o(b)\) or less by choice.

The [directed interval check](soft-tube-physical-sharpness-check.py) uses the actual disk and sphere forward sums with a certified Bessel-degree tail, then bisects the monotonically increasing zeroth-order ratio. For \(p=2\) it gives limiting radius fractions \(0.92268109596\) at \(kb=.1\), \(0.99752881565\) at \(kb=.01\), and \(0.99994820217\) at \(kb=.001\), each within \(4\,10^{-11}\). For \(p=3\) the corresponding fractions are \(0.99017873079,\ 0.99990001822,\ 0.99999900000\). These certify the limiting transverse data; the longitudinal lengths used in the exhaustion are existence choices, with no explicit length threshold supplied by this computation.

## 5. A strictly convex prolate family requiring only static scattering asymptotics

There is an independent three-dimensional construction giving logarithmically sharp behavior with **strictly convex analytic** walls. Take prolate semiaxes \(b,b,L\), \(d\) transverse to the axis, and \(A=kL\). Their capacitary radius is \(a=\sqrt{L^2-b^2}/\operatorname{arccosh}(L/b)\), and the normalized equilibrium measure \(\mu/(4\pi a)\) is the pushforward of uniform probability on the sphere by the axis map \(\operatorname{diag}(b,b,L)\). The confocal radial harmonic potential has constant flux per parameter-sphere area, as in the oblate calculation. Its normalized equilibrium Fourier pattern is thus the sinc of \(|k\operatorname{diag}(b,b,L)(\omega-d)|\), differing uniformly by \(O(kb)\) from \(\operatorname{sinc}(A\omega_3)\).

Write \(T=\log(1/(kb))\) and take \(A=T^{2/5}\). The physical column obeys \(F/a=-\widehat{\mu/(4\pi a)}(k(\omega-d))+O(ka)\) uniformly, with \(ka\sim A/T\). The normalized spherical mean square of the sinc is \(A^{-1}\int_0^A(\sin u/u)^2du=\pi/(2A)+O(A^{-2})\). Thus the actual mean square, by the triangle inequality for the \(L^2\) norm, is \(\pi/(2A)[1+O(T^{-2/5})]\). The real forward value divided by \(a\) is \(-1+O(ka)\). The optical theorem gives the actual forward ratio
\[
        r_d=-(2/\pi)T+O(T^{3/5}).
\]
In particular \(\log(x_*)/\log(kb)\to1\). This construction alone does not control \(x_*/(kb)\). The exhaustion in §3 supplies that stronger result. [Diameter-free column estimate](soft-equilibrium-column-sharp.md) · [Equilibrium-flux calculation for spheroids](soft-charge-energy-angular-test.md)

## 6. An unknown longitudinal subspace from one limiting angular intensity

Suppose \(s>0,\ p\ge2,\ kb<j_{\nu,1}\) and choose any fixed incident unit \(d=(d_y,d_z)\) with \(\rho=|d_y|>0\). Use the transverse ball at frequency \(k\rho\), incident direction \(d_y/\rho\), and multiply the trial density of §3 by \(e^{ikd_z\cdot z}\). The partial Fourier cutoff is now centered at the interior propagating frequency \(kd_z\). Estimate (3) applies at that frequency, including the harmless modulation derivatives. The physical forward limit in (2) is \(P_{p,k\rho}(d_y/\rho)\). More generally, for every continuous test function \(h\) on the observation sphere,
\[
 \lim_{L\to\infty}\frac1{|B_L^s|}\int_{\mathbb S^{n-1}}
 h(\omega)|P_{n,K_L}(\omega,d)|^2\,d\omega
  = (2\pi/k)^s \rho^{p-2}
      \int_{\mathbb S^{p-1}} h(\rho\eta,d_z)
                       |P_{p,k\rho}(\eta,d_y/\rho)|^2\,d\eta.            \tag{4}
\]
The left side uses the original one-plane column. Normalizing by the total angular integral also removes the longitudinal volume from the observation.

For the proof, the radiation map \(q\mapsto\widehat q(k\omega)\) from sources supported in the fixed-radius tube satisfies \(\|\widehat q(k\cdot)\|_{L^2(\mathbb S^{n-1})}\le C\|q\|_{H^{-1}(\mathbb R^n)}\) with no length constant. Indeed disintegrate \(d\omega\) in the axial coordinates \(w=\omega_z\) as \((1-|w|^2)^{(p-2)/2}\,dw\,d\eta\), \(\omega_y=(1-|w|^2)^{1/2}\eta\). For each axial frequency \(\xi=kw\), testing its source against a fixed transverse cutoff times the plane \(e^{ik\omega_y\cdot y}\) costs bounded \(H^1_y\), uniformly for \(|\xi|\le k\). The disintegration density is bounded for \(p\ge2\); on this axial band the transverse \(H^{-1}_y\) norm is bounded by a fixed multiple of the \(H^{-1}_{(1+|\xi|^2)^{1/2}}\) norm in the full-space partial Plancherel formula. This proves the estimate.

Thus the actual and trial far patterns differ in \(L^2\), after dividing by \(L^{s/2}\), by at most \(C\sqrt\epsilon+o_\epsilon(1)\). The trial pattern is the product of the transverse charge transform and \(L^s\widehat\chi(Lk(\omega_z-d_z))\). Disintegrate the sphere as above, substitute \(\zeta=Lk(\omega_z-d_z)\), and apply dominated convergence and Plancherel in \(\mathbb R^s\). The trial limit is the right side of (4) multiplied by \(\|\chi\|_2^2/|B_1^s|\). This factor tends to one when the cutoff fills the longitudinal unit ball. The actual limit follows by Cauchy–Schwarz and then \(\epsilon\downarrow0\).

The transverse physical far pattern is real analytic and nonzero. Its squared modulus hence has full support on \(\mathbb S^{p-1}\). The affine hull of the limiting angular measure in (4) is exactly the affine plane with axial coordinate \(d_z\), and its perpendicular linear space identifies the cylinder's longitudinal subspace, including for an unknown pose. Incidence exactly along the cylinder lies at the propagating threshold and is outside this deduction.

**Finite-length convergence rates.** For \(p\ge2\), replace the earlier cutoff by \(\chi_L=\mathbf1_{B_{L-2}^s}*\varphi\), where \(\varphi\ge0\) is smooth, supported in the unit ball and has integral one. This equals one inside radius \(L-3\), is supported inside \(L-1\), and \(\|\nabla\chi_L\|_2^2=O(L^{s-1})\). In the Fourier representation let \(\zeta=\xi-kd_z\). For \(|\zeta|\) smaller than a fixed positive number, the local transverse \(H^1\) norm of \(V_{kd_z+\zeta}-V_{kd_z}\) is at most \(C|\zeta|\), by differentiability of the local layer away from its spectral threshold. Away from this neighborhood the exact Fourier transform of the axial ball gives
\[
 |\widehat\chi_L(\zeta)|\le C L^{(s-1)/2}|\zeta|^{-(s+1)/2}|\widehat\varphi(\zeta)|.
\]
Indeed the transform of the ball of radius \(R\) is \((2\pi)^{s/2}(R/|\zeta|)^{s/2}J_{s/2}(R|\zeta|)\), bounded using the fixed-order large-argument Bessel expansion. The squared transverse threshold growth is integrable since \(p\ge2\). Plancherel therefore bounds the squared \(H^1(B_C^p\times\mathbb R^s)\) norm of the difference between the trial layer and \(e^{ikd_z\cdot z}\chi_L V_{kd_z}\) by \(C L^{s-1}\), including the longitudinal derivative. The lift on the remaining cap region has the same bound by its bounded-width support. Equation (1) and the radiation norm estimate give the actual-to-trial difference \(O(L^{(s-1)/2})\) in both charge \(H^{-1}\) norm and pattern \(L^2\) norm. The forward datum paired with the lifted physical plane accordingly satisfies
\[
  P_{n,K_L}(d)/|B_L^s|=P_{p,k\rho}(d_y/\rho)+O_{k,b,d,p,s,g}(L^{-1/2}).
\]
The constants here are for fixed \(kb>0\) and fixed positive distance from grazing incidence; the interval experiment in §4 does not compute them. [Large-argument Bessel asymptotics](https://dlmf.nist.gov/10.17)

From the measured angular intensity form the real matrix
\[
 \mathcal M_L=\frac{\int(\omega-d)(\omega-d)^{\mathsf T}|P_{n,K_L}(\omega,d)|^2\,d\omega}
                    {\int |P_{n,K_L}(\omega,d)|^2\,d\omega}.
\]
For the true longitudinal orthogonal projector \(\Pi_z\), \(\operatorname{tr}(\Pi_z\mathcal M_L)=O(L^{-1})\). For the trial this follows by disintegration since \(\int |\zeta|^2|\widehat\chi_L(\zeta)|^2=O(L^{s-1})\), with transverse angular transform and disintegration weight bounded. The actual pattern error contributes the same squared order by the radiation estimate. Its denominator is comparable to \(L^s\) by (4). The limiting matrix is strictly positive on the entire transverse \(p\)-space and zero on the longitudinal space, so its \((s+1)\)st eigenvalue counted from below stays bounded away from zero. For the measured estimator \(\widehat\Pi_z\) onto the \(s\) smallest eigenvectors, the trace test bounds \(\operatorname{tr}[\Pi_z(I-\widehat\Pi_z)]\) by \(C/L\); hence the largest principal angle is \(O(L^{-1/2})\). This identifies the physical axis space from a single column up to a quantified finite-length error.

At the transverse incidence used for physical sharpness, this subspace recovery is exact for every sufficiently large finite \(L\). The true solid is invariant under axial inversion \((y,z)\mapsto(y,-z)\), and \(d=(d_y,0)\) is fixed by that reflection. Exterior uniqueness gives the same symmetry for the far intensity, and \(\mathcal M_L\) is exactly block diagonal. A translation only multiplies the far pattern by a unit phase and does not change the estimator. The transverse spectral gap and longitudinal \(O(1/L)\) estimate force the entire bottom eigenspace to be longitudinal for large \(L\). Radial Gaussian smoothing of the defining function and the symmetric quadratic regularizer in §4 preserve this reflection, so the argument also applies to the sufficiently close strictly convex analytic approximants.

**Forward end-area correction.** The forward averaging error improves to \(O(1/L)\) by reciprocity. Let the index \(+\) denote \(d\), the index \(-\) denote \(-d\), and let \(p_\pm=\tau_\pm(y)e^{\pm ik d_z\cdot z}\chi_L(z)\) be the two cutoff trial charges. Set \(r_\pm=I_\pm-S p_\pm\) on the physical wall. Both residuals have \(H^1\) lifts of norm \(O(L^{(s-1)/2})\) as above. With \(u_\pm=q_\pm-p_\pm\), (1) yields \(\|u_\pm\|_{H^{-1}}=O(L^{(s-1)/2})\). Writing parentheses for the symmetric **bilinear** layer pairing, the measured raw forward charge satisfies
\[
 (I_-,q_+)=(p_-,I_+)+(I_-,p_+)-(p_-,S p_+)+(r_-,u_+).
\]
The last term has size \(O(L^{s-1})\). The first two are the transverse raw forward scalar \(C_0=(I_-^\perp,\tau_+)=(\tau_-,I_+^\perp)\) times \(\int\chi_L=|B_L^s|+O(L^{s-1})\), using transverse reciprocity. In the cross term, partial Fourier transform and the reality of \(\chi_L\) give
\[
 (p_-,S p_+)=(2\pi)^{-s}\int |\hat\chi_L(\zeta)|^2
                      C(kd_z+\zeta)\,d\zeta,\qquad
 C(\xi)=(\tau_-,S^{(p)}_{\sqrt{k^2-|\xi|^2}}\tau_+).
\]
Here \(C(kd_z)=C_0\), and its Taylor expansion in \(\zeta\) is smooth on a small centered ball about zero. The linear term integrates to zero because \(|\hat\chi_L|^2\) is even. The quadratic remainder contributes \(O(\|\nabla\chi_L\|_2^2)=O(L^{s-1})\). Off that ball, the Bessel transform estimate and integrable threshold growth give \(O(L^{s-1})\). Thus the cross term equals \(C_0\int\chi_L^2+O(L^{s-1})=C_0|B_L^s|+O(L^{s-1})\). It follows that
\[
 P_{n,K_L}(d)/|B_L^s|=P_{p,k\rho}(d_y/\rho)+O_{k,b,d,p,s,g}(L^{-1}).
\]
The reciprocal plane in this proof bounds the error in the single observed forward value.

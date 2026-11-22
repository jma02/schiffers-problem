# Two measured prolate modes determine an unbounded confocal radius

Let the foci, center, and orientation of a family of sound-soft prolate spheroids in three dimensions be known. Fix their focal half-distance \(f>0\), wavenumber \(k>0\), and a single incident plane direction \(d\) **off the axis**. Two angular spheroidal far-field coefficients of this one physical column determine the semimajor axis \(a\) uniquely over the whole interval \(f<a<\infty\). The choice of receivers requires no upper prior on \(a\). Each individual mode recurs at infinitely many radii. For \(kf=1,\ d_z=1/2\), the \((1,1)\) and \((2,1)\) receivers each distinguish \(ka=4\) from \(ka=5\) by more than **\(1.4/k\)** in the ordinary \(L^2(S^2)\)-normalized physical far-field coefficient. Testing the two together gives worst-case separation **\(>1/(25k)\) for all \(ka_1\le4,\ ka_2\ge5\)**. This is a signed modal phase test, including all multiple scattering by the true wall.

The previous [spheroid proof](spheroids.md) identifies the geometry from the full column by inward continuation and high-mode shell energy. Here the focal geometry is given and the measured receiver bank has two members at every radius.

The [axial signed-density argument](prolate-two-axial-modes-all-focal-parameters.md) subsequently reduced the elementary five-mode axial backup in §5 to two sufficiently high consecutive zonal degrees at every focal parameter. The [Dirichlet/Neumann nodal-index proof](prolate-hard-modal-phase.md) establishes two-mode recovery even when the solid's uniform boundary label is unknown. Its two adjacent angular ground modes also work at exactly transverse incidence without using a degree gap of two.

## 1. Reading two exact radial scattering phases from one incident wave

Write \(c=kf>0,\ \xi=a/f>1,\ z=c\xi=ka\). Use the angular basis \(\Phi_{nm}(\eta,\phi)=S_{nm}(\eta)e^{im\phi}\), of unit norm on the physical sphere, for \(-\Delta_{S^2}+c^2\eta^2\). Thus \(\lambda_n=\lambda_{nm}(c)\) in this note uses the convention
\[
 n(n+1)\le\lambda_{nm}(c)\le n(n+1)+c^2.
\]
The DLMF angular separation number in its alternative convention is \(\lambda_{nm}-c^2\). With the conventional real radial \(R_n^{(1)},R_n^{(2)}\), \(R_n^{(3)}=R_n^{(1)}+iR_n^{(2)}\), the physical projection is
\[
 F_n=\int_{S^2} F(\omega,d)\overline{\Phi_{nm}(\omega)}\,d\omega
 = \frac{4\pi i}{k}\overline{\Phi_{nm}(d)}
      \frac{R_n^{(1)}(\xi)}{R_n^{(3)}(\xi)} .
\tag{1}
\]
Here the center is the origin, or its known translation phases have been removed. \(F\) denotes the coefficient of \(e^{ikr}/r\). The plane-wave expansion has incident coefficient \(4\pi i^n\overline{\Phi_{nm}(d)}R_n^{(1)}\). The outgoing scattered coefficient cancels that trace at \(\xi\), and \(R_n^{(3)}\sim(-i)^{n+1}e^{ic\xi}/(c\xi)\) gives (1). These normalizations follow from the [physical separated expansion](https://users.umiacs.umd.edu/~ramanid/pubs/Adelman_Gumerov_Duraiswami_JASA_2014.pdf) and [radial asymptotics, Wronskian and connection formulas](https://dlmf.nist.gov/30.11).

Choose an integer \(m\ge1\) with \(m(m+1)\ge c^2\). Use \(n_0=m\), and take \(n_1=m+1\) if \(d_z\ne0\), or \(n_1=m+2\) if \(d_z=0\). Both incident coefficients in (1) are nonzero. In the fixed \(m\) Sturm–Liouville problem the ground angular mode has no interior zero and the first odd mode has just the equatorial zero. The first excited even mode is nonzero at the equator by uniqueness there. Our nonaxial incidence assumption gives \(|d_z|<1\). Thus the data give the unit complex numbers
\[
 E_n=1-\frac{2k F_n}{4\pi i\,\overline{\Phi_{nm}(d)}}
     =-\frac{\overline{R_n^{(3)}}}{R_n^{(3)}} .
\tag{2}
\]

## 2. Ordering the outgoing radial amplitudes

The radial equation is
\[
 [(\xi^2-1)R']'+[c^2\xi^2-\lambda_n-m^2/(\xi^2-1)]R=0.
\]
In the variable \(z\), the outgoing solution \(u_n(z)=\sqrt{z^2-c^2}\,R_n^{(3)}(z/c)\) has unit outgoing amplitude, and
\[
 u_n''+(1-V_n)u_n=0,\qquad
 V_n(z)=\frac{\lambda_n-c^2}{z^2-c^2}+
             \frac{(m^2-1)c^2}{(z^2-c^2)^2}.
\tag{3}
\]
Its flux \(\Im(\bar u_n u_n')\) is one by the normalization at infinity. Both coefficients in the potential are nonnegative. Write \(w_c(s)=\sinh(cs)/c\), with \(w_0(s)=s\), and \(v_n=(\lambda_n-c^2)w_c+(m^2-1)c^2(w_c*w_c)\), where convolution is on the nonnegative half-line. Then \(V_n(z)=\int_0^\infty e^{-zs}v_n(s)\,ds\). For \(n_1>n_0\) at fixed \(m\), \(v_1-v_0=(\lambda_1-\lambda_0)w_c>0\) on \(s>0\).

The squared outgoing modulus has another positive Laplace representation,
\[
 H_n=|u_n|^2=1+\int_0^\infty e^{-zs}h_n(s)\,ds,
\quad
 h_n(s)=\frac{2v_n(s)}{s^2+4}
 +\frac{2}{s(s^2+4)}\int_0^s(s+t)v_n(s-t)h_n(t)\,dt .
\tag{4}
\]
Indeed (3) gives \(H'''+4(1-V)H'-2V'H=0\). Substituting the Laplace ansatz yields (4). Conversely the Volterra equation has a locally unique continuous solution by Picard iteration, which is nonnegative and monotone in \(v\). To justify the transform throughout \(z>c\), fix \(\alpha>c\). The integral kernel is bounded by \(4v(s-t)/(s^2+4)\). Choose \(S\) with \(4\|e^{-\alpha s}v\|_1/(S^2+4)<1/2\), integrate the inequality on \(S<s<T\) against \(e^{-\alpha s}\), and absorb the part containing the total \(L^1\) norm up to \(T\), using the finite norm on \(s\le S\). Taking \(T\to\infty\) gives finiteness. Smaller admissible \(\alpha\) justify three differentiations at \(z\). The constructed transform tends to 1 at infinity. The products \(u_n^2,|u_n|^2,\bar u_n^2\) form a basis for the third-order equation and have asymptotes proportional to \(e^{2iz},1,e^{-2iz}\). Thus only \(|u_n|^2\) can have limit 1. This proves (4) and in particular \(H_1>H_0\ge1\) at every finite \(z>c\).

## 3. Total relative phase and removal of all radius aliases

Let \(\phi_n\) denote a continuous lift of \(\arg u_n\). The unit flux gives \(\phi_n'=1/H_n\). Hence \(\phi_0-\phi_1\) is strictly increasing, and its total variation is
\[
 L(c)=\int_c^\infty (H_0^{-1}-H_1^{-1})\,dz .
\]
It equals **\((n_1-n_0)\pi/2\)**. First, at \(z\downarrow c>0\) the regular radial first-kind solution behaves as a nonzero multiple of \((z-c)^{m/2}\). The independent second-kind solution has nonzero singular coefficient at power \(-m/2\), by the Wronskian. Therefore each outgoing phase tends to \(\pi/2\) modulo \(\pi\). At infinity their relative phase tends to \((n_1-n_0)\pi/2\) modulo \(\pi\) by the outgoing normalization. This proves the equality modulo \(\pi\).

For the integer ambiguity vary \(c\) from zero to its prescribed value \(c_*\), keeping \(m,n_0,n_1\) fixed. Throughout this interval \(\lambda_n(c)\ge m(m+1)\ge c_*^2\). The eigenvalues depend continuously on \(c\) by the bounded angular potential variation and min–max in the fixed \(m\) space. The construction of (4) varies continuously on compact \(s\)-intervals. The preceding weighted estimates are uniform for any \(\alpha>c_*\); locally one may take any \(\alpha>c\) in a smaller neighborhood of the parameter \(c\). Since \(h_n(s)=O(s)\) near zero uniformly, they also give \(H_n(z)-1=O(z^{-2})\) uniformly for large \(z\) by splitting the Laplace integral at \(s=1\). At the moving lower endpoint the integrands in \(L\) are bounded by one since \(H_n\ge1\). These facts give continuity of \(L(c)\), including \(c=0\).

At \(c=0\), (3) reduces to the spherical Bessel equation for the Riccati–Hankel function \(z h_n^{(1)}(z)\). For adjacent \(n\), the ratio \(h_{n+1}^{(1)}/h_n^{(1)}=n/z-(h_n^{(1)})'/h_n^{(1)}\) has strictly negative imaginary part by its outgoing flux. It tends in direction to the positive real axis as \(z\downarrow0\), and to \(-i\) at infinity. Its phase change is exactly \(-\pi/2\), without an extra winding inside that open half-plane. Adding adjacent changes handles a degree gap of two. Thus \(L(0)=(n_1-n_0)\pi/2\), and continuity together with the congruence fixes \(L(c)\) at this value.

It follows that \(E_1/E_0=\exp(2i(\phi_0-\phi_1))\) moves strictly around the unit circle through \(\pi\) radians for adjacent degrees, or \(2\pi\) for the two even degrees. In the latter case the two endpoint limits agree but neither endpoint is admissible. The ratio is therefore injective on the entire finite open radius range. Conversely each single \(E_n\) traverses the circle infinitely many times since \(\phi_n'\to1\), giving genuine equal-complex-reading examples for any one of these modal receivers.

## 4. An explicit lower bound in physical far-field units

Take \(c=1,\ m=1,\ d_z=1/2,\ n_0=1,\ n_1=2\). For \(4\le z\le5\), angular min–max gives \(\lambda_1-\lambda_0\ge3,\ V_0\le2/15,\ V_1\le6/15\). Equation (4) gives \(H-1\le V/2+V(H-1)\) at each \(z\), by the uniform denominator bound \(4/(s^2+4)\le1\). Hence \(H_0H_1\le(14/13)(4/3)=56/39\). On the other hand,
\[
 H_1-H_0\ge2(\lambda_1-\lambda_0)\int_0^\infty\frac{e^{-zs}s}{s^2+4}\,ds
 \ge\frac{\lambda_1-\lambda_0}{2z^2+3}.
\]
The first inequality keeps only the difference of the source terms of (4), using \(w_c(s)\ge s\); the Volterra contributions have nonnegative difference. The second follows from Cauchy–Schwarz applied to \(1/\sqrt{s^2+4}\) and \(\sqrt{s^2+4}\) with integration weight \(s e^{-zs}\). The phase gap between the two levels is therefore at least \(117/2968\), and less than \(\pi/2\). The ratio (2) moves in Euclidean distance by at least \(2\sin(117/2968)\). Telescoping the ratio of two unit numbers implies that in at least one mode the quantity \(R^{(1)}/R^{(3)}\) moves by at least \(\sin(117/2968)/2\).

To convert to physical units, both normalized angular values at \(d_z=1/2\) have magnitude greater than \(1/6\). In their respective parity subspaces the unperturbed lowest spherical harmonics have magnitude \(\sqrt{3/(8\pi)}\sqrt{3/4}\) and \(\sqrt{15/(8\pi)}\sqrt{3/4}/2\). Let \(U=n(n+1)+1,\ L=n+2,\ g=L(L+1)-U\). The sum of the squared higher expansion coefficients of \(\Phi_n\) is at most \(1/g^2\) by the angular eigen-equation and \(\|\eta^2\Phi_n\|_2\le1\). The higher terms evaluated at \(d\) have total magnitude at most
\[
 \left(\frac1{4\pi}\sum_{\ell\ge L}\frac{2\ell+1}{[\ell(\ell+1)-U]^2}\right)^{1/2}
 \le\frac1{\sqrt{4\pi}}\sqrt{\frac{2L+1}{g^2}+\frac1g},
\]
by Cauchy–Schwarz on the projected right-hand side, the spherical addition theorem, and the decreasing integral test. Subtract this bound from the displayed spherical value multiplied by \(\sqrt{1-g^{-2}}\). The results exceed \(1/6\) for \(g=9,13\), respectively. Formula (1) now proves
\[
 \max_{n=1,2}|F_n(5)-F_n(4)|
 \ \ge\ \frac{\pi}{3k}\sin(117/2968)\ >\ \frac1{25k}.
\]
Exactly the same lower bound holds **uniformly for \(c<z_1\le4,\ z_2\ge5\)**. Indeed the relative phase increment increases with the interval, while its total variation on the entire radial half-line is only \(\pi/2\). The sine in the estimate is therefore still on its increasing branch, regardless of how many full turns the individual eigenphases have made. At the specific endpoints \(4,5\), the individual phase increments \(\int_4^5 H_n^{-1} dz\) are each in \([3/4,1]\). Hence each individual physical far coefficient moves by at least \((2\pi/(3k))\sin(3/4)>1.4/k\). The [numerical separated forward solve](prolate_two_mode_check.py) gives \(k|\Delta F_1|=3.086013\), \(k|\Delta F_2|=3.229835\); doubling the radial step and reducing the angular basis changes the two complex readings by less than \(2.3\times10^{-8}/k\). Only the preceding analytic bounds are used for the certified margins.

**What worked.** Each known receiver contains a radius-dependent scattering phase observable despite individual radial resonances. The relative phase has one sign of motion and a known total winding, allowing two receivers to remove every ambiguity in the confocal size.

**What failed.** At exactly axial incidence all \(m\ge1\) receivers vanish. The \(m=0\) radial potential has a negative inverse-square term at the focal endpoint, so the positive Laplace argument above does not address that case. Unknown focal geometry also lies outside this two-receiver theorem.

## 5. Exactly axial illumination, five fixed modes and no radius guard

For every \(c>0\) the axial family is also identifiable over all \(z>c\) by at most **five** radius-independent coefficients in (1), now with \(m=0\). Every axisymmetric angular mode has nonzero endpoint value at \(d_z=\pm1\) by its regular Frobenius equation. The following selection depends only on the known focal scale and frequency.

1. Take the two modes of degree 0 and 1. There exists \(Z>c\) such that their relative phase \(E_1/E_0\) is injective on \([Z,\infty)\). In fact the Volterra construction (4) still holds for a signed \(v\), using absolute values and the same weighted-norm estimates for absolute convergence. Near zero \(v=(\lambda_n-c^2)s+O(s^3)\), so \(h=(\lambda_n-c^2)s/2+O(s^3)\). Thus \(H_n(z)=1+(\lambda_n-c^2)/(2z^2)+O(z^{-4})\). It follows that \(1/H_0-1/H_1\) is strictly positive eventually and has integrable tail of size \(O(Z^{-1})\). Increasing \(Z\) gives total phase motion below \(\pi\) on that tail.
2. Choose adjacent high degrees \(h,h+1\) so that \(|E_n(z)-1|<1/4\) for both \(n\) throughout \(c<z\le Z\). To justify this simultaneous choice, the physical far-field norms remain bounded uniformly on this core. On compact subintervals away from \(c\), this is smooth dependence of the exterior problem on a smooth wall. At \(z\downarrow c\), the prolate solids decrease to a segment of zero Newtonian capacity; their capacities tend to zero by outer regularity. For instance the vanishing follows by testing with a logarithmic tube cutoff of outer radius tending slowly to zero, with endpoint contributions also vanishing. The [Yukawa comparison](soft-yukawa-comparison.md) bounds the scattered field at large \(x\) by \(C\,p_K(x)\) uniformly for small capacity: \(|V|\le C Y_k*\mu_K\) and \(2k^2 N*Y_k*\mu_K=2(N-Y_k)*\mu_K\), while the exterior boundary inverse is bounded as \(\|(N-Y_k)*\mu_K\|_\infty\le k\,\mathrm{cap}(K)/(4\pi)\to0\). Consequently \(\sup|F|=O(\mathrm{cap}(K))\) near the endpoint.

   The angular endpoint first-kind values satisfy \(|\Phi_{n0}(\pm1)|\sim\sqrt{(2n+1)/(4\pi)}\). Indeed at high degree the spectral distance of the angular eigenvalue to the other unperturbed degrees is \(\gtrsim n\), so the coefficient on the normalized spherical \(Y_n^0\) has modulus \(1-O(n^{-2})\). By the same projected-potential Cauchy–Schwarz argument as in §4 the absolute sum of all remaining terms at the pole is bounded by
   \[
   c^2\left[\sum_{\ell\ne n}
   \frac{2\ell+1}{4\pi[\ell(\ell+1)-\lambda_n]^2}\right]^{1/2}=O(n^{-1/2}).
   \]
   The sum bound follows from \(|\ell(\ell+1)-\lambda_n|\gtrsim|\ell-n|(\ell+n+1)\) uniformly for large \(n\). Now (1) and the uniform far norm imply \(E_n\to1\) on the core.

   In particular \(E_{h+1}/E_h\) is within \(1/2\) of \(1\) on that core. At \(z\to\infty\), the same relative phase tends to \(-1\) by the outgoing asymptotic for adjacent degrees. Choose a finite \(Z'>Z\) so that the ratio is within \(1/2\) of \(-1\) for all \(z\ge Z'\). These two modes distinguish every core radius from every such distant radius.
3. Select one more \(m=0\) degree \(b\) with \(b(b+1)>(Z')^2\). This single mode separates every pair \(c<z_1<z_2\le Z'\). An equality of its readings would give zero of the cross determinant of \(R_b^{(1)},R_b^{(2)}\) at the two radii, hence a nonzero linear combination with Dirichlet values at both. The radial equation multiplied by that combination and integrated would give
   \(\int[(\xi^2-1)|R'|^2+(\lambda_b-c^2\xi^2)|R|^2]=0\), impossible on this interval.

Every pair either lies above \(Z\), lies below \(Z'\), or has one member below \(Z\) and the other above \(Z'\). The five projections cover all three alternatives. A known finite upper radius alone only needs the last barrier mode, for either axial incidence direction.

**What worked.** The first two axial modes resolve sufficiently large radii despite individual phase wrapping. Strongly suppressed adjacent modes on the bounded core then distinguish that core from infinity, and a single additional angular mode covers the finite intermediate range.

**What failed.** This count gives no sharp minimal number of axial receivers. The positivity proof for two nonaxial modes does not apply to \(m=0\), and the five selected axial degrees can depend on \(kf\).

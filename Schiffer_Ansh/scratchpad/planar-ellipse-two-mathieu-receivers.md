# Two Mathieu receivers identify every confocal ellipse and its wall condition

Fix two distinct foci in the plane, a frequency \(k>0\), and any single incident plane-wave direction \(d\). Among all ellipses with those foci, **two complex linear far-field measurements identify both the semimajor axis and an unknown homogeneous Dirichlet or Neumann condition**. One complex linear reading suffices for every size with known Dirichlet condition. With the label unknown, one reading suffices if the true semimajor axis is sufficiently large, among all competing sizes. The same two-receiver classification includes a Dirichlet or Neumann focal segment as a degenerate competitor. Four prescribed Mathieu weights for each \(kf\) suffice as a fixed receiver bank for every incidence: one takes two of these four according to \(d\).

## 1. Angular acquisition and the half-integer radial potential

Center the data at the midpoint and align the foci at \((\pm f,0)\). For an original center \(x_0\) the centering factor is \(\exp(ik(\hat x-d)\cdot x_0)\). Put \(c=kf\), \(z=c\cosh\mu\), \(p=z^2-c^2\). The physical point \(kX=(z\cos\theta,\sqrt p\sin\theta)\). Use real \(L^2(d\theta)\)-orthonormal angular modes of \(-\partial_{\theta\theta}+c^2\cos^2\theta\). At each large degree \(j\) take its even and odd modes in reflection \(\theta\mapsto-\theta\); each has eigenvalue in \([j^2,j^2+c^2]\) by parity-sector min–max. Uniformly on the entire circle these modes, after signs are fixed, differ by \(O_{c_*}(1/j)\) from \(\cos(j\theta)/\sqrt\pi\) and \(\sin(j\theta)/\sqrt\pi\) for \(0\le c\le c_*\). Indeed in the corresponding parity sector the off-degree Fourier coefficients are those of \(-c^2\cos^2\theta\,\Phi\) divided by \(\ell^2-\lambda\). Their absolute sum is at most \(c_*^2(\sum_{\ell\ne j}|\ell^2-\lambda|^{-2})^{1/2}=O_{c_*}(1/j)\), and the native unit coefficient has modulus \(1-O_{c_*}(j^{-2})\). Thus at each of degrees \(j=N,N+1\), select the parity with larger \(|\Phi(d)|\); both selected values exceed a fixed positive constant for sufficiently large \(N\), uniformly in \(d\). We will prove the radial bounds for every one of the four choices of the two parities. For each proof keep the choices fixed throughout \(0\le c\le c_*\).

Write \(R_j=\sqrt{\pi/2}\,(\mathrm{Mc}^{(3)}_j\text{ or }\mathrm{Ms}^{(3)}_j)\), \(J_j=\Re R_j\). The plane-wave projection on a chosen mode is \(2\pi i^j\Phi(d)\,J_j/\sqrt{\pi/2}\). With far-field convention \(u^s=e^{ikr}F(\hat x)/\sqrt r+O(r^{-3/2})\), the outgoing mode contributes \(e^{-i(j\pi/2+\pi/4)}\Phi/\sqrt k\) per unit coefficient. These formulas follow also from the standard radial Mathieu integral and large-radius normalization. Therefore for either wall label its exact calibrated reading is

\[
 E_j=1+\frac{\sqrt k\,e^{i\pi/4}F_j}{\sqrt{2\pi}\,\Phi(d)}
 =-e^{-2i\Theta_j},\qquad
 \Theta_j=\arg R_j\ \text{(soft)},\quad\Theta_j=\arg\partial_\mu R_j\ \text{(hard)}.
\]

Indeed the scattered radial multiple cancels the actual incident value or derivative on the ellipse. Here \(F_j=\int F\Phi\,d\theta\). The radial equation and its outgoing normal form \(u=p^{1/4}R\) are

\[
R_{\mu\mu}=(\lambda-z^2)R,\qquad
u''+(1-V)u=0,\qquad
V=\frac{A}{p}-\frac{3c^2}{4p^2},\qquad
A=\lambda-c^2-\tfrac14 ,
\]

where the last two derivatives are with respect to \(z\). In particular, \(u\sim e^{i(z-j\pi/2-\pi/4)}\), \(\Im(\bar u u')=\Im(\bar R R_\mu)=1\). The potential follows by removing \(zR'/p\) from the equation for \(R\). At \(c=0\) the normalized regular and outgoing factors are \(\sqrt{\pi/2}\,J_j^{\rm Bessel}(z)\) and \(\sqrt{\pi/2}\,H_j^{(1)}(z)\). [Angular/radial plane-wave formula](https://dlmf.nist.gov/28.28.i) · [Modified Mathieu equation](https://dlmf.nist.gov/28.20.i) · [Outgoing normalization](https://dlmf.nist.gov/28.25)

## 2. Separation of the core and oscillatory radii

Here are the estimates needed to use the [signed Volterra comparison](prolate-two-axial-modes-all-focal-parameters.md) with the planar radial coefficient. Take \(b=100(1+c_*)\), \(T_N=N^2/[2(1+c_*)]\), and \(z_*=N/2>b+1\). Put \(w(s)=\sinh(cs)/c\), with \(w(s)=s\) at \(c=0\). The density of \(V\) is \(v=Aw-3c^2(w*w)/4\). For \(s\le T_N\),

\[
\frac{c^2(w*w)(s)}{w(s)}=\frac{cs\coth(cs)-1}{2}\le \frac{cs}{2}.
\]

Since \(A\ge N^2-c_*^2-1/4\) and \(\Delta=\lambda_{N+1}-\lambda_N\ge2N+1-c_*^2\), both densities exceed \(C N^2s\) on this whole interval, and their difference is \(\Delta w(s)\). The positive spectral majorant \(Aw+3c^2(w*w)/4\) gives absolute domination of the signed squared-outgoing density \(h\) as in the cited proof, where \(H=|u|^2=1+\mathcal Lh\). Its majorant potential satisfies \(\int_t^\infty\widetilde V\le 4(N+2)^2/t\) on \(t\ge b/2\). The Jost integral therefore bounds \(\widetilde H(t)\le\exp(8(N+2)^2/t)\). Local positive Volterra iteration gives \(h_{\rm hi}-h_{\rm lo}\ge 2\Delta w/(4+s^2)\) up to \(T_N\), and each \(h\ge C N^2s/(4+s^2)\) there. The absolute remainder past \(T_N\) of the Laplace integral is bounded by \(\exp[-(z-b/2)T_N+16(N+2)^2/b]\le e^{-zT_N/4}\) for \(z\ge b\) and \(N\) large. For a derivative the same bound multiplied by \(T_N\) works before the final exponential simplification. Integrating the positive part on \([0,1/z]\) now gives on \(z\ge b\)

\[
H_{\rm hi}>H_{\rm lo}\ge\tfrac12,\qquad
H_{\rm hi}-H_{\rm lo}\ge\frac{\Delta}{20z^2},\qquad
-H'_{\rm hi}>-H'_{\rm lo}>0.
\]

For the lifts \(\theta_j=\arg R_j\), \(\theta'_j=1/H_j\). Thus \(G=\theta_N-\theta_{N+1}\) increases strictly on \(z\ge b\), and the last unit interval before \(z_*\) contributes at least \(c_1e^{-C N}/N\) to \(G(z_*)-G(b)\) by the displayed upper bound on \(\widetilde H\).

At \(z=b\), both first-kind functions have magnitude \(O_b(e^{-\gamma N\log N})\). To verify this uniformly for all four modes, use the plane-wave formula at an auxiliary direction maximizing \(|\Phi|\). Its angular integrand on that ellipse is the exponential of a degree-one trigonometric polynomial of norm at most \(b\). Taylor truncation at \(j/2\) bounds its high Fourier tail superexponentially. For a degree \(j\) angular eigenfunction, its ordinary Fourier projection to \(\ell\le L\le3j/4\) has norm at most \(C_{c_*}j^{-2}\) times the projection to \(\ell\le L+2\), by the potential bandwidth two and the gap to the compressed angular spectrum. Starting at \(L=\lfloor j/2\rfloor\) and iterating \(\lfloor j/8\rfloor\) times gives the same superexponential bound for the lower modes. Division by \(\max|\Phi|\ge(2\pi)^{-1/2}\) now gives the asserted bound on \(J(b)\). This auxiliary computation estimates a known function of the given geometry.

The real regular \(J\) has no zero for \(c<z\le z_*\): it is even in \(\mu\) with nonzero value at zero for the cosine-like mode, and odd with nonzero initial derivative for the sine-like mode. This follows from the plane-wave integral by reflecting \(\theta\); a nonzero solution of the ordinary \(\mu\) equation cannot have both initial data zero. Integrating \(J_{\mu\mu}=(\lambda-z^2)J\) gives the fixed sign thereafter up to \(z_*\). At \(c=0\) Bessel regularity gives positive sign. The Jost integral at \(b\) is continuous in \(c\); its real part cannot cross zero there and its imaginary part cannot vanish by \(H(b)\ge1/2\) and the bound on \(J(b)\). At \(c=0\) its imaginary part \(Y_j^{\rm Bessel}(b)\) is negative for large \(j\) by fixed-argument large-order asymptotics. Thus the physical core lifts lie in the open right half-plane and, by strict flux monotonicity, in a common interval \((-\pi/2,-\pi/2+\varepsilon_N]\) on \(c<z\le b\), \(\varepsilon_N=O_b(e^{-\gamma' N\log N})\). [Bessel large-order formulas](https://dlmf.nist.gov/10.19.i)

As in the signed Volterra proof, \(G(\infty)=G(b)+\int_b^\infty(1/H_N-1/H_{N+1})\,dz\) is continuous on \(0\le c\le c_*\), since the transform gives \(H_j-1=O_{N,c_*}(z^{-2})\) uniformly. Relative outgoing phases give \(\pi/2\) modulo \(2\pi\). At \(c=0\) the cylindrical identity \(H_{j+1}^{(1)}/H_j^{(1)}=j/z-(H_j^{(1)})'/H_j^{(1)}\) makes this ratio strictly lower half-plane by positive flux, starting in the positive real direction at zero and ending at \(-i\). Hence the chosen lift has \(G(\infty)=\pi/2\) throughout. We have proved

\[
|G|\le\varepsilon_N\quad(c<z\le b),\qquad
-\varepsilon_N\le G<\pi/2,\qquad G(z_*)>2\varepsilon_N .
\]

Two soft measurements identify every size: within the forbidden core \(z\le z_*\) one regular factor is positive, and its strictly increasing phase cannot repeat modulo \(\pi\). The relative phase separates \([b,\infty)\) and also every pair straddling \((c,b)\) and \((z_*,\infty)\). The same three regions give the one-complex-receiver conclusion using \(S=E_N+E_{N+1}\): the phase of \(S\) gives the strictly increasing sum of the two lifts in \((-\pi,\pi)\) on the core, while \(|S|=2\cos G\) distinguishes all the other pairs by strict increase of \(G\) after \(b\) and \(G(z_*)>2\varepsilon_N\). The treatment of an initially negative \(G\) is detailed in the [one-receiver proof](oblate-one-soft-reading-and-disk-limit.md).

## 3. Hard walls, crossed labels and the focal segment

Write \(D_j=\arg R_{\mu,j}=\theta_j+\delta_j\). With \(g=z/(2p)\) the flux identity gives

\[
\delta_j=\pi/2+\arctan(gH_j-H_j'/2),\qquad
gH_j-H_j'/2=-\tfrac12\partial_\mu |R_j|^2 .
\]

On \(z\ge b\) the Volterra inequalities give \(\pi/2<\delta_{\rm lo}<\delta_{\rm hi}<\pi\), with \(\delta_{\rm lo}\ge\pi/2+\arctan(1/(4z))\). On the fixed core \(\partial_{\mu\mu}|R_j|^2=2|R_{j,\mu}|^2+2(\lambda_j-z^2)|R_j|^2>0\), so \(gH_j-H'_j/2\ge1/(4b)\), including at \(\mu=0\) in the right-hand expression. In the core the interval containing both shifts has length strictly below \(\pi/2-\varepsilon_N\); between \(b\) and \(z_*\) the same lower-end margin is \(\arctan(1/(4z_*))>\varepsilon_N\). Above \(z_*\), \(0<G<\pi/2\) and \(0<\delta_{\rm hi}-\delta_{\rm lo}<\pi/2\). Thus globally

\[
-\pi/2<D_N-D_{N+1}<\pi/2.
\]

A simultaneous return with either pair of labels supplies two real radial solutions satisfying the same separated wall conditions on the same interval. The relative soft and hard half-turn bounds force equal integers in the two phase-return equations. For clarity, on a hard-hard interval the integer \((D_j(\mu_2)-D_j(\mu_1))/\pi\) is the number of interior zeros, since \(\theta_j<D_j<\theta_j+\pi\) and \(\theta_j\) is strictly increasing. For \(D_j(\mu_H)-\theta_j(\mu_D)=l_j\pi\) the count is \(l_j-1\) when \(\mu_D<\mu_H\) and \(-l_j\) in the reverse order. Hence the same shell oscillation index would be required. Both modes obey the identical ordinary shell operator \(-\partial_{\mu\mu}-c^2\cosh^2\mu\) with distinct eigenvalues \(-\lambda_j\). Equal interior zero counts are impossible. Opposite labels at the same size are already distinguished by the Wronskian. This proves the two-receiver unknown-label result.

At the focal segment \(\mu=0\) the two face traces are represented by the two angular half-circles. The conformal Dirichlet energy in \((\mu,\theta)\) is the ordinary gradient integral, and the Helmholtz mass has a bounded weight proportional to \(\sinh^2\mu+\sin^2\theta\). A finite-energy physical solution has local unweighted \(L^2\) up to \(\mu=0\) by integrating its controlled radial derivative back from a positive slice. Zero Dirichlet trace on the physical faces therefore gives zero projected value at \(\mu=0\). For the Neumann screen, test the finite-energy weak equation with the product of a smooth angular mode and a smooth radial cutoff up to \(\mu=0\). The product has finite physical energy near both tips, and the face values can differ. Integration of the resulting ordinary radial equation gives zero projected normal derivative there. The unit radial Wronskian holds at this ordinary endpoint. The bounds just obtained on \(G\) and \(D_N-D_{N+1}\) persist there with a strict margin, and the positive-radius comparisons continue to hold on the closed interval. In particular the possible soft core phase sum can start at \(-\pi\), but never wraps a full \(2\pi\) before \(z_*\).

Finally \(R_j\) has tail phase \(z-j\pi/2-\pi/4+O(z^{-1})\). The [single-receiver demodulation](spheroid-one-reading-unknown-label-large-radius.md) applies to the same two-mode sum with the planar \(g=z/(2p)\): the moduli again satisfy \(|S|=\Delta/z+O(z^{-3})\) and are eventually strictly decreasing for both labels. The bounded-core moduli stay positive even at the focal segment. In this convention \((S/|S|)\exp(2i\Delta/|S|)\) tends to \((-1)^N\) on the soft branch and \(-(-1)^N\) on the hard branch. The real part recovers the label at sufficiently large true size and then the strict modulus inverse recovers size.

**Numerical cross-check.** The accompanying [NumPy calculation](planar-ellipse-receiver-check.py) compared the incident plane-wave angular integrals to independent backward physical radial ODE integration at \(c=1.3\), degrees 4 and 5, and \(z=2.5,7,18\). Three incident directions selected even/even, odd/odd and even/odd mode pairs. The largest absolute error was \(2.95\times10^{-9}\) for the regular value, \(1.24\times10^{-8}\) for its \(\mu\) derivative, and \(3.81\times10^{-12}\) for unit flux. At \(z=1000,8000\) the real decoder had the predicted signs for both labels and magnitude above 0.99972. These are floating-point calibration checks. The all-radii result uses the analytic estimates above.

**What worked.** The planar normal form has a signed term corresponding to an effective half-order. Its transform remains positive out to order \(N^2\). Angular even/odd selection provides a uniformly active pair at every prescribed direction, and the ordinary radial equation in \(\mu\) gives both a common Sturm comparison and a regular focal-screen endpoint.

**Where it stops.** The foci, frequency and incidence are specified. The conclusion compares ellipses with that focal pair. Full-pattern recognition of an arbitrary obstacle against a circle or ellipse uses the distinct angular tail tests in [the soft reconstruction](mathieu-data-test.md) and [the hard reconstruction](hard-ellipse-pattern-reconstruction.md). The estimates do not optimize the smallest angular order or give uniform noisy reconstruction for very large \(kf\).

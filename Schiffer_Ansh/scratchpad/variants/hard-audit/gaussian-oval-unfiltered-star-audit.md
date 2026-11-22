# The original focused receiver excludes every star-shaped buried obstacle in the full test disk

Fix the planar example's wavenumber \(k=16\), incident plane \(I(x)=e^{16i x_1}\), and true soft oval with counterclockwise wall
\[
 z(t)=2e^{it}+.32e^{i(.22-t)}+.16e^{i(.85-2t)}+.045e^{i(-.41-3t)} .
\]
Write \(p=z(2.12)\), \(c=(.10,-.57)\). At the original 96 equally spaced receive directions \(\omega_j=(\cos(2\pi j/96),\sin(2\pi j/96))\), take the positive weights \(w_j\) proportional to \(\exp(36(\omega_{j,1}-1))\), summing to one. The exact original receiver is
\[
          V(x)=\sum_j w_j\exp[-ik\omega_j\cdot(x-p)] .
\]
With the normalized native conormal \(q_J=\partial_{\nu_J}U_J\) of a soft candidate \(J\), the measured scalar is \(L_J=\int_{\partial J}Vq_J\). This is a sum over receivers of the **one incident** far-field column.

**Result.** The original unfiltered scalar for **every** smooth star-shaped \(K\subset\bar B_{.8}(c)\) satisfies \(|L_K|<19.671689\), while the true outer oval gives \(|L_D|>24\). The star center may lie anywhere in the trial solid and the inner normal support can vanish. Sections 1–3 first obtain the independent conditional upper \(21.438312\) assuming a complete-column collision. Section 4 checks a filtered scalar test. Section 5 proves the stronger unconditional original-scalar separation by bounding physical incoming and receiving angular orders separately, without changing either the incident plane or the receiver.

## 1. The shifted shell pressure

Write \(h_J(x;b)=(x-b)\cdot\nu_J(x)\) and \(P_J(b)=\int_{\partial J}h_J(x;b)|q_J(x)|^2\,ds\). If the complete columns coincide then the total field \(U_K\) has trace zero at both \(\partial K\) and \(\partial D\), with the two native conormals there. For every \(b\), the shell Rellich identity is
\[
     2k^2\|U_K\|_{L^2(D\setminus K)}^2=P_D(b)-P_K(b).
\]
Choose any star center of \(K\) for \(b\). Then \(P_K(b)\ge0\). The interval geometry check on the original parametrization gives \(h_D(\cdot;c)>1.08\) and \(\operatorname{dist}(c,\partial D)>1.05\). The point \(c\) is inside: the homotopy from \(2e^{it}\) to \(z(t)\) misses \(c\) since its perturbation has modulus \(\le .525\), and \(|c|<.58\). Therefore \(B_{1.05}(c)\subset D\). Pointwise comparison yields \(h_D(\cdot;b)\le(1+.8/1.08)h_D(\cdot;c)\).

For the native pressure at \(c\), set \(X=x-c,\ r=|X|,\ h=h_D(x;c)\),
\[
 A^2=\int_{\partial D}\frac{1/4+k^2(X_1-r)^2}{h}\,ds,\qquad
 J=\int_{\partial D}\nu_1(X_1-r)\,ds .
\]
The bound \(\sqrt{P_D(c)}\le A+\sqrt{A^2-2k^2J}\) follows by applying the outgoing Morawetz identity to \(v=U_D-I\). In two dimensions its multiplier is \(Mv=X\cdot\nabla v+(1/2-ikr)v\), and its flux is \(2\operatorname{Re}(\overline{Mv}\nabla v)+X(k^2|v|^2-|\nabla v|^2)\). The nonnegative volume density is \(|\partial_r v-ikv|^2+|\nabla_{\tan}v|^2\); the flux integral at infinity is zero by outgoing asymptotics. On the wall the integral with the solid normal is \(P_D(c)-2\operatorname{Re}\int\overline{[1/2+ik(X_1-r)]I}\,q_D+2k^2J\le0\). Weighted Cauchy gives the positive quadratic root above. The interval quadrature on 4096 actual wall panels gives
\[
    \sqrt{P_D(c)}<177.468408,\qquad \|U_K\|_{L^2(D\setminus K)}<10.347922.
\]

## 2. A supported test of the unfiltered receiver

Let \(\rho=|x-c|\), \(a=.8,\ R=1.05,\ W=R-a\). Set \(\chi=1\) for \(\rho\le a\), zero for \(\rho\ge R\), and \(\chi=1-3u^2+2u^3\), \(u=(\rho-a)/W\), in between. Both endpoint derivatives vanish, so the piecewise second derivative has no surface delta. Green's identity for \(U_K\) against \(\chi V\) gives the exact bilinear formula
\[
       L_K=\int_{a<\rho<R}U_K
               [(\chi''+\chi'/\rho)V+2\chi'\partial_\rho V]\,dx .
\]
The sign uses the physical normal pointing out of \(K\); reversing both conormal conventions leaves the absolute value unchanged. The cutoff annulus lies entirely inside the shell. For the fixed original weights define its force \(F=(\chi''+\chi'/\rho)V+2\chi'\partial_\rho V\). The companion certified calculation gives \(\|F\|_{L^2}<2.071751\). Multiplying the full interval bounds before rounding gives the conditional upper \(21.438311396\). This estimate needs no lower bound on \(h_K\), no curvature or reach bound, and no pointwise estimate on \(q_K\).

## 3. Independent enclosure of the annular force

The [finite interval checker](../../gaussian-oval-unfiltered-star-audit.py) uses Python and python-flint. A normal installed flint package suffices; an optional first argument is an alternate package directory. All sums, roots, exponentials, geometry and quadrature values are enclosed by real or complex Arb balls. In polar coordinates about \(c\), put \(e_\theta=(\cos\theta,\sin\theta)\), \(b_j=k e_\theta\cdot\omega_j\), and \(a_j=w_j e^{-ik(c-p)\cdot\omega_j}\). Then
\[
 F(\rho,\theta)=\sum_j a_j e^{-i\rho b_j}
                    [\,\chi''+\chi'/\rho-2i\chi'b_j\,] .
\]
For real variables the radial integrand is \(H=\rho F\overline F\); continue the second factor by conjugating the coefficients of its series in the real arguments. The following absolute strip bounds are generous.

* In the angular strip \(|\operatorname{Im}\theta|\le1/2\) with real \(\rho\in[a,R]\), \(|b_j|\le16\cosh(.5)\), each exponential factor has modulus \(\le\exp(16R\sinh(.5))\), \(|\chi'|\le6\), and \(|\chi''+\chi'/\rho|\le104\). Thus \(|H|<10^{14}\).
* Write \(\rho=(a+R)/2+(W/2)\cos\tau\). On \(|\operatorname{Im}\tau|\le1\) with real \(\theta\), \(|\rho|<1.12,\ |\rho|>.73,\ |\operatorname{Im}\rho|<.15\). The corresponding \(|u|,|1-u|<1.28,\ |\chi'|<40,\ |\chi''|<149\), giving \(|\chi''+\chi'/\rho|<205\), and \(|H|<10^{10}\). These estimates use the polynomial continuation from inside the annulus; no continuation through the physical cutoff endpoints is needed.

Use 144 equally spaced angles. For a bounded periodic analytic function on the angular strip, the trapezoidal error in its mean is bounded by \(2\cdot10^{14}/(\exp(144/2)-1)\) by Fourier aliasing. Radially take \(\tau_j=2\pi j/88\) and normalized positive weights
\[
     \frac1{88}\left(1+2\sum_{\substack{2\le m<44\\m\ {\rm even}}}
                                   \frac{\cos(m\tau_j)}{1-m^2}\right).
\]
Their sum is one. Positivity follows from \(\sum_{m=2,4,\ldots}2/(m^2-1)=1\). They integrate exactly each \(\cos(m\tau)\) for \(0\le m<44\) against the radial uniform mean \(W^{-1}d\rho\), as is seen by integrating the Chebyshev polynomials on \([-1,1]\). The remaining analytic cosine tail gives radial error at most \(4\cdot10^{10}e^{-44}/(1-e^{-1})\): twice the tail sup norm suffices since the exact and discrete rules are positive. Both strip bounds hold uniformly in the real variable of the other rule. The integral then has the prefactor \(2\pi W\) times the double normalized mean. The certified upper is \(2.071750519837\) after taking the square root.

## 4. Independent audit of the filtered scalar comparison

Modulate the original complex coefficients about \(c\); take their discrete Fourier coefficients \(\beta_m=\sum_jw_j e^{ik(p-c)\cdot\omega_j}e^{-im\theta_j}\). Reconstruct only \(34\le m\le42\) with the sign \(+im\theta_j\) and factor \(1/96\). The centered physical test is then the sum with phase \(e^{-ik(x-c)\cdot\omega_j}\). This convention reproduces the selected DFT components exactly. Each discrete mode has aliases of orders \(m+96\ell\), up to an immaterial overall sign in the standing-mode expansion, all having absolute order at least 34. In \(B_1(c)\) the Sonine bound \(|J_\ell(t)|\le(t/2)^\ell/\ell!\) bounds the modal field by \(2\sum_{\ell\ge34}8^\ell/\ell!\). The radial derivative recurrence bounds its derivative by \(32\sum_{\ell\ge33}8^\ell/\ell!\). These estimates apply before multiplying by \(\sum_m|\beta_m|<5.43\).

For an arbitrary star center \(b\in K\), let \(X=x-b\). For this experiment use a cubic cutoff from \(.8\) to \(1\) about \(c\), and let \(v=U_K-(1-\chi)I\). Then \(v\) is outgoing, has zero trace on the whole wall, and \((\Delta+k^2)v=f=(\Delta+k^2)(\chi I)\) is supported on \(.8<|x-c|<1\). The cutoff has \(|\chi'|\le7.5,|\chi''|\le150,|\Delta\chi|<160\), so \(\|f\|_\infty<400\). Replace \(r\) in the imaginary part of the multiplier of §1 by \(\eta=\max(|X|,1.8)\). The phase is continuous and Lipschitz. In \(|X|<1.8\) the volume density is \(|\nabla v|^2+k^2|v|^2\); outside it is the nonnegative outgoing radial square plus tangential energy. The interface flux cancels and the far-circle flux tends to zero. At the physical wall the solid-normal flux is \(((x-b)\cdot\nu)|\partial_\nu v|^2\ge0\). The forcing support satisfies \(|X|\le1.8\), so Cauchy on that support gives
\[
 \|v\|_{L^2(A_1)}
 \le {2\over k}\sqrt{2(1.8)^2+1/(4k^2)}\,\|f\|_{L^2(A_1)},\quad
 A_1=\{.8<|x-c|<1\}.
\]
Since \(|A_1|^{1/2}<1.065\), addition of \((1-\chi)I\) gives \(\|U_K\|_{L^2(A_1)}<140\). The same Green cutoff as in §2, the two alias tails and the certified modal norm now give \(|L_{K,{\rm filtered}}|<.042807\), whereas the certified native filtered outer reading exceeds \(7.0360879\). In contrast to the shell pressure in §1, this forced exterior estimate is unconditional on a full-data collision; it bounds the filtered scalar of each such \(K\) separately. The signs, cutoff support, constants and DFT normalization check.

## 5. The original unfiltered scalar alone distinguishes the entire star-shaped class

Work about the disk center \(c\). Write the outgoing plane-wave scattered field of the trial obstacle outside its disk as \(\sum_{n\in\mathbb Z} b_n H_n^{(1)}(kr)e^{in\theta}\). First we bound \(\|b\|_{\ell^2}\), with no use of the outer oval. Expand the prescribed incident plane in regular cylindrical waves \(J_n(kr)e^{in\theta}\); its coefficients have modulus one. For its partial sum \(|n|\le30\), let \(a\) be its coefficient vector, supported on those 61 orders, and \(b^{\rm low}\) its scattered coefficients. Flux conservation at the real Dirichlet wall gives
\[
       \|b^{\rm low}+a/2\|_2=\|a/2\|_2,\qquad
                          \|b^{\rm low}\|_2\le\sqrt{61}.
\]
Indeed each regular wave is one half incoming Hankel plus one half outgoing Hankel, with the same angular factor and equal absolute radial flux. The exact real-axis Wronskian, or the far-circle asymptotics, give the flux difference. Angular channels need not be preserved by the obstacle. This decomposition is a bound on the one physical incoming wave.

The entire remaining incident tail \(T\) is small on \(B_1(c)\): with \(t_j=\sum_{\ell\ge j}8^\ell/\ell!\le (8^j/j!)/(1-8/(j+1))\), its sup norm is \(\le2t_{31}\) and its radial derivative has sup norm \(\le32t_{30}\). Use the cutoff and the star-center Morawetz estimate of §4 for the solution \(U_T\) to this remaining mathematical incident field. Then \(v=U_T-(1-\chi)T\) has forcing \(f=(\Delta+k^2)(\chi T)\) supported in \(A_1\), and is purely outgoing with coefficients \(b^{\rm tail}\) outside \(B_1(c)\). In particular
\[
 \|f\|_2\le |A_1|^{1/2}(320t_{31}+480t_{30}),\qquad
 4\|b^{\rm tail}\|_2^2
       =\operatorname{Im}\int_{A_1}\bar v f
       \le(2C/k)\|f\|_2^2,\qquad C=\sqrt{2(1.8)^2+1/(4k^2)}.
\]
The factor four is exact: on any circle outside \(A_1\), integrate \(\operatorname{Im}(\bar v\partial_r v)\) and use \(J_nY_n'-J_n'Y_n=2/(\pi kr)\). The plane-wave scattered coefficients therefore obey \(\|b\|_2\le\sqrt{61}+\tfrac12\sqrt{2C/k}\|f\|_2<7.811310\).

For the original receiver put \(\beta_m=\sum_j w_j e^{ik(p-c)\cdot\omega_j}e^{-im\theta_j}\). These are 96-periodic for all integers \(m\), but the full cylindrical expansion uses every integer:
\[
         V(r,\theta)=\sum_{m\in\mathbb Z}(-i)^m\beta_m J_m(kr)e^{im\theta}.
\]
For the actual incident plane, the outgoing single-layer expansion gives \(b_{-m}=-(i/4)\int_{\partial K}q_K J_{-m}(kr)e^{im\theta}\,ds\). Thus the part of \(L_K\) from \(|m|\le21\) is bounded by \(4\|b\|_2\big(\sum_{|m|\le21}|\beta_m|^2\big)^{1/2}\). The second factor after the four and \(\|b\|\) is less than \(0.464743\) by interval evaluation of the actual 96 weights.

For the remainder \(|m|\ge22\) take a cubic cutoff \(\chi\) between \(a=.8\) and \(R_1=.875\). Parseval gives the exact squared annular force
\[
 2\pi\int_a^{R_1} r\sum_{m=22}^\infty
   (|\beta_m|^2+|\beta_{-m}|^2)
   \left[(\chi''+\chi'/r)J_m(kr)+
                    k\chi'\{J_{m-1}(kr)-J_{m+1}(kr)\}\right]^2 dr .
\]
The checker divides this interval into 192 panels. For \(22\le m\le45\) the endpoint hulls of \(J_{m-1},J_m,J_{m+1}\) enclose their values everywhere. Indeed they are positive and increasing on \((0,14]\) since \((xJ_\ell')'=(\ell^2/x-x)J_\ell\), \(\ell\ge21\), and their regular origin coefficients are positive. For the remaining orders use \(|\beta_{\pm m}|\le1\) and the uniformly convergent factorial tails with argument \(kr/2\le7\). This gives the high-order force norm \(<0.036790767\). The native total-field bound \(\|U_K\|_{L^2(A_1)}<140\) from §4 applies without a common-shell assumption. Since the present force's annulus lies in \(A_1\), Green's cutoff identity bounds the high-order part of the original scalar by 140 times that force norm.

Adding the two contributions with all interval values before rounding gives
\[
  |L_K|\le
  4(7.811309499219)(0.464742204145)+140(0.036790766891)
          < 19.671689 .
\]
The measured true scalar exceeds 24. Every integer harmonic of the original 96-receiver beam was included, so this is an unconditional bound on the unchanged scalar itself. The checker verifies the tighter upper \(19.671688140366\).

The same upper applies to the actual continuous angular Gaussian. Replace the DFT coefficients \(\beta_m\) by the normalized Fourier integrals of \(e^{36(\cos t-1)}e^{ik(p-c)\cdot\omega(t)}\). For \(|m|\le45\), a 256-node angular trapezoidal rule has normalized error at most
\[
 \frac{4\exp[36(\cosh1-1)+k|p-c|\sinh1+45]}
      {(e^{256}-1)\,[e^{-1/2}/(6\pi)]}<10^{-58}.
\]
The numerator bound uses the strip \(|\operatorname{Im}t|\le1\), while the denominator's angular-mean lower bound follows on the central subarc \(|t|\le1/6\). To see the factor four for the normalized ratio, the discrete numerator magnitude is at most its positive discrete normalizer. For higher orders the exact \(|\beta_m|\le1\) still bounds the tail. With these coefficient intervals the identical computation gives \(|L_{K,\mathrm{cont}}|<19.671688140365\) for every star-shaped \(K\) in the proposed disk, versus the separately certified outer continuous reading \(>24.56\). Thus the ordinary continuous Gaussian has a uniform scalar gap greater than \(4.8883\).

**What worked.** Lossless flux conservation controls propagating incoming modes for every star-shaped trial, while the exact incident tail is uniformly weak on its disk. In the actual receiver, the low coefficients are small and the remaining orders have a small annular force. Combining these bounds retains all original receiver weights and excludes every star-shaped candidate in the stated disk. **Limit.** The unconditional estimate uses the geometry of this disk and this specified beam; it does not exclude arbitrary obstacles outside the disk or arbitrary non-star-shaped candidates inside it.

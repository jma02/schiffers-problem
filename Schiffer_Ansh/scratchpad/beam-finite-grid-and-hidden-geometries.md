# Finite-grid Gaussian validation and a receiver filter for all buried star-shaped rivals

Use the exact planar geometry and 96 directions from [the oval certificate](gaussian-beam-certified-ovals.py). The incident wave is \(e^{16ix_1}\), the receiver concentration is 36, the waist is the outer wall point at parameter \(2.12\), and \(c=(.10,-.57)\). Amplitudes have the parent experiment's normalization \(-F/c_k\).

## Experiment 1. Extend the finite parameter grid to the true wall

Let \(z(t)=2e^{it}+.32e^{.22i-it}+.16e^{.85i-2it}+.045e^{-.41i-3it}\) and \(z^\#(t)=\overline{z(\bar t)}\). Each source is \(y=.9z(\phi)\). The validated \(h_0=x\cdot\nu>1.50\) gives real source clearance \(.15\) even without convexity. The radial gauge \(s\) equals one on the wall, \(s(.9z(\phi))=.9\), and its gradient away from zero is \(\nu/h_0\) along each ray. Thus \(s\) is globally \(1/1.5\)-Lipschitz, including on segments through zero.

On \(|\Im t|\le u\), each characteristic differs from its real base value by at most
\[
 B=2.32(e^u-1)+.16(e^{2u}-1)+.045(e^{3u}-1).
\]
For \(u=1/32\), \(B<.089\). Fix the real source distance \(s_0=|z(\Re t)-y|\). Both characteristic factor ratios to their real base values lie in \(|v-1|\le B/s_0<1\). The continued real-positive square root \(\rho=\sqrt{(z-y)(z^\#-\bar y)}\) obeys \(|\rho-s_0|\le B\). Indeed, the ordinary logarithm maps \(|v-1|<\epsilon<1\) to a convex domain: \(g(w)=\log(1+\epsilon w)\) satisfies \(\Re(1+wg''/g')=\Re(1/(1+\epsilon w))>0\). The geometric mean of two points in the original closed disk therefore stays there. These square roots agree throughout the strip and are periodic.

For \(\Re z>0\), \(|H^{(1)}_0(z)|\le e^{-\Im z}\sqrt{2/(\pi\Re z)}\). Rotate \((2/\pi i)\int_1^\infty e^{izt}(t^2-1)^{-1/2}dt\) to \(t=1+is\), first in the first quadrant, then analytically continue in the right half-plane. The absolute integrand is bounded by \(e^{-\Im z}e^{-s\Re z}/\sqrt{2s}\). With the fundamental-solution multiplier \(i/4\), the verified \(\sum |a_j|<600\) gives a total trial residual strip supremum \(M<520\), including the incident wave.

Apply the periodic trapezoidal rule to \(f(t)\overline{f(\bar t)}\), whose strip supremum is at most \(M^2\). It retains precisely the Fourier coefficients at multiples of \(N\), so
\[
 \|f\|_{\rm rms}^2\le N^{-1}\sum_{j=0}^{N-1}|f(2\pi j/N)|^2+
                2M^2/(e^{Nu}-1).
\]
At \(N=4096\) the additive RMS allowance is \(<1.2\,10^{-25}\). The parent's \(u=1/80\) proof also works. There the normalized product changes by at most \(2B/s_0+B^2/s_0^2\), and the chosen square root has positive real part. Consequently \(|k(\rho-s_0)|\le k(2B+B^2/s_0)<1.30\). The real Hankel energy decreases, its value at 2 is below one, and its first-order ODE matrix norm is at most 2 on the straight segment with real part greater than one. This verifies the conservative original bound 3500.

**Outcome.** Finite samples bound the whole continuous trial trace without a bandlimit or a stability assumption on the MFS solve. A value-only residual bounds a receiver via the exterior multiplier and reciprocity. It does not directly bound the approximate wall derivative.

## Experiment 2. Entire families for the original Gaussian

The [disk checker](beam_disk_envelope.py) verifies \(\sup_{\bar B(c,.8)}|B|<.028622931\). Multiply \(B\) by the unit carrier \(e^{ikd\cdot(x-p)}\). In \(x=c+re^{it}\), with \(m_2=\sum w_j|\omega_j-d|^2\), the second derivatives of the demodulated field in \(r,t\) are bounded respectively by \(k^2m_2\) and \(kR\sqrt{m_2}+k^2R^2m_2\), \(R=.8\). Tensor-product linear interpolation on 64 radial intervals and 512 angular intervals therefore adds at most .000266471 to the validated node maximum .028356461. Each interpolation has norm one.

Write \(X=x-c,\ h=X\cdot\nu,\ A^2=\int_{\partial D}(.25+k^2(|X|-X\cdot d)^2)/h,\ J=\int_{\partial D}(d\cdot\nu)(X\cdot d-|X|)\). The exterior scattered-field multiplier gives \(\sqrt{P_D(c)}\le A+\sqrt{A^2-2k^2J}\) for \(P_D(c)=\int_{\partial D}h|q_D|^2\). Arb integration on 4096 enclosing parameter arcs gives \(\sqrt{P_D(c)}<177.468408\). [Multiplier derivation](mfs-beam-residual-validation.md)

If \(K\Subset D\) shares the data, the shell Pohozaev identity gives \(P_K(c)=P_D(c)-2k^2\int_{D\setminus K}|U_K|^2\). For \(h_K>0\), \(|L_K|\le\sqrt{P_D(c)}\|B/\sqrt{h_K}\|_{L^2(\partial K)}\). The original Gaussian has true outer amplitude greater than 24. Thus it excludes every \(C^2\) soft rival in either family:

* \(K\subset B(c,.8)\) with \(h_K\ge.44\). By divergence \(\int ds/h_K\le2|K|/.44^2\le2\pi(.8)^2/.44^2\), giving a collision budget \(<23.150609\).
* \(B(c,.25)\subset K\subset B(c,.8)\) with \(K\) convex. The wall has \(h_K\ge.25\) and perimeter at most \(2\pi(.8)\), giving a collision budget \(<22.777187\).

Indeed \(B(c,.8)\Subset D\) because \(|c|+.8<1.5\). Source clearance in Experiment 1 is relative to the origin. The pressures here are relative to \(c\).

**Outcome.** The same original Gaussian and one outer-wall calculation exclude entire classes of rivals. Its displayed inner bounds use the collision hypothesis, so they do not by themselves estimate an actual forward data gap.

## Experiment 3. Remove every inner radius and length assumption with a finite filter of the focused Gaussian

For \(\theta_j=2\pi j/96\) put
\[
 a_j=w_j e^{ik\omega_j\cdot(p-c)},\qquad
 \beta_m=\sum_j a_j e^{-im\theta_j},\qquad
 b_j=96^{-1}\sum_{m=34}^{42}\beta_m e^{im\theta_j}.
\]
Apply receiver weights \(b_j e^{ik\omega_j\cdot c}\) to the same measured column. The test field is \(B_*(x)=\sum_j b_j e^{-ik\omega_j\cdot(x-c)}\). This retains nine angular Fourier modes of the finite focused Gaussian. The [filtered checker](beam_filtered_disk.py) validates \(\sum|b_j|<1.284,\ \sum|\beta_m|<5.423\). Its own 1024-point Arb evaluation plus Experiment 1 gives a one-receiver residual loss \(<.138541\). The modulus of the projected MFS reading is \(7.213920713285\ldots\), so **the physical outer amplitude exceeds \(7.0360879026\)**.

Let \(K\subset\bar B(c,.8)\) be any admissible sound-soft \(C^2\) solid star-shaped about any \(b\in K\). Write \(U_K\) for its native total field and \(A=\{.8<|x-c|<1\}\). The estimate \(\|U_K\|_{L^2(A)}<140\) uses no smoothness constants, area, positive inradius bound, or fixed star center. Take a radial cutoff \(\chi=1\) to radius .8, zero from radius 1, and \(1-3s^2+2s^3\) between, \(s=(|x-c|-.8)/.2\). Then \(|\chi'|\le7.5,\ |\Delta\chi|<160\). The outgoing field \(v=U_K-(1-\chi)I\) has zero wall value and source \(f=(\Delta\chi)I+2\nabla\chi\cdot\nabla I\), of modulus below 400, supported in \(\bar A\).

Use \(Y=x-b,\ H=\max(|Y|,\ell),\ \ell=1.8,\ Mv=Y\cdot\nabla v+(.5-ikH)v\), and
\[
 \mathcal F=2\Re(\overline{Mv}\nabla v)+Y(k^2|v|^2-|\nabla v|^2).
\]
Its divergence is \(2\Re(\overline{Mv}f)\) plus \(|\nabla v|^2+k^2|v|^2\) in \(B(b,\ell)\) and \(|\partial_rv-ikv|^2+|\nabla_{\tan}v|^2\) outside. The continuous phase produces no interface flux at the switching radius. The integrated outer flux tends to zero by the differentiated outgoing expansion. The solid-outward flux is \((Y\cdot\nu)|\partial_\nu v|^2\ge0\). Integration and Cauchy give
\[
 \|v\|_{H_k^1(B(b,\ell)\setminus K)}
 \le 2\sqrt{\ell^2+(\ell+.5/k)^2}\,\|f\|_{L^2(A)}
 <5.14(400)\sqrt{.36\pi}.
\]
The source annulus lies in \(B(b,\ell)\) for every possible \(b\). Divide by \(k=16\) and add \(\|(1-\chi)I\|_{L^2(A)}\le\sqrt{.36\pi}\).

The individual \(m\)-mode beam has Bessel orders congruent to \(m\) modulo 96 up to sign, by the Jacobi–Anger expansion. Radial differentiation shifts absolute order by at most one and costs \(k\). The real-axis Sonine integral gives \(|J_n(kr)|\le(kr/2)^n/n!\). Put \(T_n=2\cdot8^n/(n!(1-8/(n+1)))\), bounding all absolute orders from \(n\) up, with both signs, throughout \(\bar B(c,1)\). Thus
\[
 |B_*|\le(\sum|\beta_m|)T_{34},\qquad
 |\partial_rB_*|\le16(\sum|\beta_m|)T_{33}.
\]
Green's identity against \(\chi B_*\) gives the absolute true wall pairing bound
\[
 |\textstyle\int_{\partial K}q_KB_*|
 \le\|U_K\|_{L^2(A)}\sqrt{|A|}(\sum|\beta_m|)(160T_{34}+15\cdot16T_{33})
 < .042806217 .
\]
The cutoff equals one and has zero derivative at radius .8, including at a touching wall. Its \(C^{1,1}\) regularity suffices for this weak identity.

**Outcome.** The actual normalized receiver readings differ by more than **6.99328** for every star-shaped rival in the radius-.8 disk. This includes every convex rival, regardless of thickness, location within the disk, curvature or perimeter. For a general trapping \(C^2\) rival the Green inequality still holds. Matching the data would force \(\|U_K\|_{L^2(A)}>22{,}900\) in the free annulus of area \(.36\pi\). The proof above gives no uniform upper bound on that norm with unrestricted trapping geometry.

## Experiment 4. An exact exterior-map obstruction for arbitrary trapping and disconnected rivals

This independent argument applies at every \(k>0\) and every single incident direction. Its input is the exact whole far-field column and the true Laurent wall. It does not claim the finite beam of Experiment 3 quantitatively separates this larger class.

Let the true outer map be \(f(t)=a t+a_0+\sum_{j=1}^m a_j t^{-j}\), \(a a_m\ne0,\ m\ge2\), univalent on a neighborhood of the closed exterior unit disk in the Riemann sphere. The prescribed wall is \(f(|t|=1)\), and \(f^\#(w)=\overline{f(\bar w)}\). Suppose a candidate's exterior field vanishes on a true wall arc accessible from the common unbounded exterior. For the candidate's soft layer, the complexified zero equation reads
\[
 0=\exp\{ik(\bar d z+d\zeta)/2\}
       -\int_{\partial K}\Phi_k((z-y)(\zeta-\bar y))\,q_K(y)\,ds_y,
 \qquad (z,\zeta)=(f(t),f^\#(1/t)).
\]
Here \(d\) is a complex number of modulus one, and \(\Phi_k(P)=iH_0^{(1)}(k\sqrt P)/4\), initially on the physical real slice. The equality holds on a parameter neighborhood by the one-variable identity theorem. It continues down any parameter path along which \(f(t),f(1/\bar t)\) both avoid \(K\). Along each compact path segment the nonzero factors stay a positive distance from every source on \(\partial K\). Their logarithms are started at the real slice, transported continuously and locally holomorphically, uniformly in \(y\). The continued layer uses this actual sheet even when \(K\) has several components.

Such a path cannot reach a punctured neighborhood of either pole. For example, at \(t\to\infty\), \(f(t)=at+O(1)\) and \(f^\#(1/t)=\bar a_m t^m(1+O(1/t))\). Both characteristic coordinates are outside every bounded set, uniformly in angle. Turn once through a bounded angle there and then take a radial ray making \(\Im(d\bar a_m t^m)<-c |t|^m\). The absolute incident term grows at least as \(e^{c'|t|^m}\). Uniformly in \(y\) the source product \(P\) is \(O(|t|^{m+1})\), and its transported logarithm is \(O(1+\log|t|)\): beyond the turn it is a constant times \(t^{m+1}(1+O(1/t))\). The \(J_0,Y_0\) series on this sheet consist of an entire Bessel series times \(\log P\) and another series with harmonic-number coefficients. Their absolute values are at most \((1+|\log P|)\operatorname{poly}(1+\sqrt{|P|})e^{k\sqrt{|P|}}\), using \(\sum s^{2j}/(j!)^2\le e^{2s}\). Thus the layer grows at most exponentially of order \((m+1)/2<m\), contradicting the zero identity. At \(t=0\) the roles of the two characteristics interchange. No sectorial outgoing asymptotic on a conjectured Hankel sheet is required.

For strict containment \(K\Subset D\), the precise obstruction to this escape is topological. Put \(E_K=\widehat{\mathbb C}\setminus K\). The poles \(0,\infty\) must lie in **distinct components of \(f^{-1}(E_K)\)**. Equivalently, the compact preimage \(f^{-1}(K)\) separates the poles. In fact the whole parameter neighborhood of the unit circle and the exterior region \(|t|\ge1\) map to the physical exterior of \(K\). If the pole components coincided, a path from the boundary collar could run to the inner pole while keeping \(f(t)\in E_K\); after the path's final crossing of the collar take its part in \(|t|<1\). There \(f(1/\bar t)\) automatically stays in the physical exterior. A polygonal path with a generic, finite number of circle crossings suffices. Conversely, any joint-coordinate path into a pole neighborhood supplies such a connection by replacing \(t\) by \(1/\bar t\) if needed.

Each component of \(f^{-1}(E_K)\) maps properly onto \(E_K\) and contains a pole, since \(f\) is a finite rational map and \(E_K\) is connected and contains infinity. There are exactly two components after separation, and the component of \(\infty\) has degree one: its only preimage of infinity is the simple pole. Thus the actual exterior inverse branch \(f^{-1}\) extends as a single-valued conformal map throughout \(E_K\).

A useful finite condition follows. **Some connected component of any strictly nested equal-data \(K\) must contain at least two distinct finite critical values of \(f\).** In the admissible planar setting \(K\) is a finite union of disjoint filled smooth Jordan components, since its fluid exterior is connected. Suppose each contains at most one such value. Enlarge each component slightly to a smooth Jordan disk neighborhood. Choose mutually positive separation, avoid all new critical values, and make their boundaries regular for \(f\). This is possible by the finite critical set, compactness, and positive separation of the original components. Every connected component of the preimage of one of these disks is a disk. With no branch value this is the ordinary covering property of a simply connected disk. With one value, delete it and its finite fiber. A connected covering of the punctured disk is cyclic, and filling the puncture adds one point and gives a disk. Preimages of the closed enlarged disks are therefore finitely many disjoint closed Jordan disks on the sphere, containing neither pole. Their complement is connected, which disproves separation already for the smaller compact set \(f^{-1}(K)\).

For the actual oval, \(a=2\) and \(\sum j|a_j|=.775<2\), giving exterior injectivity directly by factoring \(f(t)-f(s)\). For all \(s>0\), \(\Re f(s)\ge 2\sqrt{2\Re a_1}>1.57\), since every \(\Re a_j>0\). Thus both coordinates on the real parameter ray miss the entire radius-.8 trial disk centered at \(c\). This already excludes all trapping and disconnected \(K\) in that disk.

A stronger support bound uses a complex critical point \(t_*=.67425549+.07812340i+O(3\,10^{-8})\). Its value \(v_*=f(t_*)\) has \(\Re v_*>2.20485\), \(|v_*-c|>2.28076\). For \(\eta=1\), and also for \(\eta=(v_*-c)/|v_*-c|\), all three numbers \(\Re(\bar\eta a_j/t_*^j)\) are positive. Hence \(s\mapsto\Re(\bar\eta f(st_*))\) has strictly positive second derivative on \(s>0\), and zero derivative at \(s=1\); its global minimum is \(\Re(\bar\eta v_*)\). Both \(st_*\) and its reciprocal conjugate stay on this same ray. If a candidate's support \(h_K(\eta)\) were smaller, the whole real ray of parameter scales would avoid \(K\) in both coordinates. Its \(|t|\ge1\) physical path goes from the true wall to infinity in the common unbounded exterior; this justifies the initial true zero arc, even without nesting. The preceding escape contradiction proves for **every equal-data admissible \(K\)**
\[
      h_K(1)\ge \Re v_*>2.20485,\qquad
      \max_{y\in K}|y-c|\ge |v_*-c|>2.28076 .
\]
The [Arb critical checker](laurent_oval_pole_access.py) encloses all four roots of \(2t^4-a_1t^2-2a_2t-3a_3\) in disjoint circles by Rouché comparison with their linear Taylor terms. It validates the two sign tests and finds the other three critical values at distances \(<2.09\) from \(c\). In particular \(|v_*-c|\) is sharp for the pole-separation test with concentric trial disks. Beyond that radius the exterior target domain has no finite critical values, and the ordinary local inverse at the simple pole extends throughout that exterior disk, separating the two pole components. This sharpness concerns the specified analytic escape test, not existence of a competing obstacle.

**Outcome.** The entire core is excluded against arbitrary soft rivals, even when their fields could have enormous free-annulus norms. The same argument forces a support and radius bound independent of frequency and incident direction. The finite receiver estimate in Experiment 3 supplies a quantitative observed gap on its stated class. The complex argument supplies a necessary geometric condition for an exact collision and stops once the cut preimage can separate the two poles.

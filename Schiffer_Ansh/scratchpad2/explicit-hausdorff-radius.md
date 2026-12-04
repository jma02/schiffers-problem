# An explicit filled-set Hausdorff radius for full one-wave uniqueness

Let \(D\) be a filled planar \(C^2\) Jordan obstacle. For every
\[
            d_{\mathrm H}(D,\overline B_1)\le10^{-42},\qquad
            |k-129/20|\le10^{-6},
\]
**any one prescribed incident plane wave at that single \(k\) identifies \(D\) among all admissible sound-soft competitors**, including disconnected or protruding ones. The distance is between the filled compact sets. There is no required inscribed disk, lower area, wall-length or curvature bound. A single wave is used for each parameter choice. Translation and scaling give the same assertion about any disk of radius \(a\), with Hausdorff distance at most \(10^{-42}a\) and \(|ka-129/20|\le10^{-6}\).

The radius is deliberately conservative. The frequency and fourteen disk conormal samples were found by a numerical scan; the [validated central-frequency and band checks](near-disk-audit.md) certify those samples and the exterior nonzero barriers. The [rational radius checker](explicit_hausdorff_radius_check.py) verifies the subsequent inequalities. The theorem makes no assertion that a collision occurs at any larger radius.

Put \(\delta=d_{\mathrm H}(D,\overline B_1)\), \(\eta=10^{-5}\). The case \(\delta=0\) is the [disk result](near-disk-exterior.md). Step 1 controls the true field and the first part of step 2 locates a conformal curve surrounding the unit disk. Step 3B proves the stated \(10^{-42}\) sign bound. Steps 2A and 3A give a separate pointwise proof at the smaller radius \(10^{-120}\); step 4 works for the full radius \(10^{-42}\).

## 1. A connected dense obstacle gives an explicit physical field estimate

For \(v\) vanishing on \(D\), extended through it by zero, let \(G=\|\nabla v\|_{L^2(B_b)}\), \(b=1.01\). The following bounds hold:
\[
  \|v\|_{L^2(B_1)}<7\delta G,\qquad
  \|v(1,\cdot)\|_{L^2(d\theta)}<9\sqrt\delta\,G,\qquad
  \|v\|_{L^2(B_b)}<0.008G .                                            \tag{1}
\]
Take \(x\in B_1\). The closed obstacle has a point within distance \(\delta\) of \(x\), and its diameter is at least \(2-2\delta\), so it has a point farther than \(2\delta\) from \(x\). Connectedness gives a point of \(D\) on each circle of center \(x\) and radius \(\delta<s<2\delta\). For initially smooth test functions vanishing near \(D\), a zero on that circle permits the interval Dirichlet inequality \(\|v\|_{L^2(\partial B_s)}\le 2s\|\nabla v\|_{L^2(\partial B_s)}\). Integrate in \(s\) and in centers \(x\in B_1\). For every \(y\in B_1\), at least one third of the center-annulus \(\{\delta<|x-y|<2\delta\}\) lies in \(B_1\). Indeed if \(|y|\ge2\delta\) all directions \(e\) with \(y\cdot e\le-|y|/2\) keep \(y+se\) in \(B_1\); otherwise every direction does. Each gradient on the right is counted at most the entire annular area. Therefore \(\|v\|_{B_1}\le4\sqrt3\,\delta\|\nabla v\|_{B_{1+2\delta}}\). Density gives it for the zero-trace functions on the \(C^2\) obstacle. The same local estimate works on any larger reporting ball.

Choose a radius between \(1-\delta\) and 1 whose squared trace is no greater than the shell average. The preceding estimate bounds its \(L^2(d\theta)\) norm by \(7\sqrt{\delta/(1-\delta)}G\). Radial integration up to 1 costs at most \(\sqrt{\delta/(1-\delta)}G\). Radial integration on \(1<r<b\), using this trace, bounds the total \(L^2(B_b)\) norm divided by \(G\) by
\(7\delta+9\sqrt\delta\sqrt{(b^2-1)/2}+(b-1)\sqrt{b/2}\). This gives (1).

Let \(U_D^0,U_0^0\) be the true and unit-disk total fields extended by zero in their solids, and \(X=U_D^0-U_0^0\). On the ball \(B_b\) use the exact outgoing Dirichlet-to-Neumann map \(T\) at \(b\) and form \(a(u,v)=\int(\nabla u\cdot\nabla\bar v-k^2u\bar v)-\langle Tu,v\rangle\). Its real part on zero-trace tests for \(D\) is at least \(0.997G^2\), by (1), \(k^2<42\), and \(\Re T\le0\) from Nicholson's modulus formula. Choose a radial \(\chi\) equal to 1 on \(r\le1+\delta\), linear to zero at \(1+2\delta\), then zero. Then \(W=(1-\chi)U_0^0\) vanishes on \(D\). The cutoff estimates from [the sandwich audit](conformal-sign-audit.md) still give \(\|\nabla(\chi U_0^0)\|<8800\sqrt\delta,\ \|\chi U_0^0\|<5800\delta\sqrt\delta\): the disk field itself is zero on its interior. The equation tested on \(D\)-admissible functions is
\[
 a(U_D^0-W,v)=\int_{r=1}\partial_r U_0\,\bar v\,ds+a(\chi U_0^0,v).
\]
Indeed the incident load at \(b\) cancels, and the inner conormal of the zero-extended disk solution gives the displayed term. The disk gradient bound gives \(\|\partial_r U_0\|_{r=1}<2010\). Combining with (1) and coercivity gives \(\|\nabla(U_D^0-W)\|<27000\sqrt\delta\), hence the rounded bounds
\[
                 \|\nabla X\|_{B_b}<36000\sqrt\delta,\qquad
                 \|X\|_{B_b}<220\sqrt\delta.                            \tag{2}
\]
All frequencies and directions in the theorem obey the same constants.

**What worked.** Connectedness of the filled obstacle replaces a positive lower bound on its area. It quantitatively controls the trace against the known disk conormal, even when the circle \(r=1\) passes through fluid channels.

## 2. Locate an accessible exterior circle in conformal coordinates

Let \(F\) map the exterior unit disk to the exterior of \(D\), with leading term \(cz,\ c>0\) at infinity. For every \(a\in D\) the function \(g(w)=c/(F(1/w)-a)\) is normalized and univalent on the unit disk. The Koebe quarter and growth theorems imply
\[
             c\ge\operatorname{diam}(D)/4>0.49,\qquad
             \operatorname{dist}(F(z),D)\ge c(|z|-1)^2/|z|.
\]
For the first assertion, \(c/(a'-a)\) is an omitted point for each distinct \(a'\in D\). For the second use \(|g(w)|\le|w|/(1-|w|)^2\) and take the infimum over \(a\in D\). By the maximum principle \(|F(z)|\le(1+\delta)|z|\), including at infinity by its leading coefficient. This step uses only that \(D\subset B_{1+\delta}\). [Koebe's quarter and distortion theorems](https://legacy-www.math.harvard.edu/archive/213b_spring_05/bieberbach_all_parts.pdf#page=32)

Put \(r_0=1+4\sqrt\delta\). Every \(F(z)\) with \(|z|\ge r_0\) has distance greater than \(\delta\) to \(D\) and is therefore outside the closed unit disk. In particular the bounded complement of \(F(\{|z|>r_0\})\) contains \(\overline B_1\) and is contained in the disk of radius \((1+\delta)r_0\le1+5\sqrt\delta\). This artificial wall is analytic and its normalized exterior map is \(F(r_0 z)\).

**2A. Pointwise route at \(\delta\le10^{-120}\).** For this route only put \(h=10^{-26}\). The branch \(H=\log(F(z)/z)\) real at infinity exists on \(|z|\ge r_0\). The maximum and minimum principles give \(-\log r_0\le\Re H\le\log(1+\delta)\). The holomorphic function \(H+\log r_0\) has nonnegative real part and its real value at infinity is at most \(5\sqrt\delta\). The Schwarz integral formula in \(r_0/z\) gives, on \(s=1+h\),
\[
 |H|\le 4\sqrt\delta+5\sqrt\delta\,\frac{s+r_0}{s-r_0}
       \le 30\sqrt\delta/h,\qquad
 |H'|\le\frac{10r_0\sqrt\delta}{(s-r_0)^2}
       \le 80\sqrt\delta/h^2 .
\]
Since \(s-r_0>h/2\) and \(F'=e^H(1+zH')\), this implies, with \(z=s e^{i\theta}\),
\[
 |F'-1|\le200\sqrt\delta/h^2,\quad
 |F(z)-e^{i\theta}|\le h+100\sqrt\delta/h,\quad
        1+h/2<|F(z)|<1+2h.                                              \tag{3}
\]
The last lower bound follows from \(|F(z)|\ge s/r_0\). In particular a physical ball of radius \(h/4\) about \(F(z)\) is free of both obstacles and contained in \(B_b\).

On this ball each Cartesian derivative of \(X\) satisfies the Helmholtz equation. Its disk mean equals its value at the center times \(2J_1(kh/4)/(kh/4)>0.99\), by the Helmholtz mean-value identity and the alternating Bessel series. Cauchy–Schwarz and (2), applied to the vector gradient, give
\[
                 |\nabla X(F(z))|<200000\sqrt\delta/h.                   \tag{4}
\]
Throughout the physical annulus \(1\le r\le b\), the disk gradient has sup norm below 810 and extrinsic Lipschitz constant below 39000, as [verified previously](conformal-sign-audit.md). Thus (3) and (4), with the factor \(s\) in the reporting-circle flux, yield
\[
      \left|s\,\partial_r(U_D\circ F)(s,\theta)
                        -\partial_r U_0(1,\theta)\right|<0.003.         \tag{5}
\]
For example the derivative error from \(F'-1\) is at most \(s\cdot810\cdot200\sqrt\delta/h^2<0.00163\). The disk-gradient argument shift is at most \(s\cdot39000(h+100\sqrt\delta/h)\), the free-field derivative error is at most \(s(1+200\sqrt\delta/h^2)200000\sqrt\delta/h\), and the factor \(s-1\) costs at most \(810h\).

**What worked.** Koebe's growth estimate is applied outside the possibly folded boundary. It proves that this specific conformal reporting circle lies entirely in known physical fluid without requiring \(|F|\) to stay large at the actual wall or requiring \(0\in D\).

## 3A. Transport signs by the pointwise route at \(\delta\le10^{-120}\)

For each certified disk sign take the angular triangular tent \(\psi\) of height 1 and half-width \(\eta\), translated with the incident direction. Use the same angular function, constant radially, on \(1<|z|<s\). Green's identity expresses its pairing with the inner physical conormal measure in the conformal angle as the outer pairing from (5), minus the gradient integral against \(\psi\), plus the potential integral. The gradient error is bounded by
\[
    \|\nabla U_D^0\|_{B_b}\sqrt{2\log(1+h)/\eta}
             \le 220\sqrt{2h/\eta}.
\]
Here conformal invariance controls the energy and \(\|\nabla U_0^0\|_{B_b}\le810\sqrt{\pi(b^2-1)}\), followed by (2). The physical image of this collar can have large area, but it is contained in \(B_{1+2h}\). There \(\|U_D^0\|_2\le 220\sqrt\delta +1600h\sqrt{13h}\), using (2), the disk zero extension, and the fact that the remaining physical annulus has width \(2h\). Its area is bounded by \(4\), so the absolute potential contribution is less than \(84(220\sqrt\delta+1600h\sqrt{13h})\). The reference disk conormal has its prescribed sign throughout each angular interval with margin \(0.05\), hence its tent integral has margin \(0.05\eta\). Now
\[
 0.003\eta+220\sqrt{2h/\eta}+84(220\sqrt\delta+1600h\sqrt{13h})
                 <0.05\eta .
\]
The fourteen projected inner boundary pairings keep their strict signs. The conformal boundary homeomorphism puts one corresponding true conormal point in each of fourteen disjoint arcs in their original cyclic order. The [boundary sign count](winding-test.md) would require \(\lambda_9(\operatorname{int}D)<k^2\) for a proper contained equal-data rival. But \(D\) lies in the square of half-side \(1+\delta\), whose ninth eigenvalue \(17\pi^2/[4(1+\delta)^2]\) exceeds \(k^2\). This excludes all proper contained rivals. In this Hausdorff class the true solid can have very small area, so the count of eight host eigenvalues below \(k^2\) established for the [two-sided disk inclusion](conformal-sign-audit.md) is not asserted.

**What worked.** The possibly macroscopic image of a microscopic parameter strip is handled through the quantitative pressure estimate (2) where the limiting disk pressure is zero. Estimating its area by \(O(h)\) would be unjustified.

## 3B. An artificial reporting curve proves the full radius \(10^{-42}\)

Put \(s_0=4\sqrt\delta,\ \sigma=5\sqrt\delta,\ r_0=1+s_0\), and \(F_*(z)=F(r_0z)\). The artificial wall \(F_*(|z|=1)\) lies in the geometric class \(\overline B_1\subset D_*\subset\overline B_{1+\sigma}\). No boundary condition is imposed there. Its exterior conformal map \(F_*\) inherits on \(A=\{1<|z|<1+\eta\}\) the following [area and Parseval estimates](conformal-sign-audit.md), since \(\sigma\le5\cdot10^{-21}\):
\[
 \|F_*'-1\|_{2}<3.17\sqrt\sigma,\quad
 \|F_*-z\|_2<0.023\sqrt\sigma,\quad
 \||F_*'|^2-1\|_1<0.06\sqrt\sigma,\qquad
 \sqrt{|A|},\sqrt{|F_*(A)|}<0.009.
\]
Indeed the Laurent area identity uses only \(\sigma\le0.001\); the last Jacobian estimate follows from \(2\sqrt{|A|}\sqrt{10\sigma}+10\sigma\). On the actual inner parameter strip \(1<|z|<r_0\) use the bump \(\psi(\theta)\) independent of \(r\). On \(r_0<|z|<r_0(1+\eta)\) use the angular-radial tent from the sandwich proof, evaluated at \(z/r_0\). Their traces at \(r_0\) agree, so the full test is \(H^1\); the artificial-interface terms cancel in Green's identity.

After the radial rescaling the outer part of the weak flux uses the field \(U_D\circ F_*\) on \(A\). Compare it to the disk weak flux with the same tent, of gradient norm less than \(1.2\) and supremum one. The same Dirichlet-energy chain rule as in the sandwich proof applies. In the exterior of the artificial wall \(X=U_D-U_0\) physically, and (2) supplies the difference bound with the *smaller* original parameter \(\delta\). Thus the gradient error is at most
\[
  36000\sqrt\delta+(810\cdot3.17+39000\cdot0.023)\sqrt\sigma .
\]
In the mass term the error before multiplication by \(k^2\) is at most
\[
   220\cdot0.009\sqrt\delta
        +(69\cdot0.06+2100\cdot0.009\cdot0.023)\sqrt\sigma .
\]
Here the extrinsic Lipschitz constants \(39000,2100\) apply in \(1\le r\le1.01\); the conformal area bound gives the two factors \(0.009\). Combining these gives an outer-portion pairing error strictly below \(44000\sqrt\delta+4500\sqrt\sigma\).

The physical image of the genuine inner strip is in \(B_{1+\sigma}\) and may reach deep into the disk. The zero-extended reference has no energy in the disk and \(|\nabla U_0|\le810\) outside it in this image. Thus the inner gradient term in the weak flux is bounded by
\[
          (36000\sqrt\delta+810\sqrt{7\sigma})\sqrt{2s_0/\eta}.
\]
Its potential term is bounded by \(84(220\sqrt\delta+800\sigma\sqrt{7\sigma})\), since \(|U_0|\le800\sigma\) outside \(B_1\) in this inner image and its total area is less than four. The sum of both inner errors and the outer-portion error is smaller than \(3.3\cdot10^{-7}\) throughout \(\delta\le10^{-42}\). For example \(\sqrt\sigma\le\sqrt{5\cdot10^{-21}}<7.08\cdot10^{-11}\). This is less than the disk's \(5\cdot10^{-7}\) sign margin on every tent. The fourteen ordered true signs and the containing-square test now give the same all-contained-rival exclusion as in 3A on this larger class.

**What worked.** Introducing an artificial outer comparison contour avoids differentiating the true conformal map at a nearly singular boundary. The weighted area identity is used solely for the artificial solid, which contains the whole unit disk; the true field error still benefits from the much smaller physical Hausdorff parameter. The two independent transfers certify different sufficient radii.

## 4. Exclude protruding and interlocking rivals

The coarea/Green argument on a free reporting circle in \([1.003,1.008]\), using (2) in place of the sandwich bounds, gives
\[
   \sup_{|x|\ge1.2}|X(x)|\le
     \frac{\sqrt{2\pi b}\sqrt{1+k^2}}4
        \sqrt{(36000^2+220^2)/0.005}\,\sqrt\delta
           <2.2\cdot10^6\sqrt\delta .
\]
This is smaller than the margins on the [25 disk circles, transverse segment and entire far region throughout the band](near-disk-audit.md). All these barriers lie in the unbounded common exterior of an equal-data rival by first contact along a path of nonzero true pressure.

Any protrusion gives a physical discrepancy component supporting a nontrivial scalar Dirichlet mode at \(k^2\), by continuous zero boundary values and signed truncation as in [the exterior proof](near-disk-exterior.md). If it is between two of the certified circles, the radial Dirichlet Rayleigh bound exceeds \(61\), a contradiction. For a component *inside* the first circle, its mode \(v\) extends by zero to \(H^1_0(B_{1.2})\) and vanishes on \(D\); for the core estimate one may approximate by tests compactly supported in the component. With \(G=\|\nabla v\|_{B_{1.2}}\), step 1 gives \(\|v\|_{B_1}\le7\delta G\). On \(1<r<1.2\) its trace at 1.2 is zero. Integrating radially from there, Cauchy–Schwarz and changing the integration order give
\[
 \int_1^{1.2} |v(r,\theta)|^2 r\,dr
    \le \int_1^{1.2} |\partial_s v(s,\theta)|^2
                    \int_1^s (1.2-r)r\,dr\,ds
    \le 0.02\int_1^{1.2}|\partial_s v|^2 s\,ds .
\]
Therefore \(\|v\|^2\le(0.02+49\delta^2)G^2<G^2/k^2\), again impossible for the eigenmode. All equal-data rivals must be contained, and step 3 finishes the proof.

**What worked.** The inner chamber is subcritical because a connected \(\delta\)-dense wall anchors angular averages in the whole unit disk. The exterior half of the estimate needs only the first zero-free reporting circle. **What remains.** This supplies an explicit sufficient neighborhood of one reference in the general one-wave problem. It does not settle a general reference shape or give the optimal radius or frequency band.

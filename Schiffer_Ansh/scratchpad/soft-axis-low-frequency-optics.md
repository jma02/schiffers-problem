# Single-column optical identification of an unknown affine rotation axis at low frequency

Let a smooth bounded sound-soft body of revolution in \(\mathbb R^3\) be centrally symmetric about a point on its axis, and let \(z\) denote the unit axial direction. In coordinates at this center let \(d=a z+b x\), where \(x\) is unit transverse, \(0<|a|<1\), and \(b=\sqrt{1-a^2}\). Let \(f(\omega)=F(\omega,d;k)\) in the normalization \(u^s=e^{ikr}F/r+O(r^{-2})\). Denote the centered equilibrium charge measure by \(\mu\), normalized so its Newtonian single layer with kernel \(1/(4\pi|x-y|)\) equals one on the body. Let
\[
 f_0=-\mu(\partial D)/(4\pi)<0,\quad
 \beta=\frac{1}{8\pi}\int_{\partial D}\big((p\cdot z)^2-(p\cdot x)^2\big)\,d\mu(p).
\]

**Known center.** If \(\beta\ne0\), at every sufficiently small positive \(k\) a quadratic optical identity and the azimuthal mode-2 optical identity uniquely select the axial direction through that center. **Unknown affine axis.** If \(\beta>0\), or if \(\beta<0\) and the fourth-moment condition (9) below holds, at every sufficiently small positive \(k\) the real-data tests in Experiments 2–4 and 6 leave precisely the true affine line, without a prior bound on its direction or offset. They use the real and imaginary parts of the given column at real observation directions. This is a deterministic single-frequency result; data at neighboring frequencies are not inputs. The admissible frequency threshold is qualitative.

Every true soft nonspherical spheroid satisfies the unknown-axis hypotheses. Its equilibrium charge is the pushforward of a uniform spherical measure by the semiaxis map. For transverse radius \(A\) and axial radius \(B\), \(\beta=\mu(\partial D)(B^2-A^2)/(24\pi)\). Experiment 6 verifies the fourth moment for every oblate body of this form. This includes smooth centrally symmetric perturbations of both prolate and oblate spheroids among bodies of revolution preserving the strict moment conditions, by layer continuity. A competing body of revolution need not be centrally symmetric and can be sound-soft or sound-hard: the optical identities for its proposed axis are necessary in either case. Once the line is fixed, nonaxial one-wave identification against other bodies with that line follows from the common-axis angular energy theorem. [Homeoid charge, §4](https://kirkmcd.princeton.edu/examples/ellipsoid.pdf)

## 1. The few low-frequency terms needed

At the centered true body, the two-direction far-field kernel is symmetric in its two arguments by acoustic reciprocity and central inversion. Its single-layer representation at low positive \(k\) is
\[
 F(\omega,d;k)=-\frac1{4\pi}\int_{\partial D}e^{-ik\omega\cdot p}
                [S_k^{-1}e^{ikd\cdot(\cdot)}](p)\,dS_p .
\]
The static inverse exists in the energy trace spaces in three dimensions, and \(S_k\) is an analytic operator perturbation of \(S_0\) near zero. Taylor expansion consequently holds in every fixed angular \(C^r\) norm in both directions. The coefficients of the real part are even in \(k\), and those of the imaginary part are odd because the negative-\(k\) layer is the conjugate for real data. Write
\[
 \Re F=f_0+k^2F_2+k^4F_4+O(k^6),\qquad
 \Im F=k C_1+k^3G_3+k^5G_5+k^7G_7+O(k^9).
\]
Here \(C_1=f_0^2\) is constant. The linear polynomial in the test direction at order \(k\) vanishes by the even equilibrium measure; the incident-direction linear contribution vanishes by the same symmetry. The polarized optical theorem fixes the remaining constant. Put \(\mu_\omega=\omega\cdot z\). At every fixed \(d\),
\[
 F_2(\omega,d)=\beta\mu_\omega^2+\text{a constant and a linear form in }\omega.
\]
Only the quadratic Taylor term of the outgoing exponential times the static charge can have angular degree two in \(\omega\), giving the displayed coefficient. By symmetry and axial invariance the full nonzonal part at this order is a transverse bilinear form \(L\,\omega_\perp\cdot d_\perp\): inversion rules out terms of odd total degree, the outgoing and incoming degree-two contributions separately have constant coefficient, and reflection rules out the transverse alternating form.

Kernel symmetry turns the exact unitarity identity into
\[
 \Im F(\omega,d;k)=\frac{k}{4\pi}
           \int_{S^2}\overline{F(v,\omega;k)}F(v,d;k)\,dS(v).
\]
At order three this gives \(G_3(\omega,d)=f_0\beta\mu_\omega^2+\text{constant}(d)\), since the transverse dipole averages to zero. At order five, the terms involving \(f_0\) or \(C_1\) integrate over a rotation-invariant input and are zonal in \(\omega\) or independent of \(\omega\). In \(F_2^*F_2\) only the two transverse dipoles can give a nonzonal contribution. Hence \(G_5(\omega,d)=Z_5(\mu_\omega)+L_5\omega_\perp\cdot d_\perp\), with \(\deg Z_5\le4\).

Relative to the true axis, the full operator in azimuthal channel \(m\) has kernel \(O(k^{2|m|})\) with any fixed number of direction derivatives. One factor \(k^{|m|}\) comes from the incident projected Taylor series and the other from the outgoing exponential, while \(S_k^{-1}\) preserves channels and stays bounded. Applying the exact polarized identity on this channel shows that the \(m\)-harmonic of the pointwise imaginary kernel is \(O(k^{4|m|+1})\). Here pointwise imaginary equals the operator skew-Hermitian part because the full kernel is symmetric. In particular \(G_7\) has only azimuthal orders 0 and 1 (and \(-1\)).

The \(\cos 2s\) coefficient \(A_2\) of \(F_4(R^z_s d,d)\) is nonzero. In fact \(P_2^z f(d)=-(4\pi)^{-1}\langle I_{2,k},S_k^{-1}I_{2,k}\rangle\) with surface duality and the usual complex pairing, where \(I_{2,k}\) is the azimuthal order-two incident plane wave on the true wall. Its leading term is a nonzero constant times \(k^2 b^2(p_x+i p_y)^2\). Dividing the pairing by \(k^4\) gives a strictly negative real limit by positive definiteness of \(S_0^{-1}\). Reflection in the meridian makes \(A_2\) twice this limit. At order four no azimuthal order above two is present. In these expansions every fixed coefficient is a spherical polynomial of finite degree, also directly from the layer formula.

**What worked.** The soft monopole and the true body's electrostatic quadrupole have known relative sign for a prolate body. The order-two static single-layer energy gives a separate nonzero coefficient for an order-three tilt test. **What failed.** A hard body's leading field is already a monopole–dipole pattern; the order-one soft monopole expansion cannot be substituted into its optical tests.

## 2. Real-data tests and the spurious centered root

For a proposed line with unit direction \(e\), through \(c\), write \(f_c=e^{ikc\cdot(\omega-d)}f(\omega)\), \(X_e=(e\times\omega)\cdot\nabla_\omega\), and \(P_m^e g=(2\pi)^{-1}\int e^{-ims}g(R^e_s\omega)\,ds\). Write
\[
 Q(e,c)=-\Im X_e^2 f_c(d)-\frac{k}{4\pi}\|X_e f_c\|_2^2,\qquad
 T_m(e,c)=\Im(P_m^e f_c)(d)-\frac{k}{4\pi}\|P_m^e f_c\|_2^2 .
\]
Every true rotation line satisfies \(Q=T_m=0\). These residuals do not change if \(c\) is translated along \(e\). They follow by polarizing conservation of flux between rotational copies of the incident plane wave and differentiating or taking azimuthal Fourier modes. The same identity gives, on a reflection meridian,
\[
 \Im f(d)-\Im f_c(R_s^e d)
              =\frac{k}{8\pi}\|f_c\circ R_s^e-f_c\|_2^2. \tag{1}
\]
[Full modal derivation](axis-mode-optics.md)

The measured intensity already fixes the only possible meridian-plane orientation. Its real degree-two spherical-harmonic tensor, after division by \(k^2\), tends to \(2f_0\beta\) times the tensor of \(\mu_\omega^2-1/3\). Its isolated simple eigenline therefore tends to \(z\) and is neither parallel nor perpendicular to \(d\). A reflection preserving intensity must preserve this eigenline. A reflection plane containing \(d\) must then contain the eigenline, so there is only one such plane, the true meridian \(\Pi=\operatorname{span}(x,z)\). An axially incident rival would give an intensity invariant in every meridian and is ruled out at once. Since the centered complex pattern itself is invariant under the reflection across \(\Pi\), another affine symmetry plane parallel to it would give a nonconstant translation phase under the same observation reflection. The pattern is nonzero on an open set, so that translation must vanish. In an arbitrary initial frame the affine plane can equivalently be found by requiring the rephased reflected column to equal the measured one. All remaining trial axes therefore lie in the true affine meridian.

With \(c=0\) and \(e\in\Pi\), the leading quadratic has the simple form
\[
 k^{-3}Q(e,0)=2 f_0\beta a
       [\,a-(e\cdot d)(e\cdot z)\,]+O(k^2). \tag{2}
\]
In fact \(X_e\mu_\omega(d)=0\) on this plane; take the second derivative of \(\mu_\omega^2\) and use \(X_e f=O(k^2)\). The bracket factors as \((u_e\cdot d)(u_e\cdot z)\) for the meridional unit \(u_e\) perpendicular to \(e\). Thus the two distinct simple projective roots at leading order are \(e=z,d\). At small nonzero \(k\) one root equals \(z\), the other is \(O(k^2)\) from \(d\). This follows from (2) in \(C^1\) in the angle and exact homogeneity of \(Q\). The latter root differs from \(d\): \(Q(d,0)=-k\|X_d f\|^2/(4\pi)<0\) by the anisotropic degree-two tensor.

On \(\Pi\), reflection makes the azimuthal projection at \(d\) a cosine projection. If \(\delta=\angle(e,d)\) is small, the degree-two cosine coefficient of \(g(R_s^e d)\) is bounded by \(C\sin^2\delta\) times the \(C^2\)-norm after any constant and any linear spherical polynomial are subtracted. This follows by Taylor expansion at the center of that latitude in local smooth coordinates, for example orthographic coordinates at \(e\). At the second root the forward imaginary term in \(T_2\) is thus \(O(k^7)\). On the other hand
\[
        \|P_2^e f\|_2\ge c k^2,
\]
because the quadratic term \(\beta\mu_\omega^2\) has nonzero order-two projection about \(d\), and all constant and linear terms disappear. Hence the second exact optical test excludes the other quadratic root. This proves the known-center claim for either sign of \(\beta\).

**What worked.** The extra projective root is genuine for the quadratic equation but fails an independently measured optical identity at nonzero \(k\). **What failed.** Changing the center can cancel the leading angular derivative in (2); the centered two-test calculation alone does not solve the affine problem.

## 3. Bound the axis offset without continuing the data off the real sphere

Now assume \(\beta>0\). Write an arbitrary line in \(\Pi\) as \(h u_e+\mathbb R e\), where \(h\) is signed and \(u_e\) is chosen smoothly locally. Put \(b_e=d\cdot u_e\). Translating the origin to the known affine meridian is harmless. In the proof we translate further to the true symmetry center; this is not an input to the search over lines. A useful real scalar filter from (1), in coordinates at any chosen origin in the true affine meridian, is
\[
  2k|h b_e|\le\arcsin\!\left(
  \frac{|\Im f(d)|+k\|f\|_2^2/(2\pi)+\|\Im f\|_\infty}
       {\min_\omega|\Re f(\omega)|}\right), \tag{3}
\]
whenever the fraction is less than one. Indeed the corrected observation phase varies continuously through the interval with endpoints zero and \(-2khb_e\). Equation (1) bounds \(|\Im f_c(R_sd)|\) by \(|\Im f(d)|+k\|f\|^2/(2\pi)\); the definition of \(f_c\) then bounds the absolute sine of every angle in that interval by the displayed fraction. At low \(k\) the denominator stays positive and the fraction is \(O(k)\). Thus \(|hb_e|\le C\). A fixed change of origin alters \(h\) by a bounded amount and preserves that conclusion. In particular the operational filter (3) at one chosen origin suffices for the proof using centered coordinates.

In the centered coordinates the exact expansion of \(Q\) as a polynomial in \(h\) is
\[
 Q(e,h u_e)=Q(e,0)+kh b_e\Re f(d)+O(k^4|h|)
       - k^3 h^2 J,\quad
 J=(4\pi)^{-1}\int_{S^2}(\omega\cdot v)^2|f|^2\longrightarrow f_0^2/3,
 \tag{4}
\]
where \(v\) is the unit normal to \(\Pi\), with either sign. The error is the linear cross term in the squared norm and has derivative \(O(k^4)\) in \(h\); \(X_e f=O(k^2)\) uniformly. Also \(X_e(\omega\cdot u_e)(d)=0\) and \(X_e^2(\omega\cdot u_e)(d)=-b_e\). Equations (3) and (4) imply \(k|h|\le C\).

In fact (3), \(Q=0\), and \(T_2=0\) imply \(|h|\le C\) as \(k\downarrow0\) over all admissible trial lines. Suppose \(|h|\to\infty\); pass to a subsequence and put \(\tau=kh\). If \(\tau\) tends to a nonzero finite limit then \(b_e=O(k)\) by (3). The centered translated pattern approaches \(f_0e^{i\tau\omega\cdot u_e}\) along convergent frames. Its order-two projection has strictly positive norm (on a small circle about \(e\) the leading transverse term is a nonzero quadratic). The forward imaginary projection at \(d\) is \(O(b_e^2)=O(k^2)\) by the latitude estimate, contradicting \(T_2=0\).

If \(\tau\to0\), then \(|\tau|/k=|h|\to\infty\) and (4) implies \(|b_e|=O(k|\tau|)\). In the expansion of the translated pattern the order-two norm is bounded below by \(c\tau^2\): project the translated monopole term \(-f_0\tau^2(\omega\cdot u_e)^2/2\); the other terms are \(O(|\tau|^3+k^2+k|\tau|)\). After subtracting its constant and linear polynomials the imaginary part is \(O_{C^2}((k+|\tau|)^3)\). Its forward order-two coefficient is therefore \(O(b_e^2(k+|\tau|)^3)=o(k\tau^4)\), again contradicting \(T_2=0\). This proves the offset bound.

Choose the orientation \(e=\sin\alpha\,x+\cos\alpha\,z\) and \(u_e=\cos\alpha\,x-\sin\alpha\,z\). At \(\alpha=0\), (4) with bounded \(h\) has just the root \(h=0\), since its derivative there and throughout bounded intervals has magnitude \(\gtrsim k\). Near \(\alpha=0\), the same derivative estimate holds and \(Q(e,0)=O(k^3|\alpha|)\), by its exact zero at \(z\) and uniform angular derivative bound. Thus \(h=O(k^2|\alpha|)\). For all nonparallel trial axes the intersection point with the true axis is \(t z\) with \(h=-t\sin\alpha\). The preceding estimate near \(\alpha=0\) and boundedness of \(h\) elsewhere show that \(t\) stays bounded. We may now use \(f_t=e^{ikt(\mu_\omega-a)}f\), since \(t z\) is on the same proposed line.

**What worked.** The phase interval in (3) and the mode-two norm prevent a translation diverging as \(k\to0\) from imitating a tilted axis. No singularity location or complex continuation is needed. **What failed.** The offset inferred from the quadratic equation alone has a possible large second branch.

## 4. Resolve the remaining small tilt by the third optical mode

Assume for contradiction that false lines obeying (3), \(Q=T_2=T_3=0\), occur for a sequence \(k\downarrow0\). Take convergent subsequences of directions and bounded \(t\).

If \(t\to t_*\ne0\), a false orientation approaching \(z\) was already excluded by \(t=O(k^2)\) there. Then \(|h|\) is bounded away from zero, and (4) gives \(b_e=O(k^2)\). In the true-axis-center gauge \(t z\), the real order-\(k^2\) quadratic coefficient of \(f_t\) is \(\beta-f_0t^2/2>0\): all other angular terms at this order are constant or linear. Thus \(\|P_2^e f_t\|\gtrsim k^2\) near \(e=\pm d\). After dropping its constant and linear parts, \(\Im f_t=O_{C^2}(k^3)\), uniformly in bounded \(t\). Its forward order-two term is \(O(k^3 b_e^2)=O(k^7)\), which cannot equal the positive norm term.

We may therefore take \(t\to0\). On the incidence circle \(\mu_\omega=(d\cdot e)\cos\alpha-b_e\sin\alpha\cos s\). Consequently
\[
 \Im(P_2^e f_t)(d)
   = k^3 b_e^2\{f_0\beta\sin^2\alpha/4+O(|t|+k^2)\}. \tag{5}
\]
Indeed the leading translated imaginary coefficient at order \(k\) is constant plus linear; at order \(k^3\) its difference from \(G_3\) has \(C^2\) norm \(O(|t|)\). The latitude estimate for the error is uniform even at \(b_e=0\), using a fixed constant bound away from the poles. Since \(f_0\beta<0\), this is strictly negative for any orientation bounded away from \(z\) with \(b_e\ne0\). At \(b_e=0\) the forward term vanishes while the order-two norm is nonzero. Thus, after choosing the axis orientation, every still admissible false tilt has \(\alpha\to0\) and \(t=O(k^2)\).

Along this branch the quadratic equation sharpens to
\[
                   t=-2\beta a\,k^2+O(k^4). \tag{6}
\]
To verify it, \(f_t\) has angular imaginary terms \(kf_0t(\mu_\omega-a)+k^3 f_0\beta\mu_\omega^2\) up to a constant and a \(C^r\) error \(O(k^5)\), for any fixed \(r\). At \(d\), \(X_e^2\mu^2=2a X_e^2\mu\). The squared-generator norm with its \(k\) factor is \(O(k^5)\) in \(C^1\) in the tilt angle. Both the full residual and its displayed leading terms vanish at zero tilt for every fixed \(t\): the entire line \(z\) is a symmetry line in this gauge. Subtract at zero tilt before dividing by \(\alpha\), so the \(O(k^5)\) error remains \(O(k^5)\) after division. Finally \(X_e^2\mu(d)/\alpha\) tends to \(b\ne0\).

Next, subtract the exact true-axis value \(T_2(z,t z)=0\) at the same \(t\). Since the leading \(\mu_\omega^2\) projection has value \(b_e^2\sin^2\alpha/4\), the remainder after division by nonzero \(\alpha\) gives
\[
             0=T_2(e,tz)/\alpha
                = k^3 f_0\beta\, b_e^2\frac{\sin^2\alpha}{4\alpha}+O(k^5).
\]
The error from the imaginary part after the constant and linear terms is \(O(k^5)\) with one angle derivative. The \(k\)-weighted squared norm has gradient \(O(k^5)\), since the order-two projection and its angle derivative both see only \(O(k^2)\) after constants and linear terms drop out. Thus \(\alpha=O(k^2)\).

For such tilts and shifts the third optical residual satisfies
\[
       \frac{T_3(e,tz)}{\alpha}=-\frac{b A_2}{4}k^5t+O(k^9). \tag{7}
\]
All remainders in (7) are after subtracting \(T_3(z,tz)=0\) at the same \(t\). Here are the angular orders in that calculation.

* In \(\Im f\), the coefficients through \(k^3\) have degree at most two, so they contribute zero. At \(k^5\), \(G_5\) is zonal plus a linear term. Its order-three component after tilting the axis is \(O(\alpha^3)\). At \(k^7\) only azimuthal orders 0 and 1 are present, giving \(O(\alpha^2)\) after tilt. These estimates follow by differentiating rotations: a generator perpendicular to \(z\) changes an azimuthal frequency by at most one. Equivalently, rotate the finite spherical polynomials explicitly. At fixed latitude one must also rotate the evaluation direction; the same powers hold by using \(P_3^e=R P_3^z R^{-1}\) with \(Rz=e\). Higher coefficients and their first angular derivatives give an \(O(k^9)\) difference quotient.
* In \(kt(\mu_\omega-a)\Re f\), the constant has degree one. In \((\mu_\omega-a)F_2\), only its zonal cubic can reach order three and it needs three tilts; the nonzonal part has degree at most two. In \((\mu_\omega-a)F_4\), differentiate once at zero tilt along the evaluation orbit. Since \(\mu_\omega=a\) identically along the original orbit, only the derivative of this factor remains. It equals \(b(1-\cos s)\). The only possible new order-three term is its product with \(A_2\cos2s\), whose complex Fourier coefficient at frequency three is \(-b A_2/4\). The second derivative remainder is \(O(k^5|t\alpha|)\) after division. Terms involving higher \(F_j\) contribute \(O(k^7|t|)=O(k^9)\).
* The quadratic translation remainder includes \((kt)^2(\mu_\omega-a)^2\Im f\). Along the tilted incidence orbit its difference quotient is \(O((kt)^2 k|\alpha|)=O(k^9)\), since this squared factor vanishes to second order in \(\alpha\). Cubic and higher translation terms are \(O_{C^1}((kt)^3)=O(k^9)\).
* Both the order-three projection of \(f_t\) and its angle derivative are \(O(k^4)\) here, since all terms through order three either have degree at most two or carry higher-order factors from \(t=O(k^2)\). The derivative of its \(k\)-weighted squared norm is therefore \(O(k^9)\).

By (6), the leading term in (7) is a nonzero constant times \(k^7\), because \(a,b,\beta,A_2\ne0\). This contradicts \(T_3=0\). Convergence-subsequence arguments prove the stated uniform low-frequency exclusion of all false lines.

**What worked.** The order-three optical measurement detects the product of a small center shift and the actual order-two scattered mode. This eliminates the remaining candidate using only real observation directions and the measured complex amplitudes. **What failed.** The immediate sign exclusion in (5) uses the prolate sign \(f_0\beta<0\). The oblate case instead needs the moment calculation in Experiment 6. A numerical value for the positive frequency threshold has not been certified.

## 5. Two optical equations really do admit a second affine line

For \(\beta\ne0\), the failure of just \(Q=T_2=0\) with a floating center can be proved. Let \(L\) denote the transverse-bilinear coefficient of \(F_2\) from Experiment 1. It is strictly negative: the same order-one projected energy identity used there for \(A_2\) has incident leading term \(ikb(p_x+i p_y)/2\), yielding a strictly negative \(k^{-2}P_1^z f(d)\) limit, equal to \(Lb^2/2\).

Set \(\alpha=k^2 A,\ t=k^2 T\). Subtract the exact true-axis residuals at the same \(t\) before dividing by \(\alpha\). In a neighborhood of bounded nonzero \(A\) the resulting analytic equations have the following limits:
\[
 \frac{Q}{\alpha k^3}\longrightarrow -f_0 b(T+2\beta a),\qquad
 \frac{T_2}{\alpha k^5}\longrightarrow
       \frac{f_0\beta b^2 A}{4}-\frac{T L b^3}{4}. \tag{8}
\]
The first follows from the calculation for (6). In the second, \(G_3\)'s quadratic term gives the first summand. For the translation term \(kt(\mu_\omega-a)k^2 F_2\), differentiation of the factor \(\mu_\omega-a\) at zero tilt yields \(b(1-\cos s)\). On the original incidence latitude \(F_2\) has precisely the nonconstant part \(L b^2\cos s\). This gives the second summand. The zonal part of \(G_5\) needs two tilts to reach mode two, and its dipole has degree one. Terms quadratic in \(kt\) contribute nothing at first tilt. Finally \(P_2^z F_2=0\) and \(\partial_\alpha P_2^e F_2|_{\alpha=0}=0\), since the sole degree-two term is zonal and needs two tilts. The norm difference quotient is consequently \(o(k^5)\) on the indicated rescaling. Taylor expansions with the two displayed factors removed extend analytically to \(k=0\) in (8).

The limiting system has the nonzero solution
\[
                   T_0=-2\beta a,\qquad A_0=-2abL/f_0 .
\]
Its Jacobian in \(T,A\) is triangular with nonzero diagonal. The real implicit-function theorem produces an actual second line through \(k^2T(k)z\) at tilt \(k^2 A(k)\) for all sufficiently small positive \(k\), satisfying both equations exactly. Its offset is \(O(k^4)\) and the elementary bound (3) admits it. For the latter observation, the right side of (3) is at least a positive constant times \(k\), by the ordinary optical theorem, while its left side is \(O(k^5)\). Equation (7) excludes this line with the third-mode optical identity. Thus the extra line is a feature of the two tests, and does not represent a rival scatterer.

The [numerical check](soft_axis_optics_check.py) uses ring collocation with interior sources on a soft spheroid of semiaxes \((1,1,1.6)\), with \(d=(0.8,0,0.6)\). FFT in azimuth reduces the boundary solves to small dense systems. For \(k=0.25\) the two centered quadratic roots were \(0^\circ\) and \(52.1683^\circ\); their respective mode-two residuals were below \(10^{-14}\) in magnitude and \(-1.4925\cdot10^{-6}\) at 28 rings. Allowing the center to move gave a second \(Q=T_2=0\) solution at tilt \(-3.75449^\circ\) and axis intersection \(t=-0.0212341\), whose third-mode residual was \(1.4466\cdot10^{-8}\) compared with less than \(5\cdot10^{-17}\) at the true line. At \(k=0.4\) the second affine line was tilted \(-8.83355^\circ\) with third-mode residual \(8.5846\cdot10^{-7}\). The 20- and 28-ring computations agreed on the displayed false-line residuals. The numerical examples check signs and sizes; they do not certify a specific upper frequency for the analytic theorem.

**What worked.** A resolved extra line persists after both the quadratic and second-mode tests, and its predicted small offset and third-mode failure can be seen in the physical numerical data. **What failed.** A search that fixes the center conceals this second affine branch entirely.

## 6. The fourth static moment excludes a trial axis close to incidence in the oblate case

Let \(\beta_4\) be the coefficient of \(\mu_\omega^4\) in the spherical polynomial
\[
             -\frac{1}{96\pi}\int_{\partial D}(\omega\cdot p)^4\,d\mu(p).
\]
For \(\beta<0\) assume
\[
                       4f_0\beta_4-2\beta^2\ne0 . \tag{9}
\]
For the spheroid, \(\int_{S^2}(v\cdot n)^4\,dS(n)/(4\pi)=|v|^4/5\) gives \(\beta_4=f_0(B^2-A^2)^2/120\), and \(\beta=-f_0(B^2-A^2)/6\). The expression in (9) equals \(-f_0^2(B^2-A^2)^2/45\).

All offset bounds in Experiment 3 held without the sign of \(\beta\). Take a putative sequence of false lines. If \(t\to t_*\ne0\), again \(|b_e|=O(k^2)\). Experiment 4's second-mode argument works unless \(\beta-f_0t_*^2/2=0\). In this last case the order-three angular polynomial in \(\Im f_t\) at order \(k^3\) has nonzero cubic coefficient \(t_*\beta-f_0t_*^3/6=f_0t_*^3/3\) times \(\mu_\omega^3\). The other terms at this order have degree at most two. Hence \(\|P_3^e f_t\|\gtrsim k^3\) near \(\pm d\). Its forward imaginary coefficient is \(O(k^3|b_e|^3)=O(k^9)\), contradicting the lower bound of order \(k^7\) for the right side of the third-mode identity. The estimate follows by subtracting the terms of degree below three and Taylor expanding on the small latitude, now using three derivatives. In using a real coefficient to bound a complex projected norm, reflection makes both real kernels even in azimuth on each meridian-centered latitude. The corresponding Fourier coefficient is the real coefficient plus \(i\) times the imaginary coefficient.

Thus \(t\to0\). Condition (5) and \(\|P_2^e f_t\|=O(k^2)\) force \(\sin\alpha\to0\) or \(b_e\to0\) on every subsequence with a limiting direction. The first case was eliminated by (6)–(7), independently of the sign of \(\beta\). In the second case \(|\sin\alpha|\to b>0\). Since \(f_0\beta>0\), (5) and \(\|P_2^e f_t\|\asymp k^2\) now imply \(|b_e|\asymp k\).

On this branch the quadratic gives \(t=-2a\beta k^2+O(k^3)\). Indeed the leading forward term is \(-kf_0(t+2a\beta k^2)X_e^2\mu(d)\), with \(|X_e^2\mu(d)|\asymp |b_e|\) here. The remaining forward angular coefficient is \(O((k^3|t|+k^5)|b_e|)\) since the second orbit derivative at \(d\) of a bounded smooth function is \(O(|b_e|)\). The norm term is \(O(k^3t^2+k^5)\). Dividing by \(k|b_e|\) first gives \(t=O(k^2)\), then the asserted refinement.

The quartic coefficient of \(G_5\) is \(f_0\beta_4\). In the optical convolution at this order only \(f_0\) times the average of \(F_4(\omega,v)\) can contribute angular degree four in \(\omega\); it comes entirely from the static charge tested against the fourth outgoing Taylor term. The same average is even in \(\omega\) by simultaneous inversion and uniform averaging in \(v\), so it has no cubic term. Other terms in \(G_5\) have degree at most two by the expansion in Experiment 1.

Recall that on the forward testing circle \(\mu_\omega=\mu_* - b_e\sin\alpha\cos s\), with \(\mu_*=(d\cdot e)\cos\alpha\to a\). Thus the leading terms of the forward order-three coefficient are
\[
 \Im(P_3^e f_t)(d)
   =\frac{k^5(-b_e\sin\alpha)^3}{8}
      \left[\,4\mu_* f_0\beta_4+\frac{t}{k^2}\beta+o(1)\right]. \tag{10}
\]
The quartic term contributes \(4\mu_* f_0\beta_4\), and \(kt(\mu_\omega-a)\,k^2 F_2\) contributes the cubic \((t/k^2)\beta\mu_\omega^3\). Constants, linear terms and quadratic terms have no forward order-three projection. The higher-order smooth remainders acquire the common \(O(|b_e|^3)\) factor by the latitude Taylor bound. By (9) the bracket tends to \(a(4f_0\beta_4-2\beta^2)\ne0\). Hence the forward term has magnitude comparable to \(k^8\), while the right side is \(O(k^9)\): with \(t=O(k^2)\) all angular polynomials through order three in \(f_t\) have degree at most two, up to \(O(k^4)\). This is the required contradiction.

The same numerical script checks the near-incidence branch for an oblate body of semiaxes \((1,1,0.7)\). At \(k=0.25\) both 20 and 28 rings gave a second \(Q=T_2=0\) orientation of \(51.90131^\circ\), compared with the incidence angle \(53.13010^\circ\). Its third-mode residual was \(2.3073\cdot10^{-12}\), whereas the true-line residual had magnitude below \(7\cdot10^{-17}\). These are numerical residuals, not interval enclosures.

**What worked.** The missing sign in the oblate case forces the trial direction into a particular angular scale, where the third-mode residual measures an explicit fourth static moment. **What failed.** An arbitrary centrally symmetric body with \(\beta<0\) may fail (9). Equatorial incidence \(a=0\), a hard true body and arbitrary frequencies also remain outside the affine-axis proof.

## 7. Stability under perturbing away from central symmetry

At every fixed sufficiently small positive \(k\) in the preceding affine theorem, a neighborhood of the true body **among all smooth bodies of revolution** retains the unique-axis optical certificate, including bodies lacking central inversion. In particular this gives genuinely nonspheroidal and noncentrally symmetric true obstacles about an unknown line. The neighborhood may depend on the specified \(k,d\).

In local signed tilt and offset coordinates \((\alpha,h)\) at the true line, the Jacobian of the two real quantities \((Q,T_3)\) has rank two. Indeed \(\partial_h Q\sim k b f_0\) by (4), and its local zero set is a smooth graph \(h(\alpha)\) with \(h(0)=0\). The quotient \(t(\alpha)=-h(\alpha)/\sin\alpha\) extends smoothly through zero, with \(t(0)=-2\beta a\,k^2+O(k^4)\) by (6). Taking \(\alpha\to0\) in the difference quotients in (7) gives
\[
   \left.\frac{d}{d\alpha}T_3(e(\alpha),h(\alpha)u_{e(\alpha)})\right|_{\alpha=0}
                       =-\frac{b A_2}{4}\,k^5 t(0)+O(k^9)\ne0.
\]
Thus no additional zero can bifurcate near the true line under a sufficiently small perturbation of the measured angular kernel, by the implicit-function theorem with the data as parameters. This statement only concerns small neighborhoods of the line; \(T_2\) was used to remove the other branches outside that neighborhood.

For global stability take small smooth true-shape perturbations about the same axis, initially without perturbing that axis. Far-field columns and all fixed angular derivatives converge by fixed-frequency exterior well-posedness and shape continuity. The simple intensity eigenline remains neither parallel nor perpendicular to \(d\), so the orientation of any possible meridian stays unique. The given true symmetry and nonvanishing complex far field again determine its affine plane. At this fixed \(k\) the phase filter (3) bounds \(|hb_e|\) uniformly for nearby data. In (4) the exact coefficient of \(-h^2\) stays bounded below by a strictly positive number, while the linear cross term is bounded by \(C|h|\), also uniformly for nearby data. This gives a common finite bound on \(|h|\). Any sequence of extra candidate axes would thus have a limit satisfying the full tests for the reference column. Its limit would be the true line, contradicted by the local rank-two result and the known continued true-axis root. Small variations of true line or incidence follow by rigidly normalizing the perturbed lines and applying the same continuity argument with \(d\) varying. For a general nearby axisymmetric shape the axis normalization can equivalently be part of the neighborhood parametrization by meridian profiles and rigid motions.

**What worked.** The third-mode derivative provides local isolation at a fixed positive frequency, so central symmetry is unnecessary for nearby true bodies. **What failed.** The derivative along the constrained tilt has size only of order \(k^7\), so this proof does not give a uniform finite-noise stability constant as the frequency tends to zero.

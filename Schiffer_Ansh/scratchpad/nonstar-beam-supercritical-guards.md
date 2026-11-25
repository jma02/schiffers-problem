# One-wave beam tests on supercritical guards for non-star-shaped rivals

A soft candidate $K$ is compactly contained in a smooth bounded guard $E$. All observations use one fixed traveling incident plane. A beam is a linear functional of its complex far pattern. Real quadratures can be tested because a conormal moment of a real projection is the corresponding combination of the measured pattern at $\omega$ and the conjugate pattern at $-\omega$. The chosen far normalization is $-F/c_k=\int_{\partial K}q e^{-ik\omega\cdot x}$.

## 1. Suppress one unknown interior mode without attaching radiation to a real phase

There is no star-shapedness, connectedness or symmetry hypothesis on the possible inner materials. Suppose $K\subset E_0\Subset E$ and
\[
            \lambda_1(E)< k^2<\lambda_2(E).
\]
The exterior Cauchy data of its physical total field on $\partial E$ are inferred from the measured far germ on the actual free component. Inability to continue there already excludes the proposed mask; the following test uses the resulting $f,g$ with outer derivative taken out of $E$. The guard is connected; let $\phi>0$ be its first Dirichlet eigenfunction with $\|\phi\|_2=1$. For each real quadrature $v_\theta=\Re(e^{-i\theta}U_K)$ write $f_\theta,g_\theta$ for its guard traces. Compute the ordinary full-guard Helmholtz lift $p_\theta$ of $f_\theta$ and
\[
 T_\theta=\int_{\partial E} f_\theta g_\theta -
                \int_E (|\nabla p_\theta|^2-k^2p_\theta^2).
\]
At least one $\theta$, which is the same for every test beam used on this guard, must pass all the inequalities below. With $Q(v)=\int_E(|\nabla v|^2-k^2v^2)$, Green's formula gives $Q(v_\theta^0)=\int_{\partial E}f_\theta g_\theta$ after zero extension through $K$. The difference $w_\theta=v_\theta^0-p_\theta$ is in $H^1_0(E)$ and $Q(w_\theta)=T_\theta$, since $p_\theta$ solves the full-guard homogeneous equation. The real scalar $\int w_\theta\phi$ depends real-linearly on the two quadratures, so vanishes for at least one unit coefficient direction. For that direction,
\[
 T_\theta\ge0,\qquad
 \|v_\theta^0\|_2\le L_\theta:=
 \|p_\theta\|_2+\sqrt{T_\theta/(\lambda_2(E)-k^2)} .
\]
This uses both measured real phases but no outgoing boundary condition on either individual real standing wave.

On $E$, the positive distribution $(\Delta+k^2)|v_\theta^0|$ dominates $|\partial_{\nu_K}v_\theta|\,dS$ on the soft wall; on regular interior sign interfaces it has further nonnegative mass. Testing by $\phi$, with zero trace on $\partial E$, gives
\[
 \int_{\partial K}\phi\,|\partial_{\nu_K}v_\theta|
 \le \int_{\partial E}(-\partial_\nu\phi)|f_\theta|
          +(k^2-\lambda_1(E))L_\theta .
\]
The trace jump at a regular obstacle wall is the absolute normal derivative. The weak inequality for all smooth walls follows by modulus regularization or sign-level truncation. For any finite Herglotz beam $\Psi$,
\[
 \left|\int_{\partial K}\partial_{\nu_K}v_\theta\,\Psi\right|
 \le
 \sup_{E_0}\frac{|\Psi|}{\phi}
 \left[\,\int_{\partial E}(-\partial_\nu\phi)|f_\theta|
                  +(k^2-\lambda_1(E))L_\theta\right].
\]
Both the left side and all the displayed right side are measured or computed from the guard, with no private conormal on $K$. If every $\theta$ either has $T_\theta<0$ or violates one of the beam bounds, the arbitrary candidate is excluded. The condition is stronger than requiring some nonnegative direction of the matrix $T$ alone. At the first threshold the Kato inequality itself has no unknown mass term and needs no free Helmholtz lift.

One can use any known nonnegative $H\in C^2(\bar E)$ with $H=0$ on $\partial E$ and positive on $E_0$ in place of $\phi$. The last volume cost becomes $\|((\Delta+k^2)H)_+\|_2 L_\theta$. One may instead pay the excess on a known free subregion exactly by $\int ((\Delta+k^2)H)_+|v_\theta|$ there and bound only its remainder with $L_\theta$. This adapts the test to the actual beam geometry. Disjoint free guards have separately measured Wronskian moments $\int_{\partial E_i}(\Psi\,\partial_\nu v_\theta-v_\theta\partial_\nu\Psi)$ for entire Helmholtz $\Psi$. Thus each guard containing an arbitrary subset of the rival components can choose its own suppressing angle. An array of such separated guards may have arbitrarily many total lower modes. Its local non-star-shaped component structures remain unrestricted.

**What worked.** One real unobserved coefficient is removed exactly by rotating the two measured quadratures. Positivity of the modulus then bounds *absolute* pressure on arbitrary walls throughout the compact inner mask. **Limit.** Two real quadratures can guarantee removal of only one independent low-mode coefficient per guard. A compactly supported simple cavity resonance precludes a straightforward mass bound in every phase without a further physical argument.

## 2. A cyclic receiver sector skips arbitrarily many lower resonances

In the plane let $K\subset B_R(c)$ be invariant under rotation by $2\pi/m$ about $c$. It may be disconnected or strongly trapping. Choose an integer $0<s<m/2$ with $z=kR<s$. A virtual incident field $\Psi(r,\theta)=J_s(kr)e^{is\theta}$ is supplied by a measured receiver Fourier harmonic via reciprocity; only the source illumination $d$ of the given data is used. Translate the measured data by multiplying $F_d(\omega)$ by $\exp(-ik(d-\omega)\cdot c)$ to obtain $F_{d,c}$. In the following all angles are in centered coordinates. Put $I_s=\{n\in\mathbb Z:n\equiv s\bmod m\}$ and
\[
 r_n=-J_{|n|}(z)/Y_{|n|}(z),\qquad n\in I_s .
\]
The $r_n$ are positive in this range. One may alternatively check $J_{|n|}>0$, $Y_{|n|}<0$, and that $z$ is below the first regular radial Dirichlet zero in each allowed order, using the standard Bessel recurrences and a high-order tail bound. The exact necessary data disk is
\[
 \left|
 \frac1{2\pi}\int_0^{2\pi} e^{is\theta_\omega}
           \frac{-F_{d,c}(\omega)}{c_k}\,d\theta_\omega
     - 2 r_s e^{is\theta_d}
 \right|
       \le 2\sqrt{r_s\sum_{n\in I_s} r_n}.
\]
This is useful beyond the first, second or any prescribed global radial cutoff, provided the symmetry permits an order $s>kR$. It is a measured angular constraint on the proposed inner geometry.

To prove it, the total field for virtual incidence $\Psi$ stays in the character sector $I_s$ by invariance and uniqueness. Write $b_n$ for its complex trace Fourier coefficients on $\partial B_R$ and $\lambda_n^{\rm out}=k H_{|n|}^{(1)\prime}(z)/H_{|n|}^{(1)}(z)$. Its zero extension through $K$ has full-ball Helmholtz energy bounded below by that of the free Helmholtz lift of this trace. Indeed their difference is zero-trace and lies in the same character sector, where the angular derivative alone has Rayleigh quotient at least $s^2/R^2>k^2$. Integrating by parts inside the physical guard and taking real parts gives
\[
 \sum_{n\in I_s} D_n |b_n|^2\le \Re(g_s\bar b_s),\qquad
 D_n=kJ_{|n|}'(z)/J_{|n|}(z)-\Re\lambda_n^{\rm out}
     =\frac{-2Y_{|n|}(z)}{\pi R J_{|n|}(z)|H_{|n|}^{(1)}(z)|^2}>0,
 \qquad g_s=\frac{-2i}{\pi R H_s^{(1)}(z)}.
\]
The Wronskian gives both identities. Complete the square with center $b_s=g_s/(2D_s)$ and all other center components zero. The resulting squared radius in the $D_n$-weighted norm is $|g_s|^2/(4D_s)$. For the virtual incidence the outward Hankel coefficients are $(b_n-\delta_{ns}J_s(z))/H_{|n|}^{(1)}(z)$. Their far contribution to $-F/c_k$ has multiplier $4i\,e^{-i|n|\pi/2}e^{in\theta_\omega}$. The center coefficient at $s$ simplifies to $iJ_s/(2Y_s)$. Cauchy–Schwarz for the residual coefficients and evaluation at $\omega=-d$ give the asserted radius. Finally reciprocity converts the virtual far value at $-d$ to the measured coefficient, with multiplier $i^{-s}$ producing the stated center phase. The sums converge rapidly by the large-order Bessel estimates.

For continuous rotational symmetry only order $s$ survives and the radius is $2r_s$. The empty configuration sits at one edge of the closed bound, and the centered soft disk of radius $R$ has exact normalized coefficient $-4i[J_s(z)/H_s^{(1)}(z)]e^{is\theta_d}$ on the same circle. Thus the constant in this one-channel relaxation is attained. For a merely finite group the other orders in the same congruence class supply the explicit additional radius.

**What worked.** The receiver can select a coercive physical symmetry sector even when the candidate itself has many low-frequency trapping modes in other sectors. The test measures a one-wave angular coefficient and needs no unmeasured pressure value. **Limit.** A general nonsymmetric inner obstacle couples the high receiver harmonic to low orders, so the coercivity argument does require the indicated candidate symmetry.

## 3. A dual source bound and a physical supercritical example

The same real coefficient direction selected in section 1 yields a stronger signed receiver inequality. Choose a real or complex smooth compactly supported test $\eta$ on $E$ which equals the entire test beam $\Psi$ on a neighborhood of $E_0$ (a fixed smooth cutoff times $\Psi$ suffices). The zero-filled pressure source is $(\Delta+k^2)v_\theta^0=q_\theta\,dS$ in $E$, using the material's exterior normal. The free lift $p_\theta$ contributes no source, so
\[
 M_\theta(\Psi)=\int_{\partial K}q_\theta\Psi
                =\int_E w_\theta(\Delta+k^2)\eta .
\]
Let $e_j$ be a real orthonormal Dirichlet eigenbasis of $E$. For the same unknown direction, simultaneously on all beams,
\[
 |M_\theta(\Psi)|^2\le
 T_\theta\sum_{j\ge2}
 \frac{|\langle(\Delta+k^2)\eta,e_j\rangle|^2}{\lambda_j(E)-k^2}
 \ \le\ \frac{T_\theta}{\lambda_2(E)-k^2}
                  \|(\Delta+k^2)\eta\|_2^2 .
\]
The first inequality is Cauchy–Schwarz in the positive spectral complement of the first mode. It removes the known background term and tends to zero with the measured quadratic defect. A finite collection of beams sharing this angle can give strict exclusion even when the simpler two-phase index test passes.

Here is a physical witness, requiring no approximate spectral or far-field computation. Normalize $k=1$ and put $a_*=j_{1,1}$. Use a true centered soft disk of radius $a$ slightly above $a_*$. Consider concentric guard radii $R\in(R_0,a_*)$, with $j_{0,1}<R_0<a_*$ chosen below. All free guard data are uniquely inferable from the entire punctured-plane disk continuation. Otherwise any proposed $K\subset B_h$, $j_{0,1}<h<R_0$, already fails outside its prescribed compact core. Let $T(R,a)$ be the real symmetric two-phase form from section 1. For $a=a_*$ the degree-one incident partial wave is itself regular everywhere since $J_1(a_*)=0$, so that degree contributes exactly zero to $T$ for all $R<a_*$. All other degrees have ordinary regular interior DtN multipliers at $R=a_*$, since this first dipole eigenvalue occurs in no other order; for the first dipole this also follows by interlacing the elementary radial zeros, or the interval proof in [the disk ports calculation](check-collar-disk-ports.py). For $\delta=a_*-R\downarrow0$, the remaining true trace is $-\delta q_\theta+O(\delta^2)$ and its radial derivative is $q_\theta+O(\delta)$ in smooth trace norms after removing the dipole component. The dipole-orthogonal DtN part stays uniformly bounded from $H^1$ into $L^2$ in this short radius interval, by the regular high-order asymptotics (or the projected regular interior resolvent). Thus, on the real two-plane,
\[
 T(a_*-\delta,a_*)=-\delta
       \int_{\partial B_{a_*}} |q_\theta^{\ne1}|^2\,ds+O(\delta^2).
\]
The leading quadratic is strictly negative definite: at arbitrarily high even and odd orders the complex conormals are proportional to $i^{|n|}/H_{|n|}^{(1)}(a_*)$, whose directions tend to two perpendicular real lines. Hence the removed-degree conormals of no real phase all vanish. Fix $R_0$ sufficiently close to $a_*$ for strict negativity, then perturb $a$ to just above $a_*$; the negativity persists at $R_0$ by continuity.

For this perturbed $a$, take $R\uparrow a_*$ from below. The first-degree regular DtN multiplier $J'_1(R)/J_1(R)$ tends to negative infinity. The degree-one incident continuation on this guard has a nonzero complex trace in the limit, proportional to $J_1(a)H_1^{(1)}(a_*)/H_1^{(1)}(a)$. At least one fixed real phase therefore has positive divergent $T_\theta$, with every other degree remaining bounded. By continuity one can choose radii $R$ in a fixed compact subinterval of $(R_0,a_*)$ with $\lambda_{\max}(T(R,a))>0$ arbitrarily small. For instance take radii just inside the positive set at its leftmost boundary. The old necessary count $n_-(T)\le1$ passes.

There are finitely many test beams $\Psi_\ell$ with $\min_{\theta}\max_\ell|M_\theta(\Psi_\ell)|>0$. An explicit choice is two sufficiently large successive angular waves $J_n(r)e^{in\vartheta}$ of opposite parity. On the true disk, the corresponding real source coefficient is a real quadrature of its nonzero conormal harmonic times $J_n(a)$. The latter is nonzero for all sufficiently large degrees and the normalized conormal directions tend to perpendicular real lines. These moments on the exterior physical disk equal the moments of any matching rival by the measured far pattern. Strict positivity of their minimum follows from independence on the two real phases and compactness of the unit circle. Each such continuous Herglotz test can, if desired, be replaced with a finite receiver quadrature while preserving this fixed strict positive margin and uniformly bounding its smooth derivatives on the guard.

Take cutoffs $\eta_\ell=\chi\Psi_\ell$ supported in $B_{R_0}$ and equal to $\Psi_\ell$ on a neighborhood of the fixed hidden mask $\bar B_h$. The dual norms on the compact set of control radii are bounded by the last explicit estimate in this section. The right hand side tends uniformly to zero as the positive maximal eigenvalue of $T$ tends to zero. Hence all sufficiently small positive choices reject every possible $\theta$ and exclude **every soft compact rival inside $\bar B_h$**, of arbitrary topology and component count. This hidden mask genuinely has $\lambda_1(B_h)<1$, and any enclosing guard also has a lower Dirichlet mode. An earlier uniqueness theorem already identifies the true disk; this example establishes that the finite receiver inequality improves on the ordinary guard index as a certificate.

If the full guard has many lower modes, known negative test directions may be debited before the same calculation. For instance let $W$ be a strictly $Q$-negative finite-dimensional space of dimension $N^<_E(k^2)-1$, supported in a region where the actual continuation is known. Compute $P_W w_\theta$ from its measured bilinear pairings and the invertible Gram on $W$, where $P_W$ is the $Q$-orthogonal projection. On $W^{\perp_Q}$ the form has exactly one negative direction and zero kernel (the full guard is nonresonant). For detail, equip $H^1_0(E)$ with the Dirichlet energy inner product. On the closed constrained subspace $W^{\perp_Q}$ the representing operator of $Q$ equals the identity minus a compact selfadjoint operator, by the compact embedding into $L^2$. Its kernel is trivial by nondegeneracy of the full nonresonant form and of $W$. It therefore has a positive spectral gap above its unique negative eigendirection. Rotate the two real quadratures to annihilate the energy-inner-product coefficient on this direction. The positive gap then bounds the Dirichlet energy norm of $w_\theta-P_Ww_\theta$. Subtract $\int(P_Ww_\theta)(\Delta+k^2)\eta$ from the moment and $Q(P_Ww_\theta)$ from $T_\theta$, and use the dual energy norm of $(\Delta+k^2)\eta$ on the positive subspace. This variation allows arbitrarily many accounted-for lower modes. Negative directions supported in buried material are disjoint from the available free-region tests and require their own control.

**What worked.** Finite source probes distinguish an interior candidate even just inside the region where the simpler measured inertia condition becomes permissive. The hidden guard itself is beyond cutoff in the actual disk example. **Limit.** The full Cauchy data on the guard must be inferred from the continuation appropriate to the candidate. These inequalities are exact-data tests and do not supply stable inward analytic continuation under measurement noise.


## 4. Absolute pressure from the two ordinary guard DtN maps on a long slab

Let $E$ be any bounded smooth guard with connected exterior and $\lambda_1(E)>k^2$. Choose a compact mask $E_0\Subset E$. Every admissible soft $K\subset E_0$ is allowed, including disconnected and trapping configurations. The following bound uses only the prescribed illumination, mask and guard geometry. The guard can be arbitrarily long. If enclosed in a slab of width $h\le\pi/k$, it passes the spectral test by the transverse one-dimensional Poincaré inequality (strict even at equality for a bounded guard, since equality would force a transverse sine independent of all tangential coordinates and such a zero-extended function cannot have bounded support). A compact mask in an open subcritical slab admits smooth bounded convex guards there.

Use the standard outgoing exterior DtN $T$ of $E$ with derivatives pointing into its exterior, and the free regular interior DtN $L$ for $\Delta+k^2$. Write $A=L-(T+T^*)/2$, $S=(T-T^*)/(2i)$, with the sesquilinear trace pairing linear in its first variable. Green's identity and Rellich give $\langle Sv,v\rangle>0$ for every nonzero boundary value: it is a positive multiple of the squared $L^2$ radiation pattern. Both operators act from $H^{1/2}(\partial E)$ to its dual. $A$ is elliptic and selfadjoint, with positive order-one principal symbol $2|\xi|$; $S$ is smooth because near-wall singular parts of the outgoing and incoming Green functions agree. Consequently some finite $c\ge0$ makes
\[
 B_c=A+cS,\qquad
 \langle B_cv,v\rangle\ge\beta\|v\|_{H^{1/2}}^2
 \quad\text{for some }\beta>0 .
\]
For a direct existence proof take a Gårding bound $\langle Av,v\rangle\ge\beta_0\|v\|_{H^{1/2}}^2-C\|v\|_{L^2}^2$. If none of the successive integer $c$ work with $\beta=\beta_0/2$, there are unit bad traces $v_c$ such that $\langle Sv_c,v_c\rangle=O(1/c)$. A weakly convergent subsequence converges in $L^2$. Its weak limit lies in $\ker S$ by positivity and continuity, hence is zero. The Gårding lower bound contradicts badness. Equivalently one can check a chosen $c$ by a lower bound on the least generalized eigenvalue of the known boundary operator. A strict generalized lower bound, not an unvalidated Galerkin truncation, supplies a computable numerical certificate.

Let $I$ be the plane illumination, $g=(\partial_\nu-T)I$ on $\partial E$, and $b=U_K|_{\partial E}$. Its zero-filled complex total field in the guard has Dirichlet energy form no smaller than the free regular lift of $b$ by positivity on $H^1_0(E)$. On the actual outer wall, flux is $Tb+g$. Its energy pairing with $b$ is real. In particular
\[
 \langle A b,b\rangle\le \Re\langle g,b\rangle,\qquad
 \langle S b,b\rangle=-\Im\langle g,b\rangle.
\]
Thus, putting $a=(1+ic)g$, one obtains the explicit conditional-free trace ellipsoid
\[
 \|b-B_c^{-1}a/2\|_{B_c}
 \ \le\ \|a\|_{B_c^{-1}}/2 .
\]
This is invariant under replacing a single plane with any entire illumination. For arbitrary aspherical $E$, the term $cS$ permits a strictly positive guard metric even when $L-\Re T$ fails to be positive.

Choose a nonnegative $C^2$ barrier $\phi$ with zero outer trace, $\phi>0$ on $E_0$, $(\Delta+k^2)\phi\le0$ in $E$. The positive first eigenfunction is always available. In a strictly subcritical slab one can also use the Dirichlet Green function with pole in any known free part of $E$, via positive truncation. Let $\beta_0(x)=-\partial_\nu\phi(x)\ge0$ on $\partial E$ and $b_0=B_c^{-1}a/2$. Complex Kato gives $\int_{\partial K}\phi|q_K|\le\int_{\partial E}\beta_0|b|$: near a soft wall the leading normal term is complex $q_K$ times distance, generating measure $|q_K|\,dS$ in $(\Delta+k^2)|U_K^0|$. It also follows by integrating the scalar real-phase inequalities over phases and dividing by their mean absolute cosine. Therefore every receiver $\Psi$ has the fully a priori bound
\[
 \left|\int_{\partial K}\Psi q_K\right|
 \le \sup_{E_0}\frac{|\Psi|}{\phi}\left[
 \int_{\partial E}\beta_0|b_0|
 +\frac{\|a\|_{B_c^{-1}}}{2}
 \sup_{|\sigma|\le1}\|\beta_0\sigma\|_{B_c^{-1}}\right].
\]
The last supremum is over measurable complex scalar phases on the known guard. For example, a certified lower bound $B_c\ge\beta_{L^2}I$ replaces it by $\|\beta_0\|_2/\sqrt{\beta_{L^2}}$. The formula controls integrated absolute pressure before testing by the receiver and needs no measured Cauchy continuation, diameter bound, or shape hypothesis on the trial material within the compact mask. The known guard-to-mask gap is necessary to bound $1/\phi$.

**What worked.** The imaginary radiation form stabilizes all dangerous finite-dimensional boundary directions. Combining its exact physical flux identity with positive interior energy provides an unconditional full-pressure estimate throughout a long thin mask. **Limit.** At a supercritical interior eigenvalue a trace bound no longer follows from minimizing the full-guard energy with fixed trace. Sections 1 and 3 use measured Cauchy information and a common real phase to pass the first cutoff.


### Closed ball constants through the first Dirichlet eigenfrequency

Write $z=kR<j_{0,1}$ in two dimensions, $z<\pi$ in three. In this paragraph $J_l,Y_l,H_l$ denote ordinary Bessel functions of integer order in dimension two and the usual spherical Bessel functions in dimension three. In degree $l$ the three DtN eigenvalues are
\[
 L_l=kJ_l'/J_l,\quad T_l=kH_l'/H_l,\quad
 B_l=\big(c-Y_l(z)/J_l(z)\big)\Im T_l .
\]
The last equality follows by the real Wronskian. All $J_l(z)>0$ in the stated interval by angular separation of the first ball Dirichlet mode. The adjacent-order Wronskian gives
\[
 \frac{Y_{l+1}}{J_{l+1}}-\frac{Y_l}{J_l}
   =-\frac{W(z)}{J_lJ_{l+1}}<0,\qquad
 W(z)=\frac{2}{\pi z}\ (n=2),\quad W(z)=z^{-2}\ (n=3).
\]
Hence $c=1+\max(0,Y_0(z)/J_0(z))$ gives positive $B_l$ at every degree. In three dimensions the ratio is $-\cot z$. For an explicit $L^2$ bound one may take $\beta=\min(1/R,B_0,B_1,B_2,B_3)$. In fact for $l\ge4$ the first alternating-series bounds on $J_l,J_{l+1}$ give
\[
 RL_l=l-zJ_{l+1}/J_l\ge l-\frac{z^2}{2l+n-z^2/2}>1 .
\]
For the last bound take $z<5/2$ in dimension two or $z<\pi$ in dimension three. Nicholson's positive integral for $|H_l|^2$ gives $\Re T_l\le0$ by monotonicity in $z$ (the extra $1/z$ factor of the spherical modulus is decreasing as well). Thus $B_l\ge 1/R$. The same derivative relation and positive series control high-order tails in the smooth $g$ on the sphere. All computations for $B$ diagonalize separately in angular order. A simple barrier is $\phi(r)=J_0(kr)-J_0(z)$, positive because the first radial mode is strictly decreasing up to its first zero and $(\Delta+k^2)\phi=-k^2J_0(z)<0$. This verifies the bound on arbitrary masks inside disks of radius $kR<j_{0,1}$ and balls of radius $kR<\pi$. [NIST Wronskians and cross-products](https://dlmf.nist.gov/10.50) [NIST ordinary and spherical recurrences](https://dlmf.nist.gov/10.51) [Nicholson's integral](https://dlmf.nist.gov/10.9.E30)

### Why a positive-source argument alone cannot control supercritical point evaluation

In two dimensions take the circle $|x|=a$ with $ka=j_{0,1}$. The uniform positive arclength measure has zero transform on the entire observation circle at this $k$. For any real-even trigonometric polynomial $P(\theta)$ of zero mean with only positive even cosine orders choose a real trigonometric density $h$ on the source circle so its Fourier transform on the observation circle is exactly $P$. Indeed each cosine of degree $2j$ is multiplied by $2\pi a\,(-1)^jJ_{2j}(ka)\ne0$. Thus the positive densities $(1+\epsilon h)dS$, for sufficiently small $\epsilon>0$, have exact radiation $\epsilon P$. Choosing $P=\sum_{j=1}^M\cos(2j\theta)$ makes its point-value to angular-$L^2$-norm ratio grow as $\sqrt M$. Every source is positive with a uniformly bounded mass after reducing $\epsilon$ further. This is a source countermodel at precisely the first possible hidden frequency. It shows that positivity and an optical $L^2$ estimate on the radiation do not by themselves yield a uniform relative point-evaluation bound beyond the first cutoff. No such density is asserted to be a physical conormal.


## 5. Signed beam disk and a single certified grazing receiver

The signed charge on $K$ can also be tested directly, avoiding the $1/\phi$ loss and the need for any prescribed gap between $K$ and $\partial E$. With $g_\Psi=(\partial_\nu-T)\Psi$, Green's identity and transpose symmetry of the outgoing exterior DtN give the bilinear identity
\[
 M_K(\Psi)=\int_{\partial K}\Psi q_K
 =\int_{\partial E}\Psi g_I-\int_{\partial E}b\,g_\Psi .
\]
Here $\Psi$ is the entire superposition of receiver test planes and $g_I$ is the analogous residual for the incident plane. Reciprocity of the outgoing map implies its real and imaginary selfadjoint parts have real kernels; $B_c$ commutes with complex conjugation. Centering the section 4 trace ellipsoid therefore gives
\[
 \left|M_K(\Psi)-\int_{\partial E}\left(\Psi g_I-\tfrac12 (B_c^{-1}a)g_\Psi\right)\right|
 \le \tfrac12\|a\|_{B_c^{-1}}\|g_\Psi\|_{B_c^{-1}},
 \qquad a=(1+ic)g_I .
\]
This holds for every $K\Subset E$, uniformly without a minimum gap. For compactly touching sets for which the usual exterior trace on the guard is unavailable, the note only claims the strict-containment version. It applies to every complex receiver with finite angular measure, and to all the slab guards in section 4.

For an explicit example in dimension three use units $k=1$. Let $R=z<\pi$ and choose real $c>\max(0,y_0(z)/j_0(z))$. All far charges are normalized by $4\pi$. For incidence $I=e^{id\cdot x}$ and a plane receiver $e^{-i\omega\cdot x}$ put $C_l=j_l/h_l^{(1)}$, $v_l=y_l/j_l$ at $z$, and $P_l=P_l(d\cdot\omega)$. From the previous disk formula its center and radius are
\[
 \frac{1-ic}{2}\sum_{l\ge0}\frac{(2l+1)P_l}{c-v_l},
 \qquad \frac{\sqrt{1+c^2}}{2}\sum_{l\ge0}\frac{2l+1}{c-v_l}.
\]
Indeed the regular incident coefficient in degree $l$ is $j_l$ times its angular plane coefficient, and the DtN residual is the same angular coefficient times $\gamma_l=-i/(z^2h_l^{(1)}(z))$. The addition theorem gives a factor $(2l+1)P_l$ in the bilinear pairings and $2l+1$ in each squared dual norm. One has $z^2|\gamma_l|^2/B_l=1/(c-v_l)$. The identity
\[
 -iC_l+\frac{(1+ic)(2C_l-1)}{2(c-v_l)}
           =\frac{1-ic}{2(c-v_l)}
\]
gives the displayed center. Since $|P_l|\le1$, its modulus plus radius yields
\[
 \frac{|M_K(\Psi)|}{4\pi}\le
 \sqrt{1+c^2}\sum_{l\ge0}\frac{2l+1}{c-v_l}
\]
for every receiver with angular density of total variation at most one. In particular the same uniform bound applies to a normalized Gaussian with any real shift of its waist. It allows all possible topologies and numbers of components of the soft material inside $B_z$.

Take $z=3$ and $c=10$. The rational check below gives a uniform upper bound $20.6$. Use a true sphere $B_7$, and a single receiver directed along $d$ with waist $p=7 e_x$ for any unit $e_x\perp d$, Gaussian parameter $\tau=200$, and normalized positive density times $e^{ip\cdot\omega}$. Its central line is tangent to the true sphere and stays at least four units from the entire competing ball. On the sphere $B_7$ the reading is
\[
 M_{B_7}/(4\pi)=-i\sum_{l\ge0}(2l+1)w_l\, C_l(7),
 \quad
 w_l=\mathbb E\big[P_l(d\cdot\omega)e^{ip\cdot\omega}\big],
\]
where the probability density is proportional to $e^{\tau d\cdot\omega}$. The shifted Funk–Hecke formula gives $w_l=i_l(s)P_l(\tau/s)/i_0(\tau)>0$ for $s=\sqrt{\tau^2-|p|^2}>0$, by positivity of the modified spherical Bessel series and of Legendre polynomials for arguments larger than one. This also follows by complexifying the standard real spherical exponential identity. Moreover
\[
 w_l\ge1-\frac{l(l+1)+|p|^2}{2\tau}.
\]
To verify this, reflection across $e_x^\perp$ makes the moment real. Use $1-P_l(t)\cos\xi\le(1-P_l(t))+(1-\cos\xi)$ and $|P_l'|\le l(l+1)/2$ on $[-1,1]$, which follows by expanding $P_l'$ into lower same-parity-shifted Legendre degrees with positive coefficients summing to $P_l'(1)$. The axial density has $\mathbb E(1-t)=1-\coth\tau+1/\tau<1/\tau$ and by rotational symmetry $\mathbb E[(e_x\cdot\omega)^2]=\mathbb E(1-t^2)/2\le\mathbb E(1-t)$. The claimed lower bound follows. Every term in $-\Im M_{B_7}$ is nonnegative, since $\Re C_l=j_l^2/(j_l^2+y_l^2)$. Retaining degrees zero through six gives $-\Im M_{B_7}/(4\pi)>23.3$. A single fixed-frequency Gaussian reading therefore distinguishes this true obstacle from all possible soft shapes confined to $B_3$. The strictly separated readings persist for outer true shapes in a sufficiently small $C^2$ neighborhood. If strict convexity persists, the waist may also be moved to the actual outer support point with normal $e_x$, keeping its line tangent. The candidate body requires no such regularity beyond the given scattering class. [Exact rational check](beam_guard_forward_check.py) [Shifted spherical Gaussian identity](soft-gaussian-shell-angle-at-a-triple.md)

The script encloses all low spherical Bessel terms with exact rational sine, cosine and alternating regular power series. At $z=3$, $y_{13}<y_{12}<-1$ implies $y_l<-1$ for all higher orders by recurrence. Their total omitted guard sum is at most the first term and a geometric tail from $(2l+1)j_l(3)\le 3^l/(2l-1)!!$. The true lower bound only drops positive terms. The numerical thresholds $20.6$ and $23.3$ have opposite one-sided inequalities and the comparisons are made using rational arithmetic. The waist width is specified through the angular parameter; this experiment uses no assumption that energy vanishes away from the central ray.



In fact the last exclusion needs no assumption on the center of the rival. The $20.6$ estimate controls the supremum of its full one-wave pattern in every direction $d$ for any $K$ inside a radius-three guard. A rigid translation multiplies the far pattern by a unit-modulus angular function, leaving this supremum unchanged. Every normalized shifted Gaussian has angular total variation one regardless of its absolute waist position. Consequently the same fixed measured reading with lower bound $23.3$ excludes every candidate of **circumradius at most three anywhere in space**. Passing from strict to closed containment follows by slightly increasing the guard radius: the bound is continuous in a neighborhood of $z=3$, by the positive finite-mode denominators and uniformly convergent high-order tail there. The strict separation consequently gives a positive extra margin in radius as well. Scaling all lengths divides the bound by $k$.

The full DtN argument of section 4 also allows $E$ to be the disjoint union of any fixed finite number of smooth bounded components with connected joint exterior, as long as the individual first Dirichlet eigenvalues exceed $k^2$. The regular interior DtN is block diagonal and the outgoing exterior DtN automatically couples all portions of the boundary. Its strictly positive radiation form and elliptic principal symbol are unchanged. Thus no weak interaction or row-sum hypothesis between separated guard pieces is required, although the actual constants depend on their arrangement.

**What worked.** The imaginary exterior flux turns the guard estimate into a signed far-field disk. One shifted receiver supplies a certified, location-independent lower bound on the circumradius of every possible generator. **Limit.** The bound supplies a minimum enclosing radius. Generators requiring a larger enclosing radius still need further information.

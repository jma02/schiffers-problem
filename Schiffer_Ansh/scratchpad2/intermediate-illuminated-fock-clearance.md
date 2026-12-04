# Possible shallow contacts on the illuminated side have bounded Fock parameters

The [monotone phase proof](fock-positive-real-nonvanishing.md) establishes that the finite exceptional set in this reduction is empty. The conclusion is uniform clearance on the whole illuminated side. Section 3 records the order-sensitive localization obtained before the sign of the universal integral was settled.

Use the fixed smooth positively curved planar soft host, prescribed direction, and \(L=B\log k/k\) of the [Fock transition theorem](fock-transition-inward-clearance.md), with an analytic neighborhood of each grazing point. Consider buried equal-data rivals at \(k_j\to\infty\). Suppose a point of rival material is reached on an inward normal of depth \(0<\rho_j\le L_j\) from a foot on the illuminated half of the wall. The feet must approach a grazing point. On a subsequence their positive Melrose–Taylor parameters
\[
                  \tau_j=k_j^{1/3}Z(s_j)
\]
converge to a **positive real zero** of the universal Fock function \(\Psi\). There are only finitely many such zeros, since \(\Psi\) is entire, \(\Psi(0)\ne0\) and \(\Psi(\tau)\sim a_0\tau\) as \(\tau\to+\infty\). Existence of a positive real zero is not assumed. The assertion allows arbitrary geometry and number of components for the smaller material. The known [fixed lit-arc estimate](inner-clearance-on-an-illuminated-analytic-arc.md) treats all feet bounded away from grazing, also for initially smooth hosts. It remains to test unbounded \(\tau_j\) with feet approaching grazing. Write \(\beta=-d\cdot\nu(s_j)>0\), comparable to \(Z(s_j)\) there. Two different local constructions control this regime.

## 1. Weak normal oscillation when \(\beta\le k^{-1/12}\)

Use the real and complex conformal chart \(X(s,t)\), arclength \(s\), inward \(t\), and gauge \(\chi=d\cdot X\) from the [transition proof](fock-transition-inward-clearance.md). Freeze \(A_0=k(\beta+k^{-1/3})\) at the foot. Replace its scaled variables by \(S=k^{1/3}(s-s_j)\), \(T=A_0t\). The equation for \(V=e^{-ik\chi}U(X)\) is
\[
 V_{TT}=-k^{2/3}A_0^{-2}V_{SS}
         -2ik^{4/3}A_0^{-2}\chi_s V_S-2ikA_0^{-1}\chi_t V_T.
\]
The coefficients are holomorphically bounded on a fixed scaled polydisk: \(A_0\ge k^{2/3}\) and \(|\chi_t|\le C(\beta+k^{-1/3})\) there. For the native demodulated conormal \(q\), all fixed-order jets \((k^{-1/3}\partial_s)^j(q/A_0)\) are bounded on a fixed real \(S\)-interval. For order zero use \(|q(s_*)|\le C k^{2/3}\) and \(|\partial_s(q/k)|\le C\). For \(j\ge1\) the sharper bound \(|\partial_s^j(q/k)|\le C_j k^{(j-1)/3}\) follows from the global derivative estimate (5.16). As \(\tau_j\to+\infty\), \(|q(s_j)|\ge c A_0\) by the leading Fock asymptotic. For example on this sequence the leading symbol is \(b_{00} k^{-1/3}\Psi(k^{1/3}Z)\sim b_{00}a_0 Z\) in \(q/k\), with \(b_{00}\ne0\) near grazing; the higher terms are \(o(\beta)\) by the expansion in Section 2 below, or by retaining a fixed finite number of profiles in (5.7), each of lower order than \(\beta\). [Domínguez, Graham and Smyshlyaev, (5.4), (5.7)–(5.8), (5.16)](https://api.newton.ac.uk/website/v0/events/preprints/NI07004#page=16)

As before the finite degree \(m\) Taylor polynomial in \(S,T\) has uniformly bounded coefficients and a residual vanishing through order \(m-2\). On any fixed multiple of the logarithmic complex box its scaled radius is \(O_B(k^{-1/12}\log k)\). The ungauged PDE residual costs \(A_0^2\le Ck^2\) and the phase costs \(k^{C_B}\), independent of \(m\). Thus the residual tends to zero faster than any chosen inverse power after fixing a sufficiently high Taylor degree. The real conormal error is \(O_m(A_0(Ck^{1/3}L)^m)\). The same two-constants and second-order complex Volterra estimates as in the transition theorem give \(|U-e^{ik\chi}P_m|\le t k^{-2}\). Along straight inward normals \(T\sim A_0\rho\) and \(S=O(k^{1/3}\rho^2)\) tend uniformly to zero. Since \(|(P_m)_T(0,0)|\ge c\), the native continuation has modulus at least \(c' A_0\rho\). This excludes these contacts.

## 2. Curved reflected transport for \(\beta\ge k^{-1/12}\)

Let \(T_0,\nu_0\) be the unit tangent and outward normal at the foot \(p\). The analytic reflected ray coordinates \(x=\gamma(y)+a r(y)\), \(r=d+2\beta(y)\nu(y)\), with \(y\) arclength, are uniformly invertible in the scaled complex coordinates
\[
 \eta=(y-s_j)/\beta,\quad \sigma=a/\beta,\quad
 \xi_1=(x-p)\cdot T_0/\beta,\quad \xi_2=(x-p)\cdot\nu_0/\beta^2 .
\]
The rescaled forward map is holomorphically bounded on a fixed polydisk, by Taylor expansion of \(\gamma\) and \(r\). Its derivative at the origin is triangular with diagonal entries one, and bounded off-diagonal term \(T_0\cdot r\). The analytic inverse function theorem on a smaller fixed polydisk is therefore uniform in the foot. The phase \(\psi=d\cdot\gamma(y)+a\) has bounded physical complex gradient \(r(y)\) on that patch. Its leading positive transport amplitude is \(a_0=(1+2\kappa(y)a/\beta(y))^{-1/2}\) with \(a_0|_\Gamma=1\). Each next amplitude \(a_m\) vanishes on the wall and is the integral over ray length \(O(\beta)\) of \(\Delta a_{m-1}\) times bounded leading-amplitude ratios and a constant. A physical derivative in either Cartesian direction costs at most \(C\beta^{-2}\) by Cauchy on nested scaled polydisks. It follows inductively for every fixed \(m\) that
\[
 |a_m|\le C_m\beta^{-3m},\qquad
 |\partial_x^\alpha a_m|\le C_{m,\alpha}\beta^{-3m-2|\alpha|}.
\]
The fixed polydisk can shrink with \(m\), since \(L/\beta^2\to0\). Integrating along a ray uses slightly nested polydisks in \((\eta,\sigma)\), where the straight integration segment stays in the larger polydisk. Transfer to the inverse coordinates preserves fixed buffer widths upon further shrinking.

For \(W_N=e^{ikd\cdot x}-e^{ik\psi}\sum_{m=0}^{N}k^{-m}a_m\) the complex PDE residual on the \(O(L)\) box is bounded by \(C_{N,B} k^{C_B}\beta^{-4}(k\beta^3)^{-N}\). The constants in the exponent do not depend on \(N\), and \(k\beta^3\ge k^{3/4}\). The residual thus achieves arbitrary fixed inverse powers. Its real wall conormal agrees with the native conormal to the same accuracy after raising \(N\). Here one needs quantitative control as the foot approaches grazing. The details are as follows.

In the expansion of \(q/k\), (5.7)–(5.8) give a finite Fock sum with error \(O(k^{-P})\) for any chosen \(P\). Reexpand each profile derivative at large positive \(\tau\) using (5.4), with any fixed truncation, including its differentiated remainders. After multiplication by the prefactor in (5.7), its \((\ell,m,j)\) term has a bounded coefficient times
\[
                 k^{-\ell-m-j} Z^{\,1-\ell-3j}.
\]
The differentiated asymptotic remainder satisfies the same bound at the first omitted \(j\). Thus at \(Z\asymp\beta\), \(0<\beta<1\), contributions of total order \(J\) are \(O_J(\beta (k\beta^3)^{-J})\). Retain all triples of total order at most \(J\) by taking the initial profile truncations large enough and \(P>J+2\). The resulting real wall conormal has a classical finite \(k^{-1}\) expansion through this order and uniform remainder \(O_J(k\beta(k\beta^3)^{-J-1}+k^{1-P})\). Its coefficient at each fixed strictly illuminated wall point equals the corresponding outgoing reflected transport coefficient by uniqueness of the classical non-glancing expansion there. This identifies coefficients on the entire punctured illuminated patch, without attributing analyticity to the individual Fock symbols. The conormal of \(W_N\) divided by \(k\,e^{ikd\cdot x}\) gives these same coefficients through order \(N+1\), since \(a_m|_\Gamma=0\) for \(m>0\). The bounds are uniform on real intervals \(|s-s_j|\le C L\), where \(Z\asymp\beta\).

To continue the conormal error to the required complex box, its native holomorphic cap is polynomial by the harmonic lift in the [transition proof](fock-transition-inward-clearance.md). The approximate cap is also polynomial with exponent independent of \(N\): each magnitude \(k^{-m}\beta^{-3m}\le k^{-3m/4}\), a complex physical derivative costs at most \(O(k+\beta^{-2})\), and the exponentials have size at most \(k^{C_B}\) because the complex phase gradients are bounded. The same two-constants and complex Volterra estimates now give an error bounded by \(t k^{-2}\) in the inward continuation. On the real inward normal,
\[
 a_0=1+\kappa(p)\rho/\beta^2+O(\rho^2/\beta^4),
 \qquad
 \sum_{m=1}^N k^{-m}|a_m|
       \le C_N(\rho/\beta^2)(k\beta^3)^{-1}.
\]
The first identity uses the exact first derivative at the wall from the illuminated-arc proof and the uniform second derivative estimate. The second uses the higher amplitudes' zero wall values. Since \(\rho/\beta^2=o(1)\), the reflected modulus exceeds one by at least \(c\rho/\beta^2\). The native error preserves strict nonvanishing. This finishes exclusion for divergent positive Fock parameters.

**Implication and limitation.** The bounded-parameter transition proof applies to every compact subset where \(\Psi\ne0\), whereas Sections 1 and 2 cover positive parameters escaping every compact set. Hence a shallow contact can approach only the finite positive real zero set of \(\Psi\). Equivalently, for any fixed neighborhoods of those zeros all sufficiently high-frequency illuminated-side contacts must have their Fock parameter inside those neighborhoods. This argument does not decide whether that finite set is empty. It applies to rival material regardless of convexity.

## 3. Width of the possible exceptional intervals

At a first material hit, in the bounded-parameter coordinate of the transition proof, one in fact has
\[
                     |\Psi(\tau)|\le C_B k^{-2/3}(1+\log k)^2 .           \tag{5}
\]
The polynomial approximation and error bound in that proof require only upper bounds on the wall jets, so remain valid at a zero of the profile. Put \(a=V_T(0,0)\), \(b=k^{1/3}\chi_t(s_j,0)=O(1)\). Since the wall trace vanishes identically, equation (4) there gives \(V_{TT}(0,0)=-2ib a\). All higher coefficients in any chosen finite approximation are uniformly bounded. Thus at the point of the straight normal
\[
        P_m(S,T)/T = a(1-ibT)+O_m(|S|+T^2).
\]
Here \(S=O(k^{1/3}\rho^2)\), \(T=O(k^{2/3}\rho)\), and the physical remainder divided by \(T\) is \(O(k^{-8/3})\). At a zero this implies \(|a|\le C_B k^{-2/3}(1+\log k)^2\). In the bounded-parameter region the first omitted term after \(b_{00}\Psi\) in (2) is \(O(k^{-2/3})\) for the scaled pressure by (5.7)–(5.8). The coefficient \(b_{00}\) is bounded away from zero. This proves (5).

For a real root \(\tau_*>0\) of multiplicity \(m_*\), (5) bounds the arclength distance between the foot and the unique local solution of \(k^{1/3}Z(s)=\tau_*\) by
\[
   C_B k^{-1/3}\big(k^{-2/3}(1+\log k)^2\big)^{1/m_*}.
\]
For a simple root the width is \(O_B((1+\log k)^2/k)\). The estimates concern all material points in the shallow collar because each such point has a first hit along its own inward normal.

**The same width holds without simplicity.** Set \(\epsilon=k^{-2/3}\), \(r=m_*\), \(\delta=|\tau-\tau_*|\). At any nearby foot with \(\delta\ge C\epsilon\) for sufficiently large fixed \(C\), the native scaled conormal \(g=V_T(\cdot,0)\) satisfies
\[
 |g(0)|\ge c\,\delta^r,\qquad
 |\partial_S^a g(0)|\le C_a\,\delta^{r-a}                           \tag{6}
\]
for any fixed finite collection of \(a\ge0\). To see this, (5.7) expresses the demodulated scaled conormal as a sum of smooth bounded geometric coefficients times \(k^{-m}\epsilon^\ell\Psi^{(\ell)}(k^{1/3}Z)\), with arbitrarily small differentiated remainders from (5.8). The sign of \(g\) is immaterial. Each scaled derivative of the argument is bounded and the coefficients have bounded scaled jets. Near the root, \(|\Psi^{(j)}|\le C_j\delta^{\max(r-j,0)}\). For the value, the nonzero \(b_{00}\Psi\) term dominates: every term with \(\ell>0\) costs \(O((\epsilon/\delta)^{\min(\ell,r)}\delta^r)\), and every other correction with \(\ell=0\) costs \(O(k^{-1}\delta^r)\). After fixing the requisite number of terms, raise \(C\) to make all corrections smaller than half the leading lower bound. The differentiated remainder can be made \(o(\delta^r)\) since \(\delta\ge C k^{-2/3}\).

Equation (4) of the transition proof then gives, for \(b\ge1\) and all finitely many Taylor coefficients needed,
\[
 |\partial_S^a\partial_T^b V(0,0)|\le
 C_{a,b}\delta^{r-a-\lfloor(b-1)/2\rfloor}.                         \tag{7}
\]
Indeed the \(b=1\) case is (6) and \(b=2\) follows from the wall identity in Section 3. In the recursion, replacing two normal derivatives by a single tangential derivative costs \(\delta^{-1}\); replacement by two tangential derivatives costs at most \(\epsilon\delta^{-2}\le C\delta^{-1}\). The bounded first-normal term cannot cost more, and derivatives falling on analytic coefficients leave a weaker bound. This proves (7) by induction on \(b\), including negative exponents on its right.

For the finite polynomial used above, (7) bounds \(|P_m(S,T)/T-g(0)|/\delta^r\) by \(C_m(|S|/\delta+|T|+T^2/\delta)\) whenever these three quantities are at most one. The norm transfer remainder divided by \(T\) can be made \(o(\delta^r)\): before fixing the polynomial degree, take its desired final inverse power larger than \(2r/3+2\), possible by Section 2 of the transition proof. On the physical normal \(|S|=O(k^{1/3}\rho^2)\), and \(T=O(k^{2/3}\rho)\). Taking \(\delta>C_B k^{-2/3}(1+\log k)^2\) with sufficiently large \(C_B\) makes the relative error smaller than the lower constant in (6). A zero is impossible there. Thus **every shallow illuminated contact is localized in a union of finitely many physical arclength intervals of width \(O_B((1+\log k)^2/k)\)**, centered at the moving values \(k^{1/3}Z(s)=\tau_*\), irrespective of the root multiplicities.

# A single positive angular receiver can agree exactly on strictly nested ellipsoids

At any one frequency and incident direction, two fixed strictly nested sound-soft ellipsoids can fool every smooth nowhere-zero full-sphere receiver, including complex weights. For each selected weight its full complex reading agrees on the two ellipsoids at arbitrarily distant common translations. Their one-wave patterns differ at every angle by a uniform positive margin. The pair is chosen before the receiver. The flux proof in §7 gives translations on every sufficiently far member of a sequence of closed radial graphs. In three dimensions, §5 gives an additional construction for a smooth window supported on an arbitrarily narrow cap, using one fixed ellipsoid and one fixed strictly convex analytic perturbation.

Fix \(n\ge2\), \(k>0\), one incident direction \(d\in S^{n-1}\), and a smooth strictly positive weight \(w\) on the sphere. There are two strictly nested, nonround, sound-soft ellipsoids \(K_i\Subset K_o\) and common translations \(a_j\), with \(|a_j|\to\infty\), for which
\[
  \int_{S^{n-1}} w(\omega) F_{K_o+a_j}(\omega,d)\,d\omega
  =\int_{S^{n-1}} w(\omega) F_{K_i+a_j}(\omega,d)\,d\omega.
\]
The full complex readings agree. The absolute difference of the two angular patterns is bounded below by a positive constant at **every** receiver direction, independent of \(j\). Both ellipsoids can have prescribed shape ratios, for instance longest to shortest semiaxis \(3:1\), with all semiaxes distinct. Their sizes, relative displacement and orientations are fixed throughout the sequence. The proof works equally for a smooth complex \(w\) without zeros. It also gives a test on the actual pattern difference of any given pair.

## 1. Translation and a test for complex equality

Let \(G=F_{K_o}-F_{K_i}\) for two fixed obstacles at this illumination and put \(A=wG\). Translation by \(a\) multiplies \(G(\omega)\) by \(e^{ik(d-\omega)\cdot a}\), by the translated exterior boundary-value problem. Write \(m=n-1\). Suppose a path \(v(t)\), \(0\le t\le1\), on the unit sphere satisfies
\[
   A(v(t)) A(-v(t))\ne0,\qquad q(t)=|A(-v(t))/A(v(t))|,
   \qquad q(0)<1<q(1).
\]
Reversing the path permits the other order. This condition gives infinitely many exact complex zeros of the translated weighted difference.

In fact, the phase \(-\omega\cdot v\) on the sphere has just its two stationary points \(v,-v\). Their Hessians in orthonormal coordinates are \(+I,-I\). The ordinary stationary-phase expansion, uniform for \(v\) on the compact sphere, gives
\[
  (kr/2\pi)^{m/2}\int A(\omega)e^{-ikr\omega\cdot v}\,d\omega
  = A(v)e^{-ikr+i\pi m/4}+A(-v)e^{ikr-i\pi m/4}+O(r^{-1}).
\]
The uniform remainder follows by rotating fixed neighborhoods of the two poles in finitely many coordinate charts and integrating by parts off those neighborhoods. Choose a continuous lift \(\beta(t)=\arg(e^{-i\pi m/2}A(-v(t))/A(v(t)))\). For an integer \(j\) and \(\theta\in[\pi-\eta,\pi+\eta]\) set
\[
     r_j(t,\theta)=\frac{2\pi j+\theta-\beta(t)}{2k}.
\]
The radii tend to infinity uniformly. Divide the displayed expansion by the nonzero first leading term, and remove the common incident factor \(e^{ikrd\cdot v}\) if present. The resulting continuous complex function on the rectangle is
\[
              1+q(t)e^{i\theta}+O(j^{-1}) .
\]
The error stays uniform because \(|A(v(t))|\) is bounded below. Choose \(0<\eta<\pi/2\) with \(q(1)\cos\eta>1\). The real part is strictly positive on \(t=0\) and strictly negative on \(t=1\). The imaginary part has strictly opposite signs on the two horizontal edges because \(\min q>0\). The same strict signs hold for every sufficiently large \(j\). The rectangle form of the intermediate value theorem (Poincaré–Miranda) gives a complex zero, producing the required \(a_j=r_jv(t_j)\).

## 2. Physical realization at every frequency

For a fixed centered smooth ellipsoid \(E\) and \(s\downarrow0\), the soft far field of \(sE\) at \(k,d\) is \(c_s(1+o(1))\) uniformly in direction. The number \(c_s\ne0\) tends to zero. To recall the normalization, let \(\gamma_{n,k}\ne0\) be the far coefficient of the outgoing point fundamental solution. For \(n\ge3\), \(c_s=-\gamma_{n,k}\operatorname{cap}(E)s^{n-2}\). On the fixed boundary \(\partial E\) the scaled single-layer equation has wave number \(ks\), right-hand side \(-e^{iksd\cdot y}\), and the total physical charge is \(s^{n-2}\) times the scaled charge. The single layer tends in \(H^{-1/2}\to H^{1/2}\) to the invertible static single layer, by its weakly singular kernel expansion on the fixed smooth boundary. The solution therefore tends to the negative equilibrium density. The far-field tests \(e^{-iks\omega\cdot y}\) tend uniformly in \(H^{1/2}\) to one.

In dimension two one can use \(c_s=-2\pi\gamma_{2,k}/\log(1/s)\). Pull back the charge including arclength, with no further scaling, and let \(J\mu=\int\mu\) as a constant trace. The single layer is
\[
   (\log(1/s)/(2\pi)+c_k)J+S_{\log}+O(s^2|\log s|)
\]
in the same trace norms. Split the charge into \(b\lambda+\eta\), with \(\lambda\) the mass-one equilibrium density and \(\int\eta=0\). The logarithmic single layer of \(\lambda\) is constant, and on mean-zero charges the layer is invertible onto the traces modulo constants, by uniqueness of the finite-energy static Dirichlet problem. Project the equation to this quotient to get \(\|\eta\|=O(s)+O(s^2|\log s|)|b|\). Testing with \(\lambda\) removes \(S_{\log}\eta\) by symmetry and gives \(b\sim-2\pi/\log(1/s)\). The same uniform far-field tests give the claimed complex monopole asymptotic.

Choose an ellipsoid \(E_o\) of largest semiaxis one and smallest \(1/3\), and a possibly differently oriented ellipsoid \(E_i\) with the same ratio. Write \(F_o=F_{RE_o}\). Choose \(R>0\) sufficiently small at this fixed \(k\) that \(F_o\) is nowhere zero. Then choose \(0<s<R/12\) sufficiently small that \(F_i=F_{sE_i}\) is nowhere zero and \(\|F_i\|_\infty<\min|F_o|/2\), taking \(E_i\) also to have largest semiaxis one. For any \(b=td\) with \(R/8\le t\le R/6\), the translated inner ellipsoid lies strictly inside the outer inball. Their difference is
\[
  G_b(\omega)=F_o(\omega)-e^{ik(d-\omega)\cdot b}F_i(\omega),
  \qquad \min|G_b|>\tfrac12\min|F_o|.
\]
At \(d\), \(G_b(d)\) is independent of \(t\). At \(-d\) its squared modulus contains the term \(-2\Re(\overline{F_o(-d)}F_i(-d)e^{2ikt})\), which is nonconstant on every interval. Since the weight is nonzero at both poles, some \(t\) in the indicated interval satisfies
\[
          |w(-d)G_b(-d)|\ne |w(d)G_b(d)| .
\]
Along a path from \(d\) to \(-d\), the endpoint ratios \(q\) are reciprocals. Section 1 applies to this fixed nested pair. The lower bound on \(|G_b|\) survives every common translation.

The same construction applies if \(w\) vanishes in some directions but has a path from \(v_0\) to \(-v_0\) on which both antipodal weights stay nonzero. Choose the endpoint with \(v_0\ne-d\) and translate the inner object slightly along \(d+v_0\). Orthogonality of \(d-v_0\) and \(d+v_0\) keeps \(G_b(v_0)\) constant while varying the relative phase at \(-v_0\). The path test follows as above. This includes some smooth windows supported away from the incident direction.

## 3. Every nonzero smooth window and every fixed real quadrature

For any given pair of obstacles with distinct angular far fields and any nonzero smooth weight, each fixed real quadrature of the complex reading agrees at infinitely many common translations. In particular the window can have arbitrarily small support strictly away from \(d\). The real analyticity of \(G\) ensures \(A(v)\ne0\) on some open set. Choose such a \(v\) with \(0<|d\cdot v|<1\). After multiplying by the incident phase and any prescribed unit quadrature factor, the real part of the leading pair in §1 is a nonzero real trigonometric polynomial in \(r\) with the two possibly present frequencies \(k(d\cdot v-1)\), \(k(d\cdot v+1)\). The coefficient contributed by \(A(v)\) is nonzero, and the two absolute frequencies differ. Its mean is zero. On the closure of the two-frequency orbit its continuous real function takes both strictly positive and strictly negative values, as follows by integrating characters against the translation-invariant mean. The orbit visits both strict-sign neighborhoods arbitrarily far out, also when the frequencies are commensurate. The decaying stationary-phase remainder preserves both signs for arbitrarily large radii. Continuity then gives arbitrarily distant zeros on this single ray. For the full complex reading the stationary-phase estimate always gives decay to zero.

**Experiment outcome.** Allowing the common position of a fixed nested pair to vary gives exact complex equality for every strictly positive smooth full-sphere weight, even with two convex analytic walls of fixed aspect ratio. For an arbitrary fixed pair the antipodal path condition in §1 is a sufficient two-real-equation test. A window whose support lies in a cap disjoint from its antipode lacks the second stationary contribution there. On such a window §3 supplies exact equality of each prescribed real quadrature and arbitrarily small complex discrepancy. Simultaneous equality of both quadratures by common translation alone would require a separate argument.

## 4. Exact complex agreement on a narrow window by deforming a convex wall

In dimension three let \(w\) be any nonzero smooth complex weight, including a nonnegative function supported in an arbitrarily narrow cap away from \(d\). Fix \(k,d\), choose \(v\ne\pm d\) with \(w(v)\ne0\), and choose a triaxial reference ellipsoid \(E\) of aspect ratio \(3:1\). For some sufficiently large fixed \(R\), and **every** sufficiently large \(T\), the ellipsoid \(RE+Tv\) admits arbitrarily close strictly larger analytic, strictly convex obstacles with exactly its complex \(w\)-reading. The complete one-wave patterns differ. Here the enclosing wall may depend on \(T\).

Work on \(E\) at frequency \(\lambda=kR\). Let \(q_e\) denote the native total exterior conormal with incident direction \(e\), using the outward material normal \(\nu\). The corrected Kirchhoff estimate for a three-dimensional smooth obstacle of positive curvature gives
\[
    \lambda^{-1}q_e(p)
    =e^{i\lambda e\cdot p}
        \big(2i\min(e\cdot\nu(p),0)+O_E(\lambda^{-1/3})\big).
\]
Indeed the conormal of the outgoing solution with Dirichlet trace \(e^{i\lambda e\cdot p}\) has principal amplitude \(i\lambda|e\cdot\nu|\). Subtracting it from the incident derivative gives the formula. We use only the three fixed incidences \(d,v,-v\). The theorem covers the triaxial ellipsoid directly. [Taylor, corrected Kirchhoff approximation, §5, equations (5.4)–(5.6)](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2018/04/diffscat.pdf#page=17)

The patch \(d\cdot\nu<0,\ v\cdot\nu>0\) is nonempty. Choose \(p_0\) in it with nonzero tangential derivative of \((d-v)\cdot p\), using the ellipsoid's bijective Gauss map. For each sufficiently large \(\lambda\), three points \(p_j=p_0+O(\lambda^{-1})\) in a wall chart can therefore be selected with \(\lambda(d-v)\cdot(p_j-p_0)=2\pi j/3\), \(j=0,1,2\). After one common nonzero scaling, the three values of \(q_dq_{-v}\) there approach three cube roots of unity. Under the same scaling the three values of \(q_dq_v\) are \(O_E(\lambda^{-1/3})\), since \(v\cdot\nu>0\). Choose \(\lambda\) large enough that even after multiplication by \(|w(-v)/w(v)|\) these errors leave the origin strictly inside the triangle, uniformly over an arbitrary unit phase multiplying the error. The reference shape and \(\lambda\) are now fixed. Replace each point evaluation by integration of the conormal products against a positive analytic bump of mass one on the wall, for instance a normalized \(\exp(-M|p-p_j|^2)\) with \(M\) sufficiently large. The strict and uniform triangle condition persists.

For a normal bump \(h\), the shape derivative of \(F(\omega,d)\) is a fixed nonzero multiple of \(\int h q_d q_{-\omega}\), by the Dirichlet shape derivative and the bilinear Green formula. Rescaling from \(E\) to \(RE\) only changes the common factor. Translate to \(Tv\) and apply §1's two-pole stationary-phase formula to \(w(\omega)F'[h]\,(\omega,d)\) for each of the three fixed bumps. Each angular amplitude is smooth. After division by the common incoming-pole factor, their exact derivatives of the weighted observation equal the three dominant \(w(v)\) rows plus the \(w(-v)\) rows multiplied by a unit phase, with an additional \(O(1/T)\) error in each row. The uniform triangle condition therefore holds for every large \(T\). The Hadamard identity used here is also detailed in the [finite-direction construction](../scratchpad/finite-far-samples-strict-nesting.md).

At any such fixed placement, the three bump derivatives positively span \(\mathbb C\) as a real space. Cancel the derivative of the constant normal speed one by a nonnegative linear combination of these bumps, giving a strictly positive real-analytic speed \(h_0\) of zero derivative. Two bump speeds \(h_1,h_2\) have real-linearly independent derivatives. In the normal graph \(t h_0+s_1 h_1+s_2 h_2\), the implicit function theorem gives an exactly constant complex reading with \(s(0)=s'(0)=0\). The graph speed remains strictly positive for small \(t\), and positive principal curvatures persist by \(C^2\) continuity for each fixed placement. These normal graphs over the triaxial ellipsoid remain nonround and analytic. For small \(t>0\) the shell between the two walls lies in a tubular layer of thickness \(O(t)\). Its first Dirichlet eigenvalue is \(\ge c/t^2\) by the one-dimensional normal Poincaré inequality with uniformly bounded normal-coordinate Jacobians. Equality of the full patterns would put the inner obstacle's nonzero total field in this shell as a Dirichlet eigenfunction at \(k^2\). The full angular discrepancy thus survives the exact scalar cancellation.

**Experiment outcome.** For every narrow smooth window, three-dimensional curved-wall asymptotics and shape variation give exact agreement of the complex reading for strictly nested convex obstacles. The construction allows each placement to have its own enclosing wall. Sections 1–2 use the same ellipsoid pair at infinitely many placements for a full positive weight.

## 5. A fixed three-dimensional convex pair for every sufficiently large translation radius

In dimension three, every nonzero smooth complex \(w\) admits a single fixed strictly nested analytic convex pair whose full complex \(w\)-readings agree at some common translation of **each** sufficiently large radius. The inner body is a triaxial ellipsoid of aspect ratio \(3:1\). The outer wall is an arbitrarily small positive analytic normal perturbation of that ellipsoid. Both walls are nonround. There is no positivity or antipodal overlap assumption on the weight.

Use the same ellipsoid \(E\), incidences and Kirchhoff estimate as in §4. Fix \(w(v)\ne0\) with \(v\ne\pm d\), and identify \(T_vS^2\) with \(\mathbb R^2\) using an orthonormal basis. On the patch \(d\cdot\nu<0,\ v\cdot\nu>0\), the projection \(p\mapsto t=\pi_{v^\perp}p\) is locally invertible. Choose three points \(p_j\) in this patch whose projected vectors \(t_j\) are affinely independent. Avoid the two normals parallel to \(d-v\), ensuring that the scalar phase \(\phi(p)=(d-v)\cdot p\) is noncritical at each point. For all large \(\lambda\), choose three marks \(p_{j\ell}=p_j+O(\lambda^{-1})\) near each \(p_j\) with \(e^{i\lambda\phi(p_{j\ell})}=\zeta^\ell\), \(\ell=0,1,2\), where \(\zeta=e^{2\pi i/3}\). The marks exist by varying \(\phi\) on a local wall arc over one period of length \(2\pi/\lambda\) in its values.

Let \(v_\lambda(y)=\exp_v(y/\lambda)\) for \(|y|\le1\). At each mark the estimate of §4 is uniform for the observation parameters in this disk. The identity \(v_\lambda(y)=v+y/\lambda+O(\lambda^{-2})\) therefore gives
\[
 \lambda^{-2}q_d(p_{j\ell})q_{-v_\lambda(y)}(p_{j\ell})
       =a_j\zeta^\ell e^{-it_j\cdot y}+o(1),
 \qquad
 \lambda^{-2}q_d(p_{j\ell})q_{v_\lambda(y)}(p_{j\ell})=o(1)
\]
uniformly for \(|y|\le1\). Here \(a_j=(2i\,d\cdot\nu(p_j))(-2i\,v\cdot\nu(p_j))\ne0\). The second incidence in the second product remains strictly in shadow on these marks. These two estimates use only the uniform undifferentiated corrected Kirchhoff bound.

Choose complex \(W_j\) solving
\[
       \sum_j W_j=0,\qquad -i\sum_j W_j(t_j\cdot y)=y_1+i y_2 .
\]
Affine independence makes this three-by-three linear system invertible. Positive real coefficients \(c_{j\ell}\) realize \(W_j=a_j\sum_\ell c_{j\ell}\zeta^\ell\), because the three cube roots positively span the plane and have zero sum. Thus the limiting sum for the first row is \(L(y)=\sum_j W_j e^{-it_j\cdot y}=y_1+i y_2+O(|y|^2)\). Fix \(0<\delta<1\) such that \(|L(y)-(y_1+i y_2)|<\delta/8\) on the circle \(|y|=\delta\).

Choose \(\lambda\) sufficiently large and then replace each point mass at \(p_{j\ell}\) by a positive mass-one real-analytic bump there as in §4. The replacement is uniform for \(|y|\le\delta\) by joint continuity of the conormal at this fixed \(\lambda\) and compactness of the parameter disk. The sum \(h\) of the bumps with the positive coefficients \(c_{j\ell}\) is strictly positive everywhere on \(\partial E\). In the Hadamard formula, divide by the common nonzero shape-derivative factor and \(\lambda^2\). The first weighted derivative row divided also by \(w(v)\) is uniformly close to \(L(y)\), since \(w(v_\lambda(y))/w(v)\to1\). The opposite-pole row is uniformly small after the same division, since \(w\) is bounded. We can make the respective errors less than \(\delta/8\).

Keep this \(\lambda,h\) fixed. Take the outer normal graph of \(\epsilon h\) above \(E\), with \(\epsilon>0\) sufficiently small, and dilate both domains by \(R=\lambda/k\). This gives a fixed strictly nested analytic convex pair at physical frequency \(k\). Its exact unweighted pattern difference \(G_\epsilon\), divided by \(\epsilon\), converges to the scaled shape derivative uniformly in all observation directions as \(\epsilon\downarrow0\). For example the pulled-back boundary integral equation gives differentiability in trace norms and its exterior observation kernel is smooth on the compact receiver sphere. The dilation multiplies all far amplitudes by the same nonzero factor. Write \(A=wG_\epsilon\). For the chosen \(\epsilon\), there is a common nonzero constant \(b\) such that on \(|y|=\delta\)
\[
  |bA(v_\lambda(y))-(y_1+i y_2)|<\delta/2,\qquad
  |bA(-v_\lambda(y))|<\delta/4 .
\]
In particular the raw angular patterns differ. For every sufficiently large real radius \(r\), apply §1's exact stationary-phase expansion at \(v_\lambda(y)\). Divide out \(e^{-ikr+i\pi m/4}\) and the nonzero common incident factor, and multiply by \(b\). The resulting continuous complex function of the disk variable \(y\), formed from the actual translated reading, equals
\[
    bA(v_\lambda(y)) + e^{2ikr-i\pi m/2}bA(-v_\lambda(y))+O(r^{-1}).
\]
On the boundary circle its distance to \(y_1+i y_2\) is less than \(\delta\) for all such \(r\), independently of the unit phase of the second term. Its boundary winding number is therefore one. It has a zero in the disk, giving the exact equality at the common translation \(r v_\lambda(y)\). The pair was fixed before \(r\) was chosen.

**Experiment outcome.** The two angular coordinates in dimension three allow a controlled winding of a single bright observation row. Suppressing the opposite row on the same wall patch yields a fixed convex pair even when the receiving window has no antipodal support. The full-sphere construction in §2 retains exact ellipsoids on both sides and applies also in the plane.

## 6. One fixed ellipsoid pair works for every smooth positive full-sphere weight

The two ellipsoids may be fixed **before** the receiving weight is chosen. They may be concentric, or have any fixed inner offset in the interval of §2. For each smooth positive full-sphere \(w\), their complex readings coincide at arbitrarily large common translations. The translations can depend on \(w\). There is a positive full-pattern gap in every angular direction, independent of the common translation. In dimension three the outer size can be fixed at \(kR=1/100\) and the inner ellipsoid taken to be a translated \(1/20\)-homothetic copy, with the explicit full-pattern lower bound of the [companion capacity estimate](nested-nonnegative-phase-receivers.md).

Here is the Fourier statement that removes the eccentricity choice. Suppose \(A\) is smooth and nowhere zero on \(S^m\), \(m\ge1\), with a global smooth real phase \(\chi\), so \(A=a e^{i\chi}\) with \(a>0\). Then the integral \(\int A(\omega)e^{-ix\cdot\omega}d\omega\) has zeros for arbitrarily large real \(x\). If \(m\ge2\), the global phase exists automatically by simple connectedness. If \(a\) is unequal at antipodes anywhere, §1 already proves the assertion.

Suppose therefore that \(a(-v)=a(v)\) everywhere. Set \(L=\Delta_{S^m}-m(m-2)/4\) and \(P(v)=LA(v)/(2A(v))\). At \(s=|x|\), the normalized sphere integral has the expansion
\[
 \begin{split}
  (s/2\pi)^{m/2}\int A(\omega)e^{-is\omega\cdot v}\,d\omega
   ={}&e^{-is+i\pi m/4} A(v)\big(1+iP(v)/s\big)\\
     &+e^{is-i\pi m/4} A(-v)\big(1-iP(-v)/s\big)+O(s^{-2}).
 \end{split}
\]
For the coefficient and its sign, stationary phase at the two nondegenerate poles gives full symbol expansions with smooth angular coefficients, uniformly with angular derivatives. After the displayed radial normalization the exact Helmholtz equation reads \(T_{ss}+T+s^{-2}LT=0\). An incoming coefficient \(e^{-is}(A+B/s)\) therefore requires \(2iB+LA=0\), and the outgoing coefficient has the opposite sign of \(i\). This gives the displayed pair. The polar-coordinate equation uses \(\Delta=\operatorname{div}\nabla\).

Write \(E(v)=(\chi(v)+\chi(-v))/2\). Since \(a\) is antipodally even and the antipodal map is an isometry,
\[
   \Im\big(P(v)+P(-v)\big)
       =\Delta E+2\nabla\log a\cdot\nabla E
       =a^{-2}\operatorname{div}(a^2\nabla E).
\]
The right side integrates to zero with weight \(a^2\). If it vanishes identically, integration against \(a^2 E\) shows that \(E\) is constant. Otherwise choose a path \(v(t)\) between points of opposite strict signs, and a continuous lift \(\beta(t)=\arg(e^{-i\pi m/2}A(-v(t))/A(v(t)))\). Set
\[
       s_j(t,\theta)
        =\tfrac12\big(2\pi j+\pi-\beta(t)+\theta/(\pi j)\big),
        \qquad -C\le\theta\le C .
\]
Divide the normalized integral by \(e^{-is_j+i\pi m/4}A(v(t))\) and multiply by \(s_j\). Since \(s_j/(\pi j)\to1\) uniformly, its value on the parameter rectangle is
\[
               i\big(P(v(t))+P(-v(t))-\theta\big)+O(j^{-1}).
\]
Take \(C>1+\max_v|\Re(P(v)+P(-v))|\). On the horizontal edges the imaginary parts have opposite strict signs and on the vertical edges the real parts have opposite strict signs. For every sufficiently large \(j\) the exact integral has a zero by Poincaré–Miranda.

When \(E\) is constant, \(e^{-iE}A(-v)=\overline{e^{-iE}A(v)}\). The correspondingly rotated Fourier integral is exactly real for every real \(x\). Along any fixed ray the two leading stationary coefficients are conjugate after this rotation, so they give a real cosine with nonzero amplitude \(2a(v)\). Choosing successive radial maxima and minima gives infinitely many exact real, and hence complex, zeros. This completes the Fourier proof.

For the ellipsoids choose the outer size and the ratio of sizes as in §2, independently of \(w\). They can in addition be chosen so that, after one fixed complex rotation and scaling, \(F_o\) lies uniformly within \(1/4\) of \(1\) and \(|F_i|<1/4\) in the same units. Thus even after any of the prescribed relative inner offsets their pattern difference lies in an open half-plane through the origin and has a smooth global phase. A positive receiving weight preserves it. In dimension three \(w\) can be any smooth nowhere-zero complex function by simple connectedness, as it can in all higher dimensions. In the stated explicit three-dimensional example the ordered-capacity estimate gives uniform nonvanishing directly for the nested pair at its fixed local origin.

**Experiment outcome.** At equal antipodal moduli the leading stationary terms alone do not yield opposite real signs on the rectangle. Their next coefficients give a weighted spherical Laplacian. Its two signs, and the exact constant-phase symmetry in its zero case, establish the universal choice of one fixed obstacle pair without excluding balanced weights.

## 7. A closed-wavefront flux proof in all dimensions, including planar phase winding

Let \(A=a z\) be smooth on \(S^m,\ m\ge1\), with smooth \(a\ge0\) and a smooth circle-valued \(z\). Suppose \(a(v)+a(-v)>0\) on the entire sphere. This includes **every smooth nowhere-zero complex amplitude**, even one with nonzero winding on \(S^1\). Then the exact entire Helmholtz field
\[
           H(x)=\int_{S^m} A(\omega)e^{-ix\cdot\omega}\,d\omega
\]
has a complex zero on each of a sequence of smooth closed radial graphs \(|x|=\pi j+O(1)\), for every sufficiently large integer \(j\). In dimension two there are at least two distinct zeros on each graph. This yields the same physical ellipsoid pair for every nowhere-zero smooth complex receiver in every dimension. For positive real receivers one can allow zeros of the weight provided \(w(v)+w(-v)>0\) everywhere, taking \(z\) to be the phase of the nonvanishing native pattern difference.

The circle-valued ratio \(z(-v)/z(v)\) has a smooth real argument \(\beta(v)\). This follows by simple connectedness when \(m\ge2\). On \(S^1\) the antipodal rotation preserves the degree of a map to the circle, so the quotient has degree zero and lifts as well. Define the smooth unit factor \(B(v)=z(v)e^{i\beta(v)/2}\) and set \(\phi(s,v)=s+\beta(v)/2-\pi m/4\). For large \(s>0\), the first stationary-phase formula gives
\[
 (s/2\pi)^{m/2}\overline{B(v)}H(sv)
       =a(v)e^{-i\phi(s,v)}+a(-v)e^{i\phi(s,v)}+O(s^{-1}).
\]
The exact normalized real part is \((a(v)+a(-v))\cos\phi+O(s^{-1})\). Its radial derivative is \(-(a(v)+a(-v))\sin\phi+O(s^{-1})\), by applying stationary phase also with the bounded smooth derivative amplitude \(-i(\omega\cdot v)A(\omega)\) and differentiating the elementary normalization. These bounds are uniform in \(v\).

Set \(s_j^0(v)=\pi j+\pi/2-\beta(v)/2+\pi m/4\). In the interval \(|s-s_j^0(v)|\le\pi/6\) the exact normalized real part has opposite signs at the endpoints. Its derivative has the same strict sign at every point of these intervals, with absolute value bounded uniformly below for all large \(j\), since \(\min(a(v)+a(-v))>0\). Its unique root \(s_j(v)=s_j^0(v)+O(j^{-1})\) is smooth by the implicit function theorem. It defines a smooth closed radial graph \(\Sigma_j\) enclosing the origin.

Write \(\rho(x)=\Re(\overline{B(x/|x|)}H(x))\) in a neighborhood of the graph, on which \(\rho=0\). The outward derivative \(\partial_\nu\rho\) has constant strict sign there and \(|\partial_\nu\rho|\ge c s_j^{-m/2}\). Indeed at its root the radial derivative of the unnormalized real part has this sign and size, and differentiating the radial graph identity gives
\[
 \nabla\rho=(\partial_s\rho)\big(v-s_j^{-1}\nabla_{S^m}s_j\big).
\]
The factor in parentheses points outward and has norm at least one. On \(\Sigma_j\) set \(b=\Im(\bar B H)\), so \(H=iB b\) there and \(|b|\le C s_j^{-m/2}\). The unit factor's phase derivative in any direction is the globally defined real one-form \(\Im(\bar B\,dB)\). Its Euclidean norm is at most \(C/s_j\) since \(B\) depends only on the angular variable.

The current \(J=\Im(\bar H\nabla H)\) has zero divergence throughout \(\mathbb R^{m+1}\), as \(H\) solves \((\Delta+1)H=0\) everywhere. Its flux through the closed graph equals zero. Expressing the current on that graph gives
\[
       J\cdot\nu=-b\,\partial_\nu\rho
                   +b^2\Im(\bar B\,\partial_\nu B).
\]
For all sufficiently large \(j\), the second term has absolute value \(<\tfrac12|b\,\partial_\nu\rho|\) wherever \(b\ne0\). If \(b\) were nowhere zero, its constant strict sign on the connected closed graph would force the flux to be strictly one-signed, a contradiction. In fact either \(b\) vanishes on the graph identically, or it takes both signs there, by the same integral. In dimension two each of the two arcs joining opposite-sign points must contain a zero. Only the entire physical current \(J\) was integrated through the enclosed region, so \(B\) needs no extension to the origin.

For the physical application take \(A=wG\), with \(G\) the fixed everywhere nonzero pattern difference from §2, and \(x=ka\) for a common translation \(a\). The incident factor does not affect the zero. Both full-sphere positive weights and full-sphere complex weights without zeros are covered for the same obstacle pair, independently of their angular variation or winding. If \(w\) is real and nonnegative with antipodal coverage, take \(a(v)=w(v)|G(v)|\) and \(z(v)=G(v)/|G(v)|\) in the Fourier lemma.

**Experiment outcome.** The divergence-free current on a closed radial graph of a rotated real quadrature gives complex zeros using only the first stationary-phase term and its radial derivative. This removes both the unequal-modulus condition and the global-phase condition from the full-sphere result. The lead agent independently checked the flux sign, the lifted antipodal phase, the normal derivative, and the use of the current inside the enclosed graph.

# A buried single-wave match needs two exterior poles across the pair

Let \(K\Subset D\) be fixed bounded connected sound-soft solids with connected exteriors in \(\mathbb R^n\), \(n\ge2\), with smooth walls. Write \(N_A(k,r)\) for the number, with algebraic multiplicity, of outgoing exterior Dirichlet resonances of \(A\) within distance \(r\) of the positive real wavenumber \(k\), on the sheet adjacent to that axis. There are \(c>0\) and \(k_0\) depending only on the pair such that equality of its complete far fields for one plane wave at \(k\ge k_0\), in any real direction, implies
\[
           N_K(k,e^{-ck})\ge1,\qquad
           N_K(k,e^{-ck})+N_D(k,e^{-ck})\ge2.                 \tag{1}
\]
In particular an isolated simple pole of the smaller obstacle can account for a high-frequency match only if the larger obstacle also has an exponentially close pole. If the outer obstacle has subexponential physical conormals, the smaller obstacle must itself contribute both poles. The outer wall can be reentrant and can have flat points of any finite order. Earlier results required one pole in the smaller exterior for arbitrary pairs and two in that exterior for a positively curved outer wall in dimensions two and three. [One-pole theorem and cutoff resolvent estimate](exponentially-close-resonances-for-nested-matches.md) · [Positive-curvature two-pole theorem](../Schiffer_Ansh/scratchpad/chord-energy-and-reentrant-walls.md)

## A zero of the continued wall beyond a real supporting plane

Assume at least one match exists, and use that one reference field for this geometric step. For each reference direction \(d_*\) choose a unit \(e\perp d_*\) and \(x_*\in\partial D\) maximizing \(e\cdot x\). In the real plane \(x_*+t d_*+v e\) the outer wall is locally the graph \(v=b(t)\), with \(b(0)=b'(0)=0\) and \(b\le0\). The reference total field for \(K\) is analytic near this graph and zero on it. Its restriction to \(v=0\) is not identically zero. This whole real line misses \(K\) by a strict supporting-plane gap, and the reference total has modulus tending to one along the line at infinity. Thus \(b(t)<0\) for all sufficiently small positive \(t\), by isolation of the zeros on \(v=0\).

Prepare the restricted reference field as a Weierstrass polynomial in \(t\), with holomorphic coefficients in \(v\), times a unit. Over the negative real \(v\) axis its distinct local roots are convergent Puiseux branches. After shrinking the interval the distinct roots do not cross, by the discriminant of the square-free polynomial over the convergent Puiseux field. The connected wall half-arc lies on one such branch. Write it \(v=-s^m, t=T(s)=a s^\ell+O(s^{\ell+1})\), \(s>0\), with \(a>0\) and \(T\) holomorphic with real Taylor coefficients. The graph takes every sufficiently small negative height on the chosen side. Its horizontal tangent gives \(0<\ell<m\) because \(v=o(t)\). These statements only require a \(C^1\) outer wall. [Convergent Puiseux parametrization](https://www.cambridge.org/core/books/abs/singular-points-of-plane-curves/puiseux-theorem/430DD12CCBE2AE3C9729C7783E3BDDC3)

Replace \(s\) by \(s\exp(-i\pi/m)\), for one sufficiently small fixed \(s>0\). The height becomes the positive real number \(s^m\), and the imaginary part of \(T\) is negative since \(\sin(\pi\ell/m)>0\). This yields a point
\[
         z=X-i\tau d_*,\qquad \tau>0,\quad
         e\cdot X=h_D(e)+s^m.                               \tag{2}
\]
Every matching field for this fixed pair vanishes at \(z\), as does its holomorphic Schwarz conjugate \(U^\#(z)=\overline{U(\bar z)}\). For each field apply the identity theorem in \(s\) to the analytic parametrization just obtained, which is a real wall arc at positive real \(s\). The entire small complex chart lies in the domain of holomorphy of the free layers on \(K\), by positive distance from \(x_*\) to \(K\). This chart can be chosen independently of the wavenumber because the fundamental solution singularities are at complex squared distance zero. The single point \(z\) need not lie on a real continuation of the wall.

For every \(w\in\bar D\), the transverse vector \(P_{d_*^\perp}(X-w)\) is nonzero, by (2). For either square root \(r_w^2=(z-w)\cdot(z-w)\),
\[
   |r_w^2|^2=(|X-w|^2+\tau^2)^2
                 -4\tau^2|P_{d_*^\perp}(X-w)|^2.
\]
Since \(2|\Im r_w|^2=|r_w^2|-|X-w|^2+\tau^2\), compactness gives \(b_z:=\max_{w\in\bar D}|\Im r_w|<\tau\). For \(d\) near \(d_*\), \(B=-\Im(d\cdot z)=\tau d\cdot d_*>b_z+\eta\) with a fixed \(\eta>0\). A finite cover of the direction sphere gives finitely many points (2) and a uniform positive gap. Using the transverse height beyond the *outer* support plane gives this strict inequality even for sources on the outer wall.

## Transferring the entire part of the layer

Use \(P=e^{ikd\cdot x}\), \(q_A=\partial_\nu U_A\) with normal into the fluid, and outgoing and incoming single layers \(S_A^\pm\). Then \(U_A=P-S_A^+q_A\). At a match the Fourier transforms of \(q_K\,dS\) and \(q_D\,dS\) agree on the real frequency sphere, by the far-field formula. Conjugation and reversal give the same assertion for the conjugate charges. Hence for the *entire* difference of the two layer kernels we have, at every complex \(z\),
\[
      (S_K^--S_K^+)\bar q_K(z)=(S_D^--S_D^+)\bar q_D(z).    \tag{3}
\]
Indeed the kernel is a dimension-dependent constant times \(k^{n-2}\int_{S^{n-1}}e^{ik\omega\cdot(z-w)}d\omega\). This integral is an entire function of \(r_w^2\) and equals \( |S^{n-2}|\int_{-1}^1e^{ikr_w u}(1-u^2)^{(n-3)/2}du\), first for real \(z-w\) and then by its power series. Its modulus is bounded by \( |S^{n-1}|e^{k|\Im r_w|}\), also at isotropic complex displacements \(r_w^2=0\). On the **inner** wall the positive-real outgoing square root stays in a compact sector about the positive axis and away from zero, by taking the chart sufficiently small. The fixed-order outgoing Hankel bound there is \(C(1+k)^M e^{k b_z}\). [Outgoing Hankel expansion](https://dlmf.nist.gov/10.17.E5)

At the selected zero evaluate \(aU+\bar a U^\#\) for every \(|a|=1\). Equations (2) and (3) give
\[
  aP(z)+\bar a P^{-1}(z)
    =2S_K^+\Re(aq_K)(z)+\bar a(S_D^--S_D^+)\bar q_D(z).
\]
The left side has modulus at least \(e^{kB}-e^{-kB}\). The preceding bounds on the two *different* kernels therefore yield, for all sufficiently large matching \(k\),
\[
    \min_{|a|=1}\|\Re(aq_K)\|_{L^2(\partial K)}
                    +\|q_D\|_{L^2(\partial D)}\ \ge e^{\delta k},  \tag{4}
\]
with a uniform \(\delta>0\) after absorbing polynomial factors. The uncombined identity \(P(z)=S_K^+q_K(z)\) also gives \(\|q_K\|_2\ge e^{\delta k}\), reducing \(\delta\) if needed. At finite \(k>0\) the corresponding bound before absorbing factors is \((e^{kB}-e^{-kB})\le 2\|\Phi_k^+(z-\cdot)\|_{L^2(\partial K)}\min_a\|\Re(aq_K)\|_2+\|(\Phi_k^--\Phi_k^+)(z-\cdot)\|_{L^2(\partial D)}\|q_D\|_2\), with the same unit-modulus minimum. All kernels in this inequality have the continuations specified above.

## Counting the poles

For either fixed wall, a plane-wave conormal larger than \(e^{\epsilon k}\) forces a pole within \(e^{-c_1 k}\) of \(k\). Briefly, the scattered solution with the incident wave cut off near the wall is an outgoing cutoff resolvent applied to a polynomially bounded compact source. The boundary estimate on a fixed collar bounds its conormal by a polynomial times its local \(L^2\) norm. The pole-free semiclassical maximum principle in an exponentially small disk bounds this cutoff resolvent by \(e^{\epsilon k/2}\) if \(c_1\) is sufficiently small. The detailed proof handles the physical sheet near every positive energy. This implication uses smooth walls. [Cutoff resolvent argument](exponentially-close-resonances-for-nested-matches.md) · [Lafontaine, Spence and Wunsch](https://arxiv.org/abs/1903.12172)

Apply this first to \(K\). If \(\|q_D\|_2>e^{\delta k/4}\), apply it to \(D\) also. In the remaining case every inner quadrature has conormal norm at least \(e^{3\delta k/4}\) for sufficiently large \(k\), by (4). Choose a fixed smooth real cutoff \(\zeta=1\) on a neighborhood of \(\bar D\), supported in a larger ball. For \(w_1=\zeta\Re U_K, w_2=\zeta\Im U_K\), local Dirichlet boundary estimates near \(K\) give
\[
    \|a_1w_1+a_2w_2\|_2\ge e^{2\delta k/3}|a|,
       \qquad a\in\mathbb R^2.
\]
The same lower bound holds for complex coefficients because the two fields are real. On the transition of \(\zeta\) the field equals \(U_D=P-S_D^+q_D\). The transition has positive distance from \(D\), so the kernel and its first derivatives there are polynomially bounded for large real \(k\). Thus the semiclassical residuals of \(w_i\) are bounded by \(C(1+k)^M(1+\|q_D\|_2)\le e^{\delta k/3}\). Orthonormalizing with the inverse square root of the real Gram matrix gives two compactly supported exterior Dirichlet quasimodes at energy one, with residual at most \(C e^{-\delta k/3}\). Stefanov's multiplicity theorem gives two resonances counted algebraically within \(e^{-c_2k}\) of \(k\), taking \(c_2\) smaller to absorb polynomial losses and the conversion from semiclassical energy to wavenumber. Taking the minimum of the exponents proves (1). [Stefanov, Theorem 3](https://www.math.purdue.edu/~stefanop/publications/cap.pdf)

## A measured backscatter condition when the smaller exterior has only one pole

Fix the real incidence \(d\). In the usual physical normalization \(U^s(r\omega)\sim r^{-(n-1)/2}e^{ikr}f_k(\omega)\), there are constants \(c_3,\epsilon,M>0\) such that every sufficiently large match obeys
\[
     N_K(k,e^{-c_3 k})\ge2\quad\text{or}\quad
     \int_{|\omega+d|<M/k}|f_k(\omega)|^2\,d\omega\ge\epsilon.       \tag{5}
\]
The second alternative forces a positive amount of the actual scattering cross section into a shrinking cap about exact backscatter. The constants in this section may depend on \(d\).

First take a fixed, sufficiently distant annulus and place the transition of an incident-wave spatial cutoff there. With both cutoffs supported in this annulus, the real-axis exterior Dirichlet resolvent has norm \(O(k^{-1})\), even under trapping. The commutator source from the incident plane has norm \(O(k)\), so on a smaller annulus the true total has \(L^2\) norm \(O(1)\) and gradient norm \(O(k)\), the latter by the local energy estimate. Use a still smaller annulus for the transition of the quasimode cutoff above. Its two real residuals are now polynomially bounded independently of \(q_D\). Thus for every fixed \(\gamma>0\), the condition \(\min_{|a|=1}\|\Re(aq_K)\|_2>e^{\gamma k}\) gives two \(K\) poles within \(e^{-c_\gamma k}\), by the preceding Gram and quasimode proof. The distant-annulus estimate also gives \(\|f_k\|_\infty\le C k^{(n-1)/2}\). Indeed a free cutoff of the scattered field to the far exterior has a compact commutator source of \(L^1\) norm \(O(k)\) there, and the physical free far-field factor is \(C_nk^{(n-3)/2}\). The optical theorem then gives \(\|f_k\|_2^2\le C_n k^{-(n-1)/2}|f_k(d)|\le C\). Equivalently, the normalized unitary scattering matrix \(I+B\) has \(\int|B(\omega,d)|^2\,d\omega=-2\Re B(d,d)\), where \(B(\cdot,d)\) is a constant of modulus \(C_n k^{(n-1)/2}\) times \(f_k\). [Cardoso and Vodev, all dimensions, Corollary 1.3, equation (1.12)](https://www.esi.ac.at/preprints/esi1044.pdf#page=5) · [Bony and Petkov, large-annulus estimate and scattering representation (1.1)](https://ems.press/content/serial-article-files/33494?nt=1)

Choose the point (2) with \(d_*=d\). It lies on a complex wall graph
\[
                     z(y)=y+t(y)d,\qquad y\in Y\subset d^\perp,
\]
over an open set of *real* transverse coordinates, with \(\Im t<0\). To verify this in all dimensions, use that a smooth hypersurface of dimension \(n-1\) in the zero set of a nonzero real analytic germ is real analytic. Apply this to a nontrivial real quadrature of the reference field near \(x_*\). Write the wall as the analytic graph \(v=b(t,y')\) over the physical tangent plane, where \(y'\perp e,d\) and the coordinates are centered at \(x_*\). In the original slice its continuation satisfies \(b(T(s),0)=-s^m\), so \(b_t(T(s),0)\ne0\) for every sufficiently small nonzero complex \(s\). The complex implicit function theorem expresses \(t\) as a holomorphic function of \(v,y'\) near the rotated point (2). Vanishing of every matching field on the physical graph continues first to its complex chart and then to this graph. Shrink \(Y\) to a ball with compact closure so that both \(B(y)=-\Im t(y)>0\) and the positive gap between \(B(y)\) and the inner outgoing layer exponent hold uniformly. [Malgrange, Chapter VI, Proposition 3.11 and Example 3.11.2](https://mathweb.tifr.res.in/Documents/Publications/Studies/SM_03-Ideals-of-Differentiable-Functions.pdf#page=106)

In (3) write the entire correction as \(H_{g_k}(z)=\int e^{ik\omega\cdot z}g_k(\omega)\,d\omega\). The free far-field formula gives \(g_k(\omega)=C_n' k^{(n-1)/2}\overline{f_k(-\omega)}\) with a fixed nonzero complex constant. In particular \(\|g_k\|_2\le C k^{(n-1)/2}\). Choose \(\gamma>0\) smaller than half the uniform inner layer gap. If the first alternative of (5) fails with \(c_3=c_\gamma\), there is \(|a|=1\) with \(\|\Re(aq_K)\|_2\le e^{\gamma k}\). Dividing the two-phase identity by \(\bar a P(z(y))\) gives
\[
     \frac{H_{g_k}(z(y))}{P(z(y))}
                  = a/\bar a+O(e^{-\gamma'k})\qquad(y\in Y)
\]
for some \(\gamma'>0\). The constant on the right is independent of \(y\) and has modulus one.

Average against a fixed real smooth compactly supported function \(\beta\) of integral one in \(Y\). The resulting angular test is
\[
  A_k(\omega)=\int\beta(y)e^{ik\phi_\omega(y)}dy,\qquad
  \phi_\omega(y)=P_{d^\perp}\omega\cdot y+(\omega\cdot d-1)t(y).
\]
It satisfies \(|A_k(\omega)|\le C_N(1+k|\omega-d|)^{-N}\) for every integer \(N\ge0\). Away from \(d\) use \(\Im\phi_\omega=(1-\omega\cdot d)B(y)\). Near \(d\) differentiate in the real unit direction of \(P_{d^\perp}\omega\). The derivative is \(|P_{d^\perp}\omega|+O(|\omega-d|^2)\), bounded away from zero by a constant times \(|\omega-d|\). All derivatives of its reciprocal of any fixed order are \(O(|\omega-d|^{-1})\), since the higher derivatives of the phase are \(O(|\omega-d|^2)\). Repeated integration by parts is valid for this complex phase and its exponential has modulus at most one. Combine that bound with the uniform integral bound.

Put \(p=n-1\). The \(L^2\) norm of \(A_k\) is at most \(Ck^{-p/2}\), and its norm on \(|\omega-d|\ge M/k\) is at most \(o_{M\to\infty}(1)k^{-p/2}\), uniformly for large \(k\), by integrating the preceding decay with \(2N>p\). Since \(\|g_k\|_2\le Ck^{p/2}\), choose \(M\) so the outside contribution to \(\int A_kg_k\) has modulus below \(1/4\). The full integral has modulus tending to one. Cauchy–Schwarz on the cap gives \(\|{\bf1}_{|\omega-d|<M/k}g_k\|_2\ge c k^{p/2}\). Substituting its physical far-field expression proves (5).

## A source circle can reproduce an impact interval outside its projection

The localization over the open set \(Y\) raises a support question. Can a compactly supported source reproduce the required phase on a whole interval of transverse real positions beyond its projection, to exponential accuracy, with one reciprocal pole and bounded physical cross section? The following planar calculation gives an affirmative answer for source models. It identifies a place where the ordinary local Dirichlet condition would have to supply more information.

Fix a source circle of radius \(R>0\), \(d=(1,0)\), and an interval \(I=(L,H)\) with \(L>R\). Write \(z(y)=(t(y),y)\), with \(y\) in a compact subinterval \(Y\Subset I\), \(|t(y)|\le C\) and \(-\Im t(y)\ge\tau_0>0\). Use angular measure \(d\theta/(2\pi)\) in this construction. At a prescribed large \(k\), let \(I_k\) consist of the consecutive positive integers between \(kL\) and \(kH\), dropping the last one if necessary so \(N=|I_k|\) is even. Define
\[
  h(\theta)=\sum_{m\in I_k} e^{-im\theta},\qquad
  Jv(\theta)=\overline{v(\theta+\pi)},\qquad
  u=h+Jh .
\]
The two summands have disjoint Fourier orders, \(\|u\|_2^2=2N\), \(Ju=u\), and \(u(0)=N\). If \(P_u\) is orthogonal projection onto \(u\), then \(S=1-2P_u\) is unitary and reciprocal, \(JSJ=S^*\). Its time-reversed smooth column \(g=J(S-1)\delta_0\) is exactly \(-u\). It has \(\|g\|_2=\sqrt{2N}=O(k^{1/2})\), the physical bounded-cross-section scale in dimension two. The meromorphic family
\[
  S(\lambda)=1+\left(\frac{\lambda-k-i\varepsilon}{\lambda-k+i\varepsilon}-1\right)P_u
\]
realizes this value at \(k\), is unitary and reciprocal for positive real \(\lambda\), and has exactly one simple pole. Its width \(\varepsilon\) can be arbitrarily small. The model and its finite channel subspace are selected at the prescribed \(k\).

For \(\omega(\theta)=(\cos\theta,\sin\theta)\), set \(W(\theta)=\exp(ik[(\cos\theta-1)t(y)+y\sin\theta])\). Uniformly for \(y\in Y\),
\[
   \frac{H_g(z(y))}{P(z(y))}
      =-\int W(\theta)(h(\theta)+Jh(\theta))\,\frac{d\theta}{2\pi}
      =-1+O(e^{-c k}).                                           \tag{6}
\]
Here are details of the exponential error. The Fourier coefficient \(\widehat W(m)\) is an integral with phase \(k[(\cos\theta-1)t(y)+y\sin\theta]-m\theta\). For \(m\notin I_k\), the distance from \(m/k\) to \(y\) is uniformly positive. Away from a fixed small arc about zero, the imaginary part of the unshifted phase divided by \(k\) is bounded below by a positive constant from \(-\Im t\ge\tau_0\). Near zero the real part of the derivative of the phase divided by \(k\) is \(y-m/k+O(|\theta|)\). Shift the periodic contour to \(\theta+i\sigma\,\operatorname{sgn}(y-m/k)\) with small fixed \(\sigma>0\). On the small arc the imaginary part gains at least \(\sigma |y-m/k|/2-O(\sigma^2)\). On its complement positivity persists for \(|m|\le C_1k\) by taking \(\sigma\) small. For \(|m|>C_1k\), with \(C_1\) large enough, the \(-m\theta\) term gives exponential decay in \(|m|\). Thus \(\sum_{m\notin I_k}|\widehat W(m)|=O(e^{-ck})\). The sum over all orders is \(W(0)=1\). This proves the estimate for the \(h\) integral, while every order in the \(Jh\) integral is among the discarded ones.

Every angular column of \(S-1\) is the far pattern of a single-layer charge on the actual circle \(|x|=R\). The charge-to-pattern multiplier in order \(m\) is a nonzero normalization times \(i^{-|m|}J_{|m|}(kR)\). All occurring orders satisfy \(|m|>kR\), below the first positive Bessel zero as a function of argument. Divide the finite coefficients by these multipliers. On the fixed band \(|m|/k\in[L+O(k^{-1}),H+O(k^{-1})]\) the inverse Bessel factors grow exponentially in \(k\), with an exponential upper bound as well by the uniform evanescent asymptotics. [Bessel zeros](https://dlmf.nist.gov/10.21) · [Large-order Bessel asymptotics](https://dlmf.nist.gov/10.19.E3)

Thus even exponentially accurate recovery of a constant on the open impact interval, with sources supported on a circle strictly to one side of its projection, is compatible with the outgoing kernel, unitarity and reciprocity. The missing physical requirement in this construction is that those charges be the conormals of the total fields of an ordinary sound-soft obstacle. Applying the distant-annulus bound to errors on a tube near its closest pass to the actual material would require an additional local resolvent estimate. For the compact source model the large evanescent charges compensate exponential leakage into precisely those high angular orders. An exterior with two nearby poles can still meet (1) and (5), and a pair with one nearby pole from each exterior and the indicated concentration in backscatter can also pass the tests. The all-frequency uniqueness question remains open.

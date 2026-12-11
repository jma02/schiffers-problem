# A single incident exponential cannot survive an unequal pair of characteristic orders

Write \(\lambda=k^2/4>0\). Let \(G\) be the continued Goursat solution of
\[
                         G_{ZY}=-\lambda G
\]
with characteristic traces \(u(Z)=G(Z,0)\), \(h(Y)=G(0,Y)\), and \(G(0,0)=g_0\). Suppose each trace continues along a prescribed compact access to the logarithmic cover of the exterior of a disk in its own variable. Use determinations after those accesses, with constants allowed to depend on any fixed bounded interval of unwrapped arguments. Suppose
\[
 |u(Z)|\le C\exp(C\sqrt{|Z|}),\qquad
 h(Y)=a e^{\sigma Y}+b(Y),\qquad
 |b(Y)|\le C\exp(C |Y|^\gamma),\qquad
 a\sigma\ne0,\quad 0<\gamma<1 .                                       \tag{1}
\]
**There is no zero track on these determinations with**
\[
        Y(v)\sim c v,\qquad Z(v)\sim d v^m,\qquad
                    cd\ne0,\quad m\ge2,                               \tag{2}
\]
where \(Y,Z\) have convergent Laurent expansions at infinity and \(G(Z(v),Y(v))=0\) continues on the corresponding lifted sectors. The axes may have been translated before defining \(G\). A track here is a continued identity on the joint access, with independent horizontal and vertical histories defining the Goursat solution. It suffices to have such an identity on a final sector and its continuations through bounded turns. The conclusion also holds with \(Z,Y\) exchanged.

The argument extracts a Laplace transform from the growing part of the regular Bessel kernel. The exact differential equation for its coefficients allows the extraction even when \(|Z|/|Y|^3\) is large.

## 1. The transform

The explicit solution is
\[
\begin{split}
 G(Z,Y)={}&g_0 J(Z,Y)+\int_0^Y h'(w)J(Z,Y-w)\,dw\\
          &+\int_0^Z u'(z)J(Z-z,Y)\,dz,\qquad
 J(Z,Y)=\sum_{j\ge0}\frac{(-\lambda ZY)^j}{(j!)^2}.
\end{split}                                                            \tag{3}
\]
This follows from the traces and the mixed equation by differentiation. Paths use the chosen continuations. The derivatives of the traces and of \(b\) obey the corresponding growth estimates by Cauchy's formula on slightly larger sectors. In particular the function
\[
 {\cal H}(\zeta)=g_0+
          \int_0^\infty e^{-\zeta w}h'(w)\,dw+
          \int_0^\infty e^{\lambda z/\zeta}u'(z)\,dz                      \tag{4}
\]
is holomorphic on the log cover of sufficiently large \(|\zeta|\). Each integral starts on its given access and continues on an outgoing ray for which the real part of its exponent is at most minus a fixed positive fraction of the absolute value. The angular choices match the final rays of the two tracks as specified below. They continue by rotation of the terminal rays and connecting arcs, since the integrals over distant arcs in common decay sectors tend to zero. Uniformly on every fixed log sector,
\[
                         |{\cal H}(\zeta)|\le C e^{C|\zeta|}.             \tag{5}
\]
The initial finite contours cost at most this much. For the last integral use \(C\sqrt{|z|}-c|z|/|\zeta|\le C_1|\zeta|-c|z|/(2|\zeta|)\).

The germ (4) cannot vanish identically. In fact the integrals of \(b'\) and \(u'\) continue holomorphically to the log cover of all \(\zeta\ne0\) by the same rotation argument and (1). The exponential in \(h'\) gives \(a\sigma/(\zeta-\sigma)\), by integration on any admissible access and terminal ray for large \(|\zeta|\). This has a genuine pole.

## 2. An exponentially small angular average

Choose a final ray in \(v\) on which the leading term of \(-\lambda ZY\) is positive real. Choose
\[
       R=2\sqrt{-\lambda ZY},\qquad s=R/(2Y)
\]
so \(R\) is asymptotically positive there. We have \(-\lambda/s=R/(2Z)\). Put \(x=\log s\). Along the ray, with \(r=|s|\) and \(K=|R|\),
\[
                  K\asymp r^{(m+1)/(m-1)},\qquad r=o(K).               \tag{6}
\]
At each large ray point \(x_*\) take a small complex \(x\)-disk of fixed radius about it. These are valid coordinates by the convergent Laurent expansions, since \(d\log s/d\log v\to(m-1)/2\). Shrink the fixed radius so \(|R|\asymp K\), \(|s|\asymp r\), \(|\arg R|<1/10\) throughout the disk, where \(r,K\) refer to its center. The branches are consistent on successive disks.

In (3) use
\[
       J(Z,Y)=\frac1{2\pi i}\oint \exp(\zeta Y-\lambda Z/\zeta)\,
                                                   \frac{d\zeta}{\zeta}.
\]
The same circle \(\zeta=s e^{i\theta}\) can be used in all three terms. With \(A(x)={\cal H}(e^x)\), the zero identity implies, for a sufficiently small fixed \(\theta_0>0\),
\[
        \sqrt{\frac{R}{2\pi}}\int_{-\theta_0}^{\theta_0}
               e^{-R(1-\cos\theta)} A(x+i\theta)\,d\theta
                         =O(e^{-cK}).                                 \tag{7}
\]
Indeed the unshifted exponential is \(e^{R\cos\theta}\). In the integrals up to \(Y,Z\) take fixed compact accesses, bounded angular adjustments at fixed radii, and straight terminal rays to these points. In the indicated angular window extend the terminal rays beyond \(Y,Z\) to infinity. At multiples \(t\ge1\) of either endpoint, the extra exponential has real log at most \(-c_1 Kt\) since \(sY=-\lambda Z/s=R/2\). The costs of \(h'\) and \(u'\) are respectively \(O(1+|Y|t)\) and \(O(1+\sqrt{|Z|t})\) on the log scale, both absorbable by (6). This defines the determinations used in (4).

For the omitted angles \(\theta_0\le|\theta|\le\pi\), the normalized compact-access integrands are exponentially small, costing \(O(r)\) in log modulus beyond \(-\Re R(1-\cos\theta)\). On a terminal segment the normalized exponents interpolate linearly between their values at its formal starting point 0 and at \(Y\) or \(Z\). At the actual endpoint the exponent is \(R e^{\mp i\theta}/2-R\), with real part at most \(-c_2 K\). The two trace bounds again cost \(o(K)\), including the polynomial factors from lengths. This proves (7).

## 3. A polynomial in the inverse radius

Keep the \(x\)-disk and shrink its radius by a fixed fraction for derivative estimates. Use an independent variable \(\tau\) and \(N=\lfloor r\rfloor\). Define holomorphic coefficients \(a_j(x)\) by
\[
 \frac{A(x+2i\arcsin(u/2))}{\sqrt{1-u^2/4}}
      =\sum_{l\ge0} g_l(x)u^l,\qquad
 a_j(x)=(2j-1)!!\, g_{2j}(x),\qquad a_0=A,
\]
and put
\[
                       F(x,\tau)=\sum_{j=0}^{N-1} a_j(x)(\tau/K)^j .
\]
For any fixed bounded \(\tau\)-disk, \(F=O(e^{Cr})\). Indeed (5) and Cauchy's inequality give \(|a_j|+|\partial_x^2 a_j|\le e^{Cr}(C(1+j))^j\), and \(N/K\to0\).

Set \(\tau_0(x)=K/R(x)\). Formula (7) gives
\[
              |F(x,\tau_0(x))|\le e^{-c_3 r\log(K/r)}.                 \tag{8}
\]
To see this, use \(u=2\sin(\theta/2)\) in (7). The exponent becomes \(-Ru^2/2\). Expand through degree \(2N-1\) on the resulting small symmetric interval, with remainder bounded by \(e^{Cr}(C|u|)^{2N}\) by choosing \(\theta_0\) sufficiently small. Gaussian integration bounds its normalized integral by \(e^{Cr}(CN/K)^N\). The finite polynomial may be integrated on the entire line at cost \(O(e^{-cK})\) on the tails, since \(N=o(K)\). Odd terms disappear and the even Gaussian moments are \((2j-1)!! R^{-j}\). This proves (8).

The coefficients satisfy the exact recurrence
\[
                   2(j+1)a_{j+1}
                  =\big((j+1/2)^2-\partial_x^2\big)a_j .              \tag{9}
\]
For instance set \(H(u)=A(x+2i\arcsin(u/2))\) and \(D(u)=\sqrt{1-u^2/4}\). The identity \(\partial_\theta^2 A(x+i\theta)=-\partial_x^2 A(x+i\theta)\) gives \(\partial_u(D\partial_u H)=-\partial_x^2(H/D)\). For \(g=H/D\), the left side is \((1-u^2/4)g''-3u g'/4-g/4\). Comparing the \(u^{2j}\) coefficients gives (9). In particular, uniformly on every fixed bounded \(\tau\)-disk,
\[
 \tau^2 F_{\tau\tau}+(2\tau-2K)F_\tau+(1/4-\partial_x^2)F
                         =O(e^{-c_4 r\log(K/r)}).                     \tag{10}
\]
Only the last coefficient remains, so this follows from the same coefficient bounds. The bound allows \(\tau=0\).

## 4. Propagating the small trace to \(\tau=0\)

Write \(V(x,t)=F(x,t+\tau_0(x))\). The function \(\tau_0\) and its first two derivatives are bounded uniformly on a slightly smaller fixed disk. Equations (8) and (10) give a trace bound \(E=e^{-c_5 r\log(K/r)}\) at \(t=0\) and
\[
 2K V_t=\big((t+\tau_0)^2-(\tau_0')^2\big)V_{tt}
      +(2(t+\tau_0)+\tau_0'')V_t+2\tau_0' V_{xt}
         -V_{xx}+V/4+O(E).
\]
Integrate from 0 to \(t\) on a straight segment. The first two terms combine into endpoint terms of \(((t+\tau_0)^2-(\tau_0')^2)V_t+\tau_0'' V\). The mixed term gives \(2\tau_0'[V_x(x,t)-V_x(x,0)]\).

Take \(N+1\) concentric \(x\)-disks of radii \(d+j d/N\), \(0\le j\le N\), with \(2d\) still inside the available disk. Let \(M_j(T)\) be the supremum of \(|V|\) over the \(j\)-th disk and \(|t|\le T\). Choose a fixed \(T_*>1+\sup|\tau_0|\). All estimates use \(T\le T_*+1\) on slightly enlarged fixed \(\tau\)-disks. Cauchy estimates for the endpoint terms and the \(V_{xx}\) integral give
\[
 M_j(T)\le C E+
          \frac{CN}{K} M_{j+1}(T+1/N)
             +\frac{CN^2}{K}\int_0^T M_{j+1}(u)\,du .                  \tag{11}
\]
Only one derivative costs \(N\) in the endpoint terms. This integration is needed when \(r^2/K\) is large.

Iterate (11) starting at \(T_*\). On nonnegative functions a translation \(T\mapsto T+1/N\) applied after the integration operator dominates the reverse order. Thus the \(j\)-fold power of the positive operator on the right applied to 1 is at most
\[
      (CN/K)^j
        \sum_{l=0}^j {j\choose l}
                   \frac{(N(T_*+1))^l}{l!}
          \le (2CN/K)^j e^{N(T_*+1)} .
\]
All arguments stay below \(T_*+1\). The accumulated source terms are bounded by \(CE e^{O(N)}\). The final remainder is bounded by \((2CN/K)^N e^{O(N)+Cr}\). Consequently
\[
            |{\cal H}(e^{x_*})|
                  =|F(x_*,0)|\le M_0(T_*)\le e^{-c_6 r\log r},         \tag{12}
\]
using (6). The same estimate holds on a smaller fixed \(x\)-disk about \(x_*\), including all sufficiently large points of a fixed sector of \(\zeta\), since the track has a convergent Laurent expansion.

By (5) this bound propagates to every fixed bounded interval of logarithmic arguments. Indeed \(A(x)\) has log modulus \(O(r)\) from above on any fixed chain of disks in the \(x\)-plane starting at \(x_*\). Applying the three-circle theorem on successively overlapping disks of fixed radii propagates the upper bound \(-c r\log r\) with a smaller positive constant, since only finitely many steps are needed. Thus \({\cal H}\) is bounded in a sector of opening greater than \(\pi\) at infinity, with decay at least \(e^{-c|\zeta|}\) on a boundary ray. The half-plane Jensen argument of [the two-track theorem](two-pole-track-rigidity.md) forces \({\cal H}=0\). This contradicts its pole from Section 1 and proves the assertion.

## 5. Consequence for a vertical trace of exponential type

Retain the zero identity (2) and the hypotheses on \(u\), but replace the expansion of \(h\) in (1) by \(|h(Y)|\le C e^{C|Y|}\) on every fixed bounded interval of unwrapped angles. Assume for convenience that the initial vertical access is the positive ray from 0 in the translated coordinate. Then
\[
                       H(\zeta)=\int_0^\infty e^{-\zeta y}h(y)\,dy
\]
continues holomorphically along every path avoiding zero.

Indeed the estimates (5) through (12), including the extension of the terminal rays in (7), use only this exponential bound on \(h\) and the corresponding Cauchy bound on \(h'\). They give the identity \({\cal H}=0\) for the determinations in (4). Turn the terminal vertical ray back along the finite angular adjustment from the initial positive direction, co-rotating \(\zeta\) in the opposite direction at sufficiently large modulus. The terminal horizontal ray can also be turned to maintain its decay, continuing \(u'\) on its logarithmic exterior. This recovers the original vertical path on the positive ray. Integration by parts now gives
\[
                 \zeta H(\zeta)=-\int_0^\infty e^{\lambda z/\zeta}u'(z)\,dz .
\]
The right side continues on the log cover of \(\zeta\ne0\) by the sublinear growth of \(u'\). The same reasoning applies if the chosen vertical access is a compact path followed by a positive ray, interpreting \(H\) on that contour.

**Limit.** The strict inequality of orders in (2) makes \(K/r\to\infty\) and \(r\to\infty\). Equal poles require a [different comparison](equal-track-laplace-test.md). A single entire plane has order one on both edges and does not satisfy (1).

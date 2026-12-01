# What two transverse contacts require along the intervening wall arcs

Consider two planar analytic Jordan obstacles crossing transversely at exactly two points \(P,Q\). Suppose their far fields agree for one prescribed traveling plane and \(k>0\). Each of the two discrepancy lenses carries the native total \(U\) of the obstacle outside which the lens lies. This total vanishes on its two boundary arcs. The two native totals have identical jets at either contact, by equality on the common exterior and analytic extension across their respective analytic walls. Every nonzero real projection of \(U\) has finite order there. A real linear dependence would continue to infinity and contradict the prescribed traveling plane. The following identities use the two contacts together and have no hypothesis on the spectral index of \(k^2\). The single-lens identities also apply to any such two-arc component when there are other contacts elsewhere. [Contact orders and nodal counts on the two lenses](../../Schiffer_Ansh/scratchpad/planar-lenses.md)

## Exact transport of a corner coefficient across the lens

Let \(f:\mathbb H\to L\) be an orientation-preserving Riemann map onto one lens, with \(f(0)=P,\ f(\infty)=Q\). Write \(z=f(e^{s+it})\), with \(-\infty<s<\infty,\ 0<t<\pi\), and define the complex average

\[
 G(s)=\int_0^\pi U(f(e^{s+it}))
                \left|\frac{d}{d(s+it)} f(e^{s+it})\right|^2 \sin t\,dt .
\]

At each end use the upper-half-plane parameter \(\eta_P=f^{-1}(z)\), \(\eta_Q=-1/f^{-1}(z)\); in either case that end corresponds to \(\eta_j=0\). If the physical opening is \(\pi\beta_j\), \(0<\beta_j<1\), and the physical field has order \(n_j\) at the corner, put \(N_j=\beta_j n_j\). This is a positive integer. In the respective end coordinates the leading term is

\[
 U=C_j|\eta_j|^{N_j}\sin(N_j\arg\eta_j)+o(|\eta_j|^{N_j}),
 \qquad C_j\in\mathbb C\setminus\{0\}.
\]

Indeed the leading homogeneous harmonic of the physical field is a complex multiple of a real angular sine, since it vanishes on either tangent ray. Its vanishing on the other ray gives \(N_j\in\mathbb N\). The leading term of the conformal map at the corner is \(z-z_j=a_j e^{i\gamma_j}\eta_j^{\beta_j}(1+o(1))\) with \(a_j>0\), where the physical sector runs counterclockwise from \(\gamma_j\). These expansions admit the first differentiated asymptotics up to both analytic flanks. Thus \(C_j=a_j^{n_j}c_j\), where \(c_j\) is the physical angular sine coefficient in that oriented sector. [Lehman, conformal mapping at an analytic corner](https://msp.org/pjm/1957/7-3/pjm-v7-n3-p12-p.pdf)

The first two weighted moments are

\[
 M_P:=\int_{\mathbb R}e^{-s}G(s)\,ds,\qquad
 M_Q:=\int_{\mathbb R}e^{s}G(s)\,ds,\qquad
 M_j=\frac{\pi}{k^2}
 \begin{cases}C_j,&N_j=1,\\0,&N_j>1.\end{cases}                  \tag{1}
\]

More generally, for \(1\le h\le N_j\) set \(H_{j,h}=-\Im(\eta_j^{-h})\). Then

\[
          k^2\int_L U H_{j,h}\,dx
          =\begin{cases}
               0,&h<N_j,\\
               \pi h C_j,&h=N_j .
            \end{cases}                                             \tag{2}
\]

To prove this, use Green's identity against the harmonic \(H_{j,h}\). Both traces vanish on the open sides. Excise small parameter half-disks at both ends. At the opposite end \(H_{j,h}\) decays to zero to order \(h\) and its boundary term tends to zero. At the named end \(H_{j,h}=r^{-h}\sin(h\theta)\). The flux is conformally invariant. With outward normal \(-\partial_r\) on the excision, \(\int(U\partial_\nu H-H\partial_\nu U)\) tends to zero for \(h<N_j\). At \(h=N_j\) it tends to \(2h C_j\int_0^\pi\sin^2(h\theta)\,d\theta=\pi h C_j\). All the volume integrals converge absolutely, since \(|U H|\) is bounded at the singular end. For \(h=1\) the two positive weights are \(e^{-s}\sin t\) and \(e^s\sin t\). This proves (1) with its signs.

Here are two tests on a complete oscillation of the physical field between the contacts.

* If one of the \(N_j\) exceeds one, or if both leading physical coefficients lie on one real line in \(\mathbb C\), there is a nonzero real projection \(g\) of \(G\) which either vanishes on **every** section or has at least two sign changes as \(s\) increases. Choose the projection perpendicular to both moments in (1). If a continuous nonzero \(g\) has constant sign it cannot be orthogonal to \(e^{-s}\). If it changes sign just once at \(s_0\), choosing \(s_0\) in a separating interval of zeros if necessary, then \(g(s)(e^s-e^{2s_0}e^{-s})\) has one sign and a nonzero integral. This contradicts the two moment identities. When \(N_P,N_Q>1\) this applies to every projection.
* If \(N_P=N_Q=1\) and the coefficients are real-linearly independent, then
  \[
  2\int_{s<t}\sinh(t-s)\,\Im(\overline{G(s)}G(t))\,ds\,dt
     =\frac{\pi^2}{k^4}\Im(\overline{C_P}C_Q).                    \tag{3}
  \]
  This follows by expanding \(\Im(\overline{M_P}M_Q)\) and exchanging the order on \(t<s\), justified by absolute integrability in (1). Orient the strip in both lenses from \(P\) to \(Q\). Their physical discrepancy sectors at either end are opposite. Rotating the starting tangent by \(\pi\) multiplies the common degree-\(n_j\) angular coefficient by \((-1)^{n_j}\). The positive conformal factors leave its sign unaffected. Hence the signs of (3) on the two lenses differ by the factor \((-1)^{n_P+n_Q}\). A translation of either strip coordinate scales its two moments inversely and leaves (3) invariant.

Equations (1)–(3) give volume tests for proposed arcs using the native fields in the two lenses and the measured phases of the leading corner coefficients. The sign changes concern the *section averages*. They need not create three distinct nodal domains; a projection can even be odd across the middle of all the sections. The identities do not exclude a pair that realizes the required oscillation.

## Where a pointwise conformal reflection of both phases breaks down

One might try to propagate the two conormals around the contacts by composing the Schwarz reflections in their analytic wall arcs. There is already an obstruction on a single complete arc, even if the reflected field is permitted an arbitrary real amplitude factor. Parametrize the wall analytically by arclength, \(z=\gamma(s)\), with oriented left normal \(i\gamma'(s)\), signed curvature \(\kappa\), and complex conormal \(q=\partial_{i\gamma'}U\). Define the real quantity \(W=\Im(\bar q q')\). In the conformal collar \(z=\gamma(s+it)\), write \(u(s,t)=U(\gamma(s+it))\). Reflection interchanges \(t\) and \(-t\). The exact phase discrepancy is

\[
 \Im\big(\overline{u(s,t)}u(s,-t)\big)
    =-\frac{k^2}{45}\,[\kappa' W-\kappa W'](s)\,t^7+O(t^9).      \tag{4}
\]

For verification put \(V=k^2|\gamma'(s+it)|^2=\sum V_j(s)t^j\) and \(u=\sum u_j(s)t^j\). The pulled-back equation is \(u_{ss}+u_{tt}+Vu=0\), with \(u_0=u_2=0,\ u_1=q\) and \(V_1=-2k^2\kappa\). Its recursion gives

\[
 u_3=-(q''+V_0 q)/6,\quad u_4=-V_1q/12,\quad
 u_6=-(u_4''+V_0u_4+V_1u_3+V_3q)/30 .
\]

The left side of (4) is twice the imaginary part of the conjugate odd part of \(u\) times its even part. The term of order five is zero. The order-seven coefficient is \(2\Im(\bar q u_6+\bar u_3u_4)=(V_1'W-V_1W')/90\), which gives (4).

If the two physical field values before and after reflection are collinear throughout an open collar patch, real analyticity makes \(\kappa'W-\kappa W'=0\) along the connected analytic wall. The function \(W\) cannot vanish identically on an arc. A nonzero \(q\) there would have constant phase on a subarc, yielding zero Cauchy data for one nontrivial real projection and contradicting its independence at infinity. Hence either the wall is straight or \(\kappa=CW\) throughout the arc for a single nonzero real constant. Analytic continuation of this relation joins both contacts.

At a transverse contact rotate the phases to have distinct physical orders \(n<m\). The two scalar conormals start as \(a s^{n-1}\) and \(b s^{m-1}\) for nonzero real \(a,b\) in local arclength. Thus \(W\) has **exact** order \(n+m-3\), with leading coefficient \(ab(m-n)\). Pointwise projective reflection on a curved wall consequently forces its curvature to have that same exact order at **each** of the two contacts. With opening \(p\pi/q_0\) in lowest terms, both \(n,m\) are multiples of \(q_0\), giving \(n+m-3\ge3q_0-3\). An even denominator makes this order odd and forces an inflection. A convex analytic wall through such a contact cannot carry the proposed reflection of the two physical phases.

A physical control already comes from any planar soft disk at any frequency. Orient its arclength with origin at the forward axis. The incident wave and disk are mirror-symmetric about that axis, so \(q(s)=q(-s)\) and \(W(s)\) is odd. Constant nonzero curvature would force \(W\) to be constant, hence identically zero, contradicting the independence just proved. Thus pointwise projective Schwarz reflection fails on every open arc of this genuine closed zero wall. Ordinary Helmholtz continuation across the circle instead contains a nonlocal integral. This is why an arbitrary pair of exact zero arcs need not obey (4) with zero left side. Unconditional one-plane uniqueness, including for a strictly buried wall, remains unresolved. [Exact reflection across a soft circle](../../Schiffer_Ansh/scratchpad/two-circles-reflection.md)

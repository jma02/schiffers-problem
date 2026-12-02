# A uniform one-wave list bound at every planar obstacle size

Fix one incident plane wave and a wavenumber \(k>0\). Suppose the true planar sound-soft obstacle fits in a closed disk of radius \(R\). Write \(A=\max(1,kR)\). Every obstacle producing the same full complex far field lies in the concentric disk of radius
\[
                   5\cdot 10^{12}A^4/k.
\]
The number \(L\) of matching obstacles satisfies \(\log_2 L\le C A^8\) with an absolute constant \(C\). Both statements are uniform over the position, direction of incidence, number of solid components, shape and wall regularity constants. We take bounded obstacles with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls, as in the finite-list theorem. The constants here are conservative. The smaller-size results give a singleton for \(kR\le2.17\), a list of at most two through 2.30, and much smaller explicit rival enclosures through the second disk threshold. [One-wave list theorem](../../finite_list_short.tex) · [Singleton](187-sliver-radius.md) · [Two candidates](186-list-two.md) · [Earlier second-threshold bound](185-resonant-enclosure.md)

The difficulty is that arbitrarily thin passages can sustain large interior fields. Our estimate uses a real field which vanishes on an artificial circle. The few sign domains that can carry large pressure constrain the sign changes of its normal derivative there. The remaining sign domains contribute only a controlled error. This avoids needing a uniform bound on the pressure stored inside the obstacle's enclosing disk.

## A forced field with zero wall and circle traces

Scale to \(k=1\) and center the native disk at zero. Write the physical total field, for \(r>A\), as
\[
 U=p+\sum_{n\in\mathbb Z} b_n H_{|n|}^{(1)}(r)e^{in\theta},\qquad
 S^2=\sum_n |b_n|^2 .
\]
Here \(p\) is the unit incident plane. Its regular radial coefficients \(a_n\) have absolute value one. Use normalized angular measure \(d\theta/(2\pi)\) for Fourier coefficients and ordinary planar area for volume norms. In the formulas below \(J_n,H_n\) with a nonnegative index denote \(J_n,H_n^{(1)}\).

Set \(c=64A,\ M=\lceil c^2\rceil,\ N=16M,\ m=4N\). On the annulus \(2A\le r\le c\) define the following comparison field:
\[
 V=p+\sum_{|n|\le N} b_n H_{|n|}(r)e^{in\theta}
   +\sum_{|n|>N} b_n H_{|n|}(c)\frac{J_{|n|}(r)}{J_{|n|}(c)}e^{in\theta}.
\]
It agrees with \(U\) on the circle \(r=c\). All denominators are positive by the alternating series estimate below. In particular \(c\) may be a resonance of a low angular order. Each individual obstacle has a smooth trace on this circle, and the high-order regular series and its derivatives converge up to the circle. Choose a radial cutoff \(\chi\) equal to zero through \(2A\), equal to one beyond \(3A\), and equal to \(10t^3-15t^4+6t^5\) between them, with \(t=(r-2A)/A\). Then
\[
 w=U-\chi V,\quad (-\Delta-1)w=g=(\Delta\chi)V+2\chi'\partial_rV .
\]
In the disk fluid \(w\) has zero Dirichlet values on both the native wall and the reporting circle. The forcing is supported in \(2A\le r\le3A\). Let \(q=\partial_r w|_{r=c}\) and denote its Fourier coefficients by \(q_n\). The Wronskian on the circle gives
\[
 q_n=0\ (|n|\le N),\qquad
 b_n=\frac{\pi c}{2i}\,J_{|n|}(c)q_n\ (|n|>N).                 \tag{1}
\]
The parameter \(S\) is finite for each individual obstacle by exterior regularity. A bound uniform in the obstacle will follow at the end. [Wronskian](https://dlmf.nist.gov/10.5.E3)

## Which sign domains can carry a large normal derivative?

Apply this argument separately to \(v=\Re w,\Im w\), with the corresponding real forcing \(h\). On a connected sign domain \(D\), let \(v_D\) equal \(v\) there and zero elsewhere. Its extension belongs to \(H^1_0(B_c)\). Indeed positive superlevel truncations on that one component have compact support in the disk fluid, and converge to the sign restriction in \(H^1\). Testing the equation gives
\[
 \int |\nabla v_D|^2=\int_D |v|^2+\int_D h v.
\]
Call the domain active when \(\|v\|_{L^2(D)}>\|h\|_{L^2(D)}\). The zero extensions from any finite collection of active domains have disjoint supports and span a space of Rayleigh quotient at most two. The disk lies inside the Dirichlet square of side \(2c\), whose count through two is at most \((2\sqrt2 c/\pi)^2<c^2\). Thus there are at most \(M\) active domains. The other domains together have squared pressure integral at most \(\|h\|_2^2\).

Their total **absolute** normal flux on the reporting circle is bounded as well. On one component write \(f=|v_D|\) and let \(s\) be its sign before taking the absolute value. The compactly supported distribution
\[
              \mu_D=\mathbf1_D(|v|+s h)+\Delta f
\]
is a positive measure on the plane. To see this, test the weak equation by \(s\zeta\,\mathbf1_D\min(f/\eta,1)\) for a nonnegative smooth \(\zeta\). The derivative of the truncation contributes a nonnegative integral. Passing to \(\eta\downarrow0\) gives the asserted distributional inequality, including across the native wall. Testing with a function equal to one on \(\overline{B_c}\) bounds the total measure by \(\int_D(|v|+|h|)\). On every open circle arc where \(\partial_r v\ne0\), a one-sided neighborhood has a fixed sign, belongs to one component, and integration by parts identifies its boundary measure as \(|\partial_r v|\,ds\). Thus the angular measure \(\nu\) contributed by all inactive domains, using \(d\theta/(2\pi)\), has total variation bounded by
\[
  \|\nu\|_{\rm TV}\le
  \frac{1}{2\pi c}\sum_{D\,\mathrm{inactive}}\int_D(|v|+|h|)
  \le \frac{1}{\sqrt\pi}\|h\|_2\le E,\qquad E=\|g\|_2.          \tag{2}
\]
This proof allows irregular interiors of nodal boundaries.

## Planar order turns sign changes into Fourier bounds

Write the remaining real signed normal trace as \(\mu\), so the full real trace is \(\mu+\nu\). Its active arcs have at most \(2M\) cyclic sign changes, even after skipping all inactive arcs. To check this, select \(2l\) cyclically alternating active terminals. Terminals in a common sign domain form a block. Distinct blocks cannot interlace because paths in two disjoint connected planar domains would have to cross. Join successive terminals of each block by noncrossing diagonals, omitting the closing edge. If there are \(b\) blocks the resulting forest cuts the disk into \(1+2l-b\) faces. Every face has an even positive number of original boundary edges. These edges flip sign around the face, whereas each diagonal preserves it, and a face made entirely of diagonals would be a cycle. Hence \(2l\ge 2(1+2l-b)\), giving \(l\le b-1\) for \(l\ge2\); the two-terminal case is immediate. By (1) both real traces have zero moments for \(|j|\le N\), since the complex coefficients vanish for both signs of \(j\). In particular \(|\widehat\mu(j)|\le E\) there. [Noncrossing partition argument of Hur, Johnson and Martin](https://doi.org/10.19086/da.2102) · [Earlier single-eigenfunction sign and moment lemma](../../Schiffer_Ansh/scratchpad/planar-sign-changes-and-angular-leakage.md)

For completeness let \(p_0\le2M\) be the even number of switches and \(P(z)=\prod_{j=1}^{p_0}(z-z_j)\) the monic polynomial with roots at their positions. Positions can be taken in zero gaps separating consecutive runs. The trace is analytic at the reporting circle because it solves the homogeneous Helmholtz equation there with zero Dirichlet values on an analytic circle. Nonzero trace arcs therefore have finitely many endpoints, unless the trace is identically zero. Up to a common phase, \(z^{-p_0/2}P(z)\) has the sign of \(\mu\) on the unit circle. Thus \(\int|P|\,d|\mu|\le2^{p_0}E\). This includes the one-sign case with \(P=1\). For \(n>N\), divide \(z^n=P Q+T\), \(\deg T<p_0\). The coefficients of \(Q\) are complete homogeneous symmetric polynomials of the unit roots. Expanding \(1/P\) at infinity gives \(\|Q\|_{\ell^1}\le\binom{n}{p_0}\le2^n\), and \(\|T\|_{\ell^1}\le1+2^{n+p_0}\). Integrating this division identity and adding back the inactive measure bounds either signed moment. Combining the two real phases and using reality for the opposite Fourier orders gives
\[
                         |q_{\pm n}|\le 2^{2M+n+4}E\quad(n>N).  \tag{3}
\]

## Closing the estimate across the free collar

Here are elementary large-order bounds with their dependence on the radius retained. For \(0<x\le c\), \(n\ge N\), put \(d_n(x)=(x/2)^n/n!\). The alternating series gives \(3d_n/4\le J_n\le d_n\), also at order \(n-1\) with its own leading term, and \(|J'_n(x)|\le2nd_n(x)/x\). Nicholson's integral gives \(|H_{n-1}(x)|\le |H_n(x)|\) and radial decrease. The adjacent-order Wronskian and \(J_{n-1}/J_n\ge3n/(2x)\) then give \(|H_n(x)J_n(x)|\le2/n\). [Bessel series](https://dlmf.nist.gov/10.2.E2) · [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [Recurrences](https://dlmf.nist.gov/10.6)

Consequently with \(2A\le r\le3A\), \(\rho=r/c\le3/64\),
\[
 |H_n(c)J_n(r)|\le3\rho^n/n,\qquad
 |H_n(c)J_n'(r)|\le6\rho^n/r.
\]
By (1) the high-order part of \(V\) has coefficients \((\pi c/(2i))q_nH_{|n|}(c)J_{|n|}(r)\). The cutoff has \(|\chi'|\le2/A,\ |\Delta\chi|\le7/A^2\). The contribution of a single high mode to \(|g|\) is bounded by \(66 c A^{-2}\rho^{|n|}|q_n|\). The square root of the area of the collar is less than \(6A\). Summing (3) for both signs therefore gives
\[
 \|g_{>N}\|_2\le 2^{20}2^{2M}\sum_{n>N}(3/32)^n E < E/2
\]
whenever \(E>0\). In this notation \(g_{>N}\) denotes the contribution from the high scattered orders; the whole incident plane is included in the low part. This is the absorption step: the unknown forcing on the right comes back multiplied by a number strictly below one.

For the low part put \(T=|H_N(2A)|\le3(N/A)^N/N\). All its Hankel moduli are at most \(T\), and the first radial derivatives are bounded by \((1+N/(2A))T\) by the adjacent-order recurrence (use \(H'_0=-H_1\) at zero order). Cauchy–Schwarz on the coefficients gives
\[
 \|g_{\rm low}\|_2\le6A\left[
 \frac7{A^2}(1+2\sqrt N TS)+\frac4A\left(1+2\sqrt N(1+N/(2A))TS\right)\right]
 \le 2^{10}N^2(N/A)^N(1+S).
\]
Together the estimates show \(E\le2^{11}N^2(N/A)^N(1+S)\). Inserting this in (1) and (3), for either signed order \(n>N\) in absolute value we obtain
\[
 |b_{\pm n}|\le D\frac{c^n}{n!}(1+S),\qquad
 D=2^{16}cN^2 2^{2M}(N/A)^N .                                    \tag{4}
\]
Uniformity of (4) is compatible with large interior pressure. No estimate of an active component's internal mass was used.

## Flux conservation bounds the outgoing wave and the list

At \(t=m+1\), \(Dc^t/t!<1/8\). Indeed \(t!\ge(t/e)^t\), \(c/N\le1/1024\), and \(N/A=64N/c\). Thus
\[
 D c^t/t!\le 2^{16}cN^2[128(c/N)^3]^N <1/8 .
\]
For \(n\ge t\) the ratio of successive scalar majorants in (4) is \(c/(n+1)\). With the Hankel factors \(|H_n(r)|\) included it is at most \(c/(n+1)+2c/r<1/2\) for \(r\ge2t\), by the order recurrence. Hence the absolute tail past \(m\), summing both signs, is at most \(1+S\) in coefficient space and at most \((1+S)|H_t(r)|\) in field space. For a unit traveling plane the incoming and outgoing coefficients of the total wave are \(a_n/2\) and \(a_n/2+b_n\). Flux conservation and the Dirichlet wall give
\[
 S^2=-\Re\sum_n\bar a_n b_n\le\sqrt{2m+1}S+1+S,qquad
                        S\le\sqrt{2m+1}+2 .
\]
The incident flux cancels term by term, and the cross sum converges absolutely by (4). The bound for the field follows:
\[
 |U(r,\theta)-p(r,\theta)|\le 4(m+1)|H_{m+1}(r)|
                           \le4(m+1)/\sqrt r\qquad(r\ge2(m+1)).
\]
The last inequality follows from Nicholson's bound \(|H_t(r)|^2\le 2/(\pi\sqrt{r^2-t^2})\) for \(r>t\); its integral proof is in the [second-threshold note, after (3)](185-resonant-enclosure.md). For \(r\ge64(m+1)^2\) the scattered modulus is at most \(1/2\). An outermost point of a rival at such a radius would have zero native pressure by approach along its exterior radial ray, contradicting \(|p|=1\). Since \(64(m+1)^2\le5\cdot10^{12}A^4\), the claimed enclosure follows. The same nonvanishing region confines every bounded nonzero chamber. A square of side twice the guard radius has \(O(A^8)\) modes through one. The comparison tree requires three modes per step, proving \(\log_2 L=O(A^8)\).

The new conclusion is a size-only bound on the length of the entire one-wave list at every planar size, with unrestricted rivals. The estimate still permits many candidates. Neither the positive normal-flux bound for discarded domains nor the planar sign count excludes one surviving chamber, which is the missing step for unrestricted uniqueness. The noncrossing argument uses the topology of the plane. [Earlier near-threshold obstruction in higher dimensions](../../Schiffer_Ansh/scratchpad/sharp-second-threshold-superdirectivity.md)

## A finite menu for the second illumination

Fix the true size bound in advance. Let \(G=64(m+1)^2\), \(T=\lfloor 2G/3\rfloor^2\), and \(H=\lfloor T/3\rfloor\). The first list has at most \(2^H\) members. For any distinct pair on the list, their bounded discrepancy region lies in \(B_G\), since the outside of \(B_G\) is connected and avoids both. Every incident direction at which the pair agrees yields a Dirichlet eigenfunction at one on that fixed region. For different directions their complex restrictions are linearly independent: any zero linear combination extends by unique continuation to the whole connected exterior of one candidate; the scattered part decays but a sum of distinct traveling planes has strictly positive mean square along a generic ray unless all coefficients vanish. The discrepancy's multiplicity is at most the enclosing square's count \(T\), by zero extension. Thus at most \(T\binom{2^H}{2}\) second directions fail to separate the first list, uniformly over its attainable patterns. Any menu containing one more distinct direction can be fixed in advance, even in a prescribed open angular interval. Once the first pattern is known, some member of that menu separates its list with a single further measurement. This is an existence and cardinality result for exact data.

## Compactness on any fixed exterior collar

The large reporting radius above simplifies the polynomial dependence on \(A\). For each fixed native radius \(a=kR\), a sharper form of the same proof controls the exterior field arbitrarily close to that disk. Fix \(b>a\) and choose \(a<r_0<r_1<c'<b\). Carry out the construction on \(B_{c'}\) with a cutoff between \(r_0\) and \(r_1\). Take \(M'\ge\max(1,\lceil(c')^2\rceil)\). In the division argument keep \(\binom n{p_0}\le(1+n)^{2M'}\) for the quotient coefficient sum. Then for any \(N'\ge2M'\) large enough to use the Bessel series, the vanishing low moments yield
\[
  |q_{\pm n}|\le C(M')(1+n)^{2M'}\|g\|_2 \qquad (n>N').
\]
The constant is independent of \(N'\). Since \(r_1/c'<1\), choose \(N'\) so the sum of the high forcing bounds, a geometric tail times this fixed polynomial, is smaller than \(\|g\|_2/2\). The finitely many low terms are uniformly bounded by the already established bound on \(S\). It follows that \(|b_{\pm n}|\le C(1+n)^{2M'}(c'/2)^n/n!\) for high orders. On any fixed annulus starting at \(b\) this yields uniform estimates on all derivatives of the scattered field: the large-order outgoing radial factors cost \(O((n-1)!(2/b)^n)\) before polynomial derivative factors, leaving the summable ratio \(c'/b<1\). Constants may depend on \(a,b\) and derivative order. Thus each family has compact closure in local \(C^s\) off the closed native disk for every finite \(s\). This also applies at enclosing-disk resonances. [Fixed-argument large-order asymptotics](https://dlmf.nist.gov/10.19.i) · [Application on a straight polygon edge](188-polygon-edge-gap.md)

The [standard-library bound calculator](191-all-size-planar-list.py) evaluates the displayed radius and an integer upper bound for the tree depth at any positive input \(kR\). It verifies the arithmetic estimates used in the proof. The [translated-disk check](188-rim-lift-check.py) also tests the low-mode cancellation, Wronskian and cutoff forcing numerically on a disk of scaled radius four. The mathematical bound follows from the proof above.

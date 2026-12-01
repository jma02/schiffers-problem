# Finite moments of the two native wall charges at one receiver

Suppose a fixed traveling plane at wavenumber \(k>0\) gives the same complete complex far field for two strictly nested sound-soft solids \(K\Subset D^\circ\) with one-sided \(C^2\) walls and connected exteriors. Enclose \(D\) in a ball of radius \(R\), with coordinates centered at the ball center. Write \(q_i=\partial_{\nu_i}U_i\) for the physical derivative pointing out of each solid. Fix **any one** unit receiver direction \(e\), including the incident direction. Choose a positive integer \(m\) such that

\[
 m(m+n)>2(kR)^2,\qquad \beta=1-\frac{2(kR)^2}{m(m+n)}.
\]

There is an explicit finite family of complex polynomials \(p_j\) of degree at most \(m\), depending only on the ball, \(k\) and \(e\), with the following property. For any real pair \(a=(a_1,a_2)\), write \(q_{i,a}=a_1\Re q_i+a_2\Im q_i\) and \(u_a=a_1\Re U_K+a_2\Im U_K\). Then

\[
\begin{split}
 \sum_j\left|\int_{\partial D}p_j(x)e^{-ike\cdot x}q_{D,a}(x)\,dS
             -\int_{\partial K}p_j(x)e^{-ike\cdot x}q_{K,a}(x)\,dS\right|^2
 \ \ge\ \beta\,\|u_a\|_{L^2(D^\circ\setminus K)}^2 .                \tag{1}
\end{split}
\]

The real two-column matrix measured by these moments has rank two. At any fixed positive minimum distance of the unknown \(K\) from the known outer wall, its least singular value has a positive lower bound from the outer candidate and the prescribed wave alone. The usual far-field source difference has zero Fourier transform on the entire real frequency sphere. The extra moments in (1) are spatially weighted integrals of the two *native* charges for that same wave. Knowledge of the far-field column alone supplies their tangential Fourier combinations, and leaves their transverse combinations undetermined. No derivative of the physical solution with respect to incidence or frequency enters (1).

## Derivation and a uniform gap for a buried filling

Put \(C=D^\circ\setminus K\). The inner total equals the outer total in the exterior of \(D\), is regular across \(\partial D\), and vanishes on both shell walls. Extend \(u_a|_C\) by zero, calling the extension \(v\). With \(L=-\Delta-k^2\), Green's formula gives

\[
 \mu_a=Lv=q_{D,a}\,dS_{\partial D}-q_{K,a}\,dS_{\partial K},\qquad
 \|\nabla v\|_2^2=k^2\|v\|_2^2 .                                    \tag{2}
\]

In particular \(v\in H^1_0(B_R)\). Each nonzero \(a\) has \(v\ne0\) by unique continuation from any shell ball to the connected inner native exterior. At infinity its nonzero real incident standing wave cannot equal a decaying scattered quadrature.

On the enclosing ball consider the polynomial operator

\[
 A=-\operatorname{div}[(R^2 I-xx^t)\nabla]
   =-R^2\Delta+(x\cdot\nabla)^2+n\,x\cdot\nabla .
\]

It is symmetric on polynomials since \((R^2I-xx^t)\nu=0\) on the sphere. It preserves all degree filtrations. On degree \(l\) modulo smaller degree it is \(l(l+n)I\). Hence on the orthogonal complement of the lower degrees within degree at most \(l\) it equals \(l(l+n)I\). Polynomials are dense in \(L^2(B_R)\). For \(f\in H^1(B_R)\), integration by parts against each orthonormal polynomial eigenfunction and nonnegativity of the form after subtracting any finite orthogonal partial sum give

\[
 m(m+n)\|f-\Pi_{<m}f\|_2^2
 \le\int_{B_R}(R^2|\nabla f|^2-|x\cdot\nabla f|^2)
 \le R^2\|\nabla f\|_2^2 .                                          \tag{3}
\]

Use \(f=e^{-ike\cdot x}v\). Since \(v\) is real, (2) gives \(\|\nabla f\|_2^2=2k^2\|v\|_2^2\). Thus its squared projection onto the degrees below \(m\) is at least \(\beta\|v\|_2^2\). Choose a real orthonormal basis \(b_j\) of those polynomials. Solve for polynomial \(p_j\) by

\[
 (-\Delta+2ik e\cdot\nabla)p_j=b_j .
\]

For the top homogeneous term of each current residual, take a polynomial antiderivative along \(e\), divided by \(2ik\). Subtracting its image leaves a residual of strictly smaller degree because its Laplacian has that smaller degree. Iteration gives \(\deg p_j\le m\). By (2), pairing \(\mu_a\) bilinearly with \(p_j e^{-ike\cdot x}\) gives exactly \(\int b_j f\). A compact cutoff outside both supports justifies the distributional pairing. Summing squared moduli proves (1) with \(\binom{n+m-1}{n}\) tests. Equivalently, a finite part of the full Fourier Taylor jet at the one real wavevector \(ke\) detects both native source quadratures.

For the uniform lower bound fix a collar disjoint from every permitted \(K\). On any open outer wall patch the real functions \(\Re q_D,\Im q_D\) are independent. A relation on the patch gives zero Cauchy data there for that real quadrature, hence an impossible global vanishing standing wave. Select two real smooth tests \(\eta_l\) supported in the fixed collar whose pairings with these two conormals give an invertible matrix \(B\). Smooth ambient tests separate independent wall distributions. Then

\[
 |Ba|^2=\sum_{l=1}^2\left|\int v L\eta_l\right|^2
 \le \|v\|_2^2\sum_{l=1}^2\|L\eta_l\|_2^2 .
\]

Combining this with (1) supplies the claimed uniform lower singular value. The test uses no frequency window, shell eigenvalue count or wall regularity constant of the unknown filling.

The argument applies also to two distinct, possibly crossing solids whose joint exterior is connected. Take \(v\) to be the difference of their native real totals, each extended by zero through its own solid. It vanishes in the common exterior. On either wall the other total is zero as well, either by its own zero extension or by taking a limit from the connected joint exterior. Thus \(v\) has zero trace on both source supports. The distributional equation gives the difference of their two native charges up to an overall sign, and testing with \(v\) gives (2). There is an open part of one solid in the other's fluid, giving the same quadrature independence there. In the presence of inaccessible common fluid the separate zero extensions can have different traces on its boundary, so this energy proof for their difference requires a further argument.

## Pure radial derivatives across the whole Fourier sphere

Let \(V_R=|B_R|\), and use \(\widehat v(\xi)=\int e^{-ix\cdot\xi}v(x)\,dx\). If an integer \(h\ge1\) satisfies

\[
 \frac{(kR)^{2h}}{(2h)!}<\frac{(2\pi)^{n/2}}{\sqrt{2V_R\,|B_{\sqrt2 k}|}},       \tag{4}
\]

then for each nonzero \(a\) some direction \(\omega\) detects a nonzero **pure radial** derivative of \(\widehat\mu_a(\rho\omega)\) at \(\rho=k\) of order between one and \(h\). This statement uses all directions to allow pure radial derivatives. The single-receiver test (1) includes mixed derivatives.

Indeed \(\widehat\mu_a(\xi)=(|\xi|^2-k^2)\widehat v(\xi)\). If those derivatives vanished everywhere through order \(h\), then \(g_\omega(t)=\widehat v(t\omega)\) would have zeros of multiplicity at least \(h\) at both \(k,-k\) for every \(\omega\). Hermite interpolation at the two nodes gives

\[
 |g_\omega(t)|\le\frac{|t^2-k^2|^h}{(2h)!}\sup_{s\in\mathbb R}|g_\omega^{(2h)}(s)|
 \le\frac{|t^2-k^2|^h R^{2h}}{(2h)!}\sqrt{V_R}\,\|v\|_2 .
\]

For the first inequality one may rotate the output to make the error at \(t\) real and positive and use the real Hermite remainder on that real projection. On \(|t|\le\sqrt2 k\), \(|t^2-k^2|\le k^2\). But at least half the Fourier \(L^2\) mass of \(v\) lies in \(|\xi|\le\sqrt2 k\) by (2) and Plancherel. This contradicts (4). The factorial makes a finite \(h\) available at every scale. The [first radial derivative test](20-source-cancellation.md) shows why testing only order one can fail for shell charges on two physical walls.

## Why the single-receiver degree grows with the enclosure

The order \(O(kR)\) in (1) cannot improve to \(o(kR)\) using just the compact Dirichlet shell and the two independent quadratures, even for a smooth pair of lossless native scatterers with nonzero common scattering. The following three-dimensional examples use a smooth Herglotz incidence in place of a traveling plane.

Fix the receiver \(e=e_3\) and take the complex spherical harmonic \(Y_l(\theta)=(\theta_1+i\theta_2)^l\), \(l\ge1\). Use concentric balls. At inner radius \(a\) let the real radial wave \(r^{-1}f(kr)Y_l(\hat x)\) have \(f(ka)=0\), \(f'(ka)=1\), where \(f''+(1-l(l+1)/s^2)f=0\). Choose \(ka\in[(1+\epsilon)l,(1+\epsilon)l+1]\) away from zeros of the regular spherical Bessel wave, for any fixed \(\epsilon>0\). For sufficiently large \(l\), the ODE coefficient is bounded below by \(c_\epsilon>0\) on \([ka,\infty)\). Its next zero \(kb\) obeys \(kb-ka\le\pi/\sqrt{c_\epsilon}\) by Sturm comparison. The regular and singular radial coefficients are real and the singular coefficient is nonzero. Rewriting their combination as a regular spherical Bessel wave plus an outgoing spherical Hankel wave supplies a smooth Herglotz incidence and nonzero scattering shared by the two balls, because the same native field vanishes also at \(b\). The real and imaginary parts of \(Y_l\) are independent.

Rotational separation of the Fourier transform gives \(\widehat v(\xi)=g_l(|\xi|)Y_l(\hat\xi)\) for the complex shell field, with the same statement using the real or imaginary harmonic for its quadratures. This follows from the spherical plane-wave expansion. All Fourier jets of \(\widehat\mu=(|\xi|^2-k^2)\widehat v\) at \(ke_3\) through degree \(l\) are zero, since the harmonic vanishes transversely there to order \(l\). Every purely radial derivative at this receiver is also zero. Yet \(kb\le(1+\epsilon)l+O_\epsilon(1)\). The examples keep the wave number and receiver fixed as the enclosure grows. They do not give a collision for a traveling plane. For that incidence, (1) is a necessary constraint on the actual two wall sources. The transverse source moments responsible for the strict gap are outside the on-sphere data of the original experiment, so this result leaves the general prescribed-plane comparison open.

## What strict passivity and local reciprocity allow at the prescribed plane

There are two strictly nested single-component walls with the **same nonzero full complex column for the prescribed traveling plane** if the larger wall is allowed a positive second-order surface impedance. Its boundary law in outward normal and arclength on that wall is

\[
             \partial_\nu U=-\partial_\ell(c\,\partial_\ell U)+bU,
                       \qquad c>0,\quad b>0 .                          \tag{5}
\]

Both coefficients are real smooth functions, and its entire boundary form is strictly positive. In the same examples **no enclosing wall anywhere in a sufficiently thin outer collar** can achieve this with a pointwise passive scalar Robin law, even with its shape and impedance both freely chosen. Thus one local tangential derivative in the positive energy already changes the result. The second-order boundary is an enlargement of the specified material model. The smaller wall obeys the ordinary sound-soft condition. An earlier interpolation construction puts a higher-order local law on a *smaller* wall and has negative directions in its boundary form. [Local interpolation on a buried wall](../local-lossless-differential-law-on-a-buried-wall.md)

Here is a sufficient condition on an arbitrary connected smooth planar wall. Assume reflection in the incidence axis preserves the solid and has exactly two fixed points on its boundary. Parametrize the wall by counterclockwise arclength \(s\) modulo \(L\) so reflection acts by \(s\mapsto-s\). Assume the native conormal \(q\) never vanishes and

\[
     j(s)=\Im(\bar q(s)q'(s))
\]

has simple zeros at the two reflection points and is nonzero elsewhere. The hypotheses can be checked on the original physical conormal. For every sufficiently small \(h>0\), take the larger wall at outward parallel distance \(h\). For signed outer normal coordinates \((s,t)\) with metric factor \(H=|\partial_s x(s,t)|\), set

\[
 T(s,t)=H^{-1}\Im(\bar U U_s),\qquad N(s,t)=\Im(\bar U U_t),\qquad
 P(s,t)=\int_0^t T(s,z)\,dz .
\]

Conservation of the Helmholtz current reads \(\partial_t(HN)+\partial_s T=0\), hence \(P_s=-HN\) since the native wall is Dirichlet. The reflection makes \(T\) odd in \(s\). Uniform Taylor expansion gives \(U=tq+O(t^2)\) and \(T=t^2j+O(t^3)\), with smooth tangential remainders. Every odd periodic remainder is divisible smoothly by \(\sin(2\pi s/L)\): at each of its two simple zeros use the integral of the remainder's derivative. Since \(j/\sin(2\pi s/L)\) is bounded away from zero, the quotient

\[
                 c(s)=P(s,h)/T(s,h)=h/3+O(h^2)
\]

extends smoothly and positively across both reflection points, with the expansion also in each fixed tangential derivative norm. The imaginary part of (5) multiplied by \(H\bar U\) is precisely \(HN=-\partial_s(cT)\), which now holds identically. The field is nonzero throughout the small open collar by \(U/t\to q\). Consequently

\[
        b(s)=\frac{U_t+\partial_\ell(c\,\partial_\ell U)}{U}\bigg|_{t=h}
                        =h^{-1}+O(1)
\]

is real, smooth and strictly positive. The original native field already gives an outgoing solution for the larger wall with (5). The boundary form is \(\int(c|f'|^2+b|f|^2)\,d\ell\). With the stated normal its sign is positive also in the exterior variational energy. The real symmetric form gives reciprocity and zero net wall loss for every incidence. For homogeneous outgoing data the latter gives uniqueness by Rellich. For existence, the outgoing exterior Dirichlet-to-Neumann operator is compact from \(H^2\) to \(L^2\) on the smooth wall, while the positive second-order operator in (5) is an isomorphism on that scale. Fredholm theory therefore gives the full scattering problem, with the prescribed column equal to the smaller Dirichlet column. The latter is nonzero by Rellich and the incident plane's nonvanishing wall trace. This argument uses exactly the original physical total throughout the outer collar.

To exclude a zeroth-order passive Robin replacement, let any enclosing smooth Jordan wall lie strictly in this collar. The original total must agree on its exterior with any candidate giving the same data. Its wall flux has a fixed sign for a passive scalar law and zero total by applying conservation between the native Dirichlet wall and the proposed wall. Thus its normal current must vanish pointwise. Since \(P_s=-HN\), \(P_t=T\), this makes \(P\) constant along the proposed wall. Take two fixed outward normal segments from the original wall where \(j\) has opposite signs. On both open segments in a sufficiently thin collar, \(P=t^3 j/3+O(t^4)\) has that respective strict sign. Every enclosing Jordan wall wholly in that collar meets both segments, as each connects the original boundary to the unbounded side of the enclosing wall. The two signs contradict constancy.

Small sound-soft disks satisfy the hypotheses at every prescribed \(k,d\) after scaling and rotation. In dimensionless radius \(a\downarrow0\), put \(k=1,d=(1,0)\). Write \(H_l=H_l^{(1)}(a)\). The physical conormal divided by its nonzero circular mean is

\[
    Q(\theta)=1+2i(H_0/H_1)\cos\theta
              +2\sum_{l\ge2}i^l(H_0/H_l)\cos(l\theta).
\]

This follows from the plane-wave disk expansion and the Bessel Wronskian. The coefficient \(z_1=2iH_0/H_1\) satisfies \(\Im z_1\sim 2a|\log a|\) and \(|z_1|=O(a|\log a|)\). The remainder is \(O(a^2|\log a|)\) in every fixed angular derivative norm and its first derivative divided by \(\sin\theta\) has that same bound. Indeed \(-Y_1(a)\ge c/a\) and \(-Y_1(a)>-Y_0(a)>0\) for small \(a\). The three-term recurrence inductively gives \(-Y_l(a)\ge c(l-1)! a^{-l}\) for \(l\ge1\). Sum the series using \(|\sin(l\theta)/\sin\theta|\le l\). Therefore \(Q\) is zero free and \(\Im(\bar Q Q')/\sin\theta=-\Im z_1+O(a^2|\log a|)\) is strictly negative, including its endpoint limits. This proves the required simple zeros directly for a genuine disk and a pure single incident plane. [Bessel Wronskian](https://dlmf.nist.gov/10.5) · [Bessel recurrence](https://dlmf.nist.gov/10.6) · [Small-argument limits](https://dlmf.nist.gov/10.7)

# A single wave confines every planar rival to radius \(O(k^{1/2})\)

Fix a smooth bounded strictly convex sound-soft planar solid \(D\) of strictly positive curvature, an origin, and a unit incident direction \(d\). There are constants \(K,C\) such that, at each \(k>K\), every bounded admissible \(C^2\) sound-soft rival with the same complex far field for \(e^{ikd\cdot x}\) is contained in \(B(0,Ck^{1/2})\). The rival can depend on \(k\), have arbitrary diameter, and have multiple components, including a copy of \(D\). A detached matching wall is thus excluded at ranges \(r/k^{1/2}\to\infty\). Every exterior zero of the physical total, including any isolated vortex, lies in \(B(0,Ck^{2/3})\). The constants refer to the fixed reference, incidence and units of length. In particular, this applies separately to each fixed smooth nowhere-analytic positively curved perturbation of the unit disk.

## The native field away from the forward strip

Use coordinates \(z=(s,t)\) along \(d\) and a transverse unit vector \(e\). Write \(U\) for the physical total and \(q\) for its outward normal derivative on \(\partial D\). The two-dimensional convex boundary-current theorem gives
\[
 e^{-ikd\cdot p}q(p)=2ik\min(d\cdot\nu(p),0)+O_D(k^{2/3})
 \tag{1}
\]
uniformly in \(p\), with \(d\) fixed. Indeed, the leading transition term is \(k^{2/3}b(p)\Psi(k^{1/3}Z(p))\), where \(\Psi(v)-c\max(v,0)=O((1+|v|)^{-2})\). The illuminated leading coefficient is fixed by the physical-optics current \(2ikd\cdot\nu\). The other terms of the asymptotic expansion are \(O(1)\) in magnitude, since the first and higher derivatives of \(\Psi\) are bounded and the undifferentiated terms other than the leading one gain at least \(k^{-1}\). Truncating the symbol expansion to bounded remainder suffices here. The two zeros of \(Z\) are simple, so the arclength integral of \(k^{2/3}(1+k^{1/3}|Z|)^{-2}\) is \(O(k^{1/3})\). Thus (1) has \(L^1(d\sigma)\) error \(O(k^{1/3})\). The exact scattered field is \(-\int_{\partial D}(i/4)H_0^{(1)}(k|z-p|)q(p)\,d\sigma(p)\). [Ecevit–Eruslu, Theorem 1](https://arxiv.org/pdf/1609.02216) · [Boundary coefficient and physical layer](../Schiffer_Ansh/scratchpad/illuminated-rays.md)

Let \(r=|z|\) and \(n=z/r\). In the far exterior \(|U(z)-e^{iks}|\le C\sqrt{k/r}\). Thus any zero sequence has \(r=O(k)\). For \(r\gg1\) with \(r|n-d|\) sufficiently large one also has
\[
 |U(z)-e^{iks}|
 \le C\big((r|n-d|)^{-1/2}+k^{-1/6}r^{-1/2}\big).
 \tag{2}
\]
For (2), remove the outgoing Hankel phase. The normalized Hankel amplitude after extracting the factor \((kr)^{-1/2}\) has bounded arclength \(C^1\) norm on the fixed wall, by the large-argument expansions and their derivatives. The arclength-integrated error in (1) contributes the second term directly. The leading current has a Lipschitz amplitude after division by \(k\) and removal of its incident phase. The combined phase, divided by \(|d-n|\) after subtracting \(r\), is
\[
  \frac{d-n}{|d-n|}\cdot p+O_{C^3(\partial D)}((r|d-n|)^{-1}).
\]
Indeed the exact distance minus \(r-n\cdot p\) is \(O_{C^3}(1/r)\). The arclength restriction of any unit-direction linear phase has, uniformly on the compact family of directions, either first or second derivative bounded away from zero in a finite cover by intervals. This follows from the unit tangent and the strictly positive curvature. It persists for the perturbed phase when \(r|n-d|\) is large. Integration by parts on the first type of interval and the second-derivative van der Corput bound on the second give \(C(k|n-d|)^{-1/2}\) when \(k|n-d|\ge1\). The trivial bound suffices when \(k|n-d|<1\). Multiplying by \(\sqrt{k/r}\) gives (2). [Hankel expansions with differentiated remainders](https://dlmf.nist.gov/10.17)

Consequently all native zeros outside a fixed ball are in a fixed-width forward strip, uniformly for high \(k\). Indeed at a zero the left side of (2) is one. For sufficiently large \(r\) the second summand contributes less than \(1/2\), so \(r|n-d|\le C\), also covering the case when this quantity was too small to invoke (2). Hence \(s=r+O(1/r)\) and \(|t|\le C\). This excludes sequences approaching the forward direction with unbounded transverse offset on either side of the projected obstacle.

## Moving the Kirchhoff flux to a flat screen

Let \([a,b]\) be the projection of \(D\) on the \(t\) axis. Choose \(s_0\) strictly upstream of \(D\). Write \(S=s-s_0\), \(X=S/k\), and define
\[
 F(X,t)=1-\frac{e^{-i\pi/4}}{\sqrt{2\pi X}}
             \int_a^b e^{i(t-h)^2/(2X)}\,dh .
 \tag{3}
\]
For fixed \(T,X_0<\infty\), uniformly on \(|t|\le T,\ 0<X\le X_0\), \(S\gg1\), \(k/S^3\le1\), the demodulated value \(V=e^{-iks}U(s,t)\) satisfies
\[
 |V-F|+X|\partial_t V-\partial_t F|
 \le C_{T,X_0}\sqrt{k/S}\left(k^{-2/3}+S^{-1}+k/S^3\right).
 \tag{4}
\]

For the proof put \(P(p)=e^{ikd\cdot p}\), \(L=|z-p|\), \(v=(z-p)/L\) and \(\Gamma=(i/4)H_0^{(1)}(kL)\). All source integrations take place in a fixed compact set. On the strip \(L\asymp S\), \(\partial_t L=O(S^{-1})\), and \(v-d=O(S^{-1})\) in \(C^1_t\). For any source normal \(n_p\), the differentiated Hankel expansion gives
\[
 \partial_{n_p}\Gamma=-(v\cdot n_p)(ik+E(L))\Gamma,
 \qquad E=O(S^{-1}),\quad E'=O(S^{-2}).
\]
Thus \(|\Gamma|+X|\partial_t\Gamma|=O((kS)^{-1/2})\), and the arclength-integrated conormal error in (1) contributes \(O(\sqrt{k/S}\,k^{-2/3})\) in the weighted value and transverse derivative. No derivative of the \(k\)-dependent conormal is used. Replacing the remaining integrand \(2\Gamma\partial_\nu P\) on the illuminated arc by the Green flux \(B_\nu=\Gamma\partial_\nu P-P\partial_\nu\Gamma\) costs \(O(\sqrt{k/S}/S)\) in the same norm. Indeed the difference is \(P\Gamma[ik(d-v)\cdot\nu-E(v\cdot\nu)]\), with the indicated bounds also after one weighted transverse derivative.

Consider the bounded region between the illuminated face and the upstream segment \(\{s_0\}\times[a,b]\), closed by two horizontal segments to the silhouette points. Both \(P\) and \(\Gamma\) solve the same Helmholtz equation there. Green's identity therefore replaces the integral of \(B_\nu\) on the face by the sum of its fluxes on the three segments using their outward normals. On the face the region's outward normal is \(-\nu\). One may truncate at transverse coordinates \(a+\epsilon,b-\epsilon\) and pass to the limit, avoiding the tangential joins at the tips. On either horizontal segment \(d\cdot n_p=0\), so its flux costs \(O(\sqrt{k/S}/S)\) after integration, including the weighted transverse derivative. On the upstream segment \(n_p=-d\). Replacing its flux with \(2\Gamma\partial_{-d}P=-2ik\Gamma P\) costs at most the same, by the preceding estimate with this normal.

On the flat segment \(p=(s_0,h)\), and now
\[
 L=S+\frac{(t-h)^2}{2S}+O_{C^1_t}(S^{-3}),\qquad
 (S/L)^{1/2}=1+O_{C^1_t}(S^{-2}).
\]
The outgoing Hankel amplitude after its leading factor has error \(O_{C^1_t}((kS)^{-1})\). A transverse derivative of the leading exponential costs \(O(k/S)\). Thus replacing the flat kernel by its parabolic approximation costs \(O(\sqrt{k/S}(S^{-1}+k/S^3))\) in the stated norm. Inserting the sign from the scattered single layer and the outgoing Hankel prefactor yields exactly (3) and finishes (4). The estimates include bounded offsets approaching either silhouette endpoint.

## The interval profile has no transverse double zero

For every \(X>0,\ t\in\mathbb R\), \(F(X,t)\) and \(\partial_t F(X,t)\) do not vanish together. More quantitatively, for finite \(T,X_0>0\) there is \(c=c(a,b,T,X_0)>0\) with
\[
     |F(X,t)|+X|\partial_t F(X,t)|\ge c\sqrt X
        \qquad (|t|\le T,\ 0<X\le X_0).
 \tag{5}
\]

Put \(H=\int_{\mathbb R}e^{iu^2}\,du=\sqrt\pi e^{i\pi/4}\) and \(S(A)=\int_A^\infty e^{iu^2}\,du\) for \(A\ge0\), using oscillatory integrals. Rotating the half-line from \(A\) through angle \(\pi/4\) gives
\[
 |S(A)|\le\int_0^\infty e^{-v^2-\sqrt2 Av}\,dv\le |H|/2 ,
\]
strictly for \(A>0\). The contour rotation follows by integrating on the sector of radius \(R\) centered at \(A\), where the arc integral is \(O(R^{-1})\) from \(\sin(2\theta)\ge4\theta/\pi\) on \(0\le\theta\le\pi/4\). In addition the dephased tail satisfies
\[
 S(A)e^{-iA^2}
 =\frac{1}{2\sqrt\pi}\int_0^\infty
          \frac{v^{-1/2}e^{-A^2v}}{v-i}\,dv .
 \tag{6}
\]
Substitute \(u^2=A^2+w\) and use the Laplace representation of \((A^2+w)^{-1/2}\), first damping \(e^{iw}\) by \(e^{-\epsilon w}\), then passing to the limit. Both real and imaginary parts of (6) are positive. Its imaginary part is at least \(c_0/(1+A)\), by restricting to \(0<v<(1+A)^{-2}\).

Outside the interval, including its endpoints, the removed aperture integral after scaling by \(\sqrt{2X}\) is a difference of two tails with nonnegative, distinct arguments. Its modulus is strictly below \(|H|\). This gives \(F\ne0\). As \(X\downarrow0\) the larger argument is at least \((b-a)/\sqrt{2X}\) and its tail tends uniformly to zero by the rotated integral bound. Thus \(|F|\ge 1/2-o(1)\) there.

Inside the interval let \(A=(t-a)/\sqrt{2X}\), \(B=(b-t)/\sqrt{2X}\). Then \(HF=S(A)+S(B)\), and \(\sqrt{2X}\,H F_t=e^{iB^2}-e^{iA^2}\). If the derivative vanishes, the two dephased tails in (6) have the same rotating factor, so their sum is nonzero. For the quantitative estimate, any sequence violating (5) must have \(X\downarrow0\), by continuity and the absence of a joint zero on compact positive \(X\)-intervals. The derivative identity would force the two unit factors to differ by \(o(1)\). Both tails after the common rotation then lie in a sector of angle at most \(\pi/2+o(1)\). Their sum has modulus at least a fixed multiple of the sum of their magnitudes. By (6) this is bounded below by \(c_1((1+A)^{-1}+(1+B)^{-1})\ge c_2\sqrt X\). This contradicts \(F=o(\sqrt X)\), proving (5). The argument permits \(t\) to approach either silhouette endpoint as \(X\downarrow0\).

The value alone obeys the weaker bound \(|F(X,t)|\ge cX^{3/2}\) on the same set. Indeed \(M(A)=|S(A)|\) satisfies \(-M'(A)=\Re(e^{-iA^2}S(A))/M(A)>0\). Thus unequal arguments give tails of unequal magnitude, while equal arguments give two equal nonzero terms. This proves nonvanishing on compact positive \(X\)-bands. For small \(X\), the rotated integral gives \(M(A)\le C/(1+A)\), and integrating the real part of (6) over \(0<v<(1+A)^{-2}\) gives \(-M'(A)\ge c/(1+A)^2\). If \(|A^2-B^2|\le\pi/8\), both tails lie after a common rotation in a sector of angle at most \(5\pi/8\), giving the stronger value bound \(c\sqrt X\). Otherwise \(|A-B|\ge (\pi/8)/(A+B)\ge c\sqrt X\). Both arguments are at most \((b-a)/\sqrt{2X}\), so the derivative bound and the reverse triangle inequality give \(|S(A)+S(B)|\ge|M(A)-M(B)|\ge cX^{3/2}\). Outside the interval the earlier uniform lower bound applies.

## Applying the tip condition

Suppose some matching sequence has a material point at distance \(r/k^{1/2}\to\infty\), and take a farthest point on each rival. At sufficiently large radius the reference is absent. The exterior radial ray from the point is in the unbounded common exterior, so continuity and far-field agreement give \(U=0\) there. The off-axis bound shows its downstream coordinate is \(s\sim r\). Hence the maximal downstream coordinate \(s_*\) of the rival also satisfies \(s_*/k^{1/2}\to\infty\).

At a point realizing \(s_*\), the supporting line has tangent \(e\) and a whole outer boundary patch is accessible in the unbounded common exterior. Indeed for \(s_*\) beyond the reference, the rival has a local upper graph in direction \(d\), and the free side of a smaller chart connects by segments parallel to \(d\) beyond the global supporting line. Thus \(U=\partial_t U=0\) at the point. Applying (2) and the first amplitude bound there gives \(|t|\le T\) and \(S_*=s_*-s_0\le X_0 k\) for some fixed \(T,X_0\). The right side of (4) divided by \(\sqrt X\) is
\[
 C_{T,X_0}\left(\frac{k^{1/3}}{S_*}+\frac{k}{S_*^2}
                          +\frac{k^2}{S_*^4}\right)=o(1).
\]
Equations (4) and (5) now contradict the exact tip conditions. This proves the radius bound. For arbitrary physical zeros with \(r/k^{2/3}\to\infty\) the forward-strip reduction applies without a tip argument. Dividing (4) by \(X^{3/2}\) gives the upper bound \(C(k^{4/3}/S^2+k^2/S^3+k^3/S^5)=o(1)\). This contradicts the lower bound on the value alone.

For a varying family of reference walls the proof is uniform if they stay in a fixed ball with uniform length, curvature bounded below, uniform arclength chart bounds through third order, projected widths bounded below, and a common \(O(k^{1/3})\) arclength-integrated remainder in (1), including its threshold. The estimates above do not establish the common current bound for a family merely by treating the disk expansion as fixed. The confinement leaves possible bounded-range shadow components and components at or below the stated growing scale.

## Number of possible detached components

Suppose additionally that every matching rival contains \(D\) as a material component. This holds at all sufficiently high frequencies for a fixed positively curved reference with a nonanalytic smooth germ in the illuminated arc. An illuminated reflected ray gives a free accessible collar at the germ, and same-side contact identifies its wall component. In particular the hypothesis holds when the smooth reference has no analytic wall arcs. [Illuminated-ray and contact argument](../Schiffer_Ansh/scratchpad/illuminated-rays.md)

For each \(k>K\) there are at most \(Ck^{5/2}\) native nonzero chambers which can lie in a detached component of at least one matching rival. Each matching rival has at most \(Ck^{5/2}\) detached components, and the entire one-wave list has at most \(2^{Ck^{5/2}}\) members.

Indeed the reference total is defined across each detached component and vanishes on its entire boundary. Equality with the rival total holds in the connected rival exterior, which is the common exterior because \(D\) is one of its components. Every detached wall therefore lies in a single rectangle
\[
     -C\le s\le C\sqrt{k},\qquad |t|\le C .
\]
The fixed ball and fixed-width forward strip proved using (2) give the lower and transverse bounds. The rival confinement provides the upper bound. Coordinate extrema occur on the wall, so the rectangle contains the entire filled component as well. The same rectangle works simultaneously for all matching rivals at that \(k\).

Each connected component \(A\) of \(\{U\ne0\}\) in the reference exterior that meets the interior of a detached component lies entirely in that interior, since its boundary wall has zero field. Call such a chamber usable if some matching rival contains it. The usable chambers are disjoint subsets of the rectangle, even if their witnessing rivals differ. Their total area is \(O(\sqrt k)\). Each has area at least \(\pi j_{0,1}^2/k^2\) by Faber–Krahn. In detail any nontrivial real quadrature restricts to a Dirichlet eigenfunction on \(A\). It vanishes on its boundary, and truncating its positive and negative parts above levels \(\epsilon\) approximates it in \(H^1\) by compactly supported functions in \(A\), giving the required \(H^1_0(A)\) trace even for irregular chamber boundaries. Thus the stated number of usable chambers follows. Every detached solid component has a nonempty interior and contains at least one such chamber by analyticity. Its interior is filled densely by the selected chambers because the nontrivial real-analytic field has zero set of empty interior. The union of all detached components is therefore the closure of the chambers occupied by that rival. The subset of the common finite chamber set determines the rival, proving the list bound.

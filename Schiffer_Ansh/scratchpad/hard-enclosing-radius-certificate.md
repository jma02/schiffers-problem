# An explicit three-dimensional hard-obstacle radius bound by spherical trace estimates

Let \(D\subset B_R(c)\subset\mathbb R^3\) be a bounded \(C^2\) hard obstacle star-shaped about \(c\in D\). If \(kR\le 5/8\), its physical total field for every single traveling plane wave is nonvanishing in its closed exterior and has a global continuous phase. Every equal-data rival, including a disconnected rival with any assignment of homogeneous soft or hard conditions to its components, is contained in \(\bar D\).

A convex true body may use \(R\le\sqrt{3/8}\operatorname{diam}D\). Thus \(k\operatorname{diam}D\le5/\sqrt{24}=1.0206207\ldots\) suffices. The explicit [dense-ridge convex bodies](dense-ridge-hard-solids.md) and their invertible affine images are centrally symmetric; their radius is exactly half the diameter. For them \(k\operatorname{diam}D\le5/4\) therefore gives **unrestricted uniqueness**, since their wall argument supplies the opposite inclusion at every frequency.

Every true body covered by the star-center theorem is also uniquely identified against every convex **hard** rival, with no initial size bound on that rival. The forward containment puts the rival in the same radius-\(R\) ball. Its own minimal circumball has no greater radius and its center belongs to its convex closure, so reversing the theorem gives equality. The limiting center and sphere-contact cases are justified in experiment 3.

## 1. Energy input on the sphere, independent of any physical wall derivatives

Translate the star center to zero, remove the incident constant phase, and scale the enclosing radius to one, with \(q=kR\). We initially place the wall strictly inside the unit sphere. Write \(I=e^{iqd\cdot x}\), \(U\) for the physical total field, \(v=U-1\), and \(w=U-I\). On \(\Omega=B_1\setminus\bar D\), \((-\Delta-q^2)v=q^2\) and \(\partial_\nu v=0\) on the obstacle. Let \(T\) be the outgoing sphere Dirichlet-to-Neumann map. Then \(\partial_r v-Tv=g=(\partial_r-T)(I-1)\) on \(S^2\). Expand the zonal input as \(g(\omega)=\sum_{l\ge0}(2l+1)g_l P_l(d\cdot\omega)\). Writing \(h_l=h_l^{(1)}\) for spherical Hankel functions, the Wronskian and plane-wave expansion give
\[
 g_l=\frac{-i\,i^l}{q h_l(q)}+\delta_{l0}(iq-1),\qquad
 \gamma_l=-\Re\left(q\frac{h_l'(q)}{h_l(q)}\right)\ge1.
\]
The standard identity \(j_l h_l'-j_l'h_l=i/q^2\) fixes the sign of this input. In particular \(g_0=e^{-iq}-1+iq\).

Let \(\Gamma=-\Re T\), with multipliers \(\gamma_l\), and use the Hilbert pair \(Y=(\nabla v,v|_{S^2})\) with normalized norm
\[
 \|Y\|^2=\frac1{4\pi}\left(\int_\Omega |\nabla v|^2+\int_{S^2}\bar v\Gamma v\right).
\]
For any test \(v\), its mass is bounded by \(4/\pi^2\) times the unnormalized energy. In fact \(h(r)=j_0(\pi r/2)>0\) solves \(-\Delta h=(\pi/2)^2h\) in the unit ball with \(\partial_r h=-h\) on the unit sphere. Its radial derivative is negative away from zero, so the star condition gives \(\partial_{\nu_\Omega}h\ge0\) on the inner wall. The ground-state identity applied to \(v/h\) proves the claimed bound with outer boundary term \(\int |v|^2\), dominated by \(\int\bar v\Gamma v\). Thus the real part of the tested equation has lower bound \(\beta\|Y\|^2\), for \(\beta=1-4q^2/(3.14159)^2>0\). The rational replacement for \(\pi\) weakens coercivity harmlessly.

The volume loading \(q^2\int_\Omega\bar v\) admits a shape-uniform split. Along each exterior radial interval \(\rho(\omega)<r<1\), integration in the radial variable gives
\[
 \int_\Omega v=\int_{S^2}m(\omega)v(1,\omega)\,d\omega-
                        \int_\Omega A(r,\omega)\partial_r v\,dx,
\quad m=(1-\rho^3)/3,\quad A=(r^3-\rho^3)/(3r^2).
\]
This follows first for smooth tests and then by density. We have \(|m-1/6|\le1/6\) and \(0\le A\le r/3\), so \((4\pi)^{-1}\int_\Omega A^2\le1/45\). Put \(G=g+q^2/6\) (addition to the constant mode only). In the pair Hilbert space the full linear input has representer \(H=(0,\Gamma^{-1}G)+e\), with the **real** vector
\[
 e=(-q^2 A\widehat r,\ q^2\Gamma^{-1}(m-1/6)).
\]
Its norm squared is at most \(q^4/20\); the norm of its boundary component is at most \(q^2/6\). The squared norm of the main term is \(N=\sum(2l+1)|G_l|^2/\gamma_l\), and the squared norm of its real part is \(N_R=\sum(2l+1)(\Re G_l)^2/\gamma_l\). Since \(e\) is real and only its boundary component pairs with the main term,
\[
                 \|H\|^2\le N+q^4/20+(q^2/3)\sqrt{N_R}.
\]

Completing the square in \(\beta\|Y\|^2\le\Re\langle H,Y\rangle\) gives \(\|Y-H/(2\beta)\|\le\|H\|/(2\beta)\). Project to the boundary component. In the normalized boundary norm with weight \(\Gamma\) the trace lies in the explicit ball
\[
 \left\|v|_{S^2}-\frac{\Gamma^{-1}G}{2\beta}\right\|_{\Gamma}
 \le B:=\frac{\sqrt{N+q^4/20+(q^2/3)\sqrt{N_R}}+q^2/6}{2\beta}.
\]
This center matters: its first spherical mode carries much of the known incident trace. Estimating the full trace and then subtracting the incident field by a triangle inequality gives a substantially weaker bound.

**What worked.** Only star-shaped rays and the sign of the radial ground-state slope enter the inner-wall estimate. The energy forcing has an explicit real error whose correlation with the dominant imaginary low mode is small. **Where it stops.** A chamber inaccessible along the radial interval need not satisfy this coercivity or volume-loading formula.

## 2. Propagate the true scattered field with a certified infinite-mode bound

Take \(L=8/5\). The absolute radial multiplier for the outgoing scattered field at \(r\ge L\) is bounded by \(M_l=|h_l(Lq)/h_l(q)|\). Indeed \(|h_l(x)|^2\) is a positive polynomial in \(1/x^2\) times \(1/x^2\), hence decreasing. The known center of the scattered trace has zonal coefficients
\[
     c_l=G_l/(2\beta\gamma_l)-i^l j_l(q)+\delta_{l0}.
\]
The spherical harmonic addition formula and Cauchy–Schwarz at each spatial point bound the unknown remainder by its \(\Gamma\)-norm times the corresponding evaluation norm (normalized spherical measure \(d\omega/(4\pi)\)). Since \(|P_l|\le1\), this gives
\[
 \sup_{r\ge L}|w|\ \le\ U(q):=\sum_{l\ge0}(2l+1)|c_l|M_l
             +B\left(\sum_{l\ge0}\frac{(2l+1)M_l^2}{\gamma_l}\right)^{1/2}.
\]
This bound uses the sphere trace only, irrespective of its possible nonzonal content. The [integer interval certificate](small_hard_certificate.py) proves on all \(0\le q\le5/8\) that \(U(q)<0.534334\) and \(\cos(Lq)-U(q)>0.005321\). It uses 256 subintervals, modes 0 through 18, and rational outward rounding for all arithmetic. Trigonometric evaluations on \([0,1]\) use Taylor polynomials with an explicit alternating remainder. The calculation is deterministic and the final decision comparisons involve integers alone.

Here are details for reproduction of its formulas and tails. Put \(D_l=(2l-1)!!\), \(D_0=1\), and \(S_l(x)=\sum_{p=0}^l b_p x^{2p}\). The finite spherical Hankel series gives
\[
 h_l(x)=-i e^{ix}D_l x^{-l-1}P_l^{\rm H}(x),\quad
 P_l^{\rm H}(x)=\sum_{p=0}^l(-i)^p a_p x^p,\quad |P_l^{\rm H}|^2=S_l(x),
\]
where \(a_0=b_0=1\), and, for \(m=l-p+1\),
\[
 \frac{a_p}{a_{p-1}}=\frac{2m}{p(l+m)},\qquad
 \frac{b_p}{b_{p-1}}=\frac{2m}{(2m-1)p(l+m)}.
\]
The second formula is equivalently the terminating Hankel squared-modulus identity with coefficient of \(x^{-2m}\) in \(|x h_l|^2\) equal to \((l+m)!\binom{2m}{m}/[(l-m)!4^m]\). These identities follow from the elementary spherical Hankel polynomial, or its radial equation and its leading power at zero or infinity. Thus \(\gamma_l=1+l-\sum p b_p q^{2p}/S_l(q)\), \(M_l=L^{-l-1}\sqrt{S_l(Lq)/S_l(q)}\). For the incident \(j_l\) use its alternating spherical power series, with first term \(q^l/(2l+1)!!\); its normalized remainder after term eight is bounded by \(1/18!\) in this whole range. The factor \(\beta\) above agrees exactly with the rational code. [NIST DLMF, spherical Hankel series and squares](https://dlmf.nist.gov/10.49)

For \(l\ge19\), \(|G_l|\le q^l/D_l\le1/l!\), \(|j_l|\le1/(2l+1)!!\le1/l!\), and \(\gamma_l\ge1\). Also \(\beta>0.8\), so \(|c_l|\le2/l!\). Since \(b_p/b_{p-1}\le1/p\), \(S_l(Lq)\le e^{(Lq)^2}<3\), giving \(M_l\le\sqrt3 L^{-l-1}\). The uncomputed tails in \(N,N_R\) and in the center sum are each less than \(10^{-12}\) (use even \(M_l\le1\) for the center, and sum \(2(2l+1)/l!\) geometrically from 19). The kernel-norm tail is at most \(3\sum_{l\ge19}(2l+1)L^{-2l-2}\), the rational geometric sum used in the certificate.

**What worked.** The calculation keeps cancellation between the known center and the incident trace mode by mode, then bounds the unobserved angular coefficients by their quadratic energy. **Where it stops.** The constants certify a sufficient interval. Optimizing \(L\), the energy comparison or the angular point evaluations may enlarge it.

## 3. Check the closed physical exterior, global phase, and equal-data inclusion

On the sphere \(r=L\) the normalized real part of the total field is at least \(\cos(Lq)-U(q)>0\). On the exterior \(r\ge L\), \(|w|<1\) gives the exact continuous phase \(qd\cdot x+\operatorname{Arg}(1+e^{-iqd\cdot x}w)\). Inside \(r=L\), use the positive supersolution \(p=\cos(qr)>0\): \((-\Delta-q^2)p=2q\sin(qr)/r>0\) and \(\partial_{\nu_\Omega}p\ge0\) on the true wall by star-shapedness. The negative part of \(\Re U\) vanishes on \(r=L\). Testing its equation and applying the ground-state identity with \(p\) forces the negative part to vanish. The strong minimum principle makes \(\Re U>0\) in the connected inner exterior, and the boundary point lemma combined with the homogeneous Neumann trace gives strict positivity on its true \(C^2\) wall. Thus there is a smooth half-plane phase there, and the two lifts match across the connected sphere after a constant multiple of \(2\pi\). This reasoning does not need a global bound \(\sup_{E_D}|w|<1\) near the physical wall. One obtains a positive real part there directly.

With the lifted phase \(\phi\), the physical current \(J=\Im(\bar U\nabla U)\) satisfies \(\operatorname{div}(\phi J)=|U|^2|\nabla\phi|^2\). Its flux through any homogeneous soft or hard wall vanishes. Integrating the divergence over the true and unbounded common exteriors with the same compact outer cutoff, and subtracting, shows the nonnegative integrand vanishes in any trapped discrepancy. Distance cutoffs within \(O(\delta)\) of the union of the walls justify this even at irregular contact as in the [phase-lift inclusion argument](hard-mixed-gap-inclusion.md). An open physical discrepancy then makes the phase constant there, violating independence of the two real phases by unique continuation and the incident behavior at infinity. This proves containment. Under no-open-analytic-arc true-wall hypotheses the all-frequency dense-ridge argument gives the reverse containment without any bound on the rival; on an equal footprint opposite wall conditions give vanishing Cauchy data, which is impossible.

For completeness an optimal enclosing center of any convex solid lies in the convex hull of the contact points of a minimal ball. Otherwise a strictly separating plane supplies a direction for shrinking the enclosing radius. By Carathéodory choose at most four contact points \(x_i\) with weights \(w_i\ge0\), \(\sum w_i=1\), and center \(c=\sum w_i x_i\). Then \(2R^2=\sum_{ij}w_iw_j|x_i-x_j|^2\le(1-\sum_iw_i^2)\operatorname{diam}(D)^2\le3\operatorname{diam}(D)^2/4\). A center on the physical boundary may be moved slightly into the convex body and the radius slightly enlarged, so the test still uses an interior star center and strict outer containment. At the endpoint \(q=5/8\) the certified inequalities have positive margin; the mode sum is continuous in \(q\) on a neighborhood of the endpoint by its uniform geometrically decreasing tails, so this limiting approximation remains valid. The same enlargement handles contact of any enclosing sphere with a star-shaped true obstacle.

**What worked.** Uniform exterior control is needed only on and outside one artificial sphere. A positive comparison field with the correct inner Neumann sign reaches the entire closed physical wall without a curvature or trace constant. **Where it stops.** For a general analytic convex true wall this gives inclusion. Identifying the footprint of an arbitrary smaller hard rival requires an additional property of the true wall.

## 4. Stronger global scattered-field estimate on a smaller explicit band

For a convex true body, \(q=kR\le3/8\) gives the stronger uniform estimate \(\sup_{\overline E_D}|U-I|<0.988422\). Thus \(k\operatorname{diam}D\le\sqrt{3/8}\) suffices for any convex body, and \(k\operatorname{diam}D\le3/4\) for a centrally symmetric one. This strengthens the literal global scattered-field assertion as well as the phase conclusion.

Use experiment 2 with \(L=10/7\) instead of \(8/5\), writing \(U_L(q)\) for the outward trace bound. The sphere propagation and the tail estimate still apply since \(Lq<1\). Put \(t=\mathrm{dist}(x,\bar D)\), \(0\le t\le|x|\le L\), and
\[
       C=\frac{U_L(q)+\sin(Lq)}{\cos(Lq)},\qquad b=C\cos(qt)-\sin(qt).
\]
The nearest-point distance exterior to a convex \(C^2\) solid is \(C^2\) with nonnegative Laplacian, by the exterior normal charts with principal curvatures \(\kappa_j/(1+t\kappa_j)\ge0\). The barrier \(b\) is decreasing, \(b\ge U_L(q)\) on the sphere, and \((-\Delta-q^2)b=-b'(t)\Delta t\ge0\). On the physical wall \(\partial_{\nu_\Omega}b=q\). For every real phase of the scattered field, \(v_\theta=\Re(e^{-i\theta}w)\), the inner wall derivative obeys \(\partial_{\nu_\Omega}v_\theta\le|\partial_{\nu_D}I|\le q\). The positive supersolution from experiment 3 gives the bounded-domain comparison principle with outer Dirichlet and inner Neumann inequalities; testing the negative part of \(b-v_\theta\) verifies it directly. Thus \(v_\theta\le b\le C\) for all phases and throughout the inner closed exterior. Together with \(U_L\le C\) outside this is the full global bound. The same integer certificate, on 256 subintervals of \([0,3/8]\), bounds \(C\) above by \(0.988422\).

I separately checked the [fixed-unit-ball estimate at diameter 1/500](effective-convex-hard-3d.md). The projected-area bound, the outer normal-ray trace estimate with Jacobian at least one, and the compactly supported outgoing representation have the stated signs and constants. Its local rotated real comparison indeed bounds the entire complex modulus without a factor of \(\sqrt2\), and the distance barrier has the correct zero slope on the physical wall. Its stronger whole-exterior norm is literal at that cutoff. The new barrier absorbs the known incident normal load directly; no near-wall bound on the unknown gradient is used.

**What worked.** Convex distance converts the incident Neumann load into an explicit scalar barrier with exact wall slope. Running the comparison for all complex phases gives a closed-exterior modulus bound. **Where it stops.** The full-norm estimate uses convexity, whereas the larger \(5/8\) nonvanishing criterion only requires a star center. No claim on the supremum of \(|U-I|\) throughout the inner region at \(q=5/8\) is needed.

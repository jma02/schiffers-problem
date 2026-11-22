# Reflection of a planar single-wave measurement

Fix a nonempty bounded \(C^2\) Jordan obstacle \(D\), either boundary condition, and a single incident plane wave. Set the incident direction to \(e_1\). Suppose its **complex** far field is invariant under reflection in an incidence-parallel line, with the translation phase included. Translate the origin onto that line and write \(L=\{y=0\}\), \(\sigma(x,y)=(x,-y)\). In these coordinates the pattern is \(f(\theta)=f(-\theta)\). By covariance and Rellich, \(D\) and \(\sigma D\) produce identical fields on their unbounded common exterior \(G\). In particular \(\partial_y u=0\) on each exposed free ray of the axis. The following tests concern reflection across a single line and use no continuous rotational symmetry.

## Experiment 1. Find the two unavoidable axis contacts

Every generating Jordan obstacle crosses \(L\) in its interior. Both extreme points \(p_+,p_-\) of \(\overline D\cap L\), ordered by their axial coordinates, have boundary tangent **transverse** to \(L\). These statements hold at every frequency, under either boundary condition.

If the closure missed \(L\), connectedness would put \(D\) on one side. The two reflected Jordan closures are then disjoint with connected common exterior (detour around either along a thin exterior collar disjoint from the other). The fields agree everywhere they overlap, and the two individual exteriors cover the plane. Their scattered parts glue to an entire radiating solution, hence vanish. The plane wave fails the soft condition everywhere and the hard condition at a support maximum in the incidence direction. Thus there is a rightmost axis contact \(p=p_+\), and the axis ray to its right belongs to \(G\). The leftmost contact is treated in the same way with the axial coordinate reversed.

Suppose the wall at \(p=0\) were tangent to \(L\). After possibly replacing \(D\) with \(\sigma D\), write the local interior above \(y=b(x)\). On positive \(x\) close to zero, \(b(x)>0\) since the open axial ray is exterior, and \(b(x)=o(x)\).

For the soft condition the one-sided boundary expansion of the nontrivial \(v=\Re u\) has first term \(c\Im(x+iy)^n\), \(n\ge1,\ c\ne0\), in these tangent coordinates. Its normal derivative on \((x,0)\) is \(nc x^{n-1}+o(x^{n-1})\), contrary to the exact reflection condition \(\partial_y v=0\) on the ray. The expansion, including its first derivative, is the one proved with conformal flattening in the [planar contact experiment](hard.md).

For the hard condition choose \(v=\Re(\alpha u)\) vanishing at \(p\), \(\alpha\ne0\). Every such real projection is nontrivial by unique continuation and the complex traveling wave at infinity. Its corresponding expansion now starts with \(c\Re(x+iy)^n\), \(n\ge1\). Choose its sign so that \(v>0\) and \(v_x>0\) on the thin strip \(0<y<b(x)\) for small \(x>0\). The axis and the true wall both have zero normal derivative. The divergence theorem on this strip between \(0\) and \(\epsilon\) gives
\[
 \int_0^{b(\epsilon)} v_x(\epsilon,y)\,dy
 =-k^2\int_0^\epsilon\int_0^{b(x)}v(x,y)\,dy\,dx .
\]
The left end is obtained by truncation since its face length tends to zero and the physical gradient is bounded there. The signs contradict the identity.

Thus the tangent at either extreme contact is transverse to the axis, which enters the obstacle on the inner side locally. If that tangent is perpendicular to \(L\), the original and reflected walls have agreeing exterior normals there and the common exterior sector contains the outward axial ray. Their [planar contact theorem](hard.md) gives \(D=\sigma D\), including points far from \(L\).

**What worked.** Boundedness, connectedness and the single incident phase supply an exposed ray even when the joint exterior has trapped components. The sign of the strip flux handles a horizontal tangency to a hard wall. **Where it stops.** A tilted tangent can meet its reflected tangent transversely. A pair of disconnected obstacles placed symmetrically above and below the line can miss the line altogether.

## Experiment 2. Read the contact angle from axial Dirichlet data

At one of the two extreme points use an axial coordinate \(t>0\) pointing out to the exposed ray and let \(\beta\in[0,\pi)\) be the unoriented tangent angle of the obstacle relative to this axial coordinate. Denote the complex trace on that ray by \(g(t)=u(p+t e)\), where \(e\) is its outward axial unit vector. Rellich determines this trace by exterior continuation from infinity, as far as the ray remains clear.

For a soft wall each nonzero real projection \(v=\Re(\alpha u)\) vanishes at \(p\). Its leading homogeneous polynomial in the one-sided expansion is harmonic, with some degree \(n\ge1\). The derivative condition \(\partial_y v=0\) on the exposed ray makes the sine coefficient zero in *axial* polar coordinates. The leading term is \(c r^n\cos(n\theta)\), \(c\ne0\). Thus the leading order of \(\Re(\alpha g(t))\) is exactly \(n\), and the true wall requires
\[
 \cos(n\beta)=0 .
\]
There are two independent real projections of distinct finite orders \(n_1,n_2\). Indeed if both initially have the same order, a nonzero real combination cancels their single leading cosine coefficient. The expansion of the remaining nontrivial component then has higher order.

In particular a tilted extreme contact requires \(\beta/\pi\) to have even reduced denominator \(2q\) and \(q\ge2\); both \(n_1,n_2\) are odd multiples of \(q\). If the two axial orders are coprime, or the axial soft zero is simple, the wall must be perpendicular and \(D=\sigma D\). A tangent at angle \(\pi/3\), for example, precludes reflection-symmetric data altogether for a sound-soft Jordan obstacle, at every \(k>0\). The usual rational-crossing test applied just to the two walls would permit this angle.

**What worked.** Reflection supplies a Neumann ray in addition to the Dirichlet wall. Their mixed conditions select the parity of the angular orders of both real projections. **Where it stops.** Near zero the analytic Helmholtz field
\[
 J_2(kr)\cos(2\theta)+iJ_6(kr)\cos(6\theta)
\]
is even in \(y\), has independent real components, and vanishes on the two tilted lines of slopes \(1,-1\). Their angles and orders satisfy the test. This is an exact local model, with an incident field different from a single traveling plane wave.

## Experiment 3. Detect an oblique hard wall via its second axial coefficient

At each extreme hard contact, transversality from Experiment 1 makes the axis normal and physical wall normal independent. The two Neumann conditions and continuity give \(\nabla u(p)=0\). The one-sided field has a second-order expansion
\[
 u(p+\xi)=u(p)+\tfrac12\xi^{T} H\xi+o(|\xi|^2),\qquad
 \nabla u(p+\xi)=H\xi+o(|\xi|),
 \qquad \operatorname{tr} H=-k^2u(p).
\]
Here \(H\) is a symmetric complex matrix. This statement at the critical point needs only \(C^2\) regularity of the curve. In a local conformal flattening \(z=F(w)\), \(F'\) is nonzero and Hölder continuous up to the wall, by the same flattening used in [the contact proof](hard.md). Even reflection of \(u\circ F\) and \(k^2|F'|^2\) gives a weak equation on a disk with Hölder potential. Interior regularity for Poisson's equation gives a second-order Taylor expansion there. Pull it back using \(F(w)-F(0)=F'(0)w+o(|w|)\) and continuity of \(F'\). Since the linear term vanishes, derivatives of \(F'\) are not needed. The similarity \(F'(0)\) gives the stated trace by the transformed equation.

On the outgoing ray \(\partial_y u=0\), so \(H_{yx}=0\). If \(\tau\) and \(\nu\) are the unit tangent and normal of the true wall at \(p\), expansion of its Neumann trace along arclength gives \(\nu^TH\tau=0\). For a tilted tangent, \(\sin\beta\cos\beta\ne0\); these two conditions force \(H\) to be scalar. Its trace then fixes its value, giving the necessary complex coefficient identity
\[
 g(t)=g(0)\big(1-k^2t^2/4\big)+o(t^2).
\]
Any violation at either extreme endpoint forces \(D=\sigma D\). If \(g\) extends analytically through the endpoint, the tilted alternative requires \(g'(0)=0\) and \(2g''(0)+k^2g(0)=0\). Furthermore, any projection that vanishes at \(p\) has leading order \(n\ge3\) in this tilted case, with \(\sin(n\beta)=0\), by the one-sided harmonic expansion and the two Neumann traces. For example a nonzero quadratic leading term of such a projection excludes the tilted alternative.

**What worked.** The Hessian is diagonal in both the axial and wall frames, a stronger restriction than vanishing of the first axial derivative. **Where it stops.** The local even Helmholtz field \(J_0(kr)+iJ_3(kr)\cos(3\theta)\) has homogeneous Neumann data on the axis and on the two tilted lines at angles \(\pm\pi/3\). Its value and Hessian meet the displayed identity. Neither local example constructs a competing pair for the prescribed scattering problem.

## Experiment 4. A criterion using the datum without knowledge of the endpoint

The endpoint location is not supplied in Problem 1. Start the scalar axial trace at the right at infinity and continue it leftward on the real line, giving a unique analytic function \(g_+\) on its maximal open right ray \((a,\infty)\). Include \(a\) itself in possible endpoint tests when it is finite, interpreting all jets there by one-sided limits. For every generating candidate, \(p_+\) belongs to this interval or its finite left endpoint: its individual physical trace gives a continuation down to \(p_+\). Proceed independently from left infinity for \(p_-\). For any one fixed datum, all competitors are in a common finite enclosure by the [support-direction estimate](reciprocity-and-confinement.md).

Make a set of possible tilted axis contacts on each continuation. For soft data keep every possible multiple complex zero (or use the two-order divisibility restriction). For hard data keep points obeying the constant-plus-isotropic-quadratic expansion in Experiment 3. On an open continuation interval this last condition just checks two complex derivatives. Restrict to the common enclosure if one is known. If the two lists contain no pair with the left position strictly less than the right position, every Jordan candidate is symmetric. In particular an empty list on either side suffices. This is an exact-data certificate; it makes no assumption about the values of the field inside an obstacle being its physical values. Continuation of the ray beyond the actual wall merely enlarges the test set.

The possible symmetry line is itself determined by the data. In original coordinates a mirror \(y=b\) requires
\[
 f(\theta)=e^{-2ikb\sin\theta}f(-\theta).
\]
Two distinct \(b\)'s are impossible since the measured pattern is analytic and nonzero on an open set for a nonempty obstacle. If \(f(0)\ne0\), the only possible value is \(b=i f'(0)/(k f(0))\); it must be real and the full identity still needs verification. Even if one only uses analyticity and order \(n\) of a zero at \(\theta=0\), symmetry forces \(n\) even and \(b=i f^{(n+1)}(0)/(k(n+1)f^{(n)}(0))\).

**What worked.** The proof needs one good end of the illuminated line. It tolerates an unknown obstacle location, nonconvex geometry, and any frequency. Physical symmetry in the low-frequency hard case also follows from the [global phase inclusion](hard-low-frequency-ovals.md) for any fixed shape: its reflected candidate is contained in it, and reflection preserves area. **Where it stops.** The radiation condition has not excluded the simultaneous degenerate endpoints at both ends of the axis. Analytic continuation from noisy far-field data is unstable; this is a test of identifiability with exact values.

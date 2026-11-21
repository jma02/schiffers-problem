# A one-wave inclusion test for a small sound-hard obstacle

In three dimensions let the true obstacle \(D\) be star-shaped about \(c\in D\), with \(D\subset B(c,a)\) and \(ka\le 10^{-3}\). Fix any one incident direction. Then every admissible sound-hard obstacle \(D'\) with the same full complex far field satisfies
\[
D'\subseteq D.
\]
If \(D'\) is star-shaped about any of its points, then \(D'=D\). In particular two convex candidates are distinguished if one satisfies the stated size bound around an interior point. Neither a size bound nor a prescribed center is needed for the competitor. There is also an unrestricted-competitor conclusion when the true boundary has no open real-analytic patch, by the reverse inclusion in the [exposed-patches argument](exposed-patches.md). The explicit constant is a sufficient one.

## Experiment 1. A uniform estimate independent of curvature and boundary area

Translate to \(c=0\), divide lengths by \(a\), and remove the incident constant phase. Write \(t=ka\), \(I=e^{itx\cdot d}\), \(u=I+w\), and \(\Omega=B_2\setminus\overline D\). For \(v\in H^1(\Omega)\) define \(M=\int_\Omega |v|^2,\ P=\int_\Omega|\nabla v|^2,\ S=\int_{\partial B_2}|v|^2,\ X^2=P+S/2\). The divergence theorem applied to \(x|v|^2\) gives
\[
3M\le 2S+4\sqrt{PM},\qquad M\le \tfrac43 S+\tfrac{16}9P\le\tfrac83X^2.
\]
The omitted inner-boundary term is \(-\int_{\partial D}(x\cdot\nu_D)|v|^2\le0\).
For the outgoing Dirichlet-to-Neumann map \(T_t\) on \(\partial B_2\), its radial multipliers satisfy \(\Re(t h_\ell'(2t)/h_\ell(2t))\le-1/2\), because \(s^2|h_\ell(s)|^2\) is decreasing in the non-strict sense for every spherical Hankel mode. [Modal proof](one_sided_small.md)
Consequently the real part of the truncated Helmholtz form is at least \(X^2-t^2M\ge X^2/2\).

Use the radial function \(\eta=0\) on \(r\le1\), \(\eta=3s^2-2s^3,\ s=r-1\), on \(1<r<2\), and \(\eta=1\) beyond. Put \(b=1+\eta(I-1)\) and now take \(v=u-b\). This has zero inner Neumann data, homogeneous outgoing data on the outer sphere, and forcing \(-(\Delta+t^2)v=f=(\Delta+t^2)b\). In \(\Omega\),
\[
f=t^2(1-\eta)+2\nabla\eta\cdot\nabla I+(\Delta\eta)(I-1).
\]
Here \(|I-1|\le2t,\ |\nabla\eta|\le3/2,\ |\Delta\eta|\le9\), giving \(|f|\le22t\). The cutoff is \(C^1\) with bounded weak second derivatives. As \(\sqrt{|B_2|}<6\), testing with \(v\) gives \(X^2/2\le132t\sqrt M\). In particular
\[
\|\nabla v\|_2\le432t,\quad \|v\|_2\le704t,\quad
\|\nabla w\|_2\le460t,\quad\|w\|_2\le720t.
\]
For the last two estimates use \(w=v+b-I\), \(|b-I|\le2t\), and \(|\nabla(b-I)|\le4t\).

**What worked.** Comparing the total field with a function that equals one around the obstacle eliminates all forcing on the unknown inner surface. Star-shapedness enters the energy bound only through the sign of \(x\cdot\nu_D\).

**Where it stops.** A reentrant cavity reverses this sign on part of its boundary. The displayed estimate gives no shape-independent norm bound in that geometry.

## Experiment 2. Use the field to enclose the competitor

Use the outgoing Green representation for \(\eta w\), integrating the cutoff Laplacian once by parts. Up to a common sign the integral for \(w(x)\) is \(\int\nabla\eta\cdot(\Phi\nabla w-w\nabla_y\Phi)\), with \(\Phi=e^{it|x-y|}/(4\pi|x-y|)\). Integration is over \(1<|y|<2\). The identity holds distributionally since the cutoff and its first derivatives vanish on the inner sphere. Differentiate it for the gradient estimate. For \(|x|\ge100\) take \(s=98\). The kernel, gradient, and operator norm of the mixed Hessian are bounded by \(A_0/(4\pi),A_1/(4\pi),A_2/(4\pi)\) respectively, where
\[
A_0=s^{-1},\qquad A_1=t/s+s^{-2},\qquad
A_2=t^2/s+2t/s^2+2/s^3.
\]
The Hessian bound follows from the radial and transverse eigenvalues of the Hessian of a radial function. By Cauchy–Schwarz and the preceding norms,
\[
|w|\le \tfrac9{4\pi}(460A_0+720A_1)t<4t,\qquad
|\nabla w|\le \tfrac9{4\pi}(460A_1+720A_2)t<0.04t .
\]
Choose three orthonormal \(v_j\) with \(|v_j\cdot d|=1/\sqrt3\). If the rival had a support value at least 100 in a direction \(v=\pm v_j\), its attaining point would have outer normal \(v\) and would be approached from the unbounded common exterior along the outward ray. At that point the known gradient estimate contradicts \(|\partial_v w|=|\partial_v I|=t/\sqrt3\). Thus \(D'\subset B_{174}\). On \(\partial B_{200}\) the common trace satisfies \(\Re u\ge\cos(200t)-4t>0\).

**What worked.** The gradient estimate controls three oblique support directions even when a rival's diameter is initially unrestricted.

**Where it stops.** A Neumann discrepancy lacks the Dirichlet eigenvalue monotonicity used for soft obstacles. The enclosure alone cannot decide inclusion.

## Experiment 3. Propagate positivity and compare the volumes carrying the field

For any star-shaped candidate \(K\) contained in \(B_{174}\), take a star center \(q\in K\). Throughout \(B_{200}\) the function \(h=\cos(t|x-q|)\) is positive, since \(374t<\pi/2\). In three dimensions
\[
(-\Delta-t^2)h=2t\sin(t|x-q|)/|x-q|>0
\]
with the continuous value at \(q\). On the inner boundary of \(B_{200}\setminus\overline K\) its outer normal derivative is nonnegative by star-shapedness. Let \(v\) be the real part of the candidate's field, positive on the outer sphere. Its negative part \(g=\max(-v,0)\) has zero outer trace. Testing the equation gives \(\int(|\nabla g|^2-t^2g^2)=0\). Writing \(g=h(g/h)\) and integrating by parts expresses this left side as
\[
\int h^2|\nabla(g/h)|^2+\int [(-\Delta-t^2)h]\,g^2/h+
\int_{\partial\Omega_K}(\partial_n h)g^2/h.
\]
The strict interior term forces \(g=0\). The strong minimum principle for the nonnegative superharmonic function \(v\), together with the outer trace and connectedness, gives \(v>0\) in the exterior inside \(B_{200}\). This applies to the true \(D\) for every rival, and to the rival when it is itself star-shaped.

Let \(E=\mathbb R^3\setminus\overline D\) and \(G\) be the unbounded common exterior. The true field satisfies the flux identity
\[
t^2\int_{E\cap B_{200}}\Re u
=-\int_{\partial B_{200}}\partial_r\Re u
=t^2\int_{G\cap B_{200}}\Re u.
\]
Here the second equality does not require \(G\) to be Lipschitz. To see this, cut off the common solution's weak equation in \(G\) by a compactly supported smooth test and a function of the distance to \(\overline D\cup\overline{D'}\). Use a cutoff zero for distance \(\le\epsilon\), linear to one at \(2\epsilon\). In the transition layer select any nearest obstacle, whose tubular distance gradient equals its outward normal at the projection almost everywhere on the active distance piece. Both physical gradients extend continuously to their own smooth boundaries and equal the common gradient in \(G\). The normal component at the projected point is zero, so the normal component in the layer is \(o(1)\) uniformly for the fixed pair as \(\epsilon\downarrow0\). The layer volume is \(O(\epsilon)\), being covered by two smooth boundary tubes. Its cutoff error thus tends to zero. Taking radial tests approaching the indicator of \(B_{200}\) gives the displayed identity.

Positivity on \(E\cap B_{200}\) implies that \(E\setminus G\) has zero volume there. If \(D'\) protruded beyond \(D\), it would contain an open set in \(E\), excluded from \(G\), a contradiction. Here both obstacles are interiors of their closures. Thus \(D'\subseteq D\). Positivity for a star-shaped rival gives the reverse inclusion by the same calculation. If the true \(D\) has no open analytic boundary patch, the [hard exposed-patches proof in dimension three](exposed-patches.md) supplies the reverse inclusion without a condition on the rival. For example, convex examples with dense third-derivative jumps in that note can be dilated to meet this radius condition.

**What worked.** A positive real part converts the Neumann flux balance into a one-sided geometric inclusion even for rough intersections of the two exteriors. A positive radial comparison function gives that sign for every star-shaped rival in the recovered ball.

**Where it stops.** A general smaller rival may have a cavity joined to its exterior through a narrow neck. Testing positivity on its exterior would require controlling the mixed problem with a Dirichlet condition on the enclosing sphere and a Neumann condition on the rival. A chamber of fixed volume attached by a narrowing neck permits test functions almost constant in the chamber with arbitrarily small gradient energy. Arbitrary bounded diameter supplies no uniform mixed spectral gap by this route.

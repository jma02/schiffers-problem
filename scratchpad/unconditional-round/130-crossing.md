# The logarithmic term required by a change of phase at a planar crossing

Fix a calibrated traveling plane at any \(k>0\), two matching planar \(C^2\) candidates, and an exposed transverse switch \(p=0\). Write \(u(c)\) for the real combination with coefficient vector \(c\) of the two physical quadratures, using the common calibration on the exterior sector. Consider a room-source relation as in note 127. Its Helmholtz field on the other three sectors equals \(u_1(a)\) and \(u_2(b)\) on the two private fluid sectors. The arguments below also apply to the three-sector field of a null relation between the two buried-wall sources. In each application the pieces have local \(H^1\) extensions up to the vertex. [Room and buried-wall relations](../../finite-list/finite_list.tex) · [Smooth phase transport](127-pair.md)

Suppose \(a\ne b\). Start in the common sector, continue one scalar around the switch using the three-sector field, and return to the common sector. Choose the positive angular orientation and the starting label so its returning germ minus its starting germ is \(h=u(b-a)\). The leading-symbol comparison in the room-source theorem gives the same order and leading polynomial for the starting and returning phases. Two proportional coefficient vectors giving the same nonzero leading polynomial would be equal. Thus \(a,b\) are independent. Let \(m<n\) be the native orders of the starting phase and of \(h\), respectively. They are the two orders of the measured phase space at the switch. Write the leading harmonic of \(h\) as \(\Re(cz^n)\), \(c\ne0\). Both native leading harmonics vanish on the two tangent lines; in particular \(m,n\) are multiples of the denominator of their angle in units of \(\pi\).

Cut in a straight direction strictly in the common sector. The scalar obtained during this one turn, denoted \(v\), has the following expansion away from the cut, uniformly on closed angular subintervals:
\[
 v(re^{i\theta}) =
 H(re^{i\theta})+\frac{r^n}{2\pi}
 \left[\Im(ce^{in\theta})\log r+\theta\Re(ce^{in\theta})\right]
 +O(r^{n+\delta}) .                                                \tag{1}
\]
Here \(0<\delta<1\) can be chosen sufficiently small, \(\theta\) is a continuous lifted argument, and \(H\) is a real Helmholtz germ on a full disk. Its leading harmonic is the native one of degree \(m\). The coefficient \(c\) comes from the actual difference of the two phase vectors. No assumption on further turns, analytic wall regularity, or a finite cover enters.

## Computing the leading jump

Use fixed overlapping angular charts through the private sectors and the common sector. Transversality puts their dilates in the physical domains for all sufficiently small radii. This gives one lifted sector slightly wider than \(2\pi\). Its determinations are bounded. The native phases are bounded near their walls. For the room application the third piece is a Dirichlet eigenfunction on a bounded region, so domination of its Dirichlet heat kernel by the free heat kernel gives an \(L^2\)-to-\(L^\infty\) bound. The buried-wall application uses locally bounded native phases together with a bounded single layer, whose bounded wall densities are integrated against the locally integrable logarithmic kernel on finitely many \(C^2\) arcs.

Apply the inverse Vekua radial transform to \(v\), giving a real harmonic function \(Y=v+O(r^2)\) on this angular sector. The transform is the identity plus \(O(r^2)\) times a radial integral with a smooth kernel, with the same property for its inverse. It commutes with changing angular determination. The punctured-sector transforms and their inversion on bounded determinations are established in [note 98](98-switch-gluing.md).

In the common cone the jump of \(Y\) is the inverse transform of \(h\). There \(h=\Re(cz^n)+O(r^{n+\delta})\); indeed the manuscript's planar second-order crossing theorem gives the next homogeneous term and an \(o(r^{n+1})\) remainder at a \(C^2\) switch. The same error in value holds for the harmonic transform, since its correction to \(h\) has order \(n+2\) on this cone. The gradient error on a smaller cone is \(O(r^{n-1+\delta})\) by the interior harmonic estimate. [Second-order crossing theorem](../../finite-list/finite_list.tex) · [Kenig–Zhao boundary expansion](https://arxiv.org/abs/2107.06324)

The holomorphic function \(D=2\partial_zY\) therefore changes across the cut by \(nc z^{n-1}+O(r^{n-1+\delta})\). Subtract \(nc z^{n-1}\log z/(2\pi i)\), with the branch corresponding to the lifted argument. The residual derivative \(D_0\) has jump \(O(r^{n-1+\delta})\) and satisfies \(D_0=O(r^{-1})\) by the harmonic gradient estimate. The slit Cauchy formula gives
\[
             D_0(z)=A/z+P_{n-1}(z)+O(r^{n-1+\delta})
\]
away from the cut, with one complex polynomial \(P_{n-1}\) for the cut disk. To see the endpoint terms, after rotation expand the slit kernel \(1/(t-z)\) through \(z^{n-1}/t^n\). Every coefficient integral converges. The remainder is bounded by a constant times
\[
             r^n\int_0^R \frac{t^{\delta-1}}{t+r}\,dt
             =O(r^{n-1+\delta}).
\]
The outer-circle contribution is analytic. The integral of \(D_0\) on an inner circle has a finite limit, since differences of two such integrals equal the integral of its integrable jump between the radii. Replacing the inner-circle Cauchy denominator by its value at the center gives an error \(O_z(\epsilon)\) at radius \(\epsilon\), so only \(A/z\) can arise. These estimates allow uniformity on every closed angular interval away from the cut.

Take real parts of holomorphic primitives. The candidate \(\Re(A\log z)\) must vanish: on an open cone in the starting determination \(Y=O(r^m)\), ruling out both radial logarithmic growth and a nonconstant angular term of order zero. The integral of the residual error is \(O(r^{n+\delta})\) up to a common constant, since radial integration converges and the angular variation along radius \(r\) has the same order. Integrating the explicit logarithm gives \(\Re(cz^n\log z/(2\pi i))\) up to an ordinary polynomial. Finally apply the direct Vekua transform. The regular harmonic polynomial becomes a full-disk Helmholtz germ, and the change to the explicit logarithmic term is \(O(r^{n+2}|\log r|)\) on each retained direction range. This proves (1).

## Two observable consequences for \(C^2\) walls

Let \(\tau\) be any of the four oriented wall tangents. Write the degree-\(m\) leading term of \(H\) as \(r^m L_m(\theta)\). Let \(\theta^0_\tau(r)\) be the analytic angular parametrization of the zero branch of \(H\) starting along \(\tau\), available because \(L_m'(\tau)\ne0\). The field \(v\) vanishes on every actual wall arm: the exposed halves have common zero data, and on each buried half it agrees from the adjacent private region with the corresponding native phase. At its polar angle \(\theta_\tau(r)=\tau+O(r)\), (1) gives, after decreasing \(\delta\) if necessary,
\[
 \theta_\tau(r)-\theta^0_\tau(r)
 =-\frac{\Im(ce^{in\tau})}{2\pi L_m'(\tau)}
             r^{\,n-m}\log r+O(r^{\,n-m+\delta}).                    \tag{2}
\]
In particular the coefficient is nonzero on **every** arm and has the same absolute value on all four. Indeed \(\Re(ce^{in\tau})=0\) and \(|L_m'(\tau)|\) is the same at every zero of this single planar harmonic. The \(\theta\)-term in (1) contributes only \(O(r^{n+1})\) to the trace because of that zero. Taylor expansion about the simple angular root gives (2).

* The logarithmic departure in normal displacement is of order \(r^{n-m+1}\log r\). If even one physical arm has an ordinary one-sided Taylor polynomial through degree \(n-m\) in its tangent-coordinate graph, with remainder \(O(r^{n-m+1})\), the relation must be uniform. This includes one-sided \(C^{n-m,1}\) regularity and excludes an analytic one-sided arm from supporting a nonuniform jump. It also applies to rougher individual arms that simply lack the specific logarithmic asymptotic (2). For the orders \(2,4\), a bounded cubic remainder after the quadratic on one arm already suffices.
* Only one measured radial trace is needed for another test. Choose a ray of the common cone on which \(\Im(ce^{in\theta})\ne0\). This choice uses only the phase line of higher order, so its unknown real scale is immaterial. Every lower-order native phase is a nonzero multiple of the starting one plus a multiple of \(h\). Thus if **one** lower-order phase on this ray is a polynomial through degree \(n-1\) plus \(O(r^n)\), all room coefficients across the switch must agree. This uses the known exterior germ, and works when the proposed rival has only \(C^2\) regularity.

Either test replaces a smooth edge in the room graph of [note 127](127-pair.md), giving the same rank and global buried-wall mode exclusions whenever the passing edges span that graph. The tests apply to several proposed configurations at once when the same exterior germ and switch are involved.

## Transport around the whole room graph

Even if every switch permits the logarithm, its *measured coefficient* fixes the change in the phase vector. Use the physical real coefficient plane at every room. Orient an edge by a positive local turn from its first private room to the second through the interior of the join, starting and ending in the common sector. Fix a nonzero higher-order coefficient vector \(h_p\) and an independent lower-order vector \(e_p\); put \(\Re(c_p z^n)\) for the leading harmonic of \(u(h_p)\). On a common-sector ray with \(\Im(c_p e^{in\theta})\ne0\) form the coefficient \(\ell_p\) from the measured \(u(e_p)\) by the asymptotic
\[
       u(e_p)(re^{i\theta})=P_{n-1}(r)+\ell_p r^n\log r
                                           +O(r^n).
\]
The polynomial of degree at most \(n-1\) and the coefficient are unique. Failure of this asymptotic at even one such switch excludes every nonzero global room relation. Indeed in the nonuniform case (1) gives it for every lower-order phase; a nonzero uniform relation at the switch glues its scalar phase across the full disk, as in note 127. The scalar nodal branch theorem then makes both planar walls analytic, and the two complex native fields extend there, giving the asymptotic with \(\ell_p=0\). No nonzero global room relation can have zero vector in a room, by continuation of its global Dirichlet mode.

Whenever the coefficient exists define
\[
 S_p(Ae_p+Bh_p)=Ae_p+(B+\eta_p A)h_p,\qquad
             \eta_p=\frac{2\pi\ell_p}{\Im(c_p e^{in\theta})}.
\]
Each relation has \(a_{\rm end}=S_p a_{\rm start}\). For a nonuniform edge write \(a_{\rm end}-a_{\rm start}=t h_p\), so (1) has \(c=t c_p\). In the starting phase the measured radial logarithmic coefficient equals \(A\ell_p\), proving \(t=\eta_p A\). The ending phase differs by \(u(t h_p)=O(r^n)\), so the radial coefficient is independent of the chosen side of the cut in the common cone. For a uniform edge the analytic extension just proved gives \(\eta_p=0\). In particular an edge with \(\eta_p\ne0\) cannot carry an input in the line \(\mathbb Rh_p\). The comparison also requires the quotient defining \(\eta_p\) to agree on every usable ray at that switch.

The real determinant-one matrices \(S_p\), inverted on reverse traversals, now prescribe all coefficient vectors from a single starting room. A nonzero relation requires a common fixed vector for the cycle products based there. A single product with trace different from two excludes all such relations and forces the \(2s\) physical radiation columns to be independent. A fixed vector returning through a nonzero shear in its own fixed line is also ineligible. For example, in a two-room graph, if two switch transitions directed from the same room to the other have the same higher-order line but are different shears and at least one is nonidentity, their only common inputs giving the same output lie on that higher-order line. No nonzero relation survives. This compares the actual sizes of the changes even when the leading-symbol kernel lines at the two switches coincide. With all room multiplicities equal to two, any such failed cycle together with one global Dirichlet mode of the join vanishing on its buried walls rules out the proposed configuration for the measured column.

The logarithm and its sign can be checked with the equation at the same positive \(k\). On the angular cover let \(G_\nu=2^\nu\Gamma(\nu+1)k^{-\nu}J_\nu(kr)e^{i\nu\theta}\). Both \(G_\nu\) and its order derivative satisfy Helmholtz there. The real scalar \(\Im G_m+\Re[c\,\partial_\nu G_\nu|_{\nu=n}/(2\pi i)]\) acquires precisely \(\Re(cG_n)\) in one turn. The Bessel series gives exactly the leading logarithm in (1). Taking \(c=-i\) makes the jump vanish along the tangent rays of \(\sin(n\theta)\), while its companion's bent zero arcs need not be zeros of the jump. This local check supplies no scattering pair.

The positive integer \(n-m\) is at least two at a transverse switch. A nonzero \(r^{n-m+1}\log r\) departure is therefore compatible with bare \(C^2\) regularity. The calculation does not establish that both physical phases can have the required zero walls and scattering asymptotics in that case, or exclude crossing pairs with no silent room relation.

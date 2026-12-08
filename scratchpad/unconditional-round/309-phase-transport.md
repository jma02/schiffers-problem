# How much scattered pressure must cross a slab between two phase measurements?

Fix one sound-soft obstacle, one incident plane \(p(x)=e^{ikd\cdot x}\), and its physical total field \(U=p+w\). Suppose \(C\) is a bounded connected component of \(\{U\ne0\}\) in its exterior. Its field has zero Dirichlet trace. A collision on the finite list forces such a chamber for at least one candidate. All the observations below must belong to the same continued field in the same proposed chamber. The statements hold in every dimension \(n\ge2\). [Finite-list witness](../../finite_list_short.tex)

For a planar true obstacle with \(kR\le2.367\), a possible second obstacle has two exposed wall contacts more than \(6.20/k\) apart. The five-mode count forces their inward neighborhoods into the **same** chamber of the true field. The derivatives at both walls then give positive-flux measurements in that chamber. [Two-contact deduction](#the-two-contacts-forced-by-the-planar-list-bound)

## Two measured patches

Use the section where \(U/|U|=e^{is}\), omitting stationary points of the current \(J=\operatorname{Im}(\bar U\nabla U)\). Measure a patch by its flux \(\int |J|\,dS\). The total flux \(\Phi\) of a complete section is the same at every phase.

Take two patches at phases \(s\) and \(s+\pi\), of fluxes \(a,b\), respectively. Suppose the first lies in \(d\cdot x\le t\) and the second in \(d\cdot x\ge t+2\pi/k\). Let \(S\) be the intervening slab. Then the **physical scattered intensity** must satisfy
\[
 \int_{C\cap S}|w|^2\,dx\ \ge\ \frac{12}{k^2}(a+b-\Phi)_+ .                 \tag{1}
\]
In particular, if the two observations cover the full sections, the right side is \(12\Phi/k^2\). The complete flux can also be eliminated when only patches have been measured.
\[
 \int_C |w|^2\,dx\ \ge\ \frac{12\pi}{\pi+12}\,\frac{a+b}{k^2}.               \tag{2}
\]
An independent upper bound on the available scattered intensity below the relevant right side excludes that chamber. These are spatial sections of a proposed continuation. Two lobes of the far-field pattern alone do not supply them.

## Following the conserved flux

Write \(U=\rho e^{i\theta}\) with locally lifted phase. Follow the current using increasing phase \(s\) as the clock. Almost every trajectory for section flux reaches each subsequent phase, and the flow transports the section measure \(\mu_s=|J|\,dS\) to the next section. This holds even for a chamber with an irregular zero boundary. The underlying argument uses volume preservation for \(J\), a cutoff at small \(\rho\) to exclude escape in finite time almost everywhere, and recurrence in the bounded chamber. It gives a return to the same *phase*, possibly at a different spatial point. [Flow-box and recurrence proof](../return-times-of-the-measured-phase-current.md)

The velocity is \(v=\nabla\theta/|\nabla\theta|^2\). In one turn the change of variables from the flow gives, for nonnegative measurable \(f\),
\[
 \int_s^{s+2\pi}\!\int f(x)|v(x)|^2\,d\mu_\sigma(x)\,d\sigma
       =\int_C f(x)\rho(x)^2\,dx .                                   \tag{3}
\]
Indeed the section density is \(\rho^2|\nabla\theta|\), so coarea supplies the second factor of \(|\nabla\theta|\). The stationary set has volume zero by interior analyticity and independence of the two physical quadratures. The change of variables also holds on a single phase interval and its corresponding sector.

Here the traveling plane supplies an explicit cost. For \(z=\theta-kd\cdot x\) set \(q(z)=\sqrt{1-(\max(0,\cos z))^2}\). Pointwise,
\[
       |U-p|^2\ \ge\ \rho^2 q(z)^2 .
\]
Divide by \(\rho^2\) and minimize \(|1-r e^{-iz}|^2\) over \(r\ge0\). Thus any part of a phase path inside the slab costs at least its flux times \(\int q(s-kd\cdot x(s))^2 |x'(s)|^2\,ds\) in scattered intensity. Equation (3) counts the two half-turn sectors disjointly.

For a slab of width \(D>0\), let \(\ell\) be the phase time available for the crossing. For \(L\ge0\) define \(I(L)=\min_h\int_h^{h+L}q(z)\,dz\). If \(L=2\pi j+r\) with \(0\le r<2\pi\), this is \(j(\pi+2)+2(1-\cos(r/2))\) for \(r\le\pi\) and \(j(\pi+2)+2+r-\pi\) otherwise. An interval centered at a minimum of \(q\) minimizes the residual integral, since \(q\) increases with distance from zero on the phase circle.

For a complete crossing select the subpath between its last hit of the starting face before its first hit of the opposite face. It stays inside the slab and takes time \(\tau\le\ell\). If \(Q'=q\), then
\[
 k\int q(z)d\cdot x'\,ds =\int q(z)\,ds-Q(z_{\rm end})+Q(z_{\rm start}).
\]
Downstream, \(z_{\rm end}-z_{\rm start}=\tau-kD\). For \(kD\ge\ell\) the right side is at least \(I(kD-\ell)\). Upstream the phase difference is \(\tau+kD\). The negative of the right side is at least \(I(kD+\tau)-\tau\ge I(kD+\ell)-\ell\) because \(I\) is 1-Lipschitz. Cauchy–Schwarz gives these lower bounds per unit of crossing flux.
\[
 c_{\rm down}=\frac{I((kD-\ell)_+)^2}{k^2\ell},\qquad
 c_{\rm up}=\frac{(I(kD+\ell)-\ell)_+^2}{k^2\ell}.
\]
For \(kD=2\pi,\ \ell=\pi\), the two estimates give \(4/(\pi k^2)\) and \(16/(\pi k^2)\). Keeping the squared phase weight improves their sum. Write \(z'=1-kd\cdot x'\), so \(k^2q^2|x'|^2\ge q^2(1-z')^2\).

* Downstream, \((1-z')^2\ge-4z'\). The net decrease of \(z\) is at least \(\pi\). The minimum integral of \(q^2\) on an interval of length \(\pi\) is \(\pi/2\). Thus the cost is at least \(2\pi/k^2\).
* Upstream, put \(g=q\sqrt{q^2+4}-q^2\). Completing the square gives \(q^2(1-z')^2\ge 2g(z)z'-4\), including at \(q=0\). Write \(I_g\) for the minimum interval integral as above. Since \(2\max g=2(\sqrt5-1)<4\), the lower bound \(2I_g(2\pi+\tau)-4\tau\) decreases as \(\tau\) grows to \(\pi\). The function \(g\) increases with \(q\), so the minimum over \(3\pi\) contains one full period and a half period centered at a zero of \(q\). On that half period the integral of \(q\sqrt{q^2+4}\) is \(2+5\arctan(1/2)\), by integrating \(\sin z\sqrt{4+\sin^2 z}\) on \([0,\pi/2]\). The other half of a period has \(q=1\). Consequently the upstream cost is at least \([8+20\arctan(1/2)+(2\sqrt5-8)\pi]/k^2\).

The sum of these directed constants is \([8+20\arctan(1/2)+(2\sqrt5-6)\pi]/k^2>12/k^2\). For the last comparison use \(\arctan(1/2)>11/24\), \(\sqrt5>2.23\), and \(\pi<22/7\). In each direction at least \((a+b-\Phi)_+\) units cross, by inclusion–exclusion in the transported section measure. The populations in the two half-turns may differ. Adding the costs proves (1).

Even a short upstream crossing costs positive scattered intensity. Take \(N=\lceil(\ell+kD)/(2\pi)\rceil\), \(\alpha=kD/(4N)\), and let \(B(z)\) equal one if the distance from \(z\) to \(2\pi\mathbb Z\) is at least \(\alpha\), zero otherwise. Then \(q\ge\sin(\alpha)B\). An interval of length \(kD+\tau\le2\pi N\) meets the omitted arcs in total length at most \(2N\alpha\). Use a Lipschitz primitive of \(B\) in the same crossing identity. The unwrapped mismatch \(z\) increases by \(kD+\tau\), whereas \(\int B\,ds\le\tau\). Consequently \(-k\int B\,d\cdot x'\,ds\ge kD/2\). Cauchy–Schwarz gives the additional upstream cost
\[
                   \frac{D^2}{4\ell}\sin^2\!\left(\frac{kD}{4N}\right)>0
\]
per unit of flux, valid also when the previous upstream bound vanishes. The formula uses scalar phase and the component of displacement parallel to the incident direction. Transverse detours are allowed.

Every bounded native chamber has some upstream crossings. The integral of \(J\cdot d\) over \(C\) vanishes by testing the divergence-free zero-extended current with a cutoff equal to \(d\cdot x\) near the chamber. The extension has no boundary flux, by the same amplitude cutoff used for the flow. This analytic scalar cannot vanish throughout \(C\), since continuation through the connected native exterior would contradict \(J\cdot d\to k\) at infinity. Both signs therefore occur on open subsets. A short flow tube through a point with \(J\cdot d<0\) sends a positive-flux patch upstream across two parallel faces in finite phase time. This proves existence. The argument gives no uniform lower bound on that width or flux.

To remove \(\Phi\), put \(M=\int_C|U|^2\), \(W=\int_C|w|^2\), \(V=|C|\). The Dirichlet energy identity gives \(2\pi\Phi=\int_C\rho^2|\nabla\theta|^2\le k^2M\). Also \(M\le2W\). Indeed the earlier plane-wave projection estimate gives \(|\langle U,p\rangle|\le\sqrt{VM/2}\), hence \(W\ge M+V-\sqrt{2VM}\ge M/2\). In (1) use \(W\ge\int_{C\cap S}|w|^2\) and \(\Phi\le k^2 W/\pi\), and rearrange. [Plane-wave projection estimate](../scattered-energy-cost-of-a-finite-list-split.md)

## The two contacts forced by the planar list bound

Assume \(kR\le2.367\) and a distinct smooth rival exists. The planar enclosure gives a polygon with at most five Dirichlet modes through \(k^2\) containing both solids, and two rival support points more than \(6.20/k\) apart. Both points lie strictly outside the true disk, with their outer sides exposed to the unbounded common exterior. **Both adjacent wall arcs lead into the same bounded nonzero chamber of the true field on the rival's material side.** [Five-mode enclosure and opposite support lines](../../finite_list_short.tex)

Indeed the true field is defined through each of these arcs and vanishes there by exterior agreement. At every regular point of the field on the arc, a small open collar just inside the rival has nonzero true field. Its nonzero component cannot enter the unbounded common exterior \(G\). At frontier points of \(G\) in the true fluid the true field vanishes, since such points are on the rival wall and are approached from \(G\). The complement of the closed polygon belongs to \(G\), so each such component lies in the polygon. On each component the two independent real quadratures are Dirichlet modes at \(k^2\), with a positive ground state strictly below them. If two components occurred, their six zero-extended trial modes would contradict the five-mode count. This argument works for all regular subarcs near the two contacts, including when a support point itself is critical.

These arcs yield actual positive-flux patches. An open subarc with identically zero complex conormal would give zero Cauchy data, contradicting the incident plane by unique continuation. Near a point of nonzero conormal the arc is analytic by the implicit function theorem applied to a real quadrature. In local arclength \(t\) and inward normal distance \(h\), let \(a_0(t)=\partial_h U(t,0)\ne0\) and \(\beta(t)=\arg a_0(t)\). The function \(\beta\) cannot be constant on an open interval. Otherwise the corresponding imaginary quadrature has both zero trace and zero conormal on that interval. Its continuation would vanish throughout the true exterior, contradicting the nondecaying imaginary quadrature of the incident plane at infinity. Shrink to a point \(t_0\) with \(\beta'(t_0)\ne0\). The phase of \(U/h\) is smooth there and agrees with the native phase for \(h>0\). Its derivative in \(h\) at the wall vanishes because the Helmholtz equation with zero boundary values gives \(\partial_{hh}U(t,0)\) as a real curvature multiple of \(a_0(t)\). The section of phase \(\beta(t_0)\) thus enters transversely along \(t=t_0+O(h^2)\). For its portion between distances zero and \(H\), integration of \(|J|=\rho^2|\nabla\theta|\) gives
\[
            \mu_{\beta(t_0)}(P_H)
            =\tfrac13 |a_0(t_0)|^2|\beta'(t_0)| H^3+O(H^4).
\]
Select regular portions at each wall with distinct phases and keep \(H\) small enough that the two patches are still more than \(6.20/k\) apart. The strictly positive coefficients can be obtained from derivatives of the native field continued from outside the true disk.

For any two such patches of flux \(a,b\), Euclidean separation \(D\), and phase gap \(0<\ell<2\pi\), put \(H_D=D^2(1/\ell+1/(2\pi-\ell))\). On the two routes each unit of flux visiting both patches must travel at least \(D\). Equation (3) and Cauchy–Schwarz give \(M\ge H_D(a+b-\Phi)_+\). Substituting \(\Phi\le k^2M/(2\pi)\), \(W\ge M/2\) and \(H_D\ge 2D^2/\pi\) yields
\[
 k^2\int_C|w|^2\,dx\ \ge\
  \frac{\pi(kD)^2}{\pi^2+(kD)^2}(a+b)
 \ >\ \frac{\pi(6.20)^2}{\pi^2+(6.20)^2}(a+b).
\]
The last coefficient is \(2.499768\ldots\). This bound uses ordinary distance and applies at the forced contacts regardless of their orientation. The slab-localized estimate (1) uses the stronger directional and phase hypotheses stated there.

Membership in the same chamber does not by itself send positive flux from one patch to the other. The intersection bound in the transport proof is positive when \(a+b>\Phi\). For smaller patches the last intensity inequality can already follow from the single-section budget. For example, on the annular mode below, current trajectories have constant radius. Two positive-flux patches on different sections occupying disjoint radial intervals exchange zero flux. This example tests the local inference; the annular mode has a different incident illumination.

There is a way to verify a connection when a longer wall arc is accessible. Suppose the two marks lie in the interior of one compact regular analytic zero arc with a nonzero conormal and a strictly positive arclength derivative \(\beta'\) throughout, using a common inward collar in \(C\) and orienting arclength along the phase increase. Suppose the two phases increase by \(\ell\in(0,2\pi)\) along this arc. In the collar choose the stream function \(\psi\) with wall value zero and normal derivative equal to the tangential current (fix its sign accordingly). Its expansion is
\[
       \psi(t,h)=\tfrac13 |a_0(t)|^2\beta'(t)h^3+O(h^4).
\]
The positive leading coefficient has a positive minimum along the compact arc. The normal derivative is positive for all sufficiently small \(h>0\), so each sufficiently small height \(\sigma>0\) gives a single graph \(h(t,\sigma)\) along the arc. These graphs are streamlines. Near the two interior marks the phase sections are transverse, and each intersects every sufficiently small graph. The conserved flux between stream heights zero and \(\delta\) is exactly \(\delta\). If this interval of heights is certified and the patch separation is \(D\), equation (3) gives \(M\ge\delta D^2/\ell\) from this route alone, even for small patches. The opposite-support theorem does not supply such a connecting wall arc or a uniform \(\delta\).

## What the spatial motion measures

There is also an exact interpretation of (3) using the full sections. Write \(\mathcal W^2(\mu,\nu)\) for the minimum of \(\int |x-y|^2\,d\gamma\) over couplings of equal finite measures, keeping their original flux normalization. Then
\[
 M=\sup_{s_0<\cdots<s_m=s_0+2\pi}
       \sum_{j=0}^{m-1}\frac{\mathcal W^2(\mu_{s_j},\mu_{s_{j+1}})}
                                   {s_{j+1}-s_j}.                       \tag{4}
\]
The actual flow supplies a coupling on each interval. Cauchy–Schwarz and (3) bound every sum above by \(M\). For the reverse bound, normalize by \(\Phi\). The flow and (3) give an absolutely continuous Wasserstein curve solving the continuity equation with velocity \(v\). At almost every phase the velocity is the minimum-norm one. In fact for any smooth cutoff \(\chi\) compactly supported in the nonstationary part of \(C\), the gradient of \(\chi\sin(\theta-s)/|\nabla\theta|^2\) equals \(\chi v\) on the section. Exhausting that region puts \(v\) in the \(L^2(\mu_s)\) closure of smooth gradients. The squared metric speed is therefore \(\int |v|^2d\mu_s/\Phi\). Integrating, using the partition characterization of the energy of an absolutely continuous metric curve, and restoring \(\Phi\) proves (4). At exceptional phases use the continuous section representative given by the flow. [Ambrosio and Gigli, Theorem 2.29 and tangent velocities](https://iris.sissa.it/bitstream/20.500.11767/15116/1/users_guide-final.pdf#page=45)

As a check, a planar annular mode \(U=R(r)e^{im\varphi}\) with \(R>0\) between Dirichlet walls and integer \(m\ge1\) has \(m\) equal radial rays on every section. Between nearby sections rotation through the shortest angle at unchanged radius minimizes squared displacement. The scalar product of two endpoint directions is at most the cosine of that angle, and Cauchy–Schwarz bounds the integral of the product of radii by their common second moment. For \(N\ge4\) equal phase intervals, the sum in (4) is exactly \(M[\sin(\pi/(mN))/(\pi/(mN))]^2\). The accompanying check compares optimal assignments for the angular modes with this formula, verifies the cubic flux asymptote at a Dirichlet wall, and tests the directed crossing estimates on 108 paths with changing speed and direction. [Numerical check](309-phase-transport.py)

**Distance from uniqueness.** A last planar rival through \(kR=2.367\) must pass the two-contact test, and both positive-flux patches are forced for that rival. Their sizes depend on its native wall derivatives. The present argument gives no lower bound on those fluxes large enough to exceed the available scattered intensity. At arbitrary size the spectral count can also allow the two contacts to lead into different chambers. The explicit uniqueness radius remains \(2.3005/k\). [Existing uniqueness bound](304-native-radius.md)

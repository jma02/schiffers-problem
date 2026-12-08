# A winding loop forces one large region of strong scattering

Use a unit traveling incident plane \(p\), the physical scattered field \(w\), and a bounded nonzero chamber \(C\) of \(U=p+w\). Let \(\gamma\subset C\) be a closed path on which \(U\) winds nontrivially about zero and \(\min_\gamma |U|\ge r>0\). The phase of \(\bar pU\) has the same winding, so at some point of the path \(\bar p U\) is real and at most \(-r\). There \(|w|\ge 1+r\). The scattered amplitude equals one on the chamber wall in the Dirichlet trace sense.

Let \(D\) be the connected component of \(C\cap\{|w|>1\}\) containing this point. For every \(1\le s<1+r\), in every dimension \(n\ge2\),
\[
 k^n|D\cap\{|w|>s\}|
    \ \ge\ \omega_n\!\left[\Phi_n^{-1}\!\left(\frac{s}{1+r}\right)\right]^n
    \ \ge\ \omega_n\!\left[2n\left(1-\frac{s}{1+r}\right)\right]^{n/2}.        \tag{1}
\]
Here \(\omega_n\) is unit-ball volume. The regular radial solution of \(\Delta \Phi+\Phi=0\) with value one at zero is \(\Phi_n(t)=2^\nu\Gamma(\nu+1)t^{-\nu}J_\nu(t)\), \(\nu=n/2-1\). Use the decreasing branch up to its first zero. The right side charges a **single connected component** at level one, independently of the chamber's size, total energy, or the number of other chambers. Every bounded physical chamber has a nonzero-winding loop, with its pressure floor depending on the field. [Winding of the physical phase](../signed-phase-flux-in-scattered-excursions.md)

In fact a **single fixed real quadrature** pays the same cost. Let \(x_0\) be the point on the loop just found and set \(q(x)=-\Re(\overline{p(x_0)}w(x))\). This choice uses one constant microphone clock phase throughout space. Then \(q(x_0)\ge1+r\), whereas the boundary trace satisfies \(q\le1\). Take the component \(D_q\) of \(C\cap\{q>1\}\) containing \(x_0\). Equation (1) holds with \(D_q,q\) in place of \(D,|w|\), and (2) holds with \(D_q,q\) as well. If the phase at \(x_0\) is only known to an accuracy \(\varepsilon\), the same argument uses peak height \((1+r)\cos\varepsilon\) whenever this exceeds one. Either conclusion can be tested by following a single exterior superlevel component.

In two dimensions integrate the last bound over intensity levels. For \(H_0=1+r\), \(1\le s<H_0\) and \(\delta=H_0-s\), it gives
\[
   k^2\int_D(|w|^2-s^2)_+\,dx
             \ \ge\ 4\pi\delta^2\!\left(1-\frac{2\delta}{3H_0}\right).          \tag{2}
\]
For \(0<r\le1\) and \(s=1+r/4\), the right side is at least \(27\pi r^2/16\). This is a lower bound on the integrated **measured intensity above a threshold strictly larger than incident intensity** wherever the branch is available. At \(kR\le2.367\), a hypothetical distinct rival in the finite-list class supplies such a loop with one common positive floor for all native shapes. Taking \(r\) no larger than that floor and one gives uniform constants in (1) and (2). The existing proof of the common floor gives no numerical value for it. [Uniform winding loop at the two-candidate radius](314-superlevel-winding.md)

## Comparing an amplitude peak with the radial solution

More generally fix a base threshold \(\lambda\ge1\), an excursion component \(D\) at that threshold, \(H=\sup_D|w|\), and \(E=D\cap\{|w|>s\}\) for \(\lambda\le s<H\). Apply (1) with \(H\) in place of \(1+r\). To prove this, the zero extension \(Y\) of \(U|_C\) lies in \(H^1_0(C)\). The function \((|Y-p|-s)_+\) vanishes quasi-everywhere off the chamber and is bounded by \(|Y|\). It is locally Sobolev and supported in a bounded set. Restrict it to the components of \(\{|w|>s\}\) within \(D\) and extend it by zero. This gives \(h=(|w|-s)_+\mathbf1_D\in H^1_0(E)\) by the zero-trace characterization and projection onto open components. Also \(H<\infty\), by Dirichlet heat domination for \(U|_C\). This treatment includes rough variational chamber boundaries. [Variational chamber restriction](312-rough-recovery.md)

On \(E\), \(-\Delta |w|\le k^2 |w|\) follows from the Helmholtz equation by differentiating the modulus away from zero. Hence \(h\) is bounded above by the Dirichlet Poisson solution on \(E\) with right side \(k^2(h+s)\), by weak comparison. Let \(B\) be the ball of volume \(|E|\), let \(G_B=(-\Delta^{\rm Dir}_B)^{-1}\), and write \(h^*\) for the decreasing spherical rearrangement of \(h\). Talenti's Poisson comparison gives \(h^*\le k^2 G_B(h^*+s)\). If \(k^2<\lambda_1(B)\), the positive series \(\sum_{j\ge0}(k^2G_B)^j\) converges in \(L^2\) operator norm. Consequently \(h^*+s\) lies below the radial Helmholtz solution in \(B\) with boundary value \(s\). Its center value is \(s/\Phi_n(k\,\operatorname{rad} B)\). Taking essential suprema gives (1). If \(k^2\ge\lambda_1(B)\), the radius of \(B\) already reaches the first zero of \(\Phi_n\) in scaled coordinates. For the elementary bound, express \(\Phi_n\) as the spherical mean of \(\cos(t\omega_1)\) and use \(1-\cos u\le u^2/2\) and \(\operatorname{mean}\omega_1^2=1/n\). Finally integrate \(2v\,|D\cap\{|w|>v\}|\) from \(s\) to \(H_0\) to obtain (2). [Talenti's Poisson comparison](https://numdam.org/item/ASNSP_1976_4_3_4_697_0/)

For the scalar version use the identical positive truncation of \(q-s\). It too is bounded by \(|Y|\) after zero extension. On its positive set \(-\Delta q=k^2q\) gives the Poisson comparison immediately. Neither proof assumes regular level curves or smooth chamber frontiers.

At \(k=1\), the outgoing series for a physical disk of radius three gives \(|w(4.05,0)|\simeq1.029036\) for incidence along the horizontal axis. After rotating the microphone clock to this peak sample, the part above \(1.01\) in its connected excursion has numerical area \(0.434744\); the Bessel comparison gives \(0.233550\) using just the sample height. This illustrates the scalar peak estimate on a physical scattered field. The disk itself has a unique one-wave reconstruction. [Numerical check](317-opposed-check.py) · [One-wave theorem for balls and ellipsoids](../ellipsoids-and-plates-against-arbitrary-compact-rivals.md)

## A second estimate that counts the turns

In the plane suppose \(\gamma\) is a simple closed curve and denote its winding under \(U\) by \(m\ne0\). Use \(0<r\le\min(1,\min_\gamma |U|)\). The two sides of the loop contribute signed pressure-map degrees \(m\) and \(-m\) on the target disk \(\{|z|<r\}\) for \(V=\bar pU\) extended by zero off \(C\). Thus the integral of \(|\det DV|\) above any measurable set \(K\) in that disk is at least \(2|m||K|\). [Signed degrees on the two sides](314-winding-energy.md)

For \(G=V-1\), set \(\ell_\pm+i b_\pm=e^{\pm i\theta}G\), \(s=1+r/4\), and \(A_\pm=\{\ell_\pm<-s\}\cap C\). The real equation in \(C\) reads \(\Delta\ell_\pm=2k\,\partial_d b_\pm\). The negative truncation of \(\ell_\pm+s\) has zero Dirichlet trace since its argument at \(V=0\) is \(s-\cos\theta\ge0\). Testing and integrating by parts therefore gives
\[
 \int_{A_\pm}|\nabla\ell_\pm|^2\le 4k^2\int_{A_\pm}b_\pm^2
                    \le 4k^2\int_C(|w|^2-s^2)_+ .
\]
Choose \(\cos\theta=1-r/8\) and \(K=B(-3r/4,r/4)\) in the complex plane. On \(K\) both projections of \(z-1\) are at most \(-(1+3r/4)\cos\theta+r/4<-s\). The absolute spatial Jacobian of the two projections is \(\sin(2\theta)|\det DV|\). Their product-of-gradients bound, the degree count, and \(\sin(2\theta)\ge3\sqrt r/4\) give
\[
       k^2\int_C(|w|^2-s^2)_+\ \ge\ (3\pi/128)|m|\,r^{5/2}.          \tag{3}
\]
Equation (2) gives the larger charge for a primitive return. Equation (3) retains the number of turns for a loop of high winding and counts the whole chamber. Both use the scattered field under the original traveling illumination.

An upper bound on the intensity excess can be compared with (2) even when part of \(C\) is unobserved. For example, on a subcritical reporting disk of area \(V_B\), suppose the proposed trace assignment gives \(\int_{C\cap B}|U|^2\le M_B\). At \(s>1\) its contribution is at most
\[
     \min\{M_B+2\sqrt{V_B M_B},\, s^2M_B/(s^2-1)\}.
\]
This follows by expanding \((1+|U|)^2\) and by maximizing \(((1+x)^2-s^2)/x^2\) for \(x>0\). On the measured part one can integrate the excess over any certified superset of the chamber. Excluding all trace assignments would give uniqueness for that datum. The available global estimates allow an excursion of the required size in a primitive chamber, so these tests give no larger uniform uniqueness radius. [Trace mass budget](317-plane-completion.md)

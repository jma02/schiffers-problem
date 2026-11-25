# A polynomial illumination count depending only on the electrical radius

Let \(n\ge2\). Assume that the true bounded Lipschitz Dirichlet solid \(K\), with connected exterior, fits in a ball of radius \(R\). The competing bounded Lipschitz solid may have any size, shape, placement or number of components, with connected exterior. There is a preset set of
\[
                  C_n(1+kR)^{n^2/(n-1)}
\]
or fewer real plane-wave directions distinguishing the truth from every distinct rival at the given wavenumber \(k>0\). The same directions work simultaneously for all such true obstacles and every center of the containing ball. The constants depend only on dimension, including for trapping obstacles and arbitrarily large Lipschitz constants. A first grid of \(O_n((1+kR)^n)\) directions already confines all matches to a ball about that center of radius \(C_n k^{-1}(1+kR)^{n/(n-1)}\). This gives an explicit polynomial rate in the qualitative [true-radius theorem for arbitrary distinct directions](finite-waves-uniform-in-angular-collisions.md), for a chosen angular grid. For a *fixed smooth* true geometry the [smaller count](logarithmic-angular-grid-for-all-rivals.md) has a constant depending on that geometry.

## Discard at most volume-order many incident combinations

Translate the center to zero and rescale to containing radius one. Write \(Q=kR\) and first suppose \(Q\ge1\). For \(J\) directions use the incident sum \(F_c=\sum c_j e^{iQd_j\cdot x}\) for \(c\in\mathbb C^J\). Let \(u_c=U_c-\chi F_c\) in the true exterior, with \(\chi=0\) on \(B_{3/2}\) and \(\chi=1\) outside \(B_2\). This is an outgoing Dirichlet solution with forcing of norm at most \(C_n Q\sqrt J\|c\|_2\). Extend it by zero into the obstacle and consider it on \(B_4\) with the outgoing Dirichlet-to-Neumann condition.

The real part of the outgoing Dirichlet-to-Neumann quadratic form on the sphere is nonpositive. Indeed its eigenvalues on spherical harmonics are the radial logarithmic derivatives of \(r^{-(n-2)/2} H^{(1)}_\nu(Qr)\). Nicholson's integral for \(J_\nu(z)^2+Y_\nu(z)^2\) has positive weight times \(K_0(2z\sinh t)\), which decreases in positive \(z\). Thus each radial modulus decreases. [NIST DLMF, (10.9.30)](https://dlmf.nist.gov/10.9#E30)

Impose on \(c\) orthogonality of \(u_c\) to all Neumann modes on \(B_4\) below \(2Q^2\). This defines a subspace \(G\) of complex codimension at most \(H\le C_n(1+Q)^n\), by the Neumann count on the fixed ball. For \(c\in G\) testing the variational equation with \(u_c\) gives control of \(\|\nabla u_c\|_2^2+Q^2\|u_c\|_2^2\) by \(C\|(\Delta+Q^2)u_c\|_{L^2(E_K\cap B_4)}\|u_c\|_2\), since \(\|\nabla u_c\|_2^2\ge2Q^2\|u_c\|_2^2\). In particular the scattered field equals \(u_c\) on \(2<|x|<4\) and its \(H^1\) norm there is at most \(C_n\sqrt J\|c\|_2\). Cutting this field off to zero near \(B_2\), and to itself outside \(B_3\), gives the free outgoing representation beyond \(B_3\) with volume source \(g_c\) supported in \(B_3\) and
\[
                    \|g_c\|_1\le C_n\sqrt J\|c\|_2,\qquad c\in G.
\]
All orthogonality conditions concern the actual true fields. They are used to prove injectivity of the preset experiment and need not be computed from observations. [Variational argument and source cutoff](finite-waves-uniform-in-angular-collisions.md)

## More independent incident polynomials than wall data and discarded modes combined

Let \(m=\lceil A_n(1+Q)^{n/(n-1)}\rceil\) with \(A_n\) a sufficiently large dimensional constant. Put \(s=\lfloor m/(8n)\rfloor\) and \(t=m-s\). Take a predetermined angular \(1/(4m)\)-net with \(J\le C_n m^{n-1}\). At a common exterior zero wall near a farthest point of a rival, take a regular analytic wall point \(x\), set \(r=|x|\), and freeze \(N=x/r\). A regular point can be chosen arbitrarily close to a farthest point when the latter is outside \(B_4\), using any one nontrivial real quadrature. The space of order-through-\(m\) jets of all true solutions vanishing on this same wall has dimension at most \(D_m=\binom{m+n-2}{n-1}\). The only free data are the normal derivative and its tangential derivatives through order \(m-1\). Multiplication by the fixed demodulating factor \(e^{-iQN\cdot(z-x)}\) preserves this dimension. [Wall accessibility and jet recursion](logarithmic-angular-grid-for-all-rivals.md)

Consider the space of polynomials \(p\) of degree at most \(t\) restricted to the unit sphere. Its dimension is
\[
             B_t=\binom{t+n-1}{n-1}+\binom{t+n-2}{n-1}>D_m+H .
\]
Indeed the two terms give the two parities. As \(m\to\infty\) their sum divided by \(D_m\) tends to \(2(1-1/(8n))^{n-1}>1\). Increase \(A_n\) to absorb \(H\) and all rounding. Each \(p\) has a unique lift \(p(v)=P_t(v)+P_{t-1}(v)\) with the two terms homogeneous of the indicated degrees. Multiply lower-degree terms by powers of \(|v|^2\) to obtain the lift. Each summand has spherical sup norm at most \(\|p\|_\infty\), by taking the even and odd parts. The sum of absolute coefficients of each summand is at most \((ne)^t\|p\|_\infty\), by real polarization of the symmetric multilinear form.

For each such \(p\) form the polynomial in \(u\)
\[
        W_p(u)=(N\cdot u)^s\,[P_t(u+N)+P_{t-1}(u+N)].
\]
It has degrees from \(s\) to \(m\), coefficient sum bounded by \(C_n^m\|p\|_\infty\), and defines a constant-coefficient functional on the modulated jet by substituting \((iQ)^{-1}\partial_z\) for \(u\). Denote this functional by \(L_p\). Its action on incident term \(j\) is exactly \(v_j(p)=e^{iQd_j\cdot x}W_p(d_j-N)\). Impose the \(D_m\) or fewer linear conditions that \(L_p\) annihilate the common-wall jet space. Impose at most \(H\) more that \(\overline{v(p)}\in G\), where the bar is coordinatewise conjugation. The latter are complex linear conditions after conjugation. The dimension inequality leaves a nonzero \(p\), which we normalize to \(\|p\|_\infty=1\).

There is a dimensional constant \(b>0\) with \(\|v(p)\|_2\ge b^m\). On the fixed cap \(d\cdot N\le-1/2\) one has \(|N\cdot(d-N)|\ge1\), and the supremum of \(|p|\) on that cap is at least \(b_0^t\). For the last estimate, take a great circle through a global maximizing point and \(-N\). Restricted to it, \(p\) is a trigonometric polynomial of degree \(t\). Multiply by \(e^{it\theta}\) and interpolate its resulting ordinary polynomial at \(2t+1\) equally spaced angular points in a fixed short arc around \(-N\). Chord distances are bounded below by a fixed constant times the index difference divided by \(2t\); summing the Lagrange coefficient bounds gives \(C^{2t}\), using \(\sum_j [j!(2t-j)!]^{-1}=2^{2t}/(2t)!\). A great-circle Bernstein bound for \(W_p(d-N)\), of degree at most \(m\), shows the grid samples at least half its spherical supremum. It follows that \(c=\overline{v(p)}/\|v(p)\|_2\) is an admissible unit vector in \(G\), and its incident contribution to \(L_p\) has size \(\|v(p)\|_2\).

## The outgoing contribution is too small in the high-order jet

For any fixed \(L>1\), all \(s\le q\le m\), and
\[
                     r\ge C_n\bigl(1+L+L^2m/Q\bigr),
\]
the largest component of the normalized order-\(q\) derivative of the modulated scattered field at \(x\) is bounded by
\[
          C_n(1+Q)^{C_n}\sqrt J\,(e/L)^q .
\]
Indeed evaluate the free layer with density \(g_c\) on a complex coordinate polydisk of radius \(Lq/Q\) about \(x\). The outgoing phase minus \(N\cdot(z-x)\) has imaginary part in absolute value bounded by \(C_n(Lq/Q)(3+Lq/Q)/r\), by the holomorphic square-root expansion at \(x-y\), uniformly for \(|y|\le3\). The distance stays in a fixed sector about the positive axis and comparable with \(r\). Increasing the dimensional radius constant gives a phase cost at most \(e^q\). The factored Hankel amplitude is polynomial in \(Q\) and bounded uniformly for these \(r\). Cauchy's derivative inequality gives \(q!(Lq)^{-q}\le L^{-q}\). This proves the stated bound. [Complex distance estimate and factored Hankel kernel](logarithmic-angular-grid-for-all-rivals.md)

The outgoing contribution to \(L_p\) is therefore at most \(C_n^m(1+Q)^{C_n}\sqrt J(e/L)^s\). Choose \(L\) sufficiently large in dimension \(n\) to make this strictly less than \(b^m\), enlarging \(A_n\) if necessary. The total functional vanishes by its construction, in contradiction with its incident contribution. Thus the whole rival is in a ball of radius \(C_n m/Q\) in normalized length units. This uses \(m/Q\ge1\), and continuity as one takes regular points near the maximizer.

Enlarge the grid up to one more than the Dirichlet count through \(Q^2\) on a slightly larger ball. That count is \(O_n(m^n)\) by scaling and the fixed-ball Weyl bound. The usual common discrepancy-domain restrictions of the distinct plane waves are linearly independent Dirichlet modes, so the enlarged grid identifies the true obstacle. When \(kR<1\) use the same construction with containing radius \(1/k\), so \(Q=1\). Scaling back gives the assertions, including the stated enclosure radius. Enlarging the grid only adds measurements at the same prescribed wavenumber. [Stefanov and Uhlmann, proof of Proposition 1](https://www.math.purdue.edu/~stefanop/publications/obst.pdf)

## Lipschitz walls and discrepancy domains

The Dirichlet trace gives the \(H^1\) zero extension used in the energy estimate. Each real quadrature \(v\) of a total field also extends continuously by zero to its solid. Indeed \(e^{Q\tau}v(z)\) is harmonic in the product exterior with an extra real coordinate \(\tau\). Flatten the Lipschitz graph and reflect the zero-trace solution oddly, reflecting the divergence-form coefficients by the same coordinate reflection. Interior Hölder regularity for bounded uniformly elliptic coefficients yields continuity across the wall. At a farthest point \(p\) of the rival outside \(B_4\), take a small Lipschitz graph chart disjoint from \(K\). Its connected exterior side meets the radial ray escaping outward from \(p\), so the common exterior reaches the whole chart wall. A nontrivial real quadrature of the true total vanishes there. If its gradient vanished on a relatively open wall patch, zero extension from one side would solve the Helmholtz equation across that patch by integration by parts, contradicting unique continuation. At a regular zero, the derivative transverse to the Lipschitz graph is nonzero. Indeed if it were zero, Taylor expansion along the graph in every base direction, using its Lipschitz bound, would force every tangential coordinate derivative to vanish too. The implicit function theorem therefore makes the wall an analytic graph near that point.

For distinct solids \(K_1,K_2\), let \(E\) be the unbounded component of their common exterior. For some \(i\), the bounded open set \((\mathbb R^n\setminus\overline E)\setminus K_i\) contains a ball in the other solid, since each solid is the closure of its interior. Take a connected component \(C\) containing such a ball. Every boundary point of \(C\) lies on \(\partial K_i\) or on \(\partial E\). In the latter case the point lies on at least one solid wall, and the totals agree on approach through \(E\). The continuous total for \(K_i\) thus vanishes on \(\partial C\). For each of its real quadratures \(v\), the truncations \((v-\epsilon)_+\) and \((-v-\epsilon)_+\) have compact support in \(C\) and their difference tends to \(v\) in \(H^1(C)\). This proves \(v\in H^1_0(C)\) for the spectral argument, regardless of the regularity of \(\partial C\). A vanishing linear combination of totals in \(C\) vanishes throughout the connected fluid of \(K_i\) by continuation. Its incident plane-wave sum then decays at infinity. Averaging its squared modulus on a ray with distinct projected frequencies forces every coefficient to vanish.

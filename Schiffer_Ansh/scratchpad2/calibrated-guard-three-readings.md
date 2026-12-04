# An all-size calibrated extremum and its failure on a connected guard

Fix a sound-soft obstacle, one real unit incidence \(d\), frequency \(k>0\) and space dimension \(n\ge2\). Write \(F_J(\omega)=F_J(\omega,d)\), normalize the scattered wave by \(r^{-(n-1)/2}e^{ikr}F_J\), and let \(\gamma\) be the far coefficient of the outgoing fundamental solution for \(-\Delta-k^2\). The solid-to-fluid unit normal defines \(q_J^e=\partial_\nu U_J^e\) for incident direction \(e\). All solids have smooth boundaries and connected exterior. The guard may have several components. Use unnormalized angular surface measure.

## Three independent readings on a free wall

Fix a measured physical complex column \(f\). The following two measured quantities give three real readings:
\[
 b(g)=-g(-d)/\gamma,\qquad
 L_f(g)=-\Re\left\{g(d)/\gamma-2ik\int_{S^{n-1}}\overline{f(\omega)}g(\omega)\,d\omega\right\}.
\]
For every obstacle realizing \(f\), the real derivative of \(J\mapsto(\Re b,\Im b,L_f)(F_J)\) is onto \(\mathbb R^3\) using smooth signed normal variations supported on any prescribed relatively open wall patch. The calibration \(f\) is held fixed through the variation.

Indeed \(\Im\Phi(x,y)=k|\gamma|^2\int e^{ik\omega\cdot(x-y)}\,d\omega\). Conjugating the single-layer formula \(U_J^d=e^{ikd\cdot x}-\int\Phi(x,y)q_J^d(y)\,dS(y)\) shows that the incoming field \(\overline{U_J^d}\) is an outgoing scattering solution for the entire incident wave
\[
 e^{-ikd\cdot x}-2ik\gamma\int\overline{f(-\omega)}e^{ik\omega\cdot x}\,d\omega.
\]
Here \(\int e^{-ik\omega\cdot y}\overline{q_J^d}\,dS=-\overline{f(-\omega)}/\overline\gamma\). The resulting total conormal is \(\overline{q_J^d}\). For an outward speed \(h\), the shape derivative formula \(F'_J(\omega)=-\gamma\int h q_J^d q_J^{-\omega}\,dS\) now gives three respective real derivative densities \(\Re q^2,\Im q^2,|q|^2\), \(q=q_J^d\).

If their real span drops on a patch, it drops on a smaller connected patch on which \(q\ne0\). Such a patch exists by boundary Cauchy uniqueness. Dividing by \(|q|^2\), the points \((\cos(2\arg q),\sin(2\arg q))\) then belong to one line or the relation is trivial. A line intersects the circle at at most two points. Local constancy of \(\arg q\) forces a real projection of \(U_J^d\) to have zero Dirichlet and Neumann data on an open patch. Continuation contradicts the incident traveling wave at infinity. Three signed bump variations and the inverse function theorem give an open neighborhood of these readings. The conjugate quadrature of the forward-plus-integral expression is governed by the optical theorem,
\[
 \Im\left[g(d)/\gamma-2ik\langle f,g\rangle\right]
   =k\|g-f\|_2^2-k\|f\|_2^2.
\]
In particular its first derivative vanishes at \(g=f\).

**Conditional certificate.** If \(D\) is a connected guard and a physical \(f\) attains a certified upper bound on \(L_f(g)\) among all \(J\subseteq D\) with the same complex backscatter, then \(D\) is the only generator of \(f\) inside that guard. For a proper subset \(J\), some relatively open patch of \(\partial J\) is contained in \(D^\circ\): otherwise \(\partial J\subseteq\partial D\) and \(J\cap D^\circ\) is both open and closed relative to the connected \(D^\circ\). A smaller such patch has positive clearance, permits signed variations and contradicts the upper bound via the three-reading submersion. In a finite disconnected guard the same argument leaves only unions of whole guard components, which can be checked separately.

An unconditional upper bound over all subsets which is attained at \(f\) suffices also on a disconnected guard with arbitrary placement of its components. If \(J\subsetneq D\) generated \(f\), choose \(x\in D^\circ\setminus J\) with \(U_J^d(x)\ne0\). Adding a small disjoint sound-soft ball gives uniformly in real receiver
\[
 F_{J\cup B_\epsilon(x)}(\omega)-F_J(\omega)
  =-\gamma C_\epsilon U_J^d(x)U_J^{-\omega}(x)+o(C_\epsilon),
\]
where \(C_\epsilon\) is Newtonian ball capacity in dimensions \(n\ge3\) and \(2\pi/|\log\epsilon|\) to leading order in dimension two. Consequently the increment in \(L_f\) is \(C_\epsilon|U_J^d(x)|^2+o(C_\epsilon)>0\). The same proof applies to \(L_f+\Re(c b)\) with \(|c|<1\). At the guard itself the derivative of \(L_f\) is strictly negative along every nonzero smooth inward speed. [Small-ball response](../scratchpad/soft-masking-inverse-and-frozen-walls.md)

## A smooth connected guard whose three readings lie in the interior

At \(k=1\) in three dimensions there is a bounded smooth connected guard \(D\), with connected exterior, such that **its own three readings are interior points of the three-dimensional range attained by strictly buried balls**. This rules out a universal affine upper support at the true guard using these three readings. Calibration uses the actual full column of the final guard.

Write \(f_a\) for the column of the centered radius-\(a\) ball and \(b_a=f_a(-d)\) for its *raw* backscatter throughout this construction. Choose \(v\perp d\) of length one, put \(g_\rho=F_{B_{17}+\rho v}\), and set
\[
 E_\rho=\big[L_{f_{20}}(g_\rho)-L_{f_{20}}(f_{20})\big]/(4\pi).
\]
The rigorous enclosures below have been rounded outward:
\[
 9.22<E_0<9.23,\quad -3.51<E_1<-3.50,\quad
 2.97<|b_{17}-b_{20}|<2.98,\quad
 8.48<\left.\frac{d}{da}|b_a|^2\right|_{17}<8.49 .
\]
The code evaluates the partial waves \(f_a(\mu)=\sum_{\ell\ge0}(2\ell+1)(S_\ell(a)-1)P_\ell(\mu)/(2i)\) with \(S_\ell=-\bar h_\ell^{(1)}/h_\ell^{(1)}\). For \(E_0\) the modal summand reduces to \(-(2\ell+1)\Im(\bar S_\ell(20) S_\ell(17))/2\). The transverse translation contributes the azimuthal mean \(J_0(\sqrt{1-\mu^2})\). Its Taylor remainder is bounded before Legendre integration. The higher partial waves and radial derivative tails have explicit enclosures. [Arb verifier](canonical_guard_spheres.py) · [Recorded intervals](canonical_guard_spheres.log)

Let \(N\) be a large fixed integer. Start with the disjoint balls
\[
 B_{20}(0)\ \cup\ \bigcup_{j=1}^N B_s(jAv+\tau d),\qquad 2/N\le s\le4/N .
\]
The center separations \(A\) will be chosen large after \(N\). Put \(H=|b_{17}-b_{20}|\). By the small-ball \(s\)-wave expansion \(b_s=-s+O(s^2)\), \(\Re f_s(d)=-s+O(s^2)\). Thus \(N|b_{2/N}|<H<N|b_{4/N}|\) and \(-4.1<N\Re f_s(d)<-1.9\) uniformly over this interval. A continuous branch of \(\arg b_s\) exists. Use two real parameters \(s,p\), \(-\pi/2\le p\le\pi/2\), setting \(2\tau=\arg(b_{17}-b_{20})-\arg b_s+p\).

With \(N\) fixed, the cluster column is
\[
 F_D(\omega)=f_{20}(\omega)+\sum_{j=1}^N
 e^{i(d-\omega)\cdot(jAv+\tau d)} f_s(\omega)+o(1)
\]
uniformly in both parameters and real receivers as \(A\to\infty\). For example, use the combined-field integral equation on translated component surfaces. Its diagonal inverses are uniformly bounded on the fixed compact radius interval, and its off-diagonal kernels and normal derivatives are \(O(A^{-1})\). A Neumann series gives the uniform error. For each \(\rho=0,1\), the satellite terms pair to \(o(1)\) with \(g_\rho\) in the angular inner product, by angular oscillation on the sphere. The smooth amplitudes belong to a compact family and \(\tau\) stays bounded.

After multiplication by a constant unit complex number, \(F_D(-d)-b_{17}\) therefore approximates \(N|b_s|e^{ip}-H\) uniformly. The latter has degree one on the parameter rectangle about zero. The two horizontal edges have nonzero imaginary part and the two vertical edges have magnitudes that cannot equal the target. Interpolating the radial function by the increasing linear function of \(s\) with the same endpoints gives degree one without a monotonicity assumption on \(|b_s|\). This degree persists for large finite \(A\).

Moreover \(L_f(f)=-4\pi\Re f(d)\) in this normalization. The forward value of the translated \(g_\rho\) is independent of \(\rho\). Thus the calibrated excess after adding the satellites is, for both endpoints,
\[
  \big[L_{F_D}(g_\rho)-L_{F_D}(F_D)\big]/(4\pi)
     = E_\rho+N\Re f_s(d)+o(1).
\]
Its signs are strictly positive at zero and strictly negative at one, uniformly over the entire parameter rectangle.

To make the guard connected, with \(N,A\) now fixed, join the balls by a chain of arbitrarily thin smooth tubes. Use the segments connecting the central and consecutive satellite centers, round the attachments outward, and keep every ball inside the resulting guard. This can be done continuously in \(s,p\) with no cycles or enclosed chambers. The far fields converge uniformly on the parameter rectangle to those of the disconnected clusters as tube thickness tends to zero. For a direct compactness argument, take any sequence of parameters, pass to their limits and enclose all domains in a fixed reporting ball. The limiting tube axes form a finite rectifiable tree of line segments of zero \(H^1\) capacity in three dimensions, by logarithmic transverse cutoffs. The smooth ball limits impose their zero trace on every weak Sobolev limit. Smooth test functions supported away from the limiting balls and axes are admissible eventually, and are dense in the limiting zero-Dirichlet space by those capacity cutoffs. Thus the outer-truncated spaces converge in the two Mosco directions. The fixed outgoing Dirichlet-to-Neumann condition, the Gårding estimate and uniqueness of the limiting exterior problem imply convergence on the common free reporting annulus (normalizing an unbounded-energy subsequence would contradict outgoing uniqueness and the Gårding estimate). Interior regularity there gives convergence uniformly in the far-field angle. This sequential argument is uniform in the compact parameters. Fix a positive tube thickness so small that the boundary degree and both endpoint signs persist.

We can require a real-analytic guard diffeomorphic to a closed ball. Joining a tree of disjoint three-balls along single disks on their boundaries gives that topology. For the fixed tube thickness choose the wall smoothings smoothly in the compact parameters, take signed defining functions in a common-width tubular neighborhood, and continue them as positive and negative constants away from it. Gaussian convolution in the spatial variables gives real-analytic defining functions converging uniformly in \(C^2\), also continuous in parameters. Their zero sets are small normal graphs by transversality, and have no additional components because the original defining functions are bounded away from zero outside the common tubular neighborhood. The exterior integral equations are stable under this uniform smooth convergence. A single sufficiently small convolution width therefore preserves the degree about zero, the strict excess signs and the inclusion of the fixed ball \(B_{19}\).

The degree now supplies an actual connected analytic \(D\) with \(F_D(-d)=b_{17}\). Set \(f=F_D\). By continuity, some strictly buried ball \(B_{17}+\rho v\), \(0<\rho<1\), matches \(L_f(f)\) as well as \(f(-d)\). To see interiority, allow its radius \(r\) and displacement \(td+\rho v\) to vary near \(r=17,t=0\). The backscatter map \((r,t)\mapsto e^{2it}b_r\) is a local diffeomorphism, by the positive derivative of \(|b_r|^2\). For all these \(r,t\), the two \(\rho\)-endpoint readings still lie on opposite sides of a fixed open interval about \(L_f(f)\). The intermediate value theorem fills the full product neighborhood in all three readings, using only balls compactly inside \(B_{19}\). Scaling transfers this example to any other prescribed positive frequency in dimension three.

**What worked.** Time reversal of the measured column gives an additional real inward-sensitive reading independent of both backscatter quadratures. The rank test is local on every free patch, including partially touching rivals. A global upper bound certifies the full guard, even across missing guard components.

**What failed.** Strict inward sign at the guard does not produce global extremality, even after conditioning on its exact complex backscatter. Two sphere positions, a tunable array and a capacity-zero connecting limit give a connected counterexample. Equality here concerns exactly three real readings. Whether strictly nested arbitrary obstacles can match the complete measured column remains undecided by this experiment. Earlier finite receiver-bank coincidences cover weights fixed before choosing the obstacles. The adaptive weight here depends on the final guard. [Fixed-bank results](../scratchpad/finite-fixed-bank-audit-and-ball-topology.md)

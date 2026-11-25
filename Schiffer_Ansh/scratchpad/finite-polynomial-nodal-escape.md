# Finite polynomial tests for trapped components of a single Helmholtz intensity

Let \(U\) solve \((\Delta+k^2)U=0\), \(k>0\), on a connected open ordinary continuation region \(A\subset\mathbb R^n\), and assume \(U\not\equiv0\). Let \(B\Subset A\) be an arbitrary compact set, with no boundary regularity assumption. Define
\[
 H=|U|^2,\qquad T=|\nabla U|^2+k^2H=\tfrac12\Delta H+2k^2H,\qquad
 \tau=H/T\text{ on }H>0,\quad \tau=0\text{ on }H=0.
\]
For a real polynomial \(p\) put
\[
 Lp=p-\tau\bigl(2k^2p+\tfrac12\Delta p\bigr).
\]
Only the intensity of the one physical field and its Laplacian on \(B\) enter this test. A known complex far-field column determines the exterior germ by the radiation condition and Rellich uniqueness. An ordinary continuation to \(A\) is part of this statement's hypothesis.

**Theorem.** Every connected component of \(\{x\in A:H(x)>0\}\) meets \(A\setminus B\) if and only if there is a real polynomial with rational coefficients such that \(\min_B Lp>0\). The condition includes zeros of arbitrary order. It holds in every dimension.

There is also a complete description of the nonnegative measures supported on \(B\) satisfying \(\int Lp\,d\mu=0\) for all real polynomials \(p\). They form the finitely generated cone
\[
 \mu=\sum_C a_C\,T\,1_C\,dx,\qquad a_C\ge0,
\]
where \(C\) runs over the components of \(\{H>0\}\) contained in \(B\). Its extreme rays are the individual component measures.

## Proof

The function \(\tau\) is continuous through every common zero. The real-analytic nonnegative \(H\) obeys the local gradient inequality \(|\nabla H|\ge c H^\theta\) with \(\theta<1\). Since \(|\nabla H|\le2\sqrt H|\nabla U|\), one obtains \(\tau\le (4/c^2)H^{2-2\theta}\) where \(H>0\) near a zero. In the plane a direct alternative uses a real phase of least vanishing order \(m\). Its leading homogeneous harmonic polynomial has gradient of modulus \(c r^{m-1}\) and \(|U|=O(r^m)\), giving \(\tau=O(r^2)\). [Finite-dimensional analytic gradient inequality, Theorem 1](https://msp.org/gt/2019/23-7/gt-v23-n7-p02-s.pdf)

On \(H>0\) the identity
\[
 T Lp=\tfrac12(p\Delta H-H\Delta p)
\]
holds. If \(C\Subset A\) is a component of \(\{H>0\}\), each real quadrature of \(U\) vanishes on \(\partial C\), and its extension by zero lies in \(H^1_0(C)\). For example truncate the real and imaginary parts separately away from zero inside \(C\). The signed truncations are compactly supported in \(C\) and converge in \(H^1\). Test the Helmholtz equation there with \(p\bar U\) and take the real part. Integrating the remaining \(\nabla p\) term by parts with the zero-extended \(H1_C\) gives \(\int_C T Lp=0\), even for an irregular component boundary. At least one quadrature is a nonzero Dirichlet eigenfunction on \(C\). Faber–Krahn therefore supplies a lower volume bound equal to the volume of the ball of first Dirichlet eigenvalue \(k^2\). Because \(B\) is bounded, it contains only finitely many such disjoint components.

Conversely, let \(\mu\) be a finite nonnegative measure on \(B\) annihilating the polynomial tests. Its tests extend to every \(p\in C_c^\infty(A)\). Indeed extend \(p\) by zero and approximate it in \(C^2\) on a closed box containing \(B\) by polynomials. One construction convolves with a narrow Gaussian, then takes Taylor polynomials of the resulting entire function. On each component \(C\) of \(\{H>0\}\), the distribution \(h=\mu/T\) solves
\[
 \Delta(Hh)=(\Delta H)h,\qquad
 \operatorname{div}(H^2\nabla h)=0 .
\]
Its coefficients are analytic and its leading coefficient is locally positive. Interior elliptic regularity makes \(h\) an analytic density. If \(C\) meets \(A\setminus B\), the density vanishes on an open subset there and hence throughout \(C\).

If \(C\subset B\), either \(h=0\) or the strong maximum principle makes \(h>0\) everywhere on \(C\). In the latter case, test its divergence equation with \(\chi^2/h\) for a compactly supported Lipschitz cutoff. The Cauchy inequality gives
\[
 \int_C H^2\chi^2|\nabla\log h|^2\le4\int_C H^2|\nabla\chi|^2.
\]
The field has bounded first derivatives on a compact neighborhood of \(\overline C\), and \(U=0\) on \(\partial C\). Thus \(H^2\le C_0\operatorname{dist}(x,\partial C)^4\) near that boundary. Choose \(\chi=0\) at distance at most \(\varepsilon\) and 1 at distance at least \(2\varepsilon\), with Lipschitz constant at most \(1/\varepsilon\). The right side is \(O(\varepsilon^2 |C|)\). Exhaustion of \(C\) gives \(\nabla\log h=0\) there. Therefore the restriction of the measure to each such component is a constant multiple of \(T\,dx\).

Subtract those finitely many restrictions. Each is already an annihilator. The remaining nonnegative measure is supported on \(H=0\), where \(L1=1\), so it has zero mass. This proves the cone formula and independence follows from disjoint supports up to null sets.

The subspace of all restrictions \(Lp|_B\) lies in \(C(B;\mathbb R)\). If it misses the open cone of strictly positive functions, separation yields a nonzero positive continuous linear functional annihilating the subspace, hence a nonzero positive Radon measure of the type just classified. If it meets the cone, approximate the finitely many coefficients of its polynomial by rationals. The strict minimum and continuity of \(L\) preserve positivity. This proves the equivalence.

## Finite tests and limits

For degree \(m\) let \(V_m(x)=(Lx^\beta)_{|\beta|\le m}\). A strictly positive certificate of degree at most \(m\) exists exactly when \(0\notin\operatorname{conv}V_m(B)\). If no such certificate exists at this degree, a probability measure on at most \(1+\binom{m+n}{n}\) points in \(B\) satisfies all the degree-\(m\) moment equalities. This follows from compact convex separation and Carathéodory. If the tests fail at every degree, any weakly convergent subsequence of these atomic witnesses is a probability mixture of the actual trapped-component measures above. If there are no trapped components, some finite degree succeeds. The theorem supplies no a priori uniform degree or interval-arithmetic scheme for arbitrary input continua.

Any bounded soft discrepancy room \(\Omega\Subset A\) contained in \(B\) has \(U=0\) on its boundary. Each nonempty native nonzero component meeting \(\Omega\) then lies in \(\Omega\). Thus one positive polynomial excludes **every** such room in \(B\). The converse says that whenever the native nonzero components permit escape from \(B\), the entire topological assertion has a finite polynomial witness in the single observable intensity. A trapped component may have a singular boundary and by itself need not be a physical competitor.

## A single test reaching the native planar wall

Let \(D\) be a bounded planar \(C^2\) sound-soft obstacle with connected exterior, and let \(U\) be its total field for a single incident plane wave. Choose \(R\) enclosing \(D\) large enough that \(|U|>0\) on \(|x|\ge R\). The uniform radiation asymptotics supply such an \(R\). The following are equivalent.

* \(\{x\in E_D:U(x)\ne0\}\) is connected.
* For \(B=\overline{B_R(0)}\cap\overline{E_D}\), a single polynomial \(p\in\mathbb Q[x_1,x_2]\) satisfies \(\min_B Lp>0\), taking \(\tau=0\) on the physical wall.

To check continuity of \(\tau\) at a wall point, flatten its neighborhood conformally. The boundary change of variables and its inverse are \(C^1\) through the wall with nonvanishing derivative, by boundary conformal regularity for \(C^{1,\alpha}\) arcs. Oddly extend each Dirichlet real phase through the flat wall and evenly reflect the bounded scalar potential \(k^2|f'|^2\). The extended phase solves the scalar Schrödinger equation weakly there. A nonzero phase has a finite leading homogeneous harmonic polynomial \(P_m\). The remainder estimate \(o(r^m)\) implies \(\nabla u=\nabla P_m+o(r^{m-1})\) by rescaling and the interior \(W^{2,p}\) estimate for bounded scalar potential, with \(p>2\). A planar nonzero homogeneous harmonic polynomial of degree \(m\ge1\) has \(|\nabla P_m|=c r^{m-1}\). Choose the smallest vanishing order among the nontrivial components. The joint field satisfies \(|U|=O(r^m)\) and \(|\nabla U|\ge c' r^{m-1}\) on the physical side, proving \(\tau=O(r^2)\). [Leading harmonic behavior of planar Schrödinger solutions](https://eprints.whiterose.ac.uk/id/eprint/98568/1/1310.2207v2.pdf)

For the separating measure on the enlarged compact set, use interior tests on \(E_D\). On each bounded component the same cutoff proof holds, including at native wall points since \(U\) vanishes there and is Lipschitz up to the wall. Testing the scalar residual measure with \(L1=1\) also rules out mass supported on the native wall. The exterior of the enclosing circle belongs to a single positive component. All remaining positive components are bounded in \(B\), which proves both directions. The same boundary result holds in every dimension for analytic walls across which the native Dirichlet solution extends analytically, or whenever the native conormal has no zeros on the wall.

## Degree lower bound on an exact Helmholtz field

The ordinary entire field \(U(x,y)=\sin(kx)+i\sin(ky)\) has connected nonzero set and constant \(T=2k^2\). Its zeros form the lattice \((\pi/k)\mathbb Z^2\). On the shifted lattice \((\pi/k)((1/2,1/2)+\mathbb Z^2)\), \(H=2\). Thus \(Lp=p\) on the first lattice and \(Lp=-p-\Delta p/(2k^2)\) on the second.

Assume \(kR\ge\pi\), \(B=[-R,R]^2\), and a polynomial of total degree \(m\) has \(Lp>0\) on \(B\). Normalize \(\|p\|_{L^\infty(B)}=1\) and choose a point of extremal modulus. Each coordinate of that point is within \(\pi/k\) of a coordinate of either relevant lattice inside the box. The one-dimensional Markov inequality on its coordinate segments gives \(\|\partial_j p\|_\infty\le m^2/R\) and \(\|\Delta p\|_\infty\le2m^4/R^2\). At a negative extremum test positivity on the nearest first-lattice point. At a positive extremum use the nearest shifted-lattice point. Writing \(s=m^2/(kR)\), strict positivity in either case requires \(2\pi s+s^2>1\). Consequently
\[
 m>\sqrt{(\sqrt{\pi^2+1}-\pi)kR}.
\]
All of these boxes admit some certificate by the theorem, but its required degree grows with the size in wavelengths. This model uses a finite superposition of real plane waves; it establishes a limitation of the Helmholtz certificate and is not an admissible single-plane scattering counterexample.

The same degree growth occurs under exact one-plane incident and outgoing normalization. At any given \(R\) with \(kR\ge\pi\), take the ordinary field of a point source
\[
 U_L(x,y)=e^{ikx}+a_LH_0^{(1)}(k\sqrt{x^2+y^2}),\quad
 a_L=-\sqrt{\pi kL/2}\,e^{-2ikL+i\pi/4}.
\]
On the square \(|X|,|y|\le R,\ X=x+L\), the real outgoing Hankel asymptotics give \(e^{ikL}U_L\to e^{ikX}-e^{-ikX}\) in \(C^1\) as \(L\to\infty\). Meanwhile all common zeros of \(U_L\) lie on a single centered circle, because \(|H_0^{(1)}(kr)|\) strictly decreases from infinity to zero. The phase of the plane on this circle must equal a fixed constant, leaving just finitely many angular points. The nonzero set in the punctured plane is connected, so a polynomial certificate exists for this square.

For large enough \(L\), the normalized \(k^2\tau\) is at most .01 on the lines \(kX\in\pi\mathbb Z\), and at least .99 on \(kX\in\pi(\mathbb Z+1/2)\), within the square. At an extremum of \(|p|\) displace *only* \(X\) by at most \(\pi/k\) to the suitable line. For a negative extremum the normalized test is at most \(-.98(1-\pi s)+.01s^2\), and for a positive extremum it is at most \(-.98(1-\pi s)+s^2\), whenever \(s=m^2/(kR)\le1/4\). Both are strictly negative throughout this range. Thus \(m^2/(kR)>1/4\) is necessary. This is an exact radiating one-column countermodel to uniform degree. It prescribes the monopole strength and does not assert a passive soft obstacle realizing that source.

**What worked.** Dividing the energy identity by \(T\) removes the spurious Dirac witnesses at stationary common zeros. A boundary cutoff for the positive adjoint density recovers a constant on each trapped component, even at complicated nodal boundaries. **What failed.** The unnormalized polynomial density vanishes at every point with \(U=\nabla U=0\), so a strict test on the whole compact set would spuriously label each such point as a barrier. A bare one-column far-field magnitude is also insufficient input for this proof; it uses the native near-field intensity already determined by the complex measured column.

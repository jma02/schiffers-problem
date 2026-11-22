# Uniform pressure from a missing slab multiplier and full one-wave shadow coverage

Assume that a smooth buried sound-soft solid \(K\Subset D\) shares the single prescribed plane-wave far field of a smooth soft reference \(D\). Write \(U\) for its physical total field restricted to \(\Omega=D\setminus\bar K\), and \(q_i=\partial_{\nu_i}U\) on the two walls, with each normal directed out of its own solid. The common exterior field fixes \(q_D\). The shell trace is zero on both walls; its zero extension lies in \(H^1_0(D)\). The estimates below permit disconnected, trapping, and highly eccentric rivals.

## 1. An exact energy bound for every rival inside a specified slab

Take a unit vector \(e\), \(s=x\cdot e\), and suppose \(K\) lies in \(a\le s\le b\), of width \(w=b-a\). Choose endpoints \(\ell,r\) of the projection interval of \(D\), so \(\ell\le a<b\le r\), \(W=r-\ell\). Put
\[
 f(s)=(s-b)_+-(a-s)_+,\qquad
 P_D=\int_{\partial D} f(s)(\nu_D\cdot e)|q_D|^2\,dS .
\]
Then
\[
 P_D=2\int_{\Omega\cap\{s\notin[a,b]\}}|\partial_e U|^2
             +\int_{\Omega\cap\{a<s<b\}}(|\nabla U|^2-k^2|U|^2).           \tag{1}
\]
Indeed integrate the Helmholtz equation against \(2f(s)\partial_e\bar U+\bar U\) and take real parts. The bulk integrand before using \(f'=0,1\) is \(2f'|\partial_eU|^2+(1-f')(|\nabla U|^2-k^2|U|^2)\). On \(K\) the multiplier's boundary vector vanishes regardless of the normal or of the presence of cavities connected by thin necks. The Lipschitz \(f\) is justified directly by the first-derivative formula or by bounded-derivative smooth approximation. This identity is also valid for each real quadrature and its real polarizations.

One simple consequence follows from the one-dimensional Dirichlet point evaluation inequality \(|v(s)|^2\le (s-\ell)(r-s)W^{-1}\int_\ell^r|v'|^2\le(W/4)\int|v'|^2\). Apply it on all lines to the extended field. For \(k^2wW<4\),
\[
 \|U\|_{L^2(\Omega)}^2\le {W^2P_D\over\pi^2(1-k^2wW/4)} .                  \tag{2}
\]

There is a sharper one-dimensional test. Let \(\lambda\) be the first Dirichlet eigenvalue in \((\ell,r)\) of the form
\[
 B(v)=2\int_{(\ell,a)\cup(b,r)}|v'|^2
                    +\int_a^b(|v'|^2-k^2|v|^2).
\]
Dropping only the nonnegative transverse energy in (1) and slicing shows \(\lambda\|U\|_2^2\le P_D\). The condition \(\lambda>0\) is precisely
\[
 kw < \arctan {2\over k(a-\ell)}+
                      \arctan {2\over k(r-b)},                                  \tag{3}
\]
where a zero outer length contributes \(\pi/2\). Indeed at prescribed endpoint values the exterior intervals minimize their Dirichlet energy by linear interpolation, yielding Robin penalties \(2/(a-\ell)\) and \(2/(r-b)\) on the slab. The first Robin eigenfunction is a positive sine with endpoint angles determined by these two penalties; its first wavenumber \(t\) is the unique positive solution \(tw=\arctan(2/[t(a-\ell)])+\arctan(2/[t(r-b)])\). Strict positivity of the full form is equivalent to \(k<t\), by its compact one-dimensional resolvent. A retained portion on an outer interval with zero trace on the slab has positive energy as well. Since \(x\mapsto\arctan(2/(kx))\) is convex for \(x>0\), the centered slab is the worst placement. The placement-independent sharp test is \(kw<2\arctan(4/[k(W-w)])\). Slabs near a support plane can allow \(w\) of order \(1/k\) even when \(kW\) is large.

The shell modulus inequality gives
\[
           \|q_K\|_{L^1(\partial K)}
                   \le k^2|\Omega|^{1/2}\|U\|_{L^2(\Omega)} .                   \tag{4}
\]
For smooth walls integrate the regularized modulus equation in the shell, or extend by zero and use its distributional Kato inequality; on both boundary components the outward derivative of the modulus is \(-|q|\). The upper bounds in (2) and (3) combine with (4). For \(k^2wW\le 4-\epsilon\) and a fixed classical strictly convex reference in three dimensions the estimate \(|q_D|\le C_D k\) for \(k\ge1\) gives \(\|q_K\|_1\le C_{D,\epsilon} k^3\). The direction and location of the inner slab may vary arbitrarily with \(k\). The measured \(P_D\) can replace its crude supremum at a specified frequency. [Physical current estimate and Kato bound](soft-gaussian-receiver-beam.md)

**What worked.** Vanishing of the multiplier throughout the permitted rival region removes its wall term exactly. Thinness bounds the possible negative Dirichlet energy without imposing a sign on the actual rival normal. The outer obstacle can contain arbitrarily many subfrequency modes. **Limit.** Width in (3) is a sufficient condition for the scattering argument. Failure of positivity in the one-dimensional comparison model does not construct equal physical columns.

## 2. Directional escape with unrestricted thickness and topology

A different sufficient condition is \((s-a)(\nu_K\cdot e)\ge0\) on the rival wall for some direction \(e\) and some \(a\in[\ell,r]\). Directional Rellich with \(X=(s-a)e\) gives
\[
  2\|\partial_e U\|_2^2\le
                 \int_{\partial D}(s-a)(\nu_D\cdot e)|q_D|^2 .
\]
The full Dirichlet zero extension and interval Poincaré again bound \(\|U\|_2\), now with factor \(W/\pi\) for its norm. Thus (4) gives the same \(O_D(k^3)\) budget, without a thickness bound. This covers solids whose vertical sections are intervals meeting a common plane, with arbitrary horizontal footprint, including a torus of revolution about \(e\) and separate flattened components on one level. Their union can have no star center.

More generally let \(X=Ax+b\) be any affine field pointing weakly outward on \(K\), and set \(B=(A+A^\mathsf{T})/2\). The shell identity is \(P_D[X]-P_K[X]=2\int_\Omega\nabla U^*B\nabla U\). If \(B\) is positive semidefinite with largest eigenvalue \(\lambda_+>0\) and unit eigenvector \(e\), one controls \(2\lambda_+\|\partial_e U\|_2^2\), allowing the same test whenever \(\|X\|_{L^\infty(D)}/\lambda_+\) is uniformly bounded. If the minimum strain \(\lambda_-<0\), the lower bound becomes \(2[(\lambda_+-\lambda_-)\pi^2/W_e^2+\lambda_- k^2]\|U\|_2^2\), by \(\|\nabla U\|_2^2=k^2\|U\|_2^2\). A positive coefficient still suffices.

**What worked.** A single coercive directional derivative controls the whole Dirichlet shell field. Full radial star-shapedness and bounded curvature are unnecessary. **Limit.** The general affine test requires a sign on the inner normal. Experiment 1 uses no such sign.

## 3. Full projected sets without planar footprint assumptions

Now let \(D\) be a fixed \(C^\infty\) three-dimensional strictly convex reference with both principal curvatures positive. Denote by \(\pi\) the orthogonal projection onto the plane perpendicular to the prescribed incidence \(d\), and \(S=\pi\bar D\). Suppose a necessary bound for a family of equal-column rivals is \(\|q_K\|_{L^1}\le C(1+k)^M\), with constants uniform in the family. Experiments 1 and 2 supply examples with no star-shapedness assumption. Then for all sufficiently large \(k\), uniformly in the candidate and \(b\in S\),
\[
 \operatorname{dist}(b,\pi\bar K)
 \le C'\left[(\log k/k)^{2/3}
       +\operatorname{dist}(b,\partial S)^{1/4}(\log k/k)^{1/2}\right].       \tag{5}
\]
Lengths are in fixed units. In particular (5) controls the **entire** possibly disconnected or nonconvex projection by \(C'(\log k/k)^{1/2}\), and its shortfall at every silhouette point by \(C'(\log k/k)^{2/3}\). No passage along segments in the projected rival is used. A silhouette point may be fixed before seeing any rival. For that one detector, every member of the family contained in an erosion of \(D\) by a fixed \(\delta>0\) is excluded for all sufficiently large single \(k\): the support plane of \(D\) through that silhouette line leaves distance at least \(\delta\) from the entire erosion. At each \(k\) the measurement is a receiver integral of the original prescribed column.

Here is the proof. Use the normalized Gaussian angular receiver \(B_{k,L,d}\) and reading \(J_D\) from [the exact forward beam](soft-gaussian-receiver-beam.md). On the wall let \(z_-(b)\) and \(z_+(b)\) be the two axial heights. Center the waist at \(p=b+d z_-(b)\), set \(t=\operatorname{dist}(b,\partial S)\), and take
\[
          L=\max\{\sqrt t,(A\log k/k)^{1/3}\},\qquad w=\sqrt{L/k}.
\]
Here \(A\) is a sufficiently large fixed constant. Smooth uniform positive curvature gives the following estimates on the compact shape. Both face heights are uniformly \(1/2\)-Hölder. Their difference is \(\le C\sqrt{\operatorname{dist}(y,\partial S)}\) above \(y\). Each face has projected area density \(\le C(1+\operatorname{dist}(y,\partial S)^{-1/2})\). Indeed near a silhouette point, Morse's lemma with the tangential projection coordinate as a parameter writes the projection normal displacement from its critical value as a positive smooth factor times the squared axial displacement from the critical graph. This gives the two square-root branches and their indicated derivative bounds. Away from the silhouette use the usual smooth graph charts. In particular each face has area \(\le C h^{3/2}\) over any projected disk of radius \(0<h<1\), by integrating the inverse square-root density in boundary normal coordinates. For any \(x\in\bar D\), set \(r=|\pi x-b|,\ z=d\cdot(x-p)\). The height bounds imply
\[
                              z^2\le C(t+r)\le C(L^2+r).
\]

The exact beam obeys \(|B|\le C kL\exp[-c kL\min\{1,r^2/(L^2+z^2)\}]\), with prefactor \(C\) when \(r\ll L\). For \(r\le c_0 L^2\) this gives \(C e^{-c r^2/w^2}\), after selecting a small fixed \(c_0\) using the uniform upper bound on \(L\). For \(r\ge c_0L^2\) it gives \(CkL e^{-c_1 kL^3}\), by monotonicity of \(r^2/(L^2+r)\). Increase \(A\) to dominate the fixed polynomial losses. A dyadic disk decomposition with the preceding area bound gives \(\int_{\partial D}|B|\,dS=O(w^{3/2})\) uniformly. The Melrose–Taylor physical-current approximation of the prescribed traveling wave has uniform error \(O_D(k^{2/3})\). Its error in \(J_D/L\) is \(O(k^{2/3}w^{3/2}/L)=O((kL^3)^{-1/12})=o(1)\). [Taylor, diffraction estimates, §5](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2018/04/diffscat.pdf#page=18)

In the leading term the incident oscillation combines with \(B\) on the illuminated face. The projection Jacobian \(|d\cdot\nu_D|dS=dy\) gives the normalized expression
\[
                {i\over 2\pi}\int_{(S-b)/w} e^{ikz}B(wv,z)\,dv .
\]
For bounded \(v\) belonging to the integration region the illuminated \(z=z_-(b+wv)-z_-(b)\) satisfies \(|z|/L\le C\sqrt{w|v|}/L=o(1)\). In the exact beam formula expand \(\sqrt{(L-iz)^2-w^2|v|^2}\) about \(L-iz\). The exponent remainder is \(O(|v|^4/(kL))\) and the prefactor tends uniformly to one. Hence \(e^{ikz}B(wv,z)=e^{-|v|^2/2}+o(1)\) uniformly on bounded scaled disks. The Gaussian majorant and the superpolynomial-tail estimate to whatever fixed order is needed above control their complements, uniformly in \(b\). The Gaussian mass of \((S-b)/w\) has a strictly positive uniform lower bound for all \(b\in S\): a fixed interior cone at every point exists in this smooth convex plane region. Consequently \(|J_D|\ge cL\) on all of \(S\) at sufficiently large \(k\).

Finally, if \(r\ge g=B_0\sqrt{L\log k/k}\) on all of \(K\), then \(g\le C L^2\) by the definition of \(L\). The monotone exponent bound gives attenuation at least \(c k g^2/L\) when \(g\le c_0 L^2\); the complementary far-zone bound is at least \(c_1 kL^3\). Choose \(B_0,A\) sufficiently large depending only on the polynomial budget and geometric constants. Both yield \(|J_K|/L=o(1)\) using the single-layer representation on the rival. This contradicts equality of the one measured columns and proves (5).

**What worked.** Moving the waist to the illuminated surface keeps the forward response uniformly positive even as an impact point approaches the silhouette. It controls gaps inside an arbitrary projected footprint. For the thin-slab class an explicitly specified receiver excludes all sufficiently buried rivals irrespective of internal chambers and necks. **Limit.** The high-frequency hypothesis is on the fixed positively curved true reference. An unrestricted highly trapping rival of substantial thickness can have arbitrarily large physical conormal; (1) becomes indefinite when the specified slab is too wide.

## 4. All rival slabs up through one half wavelength, with a strict extension

The cutoff in Experiment 1 can be improved from \(k^2 wW=O(1)\) to \(kw\le\pi\), including a positive additive margin in squared frequency. This applies to arbitrary buried soft obstacles. The total outer width, the outer spectrum and every dimension tangent to the rival slab may be large in wavelength units. Write \(P\) for the bounded transverse projection of \(D\) onto \(e^\perp\), and define the explicitly bounded positive number
\[
 \rho=\inf_{\substack{v\in L^2(P)\\\|v\|=1}}
       \int_{\mathbb R^{n-1}}\min\{|\xi|^2,\pi^2/W^2\}
                       |\widehat{\widetilde v}(\xi)|^2\,d\xi ,
\]
with unitary Fourier transform and zero extension. Indeed for any \(\gamma>0\) the fraction of mass in the frequency ball \(B_\gamma\) is at most \((2\pi)^{-(n-1)}|P||B_\gamma|\), by Cauchy–Schwarz. Taking \(\gamma\) to make this at most \(1/2\) gives \(\rho\ge\frac12\min(\gamma^2,\pi^2/W^2)>0\). For all directions \(e\) of any fixed bounded \(D\), a single positive lower bound follows from the containing ball.

Assume \(k\ge1\) and
\[
                    (k^2-\pi^2/w^2)_+\le \rho-\epsilon_0                 \tag{6}
\]
for a fixed \(\epsilon_0>0\). Put \(Q=\|q_D\|_{L^1(\partial D)}\). Uniformly for every \(K\) in the slab giving the measured column,
\[
                         \|U\|_2\le C_{D,\epsilon_0}(1+k)^{(n+3)/2}Q .    \tag{7}
\]
The power here is a convenient upper bound. At \(kw\le(1-\epsilon)\pi\), a slightly sharper estimate \(\|U\|_2\le C_{D,\epsilon}(1+k)^{(n+1)/2}Q\) holds as shown below. Either power suffices for (5). In three dimensions \(Q=O_D(k)\); the resulting uniform \(L^1\) current bound is \(O_D(k^6)\) under (6), and \(O_{D,\epsilon}(k^5)\) under the fractional gap.

Extend the shell field by zero to all space and take a unitary Fourier transform only in the variables \(Y\perp e\), denoting the result by \(u_\xi(s)\). There is an exact signed energy sum
\[
 0=\int d\xi\int_\ell^r (|u_\xi'|^2+(|\xi|^2-k^2)|u_\xi|^2)\,ds,           \tag{8}
\]
by the shell Dirichlet energy equation and Plancherel. Each fiber vanishes at the endpoints in the \(H^1\) sense. When \(|\xi|\le k\) put \(\kappa=\sqrt{k^2-|\xi|^2}\). Outside \([a,b]\) the axial equation \(u_\xi''+\kappa^2u_\xi=\mu_\xi\) contains only the outer source. The measure \(\mu_\xi\) is the pushforward under \(s\) of a signed Fourier-weighted multiple of \(q_D\,dS\), with mass in total variation \(\le C_n Q\), by the boundary jump of the zero extension. Integrating the ODE from the zero field at the corresponding far end yields
\[
            |u_\xi(s)|\le C_n W Q\quad(s\notin(a,b)),
\]
because \(|\sin(\kappa t)/\kappa|\le |t|\), including \(\kappa=0\). Endpoint *values* are included by continuity even if an inner flat wall there produces a derivative jump. Let \(h_\xi\) interpolate the two endpoint values linearly on \([a,b]\) and \(v_\xi=u_\xi-h_\xi\). The aggregate \(L^2\) norms of this low-frequency interpolant and the low exterior restrictions are \(\le E=C_D k^{(n-1)/2}Q\), since \(|B_k^{n-1}|=O(k^{n-1})\) and \(w\le W\).

The high band \(|\xi|>k\) in (8) has energy at least \((\pi^2/W^2)\int|u_\xi|^2\) by ordinary axial Poincaré. In each low-frequency interior interval, \(\int|u_\xi'|^2\ge\int|v_\xi'|^2\) because the cross term with constant \(h_\xi'\) vanishes. Bound this below by \(\beta\int|v_\xi|^2\), where \(\beta=\min\{\pi^2/w^2,k^2+1\}\). Put \(\Delta=(k^2-\pi^2/w^2)_+\). Since \(\beta\ge k^2-\Delta\), the interior low energy is at least \((|\xi|^2-\Delta)\int|u_\xi|^2-2(k^2+1)\|u_\xi\|\|h_\xi\|\). For the missing low exterior intervals both their negative energy part and the mass to be reinserted with weight \(\min\{|\xi|^2,\pi^2/W^2\}\) are bounded after integration by \(C_D(1+k^2)E^2\). Thus (8) implies
\[
 (\rho-\Delta)\|U\|_2^2
          \le C_D(1+k^2)(E\|U\|_2+E^2).
\]
Here the clipped multiplier lower bound \(\rho\) is applied separately on each physical \(s\)-slice, where the transverse support of the zero extension is contained in \(P\). Under (6) this proves (7) by the scalar quadratic inequality.

For the simpler strict fractional gap, use instead
\(\|v_\xi+h_\xi\|^2\le(1+\eta)\|v_\xi\|^2+(1+1/\eta)\|h_\xi\|^2\), choosing \((1+\eta)(1-\epsilon)^2<1\). The inside low energy controls \(c_\epsilon\int|v_\xi'|^2-C_\epsilon k^2\int|h_\xi|^2\), and the high energy controls \(\int|u_\xi'|^2\). Integrating in (8) bounds both squared derivative norms by \(C_\epsilon k^2 E^2\). Axial Poincaré and the already bounded exterior/interpolant give the asserted sharper estimate without an inverse-width loss.

**What worked.** Tangential propagating modes have both exterior endpoint values controlled by the measured outer conormal; evanescent modes have nonnegative energy. Their combination handles arbitrary rival geometry at the half-wavelength threshold. Bounded transverse support supplies a positive margin beyond that threshold by Fourier uncertainty. **Limit.** A chamber confined within a slab wider than a half wavelength can have low-lying axial modes with almost constant tangential dependence across a broad footprint. The proof does not give a shape-independent polynomial estimate for slabs whose squared-frequency excess grows without bound.

## 5. Two exponentially accurate quasimodes required of any deeply buried rival

Fix a positive erosion depth \(\delta\), a three-dimensional reference as in Experiment 3, and a fixed smooth bounded domain \(B_0\) containing \(\bar D\) in its interior. There are \(c>0\) and \(k_0\) independent of the geometry of \(K\) such that every buried same-column \(K\) in the \(\delta\)-erosion, at a single \(k\ge k_0\), forces
\[
       \#\{\lambda_j^D(B_0\setminus\bar K):
                          |\lambda_j^D-k^2|\le e^{-ck}\}\ \ge2,              \tag{9}
\]
with multiplicity. In particular even a family with a single extremely close eigenvalue is excluded if its other eigenvalues miss this band. The auxiliary outer Dirichlet wall can be chosen in advance in any enclosing collar. The resolution of (9) can deteriorate with the fixed erosion depth. There is no star, curvature, inradius, trapping or thickness hypothesis on the rival.

Choose a fixed ray in direction \(d\) through an interior impact \(b\) sufficiently near a silhouette point that this whole line has positive clearance from the erosion. Its illuminated intersection is transverse and has \(\nabla z_-(b)\ne0\), since the normal tends to a transverse direction near the silhouette. Choose a fixed positive \(L\) and center the waist at that intersection. Suppress harmless unit phases. The forward normalized pairing gives \(|\int_{\partial D}q_D B|\to 4\pi L\), by the physical-current approximation and the illuminated Gaussian integral. The paired reading with \(\bar q_D\) instead tends to zero. Indeed its projected leading term has, after \(y=b+v/\sqrt k\), the factor \(\exp[-2ik(z_-(y)-z_-(b))]\) multiplying a uniformly dominated Gaussian amplitude. Taylor expansion on bounded \(v\)-disks separates the carrier \(\exp[-2i\sqrt k\,\nabla z_-(b)\cdot v]\). The remaining quadratic phase and envelope converge in \(L^1(dv)\) by Gaussian domination and smoothness at the chosen transverse interior point. Riemann–Lebesgue kills the integral. All other chart contributions and the \(O(k^{2/3})\)-current error vanish as in the transverse calculation of Experiment 3.

Consequently \(|\int_{\partial D}\Re(e^{-i\gamma}q_D) B|\ge c_0>0\) simultaneously for every real \(\gamma\) and all sufficiently large \(k\). These pairings are available from the one column and its conjugate with antipodal receiver directions. Apply Green's identity on the shell against the same entire test to transfer this lower bound to each \(\Re(e^{-i\gamma}q_K)\). The beam is \(\le Ck e^{-c_1 k}\) everywhere on the specified erosion. The real Kato bound (4) thus gives
\[
 \inf_\gamma\|\Re(e^{-i\gamma}U)\|_{L^2(\Omega)}
                               \ \ge\ C^{-1} k^{-3} e^{c_1 k}.               \tag{10}
\]
The nonzero backward phase gradient is essential for this two-dimensional lower bound. A large norm of just the complex field by itself leaves room for one anomalously large real eigenfunction.

Choose a real smooth cutoff \(\chi\) supported in \(B_0\), equal to one near \(\bar D\). On \(B_0\setminus\bar K\), put \(u_\gamma=\chi\,\Re(e^{-i\gamma}U_K)\), where \(U_K\) is the global physical field of \(K\). It lies in the operator domain of the Dirichlet Laplacian by the physical boundary condition and compact support. Its forcing \((-\Delta-k^2)u_\gamma\) is supported in the fixed exterior collar where \(U_K=U_D\). Uniform in \(\gamma\), the forcing has polynomial \(L^2\) norm by the known incident wave, exterior layer representation, \(\|q_D\|_1=O(k)\), and the positive distance of the cutoff derivatives from the reference wall. The same conclusion at a specified \(k\) can use the measured exterior Cauchy field directly. Dividing by (10) shows that on the whole real two-dimensional space generated by \(u_0,u_{\pi/2}\) the residual-to-mass norm is bounded by \(e^{-c' k}\). If the spectral projector onto a slightly wider band about \(k^2\) had rank less than two, a nonzero real vector of this space orthogonal to its range would have residual exceeding the proved upper bound, by the spectral theorem. This proves (9).

There is an all-fillings test for a given erosion subset \(H\) from (9). For every \(K\subseteq H\), domain monotonicity puts the \(j\)-th eigenvalue of \(B_0\setminus\bar K\) between those of \(B_0\) and \(B_0\setminus\bar H\). If
\[
 N_{\le}(B_0,k^2+\eta)-N_{<}(B_0\setminus\bar H,k^2-\eta)<2,\qquad
                              \eta=e^{-ck},
\]
there are too few candidate indices for (9). Constants may instead be replaced by the fixed-frequency combination of the actual forward and conjugate receiver values, the exact maximum of the beam over \(H\), the Kato bound, and the measured cutoff forcing norm. This test only needs linear observations of the one column and the outer continuation.

**What worked.** One preassigned missed nonspecular beam separates both real quadratures. A deeply buried rival must sustain two almost isolated modes simultaneously, even with a completely arbitrary wall. **Limit.** Thin-neck chambers can have strongly trapped subspaces. Condition (9) does not exclude a candidate known to support two such modes in every chosen test container.

## 6. A finite-frequency two-mode certificate calculated from the column alone

No true outer wall is needed for the following test. Let \(H\Subset B_0\) be a proposed support region and \(\chi\) a real smooth compact cutoff in \(B_0\), identically one near \(H\), with its derivatives supported in a known measured free collar. The incident plane and the outgoing column determine the total field \(U_{\rm meas}\) there. The collar must lie on the corresponding physical continuation from infinity for any tested support. Put
\[
 A=\max_{\gamma\in\mathbb R}
       \|[-\Delta,\chi]\Re(e^{-i\gamma}U_{\rm meas})\|_{L^2},\qquad
                        b_0=|B_0|^{1/2}.
\]
For any entire Herglotz test \(B\), let \(z_+=\int qB,\ z_-=\int\bar qB\), both angular linear or antilinear readings of the normalized column and its conjugated antipodal reflection. Here \(q\) denotes the physical soft conormal in the normalization giving the measured Fourier transform. Neither its wall nor its spatial values are needed. Put \(m=\big||z_+|-|z_-|\big|/2,\ G=\sup_H|B|\). For every putative realizing \(K\subseteq H\),
\[
 m>b_0 A G\quad\Longrightarrow\quad
 \#\{\lambda_j^D(B_0\setminus\bar K):|\lambda_j^D-k^2|\le\eta\}\ge2,\qquad
              \eta={k^2 b_0 A G\over m-b_0 A G}.                             \tag{11}
\]
In particular \(N_{\le}(B_0,k^2+\eta)-N_{<}(B_0\setminus\bar H,k^2-\eta)<2\) rejects **all** fillings of \(H\). Counts remain meaningful if \(k^2-\eta\le0\). Numerical use of these strict comparisons requires certified data and spectral errors.

Indeed \(u_\gamma=\chi\Re(e^{-i\gamma}U_K)\) is compactly supported and solves \((-\Delta-k^2)u_\gamma=f_\gamma\) in \(B_0\setminus\bar K\) with zero Dirichlet boundary, \(\|f_\gamma\|\le A\). Its inner conormal \(q_\gamma=\Re(e^{-i\gamma}q)\) obeys \(|\int q_\gamma B|\ge m\). The zero extension of \(|u_\gamma|\) satisfies the distributional modulus inequality
\[
       (\Delta+k^2)|\tilde u_\gamma|
                        \ \ge\ |q_\gamma|\,dS_{\partial K}-|f_\gamma|\,dx .
\]
One obtains the interior inequality by smooth modulus approximation, and the wall term by the one-sided derivative \(|\partial_{\nu_K}u_\gamma|\) on the zero wall. Equivalently integrate first on fluid domains with a thin inner collar removed, then use the regular physical one-sided expansion. Integrating over the full compact support gives \(\|q_\gamma\|_1\le b_0(k^2\|u_\gamma\|_2+A)\). Combined with \(m\le G\|q_\gamma\|_1\), this bounds the residual-to-mass ratio by \(\eta\) on the whole two-dimensional real span. Positive \(m-b_0AG\) guarantees linear independence. The spectral projection argument of Experiment 5 proves (11). A finite beam list can substitute \(m/G=\inf_\gamma\max_j|\int q_\gamma B_j|/\sup_H|B_j|\) throughout.

**What worked.** A surviving physically weighted forward reading and a weaker conjugate reading force spectral concentration of two independent real fields, without receiving a second illumination. This all-fillings test needs no bound on the actual buried conormal, exterior resolvent, inradius, labels of other hypothetical geometries, or curvature. **Limit.** Its geometric conclusion concerns sound-soft fillings. A support with two admissible eigenvalue indices in the certified window can pass this particular test.

## 7. Explicit data-only current budget on the entire half-wavelength slab class

The Fourier argument in Experiment 4 can itself be used at the original finite frequency without any known reference wall \(D\). Use the cutoff and measured collar in Experiment 6. Let \(K\subseteq H\) lie in a proposed slab of axial width \(w>0\). Now \(W\) is the axial width of the known containing domain \(B_0\), and \(P\) its transverse projection. Use the associated lower bound \(\rho\) from Experiment 4, or any explicit smaller positive bound for it. Define
\[
\begin{split}
 A&=\|[-\Delta,\chi]U_{\rm meas}\|_{L^2},\qquad b_0=|B_0|^{1/2},
 \qquad T=\pi^2/W^2,\\
 E&=(W|B_k^{n-1}|)^{1/2}\,W(2\pi)^{-(n-1)/2} b_0 A,\qquad
 c=\rho-(k^2-\pi^2/w^2)_+,\\
 N_*&={p+\sqrt{p^2+4c(k^2+T)E^2}\over 2c},
                    \qquad p=A+2(k^2+1)E .
\end{split}
\]
For \(c>0\), all realizing soft obstacles in this support obey
\[
                         \|q_K\|_1\le b_0(k^2N_*+A).                       \tag{12}
\]
Consequently any one measured Herglotz reading \(|\int qB|>b_0(k^2N_*+A)\sup_H|B|\) eliminates them all. One may use \(\sup_H|B|\) over the intersection of the slab with a larger known support. No unknown wall density enters the displayed constants. If no preferred orientation is given, a common lower bound for \(\rho\) follows from the diameter and a containing ball as above.

Indeed \(v=\chi U_K\) has compact support and vanishes on the wall of \(K\); its equation in the fluid has the known forcing \(f=[-\Delta,\chi]U_{\rm meas}\). Now the total energy in (8) is \(\Re(f,v)\le A\|v\|\). Outside the proposed slab the tangential Fourier ODE of the zero extension has only \(f\) as a source; the conormal distribution on \(\partial K\) is confined to the slab. At each low \(\xi\) the total source variation is at most \((2\pi)^{-(n-1)/2}b_0 A\). The sine propagator thus gives the endpoint and exterior bound \(W(2\pi)^{-(n-1)/2}b_0 A\). The low-band interpolant and the low exterior restrictions together have squared norm at most \(E^2\). In the proof of Experiment 4 the cost of replacing \(v_\xi\) by the low-frequency linear-interpolant correction is at most \(2(k^2+1)E\|v\|\), and the cost on the low exterior is at most \((k^2+T)E^2\). It follows that \(c\|v\|^2\le p\|v\|+(k^2+T)E^2\), giving \(\|v\|\le N_*\). The modulus inequality from Experiment 6 also holds for complex \(v\), with \(|q_K|\) the one-sided normal slope of \(|v|\). Its integral proves (12).

**What worked.** Positive frequencies right at the one-half-wavelength slab threshold require no limiting argument. Both the admissible upper budget and the observed beam integral are obtained from the column and known test geometry. **Limit.** Analytic continuation of noisy far data to a chosen collar is ill-conditioned; a finite-noise implementation needs a certified error bound on that collar as well as on the angular reading.

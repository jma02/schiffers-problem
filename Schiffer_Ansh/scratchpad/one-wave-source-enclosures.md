# One-column enclosures from source measures, without a prior obstacle enclosure

Let \(I=e^{ikd\cdot x}\), \(k>0\), and suppose \(\Phi_k*\mu\) has the prescribed full outgoing far field, for a finite complex measure \(\mu\) on a compact trial set \(S\). No relation of \(S\) to a putative physical obstacle is assumed. All obstacles used below are bounded admissible \(C^2\) sound-soft solids with connected exterior. Set \(g_n(r)=|\Phi_{k,n}(r)|\) for the fundamental solution of \(-\Delta-k^2\). For a finite positive compactly supported measure \(\nu\ge|\mu|\), write \(M=\nu(\mathbb R^n)\), \(V=g_n*\nu\). Assume \(S\subset E=\{V\ge1\}\). It suffices that \(V\) be continuous or that \(\operatorname{supp}\nu\subset S\) (including atoms). In the second case \(E\) is compact: outside \(S\) the potential is continuous, and every point of \(S\) is in \(E\).

## Experiment 1. Audit the three-dimensional threshold and its endpoint

In three dimensions \(g_3(r)=1/(4\pi r)=\Gamma(r)\). The open sublevel \(\{V<1\}\) is connected. It contains the whole distant exterior because \(V\to0\). A bounded component would contradict the minimum principle for the superharmonic potential \(V\), since every boundary limit has lower limit at least one by lower semicontinuity. The total \(I+\Phi_k*\mu\) is Helmholtz and nonzero throughout this sublevel. Take a path there from infinity; Rellich identifies the total with that of any physical candidate until the first contact with its wall. Such contact would force a zero, so each point belongs to the unbounded joint exterior of every pair of candidates. Both the obstacles and all their bounded discrepancy regions are therefore contained in \(E\).

Let \(e_E\) be the Newtonian equilibrium measure and \(P_E=\Gamma*e_E\le1\). Its mass is \(\operatorname{cap}(E)\). The positive-kernel identity gives
\[
 \operatorname{cap}(E)\le\int V\,de_E=\int P_E\,d\nu\le M .
\]
If \(E_i\) is a compact connected component of \(E\), its boundary is at level one: \(V>1\) is open even for lower semicontinuous \(V\), and any point there has a connected open neighborhood in its component. Since \(e_{E_i}\) is carried by the boundary, there is an exact component formula \(\operatorname{cap}(E_i)=\int P_{E_i}\,d\nu\). In particular the global capacity equals \(M\) if \(\nu\) is carried by \(E\). Indeed \(P_E=1\) at all its regular points, quasi-everywhere on \(E\), and throughout its interior. The part of \(\nu\) with \(V\le j\) has finite Newtonian energy and charges no capacity-zero set. Points with infinite \(V\) lie in the interior of \(E\). This proves the equality for arbitrary allowed measures on \(E\). A zero-capacity component causes no difficulty.

Each nonempty discrepancy component \(A\) supports two independent real Dirichlet eigenfunctions at \(k^2\), the real and imaginary parts of one physical total. A fixed real phase relation on an open subset contradicts the incident traveling wave by continuation. The positive first eigenfunction on connected \(A\) is simple, so both a lower eigenvalue and the two at \(k^2\) occur. A nonzero real eigenfunction at \(k^2\) changes sign. Faber–Krahn separately on the two signs gives
\[
                   |A|>2\omega_n(j_{n/2-1,1}/k)^n.                      \tag{1}
\]
For strictness, equality would force each of the two open sign sets to be a ball up to a null set, of equal volume. Their disjoint open balls can touch at most at one point. By analyticity the real nodal set is null, so \(A\) is contained in the closure of the two balls. No connected open subset of this union in \(n\ge2\) can meet both ball interiors. The contradiction proves strictness even for rough discrepancy boundaries, where the zero-extended sign portions are in \(H^1_0\) by positive-level truncation. [Discrepancy eigenfunctions](finitely-many.md)

The isocapacitary inequality gives \(|E|\le(4\pi/3)(M/(4\pi))^3\). Therefore the proposed inclusive threshold
\[
                      kM/(4\pi)\le 2^{1/3}\pi
\]
gives at most one physical generator. The same estimate can instead be applied separately to each component, or one can check \(\lambda_3^D\) on each component of \(\operatorname{int}E\) and require it to exceed \(k^2\). Every open connected discrepancy lies in one such open component. Disconnected certificates against widely spaced components need no global bound on their total enclosing radius.

**What worked.** The minimum principle applies to the positive potential whether or not it has sources inside a proposed bounded sublevel. Only the free scattered-wave proxy requires the support-coverage assumption. Faber–Krahn is strict on the connected discrepancy, so equality of the numerical mass threshold is allowed. **Where it stops.** A small observed far-field \(L^2\) norm does not alone estimate \(M\) on a chosen trial set.

## Experiment 2. Eliminate the unknown complex source by harmonic moment tests

In three dimensions use the normalization \(w(r\omega)=e^{ikr}F(\omega)/r+O(r^{-2})\), with coefficients \(F_{lm}=\int F\overline{Y_{lm}}d\omega\). Let
\[
 a_{lm}(y)=(-i)^l j_l(k|y|)\overline{Y_{lm}(\widehat y)} .
\]
The regular extension defines the value at zero. The plane-wave expansion gives \(F_{lm}=\int a_{lm}d\mu\). Fix any positive trial measure \(\nu\) on a finite union of trial surfaces \(S\) (or a general compact set) meeting the potential-coverage condition. There exists a source \(|\mu|\le\nu\) giving the datum **if and only if** for every finite complex coefficient array \(b\),
\[
                 \left|\sum b_{lm}F_{lm}\right|
                    \le\int_S\left|\sum b_{lm}a_{lm}(y)\right|d\nu(y).
\]
The inequalities define a norm-at-most-one linear functional on the span of the test functions in \(L^1(\nu|_S)\), respecting all its relations. Hahn–Banach and \(L^1\)-duality yield the desired density \(h\) of modulus at most one. This removes all unknown phases and does not require separate outgoing columns for individual rooms.

An explicit Hilbert-space version optimizes only positive matrices. For instance choose smooth trial surfaces and take \(\lambda=e_S\), with mass \(C=\operatorname{cap}(S)\) and \(P=\Gamma*\lambda=1\) on the surfaces. Alternatively use any finite positive trial measure supported there whose potential is at least one on \(S\). Form the finite Gram matrix \(G_L=(\int a_i\overline{a_j}\,d\lambda)_{i,j}\), including all indices through degree \(L\), and let
\[
                 D^2=\sup_L F_L^*G_L^\dagger F_L ,
\]
with value \(+\infty\) for any failed range condition. These minima increase with \(L\). If finite, Hilbert-space duality yields an exactly realizing density \(h\in L^2(\lambda)\) of norm \(D\): the finite inequalities \(|\sum b_iF_i|\le D\|\sum b_i a_i\|_2\) give it by Riesz and complex conjugation. Its optimality follows by the same tests. Set \(d\nu=\max(1,|h|)\,d\lambda\). This measure covers \(S\) and dominates the source. Its total mass is bounded by
\[
 M\le C\,\Psi(D^2/C),\qquad
 \Psi(s)=\begin{cases}1+s/4,&0\le s\le4,\\\sqrt s,&s\ge4.\end{cases}
\]
Indeed \(\Psi\) is the least concave majorant of \(\max(1,\sqrt s)\); Jensen's inequality gives the estimate, and it is sharp given only the second moment. It is immaterial whether the potential of the resulting \(L^2\) density is continuous on the surface. On one trial sphere of radius \(a\) about the measurement center, \(\lambda=a\,d\omega\), so \(D^2=\sum_{lm}|F_{lm}|^2/(a|j_l(ka)|^2)\) with the same zero-denominator convention. Arbitrary translated, nonconcentric or nonspherical trial surfaces use their matrices directly.

One can reconstruct a spatial enclosure using **different realizing sources at different points**. For a test point \(x\notin S\), put \(p_x(y)=1/(4\pi|x-y|)\), \(P(x)=\int p_xd\lambda\), and replace the Gram matrix by \(G_L(x)=(\int a_i\bar a_j/p_x\,d\lambda)\). Its monotone pseudoinverse limit \(D_x^2\) minimizes \(\int |h|^2p_x\,d\lambda\) over sources \(h\lambda\) giving \(F\). Indeed the dual tests now use \(a_i/p_x\) in \(L^2(p_xd\lambda)\). The corresponding positive measure \(\max(1,|h|)\lambda\) satisfies
\[
                            V(x)\le P(x)\Psi(D_x^2/P(x)).
\]
Whenever the right side is below one, the individual sublevel escape puts \(x\) in the unbounded common exterior of **every** equal-data pair. The candidate and discrepancy enclosure can thus be intersected over all successful trial supports and weighted tests, even if the complements of the resulting geometric intersections are complicated. No common optimizing density in \(x\) is required. For optimization at fixed \(S\), the first dual test can also be combined directly with the linear inequalities \(\int p_y\,d\nu\ge1\), \(y\in S\), over positive trial measures. This supplies a convex feasibility problem entirely in the measured coefficients and explicit kernels.

**What worked.** The \(L^1\) duality and its \(L^2\) Gram relaxation eliminate the unknown physical source. Weighting each Gram matrix by the reciprocal potential kernel optimizes the enclosure locally. **Where it stops.** A finite set of sampled moments alone gives only a lower estimate for these monotone norms. Exact use requires a tail bound or the infinite norm condition.

## Experiment 3. Sharp capacity radius in every dimension \(n\ge3\)

Put \(v=(n-2)/2\), \(\Gamma(r)=[(n-2)|S^{n-1}|r^{n-2}]^{-1}\), and
\[
 g_n(r)=\tfrac14\bigl(k/(2\pi r)\bigr)^v |H_v^{(1)}(kr)|.
\]
This exact modulus is positive, decays to zero, and is superharmonic for **all** \(n\ge3\). More precisely \(-\Delta g_n=\delta_0+\sigma(|x|)\,dx\) with nonnegative radially decreasing \(\sigma\). To verify it write the outgoing radial field as \(g_ne^{i\theta}\). Its real radial Helmholtz equation gives \(\sigma=g_n(k^2-(\theta')^2)\) away from the origin, and the Bessel Wronskian gives \(\theta'=2/(\pi r|H_v^{(1)}(kr)|^2)\). By Nicholson's integral for the squared modulus, \(|H_v(z)|^2\ge |H_{1/2}(z)|^2=2/(\pi z)\) when \(v\ge1/2\), so \(\theta'\le k\). Moreover \(z|H_v(z)|^2\) is nonincreasing: under \(s=z\sinh t\) its integral has fixed positive weight \(K_0(2s)\,ds\) times \(\cosh(2vt)/\cosh t\), increasing in \(t\) since \(2v\tanh(2vt)\ge\tanh t\). Thus \(\theta'\) is nondecreasing and \(k^2-(\theta')^2\) nonincreasing. The singularity gives \(-|S^{n-1}|\lim_{r\downarrow0} r^{n-1}g_n'=1\) by the fixed-order origin expansions. Integrating the positive radial right side shows \(g_n\) is decreasing. This proves the asserted decrease of \(\sigma\) and its origin normalization. A second radial integration to infinity proves
\[
                         g_n=\Gamma*(\delta_0+\sigma\,dx).
\]
All integrands are nonnegative; finiteness on \(r>0\) follows also directly from the radial integration and \(g_n(r)\to0\). In particular \(g_n\ge\Gamma\). [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [Bessel Wronskian](https://dlmf.nist.gov/10.5.E2) · [Initial asymptotics](https://dlmf.nist.gov/10.7)

Consequently the sublevel escape argument of Experiment 1 holds with this exact kernel in every \(n\ge3\). Let \(R\) be the Newtonian capacity radius of \(E\), meaning \(\operatorname{cap}(E)=\operatorname{cap}(\bar B_R)\), and assume this capacity is positive. The following bound is **sharp**:
\[
                             1\le M g_n(R).
\]
For its proof, \(\Gamma*e_E=P_E\le1\). For \(0<t<1\), \(\{P_E>t\}\) has volume no greater than \(|B_{R t^{-1/(n-2)}}|\). In fact every compact subset \(T\) of that superlevel obeys \(t\operatorname{cap}(T)\le\int P_E de_T=\int P_T de_E\le\operatorname{cap}(E)\), so use isocapacity and inner regularity of Lebesgue measure. These are precisely the ball-equilibrium level volumes. Layer cake and the radial decrease of \(\sigma\) yield, for each real \(y\),
\[
            \int P_E(x)\sigma(|x-y|)dx
                     \le\int P_{\bar B_R}(x)\sigma(|x|)dx.
\]
Indeed at each potential level the integral of the radial density over an arbitrary set of given volume is maximized on the centered ball. Positivity, Tonelli, and the radial representation now give
\[
\begin{split}
 \operatorname{cap}(E)&\le\int Vde_E\\
 &\le M\left[1+\int P_{\bar B_R}(x)\sigma(|x|)dx\right]\\
 &= M\int g_n\,de_{\bar B_R}
  = M\operatorname{cap}(\bar B_R)g_n(R).
\end{split}
\]
Cancel the equal capacities. A positive point mass of mass \(M\) has precisely the ball superlevel with \(Mg_n(R)=1\), showing sharpness of the potential estimate. This sharpness statement makes no assertion that such a monopole is the exact data of a physical solid.

Together with isocapacity and (1) this gives the all-dimensional uniqueness criterion
\[
 M\,g_n\!\left(2^{1/n}j_{n/2-1,1}/k\right)\le1 .
\]
At \(n=3\) the smooth radial source \(\sigma\) vanishes and this is exactly Experiment 1. The harmonic moment/Gram construction carries over using the plane-wave coefficient kernels for the chosen normalization in dimension \(n\); its natural point weight is now \(g_n(|x-y|)\). Since \(g_n\ge\Gamma\), ordinary Newtonian equilibrium on a smooth trial sheet supplies a valid base measure covering that sheet.

**What worked.** The effective Newtonian source of the exact Helmholtz modulus has a radially decreasing density. Rearranging the level sets of the *equilibrium potential* is strong enough to retain the exact point-mass capacity radius in all dimensions \(n\ge3\). **Where it stops.** This theorem concerns Dirichlet competitors. A Neumann wall is not ruled out merely because the total field is nonzero there.

## Experiment 4. In two dimensions fill the holes and control their projections

Write \(g_2(r)=|H_0^{(1)}(kr)|/4\). It is strictly decreasing by Nicholson's integral, but it is strictly **subharmonic** on \(r>0\): at order zero the preceding Nicholson comparison reverses, giving \(\theta'>k\). A normalized positive uniform ring of radius \(a\) gives an explicit failure of sublevel escape. Its radial convolution is strictly increasing from the center to the ring from the inside, since its Laplacian is strictly positive there, and is continuous up to the ring by integrability of the logarithmic singularity. Scale the mass so that the center value is below one and the supporting ring is above one. There is a bounded component of \(\{g_2*\nu<1\}\) even with complete source coverage.

Nonetheless let \(E=\{g_2*\nu\ge1\}\) and let \(K\) be its compact filled hull, the complement of the unbounded component of \(\mathbb R^2\setminus E\). The latter component belongs to the unbounded common exterior by first contact, so every discrepancy is in \(K\). For any interval \([b,b+L]\) in an orthogonal projection of a connected subset of \(K\), every transverse line over this interval meets \(E\): the highest point of the full compact \(K\) on that line is on its boundary, which is contained in \(E\). Lift uniform probability measure on the interval to such highest points. Their transverse coordinate as a function of the projected parameter is upper semicontinuous because \(K\) is compact, hence the lift is measurable. Even at atoms Tonelli applies to the nonnegative kernel. Since point distances dominate projected distances and \(g_2\) decreases, integrating \(V\ge1\) on the lifted points gives
\[
            1\le M\sup_z \frac1L\int_b^{b+L}g_2(|s-z|)\,ds
              = M\frac2L\int_0^{L/2}g_2(r)\,dr .
\]
The average on the right is strictly decreasing in \(L\). By (1) and the planar isodiametric inequality any nonempty discrepancy has diameter strictly greater than \(L_*=2\sqrt2\,j_{0,1}/k\); the connected discrepancy then projects onto an interval of length greater than \(L_*\) in a suitable direction. We conclude that
\[
                  M\le \frac{L_*}{2\int_0^{L_*/2}g_2(r)\,dr}
                  \quad\Longrightarrow\quad\text{at most one soft generator.}
\]
This threshold is independent of \(k\) after substitution \(z=kr\); \(M\) is dimensionless with this two-dimensional source normalization. For a simpler sufficient threshold, \(|H_0^{(1)}(z)|^2\le 2/(\pi z)\) from Nicholson, whence \(g_2(r)\le1/\sqrt{8\pi kr}\) and every such \(L\le M^2/(\pi k)\). Thus \(M\le\sqrt{2\sqrt2\pi j_{0,1}}\) also suffices (about \(4.62\)). One can improve the integral threshold by lifting any probability on the interval and computing its maximal one-dimensional \(g_2\)-potential.

A stronger round-number threshold is **\(M\le5\)**, with no numerical integration. Set \(k=1\) in the rescaled integral. Then \(T=\sqrt2\,j_{0,1}>10/3\): the alternating series lower bound \(J_0(z)\ge1-t+t^2/4-t^3/36>0\) for \(0\le t=z^2/4\le25/18\) proves it (the displayed cubic is decreasing on that interval). On \(0<z\le1/8\), put \(A=(2/\pi)(\log(2/z)-\gamma)>0\). The convergent regular part of \(\pi Y_0/2\) after removing \((\log(z/2)+\gamma)J_0\) is an alternating series beginning at \(t\), with decreasing term magnitudes, hence lies between zero and \(t\). As \(1-t\le J_0\le1\) and \((\log(2/z)-\gamma)(1-t)>t\), this gives \(|Y_0|\le A\). Therefore \(g_2\le A/4+1/(8A)\), using \(\sqrt{1+A^2}\le A+1/(2A)\). Integration bounds the initial part by
\[
 \int_0^{1/8}g_2(z)\,dz
 \le \frac{\log16+1-\gamma}{16\pi}
       +\frac{\pi}{128(\log16-\gamma)} <0.077 .
\]
The last inequality only uses \(1/2<\gamma<0.6\), \(2.77<\log16<2.78\), and \(3.14<\pi<22/7\). On \([1/8,10/3]\), the Nicholson bound integrates to \((\sqrt{10/3}-\sqrt{1/8})/\sqrt{2\pi}<0.588\). Hence the average through \(10/3\) is below \(1/5\), and the average through \(T\) is smaller still. [Order-zero power series](https://dlmf.nist.gov/10.8.E2)

A separate planar test uses the logarithmic majorant. The small-radius expansion gives \(rg_2'(r)\to -1/(2\pi)\), and strict subharmonicity makes this product increasing. Hence \(g_2(r)\le g_2(L)+(2\pi)^{-1}\log(L/r)\) on \(0<r\le L\). For a source in \(B_a\) choose \(R>a\) with \(Mg_2(R-a)<1\) and \(L=R+a\). Use this logarithmic affine majorant on \(B_R\) and require its potential \(V_L\ge1\) on \(S\). Its global sublevel escapes by real logarithmic superharmonicity and its limit \(-\infty\) at infinity; once the path reaches \(\partial B_R\), the true modulus bound \(Mg_2(R-a)<1\) already supplies the whole outer exterior. The compact superlevel has logarithmic capacity at most \(L\exp(2\pi g_2(L)-2\pi/M)\): integrate \(V_L\ge1\) against its probability equilibrium measure, whose real log-distance potential is at least the logarithm of that capacity everywhere. The area bound \(|E_L|\le\pi\operatorname{cap}_{\log}(E_L)^2\) gives a room-sensitive additional certificate when that radius is at most \(\sqrt2\,j_{0,1}/k\).

**What worked.** Projection of each filled hole onto a line is covered by actual superlevel points, so averaging along the projected interval controls the diameter even when the two-dimensional minimum principle is unavailable. **Where it stops.** Source coverage is still essential. The ring example shows why the raw superlevel need not enclose all points screened from infinity by the wave majorant.

## Experiment 5. Numerical checks and an exact physical-column certificate

For the actual three-dimensional soft ball with \(ka=17/10\) use its own radius as the trial sphere. The regular and outgoing factors in its measured partial waves give
\[
 D^2/C=\sum_{l\ge0}\frac{2l+1}{(ka)^2|h_l^{(1)}(ka)|^2},
 \qquad C=4\pi a .
\]
Indeed \(F_{lm}=4\pi i\,j_l(ka)\overline{Y_{lm}(d)}/(k h_l^{(1)}(ka))\), and the centered trial Gram diagonal is \(a|j_l(ka)|^2\). The exact positive inverse-power polynomial for \(z^2|h_l(z)|^2\) has dominant term \([(2l-1)!!]^2z^{-2l}\). The rational calculation in [the standalone check](source_enclosure_check.py) sums the first ten orders exactly and bounds the remainder by a geometric tail from this term. It proves \(4<D^2/C<5.26592\) and \(kC\Psi(D^2/C)/(4\pi)<3.91<2^{1/3}\pi\). Thus the source-free Gram test genuinely passes for this nonzero physical full column, without numerical tail assumptions and without imposing prior restrictions on any rival. This tests the new certificate; independent ball-specific proofs apply at every size.

The same script estimates the planar integral threshold in Experiment 4 using the convergent power series of \(J_0,Y_0\) and Simpson quadrature after the substitution \(z\propto t^2\) at its logarithmic endpoint. The three meshes of sizes \(4096,16384,65536\) gave \(5.361972292,\ 5.361972214,\ 5.361972209\). These decimals are illustrative. The integral expression and the smaller \(4.6226\ldots\) sufficient bound follow analytically.

**What worked.** A strictly certified infinite partial-wave tail verifies the matrix method on a physical traveling-wave datum. **Where it stops.** The planar decimal is a quadrature check without an interval error bound; the stated theorem uses the exact integral.

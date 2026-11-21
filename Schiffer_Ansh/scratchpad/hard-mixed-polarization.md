# Two mixed spectral poles required by a single wave in a sound-hard shell

Fix a strictly nested pair \(\bar K\subset D\), with \(D\) a bounded connected smooth true outer obstacle. The smaller rival may be nonconvex, have several components, or contain arbitrarily many rooms joined to its exterior through narrow passages. All components are hard. Put \(S=D\setminus\bar K\), \(\lambda=k^2\), and let \(A\) be the mixed Laplacian on the shell, with Dirichlet data on the known outer wall and Neumann data on the entire rival. Its eigenpairs \((\mu_j,\psi_j)\) are real and \(L^2(S)\)-orthonormal, with \(\mu_j>0\). Each shell here is connected; paths to a common outer collar follow from the connected exterior of the strictly contained solid and the connected outer wall. The same identities apply componentwise in other configurations when the mixed spectrum is positive.

## 1. Exact polarization with positive spectral weights, including at mixed poles

Let \(f\) be any real linear combination of the real and imaginary traces of the one-wave physical field \(U_D\) on \(\partial D\). Let \(h\) minimize the Dirichlet energy on \(S\) with that outer trace, equivalently its harmonic extension with homogeneous inner Neumann condition. If the two obstacles have equal data, the smaller physical field gives a real Neumann eigenfunction \(u\) on \(S\) with exactly that trace. Writing \(E(h)=\int_S|\nabla h|^2\) and \(h_j=\langle h,\psi_j\rangle\), one has
\[
  h_j=0\quad(\mu_j=\lambda),\qquad
  \frac{E(h)}{\lambda}=\sum_{\mu_j\ne\lambda}
                    \frac{\mu_j}{\mu_j-\lambda}|h_j|^2 .                 \tag{1}
\]
Indeed, \(u-h\) has zero outer trace, and \(\int\nabla h\cdot\nabla v=0\) for every mixed test. Testing against \(\psi_j\) yields \((\mu_j-\lambda)\langle u-h,\psi_j\rangle=\lambda h_j\). Testing the full Neumann eigen-equation against \(h\) gives \(E(h)=\lambda\langle u,h\rangle\), proving (1) directly without dividing by a mixed pole. Polarization gives the bilinear version for both real illumination phases. Each summand is a positive semidefinite outer product of the two trace-coupling coefficients, multiplied by the displayed signed scalar.

Unlike the hard wall pressure \((x-b)\cdot\nu(k^2|U|^2-|\nabla_\Gamma U|^2)\), the signs in (1) depend only on the position of a mixed eigenvalue relative to the prescribed frequency. In particular the entire mixed eigenspace exactly at \(k^2\) is orthogonal to both harmonic lifts. [Sign changes of the physical hard-wall pressure](hard-pressure-shells.md)

**What worked.** The known outer trace supplies a scalar or a two-by-two matrix with positive spectral weights, with no sign assumption on the tangential hard-wall pressure. **Where it stops.** Poles on opposite sides have opposite effects. Discarding one sign without accounting for the associated spectral weight is unjustified.

## 2. An upper pole within order \(k^4\) of the measured \(k^2\)

If \(R_h=E(h)/\|h\|_2^2>\lambda\), there must be a mixed eigenvalue with \(h_j\ne0\) satisfying
\[
       \lambda<\mu_j\le\lambda+\frac{\lambda^2}{R_h-\lambda}.             \tag{2}
\]
Indeed every subfrequency summand in (1) is nonpositive, and the multiplier on the upper spectrum is \(1+\lambda/(\mu-\lambda)\), decreasing in \(\mu\). If the first upper coupled eigenvalue is \(\mu_+\), (1) implies \(R_h\le\lambda+\lambda^2/(\mu_+-\lambda)\). There is such an eigenvalue by positivity when \(R_h>\lambda\).

There is an outer-geometry-only lower bound for \(R_h\) when a witness patch is clear of \(K\). Take a fixed connected Lipschitz subdomain \(P\subset S\) abutting \(\partial D\) along a relatively open patch \(\Gamma\). Choose \(c_P>0\) in the trace Poincaré inequality \(\int_P|\nabla v|^2\ge c_P\int_\Gamma|v-\bar v_\Gamma|^2\), by ordinary trace continuity after subtracting the mean over \(P\). The mixed harmonic maximum principle gives \(\|h\|_\infty\le\|f\|_{\infty,\partial D}\). Thus
\[
 R_h\ \ge\ \frac{c_P\int_\Gamma|f-\bar f_\Gamma|^2}{|D|\,\|f\|_{\infty,\partial D}^2}.    \tag{3}
\]
This test permits completely unrestricted geometry on the remainder of the smaller rival.

For a fixed smooth true body in three dimensions normalize the incident phase at the chosen origin. The zero-frequency exterior Neumann layer expansion gives \(\Im U_D/k\to\Phi_d=d\cdot x+\psi_d\) in \(C^1(\partial D)\) and \(\Re U_D=1+O_D(k^2)\) in \(C^1\), both uniformly in \(d\). Here \(\Phi_d\) is the static total potential, with zero normal derivative on the true wall. Its trace cannot be constant on any open patch, since the harmonic field minus that constant would have vanishing Cauchy data there, contradicting linear growth at infinity. Compactness over the incident sphere therefore gives a uniform positive lower bound in (3) for \(f=\Im U_D/k\), for each fixed free witness patch. Equations (2)–(3) force a coupled mixed eigenvalue in \((k^2,k^2+C_{D,P}k^4]\), independently of the shape of every other chamber. [Low-frequency physical expansion](hard-pressure-shells.md)

Consequently, if \(k_j\downarrow0\) and strictly nested rivals with equal data have \((\min\{\mu>k_j^2\}-k_j^2)/k_j^4\to\infty\), then \(\sup_{p\in\partial D}\operatorname{dist}(p,\bar K_j)\to0\). Otherwise a subsequence of omitted fixed-radius patches converges to a fixed free witness, contradicting (2). If \(D\) is convex the rival convex hulls then converge in Hausdorff distance to \(\bar D\), since each boundary support point is approached and \(\bar K_j\subset D\). There is also a local quantitative version: at a point with \(|\nabla_\Gamma\Phi_d|>0\), take a graph half-box of diameter \(r\) free of the rival, with \(r\) capped by a fixed local-chart radius. Its trace Poincaré constant is bounded below by \(c/r\) by scaling, and \(\int_\Gamma|f-\bar f_\Gamma|^2\ge c' r^{n+1}\) for the normalized imaginary phase, by the uniform nonzero tangential derivative in one coordinate direction. For the latter bound integrate differences of pairs of points separated along that direction and use a short transverse interval of size proportional to \(r\), with uniformly bounded transverse derivatives. Equations (2)–(3) yield
\[
        r^n\le C\left(k^2+\frac{k^4}{\min\{\mu>k^2\}-k^2}\right)
\]
for all small \(k\) and a fixed direction, or uniformly on a compact family for which that local derivative has a uniform lower bound.

**What worked.** The dispersive factor above the pole is bounded unless the eigenvalue is genuinely close to the measured frequency. Variation of just one physical trace on one free patch detects this even in the presence of arbitrarily many hidden low modes. **Where it stops.** If the rival approaches every outer boundary patch while leaving large enclosed regions, the positive constant furnished by a fixed witness can collapse.

## 3. A second pole strictly below \(k^2\) from the visible fraction of the shell

For \(e\in S^{n-1}\), slice \(S\) into intervals along lines parallel to \(e\). Let \(V_e\) comprise those intervals with at least one endpoint on \(\partial D\); the rest are shielded by inner walls at both ends. Set \(\alpha(x)=\fint_{S^{n-1}}1_{V_e}(x)\,de\) and \(a_S=|S|^{-1}\int_S\alpha\). Transversal slices suffice by the area formula, and measurability follows equivalently by the first-hit description on rays. Every mixed test \(v\) satisfies
\[
 \int_S\alpha |v|^2\le\frac{4\,\operatorname{diam}(D)^2}{n\pi^2}\int_S|\nabla v|^2.       \tag{4}
\]
This is the one-sided interval Poincaré inequality with best coefficient \(4\ell^2/\pi^2\) on each retained interval, followed by integration over lines and directions. Smooth tests vanishing near the outer boundary suffice by density before passing to the mixed Sobolev space. The identity \(\fint_e|\partial_e v|^2=|\nabla v|^2/n\) yields the displayed factor.

For \(0<\eta<1\) suppose the lift \(h\) is orthogonal to every mixed eigenspace in \((\eta\lambda,\lambda)\). Let \(P\) project onto \(\mu\le\eta\lambda\). Estimate (1) below by \(\|(I-P)h\|^2-\eta\|Ph\|^2/(1-\eta)\); possible exact poles contribute nothing because of the compatibility in experiment 1. Consequently
\[
        \|(I-P)h\|^2\le\eta\|h\|^2+(1-\eta)E(h)/\lambda .
\]
For any trace with \(0<m\le f\le M\), the lift lies between those same bounds by the mixed maximum principle. If \(L\) is the Euclidean Lipschitz constant of \(f\) on the compact outer wall, a Lipschitz extension to all of \(D\) with the same constant gives \(E(h)\le L^2|S|\) by energy minimization. Now apply the triangle inequality to \(\sqrt\alpha h\), using (4) and \(E(Ph)\le\eta\lambda\|Ph\|^2\) on the first piece, and \(0\le\alpha\le1\) on the other. This proves the necessary inequality
\[
 m\sqrt{a_S}\ \le\
 M\frac{2k\operatorname{diam}(D)}{\pi\sqrt n}\sqrt\eta
       +\sqrt{\eta M^2+(1-\eta)L^2/k^2}.                              \tag{5}
\]
Strict failure of (5) therefore forces a coupled mixed eigenvalue in \((\eta k^2,k^2)\). This is independent of how many eigenvalues lie below \(\eta k^2\) or exactly at \(k^2\). For \(f=\Re U_D\) of a fixed smooth three-dimensional outer body, \(m,M\to1\) and \(L/k\to0\). Thus for any family with \(a_S\ge a_0>0\), any \(0<\eta<a_0\) works simultaneously for all sufficiently small positive \(k\) and all directions. A single fixed free boundary half-box as in experiment 2 already ensures such a bound on \(a_S\), since a smaller box has a fixed positive cone of unobstructed rays to the outer wall and \(|S|\le|D|\). Together the two experiments force spectral poles on both sides of the incident frequency, with the sharper order-four width on the upper side.

There is a two-phase version requiring no sign bound on either trace. For the real harmonic lifts \(h_1,h_2\), form the two-by-two Gram matrices \(G,G_\alpha,E\) of the unweighted masses, \(\alpha\)-weighted masses and gradient energies. For every \(s>0\), the number of positive eigenvalues of
\[
 G_\alpha-\eta\left[(1+s)\frac{4\lambda\operatorname{diam}(D)^2}{n\pi^2}+1+1/s\right]G
            -(1+1/s)(1-\eta)E/\lambda
\]
is a lower bound for the rank of the projections of \(h_1,h_2\) onto mixed modes in \((\eta\lambda,\lambda)\). Indeed the scalar triangle argument before inserting \(m,M,L\), squared using \((a+b)^2\le(1+s)a^2+(1+1/s)b^2\), is nonpositive for any linear combination annihilated by that spectral projection. The min–max index bound follows. All physical input comes from the one wave.

**What worked.** Observable harmonic mass on direct line segments cannot be concentrated in arbitrarily many extremely low closed-chamber modes. Real and imaginary physical traces give complementary tests. **Where it stops.** The criterion enforces spectral positions and couplings; when both relevant poles and adequate couplings occur, it does not supply uniqueness.

## 4. A nonconvex multiroom subclass at an exact repeated Neumann shell resonance

The tests distinguish explicit types of geometry even when the Neumann shell *does* have the requisite multiple eigenvalue, the lowest mixed eigenvalue is much too small, and any prescribed number of hidden rooms is allowed. Here is a constructive variational example in three dimensions. Take a fixed smooth radial outer Jordan solid \(D\) invariant under rotation of order three; it may be a noncircular analytic perturbation of a ball. Work initially in its spherical radial coordinates with radial boundary \(r=b(\omega)\). Choose three disjoint small spherical caps forming a three-element rotation orbit. In each put an identical smooth translated nonnegative bump \(p>0\) on a smaller cap and zero outside the large cap. Choose a smooth symmetric \(\chi\ge0\) which vanishes near the three cap centers and is one where \(p=0\). The positive small radial gap to a preliminary inner solid is \(p+\epsilon\chi\). Choose \(p\) sufficiently small that every inner radius stays bounded below uniformly. Denote the resulting exterior shell by \(A_\epsilon\); it consists of three fixed-volume exterior lobes joined through a collar of thickness \(\epsilon\). Near the center of each lobe the inner wall can be made flat on one small patch by prescribing \(p\) there, with no dependence on \(\epsilon\).

Carve \(s\ge1\) disjoint fixed smooth rooms into the preliminary solid behind each lobe, placed in rotation orbits, with a straight cylindrical neck of fixed length and radius \(\delta\) from each room to a fixed flat patch of its lobe. The rooms may be small enough that all tubes and rooms are mutually disjoint except for their assigned interfaces. The actual inner solid is connected, nonconvex, and has connected exterior. It stays strictly inside \(D\). The following estimates first apply to Lipschitz circular mouths; rounding them can preserve all of the estimates. More explicitly the piecewise smooth right-angle interfaces at either end of a radius-\(\delta\) tube admit symmetric local bi-Lipschitz rounding with constants independent of \(\delta\), by scaling a fixed smoothing chart for the circular unit mouth inside a tube-sized neighborhood. The modified Rayleigh quotients in each symmetry sector and for both outer boundary conditions differ by bounded multiplicative factors, by change of variables; take the rounding equivariant and the identity away from the mouths and the outer wall. Thus the final obstacles may be smooth. A fixed free boundary patch in a lobe and the uniform visibility fraction persist.

There are \(3s\) mixed eigenvalues at most \(C\delta^2\). Take each room constant, taper linearly in its own neck and vanish in the exterior lobe. The next mixed eigenvalue is bounded below by \(c_0>0\) independently of \(\epsilon,\delta\). Impose the \(3s\) constraints of zero mean in each room. Each fixed room then satisfies a uniform Poincaré inequality. On the exterior part \(A_\epsilon\) every radial segment has its outer end on \(\partial D\) with Dirichlet data; all radii are in a fixed compact subset of \((0,\infty)\), so radial interval Poincaré gives a bound independent of \(\epsilon\). In each neck of fixed length \(l\), one-dimensional integration bounds its mass by \(2l\) times the squared trace norm on its room mouth plus \(2l^2\) times its longitudinal gradient energy. The mouth trace is bounded by the standard trace norm on the *whole fixed room wall*, hence by its room energy under the zero-mean constraint. This proves the claimed codimension-\(3s\) lower bound without estimates on shrinking apertures.

Now impose Neumann data on both walls, and restrict to the complex rotation character \(e^{2\pi i/3}\). The \((s+1)\)-st eigenvalue in this character, called \(\lambda_{\epsilon,\delta}\), satisfies
\[
       0<c(\epsilon)\le\lambda_{\epsilon,\delta}\le C(\epsilon+\delta^2),
\]
with \(c(\epsilon)\) independent of small \(\delta\). For the upper bound use one independent room trial for each of the \(s\) orbits (with the character phases), and one trial which on the entire fixed portion of each exterior lobe equals its rotation phase. Extend this latter trial by a smooth angular profile with transitions only outside the bump supports, where the radial thickness is \(O(\epsilon)\). It tapers to zero through the necks. Its energy is \(O(\epsilon+\delta^2)\). Although the trials can overlap in the necks, their mass on the fixed rooms and on the fixed outer lobe interiors bounds the squared coefficient norm below, and Cauchy–Schwarz controls energy on their finite span. For the lower bound impose zero mean in each room. These are only \(s\) complex conditions in this character. The mean in \(A_\epsilon\) is automatically zero by its rotation symmetry and the nontrivial character. Each fixed connected \(A_\epsilon\) satisfies Neumann Poincaré with a possibly \(\epsilon\)-dependent constant. The same room and neck estimates finish the bound. Complex conjugation supplies an independent eigenspace of the opposite character, hence \(\lambda_{\epsilon,\delta}\) is an exact Neumann eigenvalue of real multiplicity at least two.

Take \(\epsilon\downarrow0\) and then choose \(\delta=\delta(\epsilon)\) small enough that all \(3s\) low mixed eigenvalues are \(o(c(\epsilon))\). At the actual wave number \(k=\sqrt{\lambda_{\epsilon,\delta}}\), the Neumann shell has the exact required multiplicity, but its mixed eigenvalues are either far below \(k^2\) or at least \(c_0\). The fixed clear patch test (2) or the visible-volume test (5) excludes equality for every incidence for all sufficiently small \(\epsilon\). Scaling a completed pair realizes its exact shell resonance at any prescribed positive dimensional wave number. The construction also works with any preassigned finite number \(s\) of room orbits.

**What worked.** The actual multiple Neumann eigenvalue, arbitrarily many small mixed eigenvalues, and entirely smooth nonconvex one-piece rivals are compatible. The outer physical traces nevertheless forbid those geometries by the required positions of their mixed poles. **Where it stops.** The example does not rule out a different geometry tuned to have mixed poles on both required sides with the prescribed trace projections.

## 5. A single real polarized scalar can vanish for the actual one-wave boundary trace

For a fixed smooth outer \(D\) choose an inner solid with one carved room and a neck of radius \(\delta\) as above, retaining a fixed visible outer patch. Keep the exterior part of the shell fixed while \(\delta\downarrow0\). The mixed ground state is strictly positive, \(\mu_1(\delta)\to0\), and \(\mu_2(\delta)\ge c_0>0\), by the same room-mean proof. For the *actual physical plane-wave outer trace* \(f(k)=\Re U_D(k)|_{\partial D}>0\) at small \(k\), consider the scalar residual
\[
           B(k)=E(h(k))/k^2-
                \sum_j \frac{\mu_j}{\mu_j-k^2}|\langle h(k),\psi_j\rangle|^2.
\]
Continuity between mixed poles follows from continuously varying trace, fixed bounded harmonic lifting, and norm-continuity of the resolvent. For each fixed small \(\delta\) the positive mixed ground state has nonzero projection on the positive harmonic lift. Thus \(B(k)\to+\infty\) as \(k^2\downarrow\mu_1(\delta)\) from above. At any sufficiently small fixed \(k_0>0\) with \(k_0^2<c_0\), choose \(\delta\) so \(\mu_1<\eta k_0^2\), taking \(0<\eta<a_0\) for the uniform lower visibility fraction. Then \(B(k_0)<0\): the proof of (5) would also imply (5) from the weaker premise \(B(k_0)\ge0\) when there is no intermediate pole, whereas the strict small-frequency bound violates (5). Consequently a wave number in \((\sqrt{\mu_1(\delta)},k_0)\) makes this exact real-polarized scalar zero for the prescribed incident plane wave. Sending \(k_0\downarrow0\) gives such examples arbitrarily far into the subwavelength regime.

The missing upper pole in these examples prevents a true collision by experiment 2. Thus one cannot turn the scalar real-part test into a strict sign by merely assuming small size and positive outer trace; the second illumination phase contains separate information at the very same frequency and direction.

**What worked.** A positive ground-state residue and the visibility estimate force an exact zero of a proposed single real scalar for a genuine outer scattering solution. **Where it stops.** The full boundary equation and the complex column need not coincide at that zero.

## 6. A determinant obstruction makes the two residue directions interact

For any real pair of harmonic lifts write \(a_j=(\langle h_1,\psi_j\rangle,\langle h_2,\psi_j\rangle)\). On a collision, experiment 1 gives
\[
      T=E-\lambda G=\lambda^2\sum_{\mu_j\ne\lambda}\frac{a_j a_j^{\mathsf T}}{\mu_j-\lambda}.
\]
The two-dimensional Cauchy–Binet formula, first on finite sums and then by absolute convergence, yields the necessary bound
\[
 -\det T\ \le\ \lambda^4\sum_{\mu_i<\lambda<\mu_j}
 \frac{|\det(a_i,a_j)|^2}{(\lambda-\mu_i)(\mu_j-\lambda)} .            \tag{6}
\]
Pairs on the same side of the frequency have positive determinant contribution and were dropped. At exact poles both lift coefficients vanish. The sum is independent of the choice of orthonormal bases in each eigenspace.

For the real and normalized imaginary outer traces on the fixed free-patch class of experiment 2, \(-\det T\ge c\lambda\) for all sufficiently small \(k\). Indeed \(E(h_1)\le Ck^4|S|\) and \(G_{11}\ge c|S|\) by the real boundary trace bounds, while \(E(h_2)\ge c>0\) on the free patch and \(G_{22}\le C|D|\). The patch has fixed volume inside \(S\). Thus \(T_{11}< -c\lambda\), \(T_{22}>c\), and subtracting the squared off-diagonal term only increases \(-\det T\). The cross-polarized sum in (6) must consequently be at least \(c\lambda^{-3}\). In particular bracketing eigenvalues alone cannot suffice if the lower and upper relevant rooms couple to both physical phases in almost the same proportion; the cross angles, gaps, and amounts of trace coupling must jointly meet the displayed inequality.

**What worked.** Two positive/negative residue sums can each be large while acting along the same trace direction. The determinant keeps their relative two-dimensional orientation and rejects that cancellation. **Where it stops.** Very small gaps and independent residue directions can satisfy the necessary bound, and (6) does not determine the unknown rival geometry from the data alone.

## 7. Exact four-node countermodel to a geometry-free argument from two-side spectral signs

Take a connected real weighted spring network with unit mass at each of two visible nodes \(B_+,B_-\) and two hidden room nodes \(C_+,C_-\). An edge of weight \(c>0\) contributes \(c|v_i-v_j|^2\) to the quadratic energy. Fix \(b>0\), \(0<t<2b\), and use the edges
\[
 B_+B_-:b,\qquad B_+C_+,\ B_-C_-:t,\qquad
 C_+C_-:\epsilon=\tfrac12\left(t+\frac{t^2}{2b-t}\right).
\]
The ordinary graph Laplacian is nonnegative, its kernel is the constants, and the mixed operator imposing zero visible values has eigenvalues
\[
       \mu_{\rm even}=t,\qquad
       \mu_{\rm odd}=t+2\epsilon=2t+\frac{t^2}{2b-t}.
\]
At \(\lambda=2t\) a full Neumann eigenvector exists for *every prescribed pair* of visible values, so the entire two-by-two visible flux matrix at this frequency is zero. For even visible boundary values \((1,1)\), choose hidden values \((-1,-1)\). For odd visible values \((1,-1)\), choose hidden values \(((2b-t)/t,-(2b-t)/t)\). The visible and hidden rows of the eigen-equation both follow by substitution; these eigenvectors span all complex boundary traces. For instance the two values \((e^{ikx_0},e^{-ikx_0})\) of the same incident traveling wave, \(k=\sqrt{2t}\), are a linear combination of exactly these two modes.

This realizes \(\mu_-=\lambda/2\) and \(\mu_+-\lambda=\lambda^2/[4(2b-t)]\) with independent trace polarizations. The visible nodes in this four-node description carry mass, so an explicit visible mass term accompanies their Schur complement. One can match the precise spectral identity (1), with **no boundary mass term**, by treating the original four unit-mass nodes as interior and adjoining two massless boundary terminals \(Z_\pm\), joined to \(B_\pm\) by edges of fixed stiffness \(r>0\). Zero terminal flux forces \(Z_\pm=B_\pm\). Therefore every pair of imposed boundary values still gives a zero-flux solution at \(\lambda=2t\). With zero Dirichlet terminal values all four positive masses now belong to the mixed Hilbert space, as all bulk mass does in (1).

The even and odd mixed interior matrices in the two-bulk-amplitude basis are respectively
\[
 A_e=\begin{pmatrix}r+t&-t\\-t&t\end{pmatrix},\qquad
 A_o=\begin{pmatrix}r+2b+t&-t\\-t&2t+t^2/(2b-t)\end{pmatrix}.
\]
The low even pole is \((r+2t-\sqrt{r^2+4t^2})/2=t-t^2/r+O(t^4)\). The low odd pole equals \(2t+[r/(2b(r+2b))]t^2+O(t^3)\), by the two-by-two determinant or Schur complement about \(2t\). The other two poles stay bounded away from zero. The static even lift is constant. For the odd lift the springs of fixed stiffness under the opposite terminal values give a positive limiting energy (the series connection of the two terminal springs and the visible coupling of weight \(b\)). All entries of (1) now hold exactly, with the identical positive-weight algebra as for the continuum. The physical odd hidden values are amplified by a factor of order \(1/t\) relative to the odd trace. Hence there is no sign contradiction from positive stiffness, two independent phases and the two narrow pole locations alone.

**What worked.** The upper detuning of order \(k^4\) and the lower detuning of order \(k^2\) are simultaneously realized in an elementary passive model with an exact double eigenvalue and zero boundary response. **Where it stops.** This finite network model is not a smooth Euclidean obstacle shell and does not produce equality of continuum scattering data.

The [exact rational check](hard_mixed_network_check.py) verified both terminal fluxes, both energy identities and the opposite signs of the two mixed determinants for \(b=1,r=3\) and \(k^2=1/4,1/32,1/256,1/2048\). The algebra above gives the result at every \(0<t<2b\).

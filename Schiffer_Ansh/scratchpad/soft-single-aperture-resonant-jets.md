# One opening at a multiple Dirichlet resonance

Fix one incident field \(e^{ikd\cdot x}\). A shrinking opening can transmit two real phases of order one into a multiple eigenspace. In a planar analytic chamber the transmitted eigenfunction is obtained by matching a finite list of derivatives of the closed obstacle's physical normal derivative. This includes chambers lacking any symmetries. In a ball of any dimension the first dipole resonance gives a particularly explicit test.

## 1. A planar chamber and any multiplicity

Let \(O\subset{\mathbb R}^2\) be a bounded chamber with one real analytic Jordan boundary \(\Gamma\). Suppose \(k^2\) is a Dirichlet eigenvalue of real multiplicity \(M\ge2\). Remove the open arclength interval \(I_\epsilon=(-\epsilon,\epsilon)\) centered at \(p\) from \(\Gamma\). The residual screen carries the soft condition on both faces. Let \(U_\epsilon\) be the physical scattering solution in the connected complement and \(q=\partial_\nu U_{\rm closed}\) on \(\Gamma\), where \(\nu\) points out of \(O\) and the closed solid is \(\overline O\).

Except for finitely many centers \(p\), there is a unique complex Dirichlet eigenfunction \(V_p\) on \(O\) satisfying

\[
 \partial_s^j\partial_\nu V_p(p)=\partial_s^j q(p),\qquad 0\le j<M .
\]

On every interior compact set \(U_\epsilon\to V_p\) in every \(C^m\) norm, with error \(O(\epsilon)\). Outside a further finite set of centers, \(\Re V_p,\Im V_p\) are linearly independent. On each fixed interior ball, the smallest eigenvalue of the two-by-two real \(L^2\) Gram matrix of the two physical phases stays bounded below as the gap closes. All constants can depend on the fixed frequency, center, chamber and ball.

For a real eigenbasis, its conormals \(h_i\) are analytic and independent on every boundary interval by Cauchy uniqueness. Their arclength Wronskian is not identically zero. For example, at any point choose a basis with distinct finite vanishing orders by eliminating Taylor coefficients. The leading nonzero coefficient of that basis's Wronskian contains the Vandermonde determinant of these orders. Thus the exceptional set is finite on the compact analytic boundary. At an ordinary point choose a real basis \(\phi_j\), \(0\le j<M\), whose conormals obey \(e_j(s)=s^j+O(s^M)\). In this basis \(V_p=\sum c_j\phi_j\), where \(c_j=q^{(j)}(0)/j!\).

Independently, \(\Im(\overline q q')\) is analytic and has only finitely many zeros. If it vanished identically, \(q\) would have constant phase on a nonempty interval where it does not vanish. The corresponding real projection of \(U_{\rm closed}\) would have both traces zero there, hence vanish throughout the connected exterior. Along a ray in the incident direction, the incident projection has order-one oscillations, while the radiation tends to zero. If \(\Im(\bar q q')(p)\ne0\), the first two interpolation equations preclude proportional real phases of \(V_p\). Independence persists on every interior ball by unique continuation.

### Transmission equation at the pole

Let \(g\) be the common aperture trace extended by zero to \(\Gamma\). The variational space is the closure of \(C_c^\infty(I_\epsilon)\) in \(H^{1/2}(\Gamma)\). The compatibility conditions are \([e_j,g]=0\), where \([u,v]=\int_\Gamma uv\,ds\). Choose the interior Dirichlet Poisson solution \(P^r g\) orthogonal in \(L^2(O)\) to the eigenspace. The exterior solution is \(U_{\rm closed}+P^+g\) with outgoing Poisson operator \(P^+\). Write

\[
 U_\epsilon|_O=P^r g+\sum A_j\phi_j,\qquad
 Lg+\sum A_j e_j=q\quad\hbox{on }I_\epsilon .
\]

Here \(L=\partial_\nu P^r-\partial_\nu P^+\). Extend \(P^r\) to general boundary data by first removing their \(L^2(\Gamma)\) projection onto the span of the conormals. That projection has a smooth finite-rank kernel. The regular interior map has principal symbol \(|\xi|\), and the exterior map in the same normal has symbol \(-|\xi|\). Thus \(L=2|D_s|+B\) with \(B\) bounded on \(L^2(\Gamma)\). One can get the regular interior operator by subtracting the smooth finite-rank pole from the meromorphic Poisson operator in \(k^2\); the orthogonality gauge changes only smooth finite-rank terms. For the boundary symbol see Girouard, Karpukhin, Levitin and Polterovich, [The Dirichlet-to-Neumann map, the boundary Laplacian, and Hörmander's rediscovered manuscript](https://doi.org/10.4171/jst/399). The exterior symbol follows by choosing the decaying root in the opposite collar; the exterior radiation condition affects only the smoothing part of that local construction.

Let \(T\) denote the compressed variational inverse of \(2|D_s|\). Then \(\|T\|_{L^2(I)\to L^2(I)}\le C\epsilon\). In the periodic fractional energy integral, pair each \(s\in I\) with an exterior interval at distance between \(\epsilon\) and \(5\epsilon\); this bounds the energy below by \(c\epsilon^{-1}\|g\|_2^2\). The compressed inverse \(T_B=(1+TB)^{-1}T\), with zero extension and restriction implicit, satisfies

\[
 \|T_B\|\le C\epsilon,\qquad \|T_B-T\|\le C\epsilon^2 .
\]

These estimates do not require a real or symmetric perturbation \(B\).

### The normalized Gram matrix remains invertible

Set \(d_j=\epsilon^{j+1}\). The real matrix \(([e_i,T e_j]/(d_i d_j))_{ij}\) has upper and lower eigenvalue bounds independent of the gap. For the upper bound use \(\|e_j\|_2\le C\epsilon^{j+1/2}\). For the lower bound take a real unit vector \(v\), define \(f=\sum v_j e_j/d_j\), and in the dual energy formula test with

\[
 \psi_\epsilon(s)=\chi(s/\epsilon)\sum_j v_j(s/\epsilon)^j
\]

for a fixed nonnegative smooth nonzero cutoff supported in \((-1,1)\). Its periodic half-order energy is bounded uniformly by scaling. In rescaled coordinates \(\epsilon f(\epsilon t)=\sum_j v_j t^j+O(\epsilon)\) uniformly for \(|t|\le1\). The pairing \([f,\psi_\epsilon]\) therefore exceeds a fixed positive number by the positive definitive moment matrix of \(\chi\). Cauchy–Schwarz in the energy duality gives \([f,Tf]\ge c\). Replacing \(T\) by \(T_B\) in the normalized matrix introduces an \(O(\epsilon)\) perturbation in matrix norm, so its inverse stays bounded also over complex vectors.

The residual \(r=q-\sum c_j e_j\) is \(O(\epsilon^M)\) on \(I\). The equations \([e_i,T_B(q-\sum A_j e_j)]=0\) yield

\[
 \left|[e_i,T_Br]/d_i\right|\le C\epsilon^{M+1},\qquad
 |A_j-c_j|\le C\epsilon^{M-j},\qquad
 \|g\|_2\le C\epsilon^{M+3/2}.
\]

The last inequality follows because each \((A_j-c_j)e_j\) is \(O(\epsilon^M)\) on the aperture. The regular interior Poisson kernel and all its interior derivatives are bounded on compact sets away from the wall, so \(P^rg=O(\epsilon^{M+2})\) there. This proves the convergence and phase conclusions.

**What worked.** The conormal constraints amplify progressively higher derivatives of the same physical wave. No multiple incident waves or statistical assumption enters. **Where it stops.** The resonant projection alone does not produce a zero-free path across the aperture or exclude a rival hidden behind the screen.

## 2. An explicit prototype in every higher dimension

Let \(O=B_1\subset{\mathbb R}^n\), \(n\ge3\), \(s=n-1\), \(\nu=n/2-1\), and \(k=j_{\nu+1,1}\), the first dipole frequency. Its eigenspace consists exactly of \(R(r)\omega_j\), \(1\le j\le n\), where \(R'(1)=1\). Indeed the first Bessel zero increases strictly with the order and \(j_{\nu,1}<j_{\nu+1,1}<j_{\nu,2}\). Choose coordinates with the center \(p=e_n\) of the small circular cap at the north pole. Put \(\xi=(\omega_1,\ldots,\omega_s)\), \(e_0=\omega_n=(1-|\xi|^2)^{1/2}\), \(e_j=\xi_j\). The corresponding coefficients obey

\[
 A_0=q(p)+O(\epsilon^2),\qquad
 A_j=\partial_{\xi_j}q(p)+O(\epsilon^2),\quad 1\le j\le s .
\]

In the radial Poisson expansion omit the degree-one interior terms to get \(P^r\). Let \(\Lambda\) be the harmonic ball DtN, with eigenvalues \(\ell\) on spherical degree \(\ell\). Now \(L=2\Lambda+B\) with \(L^2\)-bounded \(B\) by the same principal-symbol argument. The compressed \(\Lambda\) energy is proportional to the squared-difference fractional energy with kernel \(|\omega-\omega'|^{-s-1}\), directly from the ball Poisson formula. Pairing with an exterior annulus gives the same inverse norm \(O(\epsilon)\) and perturbation norm \(O(\epsilon^2)\). By the reflection symmetries of the ball and cap, the Gram system for \(e_0,e_1,\ldots,e_s\) is diagonal. For degree \(a=0\) or \(1\),

\[
 [e_j,Te_j]\asymp\epsilon^{s+1+2a},\qquad
 [e_j,(T_B-T)e_j]=O(\epsilon^{s+2+2a}).
\]

For the lower estimate test with a fixed rescaled bump, multiplied by the corresponding rescaled coordinate in the odd channel. Its energy is \(O(\epsilon^{s-1})\) and its pairing has magnitude at least \(c\epsilon^{s+a}\). Projecting \(q\) to the reflection parity of \(e_j\) leaves residual \(O(\epsilon^2)\) after removing \(q(p)e_0\) in the even channel, and \(O(\epsilon^3)\) after removing \(\partial_{\xi_j}q(p)e_j\) in the odd channel. Substitution in the diagonal equations yields the stated errors. The unrestricted residual is \(O(\epsilon^2)\), hence \(\|g\|_2=O(\epsilon^{s/2+3})\) and \(P^rg=O(\epsilon^{s+3})\) in every interior compact \(C^m\) norm.

For any specified \(d\), \(q(p)=Q(d\cdot p)\). The analytic zonal function \(Q\) is analytic also through the two endpoints: rotational invariance in transverse coordinates there yields a power series in their squared norm. The same Cauchy uniqueness argument as in section 1 shows \(\Im(\overline Q Q')\) has only finitely many zeros. Outside those finitely many latitudes and the poles, the limiting eigenfunction is

\[
 V_p(x)=\frac{R(|x|)}{|x|}
     \big(q(p)p+\nabla_S q(p)\big)\cdot x .
\]

Its interior common zero set is the real codimension-two linear space perpendicular to both coefficient vectors (intersected with the ball). The factor \(R(r)/r\) extends nonvanishingly to the center and has no zeros for \(r<1\). This gives the positive two-phase Gram bound for any physical direction and any such cap. When \(p=\pm d\), rotational symmetry instead makes every transverse coefficient vanish exactly for every cap size. The resonant part is then a single complex scalar times one real eigenfunction.

**What worked.** The directions of the value and the gradient at the opening distinguish exact rank one from robust rank two in an eigenspace of dimension \(n\). **Where it stops.** When the cap lies on the incidence axis the regular interior correction still carries the other real phase. A rank-one resonant projection by itself imposes no reality condition on that correction.

## 3. Connected smooth solid realizations

For each fixed cap, thicken the residual compact smooth screen with boundary into a connected smooth solid of thickness tending to zero, with the two parallel faces joined around the rim and the cap passage kept open. Such neighborhoods can be chosen nested, exhausting the open complement, for example by smoothing a tubular neighborhood at its edge between two nested tube radii. The exterior stays connected. The same construction applies to the planar arc. The physical fields converge on each interior compact ball to the fixed-aperture screen solution. Here is one variational justification. Truncate at one large exterior sphere with the exact outgoing DtN condition. The zero-extended test spaces for the decreasing solids converge in the two Mosco senses to the screen test space: they all lie in it, and every smooth test avoiding the screen has positive clearance on its compact support. At the outer sphere use the unrestricted trace convention. Uniqueness of the homogeneous radiating solution follows from Rellich and connectedness through the opening. If the variational solutions were unbounded, their normalizations would have a subsequence converging weakly in \(H^1\) and strongly in \(L^2\) to a homogeneous solution in the limiting space. The real Gårding inequality for the truncated exterior form then forces the normalized norms to zero. The resulting boundedness, test-space approximation and the same inequality yield strong convergence, and interior elliptic estimates yield all compact interior derivatives. The argument allows rounded smooth neighborhoods with upper and lower tubular radii tending to zero, using the same two Mosco conditions.

First fix \(\epsilon\), then take the thickness sufficiently small and choose a diagonal sequence. The two-by-two phase Gram matrix on any one chosen fixed interior ball converges to the same positive definite limit. Equivalently, one can orthogonally project onto the restrictions of the repeated Dirichlet eigenspace on that ball and obtain the same conclusion for the two projected phases. These are physical, connected full-dimensional sound-soft solids with one passage and a fixed plane wave. This countertest rules out a rank-one transfer principle for arbitrary shrinking apertures. It does not produce two distinct solids with equal data.

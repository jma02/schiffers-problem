# Both frequency slopes and a fixed-frequency flux bound on a resonant soft shell

Fix one traveling plane wave, wavenumber \(k>0\), direction \(d\), and dimension three. Write \(K\Subset D\) for strictly nested smooth sound-soft candidates and \(C=D\setminus\bar K\) for their shell. Suppose their measured far fields agree, \(F_K=F_D=F\), in the normalization \(u^s=e^{ikr}F/r+O(r^{-2})\). Write \(U\) for the smaller candidate's total on the shell, \(q_j=\partial_{\nu_j}U_j\) on each obstacle with normal pointing out of that solid, and \(H=\partial_k(F_K-F_D)\) at this frequency. Every proposed estimate is deterministic. The geometric filter in §3 uses only the single prescribed frequency.

## 1. The backscatter frequency derivative recovers the other shell moment

The [existing frequency transversality formula](stress.md) gives \(A=4\pi H(d)-2ik\int H\bar F=2k\int_C|U|^2\). The second independent identity is

\[
 B=4\pi H(-d)=2k\int_C U^2.
\]

Indeed apply Green's identity separately to \((\partial_k U_j,U_j)\) without conjugation in both truncated physical exteriors, and subtract. The difference of frequency derivatives outside \(D\) is an outgoing homogeneous Helmholtz solution at the collision, with far field \(H\). The undifferentiated outer-scattered and outgoing-difference terms have zero bilinear Wronskian at infinity; equivalently use their outgoing spherical expansion in a fixed collar. The plane part \(e^{ikd\cdot x}\) gives \(-4\pi H(-d)\) by the ordinary far representation, and the volume term is \(-2k\int_C U^2\). The walls give zero Cauchy pairings for the fixed Dirichlet condition.

Consequently the real Gram matrix of \((\Re U,\Im U)\) in \(L^2(C)\) has eigenvalues \((A\pm|B|)/(4k)\). It is positive definite, by continuation of any real linear dependence to the physical incident phases at infinity. The slope therefore obeys \(A>|4\pi H(-d)|\), including when the shell Dirichlet eigenvalue is the third or higher. The value of \(H\) is additional data; it is not obtained by differentiating the measured angular variable.

**What worked.** A bilinear exterior pairing cancels the outgoing scatter entirely and retains just the backscatter slope. **Where it stops.** Strict Gram positivity is compatible with high shell multiplicity. For example, the complex shell state \(R_m(r)(a\cos(m\theta)+ib\sin(m\theta))\) on a planar concentric annulus has independent real states, while variation of \(a,b>0\) and constant phase realizes any prescribed ratio \(\int U^2/\int|U|^2\) in the open unit disk. These are shell tests, not equal-data traveling-plane-wave examples.

## 2. A measured lower bound for both boundary fluxes

For a smooth bounded shell and any of its real or complex Dirichlet eigenfunctions \(v\) at \(k^2\),

\[
 \int_{\partial C}|\partial_{\nu_C}v|\le k^2\int_C |v|.
\]

To prove it take harmonic Dirichlet extensions of smooth approximations to \(\overline{\partial_\nu v}/(|\partial_\nu v|+\epsilon)\) on *all* walls, with modulus bounded by one (or tending uniformly to that bound). The harmonic extensions have modulus at most one by the maximum principle. Bilinear Green on \(C\) gives \(\int_{\partial C}f\partial_\nu v=-k^2\int_C (P_Cf)v\). Uniform approximation followed by \(\epsilon\downarrow0\) proves the inequality. It is valid on disconnected shells componentwise.

The original measured column equals \(-1/(4\pi)\) times the restriction of the Fourier transform of \(q_j\,dS\) to \(kS^2\) for each candidate. Both shell walls separately contribute at least \(4\pi\|F\|_\infty\) to the modulus flux. Consequently

\[
 |C|\int_C |U|^2\ \ge\ 64\pi^2\|F\|_\infty^2/k^4,
 \qquad A\ \ge\ 128\pi^2\|F\|_\infty^2/(k^3|C|).
\]

For a uniform two-phase bound define \(M=\min_\theta\|e^{-i\theta}F(\omega)+e^{i\theta}\overline{F(-\omega)}\|_\infty\). For the real projection \(v_\theta=\Re(e^{-i\theta}U)\), each wall's conormal Fourier transform equals \(-2\pi[e^{-i\theta}F(\omega)+e^{i\theta}\overline{F(-\omega)}]\) up to the shell-normal sign. The same calculation yields

\[
 A-|B|\ \ge\ 64\pi^2 M^2/(k^3 |C|).
\]

If the antipodal phase causes \(M=0\), exact positivity still holds by §1. With the **outer candidate known**, no such degeneracy occurs in the strengthened bound using its full conormal. For \(m_D=\min_\theta\int_{\partial D}|\Re(e^{-i\theta}q_D)|\), one has \(m_D>0\) by Cauchy uniqueness and compactness of phases. Then \(A-|B|\ge4m_D^2/(k^3|C|)\). The first displayed slope bound in this section is strictly positive for every actual nonempty sound-soft obstacle, since identically zero far field would force the incident plane itself to vanish on its wall.

**What worked.** The individual wave determines the Fourier transforms on each complete shell wall separately, eliminating unknown cancellations between inner and outer fluxes. A bound on the shell volume thus gives a quantitative slope separation without knowing its resonant eigenbasis. **Where it stops.** A derivative remains present in the slope conclusion. The next experiment eliminates it under a geometric condition on the smaller candidate.

## 3. A positive-volume shell test at the *same* frequency

Assume only that the buried candidate \(K\) is star-shaped about some \(c\). The outer \(D\) may be nonconvex. The polarized Rellich identity on the shell, or the [pressure calculation](stress.md) for the full complex field, gives

\[
 2k^2\int_C|U|^2=P_D(c)-P_K(c),\qquad
 P_j(c)=\int_{\partial j}[(x-c)\cdot\nu_j]|q_j|^2.
\]

Here \(P_K(c)\ge0\); in fact it is positive for a smooth nonempty star-shaped solid, since the normal support is positive on an open wall patch by the divergence theorem and a zero Cauchy patch is impossible. Hence the wholly fixed-frequency inequality

\[
 |C|\,P_D(c)>128\pi^2\|F\|_\infty^2/k^2. \tag{1}
\]

One may replace \(P_D(c)\) by its explicitly computable supremum over permitted star centers, including \(\bar D\), as it is affine in \(c\). For a known \(D\) all its pressure values use just its one physical solution at \(k\). The same inequality phase-by-phase holds with \(P_j(c)\) formed using \(\Re(e^{-i\theta}q_j)^2\) and the right side \(32\pi^2\|e^{-i\theta}F+e^{i\theta}\bar F(-\cdot)\|_\infty^2/k^2\); phase-pressure positivity on an open supported patch again follows from Cauchy uniqueness for that real field. The unpolarized version (1) alone will suffice below.

There is also a measured version without an outer candidate specified. Take an enclosing test ball with zero-free far collar and the data-only quantity \(Q_*\) in [the one-column virial volume test](soft-far-field-volume-certificate.md). It bounds the total integral of \(|\nabla(e^{-ikd\cdot x}U_K)|^2\) in the ball since \(K\) is star-shaped. On the shell this integral equals \(2k^2\int_C|U|^2\): the shell Dirichlet energy equals \(k^2\int_C|U|^2\) and \(\int_C d\cdot\Im(\bar U\nabla U)=0\) by divergence-free phase current and zero walls. Thus (1) holds with non-strict inequality and \(Q_*\) in place of \(P_D(c)\). In combination with the upper volume bound in the cited virial test, a sufficient exclusion for **every strictly enclosing** rival to a star-shaped true candidate is

\[
 Q_*^2<128\pi^2(1-\epsilon)^2\lambda_1^D(B_T)\|F\|_\infty^2/k^2,
\]

where \(\epsilon=\sup_{\partial B_T}|U-I|<1\) and the required far-collar assumptions are as in that source. This last assertion concerns enclosing rivals; it does not claim uniqueness against all nonnested competitors.

**What worked.** The positive pressure of the buried star-shaped candidate converts a slope estimate into a single-frequency volume restriction involving the actual measured wave. **Where it stops.** With arbitrary non-star-shaped buried walls the inner pressure can have signed integrand, and this conversion has not been established.

## 4. A certified high-index resonance that the fixed-frequency test excludes

Scale to \(k=1\) and start with an outer ball of radius \(a=160\), measured with any one fixed direction. The usual two-real-state nodal bound is \(V_2=2(4\pi/3)\pi^3=8\pi^4/3\) for the shell volume. Inequality (1) here forces \(|C|>10.4 V_2\) regardless of the smaller candidate's star center.

For the arithmetic, write \(p_l=e^{-ia}h_l^{(1)}(a)\). The Wronskian and Legendre orthogonality yield \(P_D(0)=4\pi a^{-1}\sum_{l\ge0}(2l+1)|p_l|^{-2}\), and \(P_D(c)\le2P_D(0)\) for every \(c\in\bar D\). The optical partial-wave formula gives \(\Im F(d)=\sum_{l\ge0}(2l+1)|j_l(a)/h_l(a)|^2\). Since \(j_l=\Re h_l\), just the positive terms \(0\le l\le a\) have sum at least

\[
 L=\tfrac12[(a+1)^2-|\Re Z|-|\Im Z|],
 \qquad Z=\sum_{l=0}^a(2l+1)p_l^2/|p_l|^2.
\]

The [exact rational certificate](nested-soft-double-flux-check.py) bounds the pressure series by \(S\) above. Starting values \(p_0=-i/a\), \(p_1=-(1+i/a)/a\) and the spherical Hankel recurrence are rational complex. After truncation at \(l=248\) the recurrence and reverse triangle show the modulus at least doubles at each step (the code checks the initial ratio and \((2l+1)/a\ge5/2\)). Sum the squared reciprocal geometric tail. Using \(\pi<22/7\) shows \(6aL^2/(\pi^3 S)>10.4860\), the lower ratio from (1) to \(V_2\). The same independent calculation at \(a=48\) yields a ratio above 2.95. The strict factor above 10.4 persists for all sufficiently small smooth \(C^2\) normal perturbations of the outer sphere: the fixed-frequency exterior solution gives continuous conormal data in the needed \(L^2\) wall norm under such changes, the far field is continuous, and the compact supremum over candidate centers is continuous. The coarser upper bound by \(2P_D(0)\) was needed just for the reference arithmetic.

To exhibit actual high multiplicity rather than an empty spectral test, let \(e_1,\ldots,e_9\) be nine equatorial unit vectors spaced by \(2\pi/9\). Choose rotationally congruent nonnegative smooth bumps on the unit sphere, each equal to one inside angular radius 0.0206 and zero beyond angular radius 0.0215, with disjoint supports. Let \(b(\theta)\) be their sum, \(\delta=10^{-4}\). For \(0\le t\le1\) take a smooth strictly nested star-shaped inner radial graph \(r=a-\delta-6.6t b(\theta)\). All shell volumes are bounded by

\[
 4\pi a^2\delta+9\pi(0.0215)^2 [a^3-(a-6.6)^3]/3<8.3V_2,
\]

using \(1-\cos\theta\le\theta^2/2\) and treating the baseline collar separately. At \(t=0\), the collar volume is below \(V_2/2\), hence its ground eigenvalue exceeds one by Faber–Krahn. At \(t=1\) the shell contains the nine disjoint balls of radius 3.2 centered at \((a-3.3)e_j\): the angular radius of each ball is \(\arcsin(3.2/(a-3.3))<0.0206\), and its radial coordinate lies between \(a-6.5\) and \(a-0.1\). Their first eigenvalue \(\pi^2/3.2^2\) is strictly below one. Their positive ground states, extended by zero and permuted by the cyclic rotation, supply a trial of Rayleigh quotient below one in every one of the nine complex rotation characters.

The lowest shell eigenvalue in each character is continuous along these smooth nested radial deformations (equivariant pullback and min–max), and nonincreasing by inclusion. By ground-state simplicity and positivity the trivial character is strictly lower than each nontrivial one. At the last of the nine first crossings of level one, at least one nontrivial character has eigenvalue exactly one, and its distinct conjugate has the same value. All nine characters now contribute an eigenvalue at most one. Thus this smooth shell has \(k^2\) as an actual repeated eigenvalue with at least nine Dirichlet eigenvalues at or below it. Its volume nevertheless violates (1). The construction can also use a sufficiently small smooth \(C_9\)-symmetric, nonaxisymmetric outer radial perturbation, subtracting the same depth profile from that radius. Its exact spectral crossing and volume contradiction persist by the strict endpoint margins and the same equivariant deformation argument. One may take the incident direction along the rotation axis to avoid generating any additional incoming directions by this finite symmetry.

**What worked.** The ninth-slot example has real resonant states on both walls, yet the flux forced independently by each wall by the *same physical plane wave* is too large for the shell's volume and pressure. The exclusion is stable for nonrotational outer candidates. **Where it stops.** A large shell can satisfy all these inequalities. The test supplies an obstruction at arbitrarily prescribed frequency by dilation, not identification of all nested obstacles.

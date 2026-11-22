# Uniform response of a planar analytic chamber through arbitrary ports at resonance

Fix a bounded planar Jordan chamber $D$ with real-analytic regular wall $\Gamma$. Keep a closed portion of $\Gamma$ as a sound-soft screen and open a nonempty finite collection of wall arcs $A$; the number, lengths and spacing of the arcs may vary without bound. Given a compact interval $I\Subset(0,\infty)$ there is a uniform constant $C$, depending on the fixed analytic chamber and interval, such that
\[
 k\in I
 \quad\Longrightarrow\quad
 \sup_{A,\,\hat x,d\in S^1}|F_{A}(\hat x;d,k)|\le C .
\]
All measurements concern one incident plane at a time. This includes the exact dipole threshold $kR=j_{1,1}$ of a circular disk and both sides of every other fixed Dirichlet resonance. It excludes clustered, multiple-scale and multiplicity-splitting aperture variants of the higher-dimensional construction on planar analytic chambers. The screen has connected complement through its openings. The proof controls the full resonant field, including the nonlocal interaction of openings. It is stronger for this class than an estimate on undressed conormal charges.

## 1. Projection at an arbitrary interior resonance

Work in a small compact frequency band near $k_0>0$. If $\lambda=k_0^2$ is an interior Dirichlet eigenvalue, use a real orthonormal basis $e_1,\ldots,e_N$ of its entire eigenspace, with real analytic outer conormals $h_i$ on $\Gamma$. They are linearly independent over $\mathbb C$ by uniqueness of zero Cauchy data. Move to a band small enough to exclude every other Dirichlet eigenvalue. Define $L(k)$ to be the interior DtN with this full eigenspace removed, using the $L^2$-orthogonal constrained Helmholtz lift, and $T(k)$ to be the outgoing exterior DtN. To see explicitly that $L$ is regular, solve the Dirichlet problem on the orthogonal complement by its bounded reduced resolvent with a fixed lifted trace. The energy form on these lifts is real and selfadjoint. Equivalently the meromorphic ordinary interior DtN subtracts exactly the pole $-\sum_i h_i\otimes h_i/(\lambda-k^2)$. The regularized difference $L-T$ has positive elliptic principal symbol $2|\xi|$ and a uniform Gårding lower bound. This follows from the local elliptic DtN symbols and the removed smooth finite rank, or directly by the circular Fourier multipliers on a disk. At a nonresonant $k_0$ take $N=0$ and use the ordinary map.

Use the supported aperture space $X_A\subset H^{1/2}(\Gamma)$ for the unknown common trace, extending it by zero on the screen. The outgoing radiation form $S=(T-T^*)/(2i)$ is positive and injective by Rellich. Uniformly on a sufficiently small frequency band there is $c\ge0$ with
\[
 \Re[(1+ic)\langle(L-T)v,v\rangle]
 =\langle(L-\Re T+cS)v,v\rangle\ge\beta\|v\|_{H^{1/2}}^2 .
\]
Indeed in the positive-order Gårding inequality the only loss is bounded by $C\|v\|_2^2$. If $c=j$ were insufficient on unit traces at the base frequency, compactness $H^{1/2}\hookrightarrow L^2$ and $\langle Sv_j,v_j\rangle\to0$ force a weak limit zero by injectivity; strong $L^2$ convergence contradicts Gårding. Continuity of the regularized operators preserves strict coercivity on a frequency neighborhood. Every compression $C_A=(L-T)|_{X_A}$ thereby has bounded norm and a uniformly coercive rotation, without any restriction on aperture size. Write $P=C_A^{-1}$. Both $P$ and $C_A$ are symmetric for the bilinear pairing on this real trace space. Write $\mathcal R_k w$ for the exterior outgoing Dirichlet far field of trace $w$, and $g_{d,k}=(\partial_\nu-T(k))I_{d,k}$ for the smooth reflected-load kernel on the fixed closed wall. Separate use of exterior Green's formula and flux shows that evaluation of $\mathcal R_k w$ in direction $-d$ is a known nonzero factor times $\int_\Gamma w\,g_{d,k}$, and $\Im\langle Ph,h\rangle$ is a positive factor times $\|\mathcal R_k Ph\|_2^2$. These factors vary continuously and stay nonzero on the band. All dualities below are linear in their first entry.

## 2. An angular bound on the full constrained residue space

For every complex $h=\sum_i a_i h_i$ with $\sum|a_i|^2=1$, and $w=Ph$, one has
\[
 \|\mathcal R_k w\|_\infty\le C\|\mathcal R_k w\|_2 .       \tag{1}
\]
We first give the elementary disk proof. At a disk pole the regular conormal space is one or several fixed circular harmonic degrees; in particular every $h$ is a trigonometric polynomial of bounded degree and has some Fourier coefficient bounded below. More generally the finite-dimensional analytic argument below applies to all possible degree combinations. For one dipole degree $l>0$, write $h=\alpha z^l+\beta z^{-l}$. The conormal norm normalization fixes $|\alpha|+|\beta|$ above and below. If one coefficient exceeds twice the other in modulus, $h$ is bounded away from zero on the circle and $g/h$ is uniformly $C^1$ for every plane-load conjugate $g=\overline{g_{d,k}}$. Otherwise divide each positive Laurent monomial $z^j$ by $z^l h=\alpha z^{2l}+\beta$, and each negative monomial by its reversed counterpart. The residual powers lie in a fixed finite degree range and the $C^1$ norms of the quotient and remainder are bounded by $C_l(1+|j|)^2\,2^{|j|}$ using $1/2\le|\alpha/\beta|\le2$. The plane load Fourier coefficients decrease faster than every fixed exponential uniformly on the compact positive band, by the Hankel Wronskian. Summing gives
\[
 g=p+h\psi,\qquad \|p\|_{C^1}+\|\psi\|_{C^1}\le C,
\]
where $p$ is a fixed-degree trigonometric polynomial with uniformly bounded coefficients. This applies to every normalized combination, without identifying which conormal is physically excited. The simple monopole is immediate. Every fixed finite angular moment of $w$ is controlled by $\|\mathcal R_k w\|_2$ since the circular Hankel multipliers are nonzero. In particular, so is $|\langle w,h\rangle|$. Multiplication by $\bar\psi$ preserves $X_A$ and its $H^{1/2}$ norm is bounded by $C\|\psi\|_{C^1}$. Therefore
\[
 |\langle w,h\psi\rangle|
 =|\langle\bar\psi w,C_Aw\rangle|
 \le C\|w\|_{H^{1/2}}^2
 \le C'|\langle w,h\rangle|\le C''\|\mathcal R_k w\|_2.
\]
Controlling $p$ likewise proves (1) for the disk.

For an arbitrary fixed analytic curve we use receiver loads in place of the finite harmonics. Let $Y_k$ consist of functions $\overline{\int_{S^1}g_{d,k}(\cdot)\varphi(d)\,dS_d}$ for smooth complex angular densities $\varphi$. For $p\in Y_k$ with a fixed choice of density, $|\langle w,p\rangle|\le C\|\varphi\|_2\|\mathcal R_k w\|_2$. These are analytic functions of a real analytic wall parameter. $Y_k$ is dense in each finite $C^r(\Gamma)$ norm. Indeed otherwise use density of sufficiently high Sobolev spaces in $C^r$, or equivalently apply the Hahn–Banach annihilator criterion there: a functional annihilating all the loads is a finite-order boundary distribution whose exterior Dirichlet far field is zero. The exterior solution for a distributional Dirichlet trace is defined by the elliptic Poisson operator or transposition, is smooth away from the wall and has that distributional trace. Rellich and connected-exterior continuation force it to vanish, hence its trace is zero. Consequently finitely many receiver loads can also realize arbitrary finite Hermite jets at prescribed finitely many real points (approximate arbitrary jets and invert the resulting finite matrix).

Here are the division facts needed uniformly over normalized $h$, frequencies and plane directions. Locally near every base triple $(h_*,k_*,d_*)$, choose finite receiver loads depending continuously on $k$ so that for the nearby triple one has
\[
 g=p_g+\psi h,\qquad h=p_h+\psi_0h,\qquad
 \|\psi\|_{C^1}\le C,\quad \|\psi_0\|_{C^1}<\eta,
                                                               \tag{2}
\]
with $g=\overline{g_{d,k}}$ and $p_g,p_h\in Y_k$ realized by densities uniformly bounded in $L^2$. The number $\eta>0$ can be set in advance. At a fixed $h_*$ its finitely many real zeros have finite orders. Choose analytic local parameter disks isolating them, on whose boundary $h_*$ stays nonzero, and small tubes elsewhere free of zeros. Select finitely many receiver loads whose jets through the corresponding order minus one form an invertible square matrix. At the base, an additional receiver combination approximating $h_*$ in $C^r$ and correcting its jets exactly makes $(h_*-p_h)/h_*$ arbitrarily small in $C^1$ on the real wall by elementary Taylor division, using $r$ at least two above the largest real vanishing order. The jet correction has arbitrarily small coefficients because the starting approximation is close. For $g$ it suffices to match those jets; bounded quotient is enough.

For a nearby $h$, impose the same finite number of *holomorphic remainders* on each disk rather than dividing at separately chosen roots. The monic polynomial formed from the zeros of $h$ in each disk has the fixed degree, and its coefficients vary continuously via contour power sums. Division remainders modulo that polynomial are continuous linear functionals on holomorphic functions, also continuous in $h$; at the base they are the ordinary jets in different coordinates. The previously invertible receiver matrix stays invertible. Coefficients correcting $p_g,p_h$ therefore vary continuously, and the quotients $(g-p_g)/h$, $(h-p_h)/h$ are holomorphic on the smaller disks and continuous in $C^1$ there, by contour division. Away from the disks ordinary division applies. All the finitely used loads and plane loads vary continuously on a small common complex collar about each base parameter by analytic boundary regularity for the fixed analytic wall (or holomorphic continuation of the local analytic extensions with their uniform bounds on compact frequency bands). The strict smallness chosen for $\psi_0$ thus persists near the base. If $h_*$ has no real zeros, use the same argument without any jet constraints. Compactness of the finite-dimensional unit conormal sphere and of the direction/frequency sets gives a uniform finite cover.

Take $\eta$ smaller than the fixed coercivity constant divided by twice the multiplication and operator bounds. Pairing the second identity of (2) with $w$ shows
\[
 c_1\|w\|_{H^{1/2}}^2\le|\langle w,h\rangle|
 \le C\|\mathcal R_k w\|_2+\tfrac{c_1}{2}\|w\|_{H^{1/2}}^2 .
\]
The first identity, Green's formula and the same multiplier bound now prove (1). This proof uses the one-dimensional analytic wall: only finitely many jet conditions have to be matched at a limiting conormal zero set. A conormal zero along an entire curve on a wall of higher dimension removes that finite interpolation step.

## 3. Tuned eigenvalues and the physical incident plane

Put $H\alpha=\sum_i\alpha_i h_i$, $W=PH$. The projected interior/exterior trace equations are
\[
 f=Pg-W\alpha,\qquad
 [(\lambda-k^2)I-M]\alpha=-r,\quad
 M_{ij}=\langle Ph_j,h_i\rangle,\quad
 r_i=\langle Pg,h_i\rangle ,
\]
where $g$ is the given physical plane load (only in this equation, without conjugation). The matrix $M$ is complex symmetric because $P$ is reciprocal and the $h_i$ are real, so its imaginary Hermitian part $G$ has *real* entries. Exact exterior flux gives $\alpha^*G\alpha=c_k\|\mathcal R_k W\alpha\|_2^2$ with $c_k>0$. Reciprocity and (1) imply, for every complex coefficient vector,
\[
 |\alpha^*r|=\left|\int_\Gamma g\,W\bar\alpha\right|
 \le C\|\mathcal R_k W\bar\alpha\|_2
 = C\|\mathcal R_k W\alpha\|_2.
\]
The last equality uses the real matrix $G$. Taking the imaginary part of the finite equation paired with $\alpha$ gives $c_k\|\mathcal R_k W\alpha\|_2^2\le|\alpha^*r|$, so the resonant radiation norm is bounded regardless of the pole width or real detuning. Applying (1) once more bounds its supremum. Homogeneity extends (1) from unit coefficients to all scalings. The background aperture trace $Pg$ is uniformly bounded by rotated coercivity and its radiation is uniformly bounded; the closed-chamber response is likewise bounded. If no interior pole occurs the background estimate alone suffices. A finite cover of a compact positive frequency interval finishes.

**What worked.** Multiplication by a smooth scalar test preserves *every* aperture-supported trace space. Division modulo finite real-analytic zeros lets the plane load be tested by finitely many smooth receivers plus precisely such a multiplier of the exciting conormal. The resulting radiation bound survives arbitrary width collapse and cancellation inside the full resonant eigenspace. **Limit.** The chamber must be fixed, or must retain uniform elliptic, spectral and analytic division constants. This proof gives no arbitrary-obstacle bound at the second planar ball threshold. Likewise a smooth solid obtained by thickening the wall separately at each fixed aperture configuration has the screen bound in its individual thin limit; no uniform two-parameter thickening assertion is made.


## 4. Near probes, nonnegative wall impedances, and separated fixed chambers

All receiver estimates in sections 2–3 also apply to potential evaluation and a fixed finite number of its derivatives on any compact subset of the exterior of $\bar D$, and to incoming point sources on any such separate free set. The associated closed-wall loads are analytic in the wall variable with uniform bounds locally in these parameters. The same finite interpolation and multiplier proof bounds their pairing with a resonant residue by its *far* $L^2$ norm. The regular closed-wall and background terms also have uniform free-compact bounds. By linear superposition this bounds the single-site response to layer potentials with $L^1$ source density on a fixed separate free contour, including their source normal derivatives.

The estimates even allow a real nonnegative surface interaction on the opened part, interpreted by the closed form $\int|w|^2d\nu$ for a nonnegative capacitary measure on $\Gamma$. Use the compressions of $C_A+\nu$ on the domain $X_A\cap L^2(\nu)$ with the norm combining $H^{1/2}$ and $L^2(\nu)$. The rotated form remains coercive uniformly in $\nu$ since its real part gains $\int|w|^2d\nu$. Multiplication by $\psi$ has uniformly bounded norm in this space. In the division estimates the form and multiplier constants are independent of $\nu$, and all flux and transpose identities persist since the added term is real and symmetric. This variant treats finite or varying positive wall densities directly on the fixed curve.

Now fix finitely many disjoint analytic Jordan *solids* $\bar D_i$ with positive mutual distances, with arbitrary partial screens on their walls (so no pair of walls is nested). There is a uniform one-plane-wave angular bound for the jointly scattering collection over all aperture configurations and a prescribed compact positive frequency band. Choose two nested smooth free reporting curves for each site in disjoint thin exterior collars, with the outer curves enclosing the inner curves. For each actual joint solution decompose the scattered field into outgoing pieces $v_i$ supported on the individual screens, using the Green representation on the outer reporting curves or the individual screen sources. Each is Helmholtz outside its own wall and the effective illumination for site $i$ is $I+\sum_{j\ne i}v_j$.

Suppose $M=\max_i\|v_i\|_{C^1(\mathrm{outer\ reporting\ curve}_i)}$ were unbounded on a sequence. Normalize all the outgoing pieces by $M$. The sources of each other normalized piece can be represented by single and double layers on its outer reporting curve with uniformly bounded densities (its normalized boundary Cauchy traces). By the single-site incoming and near-field bounds just proved, between the closer reporting curve and the farther one, each normalized piece has uniformly bounded derivatives to any fixed order. In particular the normalized Cauchy traces on each farther curve have convergent subsequences in $C^1$ (use two orders more than required). The limiting collection contains a nonzero outgoing piece. One may take the frequency subsequence converging within the same compact positive band. The limiting pieces extend as outgoing solutions throughout each reporting-circle exterior by their limiting layer representations. The total normalized far pattern has bounded forward value; the optical theorem for the *unnormalized unit plane incidence* gives
\[
 \left\|\sum_i F_i/M\right\|_2^2
           \le C\,\frac{|\sum_i F_i(d)/M|}{M}\longrightarrow0 .
\]
Thus their limiting sum is zero in the unbounded common exterior by Rellich. Since the reporting solid neighborhoods are disjoint, each limiting piece extends analytically through its own reporting curve by minus the other pieces, agreeing on an exterior collar. It is then an entire outgoing solution and vanishes identically. This contradicts the nonzero limiting trace. The proof needs no small interaction hypothesis between the fixed separated sites.

**What worked.** Fixed-wall interpolation controls analytic source and observation probes in the free regions, so interaction between separate sites cannot hide an unbounded exterior field. This establishes a frequency-uniform bound for arbitrary multiply slitted configurations on any fixed finite collection of disjoint nonnested analytic walls. **Limit.** The compactness argument uses the fixed separation and an exterior free contour about each whole site. A wall nested inside another wall does not have the required exterior decomposition through the surrounding chamber.

# Sharpness of the three-dimensional second ball threshold for a single plane-wave amplitude

In three dimensions put $k=1$ and $a=j_{3/2,1}$, the first zero of the spherical Bessel function $j_1$. There are bounded admissible smooth sound-soft solids strictly inside the fixed ball $B_a$ whose **one fixed incident plane-wave** far-field values at the forward direction are unbounded. Even a single fixed smooth positive normalized receiver can have unbounded amplitude along the construction. The direction, frequency, center and that receiver are independent of the sequence. Thus the strict threshold in [the uniform estimate](one-wave-second-guard-threshold.md) is sharp in three dimensions. Below, a far amplitude is the coefficient of $e^{ikr}/r$, without an extra far-field constant. A change of convention only multiplies readings by a fixed nonzero constant.

## 1. A dipole resonance coupled through alternating apertures

It is convenient first to keep the sphere at radius one and tune frequency just below $a$. Write $S$ for the rotation by $\pi/m$ about $e_z$ followed by reflection $z\mapsto-z$, for an integer $m\ge3$. This generates a cyclic group of order $2m$. Consider the real character $\chi(S)=-1$. Restricted to this character sector, the unit-ball Dirichlet eigenvalue $\lambda=a^2$ is simple, with eigenfunction proportional to $j_1(ar)z/r$. Its outward conormal $h$ on the unit sphere is a nonzero real multiple of $z$. Indeed the full eigenspace consists of the three first dipoles, and the two horizontal dipoles do not transform by $\chi$. This familiar first positive-angular-order ball eigenvalue has no other spherical degeneracy: $a\in(\pi,2\pi)$ is the unique first dipole root there; the first radial root of every degree $l\ge2$ is strictly larger by the angular centrifugal potential, and the radial monopole roots are integer multiples of $\pi$.

For a fixed stagger parameter $0<t<1$ form an orbit of $2m$ points
\[
 x_j(t)=\big(\sqrt{1-t^2}\cos(j\pi/m),\sqrt{1-t^2}\sin(j\pi/m),(-1)^j t\big).
\]
Remove congruent geodesic caps of radius $\epsilon$ centered on the orbit, taking $\epsilon$ small enough for disjoint closures. The rest of the sphere is a sound-soft screen. Fluid on both sides communicates through the openings. Work initially in the $\chi$ sector; the physical input will always be the fixed horizontal plane $I=e^{ik e_x\cdot x}$, projected onto this sector when needed.

Let $X_\epsilon$ be the closed $H^{1/2}(S^2)$ trace space of functions supported on the closed caps, in the indicated sector (equivalently the supported trace space of the open caps). Let $T=T(k)$ denote the unit-sphere exterior outgoing DtN. Let $L=L(k)$ denote the regularized interior DtN form with the above dipole eigenfunction projected out, as in section 1 of the [companion proof](one-wave-second-guard-threshold.md). Locally in real $k$ around $a$, both maps are bounded and vary continuously; the isolated interior dipole pole has been removed. Their real difference has positive principal symbol $2|\xi|$ and a uniform Gårding lower bound. Here this also follows from spherical harmonic diagonalization: aside from the removed degree, the regular radial logarithmic derivatives and outgoing derivatives differ by $2l+O(1)$ uniformly for $k$ in a small compact band. The removed degree contributes only a bounded real finite-dimensional term. Let $C_\epsilon=(L-T)|_{X_\epsilon}$ denote form compression and $P_\epsilon=C_\epsilon^{-1}$ its inverse from the dual supported test space. On $X_\epsilon$ the real part is strictly coercive for small $\epsilon$, since the Sobolev embedding $H^{1/2}(S^2)\subset L^4$ gives $\|v\|_2\le C_m\epsilon^{1/2}\|v\|_{H^{1/2}}$. The inverse norm and direct norm are bounded uniformly in small $\epsilon$ and $k$ in the band, for each fixed $m,t$.

Let $w=P_\epsilon h$, using restriction of the functional $h$ to the caps. For a smooth real or complex receiver test $s$ on the sphere the functional norm on $X_\epsilon$ is at most $C_m\epsilon^{3/2}\sup_{\mathrm{caps}}|s|$ by the same embedding. Since $h(x_0(t))\ne0$, its norm is also at least $c_{m,t}\epsilon^{3/2}$: use a fixed smooth nonnegative bump scaled to size $\epsilon$ on the first cap and extend by the alternating group action. Its integral is comparable to $\epsilon^2$ while its $H^{1/2}$ norm is $O_m(\epsilon^{1/2})$ by local scaling. Consequently
\[
 \Re\langle w,h\rangle\ge c_{m,t}\epsilon^3,\qquad
 |\langle w,h\rangle|\le C_{m,t}\epsilon^3,\qquad
 \|w\|_1\le C_{m,t}\epsilon^3 .                            \tag{1}
\]
The first inequality uses real coercivity applied to $w$ and the uniform upper norm of $C_\epsilon$. Each cap integral of $w$ equals $(-1)^j b_\epsilon$, where $b_\epsilon$ is the first cap integral. Since $h$ varies from its cap-center value by $O(\epsilon)$, (1) implies $|b_\epsilon|\ge c'_{m,t}\epsilon^3$. Thus
\[
 w/b_\epsilon\longrightarrow \sum_{j=0}^{2m-1}(-1)^j\delta_{x_j(t)}          \tag{2}
\]
on every fixed smooth kernel, uniformly over the compact frequency band for families of kernels with bounded first spatial derivatives. Indeed after subtracting the cap-center values, the error is at most $C\epsilon\|w\|_1/|b_\epsilon|$. This argument requires neither a small-window expansion beyond its first nonzero mass nor a fixed sign of complex $w$ on a cap.

For each small $\epsilon$ tune a real $k_\epsilon<a$ so that
\[
 \lambda-k_\epsilon^2=\Re\langle P_\epsilon(k_\epsilon)h,h\rangle .
\]
At $k=a$ the difference of the two sides is strictly negative by (1), while at $k=a-\epsilon$ it is positive for small $\epsilon$ by its uniform upper bound. Therefore a real solution exists by continuity and tends to $a$ from below.

## 2. The exact width and the physical plane coupling

Write $\mathcal R_kv$ for the far field of the outgoing exterior solution on the unit sphere with Dirichlet trace $v$. This is smoothing even on distributions supported on the sphere. For example, in the degree-$l$ spherical harmonic basis its multiplier is $(-i)^{l+1}/(k h_l^{(1)}(k))$. It is bounded from finite measures into smooth angular functions uniformly in a small compact positive frequency band, including derivatives of its kernel in the source point. Write $g=(\partial_\nu-T)I$ and use its $\chi$ projection on $X_\epsilon$.

Let $f$ be the aperture trace of the total field in this sector. The dipole compatibility system, tested on supported aperture traces, is exactly as in (1) of the companion proof. It gives
\[
 f=P_\epsilon g
      +w\frac{\langle P_\epsilon g,h\rangle}
               {\lambda-k_\epsilon^2-\langle w,h\rangle}.
\]
The outgoing amplitude is the sum of the sealed sphere scattered amplitude in this sector and $\mathcal R_k f$. The first is uniformly bounded in $L^2$ for $k$ near $a$, independently of $m$, since projection is a contraction. The background addition $\mathcal R_k P_\epsilon g$ tends to zero for each fixed $m,t$ by the supported functional bound and Sobolev embedding.

The map $P_\epsilon$ is symmetric for the bilinear pairing (the sector is real, and both the interior and outgoing DtN maps are reciprocal). Since $h$ is real, Green's formula and the exact exterior flux identity give
\[
 \langle P_\epsilon g,h\rangle=\int_{S^2}wg
             =4\pi(\mathcal R_k w)(-e_x),\qquad
 \Im\langle w,h\rangle=k\|\mathcal R_k w\|_{L^2(S^2)}^2 .
\]
The first identity also follows from the outgoing sphere multipliers by expanding the incident plane. Angular projection of $g$ has no effect because $w$ is already in the same real character. Radiative injectivity makes the denominator nonzero. At the tuned real frequency the additional rank-one amplitude is therefore
\[
 \frac{4\pi i}{k}
  \frac{(\mathcal R_k w)(-e_x)\,\mathcal R_k w}
       {\|\mathcal R_k w\|_2^2} .                          \tag{3}
\]
A scalar phase of $w$ has no effect on either the norm or the absolute receiver reading of this term. By (2), for fixed $m,t$ its absolute size in each such evaluation tends to that obtained by replacing $\mathcal R_k w$ by the far amplitude $\mathcal R_a\mu_m(t)$ of the measure
\[
 \mu_m(t)=(2m)^{-1}\sum_{j=0}^{2m-1}(-1)^j\delta_{x_j(t)} .
\]

## 3. A large equatorial point value and a fixed smooth receiver

Put $Q_m=\mathcal R_a\mu_m(0)$, $\delta_m=\|Q_m\|_2$. Only azimuthal orders $h\equiv m\pmod{2m}$ occur, and equatorial parity permits only $l=m,m+2,\ldots$. If $y=e_x$ and $c_l=(-i)^{l+1}/(a h_l^{(1)}(a))$, the degree-$l$ block is
\[
 c_l\sum_{h\equiv m\ (2m),\ |h|\le l}\overline{Y_{lh}(y)}Y_{lh}.
\]
At degree $m$ the squared evaluation sum is
\[
 A_m=2|Y_{mm}(y)|^2
  =\frac{2m+1}{2\pi}\frac{\binom{2m}{m}}{4^m}
  \asymp\sqrt m .
\]
The block's peak at $y$ is $|c_m|A_m$ and its $L^2$ norm is $|c_m|\sqrt{A_m}$. For all higher $l$ the evaluation sum is at most $(2l+1)/(4\pi)$ by addition. At fixed $a$ large-order recurrence gives $|c_l/c_m|\le 2(a/m)^{l-m}$ for $l>m$ sufficiently large $m$: the spherical $y_l(a)$ are eventually negative with increasing absolute values, so the recurrence implies $|y_{l+1}|\ge (l/a)|y_l|$, and $|h_m|\le2|y_m|$. The first omitted degree is $m+2$, making the peak tail relative to the leading peak $O_a(m^{-3/2})$ and the norm tail relative to its leading block $O_a(m^{-7/4})$. In particular $\delta_m\to0$, and
\[
 |Q_m(-e_x)|=|Q_m(e_x)|\ge c\,m^{1/4}\delta_m.            \tag{4}
\]
These calculations concern a genuine outgoing sphere Dirichlet amplitude, including its radial multiplier.

Choose the positive stagger $t_m=\delta_m$ for all sufficiently large $m$. Smoothness of the fixed outgoing kernel gives uniformly in $m$, in the uniform angular norm,
\[
 P_m:=\mathcal R_a\mu_m(t_m)=Q_m+\delta_m D_m+O(\delta_m^2).
\]
Here $D_m$ is the far field of the functional $s\mapsto(2m)^{-1}\sum_j \partial_{e_z}s(x_j(0))$, since the alternating signs cancel the alternating vertical velocities. Each $D_m$ is odd under the $z$ reflection, and vanishes at $\pm e_x$. It converges smoothly to the field $D$ of the continuous equatorial mean of that normal derivative; equidistant angular quadrature and the smooth kernel prove this directly. The dipole receiver $\rho_1(\omega)=\omega_z$ has $\int\rho_1 D\ne0$, since the input distribution applied to the linear harmonic $x_z$ is one and the degree-one exterior multiplier is nonzero. For the same reason $\int\rho_1D_m$ is this same nonzero number for every $m$. This receiver annihilates $Q_m$ identically. Equations (4) and the Taylor bounds imply
\[
 \|P_m\|_2\le C\delta_m,\quad
 |P_m(-e_x)|\ge c m^{1/4}\delta_m,\quad
 \left|\int_{S^2}\omega_zP_m(\omega)\,dS\right|\ge c'\delta_m .
\]
Thus both the norm of (3) and its absolute reading by the **fixed dipole receiver** tend to infinity after choosing sufficiently small apertures for each $m$ and then sending $m\to\infty$. All other sectors are orthogonal to this smooth receiver. Only the bounded sealed-sphere background and an aperture correction tending to zero for each fixed $m$ need be subtracted.

There is also a fixed nonnegative normalized receiver, such as $(1+\omega_z)/(4\pi)$. Its added constant samples only the trivial sector of $S$, which contains no interior eigenfunction at $\lambda$. In that sector the unregularized interior DtN difference is uniformly Gårding in the same frequency band; compression to small supports gives real coercivity as before. Its aperture correction tends to zero for each fixed $m$, and the closed sphere monopole remains bounded independently of $m$. Thus the fixed positive receiver reading also diverges. In exactly the same way any sufficiently small fixed $\tau>0$ supplies a single broad Gaussian with density proportional to $e^{\tau\omega_z}$: its odd part has nonzero pairing with $D$ by the dipole derivative at $\tau=0$, and it annihilates $Q_m$ by axial symmetry. Its even part lies in the trivial sector. This last assertion makes no claim of a uniform divergence rate in the Gaussian width.

The full column's $L^2$ norm is at least that of its $\chi$ projection, so it diverges. The optical theorem for a fixed real plane incidence on a sound-soft obstacle then makes the imaginary part of the forward amplitude diverge as well. The incident wave was not varied to access other angular channels.

## 4. From screens to smooth compact solids at one fixed frequency

For each fixed $m,t_m$ choose the tuned $\epsilon$ sufficiently small to retain the above lower bounds and make the trivial-sector correction bounded. A compact sphere with finitely many disjoint round openings is a smooth screen with boundary. It admits smooth solid outer neighborhoods containing the screen and lying within arbitrarily small distance of it, with connected exterior through all the openings (round the narrow tubular rim, inside and outside). For any such approximants shrinking to the fixed screen its Dirichlet spaces Mosco-converge: the condition of vanishing quasi-everywhere on the screen is inherited by weak limits because each obstacle contains it; smooth compactly supported functions away from the screen vanish on all sufficiently thin approximants, proving recovery by density. Exterior scattering at the fixed tuned real frequency converges in the observation norms used here. For detail, truncate on a larger reporting sphere with exact outgoing DtN. An unbounded normalized sequence would have a weak $H^1$ limit solving the screen problem by Mosco, compact $L^2$ embedding and the fixed DtN. Its homogeneous radiating solution is zero because the screen complement is connected through the apertures; strong $L^2$ convergence and Gårding of the truncated form then contradict normalization. The same compactness proof with the fixed forcing gives weak convergence of solutions and convergence of their far amplitudes through the smoothing exterior kernel. Symmetric smooth approximants may be used; they are not required after the screen's large actual reading has been obtained.

Finally dilate each approximating solid by its tuned $k_\epsilon$. Its new physical frequency is exactly one; its far field in dimension three is multiplied by $k_\epsilon$, which tends to $a>0$. Choose the approximant thickness below $a/k_\epsilon-1$, possible since $k_\epsilon<a$. The resulting closed solid is strictly inside the same fixed ball $B_a$. Scaling again treats any positive prescribed frequency and the corresponding radius $a/k$. In particular every larger fixed centered guard admits the same unbounded family.

**What worked.** The first nonradial interior resonance has a whole equator of conormal zeros. Tiny ports on alternating sides produce a high angular component with large point-to-energy ratio. A much smaller stagger leaves a low dipole sufficient for a fixed smooth receiver. Real frequency tuning and the exact outgoing flux turn both couplings into large one-plane-wave physical readings. **Limit.** The proof is three-dimensional and uses very small openings and fine real tuning. It gives no quantitative stability under fixed-size fabrication or geometric perturbations and does not furnish equal far-field columns for two obstacles.


## 5. The sharp threshold in every dimension $n\ge3$

For higher dimensions set $\gamma=(n-2)/2>0$ and $a=j_{\gamma+1,1}$. Retain the same $2m$ points in the first three coordinates, with all remaining coordinates zero. Use the rotation in the $(x_1,x_2)$ plane followed by $x_3$ reflection as above, together with independent reflections of each extra coordinate. Impose the alternating character on the rotation-reflection and the trivial character on the extra reflections. The only retained degree-one harmonic is $x_3$. The first higher angular Dirichlet root remains above $a$, while the radial monopole roots interlace strictly with those of degree one. This isolates the simple $x_3$ dipole. In boundary dimension $n-1$, $H^{1/2}$ embeds in $L^{2(n-1)/(n-2)}$. For cap-supported tests the previous $L^2$ factor remains $\epsilon^{1/2}$ and the $L^1$ factor becomes $\epsilon^{n/2}$. The norm of a rescaled cap bump is $O(\epsilon^{(n-2)/2})$; hence all the cap mass and scalar shift estimates of order $\epsilon^3$ become order $\epsilon^n$. The oriented aperture masses and the frequency tuning apply unchanged. Exterior far trace, directional reciprocity and the radiation identity have the same form with nonzero dimension- and frequency-dependent constants bounded above and below near $a$.

We give the angular estimate in detail, since the coarse bound by the full spherical harmonic dimension alone loses powers in large dimension. The addition kernel at degree $l$ is
\[
 Z_l(x\cdot y)=\frac{l+\gamma}{\gamma\,|S^{n-1}|}\,C_l^\gamma(x\cdot y).
\]
On the chosen great circle, the Gegenbauer generating function splits into factors $(1-re^{it})^{-\gamma}(1-re^{-it})^{-\gamma}$, giving positive Fourier coefficients
\[
 C_l^\gamma(\cos t)=\sum_{j=0}^l b_j b_{l-j}e^{i(l-2j)t},
 \qquad b_j=(\gamma)_j/j!\asymp_n (1+j)^{\gamma-1}.
\]
The signed finite circle average retains only $h=l-2j\equiv m\pmod{2m}$. The point evaluation of its degree-$l$ component before the radial multiplier is therefore the positive number $A_l$ given by the corresponding sum. Its squared $L^2$ norm is also $A_l$: the discrete signed circle average is the orthogonal projection of an evaluation vector onto the character of the cyclic rotations of the great circle. For $l=m$ one gets $A_m=2(m+\gamma)b_m/(\gamma|S^{n-1}|)\asymp_n m^\gamma$. For $l=m+2s$, $s\ge0$,
\[
 A_{m+2s}/A_m\ \le C_n(1+s)^{2|\gamma-1|+3}.
\]
Indeed $|h|\ge m$ makes one of $j,l-j$ at most $s$, while the other is between $m$ and $m+2s$ (more precisely it is at least $m+s$). Their product divided by $b_m$ is bounded by the corresponding polynomial in $1+s$. At most $O(1+s)$ retained values contribute, and $(l+\gamma)/(m+\gamma)\le C(1+s)$. All other $l$ below $m$ or of wrong parity give zero. Radial outgoing multipliers are fixed nonzero factors times $(-i)^l/H_{l+\gamma}^{(1)}(a)$. The fixed-order-step recurrence and eventual negative growing Neumann values give the same tail ratio $\le C_n(a/m)^{2s}$ as in dimension three. Summing the polynomially weighted geometric tail shows that the leading block gives point/energy ratio asymptotic to $\sqrt{A_m}$, of order $m^{(n-2)/4}$. The stagger derivative now picks the same $x_3$ dipole; the singly positive smooth receiver, and the regularized/trivial sector arguments, follow exactly as in sections 2–4. The optical theorem still forces forward divergence. A dilation of the obstacle multiplies its far amplitude by the dilation to the power $(n-1)/2$, bounded away from zero here.

Thus the universal uniform far-amplitude range for every $n\ge3$ is precisely $kR<j_{n/2,1}$. At and above the endpoint, actual bounded smooth bodies can have arbitrarily large one-plane-wave forward readings and arbitrarily large readings on a fixed smooth positive receiver. The construction does not give a planar lower example: its concentration factor has exponent zero in $n=2$, where a conormal-nodal equator consists of two points. [NIST Gegenbauer generating function](https://dlmf.nist.gov/18.12.E4)

The separate three-dimensional [angular diagnostic](alternating_aperture_peak_check.py) checks the truncation numerically at $m=8,16,32,64,128$. The true block ratio to its leading expression rose from $0.957052$ to $0.999846$. A tentative $4\%$ accuracy estimate already at $m=8$ failed (the discrepancy there is about $4.295\%$); the rigorous argument uses the asymptotic tail and needs no such small-$m$ assumption.


## 6. A fixed Gaussian steered forward with its central line outside the actual solids

For $n\ge3$ one may take as the single receiver a Gaussian centered at the **incident direction** $d=e_1$, with its waist at any prescribed $p=P e_3$, in particular $P=a$. At fixed $k=1$ its normalized angular measure is proportional to $e^{\tau\omega_1+iP\omega_3}\,dS$, with a single sufficiently large finite $\tau$. When $P=a$ the central line is tangent to the boundary of the containing ball and misses every actual approximating solid strictly inside it. The construction now perturbs relative port heights to obtain an even angular contribution. The angular phase factor is held fixed through the final dilation; before scaling a screen at frequency $k_\epsilon$ it corresponds to waist $p/k_\epsilon$.

Keep $\delta_m=\|Q_m\|_2$ and set $u_m=\delta_m^2$. The even- and odd-indexed cap centers have respective heights $+u_m(1+\delta_m)$ and $-u_m(1-\delta_m)$, with the same azimuths as before and all cap radii equal. Pure rotations through $2\pi/m$, reflection of the second coordinate, and reflections of any extra coordinates $x_4,\ldots,x_n$ still preserve the screen. Use the subspace even in those extra coordinates; it contains both the fixed incident plane and the receiver. The dipoles $x_1,x_2,x_3$ are the only three resonant modes in this subspace. Remove all three to construct one uniformly regularized real interior form, then compress $C_\epsilon=L-T$ to the supported caps and invert as before. Write $h_i(x)=c_0 x_i$ for the respective equally normalized conormals and $w_i=P_\epsilon h_i$. The $3\times3$ matrix $\langle w_i,h_j\rangle$ is diagonal with equal horizontal entries: it commutes with the surviving planar rotations and reflection, and those rotations have no fixed nonzero horizontal vector for $m\ge3$.

For fixed $m$, let $L_\epsilon$ be the self-energy of the constant functional on *one* cap for the compressed positive model $M=2(1-\Delta_{S^{n-1}})^{1/2}$; $L_\epsilon\asymp_n\epsilon^n$ independently of the cap center. For every smooth $h$, and each cap separately, one has
\[
 \int_{\mathrm{cap}_j}P_\epsilon h
             =L_\epsilon\,h(x_j)+o_m(\epsilon^n) .         \tag{5}
\]
This is uniform for $k$ in the given compact band and the current fixed separated cap sites. To verify it, first compress the direct sum of the single-cap forms $M$ to the cap union with zero cross entries. The high spherical coefficients of the regularized $L-T$ and $M$ differ by a uniformly bounded order-zero multiplier, so its supported operator norm from the trace space to its dual is $O_m(\epsilon)$ by the $L^2$ embedding estimate. Off-diagonal terms of $M$ have a smooth bounded kernel between separated cap neighborhoods, hence their relative form norm is $O_m(\epsilon^n)$ by the $L^1$ estimate. The diagonal sum is uniformly positive in $H^{1/2}$ for fixed $m$ and small $\epsilon$, equivalently by these same estimates and global ellipticity. Its inverse therefore differs by $o_m(1)$ in dual-to-trace norm from $P_\epsilon$. The restricted functional of $h$ has norm $O_m(\epsilon^{n/2})$; replacing $h$ by its cap-center values costs $O_m(\epsilon^{n/2+1})$. Integrating the solution on one cap is another $O_m(\epsilon^{n/2})$ functional. The single-cap diagonal integral is precisely $L_\epsilon h(x_j)$ by spherical rotations and the identical cap radii. This proves (5). Common extra-coordinate symmetry, if imposed, preserves the source, the diagonal model and the cap integrals in this application.

Tune $k_\epsilon<a$ to the vertical real self-energy as before. Formula (5) and testing $w_i$ against the smooth $h_i$ give
\[
 \Re\langle w_i,h_i\rangle/L_\epsilon
                 \longrightarrow\sum_{j=0}^{2m-1}|h_i(x_j)|^2 .
\]
For $i=3$ this is $O(m u_m^2)$ and positive; for each horizontal $i$ it is at least $c m$ with $c>0$ fixed for large $m$ (equidistant azimuths on each orbit). Thus for each sufficiently large fixed $m$, at the tuned $k_\epsilon$ each horizontal detuning has absolute value at least $c_m\epsilon^n$. The numerators of their rank-one amplitudes contain two $O_m(\epsilon^n)$ factors, since each $w_i$ has $L^1$ norm $O_m(\epsilon^n)$ and the plane and exterior far kernels are smooth. Both horizontal corrections tend to zero. The remaining regular background likewise tends to the ordinary sealed sphere column. This treats even receivers that are not themselves in the invariant vertical sector.

By (5), for fixed $m$ the normalized vertical radiation at small openings is that of the signed point measure with weights proportional to $h_3(x_j)$. Dividing those weights by $2m c_0u_m$ gives $[(-1)^j+\delta_m]/(2m)$. Smoothness of the exterior radiation kernel and the $O(u_m)$ port displacements from the equator give, in $C^0$,
\[
 \mathcal P_m=Q_m+\delta_m H_m+O(u_m),\qquad
 H_m=\mathcal R_a\!\left[(2m)^{-1}\sum_j\delta_{x_j(0)}\right]
       \ \longrightarrow\ H
\]
smoothly, where $H$ is the exterior sphere far response to positive uniform mass on the equatorial great circle. The monopole harmonic in $H$ is nonzero. Since $\|H_m\|_\infty$ stays bounded, $\|\mathcal P_m\|\le C\delta_m$ and $|\mathcal P_m(-e_1)|\ge c m^{(n-2)/4}\delta_m$. For any fixed smooth receiver $\rho$, $\int\rho Q_m=o(\delta_m)$: all rotation harmonics of $Q_m$ have azimuthal order at least $m$ in absolute value, and $\|Q_m/\delta_m\|_2=1$. It remains to ensure $\int \rho H\ne0$ for the specified Gaussian.

The analytic function $H$ is invariant under all rotations of the first two coordinates and under $O(n-2)$ in their orthogonal complement. In a neighborhood of $e_1$ it is therefore an analytic function of $s=\omega_3^2+\cdots+\omega_n^2$. Its first nonzero Taylor term is $c_*s^q$ for some finite $q$, since a function vanishing in this neighborhood would vanish everywhere and contradict the nonzero monopole. Integration against the probability density proportional to $e^{\tau\omega_1}$ localizes on a radius of order $\tau^{-1/2}$ around $e_1$. More explicitly, in local tangent coordinates $(\omega_2,\ldots,\omega_n)$, rescaling by $\sqrt{\tau}$ gives the standard Gaussian density, with exponential integrable bounds for all fixed moments; the complement of a fixed chart is exponentially small. Consequently
\[
 \lim_{\tau\to\infty}\tau^q
 \frac{\int e^{\tau\omega_1+iP\omega_3}H(\omega)\,dS}
      {\int e^{\tau\omega_1}\,dS}
  =\frac{c_*}{(2\pi)^{(n-1)/2}}\int_{\mathbb R^{n-1}}
        (z_3^2+\cdots+z_n^2)^q e^{-|z|^2/2}\,dz\ne0 ,
\]
where $z=(z_2,\ldots,z_n)$ ranges over the tangent plane. For each prescribed $P$ choose one sufficiently large finite $\tau$; the associated fixed smooth receiver then reads $\mathcal P_m$ with modulus at least $c'\delta_m$ for large $m$. Substitution in the tuned rank-one formula proves divergence. The same sequential approximation by smooth solid neighborhoods and dilation treats the exact fixed physical frequency. In particular a forward Gaussian beam whose central line passes through no material can have no finite shape-uniform signed reading bound for the entire threshold-ball class.

**What worked.** Congruent caps of slightly different heights bias the vertical residue toward the uniformly weighted equator. This provides the missing smooth forward-receiver component without losing the concentrated plane coupling. Horizontal dipoles are quantitatively detuned. **Limit.** The central ray is geometrically excluded from each body; the beam still has a nonzero angular width. No assertion invokes a ray-optics model.


## 7. Single ball topology, vanishing material volume, and an inverse radius consequence

Once $m$, the ports, and the tuned real frequency have been fixed, the large readings survive an additional topological simplification. Connect successive ports in azimuthal order on the sphere by $2m-1$ disjoint smooth arcs, buried in a common equatorial band, to make a nonclosed chain. Choose the arcs as successive subarcs of a single stepped or smoothly interpolated simple arc from the first center to the last. Their interiors avoid the ports and each other. Remove narrow strips along these arcs as additional openings, rounding the joins inside a comparably small neighborhood. Their widths can decrease to zero after the tuned screen has been chosen.

A finite smooth arc has zero ambient $H^1$ capacity in every $n\ge3$: in dimension three take a logarithmic radial cutoff in its normal two-plane and cap the endpoints by small balls; in larger dimensions a power cutoff suffices. Hence the successive slit screens have the same Mosco limit as the original screen. Indeed their zero conditions are eventually enforced on every compact screen subpatch separated from the arcs, so the weak limit vanishes quasi-everywhere off the arcs; exhausting that part and using capacity zero gives the original full screen condition. Recovery of compact test functions supported away from the original screen is immediate. Equivalently use a nested sequence of open slender necks. The fixed-real-frequency exterior convergence in section 4 applies again. Thus one can keep the desired strict reading bounds after replacing the separate holes by one connected opening.

The chain can be chosen explicitly unknotted. Represent the centers along the equatorial angle interval cut in the one unused gap. A small smooth transverse transport of this simple equatorial arc passes through the staggered centers. Its nonclosed subarc with the attached individual caps and thin connecting strips has a smoothly rounded regular neighborhood isotopic to a round $(n-1)$-disk in the sphere: in a tube of the arc shrink the transverse radii of the rounded caps to the neck width, followed by contraction along the arc in that same chart. The remaining screen is also a smooth closed $(n-1)$-disk. A sufficiently thin rounded normal thickening is a single compact smooth solid diffeomorphic to a closed $n$-ball. For each fixed screen its volume tends to zero with thickness and its surface area tends to twice the area of the screen; the rounded rim contribution tends to zero. The thickness can be taken arbitrarily small after selecting the angular response. Therefore the final scaled counterexamples can be chosen with volume tending to zero and surface areas uniformly bounded, while retaining ball topology and strict containment in the fixed threshold ball. Smooth $C^2$-close real-analytic boundaries can also be chosen after each fixed solid is obtained: smooth defining functions on a compact tube admit polynomial approximation with their first two derivatives, preserving a normal graph, and ordinary forward continuity preserves the strict fixed-frequency margin. Only the nearby bounded component defined by that graph is used.

For every $\eta>0$ smaller than $a$, the uniform upper theorem gives a finite bound on this fixed receiver for all generators contained in *any translated* ball of radius $(a-\eta)/k$. The endpoint construction provides an actual ball-topology soft generator inside the radius-$a/k$ ball whose reading strictly exceeds that bound. Thus this one scalar datum certifies an a priori location-free lower bound $(a-\eta)/k$ on the circumradius of every exact far-field match, within $\eta/k$ of the containing radius of the constructed true solid. The individual uniform upper constants may become large as $\eta\downarrow0$.

**What worked.** The topology-changing paths are individually polar in the physical dimension, and the small slit widths and wall thicknesses are chosen only after each resonant response is fixed. This preserves the large measured value even for an analytic ball-topology solid of arbitrarily small material volume. **Limit.** No uniform reach or curvature bound is imposed; the increasingly narrow passages and subsequent regularization are essential to this argument.

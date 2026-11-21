# Recovering the axial height of the outermost circular orbit

Let a bounded nonempty admissible three-dimensional obstacle be invariant under rotations about the affine line $c+\mathbb R e$. Center coordinates at $c$ and choose the zero azimuth in the direction of the transverse projection of the prescribed incident direction. Write $a=d\cdot e$, $h_\mu=\sqrt{1-\mu^2}$, and assume $|a|<1$. The complex far field has normalization $e^{ikr}F/r$. Write $A_m(\mu)$ for its centered $m$-th azimuthal Fourier coefficient at observation axial cosine $\mu$ and zero azimuth. All quantities below use a single measured incident column.

Let $R_*=\max_{\overline D}\rho$ be the cylindrical radius already given by [the high-mode energy formula](high-azimuth-radius.md). Suppose that $\rho=R_*$ occurs at only one height $z_*=e\cdot(x-c)$. No rate of decrease of the wall away from this circle is assumed. For either sound-soft or sound-hard walls,

$$
\lim_{m\to\infty}
 \left(\frac{h_a}{h_\mu}\right)^m \frac{A_m(\mu)}{A_m(a)}
       =e^{-ik(\mu-a)z_*},\qquad -1<\mu<1.
$$

The convergence holds with every fixed number of real derivatives in $\mu$, uniformly on compact subintervals. In particular the measured radius and the following derivative recover **the entire physical extremal circle**, including its axial position:

$$
 z_*=\frac{i}{k}\lim_{m\to\infty}
 \left.\frac{d}{d\mu}\left[
 \left(\frac{h_a}{h_\mu}\right)^m\frac{A_m(\mu)}{A_m(a)}\right]\right|_{\mu=a}.
$$

Moving the reference point $c$ along the axis changes the recovered coordinate by the corresponding translation.

## 1. A uniform bound on the Wronskian relative to interior energy

For an entire pure order-$m$ incident Helmholtz field $I$, let $w(I)$ be the scattered field for the fixed physical obstacle. For an entire order-$m$ test field $J$ define

$$\mathcal B_m(I,J)=\int_{\partial D}
  \{w(I)\partial_\nu\overline J-\overline J\partial_\nu w(I)\}\,dS.$$

For the incident and test ring waves

$$I_\mu=i^m J_m(kh_\mu\rho)e^{im\varphi+ik\mu z},$$

this gives $\mathcal B_m(I_a,I_\mu)=4\pi A_m(\mu)$ by the far-field Green representation and azimuthal projection. A fixed nonzero real normalization of both waves cancels in the ratios. For every sufficiently large $m$ and arbitrary such entire $I,J$ there are constants depending on the body and $k$, independent of $m$, such that

$$|\mathcal B_m(I,J)|\le C\|I\|_{H^1(D)}\|J\|_{H^1(D)},\qquad
 |\Re\mathcal B_m(I,I)|\ge c_1\|I\|_{H^1(D)}^2.$$

For the first inequality, the interior Helmholtz equation gives the ordinary $H^{-1/2}$ normal trace bound $\|\partial_\nu J\|\le C\|J\|_{H^1(D)}$ by Green's identity and bounded trace lifting. The ordinary boundary value has its usual $H^{1/2}$ bound. Applying these facts to the incident data of the fixed exterior boundary-value problem gives $\|w(I)\|_{H^1(B\setminus\overline D)}\le C\|I\|_{H^1(D)}$ on a strictly enclosing ball $B$. Use the same trace estimate on its exterior collar to bound both boundary traces of $w(I)$ in the displayed Wronskian. This first estimate in fact does not require large $m$. For the second inequality, the real-part identity gives a lower bound by $E_D[I]=\|\nabla I\|_2^2-k^2\|I\|_2^2$. The azimuthal derivative gives $\|\nabla I\|_2^2\ge m^2 R_*^{-2}\|I\|_2^2$, and the exterior energy and outgoing boundary terms have the correct signs at large $m$. This proves the assertion for either wall type.

**What worked.** The diagonal real part controls the same interior norm that bounds a general off-forward test. This relative estimate avoids losses from unknown flatness at the extremal circle. **Where it stops.** The form is not positive on arbitrary pairs of different incident and test waves.

## 2. Concentration in the solid

Let $X=x_1+i x_2$ and $t_m=(kh_a/2)^m/m!$. On $\overline D$ the Bessel series gives

$$
\left(\frac{h_a}{h_\mu}\right)^m I_\mu
  =i^m t_m X^m e^{ik\mu z}v_{m,\mu}(\rho^2),\qquad
 v_{m,\mu}(q)=\sum_{j\ge0}
 \frac{[-k^2(1-\mu^2)q/4]^j}{j!(m+1)\cdots(m+j)} .
$$

The empty denominator product is one. On bounded spatial sets and $\mu$-compact intervals, $v_{m,\mu}=1+O(m^{-1})$ with the same bound for every fixed derivative of the remainder in $\mu$ and the first spatial derivatives. This follows directly by differentiating the absolutely convergent series. Since $\rho$ is bounded, $\|I_a\|_{H^1(D)}^2$ is bounded above and below by fixed positive multiples of

$$t_m^2 m^2\int_D\rho^{2m-2}\,dx$$

for large $m$. For the lower bound use the azimuthal derivative alone and $|v_{m,a}|\ge1/2$. The upper bound follows by differentiating $X^m$ and the uniformly bounded other factors.

The probability measures on $D$ with densities proportional to $\rho^{2m-2}$ concentrate on every neighborhood of the maximal-radius set. Indeed away from such a neighborhood the radius is bounded by a number below $R_*$, whereas an interior subset of positive volume attains any larger strict threshold below $R_*$. Since all maximal-radius points have height $z_*$, for every continuous $g$ on the height interval the weighted mean of $|g(z)-g(z_*)|^2$ tends to zero. Apply this to $g(z)=e^{ik(\mu-a)z}$, and also to its $\mu$ derivatives. The differentiated factor $X^m$ supplies the leading gradient norm. When differentiation falls on $g$, it costs only a fixed constant times $t_m\rho^m$, giving relative $O(1/m)$ in the $H^1$ norm. Compactness and equicontinuity give uniformity for $\mu$ in compact subintervals. We obtain

$$
\frac{\left\|(h_a/h_\mu)^m I_\mu-e^{ik(\mu-a)z_*}I_a\right\|_{H^1(D)}}
     {\|I_a\|_{H^1(D)}}\longrightarrow0 .
$$

Apply the two estimates in section 1, noting that the second argument of $\mathcal B_m$ is conjugate-linear. This yields the stated ratio and all its real derivatives.

**What worked.** Observation latitude supplies an axial Fourier phase independent of the high azimuthal mode. The leading measure localizes on the outermost orbit without any convexity or curvature assumptions. **Where it stops.** With several maximal heights the same elementary concentration argument localizes only to their union. It does not identify each height or prove unique orientation for two nonparallel hard axes.

### A real-latitude test with several extremal heights

For arbitrary $\{\rho=R_*\}$ there are positive probability measures $\nu_m$ on a fixed bounded interval of heights such that

$$
\left(\frac{h_a}{h_\mu}\right)^m\frac{A_m(\mu)}{A_m(a)}
 =\int e^{-ik(\mu-a)z}\,d\nu_m(z)+O_D(m^{-1})
$$

locally uniformly in $-1<\mu<1$, including every fixed number of derivatives. Every weak limit is supported on the axial heights of maximal-radius points. In particular a trial axis is excluded if the limsup modulus of any such divided ratio exceeds one.

Here are the details. Put $g(z)=e^{ik(\mu-a)z}$, $I=I_a$ and $J=(h_a/h_\mu)^m I_\mu$. In the solid the Bessel series gives $\|J-gI\|_{H^1(D)}\le C m^{-1}\|I\|_{H^1(D)}$, since after factoring $X^m$ the Bessel-amplitude difference is $O(1/m)$ in $C^1$. Inserting $J=gI$ in the Wronskian costs $O(m^{-1})\|I\|^2$: for the normal-derivative error, $L=J-gI$ has $(\Delta+k^2)L=-2\nabla g\cdot\nabla I-(\Delta g)I$, with $L^2$ norm $O(\|I\|_{H^1})$. Lift any pure order-$m$ test trace from the exterior into the solid preserving that order and its $H^1$ bound. Its interior $L^2$ norm gains a factor $R_*/m$ by the angular derivative. Interior Green's identity for $L$ therefore gives the claimed $1/m$ gain also for its normal trace paired with such wall tests.

Choose a smooth nonnegative radial cutoff $\chi$ equal to one near $\overline D$ and zero near the enclosing sphere. Substitute the true soft or hard wall condition and integrate the resulting Wronskian over $D$ and $\Omega$ with weights $\bar g$ and $\chi\bar g$ respectively. Its leading part, with a sign depending only on wall type, is

$$\int_D\bar g\,(|\nabla I|^2-k^2|I|^2)
   +\int_\Omega\chi\bar g\,(|\nabla w|^2-k^2|w|^2),\qquad w=w(I).$$

The terms with a spatial derivative of a weight cost $O(m^{-1})\|I\|^2$ by angular Poincaré on both bounded domains and $\|w\|_{H^1(\Omega)}\le C\|I\|_{H^1(D)}$. The additional wall term from differentiating $gI$ costs the same bound: each pure order-$m$ boundary $L^2$ trace is at most $C m^{-1/2}$ times its bulk $H^1$ norm, by the multiplicative trace inequality and angular Poincaré. The same computations with every fixed $\mu$ derivative hold uniformly on compact intervals. At $g=1$ the leading part has mass at least $c\|I\|^2$ since both densities are nonnegative at large $m$. Push this positive measure forward to height and normalize by that mass to define $\nu_m$.

For concentration the interior term follows by the Bessel estimate. For the exterior term test Green's identity for $w$ with $\eta^2\bar w$, where $\eta$ is a real smooth cutoff vanishing near the maximal-radius set and near the enclosing sphere. Derivatives of the cutoff cost $O(m^{-1})\|I\|^2$. On the wall support of $\eta$, the radius is uniformly below $R_*$, so $\eta^2 I$ and $\eta^2\partial_\nu I$ and their fixed finite derivatives are exponentially small relative to $\|I\|_{H^1(D)}$, by the Bessel series and a positive-volume interior set at a strictly larger radius. The soft or hard condition therefore makes the boundary integral negligible by the ordinary trace bounds. This makes the normalized exterior energy on every such cutoff tend to zero. A cutoff equal to one on the portion of $\operatorname{supp}\chi$ at heights outside any neighborhood of the extremal heights proves the support claim.

## 3. Recovering both end heights even when there are several extremal orbits

Write $z_+,z_-$ for the largest and smallest heights attained on $\{\rho=R_*\}\cap\overline D$. Define the divided angular coefficient $H_m(\xi)=(h_a/h_\xi)^m A_m(\xi)$ by holomorphic continuation from $-1<\xi<1$. This is entire in $\xi$: the angular plane-wave testing kernel after removal of $h_\xi^m$ is the Bessel power series of section 2 times $e^{-ik\xi z}$, and its spatial normal derivative has the same continuation. Put $\tau_m=k(\log(m+2))^2$. Then

$$
\begin{split}
 z_+&=\lim_{m\to\infty}\frac1{\tau_m}
       \log\frac{|\Re H_m(a+i\tau_m/k)|}{|\Re H_m(a)|},\\
 z_-&=-\lim_{m\to\infty}\frac1{\tau_m}
       \log\frac{|\Re H_m(a-i\tau_m/k)|}{|\Re H_m(a)|}.
\end{split}
$$

Only the measured real column is needed as exact analytic data. Both end heights use the **real** Wronskian at a deliberately complex observation latitude, where the leading axial multiplier is positive. For all sufficiently large $m$ its real part has the same wall-dependent sign as the real forward coefficient.

### The weighted boundary problem

Take the centered enclosing ball of radius $B$, $\Omega=B_B\setminus\overline D$, and a real smooth rotation-invariant $\psi$ equal to $z$ throughout a neighborhood of $\overline D$ and zero near the outer sphere. For a real $t$ equal to $\tau_m$ or $-\tau_m$, let $g=e^{t\psi}$. Use $I=I_a$ and $J=(h_a/h_{\bar\xi})^m I_{\bar\xi}$, where $\xi=a+it/k$. The divided test has no choice of square-root branch after its Bessel power series is used. In the solid,

$$
U=\sqrt g I,\qquad K=J/\sqrt g,\qquad
\|K-U\|_{H^1(D)}\le\epsilon_m\|U\|_{H^1(D)},\qquad \epsilon_m\longrightarrow0.
$$

In fact $K,U$ have the same leading factor $i^m t_m X^m e^{ikaz+tz/2}$ from section 2, where here $t_m=(kh_a/2)^m/m!$. Their Bessel factors differ by $O((1+t^2)/m)$ together with first spatial derivatives, by the series and $t^2/m\to0$. The derivative of the shared exponential costs $O(1+|t|)$ and is common to both terms. The azimuthal derivative of $U$ supplies the lower bound by the weighted integral of $m^2\rho^{2m-2}$, so the displayed relative estimate follows. In particular

$$\|U\|_{H^1(D)}^2\asymp
   t_m^2m^2\int_D e^{tz}\rho^{2m-2}\,dx,$$

with constants independent of large $m$ and of the two signs of $t$.

Denote $V=\sqrt g\,w(I)$ and $W=w(J)/\sqrt g$. The following two bounds hold for either boundary condition:

$$\|V\|_{H^1(\Omega)}+\|W\|_{H^1(\Omega)}\le C\|U\|_{H^1(D)},\qquad
\|V-W\|_{H^1(\Omega)}=o(1)\|U\|_{H^1(D)}.$$

To verify them, write the conjugated form on $\Omega$ as

$$
b_t(v,\eta)=\int_\Omega
\left[
 (\nabla v-\tfrac t2v\nabla\psi)\cdot
 (\nabla\bar\eta+\tfrac t2\bar\eta\nabla\psi)-k^2v\bar\eta\right]\,dx
 -\langle Tv,\eta\rangle_{\partial B_B},
$$

where $T$ is the outgoing sphere map. Its interior analogue $a_t$ uses the integral on $D$ without an outer term. On each of $D,\Omega$, every pure order-$m$ function satisfies $\|v\|_2\le(B/m)\|v\|_{H^1}$ by the angular derivative. Thus each form differs from its $t=0$ value by at most $C(|t|/m+t^2/m^2)\|v\|_{H^1}\|\eta\|_{H^1}$. The real part of $b_0(v,v)$ controls the squared $H^1(\Omega)$ norm uniformly at large $m$ by this same estimate and the sign of the exterior sphere map. All forms are uniformly bounded on the relevant pure-order spaces.

For Dirichlet, $V,W$ have wall values $-U,-K$ and satisfy the homogeneous variational equations with $b_t,b_{-t}$ respectively on tests of zero wall trace. A bounded $H^1$ trace lifting into the collar can be projected onto order $m$ without enlarging its norm, by rotational averaging; the same holds for extension into $D$. Lift the wall data and use the uniform coercivity to bound $V,W$. Subtract the two equations, lift the difference of wall values, and use $\|b_t-b_{-t}\|=o(1)$ on these spaces. This proves the two assertions.

For Neumann, let $L\eta$ be a bounded pure-order lifting into $D$ of $\eta$'s wall trace from $\Omega$. The transformed Neumann data read exactly

$$b_t(V,\eta)=a_t(U,L\eta),\qquad
  b_{-t}(W,\eta)=a_{-t}(K,L\eta).$$

Indeed the expression on the right for $I$ is its ordinary interior Green identity against $\sqrt g\,L\eta$; the two normal derivatives at the wall have opposite signs. The equality for $J$ uses the inverse multiplier. Uniform coercivity and boundedness first bound each field. Subtract the equations, using the $o(1)$ differences of both pairs of forms and the small interior difference $K-U$. This proves the same comparison without any need to estimate weighted Neumann boundary derivatives separately.

### Sign, size and Laplace selection

Define $E_H(f,h)=\int_H(\nabla f\cdot\nabla\bar h-k^2 f\bar h)$. In the soft case $-\mathcal B_m(I,J)$ equals

$$E_D(I,J)+E_\Omega(w(I),w(J))-\langle T w(I),w(J)\rangle.$$

In the hard case $+\mathcal B_m(I,J)$ equals the same expression with the outer term replaced by $-\overline{\langle T w(J),w(I)\rangle}$. These are the polarized Green identities; either can also be obtained by substituting the homogeneous traces in the definition of $\mathcal B_m$. Since $g=1$ near $\partial B_B$, the boundary factors become the actual traces of $V,W$. In both energies the multipliers of the first and second arguments are complementary. The form comparison above therefore replaces the real part of the sum by

$$E_D(U,U)+E_\Omega(V,V)-\Re\langle TV,V\rangle
             +o(1)\|U\|_{H^1(D)}^2.$$

This is bounded below and above by positive constants times $\|U\|_{H^1(D)}^2$ by angular coercivity, the sign of the sphere map, and the already proved bound on $V$. Holomorphic continuation of the conjugate-linear test pairing gives $\mathcal B_m(I,J)=4\pi H_m(\xi)$. Thus $|\Re H_m(a+it/k)|$ is bounded above and below by fixed multiples of $t_m^2m^2\int_D e^{tz}\rho^{2m-2}dx$, with the original soft or hard sign. The case $t=0$ obeys the same comparison.

For $t=\tau_m$, the logarithm of the weighted integral, minus $(2m-2)\log R_*$, divided by $\tau_m$, converges to $z_+$. For the upper bound fix $\varepsilon>0$. By compactness $\rho$ has maximum strictly below $R_*$ on heights $z\ge z_++\varepsilon$. This part is exponentially suppressed in $m$ since $\tau_m=o(m)$. The remaining heights carry a multiplier at most $e^{\tau_m(z_++\varepsilon)}$. For the lower bound take a point attaining $(R_*,z_+)$. The interior cone condition supplies volume at least $c/m^3$ of the solid within distance $1/m$ of that point. On this set $\rho\ge R_*-1/m$ and $z\ge z_+-1/m$. The logarithmic polynomial-volume loss vanishes after division by $\tau_m$, since $\log m=o(\tau_m)$. Applying the same upper and lower bounds without tilt gives an error only $O(\log m)$ relative to $(2m-2)\log R_*$. The negative tilt yields $-z_-$ by the same reasoning. This establishes both formulas.

**What worked.** The two weighted exterior problems differ by a small perturbation on the pure angular-order space, even though the axial multiplier varies exponentially in physical space. The slow tilt separates extreme heights that may carry only polynomially small fractions of the unweighted energy. **Where it stops.** These limits recover the endpoints of the extremal-height set. Interior gaps between different extremal circles and the rest of the meridian profile are not determined by this particular pair of limits.

## 4. A measured function recovering actual meridian points

There is a number $\gamma_D>0$ such that for every real $|\gamma|<\gamma_D$ the single measured column determines

$$
\begin{split}
 S(\gamma)&=\lim_{m\to\infty}\frac1m\log
  \frac{|\Re H_m(a+i\gamma m/k)|}{m^2t_m^2}\\
 &=\max_{(\rho,z)\in\overline D,\ \rho>0}
 \left\{2\log\rho+\gamma z+\Phi(\gamma\rho)\right\},\\
 \Phi(x)&=\sqrt{1-x^2}-1+\log\frac{2}{1+\sqrt{1-x^2}} .
\end{split}
$$

Here the maximum runs over the meridian projection, and $\gamma_D$ can be taken small enough that $|\gamma|R_*<1/2$. The limit at zero is $2\log R_*$. The formula covers either pure wall type, arbitrary positive frequency, and all nonaxial incidences, including perpendicular incidence.

### An exact positive radial weight

Write $q_0=k^2h_a^2$, $q_m=q_0+\gamma^2m^2$, and define the normalized Bessel factor

$$p_m(y)=2^m m!J_m(\sqrt y)/(\sqrt y)^m
        =\prod_{s=1}^\infty(1-y/j_{m,s}^2).$$

Its power series gives $p_m(0)=1$ and $p_m'(0)=-1/[4(m+1)]$, so $\sum_s j_{m,s}^{-2}=1/[4(m+1)]$. The first positive zero exceeds $m$ by the Rayleigh quotient of the order-$m$ Dirichlet eigenfunction $e^{im\varphi}J_m(j_{m,1}\rho)$ on the unit disk. [Bessel product formula](https://dlmf.nist.gov/10.21.E15)

On the fixed enclosing ball of radius $B$, take $|\gamma|B<1/4$ and $m$ sufficiently large. The real product $p_m(q_m\rho^2)$ is positive. Throughout the solid use the positive weight

$$
g=\exp(\gamma m z)\,\frac{p_m(q_m\rho^2)}{p_m(q_0\rho^2)} .
$$

Extend it through the enclosing ball by multiplying its logarithm by a smooth rotational cutoff equal to one on a neighborhood of $\overline D$ and zero near $\partial B_B$. On the entire ball this extension has

$$m^{-1}\|\nabla\log g\|_\infty\le C_D(|\gamma|+\gamma^2).$$

For example the logarithmic derivative of $p_m(q\rho^2)$ is $-2q\rho\sum_s(j_{m,s}^2-q\rho^2)^{-1}$, where every denominator is at least a fixed positive fraction of $j_{m,s}^2$. Comparing $q=q_m$ and $q=q_0$ bounds the difference by $C_D\gamma^2m$, using the reciprocal-square sum and subtraction of the two fractions. The ratio equals one at $\rho=0$, giving the same bound for its log on the ball and on the transition of the cutoff.

For the test at $\xi=a+i\gamma m/k$ the actual squared Bessel argument in the test $J$ of section 3 is $(q_m+2ika\gamma m)\rho^2$. With $U=\sqrt g I$, $K=J/\sqrt g$, we have exactly

$$K=U\frac{p_m((q_m+2ika\gamma m)\rho^2)}{p_m(q_m\rho^2)}.$$

The ratio has logarithm and first radial derivative of size at most $C_D|\gamma|$ uniformly for large $m$. Indeed its logarithm is the sum of $\log(1-2ika\gamma m\rho^2/(j_{m,s}^2-q_m\rho^2))$ over the positive roots. The denominator comparison and reciprocal-square sum bound the sum of the absolute values by $C_D|\gamma|$. The individual perturbations are at most $C_D|\gamma|/m$ and differentiating the displayed fractions preserves the same bound on the sum of magnitudes, since $q_m\rho^2/j_{m,s}^2<1/2$. Thus $\|U-K\|_{H^1(D)}\le C_D|\gamma|\|U\|_{H^1(D)}$.

Apply the weighted forms of section 3 with $t\nabla\psi$ replaced everywhere by $\nabla\log g$. Their norm perturbation on order $m$ is at most $C_D(|\gamma|+\gamma^2)$; the angular derivative is unchanged, and $g=1$ on the outer collar. The Dirichlet lifting proof and the paired Neumann interior identities hold with the same substitutions. Therefore $\|V\|+\|W\|\le C_D\|U\|$ and $\|V-W\|\le C_D|\gamma|\|U\|$ in the respective exterior $H^1$ norm when $|\gamma|$ is sufficiently small. The real Wronskian equals, with its original wall sign, the positive weighted expression of section 3 up to $C_D|\gamma|\|U\|^2$. Choose $\gamma_D$ independent of $m$ small enough to absorb this error into the lower bound from $E_D(U,U)$. Consequently $|\Re H_m(\xi)|$ is bounded above and below by fixed positive multiples of $\|U\|_{H^1(D)}^2$.

The latter squared norm is itself comparable to

$$
 m^2t_m^2\int_D \rho^{2m-2}\exp(\gamma m z)
            p_m(q_m\rho^2)p_m(q_0\rho^2)\,dx .
$$

The lower bound follows from the order-$m$ angular derivative. In the upper bound $\nabla\log g$ costs $C_D|\gamma|m$ on the bounded ball, real $p_m(q_0\rho^2)$ is bounded away from zero and its logarithmic derivative is bounded, and all these contributions are controlled by the same integral. Both factors in the integrand are positive.

### The profile and its geometric derivative

For fixed $\gamma\ne0$ and $\rho>0$ bounded away from zero, the ordinary large-order Debye expansion, with $x=\sqrt {q_m}\rho/m\to|\gamma|\rho<1/2$, gives

$$\frac1m\log p_m(q_m\rho^2)\longrightarrow\Phi(\gamma\rho).$$

The expansion is uniform on compact subintervals of $0<x<1$; equivalently use its uniform large-order form away from the turning point. The factor $p_m(q_0\rho^2)$ has log $O(1/m)$ uniformly. Near $\rho=0$ both positive products are at most one, so $\rho^{2m-2}$ allows that region to be discarded in the limiting upper bound. The Laplace maximum principle on the rest of the bounded solid gives the asserted formula for $S$: every neighborhood of a maximizer meets the solid in a set of positive volume, and the remaining contribution is at most the volume times its maximum integrand. For $\gamma=0$ the elementary Bessel estimate gives the same result directly. [Debye expansion](https://dlmf.nist.gov/10.19.E3), [uniform large-order Bessel expansion](https://dlmf.nist.gov/10.20)

At each differentiability point of this locally Lipschitz measured function put $M=\exp(S-\gamma S')$. Every maximizing pair is the same meridian point, given explicitly by

$$\boxed{\quad \rho^2=M-\gamma^2 M^2/4,\qquad z=S'+\gamma M/2.\quad}$$

Indeed every maximizer has $S'=z+\rho\Phi'(\gamma\rho)$, by testing the fixed maximizer in both one-sided difference quotients. Here $\Phi'(x)=-x/(1+\sqrt{1-x^2})$, so $M=2\rho^2/(1+\sqrt{1-\gamma^2\rho^2})$. This gives both expressions. The radial derivative $2/\rho+\gamma\Phi'(\gamma\rho)=(1+\sqrt{1-\gamma^2\rho^2})/\rho$ is strictly positive. Hence every maximizing pair is on the physical boundary. In three dimensions it determines an entire genuine boundary orbit. The one-sided derivatives at zero give respectively $z_+$ and $z_-$ by compactness of maximizers or the one-sided maximum derivative formula.

For example let the outer profile have a unique maximum at $z_*$, locally given by $R(z)=R_*-A(z-z_*)^2/2+o((z-z_*)^2)$ with $A>0$ and $R\in C^2$. The interior critical-point equation has a unique smooth-in-$\gamma$ solution of class at least $C^1$ by the implicit function theorem, and compactness excludes another maximizer away from this neighborhood for small $\gamma$. Differentiation at zero gives $S''(0)=R_*/(2A)-R_*^2/2$. Thus the data give the meridional curvature at this widest ring, and varying $\gamma$ through zero recovers an open arc of the profile because $dz/d\gamma=R_*/(2A)>0$ there.

There is also an analytic reconstruction implication without a nondegeneracy assumption at the widest ring. Distinct differentiability parameters cannot give the same smooth meridian point: the radial component of the objective gradient is positive, and its axial/radial ratio $\gamma\rho/(1+\sqrt{1-\gamma^2\rho^2})$ is strictly increasing in $\gamma$ at fixed $\rho>0$. Each maximum has the unique outward wall normal of its point. Thus the recovered points have accumulation points on the meridian with positive cylindrical radius. If the entire boundary is connected and generated by a single real-analytic regular meridian, two such meridians containing all those points agree by the identity theorem and continuation of the connected generating curves. This gives reconstruction from the small-tilt function within that analytic class.

On a sphere of radius $R$ centered at height $z_0$, direct maximization gives $S(\gamma)=2\log R+\gamma z_0$ for $|\gamma|R$ small. The maximizing point has $\rho^2=R^2-\gamma^2R^4/4$, $z=z_0+\gamma R^2/2$. The [partial-wave numerical check](extremal_orbit_height_test.py) tests soft and hard unit spheres with $k=1.7$ and $z_0=1.35$. From order $5$ to order $45$ the real-latitude ratio error decreases from $0.0976$ to $0.0119$ for soft data and from $0.0997$ to $0.0119$ for hard data. The two estimated extreme heights at order $45$ are $1.35119$ and $1.34881$ for both. For the fixed tilt $\gamma=0.2$, the measured difference $S(0.2)-S(0)$ estimated at order $45$ is $0.269916$ for both, against the exact $0.27$.

**What worked.** The real Bessel-product weight retains the exponentially large radial correction at a linear tilt. Differentiation of the resulting measured maximum determines a boundary circle at almost every small tilt, even if the body is nonconvex. **Where it stops.** The argument proves an interval of tilts about zero depending on the true solid. Portions of the profile not exposed by these weights may not be recovered by this formula alone.

# Two prescribed waves identify a smooth convex host with a nonanalytic point

Let $D$ be a fixed bounded strictly convex planar sound-soft obstacle with $C^\infty$ boundary and strictly positive curvature. Fix any unit vector $d$. Competitors may be disconnected and need only satisfy the admissibility assumptions of the problem, including $C^2$ boundary and connected exterior.

**Theorem.** For all sufficiently large $k$, the full complex far fields at $d$ and $-d$ determine $D$ uniquely against every admissible sound-soft competitor if $\partial D$ is not real analytic at even one point. The threshold depends only on the host and the directions. No direction or frequency is chosen after a measurement.

More generally, with the same smoothness assumptions but allowing analytic boundaries, if $K\ne D$ gives the same two far fields, then $\partial D$ is real analytic everywhere and
$$
          \overline K\subset D,\qquad
           \operatorname{dist}(\overline K,\partial D)\ge c k^{-2/3}.
                                                                    \tag{1}
$$
This strengthens the [one-wave illuminated marker argument](../scratchpad/illuminated-rays.md) in three respects. The nonanalytic point may be anywhere, including a tangency. The competitor can have arbitrary additional components. The two incidences are chosen in advance, independently of the location of any nonanalytic point.

## 1. A physical exterior collar for a smooth host

Let $e$ denote one of the prescribed directions, let $U$ be its physical total field, let $\nu$ be the outward normal, and set $\beta=-e\cdot\nu$, $h=k^{-1/3}$. We first prove that
$$
         |U(p+\rho\nu(p))|\ge c'\frac{\rho}{(h+|\beta(p)|)^2},
        \qquad \beta(p)\ge0,\qquad 0<\rho\le c h^2.                  \tag{2}
$$
The same proof allows $\beta(p)\ge-Bh$ for any fixed $B$ with adjusted constants. Only the exterior is asserted for a smooth wall. On compact illuminated arcs the outgoing reflected expansion up to the wall gives (2) directly, as in [the two-sided collar proof, Section 4](two-sided-clearance-through-grazing.md). Its exterior construction on those arcs uses smoothness and a finite number of derivatives, as detailed in [the continuation proof, Section 1](inward-continuation-at-the-two-thirds-scale.md).

We give the changes needed through tangency. In the following, references with prefix C are to [the two-sided collar proof](two-sided-clearance-through-grazing.md) and those with prefix I to [the continuation proof](inward-continuation-at-the-two-thirds-scale.md). The two places where a fixed analytic host mattered for the exterior proof were the weighted Fourier bound and the complex estimates for the reflected approximation. Both can be replaced by estimates on a shrinking strip. We keep the original physical current throughout.

### 1.1. Coordinates and the actual equation

Parametrize $\partial D$ counterclockwise by arclength $s$ with periodic complex coordinate $\gamma(s)$. Truncate its Fourier series at $|\xi|\le h^{-1/2}$ to obtain $\gamma_h$. Write $O(k^{-\infty})$ for a bound $O_N(k^{-N})$ for every fixed $N$, also in every fixed real derivative when applied to smooth functions below. Rapid Fourier decay gives
$$
 \gamma-\gamma_h=O(k^{-\infty})\quad\text{on the real axis},\qquad
           |\gamma_h^{(j)}(s)|\le C_{j,A}\quad(|\Im s|\le A h)       \tag{3}
$$
for any fixed $j,A$. The second bound follows by absolute summation since $e^{A h|\xi|}\le e^{A\sqrt h}$. For $-100h^2\le t\le0$ set
$$
  X_0(s,t)=\gamma_h(s+it),\qquad
  X(s,t)=X_0(s,t)+\gamma(s)-\gamma_h(s),\qquad
  b_0=|\gamma_h'(s+it)|^2-1 .
$$
These real maps are understood as planar coordinates. In particular $X(s,0)=\gamma(s)$ and $X_t(s,0)=-\nu(s)+O(k^{-\infty})$. The chart is one-to-one for large $k$, by uniform $C^1$ closeness to the tubular parametrization on the shrinking strip, local inversion with bounded second derivatives, and separation of distant wall parameters. Negative $t$ is in the exterior. When using complex $s$ for $X_0$ or $b_0$, extend real coordinate components analytically, using the two factors $\gamma_h(s+it)$ and $\overline{\gamma_h(\bar s+it)}$ and likewise for derivatives.

The field $u=U\circ X$ satisfies
$$
       u_{tt}+u_{ss}+k^2(1+b_0)u=R,\qquad
                 u(s,0)=0,\qquad R=O(k^{-\infty}).                  \tag{4}
$$
Indeed the first two derivatives of the coordinate map differ from those of the conformal map $X_0$ by $O(k^{-\infty})$, including every fixed derivative of the errors. In the chain rule at $X$ the principal coefficient matrix is therefore $(1+b_0)I$ up to such errors and the first-order coefficient is of the same small size. Every fixed exterior derivative of $U$ is polynomially bounded up to the boundary. The value bound follows from the layer formula and the physical current estimate in (I.5) and its preceding discussion. For derivatives rescale balls of radius $1/k$ and apply interior or zero-Dirichlet boundary elliptic estimates for $\Delta+1$ on fixed smaller balls. The rescaled smooth charts have uniform bounds at each fixed order. These arguments never evaluate $U$ at a point inside the obstacle.

Let $\chi=e\cdot X_0$. The Cauchy datum $h^2 e^{-ik\chi(s,0)}u_t(s,0)$ differs by $O(k^{-\infty})$ from the corresponding inward demodulated physical datum on $\gamma$. In particular it admits exactly the real expansion (C.2) using the original host, with the approximation $g_N$ and bounds (C.4)–(C.5). These estimates need only smooth coefficients, the real surface expansion and the scalar complex profile estimates (C.3).

### 1.2. Capped Fourier weights in the exterior

For any fixed $Q>0$ and all sufficiently large fixed $L$ let
$$
    \Gamma=L h^{-2}\log k,\qquad
                      \Pi=1_{\{\xi^2\le k^2+\Gamma^2\}} .
$$
For every fixed smooth cutoff $\zeta$ and $-h^2\le t\le0$ we claim
$$
    \|(1-\Pi)(\zeta u)\|_{H^2_s}
          +\|(1-\Pi)(\zeta u_t)\|_{H^2_s}=O(k^{-Q}).                \tag{5}
$$
To prove it choose a large fixed $M$, set $H=\sqrt M h^{-2}$ and use
$$
 \phi_\xi=\min\{\Gamma,\max(H,\sqrt{(\xi^2-k^2)_+})\},
                \qquad w(t)=(t+100 h^2)/2 .
$$
The cap makes $e^{w\phi}$ at most $k^{50L}$, so the error $R$ remains smaller than every inverse power for fixed $L$. The low frequency weight is at most $e^{50\sqrt M}$.

The Fourier support of $b_0$ is contained in $|\xi|\le 2h^{-1/2}$ and its fixed real $s$ derivatives are $O_j(h^2)$ by (3), $|\gamma'|=1$ on the wall and $|t|\le100h^2$. On the support of the convolution kernel,
$$
         w|\phi_\xi-\phi_\eta|
           \le 50h^2(1+k/H)|\xi-\eta|\le C\sqrt h .
$$
Consequently multiplication by $b_0$ has norm at most $C h^2$ on $H^2_s$ with weight $e^{w\phi}$. Indeed in the Fourier convolution the ratio of the Sobolev weights costs at most $C(1+|\xi-\eta|)^2$ and the resulting kernel is summable with norm $O(h^2)$ by the fixed derivative estimates. These constants are independent of $M\ge1$ and $L$.

For modes with $\sqrt{\xi^2-k^2}>H$ use the Dirichlet Green kernel on $[-100h^2,0]$ for the actual, uncapped rate $\sqrt{\xi^2-k^2}$, exactly as in the exterior proof of (I.7). After change of weight the kernel is bounded by $e^{-H|t-z|/2}/(2H)$, since the capped rate never exceeds the true rate there. The high homogeneous term from the left endpoint is bounded by a constant times its original polynomial norm, because $w$ grows with slope $1/2$. Thus, for $Y=\sup_t\|e^{w(t)\phi}u(t)\|_{H^2_s}$, the forcing from $b_0$ costs at most
$$
                        C k^2 h^2 H^{-2}Y=(C/M)Y .
$$
The remaining modes are polynomially bounded by the real estimates and the low weight. Choose $M$ to absorb the displayed term. The derivative on $[-h^2,0]$ is polynomially bounded in the same weighted norm by differentiation of the Green formula as in (C.9). The derivative kernel costs $C e^{-H|t-z|/2}$ after weighting, and the homogeneous derivative costs $O(h^{-2})$ times the left datum since $t+100h^2\ge99h^2$. We obtain a polynomial exponent independent of $L$. For modes above $\xi^2=k^2+\Gamma^2/4$ the weight is at least $k^{24L}$ on this interval. From lower modes to $1-\Pi$ the gap is at least $c L^2 h^{-1}(\log k)^2$, so multiplication by $\zeta$ leaks less than every inverse power by smoothness. This proves (5).

### 1.3. Local comparison and the reflected field

Use $S=(s-s_*)/h$, $T=t/h^2$ at a physical tangency $s_*$. Construct $W=e^{ik\chi}v_N$ with derivative datum $g_N$ exactly as in (C.6)–(C.7). This is a solution of the homogeneous part of (4), since $X_0$ is conformal. The complex $S$ disks used there lie within (3), and $\chi_t$ is real on the real slice with bounded $s$ derivative. The proof of the high frequency estimate (C.10) for $W$ uses only those disks, $|\chi_s|\le1+C h^2$ for real points and bounded third $s$ derivatives of $\chi$ on the strip. All hold by (3). For the actual $u$ we have (5).

It follows that on a smaller fixed tangency arc, for some fixed $T_0>0$,
$$
                     |u-W|\le C k^{-3}|t|,\qquad
                            -T_0 h^2\le t\le0 .                    \tag{6}
$$
Indeed use the nested cutoff estimate (C.12) in the negative direction, adding $O(k^{-N})$ to the forcing for $R$ from (4). Choose $Q$ larger by at least 40 than the fixed polynomial exponents of the unweighted field and its first derivatives, then $N>Q+5$, then $L$ large enough for both high frequency estimates. Take $T_0\le1/L$ as well as the interval of (C.7). The same iteration gains $O(h/(L\log k))$ per cutoff with total exponential loss at most $k^2$. Neither $u$ nor $R$ needs any analytic continuation for this comparison.

For bounded $A=1+|S|$ the real leading profile of the physical current gives $|v_N|\ge c|T|$ for small $|T|$ as in Section 4 of the collar proof. For large $A$ on the illuminated side we detail how to use (C.13)–(C.16) on the shrinking strip. All the ray calculations here use the auxiliary wall $\gamma_h$, which is an embedded strictly convex curve by $C^2$ closeness. Let $\beta_0=-e\cdot\nu_0$ at its real center, using its own outward unit normal, and let $m=|\gamma_h'|$ there. We have $\beta_0=\beta+O(k^{-\infty})\asymp h A$ and $m=1+O(k^{-\infty})$.

The needed reflected phase $\psi$ and amplitudes $a_0,a_1$ admit the bounds (C.13) in fixed $S$ disks, $|t|\le T_0 h^2$. Here it is important that (3) does **not** give analyticity in disks of physical radius $\beta_0$ when $\beta_0\gg h$. The following smaller disks suffice.

* Use the ray map $\gamma_h(y)+z(e+2\beta_0(y)\nu_0(y))$, with analytic unit normal defined using the branch of the speed positive on the real axis. Scale $y-s,z$ by $\beta_0$ at the center $s$, and tangential and normal displacements by $\beta_0,\beta_0^2$. Restrict both scaled inputs to radius $c h/\beta_0$. The scaled map has uniformly bounded derivatives of every fixed positive order there. For the normal component use the zero initial normal tangent, and the normal component of the ray direction is $O(\beta_0)$ on this disk, by (3). The derivative at zero is triangular with diagonal $m,1$ and bounded off-diagonal entry. The inverse exists on a concentric scaled target box of radius $c' h/\beta_0$ by the quantitative inverse function theorem, using the uniform second derivative bound. Its derivatives of each fixed order are bounded by repeated implicit differentiation, independently of the shrinking radius.
* The observation points $X_0(s+h\delta,t)$ with $|\delta|$ sufficiently small and $|t|\le T_0 h^2$ lie in that target box. The physical displacements along the tangent and normal are $O(h|\delta|+|t|)$ and $O(h^2|\delta|^2+|t|)$ respectively. The latter is within the available normal size $c'h\beta_0$ for large $A$. Integration along each ray to compute the amplitudes stays in the input box on shrinking the target once. In particular the scaled speed, curvature and $\beta_0(y)/\beta_0$ have bounded derivatives there, with speed and the last ratio bounded away from zero. The formula $a_0=(1+2\kappa_0(y)z/\beta_0(y))^{-1/2}$ has bounded derivatives in scaled coordinates. A Cartesian derivative costs at most $C\beta_0^{-2}$ by the inverse estimates. Integrating $\Delta a_0$ times the transport factors along the ray costs at most $C\beta_0^{-3}$, also in any fixed scaled derivatives by differentiating the integral on a fixed unit parameter interval. This proves (C.13) for both amplitudes without a Cauchy estimate on a larger disk.
* The bound $|\partial_s\partial_t(\psi-\chi)|\le C$ used in (C.14) follows here from the same inverse differential. Indeed the $s$ derivative of the observation point has components $O(1),O(h)$ in the real center frame. Thus its derivative in scaled target coordinates is $O(1/\beta_0)$, and the unscaled ray foot parameter has $s$ derivative $O(1)$. Differentiate $\nabla\psi-e=2\beta_0(y)\nu_0(y)$ and use (3). Since the phase difference is zero on the auxiliary wall, $|\partial_S[k(\psi-\chi)]|\le C|T|$ as required.

On the real diameter the comparison (C.15) continues to hold. In fact at the wall the derivative of the demodulated two-term reflected approximation, multiplied by $h$ in the $T$ variable, is
$$
            2im\beta_0 - k^{-1}\partial_t a_0
                         - k^{-2}\partial_t a_1 .
$$
Here $\partial_t a_0=m\kappa_0/\beta_0^2$ at the wall, by the derivative of ray length $-m/\beta_0$. Its first two coefficients differ from the true smooth wall coefficients by $O(k^{-\infty})$ on the real interval by (3), since $\beta,\beta_0\ge c h$. The last term is $O(k^{-2}\beta_0^{-5})$. Comparing with the expansion of the original current through order one exactly as in (C.15) therefore gives derivative error $O(A^{-5})$ after division by $h$.

Now the complex cap $O(A)$, the two-constants argument, the residual $O(A^{-7})$ and the Volterra bound (C.16) apply on fixed smaller $S$ disks. At the real center the leading transport amplitude is
$$
               1+m\kappa_0 t/\beta_0^2+O(t^2/\beta_0^4).
$$
Strict positivity of the curvature gives the same modulus gap as in the collar proof for $t<0$. This proves $|v_N|\ge c|T|/A^2$ for large $A$ on the illuminated side. Combining the two ranges with (6), converting to straight exterior normals in $X$, and allowing a slightly larger bounded shadow range proves (2). The normal and arclength errors in that conversion are $O(\rho^2)+O(k^{-\infty})\rho$ by (3).

## 2. The alternative at the wall and the exterior components

Apply (2) with the two opposite signs. There is no common zero in the entire outer collar of thickness $c h^2$, and at every point of $\partial D$ at least one physical normal derivative is nonzero by division by $\rho$ and passage to the limit. The regular reflected ray at $\nu=-d$ gives access to the collar from infinity, as in Section 5 of the [two-sided collar proof](two-sided-clearance-through-grazing.md). Rellich's lemma and the first-contact argument there show that $\overline K$ misses the outer collar, and the pairs of total fields agree there.

Consider the relatively closed set $\partial D\cap\overline K$. Every point of it lies on $\partial K$. In fact it is also relatively open in $\partial D$. To verify this, at a contact the two exterior normals coincide by the empty outer collar. Use the wave with nonzero normal derivative and take a constant real linear combination of its real and imaginary parts having positive derivative in the common outward direction. The corresponding real scalar field of $K$ has the same derivative at the contact by equality in the collar and boundary $C^1$ regularity. Its derivative in this fixed direction stays positive up to the wall on a smaller local exterior graph neighborhood of $K$. Its value is zero on $\partial K$, hence strictly positive just above that graph by integration on vertical segments. The true wall graph is on or above the competitor graph by the empty outer collar. It has zero scalar value by continuity from that collar. Therefore the graphs coincide locally.

Connectedness of $\partial D$ leaves two cases. If the whole wall is shared, $D$ is a component of $K$ by connectedness of the exterior of $K$. Otherwise $\partial D$ misses $\overline K$ entirely. In that case the fields of $K$ solve the Helmholtz equation in a neighborhood of each point of $\partial D$ and are real analytic there. At each point the same choice of a real scalar field has nonzero normal derivative and vanishes on the true wall. The analytic implicit function theorem makes $\partial D$ real analytic at that point.

In both cases any outside components have distance at least $c h^2$ from $\overline D$ by the free outer collar. They are impossible by [the localization and component proof, Sections 1–4](opposite-waves-force-strict-inclusion.md). That argument uses only a smooth host for localization, access from the free collar, and the resulting positive exterior separation. Concretely, any outside component must have its boundary at common zeros in one of the two compact scaled tangency boxes. The whole component then lies in the same box by coordinate extrema and the minimum of the vertical height above the limiting parabola. The [physical tangency theorem](closed-components-at-a-tangency.md) excludes such closed components for smooth hosts.

Thus a shared wall forces $K=D$. A different competitor forces an everywhere analytic host, for which the [strict inclusion theorem](opposite-waves-force-strict-inclusion.md) gives (1). $\square$

**What worked.** The exterior estimate needs the physical solution only in the fluid. A Fourier truncation of the coordinates leaves errors below every algebraic order there. Capping the frequency weight keeps those errors small and retains enough decay for the exterior comparison. The nonzero derivative of at least one wave at every boundary point then makes contact propagate and makes any omitted wall analytic.

**Limits.** A smooth host with an analytic boundary everywhere still admits the strictly buried alternative in the proof. The hypotheses include a fixed host, positive curvature in the plane, high frequency and opposite incident directions. The [checks](check_smooth_host.py) test the scales, the coordinate error and the ray derivative with nonunit parametrization.

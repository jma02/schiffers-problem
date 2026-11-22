# A fixed scalar for ordered soft walls and an exact single-Gaussian counterexample

**Principal physical result.** In three dimensions every strictly nested soft pair inside a ball of radius \(R\) with \(kR\le1/12\) has strictly ordered readings for every observation direction, after one known phase; any normalized positive Gaussian at the ball center inherits a lower bound in the condenser-capacity gap. A single Gaussian at any prescribed shifted focus also works at an explicit finite width. A forward Gaussian extends to sparse clouds and weakly scattering slabs of arbitrarily large lateral extent. See Experiments 6–10. At the larger sphere \(ka=1\), Experiment 4 constructs nested analytic blind partners for individual Gaussians.

Let \(D_t\), \(0\le t\le1\), be a smooth inclusion-monotone path of compact sound-soft obstacles with connected exterior in \(\mathbb R^n\), \(n\ge2\). The outward normal velocity is \(h_t\ge0\), and some open wall piece moves during a nonempty time interval. Fix the frequency \(k>0\) and one traveling incident direction \(d\). Write \(F_t(\omega)=F_{D_t}(\omega,d)\), using outgoing asymptotic \(r^{-(n-1)/2}e^{ikr}F_t(\omega)\) and ordinary area measure \(d\omega\). The fundamental solution has coefficient
\[
       \gamma_n=\frac{e^{i\pi(3-n)/4}k^{(n-3)/2}}
                          {2(2\pi)^{(n-1)/2}} .
\]
Write \(q_{t,e}\) for the exterior total conormal at incidence \(e\). Data-dependent scalar statistics below use the original column for \(d\); bounds on the other conormals are geometric forward priors along the path.

## Experiment 1. A finite difference using the actual measured column

Define the nonnegative instantaneous pressure and reciprocal conormal bound by
\[
 W_t=\int_{\partial D_t}h_t|q_{t,d}|^2\,dS,\qquad
 E_t=|\gamma_n|^2\int_{\partial D_t} h_t(x)
                   \int_{S^{n-1}}|q_{t,-\omega}(x)|^2\,d\omega\,dS_x .
\]
The first number is positive wherever \(h_t\) is positive on some open patch, since the exterior plane-wave solution cannot have both Cauchy traces zero there. In particular \(\int_0^1 W_t\,dt>0\) even if \(q_{t,d}\) has zeros elsewhere. The Dirichlet Hadamard formula and Cauchy–Schwarz give
\[
 \dot F_t(\omega)=-\gamma_n\int_{\partial D_t}h_t q_{t,d}q_{t,-\omega},
         \qquad \|\dot F_t\|_2^2\le E_t W_t .
\]
The one-column pressure identity is
\[
     W_t=\Re\left[-\dot F_t(d)/\gamma_n
                 +2ik\int \dot F_t(\omega)\overline{F_t(\omega)}\,d\omega\right].
\]
Indeed in addition to the direct Green–Wronskian proof, the incoming spherical asymptotic shows that \(\overline{U_{t,d}}\) is the total for incidence \(I_{-d}\) plus the Herglotz density \(a\) with \(a(-\omega)=\overline{F_t(\omega)}/C_-\), \(C_-=(2\pi/k)^{(n-1)/2}e^{i\pi(n-1)/4}\). The difference solves the zero-wall outgoing problem since its incoming radiation cancels. Substitute its conormal into Hadamard, using \(\gamma_n C_-=i/(2k)\). In three dimensions this is the [previous pressure identity, §7](../../analytic-collision-paths.md); that one-form generally has nonzero curvature.

Use instead the explicitly *frozen* real linear statistic
\[
 {\cal M}_{F_0}(Z)=\Re\left[-Z(d)/\gamma_n+
                         2ik\int Z(\omega)\overline{F_0(\omega)}\,d\omega\right].
\]
For \(Z=F_1-F_0\), either endpoint can supply the frozen coefficient because \(\Re(2ik\|Z\|^2)=0\). In particular this can use the true measured column regardless of which of the two nested obstacles is the reference.

For an absolutely continuous complex Hilbert-space path \(G\) starting at zero, of length \(L\),
\[
  \left|\Im\int\langle G',G\rangle\,dt\right|\le L^2/\pi .
\]
When \(G\) is closed the sharper bound is \(L^2/(2\pi)\): parametrize by arclength, subtract its periodic mean, and use Cauchy–Schwarz and the periodic Hilbert-valued Wirtinger inequality componentwise. For an open path ending at \(b\), append \(b-G(t)\), traversed with increasing \(t\), which doubles both the length and the area integral; the extra endpoint inner product with \(b\) is real. Apply this to \(G=F_t-F_0\). Its squared length is at most \((\int E_tdt)(\int W_tdt)\). Consequently
\[
 {\cal M}_{F_0}(F_1-F_0)\ \ge\
  \left[1-\frac{2k}{\pi}\int_0^1E_t\,dt\right]\int_0^1W_t\,dt.             \tag{1}
\]
Thus the one preassigned wave distinguishes every ordered pair connected by a nontrivial smooth monotone path with \(k\int E_t<\pi/2\), using this single endpoint scalar. If \(F_1=F_0\), the actual path would be closed and the sharper area bound would force \(k\int E_t\ge\pi\). In particular the full columns differ throughout the larger regime \(k\int E_t<\pi\).

For a geometric prior \(\sup_{t,x}\int |q_{t,-\omega}(x)|^2d\omega\le B\), the reciprocal budget obeys \(\int E_t\le|\gamma_n|^2 B (|D_1|-|D_0|)\) by the volume variation formula. Such a finite uniform bound holds on a sufficiently small smooth normal graph chart about a fixed smooth reference, by uniform invertibility and elliptic boundary estimates with compact incidence sphere. The linear interpolation between any two ordered graphs stays inclusion-monotone; it need not be a one-parameter family prescribed in advance. A global bound on arbitrary smooth shapes does not follow just from an enclosure radius. The nonclosed pressure one-form has been used with an explicit area error, without asserting a global monotone scalar primitive.

**Outcome.** The original physical column supplies one scalar endpoint certificate for every competitor in the stated monotone path class. The proof allows zeros of the incident conormal and places its geometric hypothesis on the integrated reciprocal response. If the budget is large enough, these estimates alone leave room for exact cancellation.

## Experiment 2. A finite Gaussian stencil for infinite-dimensional nested perturbations

Assume the fixed reference has \(\min_{\partial D}|q_d|>0\). In a sufficiently small \(C^{2,\alpha}\) normal-graph chart, \(q_{t,d}\) retains a positive lower bound and all \(q_{t,e}\) and their first incidence derivatives are uniformly bounded. The neighborhood may be chosen so all ordered graph pairs satisfy the strict bound in (1) with bracket at least \(1/2\). Then \({\cal M}_{F_0}(F_1-F_0)\ge c\Delta V\), \(\Delta V=|D_1|-|D_0|\). Furthermore Hadamard and its angular derivative give \(\|F_1-F_0\|_{C^1(S^{n-1})}\le C\Delta V\). Approximate (1)'s linear statistic uniformly on this angular \(C^1\) ball by a finite combination of focused positive Gaussians at **one** fixed focus, including if it is not on the obstacles. For details normalize \(G=e^{ik\omega\cdot p}(F_1-F_0)/\Delta V\); these \(G\)'s are uniformly Lipschitz and bounded. The normalized zonal kernel \(e^{\beta s\cdot\omega}/Z_n(\beta)\) approximates point evaluation uniformly on this class as \(\beta\to\infty\), by concentration at \(s\) and uniform continuity. Approximate the smooth-weight angular integral by a fixed sufficiently fine Riemann quadrature, and the forward evaluation by its own Gaussian at \(s=d\), retaining the harmless known focus phases. All reference columns \(F_0\) in the chart have uniformly bounded \(C^1\) norms so these choices of \(\beta\) and receiver directions are common to the chart. With the approximation error smaller than half the preceding margin this gives
\[
  \max_{\text{fixed Gaussian axes }s_j}
   |B_\beta(D_1;s_j,p)-B_\beta(D_0;s_j,p)|
                                \ge c'\Delta V
\]
for every two distinct ordered graphs, with no positive signal floor. Indeed the approximating signed weights, possibly adapted to the measured \(F_0\), have uniformly bounded total variation. One can instead freeze the single reference column \(F_{\mathrm{ref}}\) for all pairs after shrinking the chart, since \(|{\cal M}_{F_0}(Z)-{\cal M}_{F_{\mathrm{ref}}}(Z)|\le2k\|F_0-F_{\mathrm{ref}}\|_2\|Z\|_2\) and \(\|Z\|_2\le C\Delta V\). Then even the linear combination of Gaussian readings remains fixed throughout the chart. The infinite-dimensional graph class is allowed because the deformations are ordered.

## Experiment 3. Exactly when one selected Gaussian sees all small outward changes to first order

At a fixed smooth reference \(D\) take any particular focus, steering axis and width, giving a fixed complex density \(g(\omega)\) with positive Gaussian envelope. Up to the fixed nonzero \(-\gamma_n\), the kernel of its Hadamard derivative on outward speeds is the continuous complex function
\[
    z_g(x)=q_d(x)\int g(\omega)q_{-\omega}(x)\,d\omega,\qquad x\in\partial D.
\]
The closure of values \(\int h z_g\,dS/\int h\,dS\) for smooth strictly positive \(h\) is the compact convex hull of \(z_g(\partial D)\); approximate probability measures by smooth positive densities. The qualitative alternatives have actual nonlinear consequences.

* If zero lies outside this hull, one real phase has a strictly positive minimum on it. The lower bound persists on nearby walls by smooth dependence of the physical conormals. Integrating Hadamard along a monotone interpolation of any two nearby ordered graphs gives a fixed scalar of this single true Gaussian with separation at least \(c\,\Delta V\).
* If zero is interior to the hull in \(\mathbb C\), there are arbitrarily close strictly nested admissible outward deformations with **exactly the same complex reading** of this Gaussian and different full one-wave columns. Indeed approximate a finite polygon enclosing zero in its interior by normalized nonnegative smooth wall bumps; their averaged images still surround zero. Add a small everywhere-positive speed, and adjust positive bump weights to obtain a smooth \(h_0>0\) with \(\int h_0z_g=0\). Choose two smooth additional speeds with real-linearly independent images. For outer graphs of height \(\epsilon(h_0+c_1h_1+c_2h_2)\) the complex difference divided by \(\epsilon\) has an invertible real \(2\times2\) derivative in \(c_1,c_2\) at \(\epsilon=0,c=0\), by smooth shape dependence and Hadamard. The implicit function theorem chooses \(c_j(\epsilon)\to0\) giving exact equality, and the heights stay strictly positive. The full columns are distinct by (1) once \(\epsilon\) is small. On an analytic reference one can choose the finite speeds analytic, approximating bumps in a finite smooth norm and retaining the strict convex-hull property and positivity, before the same finite-dimensional solve.
* If zero lies on the relative boundary of the hull, these alternatives give no conclusion about existence of an exact blind pair. In particular a small first-order response alone does not imply such a pair.

This criterion addresses a single actual finite-width Gaussian, not a signed synthesized array of several Gaussians. It also distinguishes a quantitative separation margin from the mere presence of some steering that detects an already-known nonzero difference.

## Experiment 4. An explicit blindness example at a sphere with \(ka=1\)

Take the three-dimensional sound-soft sphere of radius \(a\), \(ka=1\), focus at its center, and incidence \(d\). Write \(\mu=d\cdot\nu\). After removing a fixed nonzero phase and scale its conormal is the explicit absolutely convergent series
\[
 Q(\mu)=a e^{i}q_d(\nu)
    =\sum_{\ell\ge0}\frac{(-1)^\ell(2\ell+1)P_\ell(\mu)}{H_\ell},\qquad
 H_0=1,\ H_1=1+i,\ H_{\ell+1}=H_{\ell-1}+i(2\ell+1)H_\ell.
\]
This follows by plane-wave separation and the spherical Bessel Wronskian, with \(h_\ell^{(1)}(1)=(-i)^{\ell+1}e^{i}H_\ell\). The recurrence gives \(|H_{\ell+1}|\ge2\ell |H_\ell|\) for \(\ell\ge1\) by induction. In particular the absolute tail from \(\ell\ge8\) is smaller than \(0.00004\), and \(|Q|\le1+4e^{1/2}/\sqrt2<6\). All of the following rectangles include this tail. Their calculation to degree seven uses only Gaussian integers and rational Legendre values. [Reproducible rational calculation](../../check-gaussian-shape-triangles.js)

| \(\mu\) | \(\Re Q\) | \(\Im Q\) |
| ---: | --- | --- |
| \(-1\) | \([1.426,1.430]\) | \([-2.368,-2.364]\) |
| \(-1/4\) | \([1.814,1.818]\) | \([0.023,0.027]\) |
| \(1/4\) | \([0.820,0.824]\) | \([0.930,0.934]\) |
| \(1\) | \([-0.884,-0.880]\) | \([0.188,0.192]\) |

At zero angular concentration the reciprocal angular average is the constant monopole (equal to one in these normalized variables). The triangle of \(Q\)'s at \(-1,1/4,1\) contains 0 strictly in its interior: all three cyclic cross products exceed \(0.95\) using the rectangles. For every \(0<\beta\le10^{-3}\), uniformly in **every** steering axis, the normalized reciprocal average differs from one by at most \(6(e^{2\beta}-1)\), since the Gaussian density relative to probability area lies between \(e^{-2\beta}\) and \(e^{2\beta}\). Each of the three product points defining the Hadamard kernel moves by at most \(36(e^{2\beta}-1)<0.073\), retaining strictly positive cyclic cross products. Thus *for each such fixed individual Gaussian* there are arbitrarily nearby strictly larger smooth convex obstacles with the exact same complex reading and different full columns. The partner is allowed to depend on the selected Gaussian; the complete steering family still detects its nonzero difference.

The phenomenon also occurs for a strongly concentrated Gaussian at steering \(s=-d\). As \(\beta\to\infty\) the normalized reciprocal kernel tends uniformly to \(Q(\mu)^2\). Its triangle at \(-1,-1/4,1/4\) has all three cyclic cross products greater than 4, by the same rectangles. Hence at **every sufficiently large finite \(\beta\)** this individual Gaussian likewise admits an exact physical nested blind pair. Small smooth nonsymmetric perturbations of the reference sphere preserve either strict hull test and therefore give nonsymmetric examples. This concerns fixed \(k\) after choosing \(a=1/k\).

**Outcome.** A selected genuine Gaussian can detect all small nested changes, or can have exact blind strictly nested physical partners even though their full columns differ. The convex hull of its boundary sensitivity decides both strict cases. Neither this blindness nor finite positive-Gaussian completeness requires an assumption about geometric ray footprints. The endpoint pressure statistic gives a different, data-adapted positive test even when an individual Gaussian is blind.

## Experiment 5. Explicit geometry-only budget and an actual single-Gaussian positive example

Let \(D_0\subset D_1\subset B_R(c)\) be smooth radial graphs \(r_j(\theta)\) about a common point, with \(s/r\ge\kappa>0\) at both walls, \(s=(x-c)\cdot\nu\). Interpolate by \(\log r_t=(1-t)\log r_0+t\log r_1\). This preserves the angle bound since \(s/r=(1+|\nabla_\theta\log r_t|^2)^{-1/2}\). The normal speed satisfies \(h_t/s=\log(r_1/r_0)\), whose maximum is \(\eta\). The outgoing Morawetz–Ludwig estimate gives, for every actual plane \(e\),
\[
  \int_{\partial D_t}s|q_{t,e}|^2 \le
       4\int_{\partial D_t}\frac{\alpha^2+k^2(r-e\cdot(x-c))^2}{s}\,dS,
             \qquad \alpha=(n-1)/2 .
\]
This is the [weighted conormal calculation](../../gaussian-beam-conormal-and-eccentric-ellipse.md) with its nonpositive solid volume term omitted. Use \(dS/s=r^{n-2}(s/r)^{-2}d\theta\), and the spherical average of \((r-e\cdot(x-c))^2\), equal to \((1+1/n)r^2\). Consequently \(k\int E_tdt\) is at most the explicit number
\[
  \Theta=\frac{|S^{n-1}|^2}{(2\pi)^{n-1}\kappa^2}
         (kR)^{n-2}\,\eta
       \left[\frac{(n-1)^2}{4}+(1+1/n)(kR)^2\right].
\]
Thus the single endpoint scalar \({\cal M}_{F_0}\) from the prescribed incidence is strictly positive for every distinct pair in this class with \(\Theta<\pi/2\); their full columns necessarily differ if \(\Theta<\pi\). These bounds are uniform across all graph shapes obeying the stated geometric conditions. In \(n=3\), \(\Theta=4\kappa^{-2}(kR)\eta(1+4(kR)^2/3)\). No trial scattering solution needs to be computed along the interpolation to use this sufficient bound.

For an example using just **one uncombined** Gaussian, return to the sphere but take \(z=ka\le1/20\) and use its center as focus. In Experiment 4's notation the dimensionless normalized conormal is \(Q_z=a e^{iz}q_d\), with \(H_0(z)=1,\ H_1(z)=1+i/z,\ H_{\ell+1}(z)=H_{\ell-1}(z)+i(2\ell+1)H_\ell(z)/z\). Since \(z\le1\), induction gives \(|H_\ell(z)|\ge2^{\ell-1}(\ell-1)!/z^\ell\) for every \(\ell\ge1\). Hence uniformly on the wall and in all incidences
\[
   |Q_z-1|\le\sum_{\ell\ge1}(2\ell+1)z^\ell/[2^{\ell-1}(\ell-1)!]
                     =z(3+z)e^{z/2}<0.157 .
\]
Every normalized positive Gaussian angular average of the reciprocal conormals satisfies the same inequality at the central focus. The product in the shape kernel after the fixed common phase therefore has \(|z_g^{\rm norm}-1|\le 2(0.157)+0.157^2<0.34\). Its real part is uniformly positive, simultaneously over steering and concentration. The margin persists on a sufficiently small smooth normal-graph neighborhood by uniform dependence of all reciprocal conormals over the compact sphere; positive normalized averaging costs at most their uniform error. Thus each one of these fixed-axis finite-width Gaussian receivers individually distinguishes *all* distinct nested pairs within that neighborhood by a real-quadrature margin proportional to their volume difference. This is a positive scalar response of the entire conormal integral; the beam can still illuminate both close walls almost equally in absolute pointwise amplitude.

## Experiment 6. Every positive Gaussian separates all nested soft pairs in a small common ball

**Theorem in three dimensions.** Let \(K\Subset D\subset B_R(c)\) be any two admissible soft solids, at one prescribed traveling incidence \(d\) and frequency \(k\), with \(kR\le1/12\). Let \(B=B_{4R}(c)\), and let \({\rm cap}_B(K)\) denote condenser capacity with value one on \(K\) and zero on \(\partial B\), normalized as the minimum Dirichlet energy. For **every** observation direction \(\omega\),
\[
 \Re\left[-\frac{e^{ik(\omega-d)\cdot c}}{\gamma_3}
               \big(F_D(\omega,d)-F_K(\omega,d)\big)\right]
 \ \ge\ 10^{-4}\,[{\rm cap}_{B}(D)-{\rm cap}_{B}(K)]>0 .                 \tag{2}
\]
Consequently every normalized positive Gaussian at the single focus \(c\), at any steering and any concentration, has this same lower bound after the known common phase and far normalization are removed. Any nonnegative normalized angular weighting works. No reach, curvature, diameter ratio, component-count, symmetry, or interpolating-path hypothesis is imposed. This does not require the beam to have large pointwise amplitude on one wall and small amplitude on the other.

**Finite difference identity.** Translate \(c\) to zero first. Outside \(D\), \(U_D-U_K\) is outgoing with Dirichlet data \(-U_K|_{\partial D}\). Green's far representation of the exterior Dirichlet Poisson operator, or mixed reciprocity with the reverse-incident total field, gives exactly
\[
      -[F_D(\omega,d)-F_K(\omega,d)]/\gamma_n
             =\int_{\partial D} U_K(x,d)\,q_{D,-\omega}(x)\,dS_x .          \tag{3}
\]
The sign agrees with the derivative formula by \(U_K\simeq h q_K\) on a nearby outer wall. After translation the two factors on the right can be rephased by \(e^{-ikd\cdot c}\) and \(e^{ik\omega\cdot c}\), giving (2).

**Uniform cone on the guard.** For any such obstacle \(E\subset B_R(0)\), let \(p_E\) be its whole-space Newtonian equilibrium potential and let \(b_E=k^2Y_k*p_E,\ H_E=\|b_E\|_\infty\), where \(Y_k=e^{-k|\cdot|}/(4\pi|\cdot|)\). The pointwise Yukawa comparison for the physical scattered field at unit-magnitude incident boundary data gives
\[
                 |w_E(x)|\le\frac{p_E(x)+b_E(x)}{1-3H_E}.
\]
The comparison uses the real screened harmonic lift to produce the physical outgoing solution, with a sup-norm inverse by a convergent Neumann series whenever \(3H_E<1\). [Derivation, Experiment 3](../../soft-yukawa-comparison.md)

The inclusion implies \(p_E\le p_{\bar B_R}\) everywhere by the harmonic equilibrium comparison, hence \(b_E\le b_{\bar B_R}\) by positivity of \(Y_k\), and \(H_E\le1-e^{-kR}\le kR\). On the radius \(4R\) sphere, \(p_{\bar B_R}=1/4\) and
\[
 b_{\bar B_R}
    =\tfrac14[1-e^{-4kR}\sinh(kR)/(kR)]
    \le (1-e^{-4kR})/4.
\]
Indeed \(b=(N-Y_k)*\mu\) and the ball's uniform surface charge has Yukawa potential \((R/r)e^{-kr}\sinh(kR)/(kR)\) outside. It follows that on the guard
\[
 |w_E|\le(2-e^{-1/3})/3,\qquad
       \Re U_E\pm\Im U_E\ \ge\
       \cos(1/3)-\sin(1/3)-\sqrt2(2-e^{-1/3})/3>0.01 .                    \tag{4}
\]
This is uniform in both obstacle and incident direction. In particular the physical total lies strictly inside the same phase cone about the positive real axis throughout the guard.

**Transfer to the two walls.** Write \(H^B_E\) for the real harmonic function on \(B\setminus\bar E\), zero on \(\partial E\) and one on \(\partial B\). The guard is subcritical: \(k^2<\lambda_1^D(B)\) since its radius has \(4kR\le1/3\). For either sign, \((-\Delta-k^2)(\Re U_E\pm\Im U_E-0.01H^B_E)=0.01k^2 H^B_E\ge0\); the boundary values are nonnegative. The subcritical Dirichlet maximum principle therefore gives \(\Re U_E\pm\Im U_E\ge0.01H^B_E\) throughout. Both functions agree at zero on each soft wall, so their one-sided inward-to-fluid derivative inequality also holds, including \(\Re q_{E,e}\pm\Im q_{E,e}\ge0.01\partial_{\nu_E}H^B_E\). This last implication follows directly by taking difference quotients along the normal.

The identity
\[
  2\Re(uv)=(\Re u+\Im u)(\Re v-\Im v)+(\Re u-\Im u)(\Re v+\Im v)
\]
now bounds the real part of the integrand of (3) below by \(10^{-4}H^B_K\partial_{\nu_D}H^B_D\). Its wall integral equals precisely the condenser-capacity difference. Apply the harmonic Wronskian to \(H^B_K,H^B_D\) on \(B\setminus\bar D\); the outer boundary contributes the difference of their outward fluxes, which are \({\rm cap}_B(D)\) and \({\rm cap}_B(K)\), and \(H^B_D=0\) on \(\partial D\). This gap is strictly positive for a proper strictly nested pair by positive harmonic interior values and the Hopf normal slope. This proves (2).

**All dimensions.** For every fixed \(n\ge2\) there is also an \(\eta_n>0\) such that (2) holds with \(kR<\eta_n\), guard \(B_{1/(3k)}(c)\), coefficient \(1/4\) in place of \(10^{-4}\), and \(\gamma_n\) in place of \(\gamma_3\). To check the sole additional ingredient scale \(k=1,c=0\). For any sequence of arbitrary soft obstacles \(E_j\subset B_{r_j}\), \(r_j\to0\), the total waves converge to their incident planes uniformly on \(\partial B_{1/3}\), also uniformly in incident direction. The truncated zero-extended \(H^1\) spaces converge to the whole ball space: smooth tests can be cut off around \(B_{r_j}\) with vanishing \(H^1\) cost, including in the plane by logarithmic cutoffs, and the weak inclusion is immediate. In an outer fixed ball use the exact outgoing Dirichlet-to-Neumann map, uniqueness of the outgoing free-space problem and Gårding compactness. In detail, an unbounded sequence of total norms, after division by its norm, would converge weakly to a free homogeneous outgoing solution, hence to zero; Rellich compactness plus the Gårding bound in the tested equation then contradict unit norm. For bounded sequences the limit is the incident plane (take a converging direction subsequence), and ordinary local elliptic regularity around the guard upgrades to uniform convergence there. Thus on the guard the error becomes uniformly small, and \(\Re U_E\pm\Im U_E\ge1/2\) since \(\cos(1/3)-\sin(1/3)>1/2\). The finite identity, the subcritical comparison and the capacitary flux computation are dimension independent.

**Outcome.** A single real, positive-angular Gaussian receiver can order the data for an entire unrestricted class of nested shapes at the same fixed wave, even though both walls are illuminated. The scalar gap quantitatively controls a monotone geometric quantity, relative condenser capacity. The enclosing electrical-size hypothesis is essential to this particular common-phase proof; Experiment 4 gives exact failures of comparable single-Gaussian claims around a larger sphere.

**Ordinary capacity and the small-size limit.** In \(n\ge3\), the relative-capacity gap above controls \({\rm cap}(D)-{\rm cap}(K)\) for the ordinary Newton capacity with the same energy normalization. Indeed \(H_E^B\ge1-p_E\) by harmonic comparison, and the same holds for their one-sided wall conormals since both vanish there. Integrate their product as before and use the harmonic Wronskian at infinity, where \(1-p_E\) tends to one and has outward flux \({\rm cap}(E)\). In \(n=3\) put \(z=kR\) and use instead guard radius \(R/\sqrt z\) for \(z\downarrow0\). On its boundary \(p_E\le\sqrt z,\ b_E\le z\), whence both quadrature margins are at least
\[
       c(z)=\cos\sqrt z-\sin\sqrt z-\sqrt2\,(\sqrt z+z)/(1-3z).
\]
Whenever this is positive and the guard is subcritical the lower gap coefficient is \(c(z)^2\). In particular the lower bound against the ordinary capacity gap is \(1-O(\sqrt z)\) relative to the static normalization, uniformly in shapes and observation directions. In the plane let \(c_E\) be the logarithmic capacity radius and \(L>R\) the guard radius. The harmonic Green function of the exterior with pole at infinity, \(G_E\), is zero on the wall and is bounded above by \(\log((L+R)/c_E)\) on the guard: represent it by the average of \(\log|x-y|\) over the unit equilibrium measure minus \(\log c_E\). Comparison with \(H^B_E\) and the Wronskian at infinity, using \(G_E(x)=\log|x|-\log c_E+O(1/|x|)\), give
\[
 {\rm cap}_B(D)-{\rm cap}_B(K)\ge
 \frac{2\pi\log(c_D/c_K)}
      {\log((L+R)/c_D)\log((L+R)/c_K)} .
\]

## Experiment 7. A single centered-forward Gaussian for sparse clouds of arbitrary diameter

In dimension three let \(K\Subset D\) be arbitrary admissible soft obstacles contained in the union of finitely many balls \(\bar B_{a_j}(c_j)\). Assume
\[
  ka_j\le1/24,\qquad |c_i-c_j|>8\max(a_i,a_j)\ (i\ne j),\qquad
                 \max_i\sum_{j\ne i}\frac{a_j}{|c_i-c_j|}\le1/50 .
\]
The balls and the disjoint guards \(B_j=B_{4a_j}(c_j)\) can be arbitrarily far apart. No bound is placed on the number of balls, total diameter, total volume, or total capacity. Put \(E_j=E\cap B_j\), possibly empty. Let
\[
 {\cal C}=\sum_j[{\rm cap}_{B_j}(D_j)-{\rm cap}_{B_j}(K_j)]>0
\]
with zero capacity for an empty piece. For the **one actual forward direction**,
\[
                   \Re[-(F_D(d,d)-F_K(d,d))/\gamma_3]\ge0.01\,{\cal C}.
\]
For **any one preassigned focus** \(p\), put \(M=\max_j(|p-c_j|+4a_j)\). A normalized von Mises Gaussian at that focus, forward axis \(s=d\), with any \(\beta\ge1250(kM)^2\), has the finite scalar margin
\[
     \Re\left[-e^{-ikd\cdot p}
         \frac{B_\beta(D;d,p)-B_\beta(K;d,p)}{\gamma_3}\right]
                           \ge0.005\,{\cal C}.                              \tag{5}
\]
Here the Gaussian integral uses probability angular measure, and \(\int g=1\) refers to the positive envelope with its focus phase removed.

To bound the physical wave on each guard for either \(E=K,D\), use \(p_E\le\sum p_{\bar B_{a_j}(c_j)}\) by positive harmonic comparison. On \(\partial B_j\) this gives \(p_E\le1/4+2/50=0.29\). Also \(b_E=k^2Y_k*p_E\le\sum b_{\bar B_{a_i}(c_i)}\). At any location choose a nearest center \(c_\ell\); its own term is at most \(ka_\ell\), and all other distances are at least \(|c_i-c_\ell|/2\), giving \(H_E\le1/24+2/50\). Thus the same pointwise Yukawa estimate yields
\[
       \sup_{\bigcup\partial B_j}|w_E|
       \le\frac{0.29+(1/24+2/50)}{1-3(1/24+2/50)}<0.493
\]
uniformly over all incidences. On guard \(j\) rephase the prescribed incident wave by \(e^{-ikd\cdot c_j}\). Its phase magnitude there is at most \(1/6\), so both real quadratures of the corresponding total are at least \(\cos(1/6)-\sin(1/6)-\sqrt2(0.493)>0.12\). The same statements hold for the reversed plane after the opposite center phase. On their product the two center phases cancel at \(\omega=d\). Summing the guard comparisons from Experiment 6, using the weaker coefficient \(0.1\) for each phase, proves the first conclusion from (3).

For (5) consider the total for the reciprocal illumination obtained by averaging the reversed waves over the Gaussian at focus \(p\). The modulus of its scattered part is at most \(0.493\) on every guard by the unit variation bound. Its incident part differs from \(e^{-ikd\cdot(x-p)}\) there by at most
\[
   k|x-p|\int|\omega-d|K_\beta(d\cdot\omega)\,d\sigma(\omega)
       \le kM\sqrt{2(1-m_1)}\le kM\sqrt{2/\beta}\le0.04 .
\]
The three-dimensional formula \(m_1=\coth\beta-1/\beta\) follows from the first derivative of \(Z_3=\sinh\beta/\beta\). Thus on each guard the reciprocal total, rephased by \(e^{ikd\cdot(c_j-p)}\), has both real quadratures greater than \(\cos(1/6)-\sin(1/6)-\sqrt2(0.493+0.04)>0.06\). Use \(0.05\) for these and \(0.1\) for the prescribed incident total. All products have the **same known phase** \(e^{-ikd\cdot p}\) irrespective of the ball positions. Each guard is subcritical. Sum (3) with the Gaussian angular weights and the local harmonic flux computations to obtain (5).

**Outcome.** A single forward-looking Gaussian, at any chosen focus and one finite specified concentration, separates every strictly nested physical pair in a sparse cloud with a quantitative capacity-gap margin. The footprint can be arbitrarily large in wavelengths. The receiver uses coherent phase addition between separated guards, while local comparisons apply even to irregular solids with tiny gaps. The concentration accounts explicitly for the steps needed to maintain that phase coherence across the entire cloud.

## Experiment 8. A fully numerical planar small-ball threshold

In dimension two the all-direction and all-positive-Gaussian comparison of Experiment 6 holds with \(kR\le e^{-13}\), guard radius \(1/(3k)\), and coefficient \(0.05^2\) multiplying the relative capacity gap. This conservative constant replaces the nonconstructive smallness threshold for this dimension.

Scale \(k=1\) and center at zero. Let \(Y_2(r)=K_0(2r)/(2\pi)\), let \(\mu\) be the Yukawa equilibrium measure of the obstacle, \(p=Y_2*\mu,\ M=\mu(E)\). The planar Yukawa lifting calculation gives
\[
     M\le\frac{2\pi}{\log(1/{\rm cap}_{\log}E)-\gamma_{\rm E}},\quad
      (1-BM)|w(x)|\le p(x)+BM,\quad
        B=\frac{5\Gamma(3/4)^2}{4\sqrt\pi\,2^{3/2}} .
\]
These estimates hold for every incident plane and every soft obstacle in the ball. The second follows by bounding the positive Helmholtz–Yukawa convolution uniformly by \(BM\). [Planar lifting proof, §1](../../soft-planar-capacity-projection.md)

Here \({\rm cap}_{\log}E\le R\le e^{-13}\), so \(M\le\pi/6\) since \(\gamma_{\rm E}<1\). The gamma integral gives \(\Gamma(3/4)\le4/3-4/7+2/11+e^{-1}<1.313\) by \(e^{-t}\le1-t+t^2/2\) on the unit interval and \(t^{-1/4}\le1\) thereafter. Thus \(B<0.431\). On \(|x|=1/3,\ 2|x-y|>0.65\) for every \(y\) in the obstacle, and \(K_0(u)\le e^{-u}\sqrt{\pi/(2u)}\) by its integral over \(e^{-u\cosh t}\). Hence \(p(x)\le0.131 M\). Altogether
\[
       |w(x)|\le (0.131+0.431)(\pi/6)/(1-0.431\,\pi/6)<0.382 .
\]
The two phase margins on the guard exceed \(\cos(1/3)-\sin(1/3)-\sqrt2(0.382)>0.05\). The subcritical maximum principle, Wronskian and harmonic flux calculation in Experiment 6 establish the assertion. The separate logarithmic capacity-ratio lower bound there applies to this same fixed positive Gaussian scalar.

## Experiment 9. A broad phase slab controlled by an intrinsic capacitary bound

In three dimensions the lateral diameter and the total capacity need not be small, and no decomposition into small separated balls is necessary. Let \(K\Subset D\) be arbitrary soft solids, put \(\mu_D\) for the positive Newtonian equilibrium charge, and assume
\[
    |d\cdot(x-c)|\le1/(12k)\quad(x\in D),\qquad
       H_D=\|(N-Y_k)*\mu_D\|_\infty\le1/20 .
\]
The second condition controls the long-range part of the equilibrium potential. For example small capacitary radius is sufficient, but the intrinsic quantity also permits extended sparse conductors of large total capacity. [Capacitary cloud criteria](../../soft-yukawa-comparison.md)

Take a bounded cylindrical guard \(B\) of axial half-width \(1/(3k)\) about that same plane with lateral radius large enough for \({\rm dist}(D,\partial B)\ge1/(4k)\). The guard may have Lipschitz rims; its Poincaré constant is bounded by the one-dimensional one in the axial direction, so it is subcritical. For \(E\subset D\) the potential order gives \(H_E\le H_D\). On the guard, pointwise \(b_E=(N-Y_k)*\mu_E\ge(1-e^{-1/4})p_E\). The ball test's uniform wave estimate therefore gives
\[
      |w_E|\le\frac{[1+(1-e^{-1/4})^{-1}]\,H_D}{1-3H_D}<0.325 .
\]
The centered forward and reciprocal plane-wave boundary quadratures have margin \(\cos(1/3)-\sin(1/3)-\sqrt2\,0.325>0.15\). The two center phases cancel at the forward receiver. Thus for every strictly nested pair under these priors,
\[
       \Re[-(F_D(d,d)-F_K(d,d))/\gamma_3]
              \ge 0.0225[{\rm cap}_B(D)-{\rm cap}_B(K)]>0 .
\]
For any prescribed focus \(p\), choose the finite forward concentration \(\beta\ge1250(kM)^2\) where \(M=\sup_{\bar B}|x-p|\). The averaged reciprocal incident wave differs on the guard from the reversed forward plane with its focus phase by at most \(0.04\). Its scattered part is still bounded by \(0.325\), giving a reciprocal slope margin exceeding \(0.10\). The same single Gaussian statistic as in (5) therefore bounds the capacity gap below with coefficient \(0.015\). Parallel disjoint slab guards likewise suffice if each occupied part has the required axial thickness and clearance, *all* guard boundaries are at least \(1/(4k)\) from the whole obstacle union, and the same global bound on \(H_D\) holds; sum the local capacity gaps. Their center heights need not be congruent modulo a wavelength because the two rephasings cancel separately.

**Outcome.** A fixed-axis physical Gaussian separates nonparametric nested pairs of arbitrary footprint and component count on an extended weakly scattering support. The frequency and the original incidence remain fixed; the finite angular concentration controls only the cost of coherence over a large footprint. The phase-slab width and the intrinsic conductor bound are explicit inputs.

## Experiment 10. A sharper strip of admissible shifted foci

There is a useful exact improvement to the focus/concentration inequalities above. Let \(s\) be the steering axis, \(p\) any focus, \(a=s\cdot(x-p)\), and \(b=(I-ss^T)(x-p)\). For the normalized von Mises law in dimension three, \(\mu=\omega\cdot s\) has scalar density proportional to \(e^{\beta\mu}\) on \([-1,1]\). Put \(m_1=\mathbb E\mu=\coth\beta-1/\beta\). The transverse covariance is \(\mathbb E[(b\cdot\omega)^2]=m_1|b|^2/\beta\), by azimuthal symmetry and integration by parts on \((1-\mu^2)e^{\beta\mu}\). Splitting the longitudinal and transverse phase factors and using transverse reflection gives
\[
 \left|\int K_\beta(s\cdot\omega)e^{-ik\omega\cdot(x-p)}\,d\sigma(\omega)
                     -e^{-iks\cdot(x-p)}\right|
 \le k|a|(1-m_1)+\frac{k^2m_1|b|^2}{2\beta}
 \le \frac{k|a|+k^2|b|^2/2}{\beta}.                                      \tag{6}
\]
The first contribution uses \(|e^{it}-1|\le |t|\); the transverse contribution uses \(\mathbb E\sin(kb\cdot\omega)=0\) and \(1-\cos t\le t^2/2\). These are deterministic integrals against the prescribed angular weight.

Consequently in Experiments 7 and 9 one may replace the bound \(1250(kM)^2\) by \(25[kL_\parallel+k^2L_\perp^2/2]\), where the two extents are the respective maxima of \(|a|,|b|\) on the guards. For a fixed concentration, this describes a permitted band of axial focus displacements of order \(\beta/k\) and transverse displacements of order \(\sqrt\beta/k\), after accounting for the actual guard locations and their angular steering relative to the prescribed incidence.

For the three-dimensional common ball of Experiment 6 take **any** steering \(s\), **any** focus \(p\), and any \(\beta\) with \([kL_\parallel+k^2L_\perp^2/2]/\beta\le0.004\) on the guard. The reciprocal Gaussian-total incident part then differs by at most \(0.004\) from the reversed \(s\)-plane carrying its focus phase, and the scattered part has modulus at most \((2-e^{-1/3})/3\). Rephase it by \(e^{ik s\cdot(c-p)}\). Its two guard quadratures now exceed \(0.005\), while the prescribed incident field rephased by \(e^{-ikd\cdot c}\) still has margins \(0.01\). Therefore the real Gaussian difference divided by \(-\gamma_3\), with the overall known phase \(e^{ik[(s-d)\cdot c-s\cdot p]}\), is at least \(0.00005[{\rm cap}_B(D)-{\rm cap}_B(K)]\) for every nested pair in the ball. This refines the all-concentrations result available when \(p=c\).

**Outcome.** The waist can be moved far along its axis with only linear growth in the required angular concentration. The bounds distinguish this axial freedom from transverse steering, and retain a strictly positive wall-integral margin for a single physical Gaussian.

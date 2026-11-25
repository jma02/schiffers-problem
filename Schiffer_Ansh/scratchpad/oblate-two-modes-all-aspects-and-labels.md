# Two measurements identify the radius and unknown boundary condition of a confocal oblate spheroid

Fix the center, axis, focal circle radius $f>0$, wave number $k>0$ and one incident traveling plane wave in three dimensions. Within the confocal oblate spheroids of polar semiaxis $a>0$ and equatorial semiaxis $\sqrt{a^2+f^2}$, **two complex angular far-field coefficients identify both $a$ and the unknown homogeneous sound-soft or sound-hard label**. The receiver degrees depend on $c_*=kf$, without a bound on $a$. For axial incidence use high consecutive degrees $(N,0),(N+1,0)$, with the azimuthal index second. For every nonaxial incidence use $(N,N),(N+1,N+1)$. Four fixed angular receivers thus suffice across all directions. The new difficulty relative to the [prolate axial proof](prolate-two-axial-modes-all-focal-parameters.md) is that the positive interval of the oblate Laplace kernel has *fixed* length even at arbitrarily large degree.

## 1. Physical modes and the positive short transform interval

Temporarily vary $c$ over $[0,c_*]$. Write $z=ka$, $p=z^2+c^2$, $m$ for the angular azimuthal order and $n$ for the degree. The angular operator is $-\Delta_{S^2}-c^2\eta^2$, giving $n(n+1)-c^2\le\lambda_{nm}\le n(n+1)$. At the fixed frequency the oblate coordinate surface embeds as $kX=(\sqrt p\,\omega_1,\sqrt p\,\omega_2,z\omega_3)$. Write $R=R^{(3)}=J+iY$ for the physical outgoing radial mode, with conventional normalization $u=\sqrt p\,R\sim (-i)^{n+1}e^{iz}$. Its real part $J$ is the global regular radial factor appearing with coefficient $4\pi i^n\bar\Phi_{nm}(d)$ in the plane wave. To check the normalization and parity directly, projection of the plane wave onto $\Phi_{nm}$ gives a scalar radial regular solution. At large positive $z$, the two stationary-phase contributions are those of the round plane wave because $kX=z\omega+O(1/z)$ including fixed angular derivatives; the values of $\Phi_{nm}$ at antipodal angles differ by $(-1)^n$. The integral is therefore exactly $4\pi i^n\bar\Phi_{nm}(d)J$. This also follows from the oblate separated expansion. The flux $\Im(\bar u u')$ is one. Reflection $z\mapsto-z$ exchanges $\eta$ and $-\eta$ in the integration variable, so $J$ has parity $(-1)^{n-m}$ at the focal disk $z=0$, where the physical radial ODE is ordinary for $c>0$. Nontrivial even $J$ has nonzero value and zero derivative there; the odd one has zero value and nonzero derivative. For normalization, choosing $d$ at the maximum of a unit $L^2(S^2)$ angular eigenfunction yields $|J(z)|\le1$ at every real $z$: the integral of the absolute angular function is $\le\sqrt{4\pi}$ and $4\pi\max|\Phi|\ge\sqrt{4\pi}$. This auxiliary incident direction calculates only a known regular factor. [Oblate separation](https://dlmf.nist.gov/30.14) · [spheroidal plane-wave expansions](https://users.umiacs.umd.edu/~ramanid/pubs/Adelman_Gumerov_Duraiswami_JASA_2014.pdf)

The unscaled equation and its normal form are

$$ (pR')'=(\lambda-z^2-m^2c^2/p)R,\qquad u''+(1-V)u=0,\qquad V=\frac{\lambda+c^2}{p}+\frac{(1-m^2)c^2}{p^2}. \tag{1}$$

With $w(s)=\sin(cs)/c$ and $w_0(s)=s$, set $v=(\lambda+c^2)w+(1-m^2)c^2(w*w)$. Then $V=\mathcal L v$. On $z>c$ the signed squared-Jost formula of [the prolate audit](prolate-two-mode-volterra-audit.md) applies:

$$H=|u|^2=1+\mathcal L h,\qquad h(s)=\frac{2v(s)}{4+s^2}+\int_0^s\frac{2(s+t)v(s-t)h(t)}{s(4+s^2)}dt. \tag{2}$$

Indeed $|w|\le\widetilde w=\sinh(cs)/c$, so the signed Picard iterates are dominated by the positive ones for $\widetilde v=(\lambda+c^2)\widetilde w+|1-m^2|c^2\widetilde w*\widetilde w$. The resulting $\widetilde H=1+\mathcal L\widetilde h$ is the squared outgoing modulus for the positive decreasing auxiliary potential $\widetilde V=(\lambda+c^2)/(z^2-c^2)+|1-m^2|c^2/(z^2-c^2)^2$. The weighted $L^1$ construction and symmetric-square identification are exactly those previously proved. No claim that (2) converges on the whole oblate physical interval $0<z\le c$ is needed.

For both pairs let the lower and higher modes have degrees $N,N+1$ and write $\Delta\lambda$ for their strictly positive separation difference at large $N$. The min–max bounds give $\Delta\lambda\ge2(N+1)-c_*^2\ge N$. On the fixed transform interval $0\le s\le T=1/[4(1+c_*)]$, one has $s/2\le w(s)\le s$ and $0\le (w*w)(s)\le s^3/6$. For ground azimuthal orders, the adverse coefficient difference is $-(2N+1)c^2$ and the individual adverse coefficients have magnitudes $\le (N+1)^2c^2$; for two zonal modes their difference is zero. The choice of $T$ therefore gives uniform bounds $v_n\ge c_1N^2s$ and $v_{\rm hi}-v_{\rm lo}\ge c_1 Ns$ throughout that interval. Local Volterra positivity gives the same lower bounds multiplied by $2/(4+s^2)$ on $h_n$ and on $h_{\rm hi}-h_{\rm lo}$.

## 2. A sharp enough upper bound across the high-degree turning region

Take $0<\eta<1/20$, fixed before letting $N$ increase. The following estimates have constants independent of sufficiently small $\eta$, once $N$ is sufficiently large depending on $\eta,c_*$. At $z_+=(1+\eta)N$, the positive decreasing potential $\widetilde V$ is $\le1-c_2\eta$, by (1), its displayed hyperbolic majorant and $\lambda=N^2+O(N+c_*^2)$. For $z\ge z_+$ the unit Jost solution $\widetilde u$ obeys

$$E=|\widetilde u'|^2+(1-\widetilde V)|\widetilde u|^2\le 2,\qquad E'=-\widetilde V'|\widetilde u|^2\ge0,$$

since $E(\infty)=2$. Thus $|\widetilde u(z_+)|\le C/\sqrt\eta$, $|\widetilde u'(z_+)|\le\sqrt2$. On $[(1-2\eta)N,z_+]$, $|1-\widetilde V|\le C\eta$ by the same elementary rational expressions. The first-order system for $(\widetilde u,\widetilde u'/\sqrt\eta)$ has norm $\le C\sqrt\eta$, hence

$$ \widetilde H(z)\le C\eta^{-1}\exp(C_0\eta^{3/2}N),\qquad (1-2\eta)N\le z\le z_+. \tag{3}$$

Here $C_0$ is an absolute constant after taking $N$ large as above. This bound, instead of $\exp(O(N))$ on the same interval, is essential.

Choose $\eta$ sufficiently small that $C_0\sqrt\eta<T/4$. Put $b'=(1-2\eta)N$, $b=(1-\eta)N$. For both signed densities and $z\ge b$, the negative tail of their transform past $T$ is bounded in absolute value by

$$e^{-(z-b')T}\mathcal L\widetilde h(b')\le C\eta^{-1}\exp[-(z-b)T-\tfrac34\eta TN].$$

For one $z$ derivative multiply the bound by $T$, as $s e^{-(z-b')s}$ decreases on $s\ge T$ when $N$ is large. The same bounds up to a factor two apply to the differences. On $0<s<1/z<T$, the positive source lower bounds in §1 yield contributions $\gtrsim N^2/z^2$ individually and $\gtrsim N/z^2$ for the difference, with another $z^{-1}$ for the corresponding negative derivatives. These uniform polynomial lower bounds dominate the tail on all $z\ge b$ for sufficiently large $N$, because the tail has the extra factor $e^{-(z-b)T}$. In particular

$$H_{\rm hi}>H_{\rm lo}\ge1/2,\quad H_{\rm hi}-H_{\rm lo}\ge c_3N/z^2,\quad -H_{\rm hi}'>-H_{\rm lo}'>0\qquad(z\ge b). \tag{4}$$

## 3. Comparing the two core phase widths on distinct physical scales

Let $z_0=(1-\eta/2)N$. On $[b,z_0]$ the actual potential satisfies $V-1\ge c_4\eta$ for both modes by (1); terms $O(c_*^2/N^2)$ cannot affect this inequality. The conventional $J$ has no zero and fixed positive sign on the whole forbidden interval $0<z\le z_*=(1-\eta')N$ for every fixed $0<\eta'<\eta/2$ once $N$ is sufficiently large. To see this, the right-hand coefficient in the first equation of (1) stays strictly positive there. The function $x+m^2c^2/(x+c^2)$, $x=z^2$, is convex, so its maximum is at $0$ or $z_*^2$. At the upper end it is $(1-\eta')^2N^2+O(c_*^2)$, below $\lambda$ at large $N$. At the lower end it is $m^2$, and $\lambda\ge n(n+1)-c_*^2>m^2$. The definite parity at zero now implies $J$ and $J'$ take the same strict sign on $0<z\le z_*$ by forward integration of the unscaled equation. Sign is positive at $c=0$ by the regular spherical normalization, and cannot change in the homotopy $0\le c\le c_*$: at fixed $z=b$ the outgoing Jost solution is continuous in $c$ with its prescribed outgoing constant, and its real part never vanishes. At $c=0$ the same forbidden-region sign follows directly from the spherical power law. All arguments concern real $z$.

Consequently $w_J=\sqrt p\,J$ and $w_J'$ are positive on $[b,z_0]$. Its inequality $w_J''\ge c_4\eta w_J$, compared with a hyperbolic cosine, gives $w_J(z_0)\ge w_J(b)\cosh(\sqrt{c_4\eta}(z_0-b))$. Since $|J(z_0)|\le1$, we obtain for an absolute $c_5>0$

$$ J(b)\le C\exp(-c_5\eta^{3/2}N). \tag{5}$$

Throughout $0\le c\le c_*$, (4) gives $|R(b)|\ge c_6/N$. At $c=0$ the irregular radial value has negative imaginary sign at this $b=(1-\eta)N$ for all sufficiently large $N$. This sign can be shown without large-order Bessel asymptotics: for the spherical outgoing Riccati–Hankel solution (2) gives $H(z)\ge1$ at *all* $z>0$, since its potential $n(n+1)/z^2$ has nonnegative Laplace density. The bound (5) also holds at every point $0<z\le b$ for $J$ itself by its monotone increase to $b$. Hence $|R(z)|\ge1/z\ge1/b$, while $J(z)\le Ce^{-c_5\eta^{3/2}N}$. The spherical irregular solution, negative near zero, cannot vanish before $b$. Thus its sign at $b$ is negative. For positive focal parameters the same sign at $b$ persists by (4)–(5) and continuity. Select $\theta_n=\arg R_n$ in the open right half-plane on the forbidden interval. From (5), $\theta_n'=1/H_n>0$, and positivity of $J$ it follows that each core phase stays in $(-\pi/2,-\pi/2+\varepsilon_N)$ on $0<z\le b$, with $\varepsilon_N=C N e^{-c_5\eta^{3/2}N}$.

The relative phase $G=\theta_{\rm lo}-\theta_{\rm hi}$ increases for $z\ge b$ by (4). At $z\in[z_*-1,z_*]$, the sharp bound (3) applies with parameter $\eta'$ instead of $\eta$, since this unit interval lies in $[(1-2\eta')N,(1+\eta')N]$. Together with $H\le\widetilde H$ and (4) this yields

$$G(z_*)-G(b)\ge C_{\eta'}N^{-1}\exp(-2C_0(\eta')^{3/2}N).$$

Choose $\eta'>0$ sufficiently small that $2C_0(\eta')^{3/2}<c_5\eta^{3/2}/2$. For sufficiently large $N$ this increment is greater than $3\varepsilon_N$. In the chosen lifts $G(\infty)=\pi/2$: at fixed large $N$ the signed transform is continuous in $c$ on $z\ge b$, bounded below by $1/2$, and $H-1=O_N(z^{-2})$ uniformly there as $z\to\infty$ by the fixed majorized weighted $L^1$ argument and $v,h=O(s)$ near zero. Hence $G(b)+\int_b^\infty G'$ is continuous in $c$. Outgoing constants fix it modulo $2\pi$, and the adjacency of the spherical orders at $c=0$ fixes it exactly by the [spherical lower-half-plane recurrence](prolate-two-mode-volterra-audit.md). This proves the same three-range conclusion as for prolate bodies: a single soft reading distinguishes pairs in $(0,z_*]$ because its regular radial part is positive; $e^{2iG}$ distinguishes pairs in $[b,\infty)$ since the strictly increasing range is shorter than $\pi$; and it excludes cross-pairs from $(0,b)$ to $(z_*,\infty)$ because $|G|\le\varepsilon_N$ at the first and $G>2\varepsilon_N$ at the second.

## 4. Hard readings and unknown labels

Put $D_n=\arg R_n'=\theta_n+\delta_n$, where $\delta_n=\pi/2+\arctan(gH_n-H_n'/2)$ and $g=z/p$. On $z\ge b$, (4) gives $\delta_{\rm hi}>\delta_{\rm lo}>\pi/2$. Up to $z=z_*$ each is at least $\pi/2+\arctan(c_7/N)$ there, since $H_n\ge1/2$ and $g\gtrsim1/N$ in this portion. On $0<z\le b$ put $S=|R|^2$. From (1),

$$ (p S')'=2p|R'|^2+2(\lambda-z^2-m^2c^2/p)|R|^2>0.$$

Therefore $gH-H'/2=-p S'/2\ge -p(b)S'(b)/2\ge c_7/N$ on the whole core even though $g(0)=0$. This places both core shifts in an interval inside $(\pi/2,\pi)$ of length $\pi/2-\arctan(c_7/N)$. The earlier $\varepsilon_N$ is much smaller than this last margin. As in [the hard prolate argument](prolate-two-axial-modes-unknown-wall.md), in the core, the transition $b\le z\le z_*$, and the remaining tail respectively, the estimates give

$$-\pi/2<G_H=D_{\rm lo}-D_{\rm hi}<\pi/2,\qquad -\varepsilon_N\le G<\pi/2.$$

Any simultaneous hard-hard or crossed soft-hard matching of the two phase readings yields two shell eigenfunctions with the same Sturm oscillation index. The zero counts at mixed endpoints are detailed in the cited prolate argument; they require only $\theta_n'>0$ and $0<\delta_n<\pi$. For the two zonal modes the shell operator $-(pR')'-z^2R$ is the same in both problems, and its eigenvalue $-\lambda_n$ differs. For the two azimuthal ground states the higher shell operator decreases by $(2N+1)c^2/p\le2N+1$, so its eigenvalue at the same index decreases by at most $2N+1$ by min–max. But the physical eigenvalue decreases by **strictly more**. In fact each angular ground state of order $m=n$ satisfies $\langle\eta^2\rangle=O_{c_*}(1/n)$. Its angular form is bounded below by $n^2+(n^2-c^2)\langle\eta^2\rangle$ using $1/(1-\eta^2)\ge1+\eta^2$, and its upper bound is $n(n+1)$. Thus $\lambda_n\ge n(n+1)-c^2\langle\eta^2\rangle=n(n+1)-O_{c_*}(1/n)$ by the lowest round eigenvalue in its azimuthal sector. It follows $\lambda_{\rm hi}-\lambda_{\rm lo}\ge2N+2-O_{c_*}(1/N)>2N+1$. This rules out equal shell indices also for the ground pair. Opposite labels at exactly the same size contradict the unit radial Wronskian already for one active mode.

The ground angular mode has one sign on every interior latitude, so both selected nonaxial weights are nonzero regardless of obliquity. At the two poles the regular azimuth-zero angular modes have nonzero endpoint value. Boundary cancellation gives the same calibrated measurements $1-2kF_n/(4\pi i\bar\Phi_{nm}(d))=-e^{-2i\theta_n}$ or $-e^{-2iD_n}$ as in the prolate case, because the oblate normal derivative on every positive coordinate level is a nonzero metric factor times $\partial_z$. This completes the one-wave assertion for either label.

**What worked.** The lost Laplace sign in the oblate geometry is overcome on a radial interval below the first turning point by a thin turning-region energy comparison. Its exponential loss scales as $\eta^{3/2}N$, whereas the discarded transform tail gains $\eta T N$. A second, closer-to-turning scale then accumulates enough relative phase to exceed the exponentially small possible uncertainty from the core. This treats a flat focal disk as well as very large semiaxes.

**Where it stops.** The direction-adapted receivers, geometry and frequency are exact, and the focal geometry is known. The estimates allow the required $N$ to grow very rapidly with $kf$. No uniform noisy inverse or claim of uniqueness for arbitrary nonconfocal candidates follows from these two measurements.

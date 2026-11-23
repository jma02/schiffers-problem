# Two axial modes determine every confocal prolate radius at arbitrary fixed focal parameter

Fix any $c_*=kf>0$, and assume the center, foci and axis of a family of confocal sound-soft prolate spheroids in $\mathbb R^3$ are known. For a **single axial incident plane wave**, two fixed angular receiver modes $m=0$, $n=N,N+1$, with $N$ sufficiently large in terms of $c_*$, determine its dimensionless semimajor radius $z=ka$ throughout $c_*<z<\infty$. Each individual mode has infinitely many radius aliases. Combined with the independently checked [nonaxial two-mode theorem](prolate-two-mode-radius.md), every direction admits a two-mode global receiver bank. The fixed-$N$ selection below may be made simultaneously for $0<c\le c_*$ by taking the same sufficiently large $N$. The proof never illuminates the object with more than its one prescribed plane wave.

## 1. A long positive portion in the signed Laplace equation

We use the notation of the [Volterra audit](prolate-two-mode-volterra-audit.md). For an azimuth-zero degree $n$, $n(n+1)\le\lambda_n(c)\le n(n+1)+c^2$, $p=z^2-c^2$, $u_n=\sqrt p\,R_n^{(3)}$, and $H_n=|u_n|^2$. The physical radial equation is $u_n''+(1-V_n)u_n=0$, where $V_n=A_n/p-c^2/p^2$, $A_n=\lambda_n-c^2$. In particular $V_n$ is negative sufficiently near the focal endpoint. Nevertheless for $z>c$ it has Laplace density

$$v_n=A_n w_c-c^2(w_c*w_c),\qquad w_c(s)=\sinh(cs)/c,\quad w_0(s)=s.$$

The same Volterra identity holds for the *signed* density,

$$H_n(z)=1+\mathcal Lh_n(z),\qquad h_n(s)=\frac{2v_n(s)}{s^2+4}+\frac{2}{s(s^2+4)}\int_0^s(s+t)v_n(s-t)h_n(t)dt. \tag{1}$$

To justify it compare the absolute Picard iterates with those for the nonnegative $\widetilde v_n=A_n w_c+c^2(w_c*w_c)$, throughout using $n$ large enough that $A_n>0$ for all $0\le c\le c_*$. The latter has the weighted $L^1$ solution $\widetilde h_n$ on every $z>c$, by the independent audit. Therefore $|h_n|\le\widetilde h_n$. The symmetric-square differential equation and its unit outgoing normalization identify the signed transform exactly as before. For the upper majorant, $\widetilde H_n=1+\mathcal L\widetilde h_n$ is the squared modulus of the unit Jost solution for $\widetilde V_n=A_n/p+c^2/p^2$. This follows from the same symmetric-square uniqueness, without requiring this auxiliary positive potential to be a separated physical mode.

The density $v_n$ is nonnegative up to a transform scale quadratic in $n$. In fact

$$\frac{c^2(w_c*w_c)(s)}{w_c(s)}=\frac{cs\coth(cs)-1}{2}\le \frac{cs}{2}.$$

For $c=0$ the ratio is zero by continuity; the inequality follows from $2x/(e^{2x}-1)\le1$. Set $n=N,N+1$, $T_N=N^2/[2(1+c_*)]$. For all sufficiently large $N$ we have $A_n\ge N^2/2$, so $v_n(s)\ge0$ on $[0,T_N]$. On this whole interval the Picard argument is order preserving in the two densities. Writing $\Delta\lambda=\lambda_{N+1}-\lambda_N\ge 2(N+1)-c_*^2$, we obtain

$$h_{N+1}(s)-h_N(s)\ge 2\Delta\lambda w_c(s)/(s^2+4),\qquad 0\le s\le T_N. \tag{2}$$

## 2. Strict radial phase order on the fixed outer range

Let $b=100(1+c_*)$ and $b'=b/2$. For the majorized physical potential and $t\ge b'$ we have $\int_t^\infty\widetilde V_n(r)dr\le4(n+1)^2/t$ for all sufficiently large $n$, also uniformly for $c\in[0,c_*]$. This follows by $r^2-c^2\ge3r^2/4$ and $A_n\le n(n+1)$. The unit Jost integral and Grönwall give $\widetilde H_n(t)\le \exp(8(n+1)^2/t)$. Therefore for $z\ge b$ and $n=N,N+1$,

$$\int_{T_N}^\infty e^{-zs}|h_n(s)|ds\le \exp(-(z-b')T_N+8(n+1)^2/b')\le e^{-z T_N/4} \tag{3}$$

for sufficiently large $N$, by the fixed choice of $b$. The negative tail is exponentially small in $zN^2$. Equations (2)–(3) give $H_N,H_{N+1}\ge1/2$ on this entire range. By integrating (2) on $0<s<1/z$ and allowing the two errors from (3) one also gets, uniformly for $z\ge b$ once $N$ is sufficiently large,

$$H_{N+1}(z)-H_N(z)\ge\frac{e^{-1}\Delta\lambda}{(4+b^{-2})z^2}-2e^{-zT_N/4}\ge \frac{\Delta\lambda}{20 z^2}. \tag{4}$$

The exponential error multiplied by $z^2$ decreases on $[b,\infty)$ for large $N$. The outgoing flux equals one, so the relative phase $G=\arg u_N-\arg u_{N+1}$ has $G'=1/H_N-1/H_{N+1}>0$ for every $z\ge b$.

In particular the positive derivative produces a useful definite accumulation well *before* the first oscillatory radial zero. Take $N$ large enough that $N/2-1>b$. From (4) and the upper bounds $H_n\le\widetilde H_n\le \exp(8(n+1)^2/z)$ on the unit interval $[N/2-1,N/2]$, there are constants $c_0,C>0$ independent of $N$ and $c\in[0,c_*]$ for which

$$G(N/2)-G(b)\ge c_0 e^{-CN}/N. \tag{5}$$

## 3. The two individual phases stay in a superexponentially small arc in the core

In axial incidence the native incident field on the fixed $z=b$ confocal coordinate surface is exactly $e^{\pm ib\eta}$ in the angular coordinate $\eta\in[-1,1]$, independently of $c$. Its normalized angular coefficient is $4\pi i^n\overline{\Phi_{n0}(\pm e_3)}R_n^{(1)}(b/c)$ by the physical plane-wave expansion. For large $n$ we have uniformly in $c\in[0,c_*]$

$$|\Phi_{n0}(e_3)|\ge C\sqrt n,\qquad |R_n^{(1)}(b/c)|\le C_b e^{-\gamma n\log n}. \tag{6}$$

At $c=0$ the fixed-$z$ radial notation denotes the spherical limit. To check the first estimate, expand the normalized angular eigenfunction in the zonal spherical harmonic basis $Y_{\ell0}$. Its eigenvalue lies in $[n(n+1),n(n+1)+c_*^2]$. Inverting each other degree of the unperturbed angular operator gives the $\ell^2$ bound $O(c_*^2/n)$ off degree $n$, since $\|c^2\eta^2\Phi_{n0}\|_2\le c_*^2$. At the pole the off-degree sum is at most

$$\frac{c_*^2}{\sqrt{4\pi}}\left(\sum_{\ell\ne n}\frac{2\ell+1}{(\ell(\ell+1)-\lambda_n)^2}\right)^{1/2}=O_{c_*}(n^{-1/2}).$$

For $\ell\le2n$ bound the denominator before squaring below by a constant times $n|\ell-n|$, and for $\ell>2n$ by a constant times $\ell^2$. The dominant native coefficient tends in modulus to one and $|Y_{n0}(e_3)|=\sqrt{(2n+1)/(4\pi)}$; antipodal parity gives the other pole.

For the numerator in (6), write $P_{\le L}$ for round degree cutoff on the zonal space. The potential $c^2\eta^2$ only couples degrees differing by at most two. For $L\le 3n/4$ the gap from $\lambda_n$ to the compression of the full angular operator on degrees $\le L$ is bounded below by $c_1 n^2$. Thus $\|P_{\le L}\Phi_{n0}\|\le (C_{c_*}/n^2)\|P_{\le L+2}\Phi_{n0}\|$. Starting at $L=\lfloor n/2\rfloor$ and iterating $\lfloor n/8\rfloor$ times gives a bound of order $e^{-\gamma n\log n}$. The complementary high spherical degrees of the fixed $e^{\pm ib\eta}$ also have this bound: subtract its Taylor polynomial through degree $\lfloor n/2\rfloor$, using the uniform factorial remainder. Combine the two orthogonal pieces in the incident pairing, divide by the known endpoint value, and decrease $\gamma>0$ if needed. This proves (6) with constants independent of the varying $c$.

On $c<z\le N/2$ each regular radial function has fixed positive sign. Its unscaled ODE in $z$ is

$$ (p R')'=(\lambda_n-z^2)R.$$

At the focal endpoint its regular solution has finite nonzero value and $pR'\to0$; hence it cannot have a zero while the right-hand coefficient remains positive, by integrating forward with its initial sign. At $c=0$ the spherical regular solution has the same positivity on this interval by its positive leading small-$z$ power and the same ODE. The conventional normalization is positive at $z=b$ throughout the homotopy: the physical outgoing solution at fixed $z=b$ depends continuously on $c$ by its Jost integral, uniform integrable potential bound and the fixed asymptotic phase. Its real part cannot pass through zero by the preceding forbidden-region argument. At $c=0$ that real part is the spherical Bessel function $j_n(b)>0$.

The conventional irregular radial part is negative at $z=b$ for every $0\le c\le c_*$. At $c=0$, the fixed-$b$ high-degree asymptotic of the spherical Neumann function gives $y_n(b)<0$. As $c$ varies, (3) implies $H_n(b)\ge1/2$, hence $|R_n^{(3)}(b/c)|\ge1/(\sqrt2\,b)$; (6) forbids its imaginary part from crossing zero. Select the physical phase $\phi_n=\arg u_n$ on the right half-plane of its regular core. At $z=b$ this gives

$$-\pi/2<\phi_n(b)\le-\pi/2+\varepsilon_N,\qquad \varepsilon_N=C_b' e^{-\gamma' N\log N}.$$

Since $\phi'_n>0$ and the whole core stays in that open half-plane, the same bounds hold for *every* $c<z\le b$. One may also see the endpoint angle directly from the finite regular and logarithmically divergent irregular solution for $m=0$. No uniform integrand bound right down to this logarithmic endpoint is required. Therefore $|G(z)|\le\varepsilon_N$ in the whole core in the chosen lifts. [Spherical fixed-argument large-order asymptotics](https://dlmf.nist.gov/10.19.i) · [radial spheroidal functions](https://dlmf.nist.gov/30.11)

## 4. Winding on the tail and all possible radius pairs

For fixed sufficiently large $N$ above, the value of $G(\infty)$ in these phase lifts is **exactly $\pi/2$**, throughout $0\le c\le c_*$. On $z\ge b$ the signed construction (1) depends continuously on $c$, is bounded below by $1/2$ in both physical moduli, and gives $H_n-1=O_{N,c_*}(z^{-2})$ uniformly. Indeed compare the absolute density with its positive majorant in a fixed exponential norm and use its uniform $O(s)$ behavior near zero. Dominated convergence now applies to $G(b)+\int_b^\infty(1/H_N-1/H_{N+1})dz$. The two core phase lifts at $b$ are continuous there. The usual outgoing constants ensure this expression is $\pi/2$ modulo $2\pi$. At zero focal parameter the adjacent spherical ratio has negative imaginary part everywhere, limits on the positive horizontal and negative imaginary rays, and its core branch difference starts at zero. Its low-minus-high change is therefore precisely $\pi/2$. This fixes the winding for the entire homotopy, using exclusively the region bounded away from the focal singularity.

Take $N$ yet larger if necessary to ensure $c_0e^{-CN}/N>3\varepsilon_N$ in (5), and $\varepsilon_N<\pi/8$. There are three sufficient tests covering every pair of distinct radii.

* If both radii are at most $N/2$, the single $N$th regular radial mode stays positive there. Its outgoing phase strictly increases inside one open half-plane, so its double angle cannot repeat. Formula (2) of the [nonaxial calculation](prolate-two-mode-radius.md) gives this angle from its one nonzero axial receiver coefficient.
* If both are at least $b$, then $G$ is strictly increasing by (4), with total range at most $\pi/2+\varepsilon_N<\pi$. Hence $e^{2iG}$ distinguishes them.
* Otherwise one is below $b$ and the other above $N/2$. All the lower core values satisfy $|G|\le\varepsilon_N$. At and after $N/2$, (5) and monotonicity give $G>2\varepsilon_N$, and $G<\pi/2$ by the endpoint calculation. Equality modulo $\pi$ is again impossible.

Thus two modes suffice at each axial incidence for arbitrary $c_*>0$, without an upper radius bound. This argument does not require monotonicity of $G$ in the unresolved inner interval; one of the individual readings is injective there. The two far-field weights are nonzero at the incident pole by (6), and polar reflection changes only their known parity signs. The proof gives sufficiently large finite degrees, without an optimized bound on the smallest working degree.

**What worked.** The indefinite potential is confined in the Laplace variable to a tail beginning at scale $N^2$; positive comparison with a Jost problem controls that tail before doing any physical phase comparison. The bounded core phases occupy a superexponentially small angular interval, whereas a guaranteed positive phase accumulation before the first possible regular zero is only exponentially small in $N$. The two bounds separate all pairs crossing from the bounded core into the remote tail.

**Where it stops.** This gives uniqueness within the confocal shape family from two angular measurements. It leaves the foci and orientation known, and makes no claim of uniform inverse conditioning as the high angular degrees or focal parameter increase. The lower-degree $N=1,2$ axial case is not needed for the all-parameter conclusion.

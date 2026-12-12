# How small can the second complete pattern be after calibrating two waves?

Consider the planar sound-soft problem with two prescribed distinct directions, allowing opposite directions. Scale lengths to $k=1$. Write $F(\hat x,d)$ for the difference of the complex far fields of $A\cup K$ and $A\cup W$. The central components $K,W$ converge in $C^2$ as radial graphs to the disks of radii $a,b$ in the [circular crossing](two-prescribed-annulus.md), of orders $1,20$. The common array $A$ lies far from the center.

The [one-annulus construction](one-annulus-quantitative-matching.md) inserts an error of size $M^{-M/8}$ to solve additional equations at finitely many receivers. Here we drop those additional equations and remove the inserted error completely. We ask if a suitable choice of the controls and walls could give two equal complete patterns.

**Result.** Use the array (9) of that construction with $J=2$, the same bounds on the controls, and
$$
 M=\lfloor c_*\sqrt R\rfloor
$$
for a sufficiently small fixed $c_*>0$ depending on the two directions. Use the two circular targets without any perturbation. The waves incident on the central component in the smaller configuration, including all returns from the array, will be called $p_1,p_{20}$, for incidences $d_1,d_2$ respectively. Write $p_j^0$ for the circular targets defined below. Suppose on a sufficiently large fixed disk $\overline B_L$ these actual inputs satisfy
$$
 \max_{j=1,20}\|p_j-p_j^0\|_\infty\le (C_0/M)^M .                    \tag{1}
$$
If $F(\cdot,d_1)=0$, then for all sufficiently large $R$,
$$
 \|F(\cdot,d_2)\|_{L^2(S^1)}
       \ \ge\ \exp(-2M\log M-CM).                                  \tag{2}
$$
We use normalized angular measure. There are choices satisfying (1) for some fixed $C_0$, with $F(\cdot,d_1)=0$ and
$$
 \|F(\cdot,d_2)\|_\infty
       \ \le\ \exp(-2M\log M+CM).                                  \tag{3}
$$
The central components in this construction are strictly convex, analytic and strictly nested. Both obstacles have connected exteriors. In particular the leading constant $2$ in the exponent is sharp under (1) for this array design.

The lower bound uses much less than the formula for the array. We give the exact conditions in the proof. It applies to arbitrary small changes of the walls converging in $C^2$, even without a rate of convergence. It does require (1). The upper bound uses no prescription of additional receivers.

## 1. What the common disks can do to an outgoing wave

Write $H_m=H_m^{(1)}$, $\phi_m=J_{|m|}(r)e^{im\theta}$ and $\psi_m=H_{|m|}(r)e^{im\theta}$. Take real $c_j,s_j$ with $c_j^2+s_j^2=1$ and
$$
 Z_j=c_jJ_j+s_jY_j,\qquad Z_j(a)=Z_j(b)=0,\qquad
 p_j^0=(c_j+i s_j)\phi_j,\qquad w_j^0=-i s_j\psi_j
$$
for $j=1,20$. Then $p_j^0+w_j^0=Z_j(r)e^{ij\theta}$. Let $X$ be the regular Helmholtz solutions continuous on $\overline B_L$ with the supremum norm, $L>b^2/a$ sufficiently large. Measure outgoing solutions in $Y$ by the sum of their value and radial derivative supremum norms on a fixed $r_0$ with $b<r_0<L$. Write $S_D$ for the outgoing Dirichlet correction for $D$. Thus $S_K,S_W:X\to Y$ are uniformly bounded. Put
$$
 P_d(x)=e^{id\cdot x},\quad V_d=P_d+S_A P_d,\quad T w=S_A w
 \quad\text{on }\overline B_L .
$$

For now allow any disks centered at $R\le |y|\le 2R$ with separation at least $1/16$. For radii $t_y<1$ put $\eta_y=\pi/(2\log(1/t_y))$. Assume
$$
 \|\eta\|_\infty\le \epsilon/R,\qquad
 \|\eta\|_2\le C\sqrt{M/R},                                        \tag{4}
$$
with $\epsilon$ sufficiently small. In this section $M$ is comparable to $\sqrt R$. The packing, disk expansion and convolution bounds (5)–(8) of the [annulus proof](one-annulus-quantitative-matching.md) apply with no grid requirement. In particular, with $h=1/256$, write $\|u\|_{\mathcal H}^2=\sum_y\|u_y\|_{C(\overline B_h(y))}^2$. The operator of scattering from each disk to all the others has norm at most $C(R\|\eta\|_\infty+R^{3/2}\|\eta\|_\infty^2)<1/2$. The actual local inputs $u$ for an incident wave $v$ therefore have norm at most twice the norm of its restrictions. The disk contributions are
$$
 -i\eta_y u_y(y)H_0(|x-y|)+E_y(x),\qquad
 |E_y(x)|\le C\eta_y^2(1+|x-y|)^{-1/2}\|u_y\|_{C(\overline B_h(y))}
$$
for $|x-y|\ge 2h$. Consequently
$$
 \|S_A v\|_{C(\overline B_{R/2})}
       \le C R^{-1/2}\|\eta\|_2\|u\|_{\mathcal H},
 \qquad \|T\|_{Y\to X}=O(\sqrt{M/R}) .                             \tag{5}
$$
For the latter estimate use Green representation, which bounds $|w|$ on the disk neighborhoods by $CR^{-1/2}\|w\|_Y$, and packing, which gives at most $CR^2$ disks.

For $w=\sum_m w_m\psi_m$ write $B(w)=\|(w_m)\|_{\ell^2}$. Its far field alone has norm $\sqrt{2/\pi}\,B(w)$. We need an estimate in this much weaker norm. For $\|w\|_Y\le C$ set $E=\exp(-4M\log M+CM)$, increasing $C$ as needed. We claim
$$
\begin{aligned}
 \|T w\|_X &\le C\|\eta\|_2 B(w)+E,\\
 \|(S_A w)^\infty\|_2 &\le C\epsilon B(w)+E,\\
 \|(w+S_A w)^\infty\|_\infty &\le C R^2 B(w)+E .                 \tag{6}
\end{aligned}
$$
Here and below a fixed power of $R$ multiplying $E$ can be absorbed into its constant.

First remove $|m|>4M$. For $n=|m|$ large, the fixed-radius Hankel estimate gives $|w_m|\le C n(C/n)^n$ by the trace on $r_0$. At $s\ge R/2$, the order recurrence starting from $0,1$ gives
$$
 |H_n(s)|\le C s^{-1/2}(1+2n/s)^n .
$$
The omitted sum on the disk neighborhoods is bounded by $C R^{-1/2}\sum_{n>4M} n(C/n+C/R)^n\le R^{-1/2} E$. Its direct far-field supremum is at most $E$ as well. For $n\le4M$ the sharper product bound $\prod_{l\le n}(1+2l/s)\le e^{n(n+1)/s}$ gives $|H_n(s)|\le C s^{-1/2}$. Orthogonality on circles and integration over $R/2<r<3R$ give a squared spatial norm for the retained sum at most $CR B(w)^2$. Apply the interior $L^2$ to supremum estimate on the disjoint balls $B_{2h}(y)$. Hence
$$
 \|u\|_{\mathcal H}\le C\sqrt R B(w)+E .
$$
This proves the first line of (6) by (5).

Next the map $(v_y)\mapsto\sum_y v_y e^{-i\hat x\cdot y}$ into $L^2(S^1)$ has norm at most $C\sqrt R$. For its adjoint, bound the sum of squared samples of $\int g(d)e^{id\cdot x}\,dd$ by the spatial squared norm over $B_{3R}$ as above. Majorize the disk indicator by $e^9\exp(-|x|^2/R^2)$. Gaussian integration gives a kernel bounded by $C R^2\exp(-R^2|d-d'|^2/4)$ whose absolute row and column integrals are at most $CR$. This proves the bound. Applied to the leading disk contributions, it costs at most $C\sqrt R\|\eta\|_\infty\|u\|_{\mathcal H}$. The error far fields together cost at most $CR\|\eta\|_\infty^2\|u\|_{\mathcal H}$ by summing absolute values. This proves the second line. For the third line use the same absolute sum for the leading terms with one power of $\|\eta\|_\infty$, and Cauchy-Schwarz on the retained direct far field.

For incidence $d$, the outgoing center waves $w_K,w_W$ satisfy
$$
 w_D=S_D(V_d+Tw_D),\qquad D=K,W .
$$
These equations follow by adding the separate outgoing corrections and checking both boundaries. They are uniquely solvable by (5). Set $p=V_d+Tw_K$, $w=w_K-w_W$ and $v=(S_K-S_W)p$. Then
$$
 v=w-S_W T w,\qquad F(\cdot,d)=(w+S_A w)^\infty.                  \tag{7}
$$
Under (1), $w_K=S_K p$ is bounded in $Y$, hence $V_d$ is bounded in $X$ and $w_W$ is bounded too. Since $B(S_W f)\le C\|f\|_X$, equations (5)–(7) give
$$
 c B(v)-E\le\|F(\cdot,d)\|_2\le
 \|F(\cdot,d)\|_\infty\le C R^2 B(v)+E .                            \tag{8}
$$
Indeed $|B(v)-B(w)|\le o(1)B(w)+E$ and $C\epsilon$ in (6) can be made smaller than half the direct far-field factor. If the pattern vanishes identically we also have $v=0$ exactly. Rellich uniqueness gives equality of the total fields outside the larger central component and disks. The outgoing disk terms agree by Green representation on the disk boundaries, so the center waves agree as well.

## 2. A missing angular order forces a detectable second pattern

This part works for **any** array satisfying (4), provided (1) holds and the following three regular coefficients meet the indicated test. Write
$$
 f_j=p_j-p_j^0=\sum_m f_{j,m}\phi_m,\qquad N=M+1,\qquad l=N+20 .
$$
We require only
$$
 |f_{20,-N}|\ge c>0,\qquad
 |f_{1,l+1}|+|f_{1,1-l}|\le C .                                   \tag{9}
$$
More generally the last bound can be $o(M^{19})$. The two labels on $f$ are the input and the signed angular order. The proof uses the negative order $-N$ because the two orders in the first wave that see the same real wall displacement have absolute values $N+19,N+21$.

Suppose $F(\cdot,d_1)=0$. By (7) and exact equality of the center waves, the field for $K$ vanishes also on $\partial W$. Apply [continuation through the inner wall](continuation-through-the-inner-wall.md) and [Section 5 of the moving-wall argument](two-prescribed-annulus.md). They give a local analytic parametrization of the two walls by $p_1$ and one real scalar $g$ near its circular value $g_0$. Here we use only the first input. In particular the continuation estimate supplies the interior outgoing trace needed for the local uniqueness of this parametrization. With $p_1=p_1^0$ and $g$ variable the walls are circles of radii $\alpha,\beta$ tending to $a,b$, obtained by varying the radial phase. At the actual $g$ write the walls as
$$
 r=\alpha+h_\alpha(\theta),\qquad r=\beta+h_\beta(\theta),\qquad
 \|h_\alpha\|_{C^2}+\|h_\beta\|_{C^2}\le C\gamma,\qquad
 \gamma=(C_0/M)^M .
$$
This comparison at the same scalar is important. We have imposed no bound of order $\gamma$ on $|g-g_0|$.

At radius $s=\alpha,\beta$ let $q_{j,s}$ be the radial derivative of the total field for the **disk** with input $p_j^0$, after removing $e^{ij\theta}$. These are bounded and bounded away from zero by continuity and simplicity of the reference zeros. Denote by $v_j=(S_K-S_W)p_j$ the outgoing difference for the same input at both centers. Write its coefficients in $\psi_m$ as $(v_j)_m$. For $m\ne j$, $n=|m|$, put $D_n=H_n(\beta)/H_n(\alpha)$. We have
$$
\begin{aligned}
 H_n(\beta)(v_j)_m
  ={}&[J_n(\beta)-D_nJ_n(\alpha)] f_{j,m}\\
    &+q_{j,\beta}(h_\beta)_{m-j}
       -D_n q_{j,\alpha}(h_\alpha)_{m-j}
       +O\big(\gamma^2 |H_n(\beta)/H_n(r_0)|\big).                \tag{10}
\end{aligned}
$$
Here $(h_s)_t$ denotes an ordinary Fourier coefficient. Indeed at each circle the linearized outgoing wave has trace $-f_j(s,\theta)-q_{j,s}e^{ij\theta} h_s$ by differentiation of the zero boundary value. Separation of variables gives (10). The quadratic Taylor remainder is $O(\gamma^2)$ on $r_0$ by [analytic dependence of the outgoing traces](escaping-arrays-and-diffraction.md), uniformly for nearby radii. Taking its coefficient there and transporting that coefficient gives precisely the error displayed. The constant term at the displaced circles can be nonzero for $j=20$ but has order $20$ only.

Put $\lambda=\alpha/\beta$. Uniformly on the fixed range of radii,
$$
 D_n=\lambda^n(1+O(1/n)),\qquad
 J_n(s)=\frac{(s/2)^n}{n!}(1+O(1/n)),\qquad
 |H_n(s)|=\frac{(n-1)!}{\pi}(2/s)^n(1+O(1/n)).
$$
These follow from the fixed-argument [first-kind](https://dlmf.nist.gov/10.2.E2) and [second-kind](https://dlmf.nist.gov/10.8.E1) series. Thus at $n=N,N+19,N+21$ the error in (10) is bounded by $\exp(-2M\log M+CM)$.

Use (10) for $j=1$ and $m=1+l,1-l$, conjugating the second equation. Since $v_1=0$ and the graphs are real, these are two equations for $(h_\beta)_l$ and $\lambda^l(h_\alpha)_l$. As $M\to\infty$ their rows tend to
$$
 (Z_1'(b),-(a/b) Z_1'(a)),\qquad
 (Z_1'(b),-(b/a) Z_1'(a)).
$$
They are independent. Now $J_{N+19}(\beta)/J_N(\beta)=O(M^{-19})$ and the order $N+21$ gives an even smaller ratio. Equations (9)–(10) imply
$$
 |(h_\beta)_l|+\lambda^l |(h_\alpha)_l|=o(J_N(\beta)).
$$
In (10) with $j=20$, $m=-N$, the wall index is $-l$. Both wall terms are therefore $o(J_N(\beta))$ since $|D_N|\le C\lambda^l$. The regular multiplier is $(1+o(1))J_N(\beta)$ and (9) gives
$$
 B(v_{20})\ge |(v_{20})_{-N}|
       \ge c\,\frac{J_N(\beta)}{|H_N(\beta)|}
       \ge \exp(-2M\log M-CM) .                                    \tag{11}
$$
This proves (2) by (8). One factorial comes from evaluating an incident angular order on the wall and the other from radiating it back out.

## 3. Checking the three coefficients for the annulus

For clarity we recall the design from [equations (4) and (9) of the annulus proof](one-annulus-quantitative-matching.md). Write $\Pi_M$ for extraction of the regular coefficients through $|m|\le M$ and $\mathcal P_M$ for their sum in the regular basis. Use the labels $j=1,20$ with incident directions $e_1=d_1$, $e_{20}=d_2$. Take two independent complex vectors $\|z_j\|_2\le\sqrt M$. The degree $M$ trigonometric polynomials $b_j$ have coefficients
$$
 -i\sqrt{2/\pi}\,e^{-i\pi/4}(-i)^{|m|} b_{jm}
      =(\Pi_M(p_j^0-P_{e_j}))_m+z_{jm}.
$$
With the Fejér kernels $K_s$ of coefficients $(1-|m|/s)_+$, let
$$
 G=1+2(2K_{2M}+K_M)*\sum_j|b_j| .
$$
Use integer radii $R\le r<2R$ and $64R$ equally spaced angles $\theta_t$ with unit vectors $\omega_t$. At $y=r\omega_t$ take
$$
 \eta_y=\frac{\sqrt r}{64R^2}
     \left(G(\theta_t)+2\Re\sum_j b_j(\theta_t)
                             e^{-ir(1+e_j\cdot\omega_t)}\right).
$$
These strengths are positive with $\|\eta\|_\infty\le CM/R^{3/2}$ and $\|\eta\|_2\le C\sqrt{M/R}$, giving (4). The cited proof gives, uniformly in the controls,
$$
 \Pi_M(V_{e_j}+Tw_j^0-p_j^0)= z_j+\mathcal E_j(z),\qquad
 \|\mathcal E_j(z)\|_2\le \tfrac12\sqrt M .                         \tag{12}
$$

We need a **pointwise** estimate just outside the controlled orders. Uniformly for $M<|m|\le 2M$ and $\|w\|_Y\le C$,
$$
 \left| \big(S_A(P_{e_j}+w)\big)_m^{\rm reg}\right|
       \le C_d M/\sqrt R+o(1),                                     \tag{13}
$$
where the coefficient is in the regular basis at the center. Here $C_d$ can depend on the two fixed directions. To see this, the leading disk term with local values $P_{e_j}(y)$ contributes a sum with factors $H_{|m|}(r)e^{-im\theta_t}$. The matched angular term and any opposite-direction term of zero angular phase vanish exactly by degree, including the exact radial Hankel factor. For every other phase the discrete oscillatory sum estimate (11) of the cited proof costs $C_d/\sqrt R$ per Fourier coefficient. It applies up to $4M$ by the same proof since $4M=o(R)$ with fixed directions. The sum of absolute coefficients of all multiplying polynomials is $O(M)$ and $|H_{|m|}(r)|\le C/\sqrt R$.

For the repeated scattering, (8) of the cited proof gives
$\|u-P_{e_j}\|_{\mathcal H}\le C\sqrt{MR}+C\sqrt R\|w\|_Y$.
At a **single** order the cost of this change in the leading sum is at most
$$
 C R^{-1/2}\|\eta\|_2\|u-P_{e_j}\|_{\mathcal H}
       \le CM/\sqrt R+C\sqrt{M/R}\|w\|_Y .
$$
The $E_y$ terms contribute at most $C\|\eta\|_\infty\|\eta\|_2\|u\|_{\mathcal H}=O(M^{3/2}/R)$ per regular coefficient. Indeed take the Fourier coefficient on a circle in $[R/4,R/2]$ where $|J_{|m|}|$ is at least $c/\sqrt R$, using (10) of the cited proof with $2M$ in place of $M$ and $c_*$ small. This proves (13).

For the actual $w=S_K p_j$, bounded by (1), choose $c_*$ small so (13) is at most $1/2$. All plane-wave coefficients have modulus one and the targets have no orders in this range. Thus every $|f_{j,m}|$ in the range lies between $1/2$ and $3/2$, proving (9) for every choice of the controls satisfying (1).

## 4. Attaining the exponent

We set all the first $2M+1$ coefficients of each **actual** input equal to its target values. This requires correcting for the change in the returning wave as the walls move.

Here are two bounds used for that purpose. If a regular wave $u$ on $\overline B_{R/2}$ has supremum at most $B$, then
$$
 \|\Pi_M u\|_2\le C\sqrt{MR}\,B,\qquad
 \|(I-\mathcal P_M)u\|_X\le B(C/M)^M.                              \tag{14}
$$
The first assertion uses the same choice of radius as above. For the second, through $2M$ use the individual coefficient bound $C\sqrt R B$ and sum the fixed-disk Bessel series for orders greater than $M$. Beyond $2M$ take the coefficient on radius $\sqrt{2M}$. The alternating series there gives $J_n(\sqrt{2M})\ge (3/4)(\sqrt{2M}/2)^n/n!$ for $n>2M$. Thus the remaining sum is at most $CB(L/\sqrt{2M})^{2M+1}$. Fixed powers of $R$ can be absorbed by increasing $C$ in the second bound.

Fix the scalar $g=g_0$ in the first-wave construction in Section 2. For $p$ close to $p_1^0$ this gives walls $K(p),W(p)$ and a common correction $w(p)$, all analytic in $p$. For each pair of controls solve
$$
\begin{aligned}
 p_1&=p_1^0+(I-\mathcal P_M)(V_{d_1}+Tw(p_1)),\\
 p_{20}&=p_{20}^0+(I-\mathcal P_M)(V_{d_2}+T S_{K(p_1)}p_{20}).
\end{aligned}                                                       \tag{15}
$$
First solve the first equation, then the second. On $\overline B_{R/2}$ the bounds for $V_d,T$ are $C(1+\sqrt M),C\sqrt{M/R}$ by (5). By (14) these equations are contractions on fixed small balls for large $M$. Their solutions depend continuously on the controls and satisfy (1) uniformly for some $C_0$. With $w_1=w(p_1)$, $w_{20}=S_{K(p_1)}p_{20}$ we have $\|w_j-w_j^0\|_Y=O(\gamma)$.

Use the continuous map on the product of the two closed control balls given by
$$
 z_j\longmapsto -\mathcal E_j(z)-\Pi_M T(w_j-w_j^0).
$$
By (5), (12) and (14) the second term is $o(1)$, so the map takes the product into itself. At a Brouwer fixed point we have $\Pi_M(V_{e_j}+Tw_j-p_j^0)=0$. Thus (15) gives precisely the actual inputs of the smaller configuration. The first outgoing center correction works also for the larger one, proving $F(\cdot,d_1)=0$. Strict convexity and nesting follow by convergence, and all other components are disjoint disks with positive gaps.

It remains to bound the second pattern. At fixed $g_0$ the map $p_1\mapsto(h_a,h_b)$ commutes with rotations $p_1(r,\theta)\mapsto e^{-it}p_1(r,\theta+t)$ acting on the graphs by translation of the angle. This follows from local uniqueness since the scalar fixes a real component of the order-one outgoing coefficient, invariant under this action. Thus its real derivative at $p_1^0$ sends order $m$ only to graph orders $\pm(m-1)$. This selection rule also follows by averaging over $t$ against the corresponding angular character. The map to $v_{20}$ in (7) is analytic in the input pair with zero constant term at the reference pair. Its linear term has only orders $|m|\ge M-20$. Indeed the input perturbations have only orders $|m|>M$ by (15), and the graph derivative acts on the base total field at order $20$ as in (10). One may first take finite sums and then pass to the limit since the inputs extend to $B_{R/2}$.

On $r_0$ that linear term has norm $O(\gamma)$. Dividing its Fourier coefficients by $H_{|m|}(r_0)$ gives an $\ell^2$ norm bounded by $C\gamma(C/M)^M$. The quadratic and higher remainder has $Y$ norm $O(\gamma^2)$, so it too has coefficient norm at most $\exp(-2M\log M+CM)$. Equation (8) now gives (3).

The [interval calculation](check_first_omitted.py) checks the three signed orders at the reference crossing. At $M=64$ the possible wall contribution in the linearized last equation, relative to its incident term under the coefficient bounds of Section 3, is below $7.14\cdot10^{-12}$. At $M=128$ it is below $2.94\cdot10^{-17}$. These tests check the order shifts and the two-row inverse. They give no threshold in $R$ for the nonlinear theorem.

**What worked.** The small disks have a controlled effect on the far field even when the near field at the center is much larger. The first wave fixes two high angular coefficients of the real walls. They are too small to cancel the first uncontrolled negative order of the second input. Calibrating both inputs with the actual returning waves gives the matching upper bound.

**What remains.** The bound tests an explicit way of trying to obtain two identical patterns. An array that also cancels the incident coefficient at $-M-1$ need not satisfy (9). Other preparations can fail (1). The estimates do not decide uniqueness for unrestricted obstacles and two prescribed directions.

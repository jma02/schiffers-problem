# A fixed pair of lifted ends is forced even for one incident wave

Consider the planar sound-soft exterior map
$$
          f(w)=aw+b+\sum_{j=1}^N c_j/(w-p_j),\qquad ac_j\ne0,
         \qquad 0<|p_j|<1
$$
with $N\ge1$, distinct poles and regular univalence on the closed exterior. Assume a reached off-rim arc of zeros for a single fixed incident direction $d$ at $k>0$. Use the normalized curve of the field and its physical conjugate, its parameter disk, projections $\xi,\eta$ to covering disks and projected values $t,u$ as in [the one-wave innerness theorem](one-wave-inner-projections.md). Set
$$
     A(t)=f(1/t)-f(1),\qquad B(u)=\overline{f(\bar u)-f(1)},\qquad
                   \alpha=ik\bar d/2,\qquad \beta=ikd/2.
$$

**Theorem.** For every fixed lift of $t=0$, its height measure has nonzero common part with the height measure of at least one **fixed** lift of
$$
                       u=\infty,\quad u=\bar p_j,\quad\text{or}\quad u=1/p_j.
                                                                            \tag{1}
$$
More precisely its measure is absolutely continuous with respect to the countable sum of the measures in (1). For each lift of $u=\infty$ the reflected assertion holds with partners $t=0,\bar p_j,1/p_j$. The assertions apply in particular to opposite incident waves. The measures are attached to an individual proposed curve, with no choice of random direction or obstacle.

The difficulty with a single wave is that the incident exponential and its reciprocal can both have modulus one. The [two-direction proof](paired-cusps-of-a-common-zero-curve.md) used a pointwise bound that need only hold away from particular angles here. We first bound the mean growth while one projection stays in one lifted end. The transition between two comparable heights is where we need simultaneous control of both angles.

## 1. The comparison near the same end

Fix a lift of $t=0$ and let $H$ be its positive harmonic height on the parameter disk. Write $h=\log|A(t)|$ on its deep part, so $h=H+O(1)$. Work in one component $\Omega$ of $H>A_0$ for a sufficiently large constant $A_0$ with $h>1$. The minimum principle for $H$ inside Jordan curves shows $\Omega$ is simply connected. Map a disk conformally onto it and use the same symbols after composition. Near $u=0$ set $v=\log|A(u)|$. The local conjugates of $v,h$ are the arguments of $\alpha A(u),\alpha A(t)$ respectively up to additive constants. We use $\theta,\varphi$ for their signed differences from $\pi/2$ modulo $\pi$ when these differences are small.

Write
$$
 D_1=\log\frac1{1-|\xi|^2},\quad D_2=\log\frac1{1-|\eta|^2},\qquad
 E=1+P_1(\xi)+P_2(\eta)+\log(2+D_1+D_2).
$$
Here $E$ is subharmonic and the positive harmonic terms $P_i$ have integrable squared boundary densities. The compact prefix lengths, including turns at the cutoff circles, total at most $\exp(C E)$ by [the path estimate](paired-cusps-of-a-common-zero-curve.md). In particular, with $\varepsilon=10^{-8}$ and a sufficiently large fixed $C_0$, we have
$$
 \begin{array}{rl}
       v\ge C_0 E,\quad h\le v &\Longrightarrow |\theta|<\varepsilon,\\
       v\ge C_0 E,\quad v-2\le h\le v &\Longrightarrow
                             |\theta|,|\varphi|<\varepsilon .              \tag{2}
 \end{array}
$$
Indeed if the first fails for arbitrarily large $C_0$ there is a sequence with $v\to\infty$ and $|\Re(\alpha A(u))|\ge|\alpha|e^v\sin\varepsilon$. The prefix lengths are $o(e^v)$. We must have $h\to\infty$ after passage to a subsequence, or $h$ stays bounded. The first contradicts [the original reflected end theorem](one-wave-original-reflected-end.md). In the bounded case the growing sign of the reflected term at $u=0$ dominates the horizontal trace and histories. Explicitly use (6) and (11) of [the compact path proof](rational-exterior-degree-two.md) with the roles exchanged, bounded horizontal coordinate and $R=e^v$. The reflected term has relative error $O(1/R)$ plus an error with logarithm $O(\sqrt{R}+\text{prefix length})$, and the same latter bound holds for the other contributions. This prevents a zero. For the second implication both sizes are comparable, so either phase outside its strip contradicts the original reflected end theorem.

## 2. A mean bound, using the two angles in the transition

On a parameter circle of radius $\rho<1$ let $B_0$ be the harmonic extension of $C_0E$ from the circle into its interior. Thus $B_0\ge C_0 E$. Put $M=\max(h,B_0)$, $s=v-M$, and on $0<s<1$ use
$$
 \begin{aligned}
  \chi(s)&=\sin^2(\pi s), & \Phi''(s)&=10^{-6}\chi(s),\\
  r(y)&=\begin{cases}
       0 & y\le -1,\\
       \sin^2(\pi(y+1)/2)&-1<y<0,\\
       1 &y\ge0 .
       \end{cases}
 \end{aligned}
$$
Extend $\chi$ by zero outside $(0,1)$ and define $\Phi$ on the real line by the displayed second derivative with zero value and slope at zero. Thus $\Phi=0$ for $s\le0$ and is affine of positive slope for $s\ge1$. Define
$$
       F=\chi(s)\big(10^{-5}+\theta^2+r(h-B_0)\varphi^2\big)-\Phi(s).
                                                                            \tag{3}
$$
Discard the angular term where $\chi=0$ and the $\varphi$ term where $r=0$. Outside the $u=0$ chart set $F=0$, taking $C_0$ large so the positive $s$ region stays in that chart. Where $\chi>0$ we have $v\ge B_0$ and $v>h$, and $r>0$ there implies $v-h<2$. Thus every angle used in (3) is controlled by (2).

We claim
$$
                         F+M+B_0^2\quad\text{is subharmonic}.              \tag{4}
$$
Here are estimates verifying this assertion. On either side of $h=B_0$, write
$$
 a=|\nabla v|,\quad b=|\nabla h|,\quad c=|\nabla B_0|,\quad
 N=a+\sqrt r\,b+c,\quad f_0=10^{-5}+\theta^2+r\varphi^2 .
$$
In this computation $a,b$ are just real gradient lengths. We have $|\nabla s|\le N$ since $M=h$ only with $r=1$ or $M=B_0$. In $0<s<1$,
$$
 \begin{aligned}
  10^{-5}\le f_0&\le 2\cdot10^{-5},\qquad |\nabla f_0|\le10\varepsilon N,\\
  \Delta f_0&\ge 2(a^2+r b^2)-100\varepsilon N^2 .
 \end{aligned}                                                             \tag{5}
$$
Indeed $|r'|\le4\sqrt r$ and $r''\ge-10r$. The mixed term in $\Delta(r\varphi^2)$ is $4\varphi r'\nabla h\cdot\nabla\varphi-4\varphi r'\nabla B_0\cdot\nabla\varphi$, whose first term vanishes. The remaining term is bounded by $16\varepsilon\sqrt r\,bc$. For $|\nabla r|\varphi^2$ use $4\sqrt r\,(b+c)\varepsilon^2$. The negative part of the second derivative contributes at worst $-10r\varepsilon^2(b+c)^2$.

Away from the interface the Laplacian in (3) is
$$
 \Delta F=\chi\Delta f_0+2\chi'\nabla s\cdot\nabla f_0
                        +(\chi''f_0-10^{-6}\chi)|\nabla s|^2 .
$$
Use $|\chi'|\le7\sqrt\chi$ and $\chi''=2\pi^2(1-2\chi)$. For $\chi\le1/4$ the last coefficient is at least $8\cdot10^{-5}$. Completing the square absorbs the mixed term at cost at most $10^{-6}\chi N^2$. For $\chi\ge1/4$, bound the mixed term by $280\varepsilon\chi N^2$ and the negative part of the last term by $0.002\chi N^2$. Consequently
$$
            \Delta F\ge 2\chi(a^2+r b^2)-0.01\chi N^2\ge -c^2.
$$
This suffices on each side, since $\Delta(B_0^2)=2c^2$. At $h=B_0$ the coefficient of the positive interface measure $\Delta M$ in (4) is $1-\chi'f_0+\Phi'>0$ where $\chi$ is active, and $1+\Phi'$ elsewhere. This follows by the normal derivative jump, since $r$ is continuously differentiable. If $h=B_0$ identically, the computation on either side applies directly. Otherwise critical zeros of their harmonic difference are isolated and contribute no point masses, by local boundedness of the gradients. The other cutoffs are continuously differentiable with locally Lipschitz derivatives. This proves (4).

Taking means in (4) bounds $\langle (v-M)^+\rangle_\rho$ by $C+C\langle M+B_0^2\rangle_\rho$, with the positive part zero off the end. Indeed the angular contribution is bounded and the central value of $F$ is bounded below independently of $\rho$. Since $h$ is positive harmonic, $M\le h+B_0$, and $B_0=C_0E$ on the circle, we obtain
$$
                \langle h_0(u)\rangle_\rho\le C+C\langle E^2\rangle_\rho,
             \qquad h_0(u)=\log^+(1/|u|).
$$
Here and below constants for means may depend on the chosen component and center. The distance $D_1$ has bounded means since $\xi$ stays in one horoball, as in Section 2 of the paired cusp proof. The means of $P_i^2$ after composition are bounded by Jensen's inequality for their Poisson integrals. By (3) of the same proof applied at the puncture $u=0$ we have
$$
       \langle D_2\rangle_\rho\le C+C\langle h_0(u)\rangle_\rho
                    \le C'+C'\langle\log^2(2+D_1+D_2)\rangle_\rho .
$$
Since $\log^2(2+x)\le C_\delta+\delta x$ for every $\delta>0$, the means of $D_2$ are bounded as well. This also bounds the means of $h_0(u)$ and gives $\sup_\rho\langle E^2\rangle_\rho<\infty$. The latter assertion gives $E$ a harmonic majorant with absolutely continuous boundary measure on this disk, by weak compactness of the $L^2$ boundary data of the circular harmonic extensions and subharmonicity.

## 3. Passing to fixed lifts

Keep the disk onto $\Omega$. The logarithms $\log|u-j|$ at every finite omitted value $j$ are harmonic, so the means of all the end heights of $u$ are bounded by the same argument as for $h_0(u)$, up to fixed additive constants. For every lift $b$ at any puncture of $u$ let $V_b$ be its harmonic height after composition with $\eta$. For sufficiently large $A_1$ set
$$
                 v_b=(V_b-A_1)^+,\qquad S=\sum_b v_b .
$$
The positive sets are disjoint, locally finite in the disk, and $S$ agrees with the sum of the projected end heights up to a bounded error. This follows from the standard cusp charts and the finite number of punctures downstairs. The functions $v_b$ are subharmonic. Their least harmonic majorants $p_b$ satisfy $p_b\le V_b$ and
$$
                         \sum_b p_b(0)<\infty .                            \tag{6}
$$
Indeed $\langle v_b\rangle_\rho$ increases to $p_b(0)$ by harmonic replacement. Monotone convergence and the bound on $\langle S\rangle_\rho$ give (6). Hence $P=\sum_b p_b$ is harmonic and dominates $S$.

Let $B_1$ be a positive harmonic majorant of $E$ with absolutely continuous measure. For a sufficiently large constant $C$,
$$
                             H\le C(1+B_1+P) .                             \tag{7}
$$
To prove this, wherever the reverse strict inequality holds, the angle $\varphi$ at $t=0$ must be confined to $|\varphi|<1/8$. In fact $h=H+O(1)$, the log of the compact length is at most $CE$ with the original path constant, and the largest opposite pole size is at most $C'e^S$. The scattered field after subtraction of the full plane has logarithm of positive modulus bounded above by
$$
           C'(1+L+e^{h/2}+e^S+e^{(h+S)/2}),
$$
by the trace bounds and the integrated characteristic formula as in the last paragraph of Section 3 of [the degree two proof](rational-exterior-degree-two.md). This is smaller than the real exponent of one of the two planes if $|\varphi|\ge1/8$ and the constant in (7) is chosen large enough. The bounded contribution to the exponent from $Y$ on compact sets and the possible $O(e^S)$ contribution near a pole are included here.

Consider a component of the reverse strict inequality in (7), increasing $C$ also beyond $A_0$. Map a disk conformally onto this component by the minimum principle. The holomorphic logarithm of $\alpha A(t)$ has bounded imaginary part there by connectedness and the angle constraint. Its real part $h$ has bounded circular means of its square by the equality of the mean squares of centered harmonic conjugates. Thus $H$, which differs by a bounded amount, also has such bounds. The positive harmonic difference $H-C(1+B_1+P)$ is therefore represented by an absolutely continuous measure on this last disk.

We justify the boundary values used here and below. For any such conformal restriction inside the lifted $t=0$ chart, almost every radial limit of the map into the original parameter disk is **inside** that disk. Indeed the composed $\xi$ stays in one horoball, so the bounded distance means give interior radial limits almost everywhere. The original $\xi$ is inner. If the conformal map tends to the original unit circle along a radius, almost every such endpoint is an angular-limit point of $\xi$ with unimodular value. Preimages of exceptional null sets of endpoints have measure zero by pulling back Poisson integrals of indicators of arbitrarily short open covers. Lindelöf's theorem for bounded analytic functions then contradicts the interior limit along the radius. This is the same boundary argument as in Section 4 of the paired cusp proof. The interior limits lie on the boundary of the restricted domain by conformality. In the present case $H\ge C>A_0$ on the closure inside the original disk, so these limits lie in $\Omega$ and the difference has radial value zero. Its absolute continuity precludes a positive difference. This proves (7).

Finally let $\mu$ denote the original measure of $H$ and $\nu_b$ the original measure of $V_b$. Suppose a nonzero restriction $\mu'$ of $\mu$ is singular to all $\nu_b$. Let $H'$ be its Poisson integral on the original disk. On the conformal disk of each $\Omega$ we have $H\to A_0$ radially almost everywhere by the preceding boundary argument. Thus the absolutely continuous part of $H'$ there has density at most $A_0$, and its singular part is dominated by $H-A_0$ in terms of Poisson integrals. By (6)–(7) that singular part is dominated in measure by $C$ times the sum of the representing measures of the $p_b$ on this disk. If nonzero it shares a nonzero submeasure with one of them, after scaling down if necessary. Its Poisson integral, transferred to $\Omega$, is then bounded by $H'$, $H-A_0$ and $V_b$.

Extend this last positive harmonic function by zero outside $\Omega$. The extension is subharmonic since it tends to zero at every interior boundary by the $H-A_0$ bound. Its least harmonic majorant on the original disk is nonzero and bounded by both $H'$ and $V_b$. This contradicts singularity of $\mu'$ to $\nu_b$. Hence $H'\le A_0$ in every component and also elsewhere. The original $\mu'$ is singular by innerness, so this uniform bound forces $\mu'=0$.

This proves absolute continuity with respect to the sum over all lifts. The [same-end separation theorem](one-wave-inner-projections.md) discards every lift over $u=0$. Since there are countably many remaining lifts and $\mu$ is nonzero, at least one of them shares nonzero mass with it. Exchanging coordinates and reflecting punctures proves the second assertion.

**What worked.** A bounded transition interval for the difference of two logarithmic heights is enough. In this interval both angles are confined whenever both heights are large compared with the path cost. The second angular term in (3) controls the derivative of the moving cutoff there. Bounded means then allow summation of the individual majorants on one component before returning to the original parameter disk.

**Where this stops.** The possible partners in (1) still need to be excluded with a single direction or opposite directions. In particular, this theorem makes no global pointwise assertion about a lower bound for the real part of an incident exponent.

[Checks](check_paired_strip.py) test the cutoff derivatives, the transition estimates, the interface sign and the large-height asymptote.

# A one-sided radius of 9/4 for two prescribed waves in the plane

**Theorem.** Let $D$ be a nonempty bounded planar sound-soft obstacle with $C^2$ boundary and connected exterior. Suppose $D$ fits in a disk of radius $a_{\rm phys}$ with
$$
                          k a_{\rm phys}\le 9/4 .                   \tag{1}
$$
Then **any two distinct plane waves chosen in advance** at wavenumber $k$ identify $D$ against every admissible sound-soft competitor. There is no bound on the competitor's size, location or number of components. The directions may be opposite or arbitrarily close. The material of either obstacle can be disconnected.

This is a computer-assisted proof. The [interval calculation](check_one_sided_two_wave_radius.py) uses Python with python-flint (tested with version 0.9.0). The proof uses the [common-disk theorem](a-uniform-gap-at-the-seventh-disk-eigenvalue.md) only at the explicit radius $6.38<j_{3,1}$, where its eigenvalue count suffices. It does not require any estimate of that theorem's uniform margin.

## 1. What must happen at a farthest point

Translate and scale to $k=1$, with $D$ in the closed disk of radius $a=9/4$ about zero. This changes only a constant incident phase, which we normalize away. Suppose a distinct obstacle $D'$ gives the same full complex far fields for both incidences. Then the maximum radius of $\overline{D'}$ must satisfy $r\ge r_0=319/50$ by the common-disk theorem. Rotate a point attaining this maximum to $(r,0)$. For an incident angle $\phi$ in the new coordinates let
$$
 U_\phi(s,\theta)=\exp(is\cos(\theta-\phi))+w_\phi(s,\theta),\qquad
                         F_\phi=e^{-is}U_\phi
$$
be the total field of $D$ and its phase rotation in polar coordinates.

Near the farthest point the other boundary is a $C^2$ graph $s=R(\theta)$, with $R(0)=r$, $R'(0)=0$, $R''(0)\le0$. Its local exterior lies in the unbounded common exterior, since it is connected in a small chart outside $D$ and meets the outward ray. Rellich's lemma, continuation and the sound-soft condition imply that both $F_\phi$ vanish on the graph. They are smooth across it. In particular at $(r,0)$, for both angles,
$$
 F_\phi=0,\qquad -\partial_\theta F_\phi=0,\qquad
       \partial_{\theta\theta} F_\phi=\tau\,\partial_r F_\phi,
                \qquad \tau=-R''(0)\ge0 .                           \tag{2}
$$
We will exclude (2) simultaneously for two different angles. We make no division by a normal derivative.

## 2. Bounds from the given obstacle alone

For an incident linear combination $I$ of the two waves use expansions on the circle with $n\in\mathbb Z$ and $m=|n|$,
$$
 I=\sum_n p_n J_m(s)e^{in\theta},\qquad
 w=\sum_n g_n H_m^{(1)}(s)e^{in\theta}\qquad(s>a).
$$
For a single wave $p_n=i^m e^{-in\phi}$. Write $q_m=-Y_m(a)/J_m(a)$. For every real $\eta$ with $q_m+\eta>0$ for all $m$ we have
$$
 \sum_n(q_m+\eta)\left|g_n-\frac{(-i-\eta)p_n}{2(q_m+\eta)}\right|^2
       \le \frac{1+\eta^2}{4}\sum_n\frac{|p_n|^2}{q_m+\eta}.         \tag{3}
$$

Here are the details of the [modal energy estimate](../scratchpad/soft-enclosure-modes.md) with the [center retained](../scratchpad/recentered-enclosure.md). Extend $w$ by $-I$ through $D$. For an enclosing radius $b>a$ with $b<j_{0,1}$ let
$$
 A(w,z)=\int_{B_b}(\nabla w\cdot\nabla\bar z-w\bar z)
                    -\int_{\partial B_b}\partial_\nu w\,\bar z .
$$
Since $w+I$ vanishes on and inside $D$, the equation gives $A(w,w)=A(w,-I)$. Integrating the right hand side against the regular solution and using $J_m Y_m'-J_m'Y_m=2/(\pi b)$ at $b$ gives
$$
 A(w,w)=4i\sum_n g_n\overline{p_n},\qquad
                       \Im A(w,w)=-4\sum_n |g_n|^2 .
$$
For a fixed outer trace, the regular solution in the full disk minimizes the volume term at $z=w$ since the first disk eigenvalue exceeds one. Substituting its multiplier $J_m'(b)/J_m(b)$ in the real part, the Wronskian gives
$$
                   \Re A(w,w)\ge4\sum_n\frac{-Y_m(b)}{J_m(b)}|g_n|^2 .
$$
Let $b\downarrow a$. Each multiplier increases as $b$ decreases by the Wronskian, so the inequality passes to the limit by monotone convergence after subtracting the summands at a fixed larger $b$. The above expansions at $b>a$ converge with all needed derivatives. The three identities and inequalities give
$$
        \sum_n(q_m+\eta)|g_n|^2
                     \le \Re\left((i-\eta)\sum_n g_n\overline{p_n}\right).
$$
Completing the square proves (3). In particular the weighted norm of $g$ is at most twice the square root of the right side of (3).

For each choice of $\eta$ put
$$
 \begin{aligned}
 h_m(r)&=e^{-ir}i^m H_m^{(1)}(r),&
 b_m&=\frac{2-\mathbf 1_{m=0}}{q_m+\eta},&
 c_m(r)&=\tfrac12(-i-\eta)b_m h_m(r),\\
 K&=\frac{1+\eta^2}{4}\sum_{m\ge0} b_m,&
 V&=\sum_{m\ge0} b_m|h_m|^2,&
 T&=\sum_{m\ge0} b_m m^2|h_m|^2 .
 \end{aligned}                                                     \tag{4}
$$
Subsequent sums indexed by $m$ run from zero to infinity. For a single wave the right side of (3) is $K$. Write
$$
 P=\exp(ir(\cos\phi-1)),\quad
 Z=P+\sum_m c_m\cos(m\phi),\quad
 Z_\phi=-ir\sin\phi\,P-\sum_m m c_m\sin(m\phi).                       \tag{5}
$$
The center values of $F_\phi,-\partial_\theta F_\phi,\partial_{\theta\theta}F_\phi,\partial_r F_\phi$ from (3), including the incident term, are $Z,Z_\phi,Z_{\phi\phi},Z_r$ respectively. The subscripts on $Z$ denote differentiating the explicit expression (5). We do not assume any symmetry of $D$.

The linear functionals of the centered coefficients for value and negative angular derivative are orthogonal in the dual of the weighted space (3), since opposite indices have equal weight. Their squared norms are $V,T$. Thus the first two conditions of (2) require
$$
          L=K-\frac{|Z|^2}{V}-\frac{|Z_\phi|^2}{T}\ge0 .            \tag{6}
$$
The part of the centered coefficients orthogonal to these two constraints has squared norm at most $L$. Define
$$
 \begin{aligned}
 A_2&=\sum_m b_m m^4|h_m|^2-T^2/V,\\
 M&=\frac1V\sum_m b_m h'_m\bar h_m,\qquad
 A_r=\sum_m b_m|h'_m|^2-V|M|^2 .
 \end{aligned}
$$
The second angular derivative and radial derivative functionals are orthogonal to the first angular derivative by parity. Their projections on the value functional are $-T/V$ and $M$ times that functional. Hence under the first two constraints
$$
 \begin{aligned}
  |\partial_{\theta\theta}F_\phi-(Z_{\phi\phi}+TZ/V)|&\le\sqrt{L A_2},\\
               |\partial_r F_\phi-(Z_r-MZ)|&\le\sqrt{L A_r}.        \tag{7}
 \end{aligned}
$$
In particular, if
$$
 \Im[\bar P(Z_{\phi\phi}+TZ/V)]>\sqrt{L A_2},\qquad
          \Im[\bar P(Z_r-MZ)]<-\sqrt{L A_r},                       \tag{8}
$$
the last condition in (2) fails because $\tau\ge0$.

## 3. Excluding a common farthest point

From the uncentered bound following (3), the first two equations of (2) imply
$$
                     1\le 2\sqrt{KV},\qquad
              r|\sin\phi|\le 2\sqrt{KT}.                           \tag{9}
$$
The sums $V,T$ decrease with $r$ by [Nicholson's integral](https://dlmf.nist.gov/10.9.E30). The checks below give $4KV<1$ at $r=42$ for $\eta=18$ and $4KT<5.3^2$ at $r=r_0$ for $\eta=10$. Thus $r_0\le r<42$. Each angle is within $7/r$ of either zero or $\pi$ modulo $2\pi$, since $r_0\sin(7/r_0)>5.3$ and $r\sin(7/r)$ increases. For $r\ge14$ the angle bound improves to $6/r$ by $14\sin(6/14)>5.3$.

For individual angles the following are the finite interval tests. The angular variable $x$ is a nonnegative distance from the indicated axis. The tests are unchanged by reflection about that axis since (5) is even about each axis, and only the modulus of its first angular derivative occurs.

| Radial range | Angle | Scaled distance $rx$ | $\eta$ | Exclusion verified on every box |
|---|---|---|---|---|
| $[r_0,42]$ | $\pi+x$ | $[0,7]$ | $16$ | $\lvert Z-P\rvert+\sqrt{KV}<1$, or $L<0$, or (8) |
| $[r_0,14]$ | $x$ | $[4,7]$ | $10$ | $\lvert Z-P\rvert+\sqrt{KV}<1$ or $L<0$ |

The first alternative prevents a zero by (3) and $|P|=1$. Thus only angles near zero remain. For $r\le14$ they satisfy $|\phi|<4/r$.

**Use the two angles together.** Write the angles as $u+v,u-v$ with $v>0$. Let $\operatorname{sinc}t=\sin(t)/t$ with value one at zero. Apply (3) to the **difference** of the two inputs divided by $2v$. The absolute value of its $n$-th regular coefficient is $m|\operatorname{sinc}(mv)|$. Therefore the right hand side of (3) becomes
$$
                      K_v=\frac{1+\eta^2}{4}
                             \sum_m b_m m^2\operatorname{sinc}^2(mv).
$$
The first angular derivative vanishes for this combination by (2). Its centered value must satisfy
$$
           \left|\frac{Z_\phi(u+v)-Z_\phi(u-v)}{2v}\right|
                             \le\sqrt{TK_v}.                        \tag{10}
$$
Multiply the expression inside the modulus by $i\exp(ir(1-\cos u\cos v))$ and take its real part. The result is
$$
 \begin{aligned}
 B(u,v)&=r\cos u\,\operatorname{sinc}v\,\cos(r\sin u\sin v)\\
       &\quad+\Re\left[-i e^{ir(1-\cos u\cos v)}
                 \sum_m m^2 c_m\cos(mu)\operatorname{sinc}(mv)\right].
 \end{aligned}                                                      \tag{11}
$$
Indeed the two rotated incident phases have opposite arguments $\mp r\sin u\sin v$. The real part combines their sines of the incident angles by $\sin(u+v)-\sin(u-v)=2\cos u\sin v$.

Use $\eta=32/5$. For $r_0\le r\le14$ the interval calculation proves
$$
           B(u,v)>\sqrt{TK_v}\quad
       \text{for } u\ge0,\ v\ge0,\ r(u+v)<4 .                       \tag{12}
$$
The expression is even in $u$, so this covers every remaining pair. The calculation includes the limiting divided difference at $v=0$.

For $r\ge14$ we have $|u|+v<6/r$, hence $|r\sin u\sin v|\le9/14$. The first term of (11) alone exceeds
$$
        14\cos(6/14)\operatorname{sinc}(6/14)\cos(9/14)>9 .
$$
But the uncentered estimate for the same difference, using the argument for (9), requires that term to be at most
$$
         2\sqrt{TK_v}\le
             \left((1+\eta^2)T(r_0)\sum_m b_m m^2\right)^{1/2}<9 .
$$
This contradiction in both radial ranges proves the theorem.

## 4. Verification of the interval bounds

Run `python check_one_sided_two_wave_radius.py` with assertions enabled. The calculations use real and complex balls at 112-bit precision. We give the details of the infinite tails, radial enclosures and box subdivision so the finite tests can be reproduced independently.

**Tails.** Set $N=16$ and $f=1-a^2/(4(N+1))$. The alternating series for $J_m$ gives, for $m\ge N$,
$$
       f\frac{(a/2)^m}{m!}\le J_m(a)\le\frac{(a/2)^m}{m!}.
$$
Also $J_1(x)>0$ for $0<x\le a$ by the first two terms. Thus $J_0$ decreases there, with $J_0(a)>0$ by direct evaluation, justifying $a<j_{0,1}$. At orders $N-1,N$, the script checks $-Y_{N-1}(a)>0$ and $Y_N(a)/Y_{N-1}(a)>(N-1)/a$. The three-term recurrence propagates $Y_{m+1}(a)/Y_m(a)\ge m/a$ since $m(m-1)\ge a^2$. In particular all $q_m$ in the tail are positive and
$$
              \frac{q_m}{q_{m+1}}\le\frac{a^2}{2m(m+1)f}.
$$
All remaining denominators are checked separately for each $\eta$.

Nicholson's integral gives monotonicity of $|H_m^{(1)}(r)|$ in the order as well as in the radius, since the integrand is proportional to $\cosh(2mt)K_0(2r\sinh t)$. The recurrence implies $|h_{m+1}|\le(2m/r+1)|h_m|$. The formula
$$
                h'_m=(m/r-i)h_m+i h_{m+1}
$$
then yields $|h'_m(r)|\le m|h_m(r_0)|$ for $m\ge N$, $r\ge r_0$. Put
$$
 B_m=\frac{2}{q_m}m^4(1+|h_m(r_0)|)^2,\qquad
 \rho=\frac{a^2}{2f}(2/r_0+1/N)^2(1+1/N)^4 .
$$
The preceding bounds give $B_{m+1}/B_m\le\rho<3/5$. The code checks $B_N/(1-\rho)<10^{-8}/30$. Every omitted sum before the outside factors in (4) and in $K_v$ is bounded by $\sum_{m\ge N} B_m$. This also bounds the omitted sums with $h'_m\bar h_m$ and $|h'_m|^2$, and with fourth powers of $m$ in the variances. For sums with $c_m$ or its derivative allow an additional factor $|-\eta-i|/2<13$. Thus adding an error of $10^{-8}$ in each real or imaginary component of each sum used in the script suffices.

**Between radial endpoints.** For each order below $N$ evaluate $h_m,h_m'$ at a midpoint $s$ as above. The differential equation is
$$
         h_m''=-(2i+1/r)h_m'+(m^2/r^2-i/r)h_m .
$$
On $[s-d,s+d]$ with left endpoint $l$, put $A=2+1/l$, $B=m^2/l^2+1/l$. If $M_1$ is the supremum of $|h_m'|$, then $\sup|h_m|\le |h_m(s)|+dM_1$. Integration of the equation gives
$$
            M_1\le\frac{|h'_m(s)|+dB|h_m(s)|}{1-dA-d^2B}.
$$
The code checks positivity of every denominator. The midpoint values are widened by $dM_1$ and $d(AM_1+B(|h_m(s)|+dM_1))$ respectively using this upper bound.

**Coverage.** The radial widths are $0.02$ on $[6.38,14]$ and $0.1$ on $[14,42]$. For each radial interval, bisect the intervals for $rx$ in the table until an exclusion holds on the whole box. When testing (8), a negative upper endpoint for $L$ already excludes the box. Otherwise use upper bounds for the two nonnegative products under the roots. For (12) subdivide the square $[0,4]^2$ of $(ru,rv)$ into four equal squares whenever necessary. Skip a square only if its lower corner has coordinate sum at least four. The recursion raises an error if any required box remains unresolved at the depth limit.

**What worked.** At 112 bits the individual tests ended with 882 boxes excluded by the value bound, 5156 by (6), and 793 by the curvature sign. The two-angle test certified 3032 boxes. A second run at 160 bits with both radial widths halved also passed. The use of (10) cancels the zeroth angular mode exactly and avoids a lower cutoff on the angle between waves.

**What did not suffice.** The value and first derivative tests allow some backward angles. The sign in (2) supplies the extra restriction there. For near-forward angles the single-wave tests leave a whole interval, so the proof needs the two-angle estimate. It gives a sufficient radius, without an optimality claim.

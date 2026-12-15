# The cost of leaving gaps around the two incoming rays

For two plane waves chosen in advance, how much of the distant disk array must be near the incoming rays? We give a sharp cost even when different parts of a ray are unavailable at different angles. For a full angular gap the answer uses the prolate spheroidal integral operator. The cost depends on **what fraction of the radial interval is missing at each angle**. Its location in the radial interval drops out.

## 1. Setting and results

Use the planar sound-soft [preparation cost theorem](sharp-cost-of-preparing-two-waves.md), assumptions (1)–(3) there. The wavenumber is 1. Both obstacles have the same distant disks and a single central component changing from $K$ to $W$ near the order 1 and 20 circular example. For centers $y$ separated by at least one and disk radii $t_y$, let
$$
 R\le |y|\le 2R,\qquad
 \eta_y=\frac{\pi}{2\log(1/t_y)},\quad
 D=\frac{2}{\sqrt3},\quad
 \mathcal E_R=\frac{D R}{M}\sum_y\eta_y^2.
$$
Take $R^\gamma\le M=o(\sqrt R)$ for fixed $\gamma>0$, $R\max_y\eta_y\to0$. Use $j=1,20$ to label the two directions by their respective target orders. Their angles $\alpha_j$ are distinct modulo $2\pi$ and may differ by $\pi$. The actual inputs $p_j$ at the smaller central component, including all returns, must agree with the two circular inputs $p_j^0$ to within $\exp(-(1-o(1))M\log M)$ on the sufficiently large fixed disk of that theorem. Write $F_j$ for the full complex far-field differences, using normalized angular measure.

For each $j$ fix a compact set $E_j\subset [1,2]\times\mathbb R$ with boundary of area zero. Write $\delta_j(y)=\arg y-\alpha_j-\pi$ reduced to $[-\pi,\pi)$ and require
$$
               (|y|/R,M\delta_j(y))\notin E_j
                     \quad\text{for every center }y .             \tag{1}
$$
In particular $E_j=[1,2]\times[-A,A]$ leaves an angle of half-width $A/M$ empty around one incoming ray. Set
$$
       \beta_j(s)=\int_1^2 \mathbf1_{E_j}(\rho,s)\,d\rho .
$$

For an interval $I$ of length $l$ and a compactly supported function $0\le\beta\le1$, use on $L^2(I)$ the integral operator and scalar
$$
 K_\beta(t,v)=\frac1{2\pi}\int_{\mathbb R}\beta(s)e^{i(v-t)s}\,ds,
 \qquad
 C(l,\beta)=\langle 1,(1-K_\beta)^{-1}1\rangle,\qquad
 C_*(l)=C(l,\beta_1)+C(l,\beta_{20}).                             \tag{2}
$$
The scalar is independent of the position of $I$ by translation. We prove invertibility below.

**Theorem.**

1. For $1\le u\le2$ impose
$$
       F_1=0,\qquad \|F_{20}\|_2\le \exp(-(2u-o(1))M\log M).       \tag{3}
$$
Then the least possible limiting cost subject to (1) is **$C_*(1+u)$**. Every such family has $\liminf\mathcal E_R\ge C_*(1+u)$. There are families of cost tending to this number with (3) even in the supremum norm, analytic strictly convex nested central walls and connected exteriors. At this cost the leading exponent $2u$ cannot be increased.
2. For $2<u\le4$, (3) requires $\liminf\mathcal E_R\ge C_*(2+u/2)$. For fixed $u>4$ it requires $\liminf\mathcal E_R>C_*(4)$. In particular exact matching of both patterns requires cost strictly greater than $C_*(4)$. These lower bounds allow arbitrary placements of the separated disks outside the excluded sets.

If both sets are empty then $C_*(l)=2l$. Every exclusion of positive area increases the cost strictly. For a full radial gap of scaled half-width $A>0$ the kernel in (2) is
$$
              \frac{\sin(A(v-t))}{\pi(v-t)} .
$$
After rescaling to $[-1,1]$ this is the prolate concentration operator with parameter $Al/2$, as in [Bonami, Kerkyacharian and Petrushev, (1.5)–(1.6)](https://arxiv.org/pdf/2108.12917#page=2). Our expression uses the inverse on the constant function, so the largest eigenvalue alone does not give the stated cost.

For example, with full radial exclusions of half-width $1/M$ for both rays, the numerical values of $C_*(2), C_*(3), C_*(4)$ are about $9.35,25.07,65.28$. They correspond respectively to the minimum for exponent 2, the minimum for exponent 4 and the strict lower threshold for exact matching. The decimals are numerical illustrations. The bounds in the theorem use (2).

## 2. The operator and the lower bound

Let $G_q(s)=\int_I q(t)e^{its}\,dt$. With inner products conjugate linear in the first entry, Plancherel gives
$$
 \langle q,(1-K_\beta)q\rangle
           =\frac1{2\pi}\int_{\mathbb R}(1-\beta(s))|G_q(s)|^2\,ds.
                                                                    \tag{4}
$$
The kernel is continuous, so the operator is compact, self-adjoint and positive with norm at most one. Equality of the norm to one would give a nonzero eigenfunction with eigenvalue one. Its entire transform would vanish outside a compact set, impossible. Therefore $\|K_\beta\|<1$. In particular
$$
             C(l,\beta)=\sup_{q\ne0}
                  \frac{|\int_I q|^2}{\langle q,(1-K_\beta)q\rangle}.
                                                                    \tag{5}
$$
The optimizer $q=(1-K_\beta)^{-1}1$ is smooth by its equation. When $\beta$ has positive integral the choice $q=1$ gives a value strictly above $l$, since the transform of 1 has only isolated zeros. The scalar depends continuously on $l>0$ and on $\beta$ in $L^1$ with $0\le\beta\le1$ and fixed compact support. Indeed rescale to a fixed interval and use convergence of the kernels in squared integral norm, then continuity of inversion. It increases strictly with $l$. For nested intervals, extension by zero preserves the quotient. Equality would make the extended optimizer a multiple of the larger optimizer. The latter is the restriction of an entire function by its integral equation, so cannot vanish on the added open interval.

Suppose both regular input differences have squared coefficient error $o(M)$ on a consecutive set of orders $I_M$ whose endpoints divided by $M$ tend to those of $I$. Use coefficients of $J_{|m|}(r)e^{im\theta}$. We claim
$$
                     \liminf\mathcal E_R\ge C_*(l).              \tag{6}
$$
We may take a subsequence of bounded cost. For $j=1,20$ use the optimizers $q_j$ from (5) for $\beta_j$, smoothly extended to a neighborhood of $I$. Write $r=|y|$, $\Theta_j(y)=r+e_j\cdot y$ with $e_j$ the direction of angle $\alpha_j$, and $\kappa=\sqrt{2/\pi}\,e^{-i\pi/4}$. Multiply (4) of the cost theorem by the conjugate of the incident coefficient $i^{|m|}e^{-im\alpha_j}$ times $\overline{q_j(m/M)}$ and sum the cancellations over $m\in I_M$. On taking real parts, just as in (8) there, we obtain
$$
\begin{aligned}
  M C_*(l)+o(M)&=\sum_y \eta_y\sum_j g_j(y),\\
  g_j(y)&=r^{-1/2}\Re\left(
        i\kappa e^{i\Theta_j(y)}
        \sum_{m\in I_M}\overline{q_j(m/M)}e^{-im\delta_j(y)}\right).
\end{aligned}                                                       \tag{7}
$$
Here $\int_I q_j=C(l,\beta_j)$ and the errors cost $o(M)$ by Cauchy–Schwarz. The fixed target contributes only $O(1)$.

We check the packing and phase estimate in (9) of the cost theorem with these weights and gaps. The trigonometric sum is bounded by $C\min(M,|\delta|^{-1})$ by summation by parts, and its derivative by $C M^2$. Thus the dyadic sector estimate there gives a contribution $O(RM/S)$ to the sum of squares outside $|\delta_j|\le S/M$. As these two sectors are disjoint for large $M$, the cross term $\sum_y |g_1g_{20}|$ is $o(RM)$ by Cauchy–Schwarz and then $S\to\infty$.

In each sector use squares of side $\sqrt M$ as in that proof. The scaled function $R[g_j]_+^2/M^2$ varies by $o_S(1)$ on each square since $|\nabla\Theta_j|=O_S(1/M)$ and $M^{3/2}/R\to0$. The local packing bound is $D(\sqrt M+1)^2$ points per square. The squares meeting a boundary in $(\rho,s)=(r/R,M\delta_j)$ have total physical area $o_S(R^2/M)$ since their scaled diameters tend uniformly to zero, the scaled boundary has area zero, and the area element is $R^2\rho\,d\rho\,ds/M$. Applying the packing bound therefore gives at most $D$ times the area integral of the positive square on the allowed region plus $o_S(RM)$.

The trigonometric sum divided by $M$ tends uniformly to $\overline{G_{q_j}(s)}$ on $|s|\le S$. For each $s\ne0$, the radial phase $R\rho(1-\cos(s/M))$ has slope tending to infinity. Its squared positive cosine averages to $1/4$ also on the allowed radial set, by approximating its indicator in $L^1$ by step functions. The excluded fraction is $\beta_j(s)$. Dominated convergence followed by $S\to\infty$ gives
$$
 \limsup\frac1{DRM}\sum_y [g_j(y)]_+^2
 \le\frac{|\kappa|^2}4\int (1-\beta_j)|G_{q_j}|^2
 =\langle q_j,(1-K_{\beta_j})q_j\rangle=C(l,\beta_j).
$$
The strengths are nonnegative. Use these positive parts in (7) and apply Cauchy–Schwarz to obtain (6).

For $1\le u\le2$ the preparation cost theorem, Sections 2–3, gives such intervals approaching $[-u,1]$ from inside in scaled order. For $2<u\le4$ [the lower bound beyond exponent four](lower-bounds-beyond-exponent-four.md), Section 3, gives intervals approaching $[-2,u/2]$. For $u>4$ it gives the interval $[-2-\epsilon,2+\epsilon]$ with some $\epsilon>0$. These statements all concern bounded-cost subsequences, sufficient for the lower bounds. Apply continuity and strict increase in (6). This also proves the assertion about increasing the leading exponent, by applying the bounds on any subsequence with such an increase.

## 3. Inverting the angular restriction for two directions

For the construction fix $1\le u\le2$. Take
$$
   N=\left\lfloor M\min(u,2-1/\sqrt{\log M})\right\rfloor,\quad
   I_j=\{j+q:-N\le q\le M\},\qquad I=[-u,1].
$$
Here $I_j$ are integer sets, and $l=1+u$. For $u=1$ these sets are shifted by the fixed target orders. The first-pattern and second-pattern arguments below allow these shifts.

We first use fixed smooth cutoffs. For $i=1,20$ choose smooth $0\le h_i(\rho,s)\le1$, compactly supported, equal to 1 on $E_i$ and with support in a small neighborhood. We can and do choose finite sums of products of smooth one-variable functions. Indeed cover $E_i$ by finitely many open rectangles each with slightly larger closure still in the desired neighborhood. On each take a product $h$ of bump functions equal to 1 on the smaller rectangle. Use $1-\prod(1-h)$ and expand. For the radial weight use the smooth $W_0\ge0$ of integral 1 supported in $(1,2)$ from the cost theorem. Put
$$
 \begin{aligned}
   \chi_M(\rho,\theta)&=1-\sum_{i=1,20} h_i(\rho,M(\theta-\theta_i)),\qquad
                    \theta_i=\alpha_i+\pi,\\
   \widetilde\beta_i(s)&=\int_1^2 W_0(\rho)h_i(\rho,s)\,d\rho,\\
   a_M(\theta)&=\int_1^2 W_0(\rho)\chi_M(\rho,\theta)\,d\rho
            =1-\sum_i\widetilde\beta_i(M(\theta-\theta_i)).
 \end{aligned}                                                      \tag{8}
$$
Take angular differences modulo $2\pi$ near zero. The two angular supports are disjoint for large $M$, so $0\le\chi_M\le1$. Use normalized angular measure. On the trigonometric polynomials of frequencies $I_j$, let $L_{j,M}$ be multiplication by $a_M$ followed by orthogonal projection back to those frequencies.

We need two facts. The inverses of $L_{j,M}$ are bounded uniformly in $M$ for these fixed cutoffs. Also, for the polynomial $b$ with coefficients $b_m=e^{-im\theta_j}$ on $I_j$,
$$
            \frac{\langle b,L_{j,M}^{-1}b\rangle}{M}
                    \longrightarrow C(l,\widetilde\beta_j).       \tag{9}
$$
The other excluded sector does not contribute in (9), even for opposite directions.

For the inverse bound, fix $j$. Choose $S$ containing both supports in $[-S,S]$. Define
$$
   (T_i f)(s)=\sqrt{\frac{\widetilde\beta_i(s)}{2\pi M}}\,
                              f(\theta_i+s/M),\qquad
   T f=(T_1 f,T_{20} f)
$$
with range in two copies of $L^2([-S,S],ds)$. Then $L_{j,M}=1-T^*T$. The $(i,k)$ kernel of $TT^*$ is
$$
  \frac{\sqrt{\widetilde\beta_i(s)\widetilde\beta_k(t)}}{2\pi M}
     \sum_{m\in I_j} e^{im(\theta_i-\theta_k+(s-t)/M)} .
$$
For $i\ne k$ the sum is uniformly bounded by the geometric sum formula. On the diagonal the sum divided by $M$ converges uniformly to $\int_I e^{iv(s-t)}dv$. Thus $TT^*$ converges in operator norm by squared integral convergence. Its limit is block diagonal with blocks $U_i U_i^*$, where
$$
      U_i q(s)=\sqrt{\widetilde\beta_i(s)/(2\pi)}\,G_q(s).
$$
Since $U_i^* U_i=K_{\widetilde\beta_i}$ on $I$, the limiting norm is strictly less than one by (4). This gives the inverse bound.

Let $q=(1-K_{\widetilde\beta_j})^{-1}1$ on $I$ with smooth extension given by the integral equation. The polynomial $d$ with coefficients $d_m=e^{-im\theta_j}q(m/M)$ satisfies
$$
          \|L_{j,M}d-b\|_2=o(\sqrt M),\qquad
          \|L_{j,M}^{-1}b-d\|_2=o(\sqrt M).
                                                                    \tag{10}
$$
Indeed after removing $e^{-im\theta_j}$ the contribution of the $j$th excluded sector to coefficient $m$ is
$$
       M^{-1}\sum_{n\in I_j}K_{\widetilde\beta_j}(m/M,n/M)q(n/M),
$$
which converges uniformly to the corresponding integral. At the other sector $d$ is uniformly bounded by summation by parts, and integrating over an interval of width $O(1/M)$ gives $O(1/M)$ per coefficient. This proves the first estimate, and the inverse bound gives the second. Taking the inner product with $b$ proves (9). The proof also shows that $d$ is uniformly bounded off every fixed neighborhood of $\theta_j$.

## 4. Attaining the cost with actual sound-soft disks

Use the construction in [the proof through exponent four](sharp-tradeoff-for-the-second-pattern.md), Sections 2–4. We give the changes to the array design and the estimates needed to keep its fixed point. For controls $\|z_j\|_2\le\sqrt M$ supported on $I_j$ use the polynomials $b_j$ given by
$$
        -i\kappa(-i)^{|m|} b_{jm}=(p_j^0-P_j)_m+z_{jm}
                                     \qquad (m\in I_j),
$$
where $P_j$ is the physical plane wave. Set $\widetilde b_j=L_{j,M}^{-1}b_j$. These polynomials satisfy
$$
      \|\widetilde b_j\|_2=O(\sqrt M),\quad
      \|\widetilde b_j\|_\infty=O(M),\quad
      \|\widetilde b_j'\|_2=O(M^{3/2})
$$
by the inverse bound and the frequency range.

Use the unit triangular lattice. With $P$ a nonnegative real even trigonometric polynomial of first coefficient 1 as in Section 4 of the cost theorem, write $T(z,\theta)=|z|P(\theta-\arg z)$ and $T(0,\theta)=0$. Choose
$$
 \eta_y=\frac{W_0(r/R)\chi_M(r/R,\arg y)}{2\pi D R\sqrt r}
       \left(1+\sum_{j=1,20} T(\widetilde b_j(\arg y),\Theta_j(y))\right).
                                                                    \tag{11}
$$
Omit sites with zero prefactor. All other radii are strictly positive and vary continuously with the controls. Condition (1) holds by (8). The norm estimates of the cost theorem give $\|\eta\|_2=O(\sqrt{M/R})$ and $\|\eta\|_\infty=O(M/R^{3/2})$.

Write $S_A$ for scattering from the disk array alone, and $\Pi_{I_j}$ for regular coefficient extraction. For bounded outgoing central waves $w_j$ in the fixed Cauchy norm, we have uniformly on the control balls
$$
         \Pi_{I_j}\big(P_j+S_A(P_j+w_j)-p_j^0\big)
                                  =z_j+o(\sqrt M).               \tag{12}
$$
To verify it, use (4) and the oscillatory sum (14) of the preparation cost theorem. Expand (8) in its fixed finite sum of radial and angular products. The extra radial factors are smooth and the angular factors are bounded with derivatives $O(M)$. Thus multiplying the angular amplitudes in that proof by these factors preserves the required $O(\sqrt M)$ norm and $O(M^{3/2})$ derivative norm, even including $e^{-im\theta}$, $m\in I_j$. The only surviving modulation is again the coefficient at $-1$ for the same incidence. After radial averaging its angular function is $a_M\widetilde b_j$. Projecting to $I_j$ gives exactly $b_j$ by definition, proving (12).

For clarity, (12) is the estimate used in place of (11) in the proof through exponent four. Its other array bounds use only separation, the two strength bounds and the coefficient matrix estimates, all unchanged. The contraction for the high input orders, the finite solve with frozen remainders, and the Brouwer map of (13) and the text following it there therefore apply verbatim for $1<u\le2$. For $u=1$ set $N=M$ in the same proof. The solve for $M<q\le N$ is empty, (6) there still holds, and the low solve and tail estimates are unchanged. This gives physical configurations satisfying (3) in the supremum norm with $\|z_j\|_2=o(\sqrt M)$. In particular the two central walls stay analytic and strictly convex, and both exteriors are connected.

It remains to check the cost at those controls. The same square expansion as for (16) of the cost theorem gives
$$
 \mathcal E_R=
    \frac{\langle P^2\rangle}{2\pi M}
      \sum_j\int_1^2 W_0^2(\rho)
        \int_0^{2\pi}\chi_M^2(\rho,\theta)|\widetilde b_j(\theta)|^2
                         \frac{d\theta}{2\pi}\,d\rho +o(1),        \tag{13}
$$
where $\langle P^2\rangle$ is the normalized angular average. Indeed the new squared cutoff still has a fixed finite product expansion with the same derivative bounds. The amplitudes $|\widetilde b_j|^2 e^{-in\arg\widetilde b_j}/M$ have the required norms since their derivatives are bounded in modulus by $C_n|\widetilde b_j||\widetilde b_j'|/M$. For the cross term, $b_{jm}=(i\kappa)^{-1}e^{-im\theta_j}$ up to a vector of norm $o(\sqrt M)$, by the coefficient of $P_j$. By (10), $\widetilde b_j$ is therefore $(i\kappa)^{-1}d$ up to a polynomial of norm $o(\sqrt M)$ and derivative norm $o(M^{3/2})$. The sampling inequality (13) of the cost theorem handles these errors. For the two main polynomials use disjoint fixed neighborhoods of their respective angles, bounding each polynomial outside its own neighborhood as after (10). By Cauchy–Schwarz the cross term is then $o(1)$ in cost. The added 1 in (11) and its cross terms are likewise negligible.

As $W_0^2\chi_M^2\le\|W_0\|_\infty W_0\chi_M$, each double integral in (13) is bounded by $\|W_0\|_\infty\langle b_j,L_{j,M}^{-1}b_j\rangle$. By (9) and $|\kappa|^2=2/\pi$ this gives
$$
   \limsup\mathcal E_R\le
        \frac{\langle P^2\rangle\|W_0\|_\infty}{4}
                    \sum_j C(l,\widetilde\beta_j).                \tag{14}
$$
Choose successive fixed smooth cutoffs with $\|W_0\|_\infty\to1$, $\int W_0=1$, $h_j\to\mathbf1_{E_j}$ in $L^1$ with supports in a fixed compact region and $\langle P^2\rangle\to4$ as in the cost theorem. Then $\widetilde\beta_j\to\beta_j$ in $L^1$. By continuity the right side of (14) tends to $C_*(l)$. Take increasing thresholds in $R$ for the successive choices so that the upper bound, exponents, graph convergence and strength bounds hold with losses at most $1/n$ for choice $n$, as in the earlier construction. This yields limiting cost $C_*(l)$ by (6) and proves the theorem.

## 5. A full angular gap

For one ray with $\beta=\mathbf1_{[-A,A]}$, (2) has the asymptotic
$$
               C(l,\mathbf1_{[-A,A]})\sim\frac{e^{lA}}{2A}
                          \qquad (A\to\infty,\ l>0\text{ fixed}).  \tag{15}
$$
This is an asymptotic for the limiting cost. The limit in the array theorem is taken at each fixed $A$ first. In particular a family of bounded cost satisfying the preparation estimate cannot leave an empty angular half-width $A_M/M$ with $A_M\to\infty$ around either incoming ray, even without requiring equality of the first pattern. Indeed use (6) on the intervals inside $[-1,1]$ supplied by preparation, for each fixed $A$ in turn.

Here is a proof of (15) by one-variable complex integration. Use $I=[-l/2,l/2]$ and set $B=lA/2$. In (5) we may use even $q$ only, since replacing it by its even part preserves the numerator and does not increase the denominator. With $G=G_q$ define
$$
 H(t)=G(A\sqrt{1+t^2}),\qquad w(t)=\frac{|t|}{\sqrt{1+t^2}},
 \qquad \|H\|_w^2=\int_{\mathbb R}|H(t)|^2w(t)\frac{dt}{2\pi}.
$$
Evenness makes $H$ entire. Its growth is bounded by $\|q\|_1 e^{B|\Im t|}$ since $|\Im\sqrt{1+t^2}|\le|\Im t|$ by squaring. The numerator in (5) is $|H(i)|^2$ and the denominator is $A\|H\|_w^2$ by a change of variables outside the gap.

In the upper half-plane put
$$
      h(z)=\frac{\sqrt z}{\sqrt{z+i}},\qquad
      f(z)=e^{iBz}h(z)H(z).
$$
Use principal roots there. Then $|h|\le1$, $h(i)=1/\sqrt2$, $|h(t)|^2=w(t)$ on the real line, and $f$ is bounded with square integrable boundary values. Cauchy's formula gives
$$
 \frac{e^{-B}}{\sqrt2} H(i)=
      \int_{\mathbb R} H(t)\frac{e^{iBt}h(t)}{i(t-i)}
                   \frac{dt}{2\pi}.
$$
Indeed multiply $f(z)$ by $iL/(z+iL)$, close the contour in the upper half-plane, and let $L\to\infty$ by Cauchy–Schwarz. The continuous boundary value at zero presents no singularity.

Write $k_B(t)=e^{iBt}h(t)/(i(t-i))$. Since $H$ is even, replace $k_B$ by $(k_B(t)+k_B(-t))/2$ in this integral. We have
$$
            \int_{\mathbb R}\frac{|k_B(t)|^2}{w(t)}
                  \frac{dt}{2\pi}=\frac12 .
$$
The cross integral with $k_B(-t)$ tends to zero by the Riemann–Lebesgue lemma, since its integrand has phase $2Bt$ and absolute value $1/(1+t^2)$ before the constant factor. Thus the squared norm of the even part with reciprocal weight is $1/4+o(1)$. Weighted Cauchy–Schwarz proves
$$
                  |H(i)|^2\le (1/2+o(1))e^{2B}\|H\|_w^2 .         \tag{16}
$$

For the reverse bound take any fixed
$$
             g(t)=\int_0^T a(v)e^{itv}\,dv,\qquad
                        a\in C_c^\infty((0,T)).
$$
For $B>T$ put $H(t)=e^{-iBt}g(t)+e^{iBt}g(-t)$. This even entire function gives an admissible
$$
                    G(s)=H(\sqrt{(s/A)^2-1}).
$$
To see this directly, repeated integration by parts gives
$$
       |H(z)|\le C_n(1+|z|)^{-n}e^{B|\Im z|}
$$
for each $n$ (constants here may depend on $B,T$). The imaginary part of the square root in $G$ has magnitude at most $|\Im s|/A+1$ and its modulus grows like $|s|/A$ at infinity. Hence $G$ is entire and bounded by $C'_n(1+|s|)^{-n}e^{l|\Im s|/2}$. Inverting its Fourier transform and shifting the contour downward for frequency $>l/2$ and upward for frequency $<-l/2$ gives a square integrable $q$ supported in $I$, as required.

Now $e^{-B}H(i)\to g(i)$ and $\|H\|_w^2\to 2\|g\|_w^2$, the latter again by the Riemann–Lebesgue lemma. We can make $|g(i)|^2/\|g\|_w^2$ arbitrarily close to 1. Indeed for $0<\epsilon<1$ consider
$$
       g_\epsilon(z)=
                  (\epsilon-iz)^{-1/2}(1-iz)^{-1/2}.
$$
This is the transform of the convolution on $(0,\infty)$ of $e^{-\epsilon v}/\sqrt{\pi v}$ and $e^{-v}/\sqrt{\pi v}$ by the Gaussian integral. The convolution is bounded by $e^{-\epsilon v}$ since $\int_0^v (r(v-r))^{-1/2}dr=\pi$. Approximate it in $L^2(0,\infty)$ by the displayed smooth compactly supported amplitudes, allowing $T$ to grow. By Plancherel and $w\le1$ this approximates $g_\epsilon$ in weighted norm, and at $i$ by Cauchy–Schwarz against $e^{-v}$. As $\epsilon\downarrow0$,
$$
     |g_\epsilon(i)|^2\to\frac12,\qquad
     \|g_\epsilon\|_w^2=
       \int_{\mathbb R}\frac{|t|}{\sqrt{\epsilon^2+t^2}(1+t^2)}
                      \frac{dt}{2\pi}\longrightarrow\frac12 .
$$
Taking the limit in $B$ for each fixed test function before these approximations proves the matching lower bound in (16) for the supremum. Division by $A$ proves (15).

**What worked and what remains.** A different weight for each angular coefficient gives the inverse operator in the lower bound. Inverting the actual projected multiplication by the available angular fraction implements the same weights using positive disk strengths. The two incident rays separate in this inverse even when they are opposite. The estimates for fixed gaps need not be uniform as the gaps grow. In particular (15) alone gives no simultaneous rate for growing gaps and growing costs. The argument also leaves open exact equality above the cost threshold and for obstacles outside this construction.

The [numerical checks](check_prolate_cost.py) compare the integral equation with the two-direction matrices and test the leading constant in (15).

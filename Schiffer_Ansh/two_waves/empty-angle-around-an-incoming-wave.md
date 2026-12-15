# Empty angles around the incoming waves

This is a geometric obstruction to an exact counterexample built by sending common auxiliary obstacles far away from the [two circular inputs of orders 1 and 20](two-prescribed-annulus.md). It permits the total strength of the auxiliary array to grow. In the small disk application there is **no bound assumed on the normalized sum of squared strengths**, and $M$ can be comparable to $\sqrt R$. The proof uses an angular polynomial applied to the exact outgoing kernel.

## 1. Result for the two full patterns

Work at $k=1$ in the plane with distinct directions $d_1,d_2$, possibly opposite. Use labels $e_1=d_1$, $e_{20}=d_2$ and the reference inputs $p_1^0,p_{20}^0$ and radii $a,b$ in [the cost theorem](sharp-cost-of-preparing-two-waves.md). Compare $A\cup K$ and $A\cup W$, with $K,W$ approaching the circles of radii $a,b$ in $C^2$ as radial graphs. Take $R\to\infty$ and
$$
                 R^\gamma\le M\le C_0\sqrt R,\quad \gamma>0 .
$$
Suppose the common part $A$ is a finite collection of disks with centers $y$ at mutual distances at least one in $R\le |y|\le 2R$. Their radii $t_y$ satisfy
$$
 \eta_y=\frac{\pi}{2\log(1/t_y)},\qquad 0<t_y<1,\qquad
                            R\max_y\eta_y\le c_0                  \tag{1}
$$
for a sufficiently small absolute $c_0$. Let $p_j$ be the actual regular field incident on the center in the smaller configuration, including returns from the array. On the sufficiently large fixed disk of the circular comparison assume
$$
       \max_j\|p_j-p_j^0\|_{C(\overline B_L)}
                    \le\exp(-(1-o(1))M\log M).                    \tag{2}
$$
Measure angles in radians. Define the half-width of the empty sector about the incoming ray $-e_j$ by
$$
        \Delta_j=\min\left(1,\ \min_{y}\angle(y,-e_j)\right).
$$
For an empty array put $\Delta_j=1$.

**Theorem.** If both full complex far-field patterns agree, there is a constant $\epsilon_0>0$ such that for $j=1,20$ and all sufficiently large $R$,
$$
       \frac R M\sum_y\eta_y^2\ \ge\
                       c\exp((4+\epsilon_0) M\Delta_j).          \tag{3}
$$
In particular
$$
         \limsup_{R\to\infty}
             \frac{M \max(\Delta_1,\Delta_{20})}{\log(R/M)}
                    \le\frac1{4+\epsilon_0}<\frac14 .             \tag{4}
$$
A sector violating the bound at either incidence suffices. The strengths may vary freely up to (1), and the angular arrangement is arbitrary. For preparation (2) alone the same proof gives (3) with any fixed exponent less than 2 in place of $4+\epsilon_0$.

For more general common obstacles we give a version in terms of the total variation of the outgoing source measure in Section 4. Neither assertion excludes arrays extending all the way to both incoming rays. We do not assert that the constant in (4) is optimal.

## 2. A polynomial and an outgoing point source

Let $n\to\infty$, $n\le C_1\sqrt{r_*}$ with $r_*\to\infty$. For any $0\le\delta\le1$ and fixed $0<\sigma<1$ we construct a real even trigonometric polynomial
$$
       P(\theta)=\sum_{m=-n}^n p_m e^{-im\theta},\qquad
       P(0)=1,\qquad \max |p_m|\le C_\sigma/n .
$$
Write $H_m=H_m^{(1)}$ for the Hankel function. The needed estimate, uniformly for $r\ge r_*$ and $\delta\le|\theta|\le\pi$, is
$$
 \left|\sum_{m=-n}^n p_m i^{|m|}H_{|m|}(r)e^{-im\theta}\right|
       \le \frac{C_{\sigma,C_1}}{\sqrt r}
             \frac{e^{-(1-\sigma)n\delta}}{(1+n|\theta|)^2}.     \tag{5}
$$
It is important that the geometric exponential survives multiplication by the radial factors. A uniform additive error in each radial factor could be much larger than the right side.

Choose $0<\eta<1/4$ so $(1-\eta)^2>1-\sigma$. Set $l=\lfloor\eta n\rfloor$, $q=n-l$, $\delta'=(1-\eta)\delta$ and let
$$
  P(z)=
    \left(\frac{\sin((l+1)z/2)}{(l+1)\sin(z/2)}\right)^2
    \frac{T_{2q}(\cos(z/2)/\cos(\delta'/2))}
         {T_{2q}(1/\cos(\delta'/2))},                            \tag{6}
$$
where $T_m(\cos t)=\cos(mt)$. The first factor has degree $l$ and normalized integral $1/(l+1)$. The second has degree $q$ since $T_{2q}$ is even, and on the real axis it has modulus at most one. This gives the coefficient bound, and the Laurent polynomial maximum principle gives $|P(z)|\le e^{n|\Im z|}$ everywhere. For the denominator use
$$
       T_{2q}(1/\cos(\delta'/2))
             \ge \tfrac12 e^{q\delta'} ,
$$
since $\operatorname{arcosh}(\sec x)=\int_0^x\sec t\,dt\ge x$ in the range used.

For $\delta\le|\theta|\le\pi$ and $|h|\le c_\eta|\theta|$, with $c_\eta>0$ sufficiently small,
$$
        |P(\theta+h)|\le C_\eta (1+n|\theta|)^{-2}
                          e^{-q\delta'+C_\eta n|h|}.              \tag{7}
$$
For the first factor use the sine quotient when $n|\theta|\ge1$ and its trigonometric polynomial bound otherwise. For the second take the inverse cosine of $\cos(z/2)/\cos(\delta'/2)$ real at $\theta\ne0$. The absolute value of its derivative on the disk is
$$
       \frac{|\sin(z/2)|}
            {2|\sin((z-\delta')/2)\sin((z+\delta')/2)|^{1/2}}
                         \le C_\eta .
$$
In fact the two sine factors in the denominator have size at least $c|\theta|$ there, with the constant allowed to depend on $\eta$. Integrating gives (7). The case $\theta=0$ needs only $P(0)=1$.

Here is a contour formula with all constants specified. Use the oriented path $\Gamma$ given by $t=u+i\operatorname{sgn}(u)\min(|u|,\pi/4)$ for $-\infty<u<\infty$. For each nonnegative integer $m$,
$$
       i^m H_m(r)=\frac{1}{\pi i}
                        \int_\Gamma e^{ir\cosh t}\cosh(mt)\,dt . \tag{8}
$$
For verification, the integral is absolutely convergent for $r>0$. The operator $r^2\partial_r^2+r\partial_r+r^2$ on the exponential equals its second $t$ derivative. Integrating by parts twice, with cancellation at the contour joints, gives Bessel's equation of order $m$. For fixed $m$, substitution $u=v/\sqrt r$ near zero gives the leading term $\sqrt{2/\pi}\,e^{-i\pi/4}e^{ir}/\sqrt r$. Indeed $t=(1+i)u$ near zero, $\cosh t=1+i u^2+O(u^4)$ and $\Im\cosh t\ge c u^2$ on the entire path. Gaussian domination gives this asymptotic, and the two fixed-order incoming and outgoing asymptotics identify the solution as $i^m H_m$. This uses fixed order only for identification. The identity is exact for every $m$.

By (8) the sum in (5) is the contour integral with $\cosh(mt)$ replaced by $(P(\theta+it)+P(\theta-it))/2$. For $|t|\le c_\eta|\theta|$ apply (7) and use
$$
        \int_{\mathbb R}e^{-c r u^2+C_\eta n|u|}\,du
                    \le C_{\eta,C_1}/\sqrt r .
$$
On the rest of the path $|u|\ge c_\eta'|\theta|$. Use the global polynomial bound and keep half the Gaussian decay. The resulting bound is $C r^{-1/2} e^{-c_\eta'' r\theta^2}$. Since $r\ge n^2/C_1^2$ and $\delta\le|\theta|$, this is bounded by the right side of (5), with a constant independent of $\delta$. The near piece obeys the same bound since $q\delta'\ge(1-\sigma)n\delta$. This proves (5).

## 3. Applying the estimate to the disk array

We first record a boundary measure estimate. Put $h=1/256$. For the actual local input $v_y$ on the disk neighborhood $\overline B_h(y)$ use the norm $\|v\|_{\mathcal H}^2=\sum_y\|v_y\|_\infty^2$. Under (1) the interaction bound in [Section 2 of the annulus construction](one-annulus-quantitative-matching.md) is
$$
             C(R\|\eta\|_\infty+R^{3/2}\|\eta\|_\infty^2)<1/2
$$
for small $c_0$. Packing bounds the number of sites by $C R^2$. The central correction is uniformly bounded in the outgoing Cauchy norm on a fixed circle beyond $b$ by (2) and continuity of the central solution map. Its restriction to the input balls has norm $O(\sqrt R)$. Inverting the interaction equation gives
$$
      \|v\|_{\mathcal H}\le CR,\qquad
      \|v-P_{e_j}\|_{\mathcal H}\le C\big(\sqrt R+R\|\eta\|_2\big).
$$
Indeed the propagation of the plane wave alone is bounded by $C(R+R^{3/2}\|\eta\|_\infty)\|\eta\|_2$ as in that proof. Consequently, writing $b_y=\eta_y\|v_y\|_\infty$,
$$
                 \|(b_y)\|_2\le C(\|\eta\|_2+R^{-1/2}).           \tag{9}
$$
This use of the interaction estimate allows $\|\eta\|_2=O(1)$, which is automatic by packing.

The field radiated by each disk is an integral of $H_0(|x-\xi|)$ against a complex measure on that disk boundary of total variation at most $C b_y$. To check this directly, use the total normal derivative on the circle multiplied by the fundamental solution constant. Green's formula for the regular incident field inside the disk gives the single layer representation of the outgoing correction. If the incident coefficient of $J_n(r)e^{im\theta}$ is $a_m$, $n=|m|$, the absolute value of the $m$th total normal derivative coefficient on the disk times its radius $t_y$ is
$$
                    \frac{2|a_m|}{\pi |H_n(t_y)|}
$$
by the Bessel Wronskian. Here $|a_m|\le C\|v_y\|_\infty n!(2/h)^n$ by taking the coefficient at $h$ and using the alternating series. Order zero costs $O(\eta_y)\|v_y\|_\infty$ by the logarithmic expansion. For $n\ge1$, $|H_n(t)|\ge c(n-1)!\,t^{-n}$ for all sufficiently small $t$ uniformly in $n$. Indeed the bound starts with $|H_1(t)|\ge c/t$ and $|H_1(t)|\ge |H_0(t)|$, and the recurrence gives $|H_{n+1}(t)|\ge(n/t)|H_n(t)|$ once the moduli are increasing. The sum over nonzero orders costs $O(t_y)\|v_y\|_\infty$, proving the claim.

In particular (9) bounds the disk radiation on $B_{R/2}$ by $C\sqrt R$ from the fixed-order Hankel estimate. Thus the actual inputs are bounded by $\exp(o(M))$ on $B_{8M}$. If both patterns agree, the central outgoing corrections agree separately, by Rellich uniqueness and the identical conormal data on the common disks. The [extension past twice the prepared order](past-twice-the-prepared-order.md) gives $\epsilon>0$ and $n=\lfloor(2+\epsilon)M\rfloor$ such that the regular coefficients of $p_j-p_j^0$ for $|m|\le n$ are uniformly $o(1)$. For preparation alone use $n=\lfloor(1-\epsilon)M\rfloor$ with any fixed small $\epsilon>0$, by (2) and extraction of the coefficients on a fixed small circle.

Use $P$ in (6) with
$$
                      \delta=\max(0,\Delta_j-2/R).
$$
If $y$ is a center and $\xi$ lies on its boundary then $\angle(y,\xi)\le2/R$ for large $R$, and $|\xi|\ge R-1$. Write $\alpha_j=\arg e_j$. Multiply regular coefficients by $p_m i^{-|m|}e^{im\alpha_j}$ and sum for $|m|\le n$. The plane wave gives exactly $P(0)=1$. The fixed circular input gives $O(1/n)$ and the remaining error is $o(1)$ by the coefficient bound on $P$. Hence the absolute value of the same test on the disk radiation is at least $1/2$ for large $R$.

By the cylindrical addition formula the source at $\xi$ contributes regular coefficients $H_{|m|}(|\xi|)e^{-im\arg \xi}$. Since $i^{-|m|}=(-1)^m i^{|m|}$ the test is exactly (5) with $\theta=\arg\xi-\alpha_j-\pi$ reduced to $[-\pi,\pi]$. Put $\theta_y=\angle(y,-e_j)$. Since $n/R\to0$ the denominator of (5) is comparable to $(1+n\theta_y)^2$ throughout the disk. Thus
$$
 \begin{aligned}
 \tfrac12
 &\le C_\sigma e^{-(1-\sigma)n\delta}
                     \sum_y\frac{b_y}{\sqrt R(1+n\theta_y)^2}\\
 &\le C_\sigma e^{-(1-\sigma)n\delta}
                \sqrt{R/n}\,(\|\eta\|_2+R^{-1/2}).               \tag{10}
 \end{aligned}
$$
Indeed each angular strip of width $1/n$ in the annulus contains $O(R^2/n)$ points by separation. Sum the fourth inverse powers over the strips and use (9). The term $R^{-1/2}$ contributes $O(n^{-1/2})$ and can be absorbed. The change from $\delta$ to $\Delta_j$ costs a uniformly bounded factor. Squaring proves (3) by choosing $\sigma>0$ sufficiently small that $2(1-\sigma)(2+\epsilon)>4+\epsilon_0$ for some $\epsilon_0>0$. The same proof gives the preparation assertion. Finally $\|\eta\|_2\le C$ and $R/M\to\infty$ give (4).

## 4. Arbitrary common sources

The point-source estimate also yields the following result with no disk assumption. Suppose the local input at incidence $e_j$ is
$$
          P_{e_j}(x)+\int_{|\xi|\ge R}
                      H_0(|x-\xi|)\,d\nu_j(\xi),\qquad
          B_j=\int |\xi|^{-1/2}\,d|\nu_j|(\xi) .
$$
For sound-soft common obstacles this applies to the corresponding conormal measures with all interactions included. Measure $\Delta_j$ using the **support** of $\nu_j$ in place of the disk centers, still truncating the angle at 1. If (2) holds and $\log(2+B_j)=o(M)$ for both inputs, exact agreement of both patterns gives for each $j$
$$
              B_j\ge c(1+M\Delta_j)^2
                              \exp((2+\epsilon_1)M\Delta_j)       \tag{11}
$$
for some $\epsilon_1>0$. Indeed the weighted variation bounds the radiation on $B_{8M}$ by $C B_j$. The same angular orders as before are available. Apply (5) directly to the measure with $\delta=\Delta_j$, using the minimum angle also in the denominator, and take $(1-\sigma)(2+\epsilon)>2+\epsilon_1$. Preparation alone gives every exponent less than 1 in (11). Equivalently, one may apply the exact-pattern estimate whenever the local input itself satisfies the growing-disk hypothesis, without any upper bound on $B_j$.

**Interpretation.** The cancellation required for a match must come sufficiently close to the incoming rays of **both** prescribed waves. In particular the disk conclusion applies at $M$ of order $\sqrt R$ without the bounded cost assumption of the earlier optimum. This is a necessary angular coverage condition. An array occupying both sectors can still pass it. The [numerical checks](check_empty_angle.py) test the contour identity and compare the exact outgoing sum with the angular polynomial on both sides of the excluded sector.

In 15 comparisons of (8) with direct Hankel values at radii $1024,4096,16384$ the largest relative discrepancy was $7.5\cdot10^{-13}$. For $r=n^2$ and $n=32,64,128$, using $\eta=0.15$ in (6), the maximum sampled modulus outside the gap after multiplying the outgoing sum by $\sqrt{\pi r/2}$ was below $0.00124$ at $n\delta=10$ and below $2.23\cdot10^{-6}$ at $n\delta=18$. In each case diffraction increased the sampled maximum over that of the polynomial alone. These samples check signs and scaling. They are not uniform bounds.

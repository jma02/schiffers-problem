# Two prescribed waves at a right or obtuse angle

Consider the planar sound-soft problem. Measure lengths in units of $1/k$, so that the equation is $(\Delta+1)u=0$. Use closed solids, with $C^2$ boundaries and connected exteriors. Write $B_r$ for the closed disk centered at the origin.

**Theorem 1.** For all sufficiently large $b$ and $0<a<b$, suppose every angular order $m\ge0$ admitting a nonzero radial solution
$$
       R''+\frac1r R'+(1-m^2/r^2)R=0,\qquad R(a)=R(b)=0           \tag{1}
$$
satisfies $m\ge0.99 b$. There is an $\epsilon>0$, depending on $a,b$, such that the following configurations are distinguished by **every** pair of prescribed incident directions with $d_1\cdot d_2\le0$:
$$
 \begin{gathered}
                 K\cup A,\qquad W\cup A,\\
 B_{a-\epsilon}\subset K\subset B_{a+\epsilon},\qquad
 B_{b-\epsilon}\subset W\subset B_{b+\epsilon},\\
 A\subset\{b-\epsilon\le |x|\le b+\epsilon\},\qquad A\cap W=\varnothing .
 \end{gathered}                                                     \tag{2}
$$
Assume the individual solids and both configurations are admissible. Common material $A$ may be empty. Its pieces can be arbitrarily close together, of arbitrary shape and number, with no lower bound on transmission. Distinguishing means that at least one full complex far field differs. Opposite directions are included. For opposite directions alone, $0.99$ can be replaced by **any fixed constant larger than $2/\pi$**, changing the threshold on $b$.

There are infinitely many annuli in Theorem 1 for which the space of real Dirichlet eigenfunctions at one has dimension exactly four. Section 5 constructs them. Hence the dimension obstruction alone does not suffice.

The main estimate counts zeros of an explicit real combination of the *two* exterior fields of a disk. Where neither incident wave directly illuminates the disk the boundary derivative can be very small. We count zeros there by applying Jensen's formula twice, subtracting the contribution from the known zeros on the illuminated sides. Where both waves illuminate the disk we need the angle assumption, including a separate check of triple zeros at a right angle.

## 1. Reduction to the normal derivative for a disk

After rotation and possibly reflection set $d_1=-(1,0)$ and $d_2=-(\cos\delta,\sin\delta)$, with $\pi/2\le\delta\le\pi$. Denote by $G_b(\theta)$ the outward radial derivative at $r=b$ of the total field for the disk with incidence $e^{-ir\cos\theta}$. Put
$$
       g_b(\theta)=\Re\{G_b(\theta)+G_b(\theta-\delta)\},\qquad
       Z_b=\#\{\theta\bmod 2\pi:g_b(\theta)=0\},                   \tag{3}
$$
counting zeros with multiplicity. We prove
$$
             \limsup_{b\to\infty}\ \sup_{\pi/2\le\delta\le\pi}
                   \frac{Z_b}{2b}\le0.987,\qquad
        \lim_{b\to\infty}\frac{Z_b|_{\delta=\pi}}{2b}=\frac2\pi .  \tag{4}
$$

Here is the implication. Fix $a,b$ with $b$ large enough by (4) that $Z_b/(2b)$ is strictly below the required angular fraction for every allowed angle. Suppose there are matches in (2) with $\epsilon\downarrow0$. Pass to a limiting angle in the allowed interval. Apply [the sign comparison, Theorem 2 and Section 3](arbitrary-material-at-a-four-dimensional-annulus.md) to the real part of the sum of the two total fields. We recall the ingredients to clarify uniformity in the directions.

* The exterior limit for the larger configuration is the corresponding disk field by [the wall argument, Section 1](when-the-layer-collapses-onto-the-wall.md). The same proof applies to converging directions. For example each plane can be rotated to a fixed direction before taking the exterior limit, since the enclosing circles are unchanged. The limiting real sum is nonzero by its incident part at infinity, even for opposite waves. The [sequential doubling estimate, Section 1](planar-doubling-along-fluid-paths.md) thus applies to the real sums for the smaller configurations. This only uses smooth convergence on compact subsets beyond a fixed enclosing circle to a nonzero solution.
* After normalization on a fixed disk in the gap, a subsequence converges in the open annulus $a<r<b$ to a nonzero real solution vanishing at both rims. This is the compactness and barrier argument of the sign comparison. At the inner rim compare with a radial supersolution increasing from zero at $a-\epsilon$ in a fixed thin collar, using the local bound on the other edge of that collar. At the outer rim the smaller configuration's field vanishes on $\partial W$ by the match. The sign comparison joins each alternating list of signs of the limiting outer derivative to an alternating list on an exterior parallel circle, and then bounds its length by $Z_b$ at the limiting angle. After the convergence and doubling inputs this comparison concerns a single sequence of real solutions and needs no fixed direction.
* By separation of variables the limiting derivative at $b$ is a nonzero real trigonometric polynomial, supported on the orders of (1). Only $m<b$ can occur by the energy identity. If the lowest possible order is $m_*$, there are at least $2m_*$ strict sign changes. Otherwise multiplying by the product of $\sin((\theta-\theta_j)/2)$ over its sign change points gives a product of constant sign and nonzero integral, contrary to orthogonality to all trigonometric polynomials of degree less than $m_*$. If there are no orders, already the nonzero solution is impossible.

Consequently $2m_*\le Z_b$, a contradiction.

## 2. Two estimates for an illuminated disk

Write $H_n=J_n+iY_n$ for the outgoing Hankel function of order $n$. At $r=b$ put $P(\theta)=e^{-ib\cos\theta}$. Separation of variables gives
$$
     G_b=-i\cos\theta\,P-\Lambda_b P,\qquad
     \Lambda_b e^{in\theta}=\lambda_n e^{in\theta},\qquad
     \lambda_n=H_{|n|}'(b)/H_{|n|}(b).                            \tag{5}
$$
We shall use, for each fixed $T>0$,
$$
        |g_b(\theta+iy)|\le C_T(1+b)^2 e^{b\sinh |y|},
                         \qquad |y|\le T,\quad b\ge1,              \tag{6}
$$
with real part in (3) continued as $(G_b(z)+\overline{G_b(\bar z)})/2$ for each summand. Also, uniformly on closed arcs avoiding $\cos\theta=0$, for each fixed integer $j\ge0$,
$$
 b^{-j} G_b^{(j)}(\theta)
   =-i(\cos\theta+|\cos\theta|)(i\sin\theta)^j P(\theta)+o(1).
                                                                    \tag{7}
$$
We give a derivation to specify the error used at the zeros.

By [Nicholson's formula](https://dlmf.nist.gov/10.9.E30),
$$
        |H_n(b)|^2=\frac8{\pi^2}\int_0^\infty
                   K_0(2b\sinh t)\cosh(2nt)\,dt .                 \tag{8}
$$
For $n\ge1$, the [derivative recurrence](https://dlmf.nist.gov/10.6.E2) and monotonicity in (8) give $|\lambda_n|\le1+n/b$. For $n=0$ boundedness also follows from the compact-order calculation below. On $0\le n\le Cb$ the sequence $\lambda_n$ has bounded total variation uniformly in $b\ge1$. Indeed its imaginary part $2/(\pi b|H_n|^2)$ by the [Wronskian](https://dlmf.nist.gov/10.5.E2) decreases. Its real part is half the logarithmic derivative of (8) in $b$. It is the average, with the normalized positive integrand, of
$$
                    \frac1{2b}\frac{u K_0'(u)}{K_0(u)},
                                  \qquad u=2b\sinh t .
$$
The function $u K_0'(u)/K_0(u)$ decreases, since its derivative by the modified Bessel equation is $u(1-K_1^2/K_0^2)<0$ by the [positive integral](https://dlmf.nist.gov/10.32.E9). Increasing $n$ multiplies the density before normalization by an increasing function of $t$, so the average decreases by the covariance inequality.

For (6) shift the Fourier integral of $P$ to imaginary height of magnitude $|y|+1/b$ in the decaying direction for each coefficient. In absolute value this bounds its $n$th term after evaluation at $\theta+iy$ by $C_T\exp(b\sinh |y|-|n|/b)$. Summing with the multiplier bound proves (6) and entire continuation.

On compact subintervals of $-1<\xi<1$, $\lambda_n$ at $\xi=n/b$ is the restriction of smooth functions tending in every fixed derivative to $i\sqrt{1-\xi^2}$. In fact substitute $u=2b\sinh t$ in (8). The quantity $b|H_n|^2$ has limit
$$
             \frac4{\pi^2}\int_0^\infty K_0(u)\cosh(\xi u)\,du
                         =\frac2{\pi\sqrt{1-\xi^2}} .
$$
For the integral, use the positive integral for $K_0$, integrate in $u$ first, then set $v=\sinh t$ in the remaining integral. In the average for the real part there is a factor $1/b$, and the other terms have bounded integrals after the substitution. Differentiation in $\xi$ is justified by $2b\operatorname{arsinh}(u/(2b))\le u$, with polynomial factors times $e^{|\xi|u}$ against $K_0$ or $u K_1$. These bounds follow also by integrating the positive integral first. This proves the claimed smooth convergence.

To verify (7), apply $\Lambda_b$ to $b^{-j}P^{(j)}=a_b P$ where $a_b\to(i\sin\theta)^j$ smoothly. Insert a smooth frequency cutoff $\chi(n/b)$ supported in $(-1,1)$ and equal to one in a neighborhood of all $\sin\theta$ on the selected arcs. For the cutoff part, with $m_b(\xi)$ the smooth cutoff multiplier just obtained, Fourier inversion gives
$$
    \frac1{2\pi}\int_{\mathbb R}\widehat m_b(t)
                a_b(\theta+t/b)P(\theta+t/b)\,dt ,
        \qquad \widehat m_b(t)=\int m_b(\xi)e^{-it\xi}\,d\xi.
$$
Divide by $P(\theta)$. Uniform integrable decay and the limit of the phase increment give $i|\cos\theta|(i\sin\theta)^j+o(1)$.

For the complementary part discard $|n|>4b$ at exponentially small cost by shifting the Fourier integral by height one. Localize the input in an angular neighborhood of the selected arcs small enough that the remaining frequencies are separated from the phase derivative there. Twice integrating by parts bounds each such local coefficient by $O(b^{-2})$. For the input away from the evaluation point, partial Fourier sums over any interval of integers in $[-4b,4b]$ are uniformly $o(1)$. Indeed sum the geometric progression first. Its denominator stays away from zero on this input, leaving two oscillatory integrals with phase $-b\cos t+mt$ for varying integers $m$ and uniformly smooth amplitudes. Exclude small intervals about the two zeros of $\cos t$, with loss bounded by their lengths. On the rest the phase derivative is monotone with slope of magnitude at least $c b$ on each piece. Remove where its magnitude is below $\sqrt b$ and integrate by parts elsewhere for $O_c(b^{-1/2})$. Now shrink the excluded intervals. Summation by parts with the bounded variation of $(1-\chi)\lambda_n$ proves the complementary estimate. This yields (7).

## 3. Zeros on the illuminated part

In proving (4) take an arbitrary sequence $b\to\infty$ along which the angles tend to $\delta\in[\pi/2,\pi]$. In this and the next section $\delta$ denotes the limit, and $g_b$ uses the actual angles. Modulo $2\pi$ the illuminated union in the limit is
$$
                   -\pi/2<\theta<\delta+\pi/2 .
$$
On this interval choose the closer of the two centers $0,\delta$, writing $t$ for the angle from that center. We show that the counting measure of real zeros divided by $b$ has limiting density $|\sin t|/\pi$ on compact subarcs, with no concentrated extra mass at the endpoints.

First avoid the finitely many points given by either tangency, either center, or the midpoint $\delta/2$. On the overlap of the two illuminated intervals let $v$ be the angle from the farther center. Then
$$
   A=\cos t>B=\cos v>0,\qquad p=|\sin t|,\quad q=|\sin v|,\qquad
                            Ap\ge Bq .                             \tag{9}
$$
Indeed $|t|\le |v|$, $|t|+|v|=\delta\ge\pi/2$, and subtracting the two double-angle sines gives (9). The inequality is strict off the midpoint for $\delta>\pi/2$.

On the angular scale $\theta+x/b$ in any fixed bounded $x$ interval, (7) gives subsequential limits of $g_b/2$, with all derivatives, of the form
$$
           A\cos(px+c)+B\cos(qx+d),                                \tag{10}
$$
where the constant phases incorporate the signs of the slopes. Outside the overlap use just the first summand, with $B=0$. This holds also with evaluation points converging to any point in our compact arcs by passing to subsequences of the phases. In particular the limits are nonzero as functions.

Between consecutive extrema of the first summand there is exactly one distinct zero of (10). This is immediate if $B=0$. In the overlap, at a zero, the squared derivative magnitude of the first term minus that of the second is
$$
                  A^2p^2-B^2q^2+B^2(q^2-p^2)\cos^2(qx+d).
$$
It is positive except possibly when $Ap=Bq$ and both cosines vanish. Thus every crossing is in the direction of the first term. In the exceptional case, if the derivative vanishes the third derivative is $(q^2-p^2)$ times the first term's derivative and has that same crossing direction. This gives a triple zero. Since $A>B$, the values at the extrema have the first term's signs. These facts give the assertion. For a right angle, $q/p$ is irrational except at a countable set of evaluation angles, as it is the absolute tangent or cotangent there. For an irrational ratio at most one common cosine zero can occur on the whole line. Consequently for almost every evaluation point every limiting function has at most $pT/\pi+4$ zeros with multiplicity on $[0,T]$, and at least $pT/\pi-2$ distinct strict crossings in $(0,T)$.

Here are details passing to counts. For fixed $T$ count zeros of $g_b$ on $[\theta,\theta+T/b]$. On each compact arc under consideration the counts are uniformly bounded for all large $b$, by subsequential convergence with derivatives, isolation of zeros of (10) and Rolle's theorem with multiplicities. Otherwise take evaluation points tending to a point of the arc and extract just such a limit. For almost every fixed $\theta$ the upper and lower limits obey the last two bounds, by the same argument and persistence of strict crossings. Integrate in $\theta$ over a closed subarc. Each zero in its interior contributes $T/b$ except within $T/b$ of the ends, where uniformly bounded counts give a total error $O_T(1/b)$. Divide by $T$, take upper and lower limits, and let $T$ grow. This proves the density assertion away from the exceptional points.

At any of the excluded points incident to an illuminated interval, take a small angular distance $\eta>0$. Within $2\eta$ choose a closed subinterval away from the exceptional points with strictly positive density. There are points there at which $|g_b|$ is bounded below by a positive constant depending only on the subinterval for large $b$. Indeed near an extremal phase of the dominant summand its amplitude exceeds the other one by a fixed amount, by (7) and the nonzero phase slope there. Jensen's formula on the disk of radius $6\eta$ about such a point, with (6), bounds the number of zeros at distance at most $\eta$ from the excluded point by $O(b\eta)+O_\eta(\log b)$ for $0<\eta<1/6$. This includes multiplicities, also if the angles vary. Thus none of these finitely many points carries limiting mass. The illuminated total divided by $b$ tends to
$$
         \frac2\pi\int_{-\pi/2}^{\delta/2}|\sin t|\,dt
                =\frac{4-2\cos(\delta/2)}{\pi}.                    \tag{11}
$$
At $\delta=\pi$ this accounts for all zeros, proving the second assertion in (4), also for angles tending to $\pi$.

## 4. Zeros on the remaining arc

Write $s=\pi-\delta\in(0,\pi/2]$ for the length of the common shadow. Set
$$
 \begin{aligned}
  F(z)&=\tfrac65 z+\tfrac9{25}z^3,\qquad
  L(t)=\log(1/F^{-1}(t))\quad(0<t<F(1)),\\
  C&=2\int_0^{\pi/2}\sinh\big(\tfrac65\sin t+\tfrac9{25}\sin(3t)\big)\,dt,
       \qquad D=\int_0^1\frac{\sin F(x)}{x}\,dx .
 \end{aligned}                                                     \tag{12}
$$
The inverse in $L$ is real on $[0,F(1)]$. Extend $L$ by zero for $t\ge F(1)$ and by $+\infty$ at zero. It is convex, since $-1/(xF'(x))$ increases on $x>0$ and is the derivative of $L$ at $F(x)$ for $0<x<1$.

Choose centers $\theta_b$ tending to the two endpoints of the common shadow from the illuminated side, with $\log |g_b(\theta_b)|\ge-o(b)$. The preceding lower bounds on fixed small subintervals give this by taking the subintervals successively closer to each endpoint and increasing $b$ sufficiently at each stage. Apply Jensen's formula separately to $g_b(\theta_b+F(z))$ on the unit disk for each center. By (6) the bound on each sum of logarithmic weights is
$$
                        b C/\pi+o(b).
$$
In fact the mean of $\sinh|\Im F(e^{it})|$ is $C/\pi$, since $\Im F(e^{it})$ is positive on the upper semicircle and symmetric about its midpoint. Zeros on the circle cause no problem by first taking smaller radii. Each real zero at distance $t$ from the center contributes at least $L(t)$ for each multiplicity, using just its real preimage. No complex injectivity of $F$ is required.

In each sum the real zeros on the illuminated side account for at least
$$
         \frac b\pi\int_0^{F(1)} \cos t\,L(t)\,dt-o(b)
                            = bD/\pi-o(b).
$$
Indeed $F(1)=1.56<\pi/2$. Moving inward this distance from a shadow endpoint stays on the nearer center's side, where Section 3 gives density $\cos t/\pi$. First truncate to compact subintervals avoiding zero distance and the exceptional points, then exhaust. Integration by parts gives the equality. For each shadow zero the two distances add up to $s+o(1)$ using the angle interval containing the shadow. Its combined weight is at least $2L(s/2)-o(1)$ by convexity. Therefore
$$
   \limsup\frac{Z_b}{2b}
       \le \frac{4-2\sin(s/2)+(C-D)/L(s/2)}{2\pi}<0.987 .          \tag{13}
$$

The last inequality is certified in [check_right_angle_count.py](check_right_angle_count.py). It uses interval arithmetic on $32768$ subintervals in each integral, with $C<3.060$ and $D>1.170$. For the latter lower sum one can use the decreasing function $\sin u/u$ on $[0,\pi]$ since $F(x)/x=6/5+9x^2/25$ is positive and increasing. In each of $1024$ equal cells of $0\le s\le\pi/2$, bound the first two terms of the numerator at the left endpoint and the last at the right, using an upper bound for the inverse from bisection. This proves (4) by subsequence compactness.

## 5. Infinitely many actual four-dimensional examples for the hypothesis

Fix a sufficiently large odd prime $P$, put $n=(P+1)/2$, $m=n-1$, and define
$$
         R_0^2=(4n^2-m^2)/3,\qquad L_0^2=\pi^2(4n^2-m^2)/P .
$$
Here $n^2-m^2=P$ and $m/R_0\to1$ as $P\to\infty$. Take $m/R_0>0.99$. For a large integer $j$ seek an annulus of center radius $jR$ and width $L$ with $(R,L)$ near $(R_0,L_0)$. The orders $jm$ and $jn$ shall have radial indices $2$ and $1$ respectively.

Conjugate a radial solution by multiplication by $\sqrt r$ and set $r=jR+Lx$, $-1/2<x<1/2$. At order $jv$ the Dirichlet operator is
$$
       -L^{-2}\partial_x^2+\frac{v^2-\tau^2/4}{(R+\tau Lx)^2},
                                  \qquad \tau=1/j .
$$
At $\tau=0$ its $q$th eigenvalue is $q^2\pi^2/L^2+v^2/R^2$. Near these parameters each fixed level depends analytically on the parameters, by solving the equation with initial value zero and initial derivative one at the left endpoint. At a Dirichlet eigenvalue the derivative of the right endpoint value in the spectral parameter is nonzero by the Wronskian identity with the differentiated solution, since the integral of the squared solution is positive. Reflection makes each level even in $\tau$.

The two indicated levels equal one at $(R_0,L_0,0)$. The Jacobian in $R,L$ is invertible since $4n^2\ne m^2$. The implicit function theorem therefore gives solutions
$$
                 R=R_0+O(j^{-2}),\qquad L=L_0+O(j^{-2}).
$$
For each radial index there is at most one nonnegative angular order by strict increase of the potential. The radial indices that can occur are uniformly bounded by the interval eigenvalue bound since the potential is bounded below by $-O(j^{-2})$. All relevant $v$ are bounded by the angular energy estimate. An additional radial index $q\ge3$ would require an integer angular order $l\ge0$ with
$$
        (l/j)^2=v_q^2+O(j^{-2}),\qquad
                    v_q^2=n^2-(q^2-1)P/3 .                       \tag{14}
$$
The estimate follows also by using the analytic even expansion uniformly on compact $v$ intervals. The right hand constant cannot be zero since $P>3$ is prime and does not divide $n$. For each positive such constant, $v_q$ is not an integer. Otherwise $P$ divides $(n-v_q)(n+v_q)$ with $0<v_q<n$. The only possibility is $n+v_q=P$, giving $v_q=m$ and $q=2$.

Choose infinitely many $j$ with all these finitely many $jv_q$ bounded away from the integers. Indeed there are unbounded positive integers $r$ with all $rv_q$ tending to zero modulo one, by taking differences in a convergent subsequence of the multiples on the finite torus, with indices increasingly far apart. Use $j=r+1$. This excludes (14), which would give $l=jv_q+O(1/j)$. Thus for this sequence the only orders are $jm,jn$, each contributing a sine and a cosine. The outer radius is $b=jR+L/2$, so the smaller order divided by $b$ tends to $m/R_0>0.99$. This proves the claim.

**What worked.** The two illuminated arcs give both an ordinary zero count and a lower bound on the part of each Jensen sum already used. The cubic in (12) makes the resulting upper bound strong enough at a right angle. The prime construction avoids accidental extra low orders. In the arithmetic checks the first trial prime $179$ gave too small an angular fraction for this particular sufficient condition. The script includes examples beginning at $269$.

**Limits of the argument.** The size of the neighborhoods in (2) and the large-radius threshold are qualitative. The theorem gives no exclusion for a general gap with low angular orders. For acute angles the derivative inequality (9) can be reversed, so the proof of the illuminated zero count does not carry over unchanged. No counterexample is asserted.

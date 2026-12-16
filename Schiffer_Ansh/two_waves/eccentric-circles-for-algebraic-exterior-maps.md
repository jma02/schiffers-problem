# One wave for images of eccentric circles under algebraic exterior maps

Let $F$ be regular and one-to-one on a neighborhood of the closed unit exterior, holomorphic there with a simple pole at infinity. Let $K,W$ be the bounded planar domains enclosed by
$$
       F(\{|w|=1\}),\qquad F(\{|w-c|=R\}),\qquad c>0,\quad R>1+c .
$$
We compare these two sound-soft obstacles themselves. Suppose $F$ is algebraic. More generally, only the continuation specified below is required. Let $0<r<1$ be the smaller root of
$$
       r+\frac1r=\frac{R^2-1-c^2}{c},\qquad a=F(-1/r).              \tag{1}
$$

**Theorem.** At every $k>0$ and every $d\in S^1$,
$$
            u_K^\infty(\cdot,d)\ne u_W^\infty(\cdot,d)
$$
if **any one** of the following holds.

* $a$ is outside the interior of the convex hull of $\overline K$. In particular this holds if **either $K$ or $W$ is convex**.
* $r^{-2}+r^2+\log(1-r^2)\ge0$. In particular it suffices that
$$
                         R^2\ge(1+c)^2+0.005063\,c .                \tag{2}
$$
* With the explicit map $P$ below, $P''(0)\ne0$ or $P'''(0)\ne0$.

There is no restriction on the degree of the algebraic function or on the orders of fractional powers in its continuation. The conclusions for one wave apply in particular to any two waves chosen in advance. The first test concerns these two images of circles and does not assert uniqueness against arbitrary competitors for a convex obstacle.

## 1. Two coefficients forced by the wave

Define
$$
 \begin{aligned}
    z(w)&=\frac{1+rw}{w+r},\qquad w(z)=\frac{1-rz}{z-r},\\
    P(z)&=F(w(z)),\qquad
       \lambda=\frac{r(1+cr)}{r+c}\in(0,1).
 \end{aligned}                                                     \tag{3}
$$
The map $z(w)$ takes the closed unit exterior to the closed unit disk, sending $-1/r$ to 0 and infinity to $r$. Thus $P$ is meromorphic and injective on a neighborhood of that disk, with just a simple pole at $r$ in the disk, $P(0)=a$, $P'(0)\ne0$. Also $a$ is exterior to $W$, since
$$
              R^2=(c+r)(c+1/r)<(c+1/r)^2 .
$$
For the reflected parameter $T(w)=c+R^2 w/(1-cw)$, direct substitution using (1) gives
$$
                         z(T(w))=\lambda z(w).                      \tag{4}
$$

We need just one continuation of $F$ from the inner side of $-1$ along a path in $0<|v|<1$ avoiding the positive real axis to a germ at $-r$ meromorphic in $(v+r)^{1/d_0}$ for some positive integer $d_0$. Algebraicity suffices. Indeed one can avoid the finitely many exceptional points of the leading coefficient and discriminant of an irreducible equation on the way. Around $-r$ a finite number of turns returns the chosen branch, and the polynomial root bound gives at most a pole in that covering parameter.

Assume agreement for one wave. We recall precisely which earlier results we use. Write $F^\#(v)=\overline{F(\bar v)}$. By [the continuation for eccentric circles](two-waves-and-eccentric-circles.md), Section 1, the same determination of the total field has two horizontal zeros
$$
   X=F(1/v)=P(z),\qquad X=F(T(1/v))=P(\lambda z),
   \qquad z=z(1/v),\qquad Y=F^\#(v).                               \tag{5}
$$
These approach $a$ at $v=-r$ along the conjugate access. The variable $z$ is a regular local parameter there. The continuation is on a fixed horizontal disk about $a$ over the lifted punctured parameter disk. Put $t=P(z)-a$, and define $h$ by $t h(t)=P(\lambda z)-a$. It is holomorphic with $h(0)=\lambda$.

The following reductions leave only the case of a simple leading pole with a late fractional term.

1. Bounded $Y$ and poles of leading order strictly greater than one in $t$, including fractional orders, are excluded by [Section 2 of the eccentric-circle proof](two-waves-and-eccentric-circles.md). If $Y$ diverges more slowly than $1/t$ in the sense $tY\to0$, the [two merging zeros estimate](subcritical-escape-of-two-zero-curves.md) applies on a radius and gives a finite limit.
2. If $Y$ has a simple pole with no fractional powers, [the one-wave result](one-wave-at-a-simple-pole.md) applies, since $t$ is a regular holomorphic change of parameter.
3. In the remaining case write $Y=(B/t)(1+\sum_{l\ge1} b_l t^{l/d_0})$, $B\ne0$, with first nonintegral relative exponent $\alpha$. The [fractional powers estimate](fractional-terms-at-a-simple-pole.md) rules out $\alpha<4$ for one wave. In particular the expansion has no fractional correction through relative order two.

We now show that a match forces
$$
                            P''(0)=P'''(0)=0.                      \tag{6}
$$
The argument uses only the first two orders once the preceding reductions are made. Set $C$ equal to the constant term in $Y$ and put
$$
      w_0=B/(Y-C)=t+O(t^3),\qquad \xi=(X-a)/w_0,\qquad
                   \kappa=k^2 B/4 .
$$
Here $w_0$ is a new local parameter on taking the $d_0$-th root. The locations in the $\xi$ coordinate have ordinary integral powers through order two,
$$
 \begin{aligned}
       \xi_1&=t/w_0=1+A w_0^2+o(w_0^2),\\
       \xi_\lambda&=t h(t)/w_0
                    =\lambda+L w_0+M w_0^2+o(w_0^2).
 \end{aligned}                                                     \tag{7}
$$
We use a nonzero solution unchanged after $d_0$ turns of $t$. Its existence and expansion follow from [Section 2 of the fractional powers proof](fractional-terms-at-a-simple-pole.md). In brief, $|\lambda|<1$ gives finite dimensionality of the span of the turns through $d_0$ circuits. The return increments are entire in $X$ of growth at most $C_1 e^{C_1\sqrt{1+|X|}}$ on a physical starting slice. The incident exponential survives in the quotient by these increments, so the turn has a fixed vector. Polynomial growth on the scaled disks then gives its Laurent expansion in $w_0^{1/d_0}$. Subtracting the constant $C$ leaves the equation $U_{Xw_0}=\kappa w_0^{-2}U$ unchanged.

Write the expansion as $w_0^{-\gamma}\sum_{l\ge0}w_0^{l/d_0}U_{l/d_0}(\xi)$ with $f=U_0\ne0$. Each profile of offset $j$ satisfies
$$
              \xi U_j''+(1+\gamma-j)U_j'+\kappa U_j=0.             \tag{8}
$$
Its holomorphic solution space at $\xi=0$ has dimension one, also when $\gamma-j$ is a negative integer. This follows from the power recurrence $s(s+\gamma-j)c_s=-\kappa c_{s-1}$, with first free term then at $s=j-\gamma$. We have $f(1)=f(\lambda)=0$, with both zeros simple by the equation. The profiles at offsets one and two are multiples of
$$
       f_1=\gamma f+\xi f',\qquad f_2=(\gamma-1)f_1-\kappa\xi f .
$$
Indeed $f_1'=-\kappa f$, $f_2'=-\kappa f_1$, so both profiles are nonzero and solve (8) at their respective offsets.

No nonintegral offset contributes to the coefficients of orders one and two of the zero identities, by (7). At order one the first zero gives $U_1(1)=0$ and hence $U_1=0$ since $f_1(1)=f'(1)\ne0$. The second zero gives $L=0$. At order two write $U_2=b f_2$. At $\rho=1,\lambda$ we have $f_2(\rho)=(\gamma-1)\rho f'(\rho)$, giving
$$
                A+b(\gamma-1)=0,\qquad
                M+b(\gamma-1)\lambda=0 .
$$
This includes $\gamma=1$ and yields $M=\lambda A$. By (7), $h(t)=\lambda+o(t^2)$, hence $h(t)=\lambda+O(t^3)$ by holomorphy. Therefore
$$
                 P(\lambda z)-a=\lambda(P(z)-a)+O(z^4).
$$
Since neither $\lambda^2$ nor $\lambda^3$ equals $\lambda$, this proves (6).

## 2. A mean value and an area bound

Consider the reciprocal of the displaced map,
$$
       G(\zeta)=\frac{P'(0)}{P(1/\zeta)-a}
                 =\zeta+\sum_{n\ge2} g_n\zeta^{-n}.                \tag{9}
$$
It is regular and one-to-one in a neighborhood of the closed unit exterior, with the usual simple pole at infinity. The missing constant and inverse first power are exactly the consequence of (6). The pole of $P$ gives $G(1/r)=0$.

The mean of $G$ on the unit circle is zero. Equivalently the average of $1/(P(e^{i\theta})-a)$ is zero. If $a$ lies outside the interior of the convex hull of $\overline K$, there is a unit complex $\eta$ such that $\Re(\eta(X-a))\ge0$ on $\partial K$, with strict inequality somewhere since this curve is not in a line. But
$$
           \Re\frac{\bar\eta}{X-a}
                         =\frac{\Re(\eta(X-a))}{|X-a|^2}
$$
then contradicts the zero average. Thus $a$ must lie in the interior of the convex hull. Since $a$ is exterior to both solids, convexity of $K$ or of the containing $W$ suffices to rule this out.

Let $\sigma>0$ be the area enclosed by $G(|\zeta|=1)$ divided by $\pi$. Integrating $\bar G\,dG/(2i)$ once around that curve and using (9) gives
$$
          \sum_{n\ge2} n |g_n|^2=1-\sigma .
$$
At $\zeta=1/r$, Cauchy–Schwarz therefore yields the necessary inequality
$$
     r^{-2}=\left|\sum_{n\ge2} g_n r^n\right|^2
       \le (1-\sigma)\big(-\log(1-r^2)-r^2\big)
        < -\log(1-r^2)-r^2 .                                       \tag{10}
$$
In particular $r^{-2}+r^2+\log(1-r^2)<0$ is necessary. The left side is strictly decreasing on $(0,1)$ and vanishes at a unique $r_*$ between $0.93133305$ and $0.93133306$. As $r_*+1/r_*-2<0.005063$, (1) shows that (2) implies $r<r_*$. This proves the theorem. Keeping $\sigma$ in (10) gives a stronger test for an individual map.

## 3. A fractional term beyond the earlier estimate

Take $c=1$, $R^2=9/2$ so $r=1/2$. Use the branch positive for the fractional power at large positive $w$ and set
$$
       F(w)=w-\frac{10^{-3}}{w+1/2}
                         +10^{-3}\left(1+\frac{1}{2w}\right)^{9/2}.
$$
On $|w|\ge0.9$ this is injective and regular. Indeed the perturbation as a function of $u=1/w$ has derivative bounded by
$$
       10^{-3}\left((1-5/9)^{-2}+\frac94(1+5/9)^{7/2}\right)<0.02
$$
on the convex disk $|u|\le 10/9$. The divided differences of the perturbation in $w$ therefore have modulus at most $0.02/0.9^2<1$. On approach to $-1/2$ from the left the pole and the fractional power have relative gap $11/2$. This remains the first nonintegral relative exponent after the regular parameter change. At that gap the count in [the fractional estimate](fractional-terms-at-a-simple-pole.md) permits six signed directions. Inequality (2) here excludes agreement for even one wave.

**What worked.** The two zero conditions force the quadratic and cubic coefficients of the same injective map to vanish. A reciprocal turns these into missing Laurent coefficients, giving a mean value obstruction and the area bound (10). The [checks](check_eccentric_coefficients.py) verify the coordinate identity, the threshold by rational bounds for the logarithm, and the example.

**What remains.** When $r$ is close to one, the area estimate alone need not contradict (10). For a nonconvex obstacle the point $a$ can be exterior and still in the convex hull. These arguments require the common exterior representation of the two walls. They do not address arbitrary pairs of obstacles.

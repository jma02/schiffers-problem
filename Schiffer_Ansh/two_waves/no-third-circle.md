# The four modes have exactly two common circles

Use $k=1$. Let $a\ge10$ and $b>a$ be the radii in
[the circular construction, Section 2](two-prescribed-annulus.md).
The first Dirichlet level of angular order 20 and the second of
order 1 are both 1 on $a<r<b$. Write $Z_m$ for any nonzero
radial solution of order $m$ vanishing at $a,b$.

**Theorem.** For $r>0$ the simultaneous equations

$$
                         Z_1(r)=Z_{20}(r)=0
$$

have exactly the solutions $a,b$. In particular even a short additional
arc of a concentric circle cannot be a common zero arc of three
linearly independent real solutions continued from this annular
eigenspace. At a radius other than $a,b$ the space vanishing on that
arc has dimension at most two, by independence of the four angular
sines and cosines on an interval.

The proof uses [an integer certificate](check_no_third_circle.py)
on a finite interval and an estimate on the remaining half-line.
All displayed terminating decimals are exact.

## Locating the crossing

Multiply a radial solution by $\sqrt r$. For $m=1,20$ write
$h_m=m^2-1/4$ and solve

$$
       y''+q_m(r)y=0,\qquad q_m(r)=1-h_m/r^2,\qquad
       y(s)=0,\quad y'(s)=1 .                                  \tag{1}
$$

Two consecutive positive zeros are more than $\pi$ apart by
integration against $y$ and the interval Poincaré inequality.
Let $b_1(s)$ be the second zero after $s$ for order 1, and
$b_{20}(s)$ the first after $s$ for order 20. Both functions are
smooth and strictly increasing by simplicity and the endpoint slope
formula in the circular construction. At every equality,
$b_{20}'<b_1'$ by the strict ratio inequality there. Thus there can
be at most one equality, since every zero of the difference crosses
in the same direction.

The routine **bracket** checks the following endpoint signs of (1).

| $s$ | left endpoint | right endpoint | order 1 | order 20 |
|---|---|---|---|---|
| 19.909881309400 | 26.197575607824 | 26.197575607834 | $-,+$ | $+,+$ |
| 19.909881309500 | 26.197575607925 | 26.197575607935 | $-,+$ | $-,-$ |

Both intervals lie between $s$ and $s+7$. The order-one zero
between each pair of endpoints is the second, by the signs and
spacing. Order 20 has at most one zero after $s$ up to $s+7$.
Indeed $q_{20}<1/2$ throughout this range, so two gaps would
need length at least $2\sqrt2\pi>7$. Hence $b_{20}-b_1$ has
opposite signs at the two values of $s$. This locates $a$ between
them and places $b$ between the smallest and largest tabulated
endpoints. In particular with $B=26.197575608$,

$$
                   0<B-b<2\cdot10^{-10}.
$$

There is no common zero between $a,b$ by the first level at order 20.
There is none in $(0,a)$ either, since $q_{20}<0$ there and integration
by parts excludes two zeros up through $a$.

## All radii above the crossing

Use (1) starting at the true $s=b$ for both orders, denoting
the solutions by $y_1,y_{20}$. For $r\ge b$, $q_m$ is positive
and increasing. The quantity $y^2+(y')^2/q_m$ has derivative
$-q_m'(y')^2/q_m^2$. Thus both the value and derivative are
bounded by $1/\sqrt{q_m(b)}$, less than $1.01$ for order 1 and
$1.6$ for order 20.

The certificate starts the approximate solutions at $B$ with
data $(0,1)$. It covers 1996 steps of length $1/2$, ending at
$T=B+998>1024$. On the first step spacing from $b$ suffices.
On all subsequent steps the routine **exclude** bisects intervals
until at least one of the two approximate values at the midpoint
has magnitude greater than

$$
                    \text{interval length}+10^{-5} .
$$

The value error is below $10^{-5}$ as proved below. Since the true
derivative has magnitude below 2, this excludes a common zero on
the entire closed interval. The largest denominator of a tested
interval length is 64.

At $T$ the absolute determinant of the two approximate data vectors
is greater than $1.22$, with individual entries below 2 in magnitude.
Hence for the true solutions $|W(T)|>1.21$, where

$$
 W=y_1y_{20}'-y_1'y_{20},\qquad W'=399\,y_1 y_{20}/r^2 .
$$

For $t>T$ we have

$$
           |W(t)-W(T)|\le 399\cdot 1.01\cdot1.6/T<0.64 .
$$

A common zero would force $W=0$. This proves the claim at infinity.

## Verifying the error bounds

The certificate uses only integer operations. On each step from
$x/Q$ with $Q=10^{12}$ it uses a polynomial
$p(t)=\sum_{i=0}^{23}c_i t^i/S$ with $S=10^{32}$, $r=x/Q+t$,
$0\le t\le1/2$. Its first two coefficients represent initial
data. The others are chosen by solving for successive powers
in the equation and rounding down. To verify the result,
**polynomial** forms the coefficients $e_i$ of

$$
            4Q^2 S\,[r^2p''+(r^2-h_m)p] .
$$

Explicitly, with missing coefficients zero,

$$
 \begin{aligned}
 e_i={}&4x^2(i+1)(i+2)c_{i+2}+8xQ i(i+1)c_{i+1}\\
 &+[4x^2+Q^2(4i(i-1)+1-4m^2)]c_i+8xQ c_{i-1}+4Q^2c_{i-2}.
 \end{aligned}
$$

The test $\sum_i |e_i|2^{-i}\le4x^2 S\cdot10^{-20}$ proves
$|p''+q_m p|\le10^{-20}$ throughout the step. **advance** rounds
each endpoint datum down to a multiple of $1/S$, so the Euclidean
jump is at most $2/S$. Midpoint and bracket evaluations use exact
integer numerators.

For $e=p-y$ the Euclidean norm of $(e,e')$ has upper derivative
bounded by $h_m/(2r^2)$ times that norm plus $10^{-20}$, using
$|ee'|\le(e^2+(e')^2)/2$. Thus the initial error, integrated
residual and jumps added together need only be multiplied by
$\exp(h_m/(2s_0))$ for a computation starting at $s_0$.
For each short shot $s_0>19$, the initial error is zero, and
$e^{11}(7\cdot10^{-20}+28/S)<10^{-15}$. The code checks each
endpoint sign with this margin. For the long shot $s_0=B>26$,
the initial error is below $8\cdot10^{-10}$ by the bounds on
$y,y'$ and (1) between $b$ and $B$. Then
$e^8(8\cdot10^{-10}+998\cdot10^{-20}+3992/S)<10^{-5}$,
as used above.

**What worked.** A check of the residual controls an entire step.
The determinant estimate makes the unbounded part a single test.

**Where this stops.** Each order separately has infinitely many
further zeros. To apply the exclusion to a sequence of nearly circular
obstacles one needs to retain at least three independent real modes
out to the proposed third circle and pass the zero condition to the limit.

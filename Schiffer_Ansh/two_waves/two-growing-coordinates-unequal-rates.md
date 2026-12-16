# Two growing coordinates must have equal masses

Use the notation and hypotheses of the [paired cusp theorem](paired-cusps-of-a-common-zero-curve.md). On the parameter disk of the normalized common zero curve suppose there is a point carrying masses $a>0$ for a lift of $t=0$ and $b>0$ for a lift of $u=r_j$. Here $r_j=\bar p_j$ is any extra pole of the second coordinate $Y$.

**Theorem.** Necessarily $a=b$. The same conclusion holds for a pair $u=\infty$, $t=s_j$ with $s_j=1/p_j$.

The proof below also gives a local estimate used when the masses are equal. It allows an unbounded number of turns in the two coordinates. The [unequal-order Laplace argument](../scratchpad2/unequal-track-laplace-test.md) treated convergent series in a common root. Here we only use first-order limits of logarithms, and the ratio of the two coordinates may wind indefinitely.

## 1. A local estimate for the angular integral

Let $h$ run in a complex neighborhood of the positive real ray at infinity. Put $R=e^h$. Let $x(h)$ be holomorphic with uniformly bounded first two derivatives on fixed disks about real $H\to+\infty$ and suppose
$$
                x(H)=cH+o(H), \qquad 0\le c<1 .                            \tag{1}
$$
Write $K=e^H$. Let $A$ be a fixed meromorphic function of the logarithmic variable $x$. Assume that for some entire multiplier $m$,
$$
   B=m A \text{ is entire},\qquad
   \log^+|B(x)|\le C(1+e^{|\Re x|}+|\Im x|).                               \tag{2}
$$
Here $B$ is local notation for the product, independent of the exterior coordinate map. On a sequence of the disks $|h-H|<d_0$, assume the following, with constants independent of $H$.

* $A$ is holomorphic on fixed-radius neighborhoods of $x(h)$, and there $\log^+(|A|+|m|)\le K^{c+o(1)}$.
* For a sufficiently small fixed $\theta_0>0$, throughout the disks,
$$
 \left|\sqrt{\frac{R}{2\pi}}\int_{-\theta_0}^{\theta_0}
            e^{-R(1-\cos\theta)}A(x(h)+i\theta)\,d\theta\right|
                        \le C e^{-\epsilon K} .                            \tag{3}
$$
We can work on smaller disks with $|\arg R|<1/10$. The interval in (3) is taken strictly inside the holomorphic neighborhood, small enough for the Taylor expansion below. Shrinking such an interval only adds an exponentially small error.

**Lemma.** If $B$ is not identically zero, then on that sequence
$$
                     |x'(H)|< K^{-\delta}
              \quad\text{eventually},\qquad \delta=(1-c)/16.              \tag{4}
$$

Suppose otherwise, and retain a subsequence with derivative at least $K^{-\delta}$ in modulus. By the uniform second derivative bound, on a disk of radius $\epsilon_1 K^{-\delta}$ about $H$ the derivative differs from its central value by at most half its modulus. Integration on segments gives injectivity, and Rouché gives a holomorphic inverse on
$$
        |x-x(H)|<4d,\qquad d=\epsilon_2 K^{-2\delta},
$$
for sufficiently small positive constants $\epsilon_1,\epsilon_2$. Write $\tau_0(x)=K/R(x)$ there using that inverse. Its modulus is bounded and on the disk of radius $3d$ its first two derivatives are $O(d^{-1}),O(d^{-2})$.

Take
$$
                  \rho=(1+c)/2,\qquad N=\lfloor K^\rho\rfloor .
$$
In particular $N/(K d^2)\to0$ by a power of $K$. Use the Taylor coefficients and polynomial
$$
 \frac{A(x+2i\arcsin(v/2))}{\sqrt{1-v^2/4}}
            =\sum_{l\ge0}g_l(x)v^l,\quad
 a_j=(2j-1)!!g_{2j},\qquad
 F(x,\tau)=\sum_{j=0}^{N-1}a_j(x)(\tau/K)^j ,
$$
where $a_0=A$. On each fixed bounded $\tau$ disk and the indicated $3d$ disk we have
$$
\begin{aligned}
 |F|&\le \exp(K^{c+o(1)}),\\
 |F(x,\tau_0(x))|&\le E,\qquad E=\exp(-\epsilon_3 N\log K),\\
 \left|\tau^2 F_{\tau\tau}+(2\tau-2K)F_\tau+
              (1/4-\partial_x^2)F\right|&\le E .                          \tag{5}
\end{aligned}
$$
To check these bounds use a **fixed** radius for the amplitude, still available on the shrinking inverse disks. Cauchy gives $|a_j|+|a_j''|\le \exp(K^{c+o(1)})(C(1+j))^j$. In (3) substitute $v=2\sin(\theta/2)$ and Taylor expand through degree $2N-1$. After integration the remainder is at most $\exp(K^{c+o(1)})(CN/K)^N$ by the Gaussian moments. Extending the polynomial integral to the line costs $O(e^{-\epsilon_4 K})$, since $N=o(K)$ and the interval has fixed size. The even moments give the second line of (5). For the third use
$$
            2(j+1)a_{j+1}=\big((j+1/2)^2-\partial_x^2\big)a_j.
$$
Indeed with $D=\sqrt{1-v^2/4}$ and $g=\sum g_l v^l$ one has $\partial_v(D\partial_v(Dg))=-\partial_x^2g$ by the change of angle. Only the last coefficient survives in (5). These estimates give a common $\epsilon_3>0$ since $c<\rho<1$.

Put $V(x,t)=F(x,t+\tau_0(x))$. Then
$$
 2K V_t=\big((t+\tau_0)^2-(\tau_0')^2\big)V_{tt}
       +(2(t+\tau_0)+\tau_0'')V_t+2\tau_0' V_{xt}
          -V_{xx}+V/4+O(E).
$$
Integrate in $t$ along a radius. The first three terms give endpoint differences of
$$
      \big((t+\tau_0)^2-(\tau_0')^2\big)V_t+\tau_0''V+2\tau_0' V_x .
$$
For $0\le j\le N$ let $M_j(T)$ be the supremum of $|V|$ for $|t|\le T$ and $|x-x(H)|\le d(1+j/N)$. Fix $T_*>\sup|\tau_0|+1$. Cauchy's bounds with increments $1/N$ in $t$ and $d/N$ in $x$ give for $j<N$ and $T\le T_*+1$,
$$
 M_j(T)\le C E+\frac{CN}{K d^2}
       \left(M_{j+1}(T+1/N)+N\int_0^T M_{j+1}(v)\,dv\right).               \tag{6}
$$
In particular the $d^{-2}$ cost occurs just once per step. On nonnegative functions translation after integration dominates integration after translation. Thus iterating the operator in parentheses $j\le N$ times on $1$ and evaluating at $T_*$ costs at most
$$
     \sum_{l=0}^j {j\choose l}\frac{(N(T_*+1))^l}{l!}
                 \le 2^j e^{N(T_*+1)} .
$$
All shifted arguments needed for iteration stay within $T_*+1$. The $N$-step term is bounded by $(2CN/(K d^2))^N e^{O(N)+K^{c+o(1)}}$. The accumulated source costs at most $E e^{O(N)}$. This proves
$$
 \sup_{|x-x(H)|\le d}|A(x)|
                 \le M_0(T_*)\le \exp(-\epsilon_5 N\log K).               \tag{7}
$$

Here it is important to bring the small bound back to a **fixed** point even when $\Im x(H)$ drifts. Choose $x_0$ with $B(x_0)\ne0$ and fix a large constant $L$. Along the segment from $x(H)$ to $x_0$ and on all disks of radius $4L$ centered there, $\log|B|\le K^{c+o(1)}$ by (1)–(2). By (7) the product has log modulus at most $-\epsilon_6 N\log K$ on the $d$ disk. Apply the three-circle theorem with radii $d,L,4L$. The weight of the small bound is at least a constant times $1/\log K$, so on the $L$ disk the log modulus is at most $-\epsilon_7 N$.

Now take steps of length at most $L$ toward $x_0$, applying three circles at radii $L,2L,4L$. At each step the new upper bound is half the old one plus at most half the common upper bound $K^{c+o(1)}$. There are at most $(c+o(1))\log K/L+1$ steps. Take $L$ so large that $\rho-c\log(2)/L>c$. The resulting upper bound at $x_0$ tends to $-\infty$. This proves the lemma.

## 2. The two masses

By the [paired cusp estimate](paired-cusps-of-a-common-zero-curve.md), $a\le b$. Suppose $a<b$. Take $X=f(1/t)-f(1)$ and $Y=\overline{f(\bar u)-f(1)}$. After putting the atom at $1$ and using $p=(1+z)/(1-z)$ as in [the proof for a finite second coordinate](atomic-approaches-to-extra-poles.md), we have
$$
          \log X=ap+o(|p|),\qquad \log Y=bp+o(|p|).
$$
These hold on closed subsectors of the right half-plane, with derivative limits $a,b$, because both poles are simple. Put $\lambda=k^2/4$ and choose lifted logarithms
$$
 R=2\sqrt{-\lambda XY},\qquad h=\log R,\qquad
 s=R/(2X),\qquad x=\log s .
$$
Thus $sX=-\lambda Y/s=R/2$. The change to $h$ is invertible over a terminal cone about the positive real axis by the derivative and Rouché argument of Section 1 of the same proof. On every smaller such cone
$$
            x(h)=ch+o(|h|),\qquad x'(h)=c+o(1),\qquad
                         c=\frac{b-a}{b+a}\in(0,1).                       \tag{8}
$$

We verify (3). Use one normalized total field with horizontal trace $F$ and vertical trace $L_0$ as in [the rational exterior formula (5)](rational-exteriors-and-algebraic-arcs.md). Write $F(v)=e^{\alpha v}+F_0(v)$, where $\alpha=ik\bar d_1/2$. For $F_0,L_0$ and their derivatives on the corresponding exterior charts we have
$$
      \log^+|F_0(v)|,\ \log^+|F_0'(v)|\le C(1+\sqrt{|v|}+|\arg v|),         \tag{9}
$$
and similarly for $L_0$. This follows from the compact history estimate of the paired cusp proof by moving whole turns to the cutoff circle, then applying Cauchy's estimate. Arguments are unwrapped from fixed accesses to the two lifted ends.

Use the following amplitude, where $\zeta=e^x$,
$$
 A(x)=U(0,0)+\frac{\alpha}{\zeta-\alpha}
      +\int_0^\infty e^{-\zeta v}\,dF_0(v)
      +\int_0^\infty e^{\lambda w/\zeta}\,dL_0(w).                         \tag{10}
$$
Choose the terminal lifted rays so $\zeta v$ and $-\lambda w/\zeta$ are positive. At $h=H$ real these are exactly the rays through $X,Y$ with their actual lifted arguments. Indeed the sums of the corresponding logarithms equal $h-\log 2$ up to fixed integer multiples of $2\pi i$ on the whole cone. Choose these integers once. With this convention the same function in (10) works for all $H$.

Rotation of the terminal rays on successive overlapping decay sectors makes each integral entire in $x$. Their log moduli have the bound (2). On compact prefixes and the connecting circles this follows from (9) and the number of turns $O(1+|\Im x|)$, using the compact history estimate also on those circles. On the rays use $C\sqrt{|v|}-|\zeta v|\le C'/|\zeta|-|\zeta v|/2$ and the corresponding inequality with $\lambda/|\zeta|$ in the second integral. In particular $m=e^x-\alpha$ gives (2), and $m A=\alpha$ whenever $e^x=\alpha$.

On small fixed disks about $H$ we have $|s|=K^{c+o(1)}$, $|X|=K^{1-c+o(1)}$, $|Y|=K^{1+c+o(1)}$, with lifted endpoint angles $O(\log K)$. Insert the kernel
$$
 J(XY)=\frac1{2\pi i}\oint e^{\zeta X-\lambda Y/\zeta}\frac{d\zeta}{\zeta}
$$
into the characteristic formula, using $\zeta=s e^{i\theta}$. The exponential is $e^{R\cos\theta}$. For $|\theta|\le\theta_0$ extend the two trace integrals past $X,Y$ to infinity. After normalization by $e^{-R}$ the tails are exponentially small in $K$. At a multiple $t\ge1$ of either endpoint the added exponential costs at most $e^{-\epsilon Kt}$, while (9) and the incident term cost at most
$$
              \exp(C(1+\log K+t|X|+\sqrt{t|Y|})) .
$$
The horizontal incident integral on the infinite path gives exactly $\alpha/(\zeta-\alpha)$ by its primitive. The rotated paths give (10) since both stay in their decay sectors.

For the omitted angles, on compact prefixes and cutoff turns the normalized exponent has real part at most $-\epsilon' K+O(|s|+1/|s|)$, apart from the trace costs. On a straight terminal segment it interpolates between $R(\cos\theta-1)$ and $R(e^{\pm i\theta}/2-1)$, both with real part at most $-\epsilon''K$. The trace costs including all lengths have logarithm $o(K)$ since $0<c<1$. The common zero identity now gives (3). The local amplitude bound follows from (2) since $|s|\to\infty$. The lemma contradicts (8), proving $a=b$. Exchanging coordinates proves the second assertion.

**What worked.** Taking more terms in the angular expansion makes it possible to recover the amplitude even on shrinking disks. The gain survives propagation back to a fixed point on the logarithmic plane.

**Where this stops.** When the masses agree, $x'(h)$ already tends to zero. The lemma gives a rate if a nonzero amplitude satisfies (3), but does not itself rule out an asymptotically constant ratio. It also uses the wide parameter sectors provided by an atom.

[Checks](check_unequal_rates.py) test the scale inequalities, the differential recurrence for several modes and the loss in the final disk comparison.

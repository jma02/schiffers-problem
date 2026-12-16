# No point masses at the two exterior poles

Use the [paired cusp theorem](paired-cusps-of-a-common-zero-curve.md). The true planar sound-soft obstacle has regular univalent exterior map
$$
       f(z)=az+b+\sum_{j=1}^N\frac{c_j}{z-p_j},
       \qquad ac_j\ne0,\quad 0<|p_j|<1
$$
with distinct poles. Fix two nonparallel incident directions at the same positive wavenumber. Consider any reached common zero arc off the original rim and the normalized curve and disk projections $\xi,\eta$ in that theorem.

**Theorem.** For every lift of $t=0$ the measure $\mu_{\xi,a}$ has no atoms. For every lift of $u=\infty$ the measure $\mu_{\eta,b}$ has no atoms. In particular any different admissible competitor requires **nonzero singular continuous measures** at all of these lifts.

Equivalently, the two projections cannot have finite angular derivative at any boundary point mapping to the respective exterior cusp points. Indeed in the upper half-plane coordinate based at the target point, the radial limit of the height divided by $(1+r)/(1-r)$ is the mass of the atom. A finite angular derivative at the target boundary value gives a positive limit, and conversely an atom gives a nonzero linear leading term in that half-plane coordinate, as in (1) of the [finite-coordinate argument](atomic-approaches-to-extra-poles.md).

We prove this at $t=0$. The paired cusp theorem and the finite-coordinate argument require an atom of the other projection at $u=\infty$ or $u=r_j=\bar p_j$. In the first case the two masses agree by the paired cusp theorem, and in the second by [the unequal-rate theorem](two-growing-coordinates-unequal-rates.md). We exclude both cases below. Exchanging coordinates gives the result at $u=\infty$.

## 1. Convergence of the ratio

Use coordinates translated at the original anchor,
$$
 X=f(1/t)-f(1),\qquad Y=\overline{f(\bar u)-f(1)},\qquad \lambda=k^2/4 .
$$
As in (8) of the unequal-rate proof, take logarithms
$$
 R=2\sqrt{-\lambda XY}=e^h,\qquad s=R/(2X)=e^{x(h)} .
$$
The two equal positive masses give a holomorphic function on a cone $\Re h>H_0$, $|\Im h|<\epsilon\Re h$ with
$$
           x(h)=o(|h|),\qquad x'(h)=o(1).                                  \tag{1}
$$
We may always shrink the cone. In particular $x''$ is bounded. We first claim that on the real ray
$$
                |x'(H)|<e^{-H/16}\quad (H\text{ sufficiently large}).       \tag{2}
$$

If this fails, select a sequence of failures with $s(H)$ tending to a limit $s_*$ on the sphere. Write $K=e^H$. The logarithmic lifts of $X,Y$ are determined by
$$
          sX=-\lambda Y/s=R/2
$$
with fixed choices of logarithms. On every fixed disk about $H$ the two absolute values are $K^{1+o(1)}$ and their unwrapped arguments are $o(\log K)$. Also $s(h)/s(H)\to1$ uniformly on such disks.

We use the normalized fields and their physical conjugates, with incident terms $e^{\alpha X+\beta Y}$ as in (3) of the [algebraic arc proof](rational-exteriors-and-algebraic-arcs.md). We give the amplitude choices explicitly since the ratio may turn without a limiting lifted argument. The horizontal trace always carries its incident exponential. The vertical one carries it at $u=\infty$ only. The remaining traces satisfy the square-root bounds with an extra $C|\arg|$ in the logarithm as in (9) of the unequal-rate proof.

If $s_*=0$, then $|Y|=o(|X|)$. For each point choose a signed field with $\Re(\alpha X)\ge c_0|X|$, possible with fixed $c_0>0$ by nonparallelism. Subtract the incident wave. By (5) of the algebraic arc proof, the remaining terms have log modulus at most
$$
        C(1+\log K+\sqrt{|X|}+|Y|+\sqrt{|XY|})=o(|X|).
$$
The incident wave dominates. The same argument with coordinates exchanged excludes $s_*=\infty$ when both traces carry their incident terms. If $s_*=\infty$ and only the horizontal one does, use the amplitude (10) of the unequal-rate proof. Its derivation of the angular estimate (3) there applies with $c=0$ since $|X|=o(K)$, $\sqrt{|Y|}=o(K)$ and $|s|=K^{o(1)}\to\infty$. The nonzero pole gives the required nonzero product. The local lemma of that proof gives (2) on the sequence, a contradiction.

Suppose now $0<|s_*|<\infty$. We show that on small fixed disks about $H$ some fixed signed field gives a fixed nonzero amplitude $A$ with
$$
 \sqrt{\frac{R}{2\pi}}\int_{-\theta_0}^{\theta_0}
         e^{-R(1-\cos\theta)} A(x(h)+i\theta)\,d\theta
                         =O(e^{-\epsilon_1 K}).                            \tag{3}
$$
All transformed small traces here are entire in the log variable, with bound (2) of the unequal-rate proof. The choice of terminal rays in its (10) ensures that we use a single function even along the sequence of possibly different turns.

* With just one incident trace, choose its sign so $\Re(\alpha/s_*)\le0$. Use the same amplitude (10), now separating the horizontal data $e^{\alpha X}-1$ before extending the small data to infinity. Its exact contour integral (15) of the algebraic arc proof has factor $\alpha/(\zeta-\alpha)$ on a circle enclosing $\alpha$ and zero. As there, use $\zeta=s e^{i\theta}$ near $\theta=0$ and enlarge the radius by a bounded factor around the argument of $\alpha/s$ if needed to enclose the pole. On that added part the real exponent is at most $(1-\epsilon_2)\Re R$ by choosing a small angular interval around the limiting argument and then a small disk in $h$. Indeed on radius factor $\rho$ the coefficient of $\Re R$ for real $R$ is $(\rho+\rho^{-1})\cos\theta/2$ and the limiting cosine is nonpositive. Keep a fixed distance from the pole. The remaining data give the small-trace integral (14) there, since the extra log cost $o(\log K)$ is absorbed by the exponential errors. This gives (3) with $m=e^x-\alpha$ in the local lemma.
* With both incident traces, subtract the full plane, of exponent $R b(s)$ with $b(s)=(\alpha/s+s/\alpha)/2$. Choose a direction for which $s_*\ne\pm\alpha$, possible by nonparallelism, then the sign with $\Re b(s_*)\ge0$. We have $b(s_*)\ne1$. If $\Re b(s_*)>1$, the incident term dominates on the real ray. If $\Re b(s_*)=1$, rotate $R$ by a sufficiently small fixed angle giving $\Re(R b(s_*))>\Re R$ with a fixed gap times $K$. In both cases the small data cost at most $\exp(\Re R+O(\sqrt K+\log K))$ by the circle integral in (14) there. Thus $\Re b(s_*)<1$ and the small-data amplitude alone satisfies (3), with $m=1$.

  This last amplitude cannot vanish identically. By [the zero-amplitude estimate (6)](one-wave-rational-exteriors-and-algebraic-arcs.md) the remaining solution would be $O(e^{-\epsilon_3 K})$ along the real sequence. The estimate is uniform here. In that proof all exterior trace bounds on the terminal turns cost $O(\sqrt{K(1+t)})$ in log modulus at ray parameter $t\ge0$, with an additional $O(1+|\Im x(H)|)$ here. The cutoff turns cost $\exp(O(1+|\Im x(H)|))$ times polynomial lengths. The tilted paths, Taylor disks and deformation radii can be fixed for $s$ near $s_*$. Thus all added costs have logarithm $o(K)$ and preserve the strict exponential decay. The incident term has modulus at least $\exp(-o(K))$, a contradiction.

In either case the amplitude and multiplier are regular and bounded by $\exp(K^{o(1)})$ on fixed neighborhoods of the running points. The local lemma gives (2) again. This proves (2) without any limit assumption on $s(H)$. Integration gives $x(H)\to x_0\in\mathbb C$. By (1),
$$
                      x(h)\to x_0
               \quad\text{on every fixed strip }|\Im h|\le M .             \tag{4}
$$
The two amplitude arguments just given for a finite nonzero limit now apply on all sufficiently late disks about the real ray. They apply again on disks about $H+4\pi i$, with the corresponding fixed determinations. In the second application the amplitude may be different. Both are nonzero as germs at $x_0$. In what follows we show that these two angular estimates force exact return after two turns.

## 2. From the angular estimate to exact return

On either strip of small fixed width about $\Im h=0$ or $\Im h=4\pi$, put
$$
       \tau=e^{-h/2},\qquad y=x(h)-x_0,\qquad a(y)=A(x_0+y).
$$
Use the corresponding amplitude from (3). Write $n$ for its finite order of vanishing and $a_*$ for its nonzero leading Taylor coefficient. As in the derivation of (5) in the unequal-rate proof, set
$$
 P_j(y)=(2j-1)!![v^{2j}]
       \frac{a(y+2i\arcsin(v/2))}{\sqrt{1-v^2/4}},\qquad P_0=a.
$$
On a fixed small $y$ disk,
$$
 |P_j|\le C(Cj)^j\ (j\ge1),\qquad
 \operatorname{ord}_0 P_j\ge\max(0,n-2j).
$$
The Taylor and Gaussian calculation there gives, for $1\le N\le\epsilon_4 K$ with $K=e^{\Re h}$,
$$
         \left|\sum_{j=0}^{N-1}\tau^{2j}P_j(y)\right|
             \le C(CN/K)^N+C e^{-\epsilon_5 K}.                           \tag{5}
$$
Here $\epsilon_4$ is a sufficiently small fixed constant. To allow this larger truncation order, for the extended polynomial tails outside the fixed integration interval use $e^{-c K v^2}$ times $\sum_{l<2N}(C|v|)^l$ on the real line. On $|v|\ge v_0>0$, the quantity $\log^+(C|v|)/v^2$ is bounded, so taking $\epsilon_4$ small absorbs the polynomial into half the Gaussian exponent. The Taylor remainder inside gives the first term of (5).

In particular $n>0$. Also $y=O(|\tau|)$, since on any sequence with $|y/\tau|\to\infty$ the $j=0$ term would dominate (5) for fixed $2N>n$ by the order bounds. Set $z=y/\tau$. For $2N>n$ the expression
$$
            Q_N(\tau,z)=\tau^{-n}\sum_{j=0}^{N-1}\tau^{2j} P_j(\tau z)
$$
is regular at zero, and there equals
$$
 Q_N(0,z)=a_*\,n!\sum_{j=0}^{\lfloor n/2\rfloor}
             \frac{(-1)^j z^{n-2j}}{2^j j!(n-2j)!}
             =a_*\,\mathrm{He}_n(z).
$$
This follows by extracting the highest total contribution of the leading term $a_*(y+iv)^n$ at degree $n$. The polynomial has simple roots, for instance by $\mathrm{He}_n'=n\mathrm{He}_{n-1}$ and $\mathrm{He}_n=z\mathrm{He}_{n-1}-(n-1)\mathrm{He}_{n-2}$, starting from $1,z$. Consequently $z$ tends to a single one of these roots on each strip. Indeed (5) with fixed $N$ forces proximity to the finite root set and each terminal strip is connected.

We detail the accuracy of the implicit solutions, since even agreement to every fixed power of $1/R$ would leave a gap. On $|\tau|\le d/\sqrt N$ and any fixed bounded $z$ disk,
$$
      Q_N(\tau,z)=Q_N(0,z)+O(|\tau|)                                      \tag{6}
$$
uniformly for large $N$ and small fixed $d$. For $j\le n/2$ use the finite Taylor expansions at zero with remainders. For $j\ge j_0=\lfloor n/2\rfloor+1$ the term is bounded by
$$
        C|\tau|^{2j_0-n}(Cj)^{j_0}(C d^2)^{j-j_0},
$$
which is summable. The same conclusion for $z$ derivatives follows by enlarging the disk.

On a small fixed circle around the limiting simple root, (6) and Rouché give a single simple zero $z_N(\tau)$ inside, holomorphic and uniformly bounded on $|\tau|\le d/\sqrt N$. Moreover $|Q_N(\tau,z)|\ge c|z-z_N(\tau)|$ near that root, by making the derivative uniformly close to the nonzero limiting derivative there and integrating along a segment. Thus for fixed large $N$, (5) yields
$$
                y=\tau z_N(\tau)+O_N(|\tau|^{2N-n+1}).                    \tag{7}
$$
This gives a full expansion in $\tau$ on each strip, since the Taylor coefficients in overlapping orders must agree by uniqueness along the central ray.

The expansions **on the two strips** have the same coefficients. To prove this let $p_m(\tau)$ be the first expansion through degree $m$. Along the real $h$ ray the error is $O(e^{-(m+1)H/2})$. On the strip $0\le\Im h\le M$ with $M$ arbitrarily large but fixed, $y-p_m$ is bounded by (4). Hence for $0\le v\le M$,
$$
 |y(H+iv)-p_m(e^{-(H+iv)/2})|
       \le C_M \exp\left(-\frac{m+1}{2} H(1-v/M)\right).                   \tag{8}
$$
Indeed multiply the error by $\exp((m+1)(h+i h^2/(2M))/2)$. Its modulus is bounded on the horizontal edges and a fixed left edge, with at most exponential growth in $H$ inside. Multiply also by $\exp(-\varepsilon e^{\sigma(h-iM/2)})$ for $0<\sigma<\pi/M$, apply the maximum principle on long rectangles and let $\varepsilon\downarrow0$. This proves (8). Choose $M$ so large that $(m+1)(1-4\pi/M)>m$. Since $\tau(H+4\pi i)=\tau(H)$, (8) proves agreement through degree $m$, for every $m$.

Take a common $d$ in (6) for both strips. For real $H$ and $N=\lfloor \epsilon_6 e^H\rfloor$ choose $\epsilon_6$ small enough that each right side of (5) is exponentially small in $K=e^H$ and $|\tau|\le d/(2\sqrt N)$. Thus on both rays
$$
                       y=\tau z_N(\tau)+O(e^{-cK})
$$
by the uniform lower bound after (6), absorbing $|\tau|^{-n}$ by decreasing $c$. Although the two functions $z_N$ may differ, (7) and agreement of coefficients imply that their difference vanishes at zero to order at least $2N-\max(n_1,n_2)$ with $n_1,n_2$ the two vanishing orders. Both are uniformly bounded on $|\tau|\le d/\sqrt N$. The maximum principle applied after removing the zero bounds their difference at the evaluation point by $C2^{-2N+\max(n_1,n_2)}$. We have proved
$$
                    |x(H+4\pi i)-x(H)|\le C e^{-c' e^H}.                  \tag{9}
$$

For $\Im v>0$ take $h(v)=2\log(L+\sqrt v)$ using the principal branches, with $L$ large and positive. Then $\Re h\ge2\log L$ and $0<\Im h<\pi$. By (4),
$$
              v\longmapsto x(h(v)+4\pi i)-x(h(v))
$$
is bounded and holomorphic on the upper half-plane. On the positive boundary ray its modulus is at most $C e^{-c' v}$ by (9). This forces it to vanish. Indeed for a nonzero bounded holomorphic function the boundary log modulus has finite negative integral against $dv/(1+v^2)$, by mapping a nonzero point to the disk center, applying Jensen's inequality on concentric circles and using Fatou on the nonnegative log deficit. The harmonic measure density at that point is comparable to $(1+v^2)^{-1}$. The positive ray alone contradicts finiteness here.

Thus $x(h+4\pi i)=x(h)$ on the common terminal region by the identity theorem. In particular $x$ is a single-valued holomorphic function of $\tau=e^{-h/2}$ near zero on a punctured disk, using a strip slightly wider than $4\pi$ to glue. By (4) it extends across zero.

## 3. The two pole coordinates

We now have convergent Laurent series in $\tau$ for
$$
           X=\frac{\tau^{-2}}{2 e^x},\qquad
           Y=-\frac{e^x \tau^{-2}}{2\lambda}.
$$
These are exactly the local hypotheses at (12) of [Section 3 of the algebraic arc proof](rational-exteriors-and-algebraic-arcs.md). We spell out the last reduction. The expansion of $x-x_0$ starts with a real coefficient of $\tau$ by the simple Hermite root calculation above. Reality of all the roots follows from Rodrigues' formula and orthogonality against lower powers for the positive Gaussian weight, as at (17) of that proof. On the ray $h=H+i\pi$ use the opposite square root, so the positive running radius is again $e^H$ and the new $s$ is $-s$. Its log relative to its limit is still $x-x_0$. The amplitude selection giving (3) works with the new nonzero limit and the continued traces. The corresponding leading coefficient is $-i$ times the former one and must again be real. Both vanish.

Hence the limiting Hermite root on the first ray is zero, and $n$ there is odd. Each $Q_N$ changes sign under $(\tau,z)\mapsto(-\tau,-z)$. Uniqueness near zero makes $z_N$ odd. By (7) and convergence, $x-x_0$ has only even powers of $\tau$. It follows by ordinary inversion that
$$
               Y=c X+\delta(1/X),\qquad c=-e^{2x_0}/\lambda\ne0
$$
with $\delta$ holomorphic at zero. The graph holds on the lifted sectors by continuation.

Apply the [equal-order Laplace test](../scratchpad2/equal-track-laplace-test.md) to the inverse graph, with slope $1/c$. As in the last paragraph of Section 3 of the algebraic arc proof, translate to a large base $(X_0,Y_0)$ on the limiting affine line, on the specified lifts. The horizontal trace has term $a_0 e^{\alpha(X-X_0)}$ with $a_0=e^{\alpha X_0+\beta Y_0}\ne0$. The vertical trace is small at $u=r_j$, and at $u=\infty$ has term $a_0 e^{\beta(Y-Y_0)}$ plus a small trace. These statements follow from the original trace formula with one history fixed, subtracting the plane on the side with an incident term. All small remainders have square-root growth on bounded turns and their Laplace transforms continue off zero by rotating terminal rays.

The test forces the vertical Laplace transform to have leading coefficient $-a_0$ at the pole $\alpha/c$. The actual coefficient there is either zero or $+a_0$ even if $\alpha/c=\beta$. This contradiction completes the proof.

**What worked.** The local angular estimate first forces the logarithm of the ratio to converge. The two implicit roots after two turns have identical Taylor coefficients to an order proportional to the radius, on disks large enough for an exponentially small comparison. This proves exact return without assuming any algebraic or finite branching property of the competitor.

**Where this stops.** A nonzero singular boundary measure can have no point masses. The proof needs the growing sectors of the logarithmic coordinate supplied by a point mass. It gives no such sectors for a general continuous singular measure.

[Checks](check_exterior_pole_atoms.py) verify the Hermite identities, the use of the two square roots, the strip estimate and an example illustrating why all fixed powers alone do not suffice.

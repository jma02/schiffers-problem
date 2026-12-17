# Detecting a turn around an intermediate pole

When the physical coordinate has a pole in the middle of a sequence of reflections, its trace can change on making a turn. This note gives a test for such changes. The relevant large coordinate is denoted by $X$ and $v=\log X$ retains the angle, including all previous turns.

**Lemma.** Fix a positive integer $n$. For each of finitely many indices $j$ let $Q_j(X)$ be holomorphic on the logarithmic cover of $|X|>a_0>0$ with
$$
                    |Q_j(X)|\le C\exp(C|\arg X|)\,|X|^C                  \tag{1}
$$
for $|X|\ge a>a_0$. Write $X^{[n]}$ for the lift $v+2\pi i n$. Let $\kappa_j(X)$ be holomorphic at infinity with **distinct nonzero** limits $\kappa_j$. Put
$$
 I(z)=\sum_{m\ge0}\frac{z^m}{(m!)^2},\qquad
 D_{j,n}(X)=\int_X^{X^{[n]}} I(\kappa_j(X)(X-t))\,dQ_j(t).               \tag{2}
$$
The parameter $\kappa_j(X)$ is frozen throughout the integral. Suppose for some sequence $v_l$ with $R_l=\Re v_l\to\infty$, $\Im v_l=o(R_l)$ and some nonempty open disk of bounded complex offsets $w$ we have, locally uniformly,
$$
              \log^+\left|\sum_j D_{j,n}(e^{v_l+w})\right|
                                   =o(e^{R_l/2}).                        \tag{3}
$$
Then every $Q_j$ is invariant under $n$ turns. In its Laurent series in $X^{1/n}$ all terms with **negative integral** powers of $X$ vanish. Every integral in (2) vanishes identically even with an arbitrary fixed complex number in place of its $\kappa_j(X)$.

The converse holds by termwise integration. For two turns the possible fractional powers left by this lemma are exactly odd half-integers.

## 1. A transform of the change

Suppress $j$. For $\sigma\ne0$ on its logarithmic cover define
$$
 H_n(\sigma)=\int_{\infty}^{\infty^{[n]}} e^{-\sigma t}\,dQ(t),            \tag{4}
$$
coming in on the ray with lifted angle $-\arg\sigma$, going around at radius $a$ and returning on the same ray $n$ turns later. Equation (1) and Cauchy's estimate for $Q'$ allow angles making a fixed acute angle with these rays. Deforming between them using exponential decay gives holomorphy. For $\Re u<-1$ the integral on the rays and the compact circle gives
$$
                     \log^+|H_n(e^u)|\le C(1+|u|).                       \tag{5}
$$
The estimate allows the ray to have made arbitrarily many prior turns.

If $H_n$ is identically zero, take $\sigma>0$ and real positive starting ray. The difference $g(t)=Q'(t^{[n]})-Q'(t)$ for $t\ge a$ has Laplace integral canceled by the compact circle integral. To verify that $g=0$, multiply (4) by $\sigma^{N-1}e^{z\sigma}$ and integrate on the positive axis for real $z<-a$. Choose $N$ large enough for absolute convergence by (1). Up to a common factorial this gives
$$
              \int_a^\infty\frac{g(t)}{(t-z)^N}\,dt+
                    \int_a^{a^{[n]}}\frac{dQ(t)}{(t-z)^N}=0.              \tag{6}
$$
The identity continues throughout $|z|>a$ cut along $[a,\infty)$. Across an interior subinterval of that ray the compact term is regular. The difference of the continuations of the first integral is, up to sign, $2\pi i g^{(N-1)}(z)/(N-1)!$, by moving the local contour to either side. Thus $g$ is a polynomial. A nonzero polynomial on $[a,\infty)$ has a pole in its Laplace integral at zero, whereas the compact term of (4) is entire. This proves $g=0$.

It follows from (4) at zero that the constant change in $Q$ itself is zero. All moments $\int_a^{a^{[n]}} t^m\,dQ(t)$ vanish. In the Laurent expansion of $Q$ on the $n$-fold cover these are precisely the conditions on the negative integral powers for $m\ge1$. The moments vanish at any basepoint, and the entire series in (2) gives the last assertion.

## 2. A nonzero transform at a moving saddle

We give details of the lower bound since a large number of earlier turns could otherwise invalidate the comparison. Suppose $H_n$ is not identically zero. When
$$
             \Re u_l=-R_l/2+O(1),\qquad \Im u_l=o(R_l),
$$
on any fixed small disk about $u_l$ there is a smaller disk of radius at least $R_l^{-C}$ on which
$$
 \log |H_n(e^u)|\ge -R_l^C,\qquad
             |(d/du)\log H_n(e^u)|\le R_l^C .                             \tag{7}
$$
Exponents can depend on the fixed radius. Here and below constants can be increased for large $l$.

First the maximum log modulus on the fixed disk is at least $-R_l^C$. To see this start at a fixed point far enough in the left half-plane where the function is nonzero. Connect it to the target by disks whose quadruples stay in $\Re u<-1$, with successive radii comparable and centers separated by at most half the smaller radius. The number is $O(\log R_l)$: take radii a small fraction of the distance to the boundary on the negative real journey, shift by $o(R_l)$ vertically at depth comparable to $R_l$, then decrease the radius geometrically. The upper log bound on the chain is $O(R_l)$ by (5). Taking radii ratios between $2/3$ and $3/2$, each preceding disk fits in the concentric double of the next. The three-circle inequality on radii $1,2,4$ times the next radius bounds the deficit from the upper bound on the next disk by at most twice that on the preceding disk. This proves the polynomial deficit, also for a disk of one tenth the target radius.

Use a near-maximum point of that smaller disk as center. Jensen bounds the number of zeros in a disk of half the target radius by $R_l^C$. Divide out the disk Blaschke factors there, normalizing the function by its upper bound. The zero-free factor has negative log modulus at most $R_l^C$ on the concentric half by Harnack and the central lower bound. Its logarithmic derivative has the same type of bound by the interior derivative estimate for harmonic functions. Removing disks of radius $R_l^{-C'}$ about all zeros with sufficiently large $C'$ leaves room for a disk of that radius in the inner region. On it the factors and their logarithmic derivatives give (7) by the explicit disk factors, increasing the exponent. This proves (7).

Return to (2). Pass to a subsequence so $\exp(i\Im v_l)\to\omega$. For a term with nonzero transform choose a small fixed offset disk on which
$$
             K=\sqrt{\kappa(X)X},\quad X=e^{v_l+w},
                  \qquad\Re K\ge c|K|,\quad \sigma_0=K/X                 \tag{8}
$$
with $c>0$. This is possible away from a ray. Choose the logarithm of $\sigma_0$ using $\arg\sigma_0=\arg K-\Im(v_l+w)$ with $\arg K\in(-\pi/2,\pi/2)$. Its derivative with respect to $w$ is $-1/2+O(1/|X|)$, so the image of any smaller fixed disk contains a disk of fixed radius with centers as in (7). Choose $w$ in it so (7) holds around $\log\sigma_0$. We show at these points
$$
       D_n(X)=\frac{e^{2K}}{\sqrt{4\pi K}}H_n(\sigma_0)(1+o(1)).           \tag{9}
$$

Take the path in (2) radially in to radius $a$, then around and back. On the two radial parts with $|t|\ge\epsilon |X|$ the modulus of the kernel is bounded by $\exp(2\Re K\sqrt{1-\epsilon})$. Indeed
$$
        I(z)=\frac1{2\pi}\int_{-\pi}^{\pi} e^{2\sqrt z\cos\theta}\,d\theta
$$
by the series. The cost of the trace variation on this path is $e^{O(R_l)}$ by (1). On the remaining part use
$$
 I(\kappa(X)(X-t))=\frac1{2\pi}\int_{-\pi}^{\pi}
                 \exp(2K\cos\theta-\sigma_0 e^{i\theta}t)\,d\theta .
$$
Choose a fixed small $\theta_0$ so $\Re(K e^{i\theta})\ge c|K|/2$ for $|\theta|\le\theta_0$. For larger angles the exponent is bounded in real part by $2\Re K\cos\theta_0+\epsilon |K|$. Choose $\epsilon$ sufficiently small for a strict linear loss. On the small angles extend the two truncated rays out to infinity. The tails cost a strict linear loss by the real part bound and (1). The resulting inner integral is (4) at $\sigma_0 e^{i\theta}$ on the specified lift.

By (5) the angles $|K|^{-2/5}\le|\theta|\le\theta_0$ cost a loss at least $c'|K|^{1/5}-O(R_l)$ in the exponent. This dominates any power of $R_l$. On the remaining interval (7) makes the ratio to $H_n(\sigma_0)$ uniformly $1+o(1)$. Expanding $2K\cos\theta=2K-K\theta^2+O(|K|\theta^4)$ and integrating the Gaussian proves (9). The absolute Gaussian integral is comparable to the modulus of its complex integral by (8).

## 3. Distinct limits

For every term a direct bound on the same radial and circular path from the angular formula for $I$ gives
$$
              \log^+ |D_{j,n}(X)|
                  \le 2|\Re\sqrt{\kappa_j X}|+O(1+R_l)
$$
on compact offset disks. The compact part changes the argument of the square root by $O(1)$ before taking the root. Discard all terms with zero transform by Section 1. If any remain, select an offset disk on which one of $|\Re\sqrt{\kappa_j\omega e^w}|$ is strictly largest and positive. Such a disk exists inside any given open disk: locally these are absolute real parts of holomorphic exponentials, and equality on an open set would imply equal coefficients up to sign before squaring. Shrink to keep a uniform positive gap when there are other terms.

For the largest term choose offsets as in (7)–(9). Its positive exponent of order $e^{R_l/2}$ loses at most $O(R_l^C)$. All other terms are exponentially smaller. This contradicts (3). The lemma follows.

**What worked.** Keeping the same compact part of the turn gives a transform with only polynomial growth in its argument and inverse argument near zero on bounded angle windows. The comparison also allows the starting lifted angle to drift. [Checks](check_intermediate_turn.py) test the moment condition, the saddle identity and the strict contour losses.

**Scope.** Two turns can leave half-integral powers. For instance $Q(X)=\sqrt X$ gives zero in (2) for two turns but has a nonzero one-turn change. An additional equation is needed to exclude this case.

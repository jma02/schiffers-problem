# A length test on the inner circle without any outer bound

Use the same planar sound-soft comparison $A\cup K$, $A\cup W$ and map $F$ as in [the proof without an outer bound](paired-continuation-without-an-outer-bound.md). Thus $\overline K\subset W$ are Jordan domains with a conformally parametrized gap $a<|t|<1$. The map is regular and one-to-one on a neighborhood of that closed annulus and holomorphic in $\rho<|t|<1/\rho$, $0<\rho<a$. The common components $A$ are separated outside $\overline W$. Both obstacles have $C^2$ boundaries and connected exteriors.

**Theorem.** For a small fixed $\delta>0$ define
$$
 m(\theta)=\sup_{\substack{0<s\le\delta\\ |v-\theta|<2s}}
                      \log(2+|F(\rho e^{s+iv})|),\qquad
 E_T=\{\theta\pmod{2\pi}:m(\theta)>T\}.
$$
It suffices to have
$$
                         \liminf_{T\to\infty} T\,|E_T|=0.              \tag{1}
$$
Here $|E_T|$ is angular length. There is no assumption at the outer circle. If the full complex far fields match at one prescribed incident wave, $k>0$, the map extends holomorphically through paired arcs of the two circles at radii $\rho,1/\rho$ on some common open angle interval. Hence a natural boundary on either circle distinguishes the two obstacles for each prescribed wave.

The test even permits divergent circular averages of the inner positive logarithm. Section 3 gives an example. In the other direction, a match and a natural boundary would force the inner logarithm to exceed every sufficiently high level $T$ in cones with vertices of total length at least $c/T$ for some $c>0$.

## 1. Why lengths suffice

We give the changes to [Sections 1–4 of the previous proof](paired-continuation-without-an-outer-bound.md). Retain the covering disk over the part of the annulus mapping to the common exterior, with $w=\log t$, $B=-\log\rho$, $X=F(t)$, $Y=\overline{F(1/\bar t)}$. The size $R(w)$ there is 2 plus the largest $|Y|$ in the window $h/2\le s\le\delta$, $|v-\theta|\le s/2$ in coordinates $B-s+iv$, where $w=B-h+i\theta$. It is fixed and bounded off the collar. If $\log R(w)>T$, then $E_T$ contains $|\phi-\theta|\le h/2$ for all sufficiently large $T$. In particular the disk Poisson integral of its indicator, evaluated at $e^{w-B}$, is at least some absolute $c_0>0$, by integrating over that interval.

On the covering disk let $P$ be the winding term of the previous proof. There is a positive harmonic $J$ majorizing $(1+|w|+P)^2$, by the bounded circular second moments of $w,P$ and subharmonic comparison on increasing disks. Denote Poisson extension on the unit disk by $\mathcal P$. Define on the covering disk
$$
        B_T=c_0^{-1}\mathcal P[\mathbf 1_{E_T}]\big(e^{w-B}\big)+J/T^2 .
$$
This is a positive harmonic function. Since the value of $e^{w-B}$ at the disk center is fixed in the open disk,
$$
 B_T(0)\le C|E_T|+J(0)/T^2,\qquad
 B_T<1\ \Longrightarrow\
       \log R(w)\le T,\quad 1+|w|+P<T.                              \tag{2}
$$
Take a sequence $T\to\infty$ from (1). Thus $T B_T(0)\to0$. All limits below involving $T$ are along this sequence.

The phase estimate (3) of the previous proof uses only the window size at the evaluation point. Its proof works before imposing any bound on the angular integral. With $f=\eta X$ in that notation, (2) and the geometric mean inequality give
$$
                |\Re f|\le |f|/4+e^{C_1 T}\qquad (B_T<1)
$$
for a fixed $C_1>0$. As a result $V_T=\Re\sqrt{a_T^2-f^2}$, $a_T=4e^{C_1 T}$, is positive harmonic there, and $V_T\ge |f|/\sqrt{2}$ when $|f|\ge a_T$. Indeed the two real rays of modulus at least $a_T$ are avoided and $\Re(a_T^2-f^2)\ge a_T^2+|f|^2/2$ in the large-value case.

Let $U$ be the Green function of the common exterior with pole at infinity evaluated at $X$. It is positive harmonic on the covering disk and equals $\log|f|+O(1)$ at large $|f|$. For $M=(C_1+2)T$ and any $r<1$ compare $U$ on the component of
$$
                   |\zeta|<r,\quad U<M,\quad B_T<1
$$
containing zero with the harmonic function
$$
             \mathcal P_r[\min(U,M)] + M B_T + C_2 M e^{-M}V_T ,
$$
where $\mathcal P_r$ denotes Poisson extension from the circle of radius $r$. The three summands dominate on the respective boundary parts $|\zeta|=r$, $B_T=1$, and $U=M$ with $B_T<1$, for a fixed sufficiently large $C_2$. The maximum principle at the center gives
$$
        \sup_{0<r<1}\operatorname{avg}_{r}(U-M)_+
                 \le M B_T(0)+ C_2 M e^{-M}(a_T+|f(0)|)
                       \longrightarrow 0 .
$$
This proves uniform integrability, since the left hand side decreases in $M$.

Consequently $U$ has positive finite angular limits on a set of positive length on the covering circle. The limits exist and are finite almost everywhere for $w,X$ by the same argument as in Section 4 of the previous proof. On the positive length set, $X$ tends to a finite exterior value and $w$ tends to a point of $\Re w=B$. We also need $R(w)$ bounded in a terminal cone. Pass to a subsequence such that $\sum_T B_T(0)<\infty$. The positive harmonic functions $B_T$ have finite angular limits almost everywhere and the integrals of those limits in normalized angle are at most $B_T(0)$ by Fatou's lemma. Thus at almost every covering vertex we can fix one $T$ whose limit is less than $1/2$. Then (2) bounds $R(w)$ throughout any fixed sufficiently short cone at that vertex.

This bounds $Y$ as well. A limit for $Y$ on the full cone is unnecessary. On the fixed horizontal chain at such a vertex the transformed derivative $G$ is bounded on enlarged charts by the normal segment estimate of the previous proof. Its holomorphic denominator product $\Delta$ cannot tend to zero throughout the positive length set by angular boundary uniqueness. Choose an approach sequence in one cone with $|\Delta|$ bounded below. Pass to a subsequence on which $Y$ converges and $G$ converges in norm on the smaller charts, by boundedness and holomorphic compactness. Now the same regular differential system has a uniform existence radius along the subsequence, yielding continuation through the limiting point of $w$ and the paired arcs. This is the final argument of Section 4 there and proves the theorem.

## 2. An immediate sufficient condition

If $\log(2+|F(r e^{i\theta})|)$ is uniformly integrable in angle as $r\downarrow\rho$, then (1) holds, in fact with a limit. To see this, separate the negative Laurent powers as a disk function $f_0(\rho/t)$. The nonnegative powers are bounded near that edge, so the same uniform integrability holds for $\log(2+|f_0|)$. By comparison on increasing circles and weak limits of their measures this subharmonic function is bounded above by the Poisson integral of a nonnegative integrable density $b$. Absolute continuity of the limiting measure follows from uniform integrability.

The cone maximum is bounded by $C+C\mathcal M b$ up to reflection of the angle, with $\mathcal M$ the centered interval maximal operator. This follows by summing the Poisson bound on intervals of lengths doubling from the depth. For clarity, truncate $b$ at a large constant $N$. The contribution from that part is at most $N$, and by the weak maximal inequality
$$
   T\,|\{\mathcal M b>T\}|\le C\int (b-N)_+ \qquad(T>2N).
$$
The inequality follows by taking intervals of average above $T/2$ for the remainder and choosing disjoint intervals whose triples cover a given compact subset of the level set. Let $N\to\infty$ after taking the upper limit as $T\to\infty$.

## 3. Both edges can fail uniform integrability

Use $a=1/2,\rho=1/4$ and the disk functions $U_1,U_2$ of [Section 5 of the previous proof](paired-continuation-without-an-outer-bound.md), with the dyadic angles including zero. Set
$$
  A_0(z)=\frac{i}{(1-z)\log(e^4/(1-z))},\qquad
  F(t)=t+\epsilon\big[U_1(\rho/t)e^{A_0(\rho/t)}+U_2(\rho t)\big].
$$
The logarithm is principal. As before, small positive $\epsilon$ gives injectivity on a neighborhood of the closed physical annulus. The extra factor is regular and nonzero at every unit circle point except $1$. Both edges remain natural boundaries by the dense dyadic radial divergences. At the outer edge uniform integrability still fails by the first Poisson kernel in the real exponent of $U_2$.

For the inner edge, the earlier estimate for $U_1$ gives an integrable contribution to $m$. The extra contribution for $r=\operatorname{dist}(\theta,0)>0$ in angle is bounded by
$$
                        \frac{C}{r\log(e^4/r)}.
$$
Indeed $|1-e^{-s-iv}|\ge c r$ throughout the indicated cone, and $x\log(e^4/x)$ is increasing for $0<x\le\pi$. This bound times $r$ tends to zero at zero. For every $\beta>0$ it is therefore at most $\beta/r$ near zero and bounded away from that neighborhood. Its level lengths times $T$ have upper limit at most $2\beta$. This gives (1) after letting $\beta$ decrease to zero and adding the integrable part.

On the other hand take $z=e^{-s-i\theta}$ with $0<s\le\theta^2$ and $\theta>0$ small. Write $1-z=x e^{i\alpha}$ and $l=\log(e^4/x)$. Then $x/\theta\to1$, $\alpha\to\pi/2$ uniformly in this range, and
$$
          \Re A_0(z)=\frac{l\sin\alpha-\alpha\cos\alpha}
                             {x(l^2+\alpha^2)}
                       \ge \frac{c}{\theta\log(e^4/\theta)} .
$$
Since $|U_1|\ge1$ and the other summands of $F$ are bounded there, integrating the logarithm of $2+|F|$ from angle $\sqrt{s}$ to a small fixed angle gives divergence of the circular means as $s\downarrow0$. Even this example is distinguished by one prescribed wave.

[Finite checks](check_inner_tail.py) verify the sign and scale of the last estimate and the Poisson lower bound in (2). The conclusion for the infinite series follows from the proof.

**What remains.** The length test in (1) is sufficient. The proof gives no contradiction when the inner logarithm has a persistent tail of order $1/T$ in angular length and the outer edge is uncontrolled. It also requires a natural boundary to deduce uniqueness from the continuation statement.

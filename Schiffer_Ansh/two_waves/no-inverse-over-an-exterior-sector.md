# No inverse branch on an arbitrarily narrow sector at an exterior pole

Use the [paired cusp hypotheses](paired-cusps-of-a-common-zero-curve.md) for a planar rational exterior with distinct simple poles away from zero and two fixed nonparallel directions. As in the [fiber theorem](infinite-fibers-on-the-normalized-curve.md) let $P,Q$ be the disk projections of the normalized common zero curve of an off-rim arc. Fix a lift of $t=0$ and the logarithm
$$
                   z=\log X,\qquad X=f(1/t)-f(1)
$$
on that end. The pole is simple so $z$ identifies a smaller lifted end with a right half-plane.

**Theorem.** There is no holomorphic right inverse to $P$ over any region
$$
            \Re z>H_0,\qquad |\Im z|<\epsilon\Re z,\qquad \epsilon>0.       \tag{1}
$$
The same holds for $Q$ at a lift of $u=\infty$. In particular no such sector can be evenly covered. In the original covering disk this excludes an inverse on any truncated nontangential cone about the inward radius, however small its positive opening.

The [horodisk theorem](infinite-fibers-over-every-exterior-horodisk.md) by itself does not rule out a branch over a narrow sector. Here the inverse need only exist on that sector. A new difficulty is that the opposite logarithmic height can grow faster than linearly there. A positive-real-part function on a narrower sector need not have a finite slope at infinity.

## 1. Estimates on the sector

Suppose there is such an inverse. On smaller sectors, writing $H=\Re z$, we have
$$
                1-|Q|\ge c H^{-M}                                         \tag{2}
$$
for some finite $M$. Here $Q$ is evaluated on the proposed inverse. Indeed take a translated sector inside (1), map it onto a half-plane by a power, and use Schwarz–Pick. As in Section 1 of the horodisk proof, both distance terms and both Poisson errors in the [paired cusp estimate (2)](paired-cusps-of-a-common-zero-curve.md) are then $O(\log H)$. Thus $u$ stays in a single fixed lifted end of logarithmic height at least $H-O(\log H)$. The end $u=0$ is excluded by the reflected estimate there. Put $Y=\overline{f(\bar u)-f(1)}$. The remaining possibilities are
$$
 \begin{array}{ll}
       v=\log Y,& u\to\infty\ \text{or}\ u\to r_j=\bar p_j,\\
       v=-\log y,\quad y=Y-y_0,\quad y_0=\overline{f(1/\bar p_j)-f(1)},
            &u\to s_j=1/p_j .
 \end{array}                                                              \tag{3}
$$
Since the lifted cusp coordinate is a half-plane map differing from $v$ by a bounded term, $|v|\le C H^M$ by (2). Enlarge $M$ whenever necessary. Throughout, bounds on narrower sectors follow by restricting a little inside the preceding one.

As usual use the four signed total fields with incident waves $e^{\alpha X+\beta Y}$, $\alpha\beta=-\lambda=-k^2/4$, normalized as in the [rational arc proof](rational-exteriors-and-algebraic-arcs.md). In the first line of (3),
$$
                   \Re(v-z)\ge-C,                                         \tag{4}
$$
and at $u=\infty$ also $\Re(v-z)\le C$. Otherwise one coordinate carrying an incident exponential dominates along a sequence with the other negligible. To check this, when $|Y|=o(|X|)$ choose a sign and direction giving $\Re(\alpha X)\ge c|X|$. Subtract the plane in the characteristic formula. The remaining log cost is at most $C(H^M+\sqrt{|X|}+|Y|+\sqrt{|XY|})$ as in Section 1 of the [exterior pole proof](no-atoms-at-the-exterior-poles.md). The polynomial term includes the cost of moving all turns to cutoff circles. Interchange coordinates for $u=\infty$ if $|X|=o(|Y|)$.

In the second line of (3) we similarly have
$$
                       \Re v\ge 2H-C .                                    \tag{5}
$$
Indeed a sequence with $|y|^{-1/2}=o(|X|)$ would have vertical trace and history costs in log modulus at most $C(H^M+|y|^{-1/2}+\sqrt{|X|})=o(|X|)$ by (4) of the [finite-coordinate proof](atomic-approaches-to-extra-poles.md). The horizontal scattered trace is small and the same growing-plane argument gives a contradiction.

## 2. A turn when the second coordinate is finite

Here (5) and Cauchy's estimate give $|y|+|dy/dz|\le C e^{-2H}$ throughout bounded horizontal strips. Thus the vertical trace $L$ on this fixed lift satisfies, for each signed field and $T=|X|$,
$$
 \begin{aligned}
 |L(Y)|&\le C_\delta\exp(\max(0,\Re(\alpha X))+\delta T),\\
 L(Y)&=-e^{\alpha X+\beta y_0}(1+o(1))
                          &&\text{if }\Re(\alpha X)\ge c T.              \tag{6}
 \end{aligned}
$$
This is (3) of the finite-coordinate proof. Its derivation on bounded lifted angles of $X$ only uses a fixed initial history for those angles and a bound $|dY/dT|\le C T^{-1-\nu}$ for some $\nu>0$. Both hold here by holomorphy at a fixed cutoff and the displayed derivative bound. In particular the proof uses the short actual $Y$ path even if $v$ winds many times.

Write $A(H)=\Re v(H)$ for real $H$. On fixed disks about large $H$, the estimates for a positive-real-part function on a disk of radius proportional to $H$ give
$$
                    |v'|\le C A(H)/H,\qquad |v''|\le C A(H)/H^2 .          \tag{7}
$$
For example map the right half-plane to the unit disk sending $v(H)$ to zero, apply Schwarz and invert on a half disk, then use Cauchy. We select a sequence of real $H$ tending to infinity with
$$
   \Re v'(H)\ge 3/2,\qquad
   \sup_{|z-H|\le C_0}|v'(z)/v'(H)-1|=o(1)                                \tag{8}
$$
for every fixed $C_0$. If $A(H)/H$ is bounded, (5) gives such points by the mean value theorem and (7). If unbounded, take first passages of $A(H)/H$ to increasing record levels. There $A'(H)\ge A(H)/H$, and (7) again gives (8).

Pass to a subsequence so $q_H=1/v'(H)$ has a limit $q$. We have $|q_H|\le2/3$, $\Re q_H>0$, and $|q_H|\ge c H^{-M}$ by (7). A nonzero limit has $\Re q>0$ since $\Re q_H\ge(3/2)|q_H|^2$. Start at $z_0=H+i\phi$ for a bounded angle chosen below. The turn $v=v(z_0)+i\theta$ in either orientation, for $|\theta|\le 2\pi$, lifts to
$$
             z(\theta)=z_0+i q_H\theta+o(|q_H|)|\theta|,\qquad
             z'(\theta)=i q_H(1+o(1)).                                    \tag{9}
$$
Indeed (8) gives injectivity and coverage by integrating on segments and applying Rouché on a fixed large disk. The constants can include any fixed bounded starting angles.

If $q\ne0$, take $\alpha e^{i\phi}=|\alpha|$ and choose the orientation with $\Im(q)\theta\ge0$. For $\theta$ measured along that turn the exponent divided by $e^H$ tends to $|\alpha|\Re e^{iq\theta}$. It has a strict maximum at zero because the modulus is at most one and $0<\Re q\le 2/3$. If $\Im q\ne0$, the derivative in the chosen orientation is strictly negative near zero by (9), so start the turn there. If $\Im q=0$, start the actual turn at a maximizer of $\Re(\alpha X)$ on a small two-sided interval around zero, using (9) on a slightly extended interval. This displacement tends to zero and the strict loss on the rest of the turn persists.

If $q=0$, pass to a further subsequence with $q_H/|q_H|\to q_*$ on the closed right semicircle. Choose a fixed $\phi$ with $\Re(\alpha e^{i\phi})>0$ and $\Re(i q_*\alpha e^{i\phi})\ne0$, and orient the turn to make the latter derivative negative. Throughout the turn the exponent remains uniformly positive after division by $e^H$ and its directional derivative before division is at most $-c e^H |q_H|$ by (9). This tends to $-\infty$.

In all cases (6) now gives bounded ratios $|L(Y)/L(Y_{\rm start})|$ on the turn, tending to zero at each fixed positive displacement including the end. For $q\ne0$ use the second line of (6) near the initial maximum and the first with a small fixed $\delta$ on the remaining compact interval. Subtracting the bounded regular trace in Section 3 of the finite-coordinate proof leaves the same conclusion. Its complete-turn inequality (5), whose constant is independent of the earlier winding, gives a contradiction by dominated convergence. This excludes the second line of (3).

## 3. A rapidly growing second pole

In the first line of (3), let $g=v-z+C_1$ with $C_1$ chosen so $\Re g\ge1$ by (4). Suppose $A(H)=\Re g(H)$ is unbounded along the positive real ray. Only $u=r_j$ remains possible. We will show this is incompatible with the pole of the horizontal incident transform. Choose real $H\to\infty$ with
$$
                  A(H)\to\infty,\qquad A'(H)\ge A(H) H^{-3/2}.            \tag{10}
$$
For example take first passages to increasing record levels of $A(H)\exp(2/\sqrt H)$. The analogue of (7) for $g$ shows $g'$ varies by $o(|g'(H)|)$ on every fixed disk there.

Use
$$
    R=2\sqrt{-\lambda XY}=e^h,\qquad s=R/(2X)=e^x,
    \quad h=z+g/2+\mathrm{const},\quad x=g/2+\mathrm{const}.
$$
At $H$, $h'=1+g'/2$ has modulus at least one and is comparable to $1+|g'|$ by (10). On a fixed large disk it varies by $o(|h'(H)|)$. We may therefore move $z$ by a bounded amount so that $h$ takes a central value $h_*$ with $\Re h_*=\Re h(H)$ and $\Im h_*$ the closest multiple of $2\pi$ to $\Im h(H)$. A fixed disk about $h_*$ is covered injectively, by the same segment and Rouché argument as above. On that disk $|dx/dh|$ is bounded and at the center it is at least $c H^{-3/2}$, since $dx/dh=g'/(2+g')$. Write
$$
          K=e^{\Re h_*},\qquad x_*=x(h_*),\qquad r=e^{\Re x_*}.
$$
The bounded derivative gives $r\to\infty$, and
$$
               K/r\asymp e^H,\qquad \log K+|x_*|+|h_*|\le C H^M .          \tag{11}
$$

We detail the changes in the [unequal-rate argument](two-growing-coordinates-unequal-rates.md), since $\log r/\log K$ could approach one. At each selected point take the amplitude $\mathcal A(x)$ of (10) there with the terminal rays through the actual $X,Y$ at the center. Now the integer shifts of the rays may depend on the center. They have size $O(H^M)$ by (11). Thus the entire product $\mathcal B=(e^x-\alpha)\mathcal A$ satisfies
$$
 \log^+|\mathcal B(x)|\le C(H^M+e^{|\Re x|}+|\Im x|),
             \qquad \mathcal B(x)=\alpha\quad(e^x=\alpha).                 \tag{12}
$$
Indeed the trace and derivative costs on a terminal ray are bounded in log modulus by $C(1+|\arg|+\sqrt{\text{radius}})$ on the fixed access, including the extra turns, as in (9) there. Integration against the decaying exponential gives (12). The incident term has exactly the same residue on every determination.

On a sufficiently small fixed $h$ disk about $h_*$ the normalized angular integral (3) there is $O(e^{-cK})$. In fact the unshifted circle has exponent $R\cos\theta$ with $R$ nearly positive. The terminal trace costs up to the endpoints are bounded in log modulus by
$$
            C(H^M+K/r+\sqrt{Kr})=o(K).
$$
On compact histories allow also $O(r)=o(K)$, and on extended tails multiply the preceding costs by the ray multiplier $t\ge1$, absorbed by the decay $e^{-cKt}$. These are the estimates needed for the circle truncation. A fixed $x$ neighborhood is free of poles since $r\to\infty$.

By the lower bound on $|dx/dh|$ at the center and the uniform second derivative bound on a smaller disk, the inverse exists on $|x-x_*|<4d$ for $d=c_3 H^{-3}$ with small fixed $c_3$. In the polynomial and differential estimates (5)–(7) of the unequal-rate proof take
$$
                          N=\lfloor r e^{H/2}\rfloor .
$$
On the fixed amplitude neighborhood the log bound is $C(H^M+r)=o(N)$, and $N/(K d^2)\le C H^6 e^{-H/2}$. The integrated Taylor error and the differential residual are bounded by
$$
              \exp(C(H^M+r))(CN/K)^N+O(e^{-cK})
                         \le e^{-c_4 N H}.
$$
The cost of iterating the differential inequality there is at most $e^{O(N)}$ on the source. The final term is at most $(CN/(K d^2))^N e^{O(N)+C(H^M+r)}$. Thus, including the multiplier,
$$
                 \log|\mathcal B|\le -c_5 N H
                               \quad (|x-x_*|\le d).                       \tag{13}
$$

Choose $x_0$ with $e^{x_0}=\alpha$ and $|\Im(x_0-x_*)|\le\pi$. In the disk centered at $x_0$ of radius $L=\log r+H/4+C_0$, with $C_0$ a sufficiently large constant, (12) gives the upper bound $M_0=C(H^M+r e^{H/4})$ for $\log|\mathcal B|$. Write $G$ for this disk's Green function with pole at $x_*$, normalized with singular part $-\log|x-x_*|$. On the $d$ circle about $x_*$ one has $G\le\log(2L/d)$ by the disk formula. At the center
$$
             G(x_0)=\log(L/|x_0-x_*|)\ge H/(4L).
$$
The maximum principle on the disk minus the $d$ disk, using (13), gives
$$
       \log|\alpha|\le M_0-\frac{c_5 N H}{\log(2L/d)}\,\frac{H}{4L}.
$$
This is impossible since $L$ grows at most polynomially in $H$ and $N$ has the factor $e^{H/2}$. Hence $A(H)$ is bounded.

## 4. Comparable logarithms

We have $\Re g(H)$ bounded on the real ray in every remaining case. Estimate (7) for $g$ gives $g'(H)=O(1/H)$, so $g(H)=O(\log H)$. On a smaller cone the disk argument giving (7) also yields $g(z)-g(H)=O(1)$ at $\Re z=H$. Thus $h=z+O(\log H)$, $dh/dz=1+O(1/H)$ and $x=O(\log H)$. The change to $h$ is injective and covers a smaller terminal cone by integration and Rouché. We obtain (1) of the exterior pole proof, namely $x(h)=o(|h|)$ and $dx/dh=o(1)$ on that cone. From there its Sections 1–3 use only this cone, the fixed lifted traces and the common zero identities. They force exact return after two turns and then the contradictory Laplace coefficient. This finishes the proof. Exchange the coordinates for the other projection.

**What worked.** A sector gives polynomial control of the opposite logarithm, with no fixed power imposed in advance. The full-turn comparison tolerates a shrinking change of angle. For two growing coordinates, the known pole value on every determination lets a disk comparison absorb polynomial losses even when the two scales are far apart.

**Where this stops.** Failure of a single inverse on every such sector allows ramification or escape along paths inside arbitrarily narrow sectors. The [horodisk theorem](infinite-fibers-over-every-exterior-horodisk.md) treats finite projections over a full horodisk but does not supply an inverse inside a sector.

[Checks](check_exterior_sectors.py) test the complex turn factors, the shrinking angle case and the Green function comparison at several polynomial growth rates. The comparison of growth rates is asymptotic. In the check with $\log r=H^7$ the leading gain still falls short at $H=100$, and exceeds the comparison term at $H=200,500$. The disk distances there need higher precision because their relative difference can fall below double precision.

# Rational exteriors against natural boundaries

Let $D$ be a planar sound-soft Jordan solid with a regular univalent exterior parametrization on the closed unit exterior
$$
       f(v)=av+b+\sum_{j=1}^N\frac{c_j}{v-p_j},\qquad
       a\ne0,\quad c_j\ne0,\quad 0<|p_j|<1 ,
$$
with distinct $p_j$. Fix any $k>0$ and one incident direction $d$.

**Theorem 1.** Suppose a bounded sound-soft competitor with connected exterior and $C^2$ boundary has a regular analytic Jordan boundary component with interior conformal map $P$. If $P$ is meromorphic up to a circular natural boundary $|q|=R>1$, meaning on $|q|<R$ with no meromorphic continuation across any point of that circle, then the complex far fields differ. It suffices that an open arc of the circle is such a barrier. No bound on the growth of $P$ is assumed.

The result uses the same inverse branches as the [theorem for totally disconnected singularities](rational-exteriors-and-disconnected-singularities.md), here called the preceding proof. It treats a different kind of singular set. For example $P(z)=z+\epsilon\sum_{j\ge1}b_j(z/2)^{2^j}$, $0<b_j\le1$, $\lim b_j^{1/2^j}=1$, has a natural boundary at radius two and is regular and one-to-one on a neighborhood of the closed disk for small enough $\epsilon\ne0$, as shown in the [example in Section 5 for disk arrays](disk-arrays-against-natural-boundaries.md).

Here is the local statement. Use independent complex coordinates $X=x_1+i x_2$, $Y=x_1-i x_2$.

**Theorem 2.** On a connected parameter domain let $Z(q),W(q)$ be nonconstant meromorphic functions giving a continued zero identity $U(Z(q),W(q))=0$ of the total field and the corresponding identity for its physical conjugate. We require the identities initially on reached germs as in Section 1 of the preceding proof. Suppose the domain includes a Jordan region with an open boundary arc $I$ through which $W$ extends meromorphically. Then $Z$ extends holomorphically from the region across a dense open subset of $I$.

For Theorem 1, equality of the far fields gives the two zero identities at a regular part of the proposed wall via the exterior of the competitor, including for a wall hidden inside $D$. Take $Z=P(q)$ and $W=\overline{P(1/\bar q)}$ in the intervening annulus. Both functions continue there and $W$ extends through the proposed barrier. Theorem 2 is a contradiction.

## 1. An estimate in a disk of parameters

Assume that no point in some open subarc admits holomorphic extension of $Z$. Shrink the arc and take a small Jordan patch along it with $W$ in a fixed regular disk for the second inverse equation of the preceding proof, including the closure. This is possible because $W$ is nonconstant and the excluded set of values is finite. Use a conformal map of the disk onto this patch, taking zero to an ordinary base and using the homeomorphic extension to its Jordan boundary. Denote this disk variable by $w$. The Weierstrass arguments at the edge will always use the original coordinate $q$.

On the patch take the list of all reachable inverse values $v_i$ for $f(v)=Z$ from one initial lift as in (3) of the preceding proof. Write $l$ for the list size and $n=N+1$ for the degree of $f$. The second parameter $u$ stays on a fixed determination over the regular disk. Put $P_0(w)=\prod_{i=1}^l v_i(w)$. This function and the elementary symmetric coefficients of the list are holomorphic on the disk by Section 1 of the preceding proof. In addition **$P_0$ has no zeros**. A zero would give a local lift with $v\to0$, hence $t=1/v\to\infty$. Write $T=B(t)=\overline{f(\bar t)}$. We could follow a ray to infinity in $T$ with $\Re(\beta T)\ge c |T|$, where $\beta=ikd/2$ and $d$ is written as a unit complex number. This is impossible by the estimate below. Local lifting at an isolated parameter point uses only the ordinary power factorization, allowing critical values.

We give the needed estimate also for small growth angles. Let $L$ bound the length of a compact representative of the initial part of the path in the punctured $t$ sphere, with a final radial segment in $T$ and bounded turns. Write $R_1=|T|$ and $\mu=\Re(\beta T)/R_1$, allowing either sign of $(\alpha,\beta)=\pm(ik\bar d/2,ikd/2)$ by using the two fields. A sequence of zeros is impossible when
$$
                \mu>0,\qquad
            \frac{\mu R_1}{1+L+\sqrt{(1+L)R_1}}\longrightarrow\infty .            \tag{1}
$$
Here $A(t)=f(1/t)$ tends to a finite value with derivative in $T$ of order $O(R_1^{-2})$. The second physical coordinate $Y$ stays bounded.

For detail consider the horizontal scattered trace $h(T)$ with the second coordinate at the anchor, on the determination of the final ray. On the original diagonal the scattered solution is $-e^{\alpha A(t)+\beta T}$. Use the integrated characteristic formula (4) of the [degree two proof](rational-exterior-degree-two.md) with the same $t$ path in both parameters. The vertical scattered trace there is the incident-subtracted trace at the exterior end of $B$. The loop and direct trace estimates in the proof of (2) of the preceding note apply to this end as well by exchanging the two variables. Consequently on a ray of angle $\arg T$ and running radius $s$ from a fixed large cutoff $s_0$ up to $R_1$,
$$
    h(s)+\int_{s_0}^s K(s,x)h(x)\,dx
           =-e^{\alpha A(t(s))+\beta s e^{i\arg T}}
                          +O(\exp(C(1+L+\sqrt{(1+L)R_1}))),
$$
where $h(s)$ denotes the value on that ray. By the differentiated Bessel series and the bound on the derivative of $A$,
$$
              |K(s,x)|\le C s x^{-2}\exp(C\sqrt{s/x-1}).
$$
We check that the integral at the terminal point is negligible without a fixed lower bound for $\mu$. The diagonal transport bound (4) of the [integral estimate](rational-maps-of-the-gap.md) gives on the first half $|h(x)|\le\exp(\mu x+C'(1+L+\sqrt{(1+L)R_1}))$. Indeed the known vertical total trace on the ray has this bound in variation by the incident formula and the small error with its derivative. On the compact prefix the continued traces and their variations are bounded by $\exp(C(1+L))$ by the compact loop estimates. Over the whole history the two coordinate lengths are $O(1+L)$ and $O(1+L+R_1)$ respectively, giving the stated cost in the ordered integral estimate.

For $s\ge R_1/2$ all contributions from $x\le R_1/2$ are at most $\exp(\mu R_1/2+C''(1+L+\sqrt{(1+L)R_1}))$. On $R_1/2\le x\le s$ the kernel is $O(1/R_1)$, so the unweighted Volterra inverse has uniformly bounded norm there by ordered iteration. Its correction to the incident term at $R_1$ is $O(e^{\mu R_1}/(\mu R_1))$, since the resolvent kernel is also $O(1/R_1)$. Thus $h(R_1)=-e^{\alpha A(t)+\beta T}(1+o(1))$ under (1). At the actual fixed-disk second coordinate the remaining horizontal integral has kernel $O(x^{-2})$. The same first-half estimate and the bounded inverse on the second half make it $o(e^{\mu R_1})$. All other terms are bounded by $\exp(C(1+L))$ because the second access is fixed and the physical coordinates bounded. This proves (1).

## 2. The product and its reciprocal grow at most polynomially

Let $h=\log|P_0|$, a real harmonic function on the parameter disk. We will prove
$$
             |h(w)|\le C\left(1+\log\frac1{1-|w|}\right).                    \tag{2}
$$
Suppose this fails. Let $H(r)=\max_{|w|=r}|h(w)|$, an increasing function convex in $\log r$. Fix $\epsilon=1/(100n^2)$. There are radii $r\to1$ with $H=H(r)\to\infty$ such that
$$
                   r+\delta<1,\quad \delta=e^{-\epsilon H},
                       \qquad H(r+\delta)\le H+1.                           \tag{3}
$$
Indeed begin where $H(r)/\log(1/(1-r))$ is arbitrarily large. If (3) fails, repeat with increments $e^{-\epsilon H(r)}$ until it holds. Since each failure increases $H$ by at least one, total displacement is at most $e^{-\epsilon H(r_{\rm start})}/(1-e^{-\epsilon})$, less than the initial distance to the boundary. The function is bounded on compact disks, proving termination.

Take $w_*=r e^{i\theta_*}$ realizing $H$ and choose $Q=P_0$ or $1/P_0$ so $|Q(w_*)|=e^H$. At this point the angular derivative of $\arg Q$ is at least one for large $H$. Indeed the radial derivative of $\log|Q|$ with respect to $\log r$ is at least the left slope of $H$ there by comparison on smaller circles. This slope tends to infinity by convexity. Now apply the Cauchy–Riemann equations. By (3), Cauchy bounds for the first two angular derivatives of $Q$ are $C e^H\delta^{-1}$ and $C e^H\delta^{-2}$ on this circle. On $|\theta-\theta_*|\le\delta^4$ its modulus is comparable to $e^H$ and the second derivative of $\log Q$ is $O(\delta^{-2})$.

If $Q=P_0$, one selected root is large with $X=Z=c_*Q+O(1)$, $c_*\ne0$, by (7) of the preceding proof. If $Q=1/P_0$, some root is close to zero and $Z$ is close to $f(0)$. Let $m$ be the order of $f(v)-f(0)$ at zero. Exactly $j$ roots in the selected list approach zero, with $1\le j\le m\le n$. All the other selected roots stay near fixed finite nonzero limits. For one small root on the angular interval we have
$$
            T=B(1/v)=c_* Q^{1/j}\left(1+O(e^{-H/n^2})\right),
                         \qquad c_*\ne0 .                                  \tag{4}
$$
Indeed, putting $\Delta=Z-f(0)$, each small root equals a nonzero constant times $\Delta^{1/m}(1+O(|\Delta|^{1/m}))$. The remaining factors have errors $O(|\Delta|^{1/n})$ or smaller by the local power factorizations at the other roots. Thus $|\Delta|\asymp e^{-mH/j}$ and taking the product gives (4). For large $H$ no critical value other than $f(0)$ is nearby, and a selected small root cannot be zero by (1). This permits consistent choices on the short interval. In either case only finitely many leading constants occur.

Write $T_1=X$ or $T_1=T$ in the two respective cases, and use $j=1$ in the first. The argument of the leading expression $c_*Q^{1/j}$ changes by at least $\delta^4/(2j)$ over the interval from $\theta_*$ to $\theta_*+\delta^4$ by the derivative bounds. Its change tends to zero. Since $e^{-H/n^2}=o(\delta^4)$, some nearby angle gives, for $\gamma=\alpha$ or $\beta$ as appropriate,
$$
                    |T_1|\asymp e^{H/j},\qquad
                 |\Re(\gamma T_1)|\ge c e^{H/j}\delta^4.                    \tag{5}
$$
We can perturb the angle slightly to avoid discrete exceptional points on the radial path.

The compact path length required for this determination satisfies
$$
                              L\le C(1+H)/\delta.                           \tag{6}
$$
Here the argument is especially simple on the disk. Choose the parallel cuts of the preceding proof with their directions avoiding all initial pair alignments at $w=0$. For a finite cut origin $b$ and direction $e^{i\psi}$ count intersections by the zeros of
$$
       \prod_{i,j=1}^l\left(v_i(e^{i\theta}\xi)-b-
                e^{2i\psi}\overline{(v_j(e^{i\theta}\bar\xi)-b)}\right).
$$
The product is holomorphic by separate symmetry, nonzero at zero independently of $\theta$, and bounded in log modulus above by $C(1+H)$ out to $r+\delta$ by (3) and (5) of the preceding proof. Jensen's formula gives (6) for the number of intersections since $\log((r+\delta)/r)\ge\delta/2$. As in that proof all possible starting sheets can be selected by a finite set of fixed paths. Between crossings the path can be replaced in the simply connected slit domain, giving bounded compact cost per crossing. At $v\to0$ choose the final access in a small disk meeting only the cut from zero. Inverting and passing to $T=B(1/v)$ requires only bounded terminal turns.

In the first case (5)–(6) contradict (2) of the preceding proof with the other coordinate fixed in a regular disk. In the second they contradict (1), choosing the growing sign. Indeed
$$
        \frac1j-4\epsilon>
                \max\left(\epsilon,\frac{1/j+\epsilon}{2}\right)
                    \quad(1\le j\le n).
$$
This proves (2). The reciprocal bound matters in the next step.

## 3. A boundary arc cannot block all continuations

Keep the parameter disk and the open boundary arc corresponding to the proposed barrier. A sequence approaching that arc cannot have $v_i$ tending to a finite ordinary value on one fixed local determination. As in Section 2 of the preceding proof, in the original coordinate $q$ isolate the limiting root of $U(z,W(q))$ after removing any common power of $q-q_*$. Choose a small root circle on which the equation has no zeros near $q_*$. In a connected one-sided patch the graph cannot leave that circle by continuation up to a first exit. Such patches exist by the Jordan homeomorphism, for example images of small disk caps. Preparation and deletion of repeated factors now continue the root across a nearby boundary point away from the isolated zeros and poles of the discriminant and coefficients. Shrink the patch first so every boundary point considered is close enough to $q_*$. This gives the forbidden extension. In particular the argument applies to a path converging to an ordinary $v$ value, since its tail has a fixed determination. It also applies along a subsequence if $v$ follows initial portions of one fixed path with ordinary limit.

We show $h$ is bounded above near each closed subarc in the proposed barrier. Otherwise choose $w_i$ approaching an interior point of the arc with $h(w_i)\to+\infty$. Take an angular sector strictly within the arc around that point, with inner circle $|w|=r_0>0$. Consider the component containing $w_i$ of
$$
                h(w)>m_i,\qquad m_i=h(w_i)/2 ,
$$
within this sector. It misses the inner circle for large $i$. We show that the component reaches a radial side inside the disk.

On this component $Z$ is large, with the unique selected large root. Lift from a regular starting point near $w_i$ a path in the $Z$ plane staying at modulus at least half the starting modulus, ending on a growing ray to infinity, and avoiding the countably many critical and exceptional values. Use the large inverse branch throughout. Along the lift $h\ge h(w_i)-C$ by (4)–(5) of the preceding proof and the product comparison for the large root. Thus there is no exit across the level $m_i$. A finite stop of the lift before meeting a side is impossible. An interior cluster point permits local inversion. A cluster point on the closed outer arc, including either corner, contradicts the fixed-determination argument. If the entire ray lifts in the sector, the preceding proof's estimate (2) contradicts the growing incident exponential since the other variable stays on its regular disk. Thus the lift must reach a radial side inside the disk.

Passing to a subsequence and narrowing the sector between the limiting angle of $w_i$ and that side, we obtain arcs crossing between two fixed radial sides with $h\ge m_i$ throughout. Use subarcs between the last contact with one side and first contact with the other. The arcs may be taken simple by polygonal approximation in the strict superlevel set. They approach the outer circle uniformly since $h$ is bounded on compact subsets.

Write $\theta_1,\theta_2$ for these new sides and $\nu=\pi/(\theta_2-\theta_1)$. On the two sides and the inner circle the harmonic function
$$
               h(w)+B(w),\qquad
     B(w)=C_0+C_1\sum_{j=1}^2 \log\frac{2}{|w-e^{i\theta_j}|}
$$
is nonnegative for suitable positive constants by (2). Also $B\ge0$ throughout. For $w=\rho e^{i\theta}$ in the sector put
$$
          b(w)=(\rho^\nu-r_0^{2\nu}\rho^{-\nu})
                            \sin(\nu(\theta-\theta_1)).
$$
This is harmonic, positive inside, at most one and zero on the sides and inner circle. Below each crossing arc the minimum principle gives $h+B\ge m_i b$. A fixed interior point in the lower part of the sector belongs to all these regions for large $i$, which is impossible as $m_i\to\infty$. This proves the claimed upper bound.

The symmetric coefficients of the list are now bounded on a smaller patch adjoining an open subarc, by (5) of the preceding proof. Parametrize this smaller Jordan patch by a disk. The coefficients have radial limits almost everywhere on the subarc. As before, the limiting polynomial cannot have an ordinary root along such a radius by the fixed-determination argument. Hence almost everywhere on the subarc all roots belong to a fixed finite exceptional set. There are only finitely many such polynomials, forcing all the bounded coefficients to be constant by boundary uniqueness on a set of positive angular measure. This contradicts nonconstancy of $Z$, completing the proof.

**What worked.** The absence of zeros of the product gives a harmonic logarithm. Counting cut crossings bounds both signs of this logarithm, so that a high positive level cannot cross a fixed angular sector near the boundary. The argument requires just a patch where the opposite coordinate is regular.

**Where this stops.** Continuation on a dense open subset does not imply single-valued meromorphic extension through the full edge. A branch point can prevent that conclusion. No restriction on an arbitrary smooth competitor follows unless the needed continuation in the parameter is available.

[Checks](check_rational_natural_boundaries.py) test the angular displacement at a multiple root, the exponential comparison and the harmonic functions in the sector.

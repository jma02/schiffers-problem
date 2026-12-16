# One incident wave near any planar segment

Use planar sound-soft obstacles with $C^2$ boundary and connected exterior. They are closed solids and may have several components unless connectedness is specified. Scale lengths by the wavenumber, so $k=1$.

**Theorem 1.** For every fixed enclosing radius $R$ there is $\delta(R)>0$ such that a **connected** obstacle in $\overline B_R$ lying within distance $\delta(R)$ of a straight line is determined by the full complex far field for **any single incident plane wave**. The competitor is unrestricted in size, orientation and component count.

Consequently two directions chosen in advance always suffice in this class, including opposite directions, with a thickness independent of the two directions. The enclosing radius can be arbitrarily large. The thickness is qualitative.

We use the following statement in the limit. The proof treats the direction in which the growth estimate for [two nonparallel waves](two-nonparallel-waves-near-any-segment.md) degenerates. We call that proof the segment argument and use its notation.

**Theorem 2.** Let $I=[-a,a]$, $a>0$, be a segment of the real axis. Suppose $U\in H^1_{\rm loc}(\mathbb R^2)$ satisfies Helmholtz off $I$, has zero trace on $I$, and is a plane wave plus an outgoing field at infinity. Then $U$ has no real analytic zero arc off $I$.

Theorem 2 implies Theorem 1 by [Section 5 of the segment argument](two-nonparallel-waves-near-any-segment.md#5-passing-from-thin-obstacles-to-the-segment) with just one field. For clarity, the limiting direction is obtained by compactness of the unit circle. The same energy estimate gives a fixed enclosing ball for a matching competitor and convergence to the field of the segment, or to a plane wave in the point case. A disagreement region of positive lower area gives a nonzero, compactly supported $H^1$ limit $W$ of the restrictions of the total fields extended by zero. The quotient $W/U$ is an $H^1_{\rm loc}$ indicator off the segment and the zeros of $U$. Theorem 2 makes the latter locally finite there by the real analytic nodal arc argument in that section. The quotient must therefore be constant on a connected set and is zero far out, a contradiction.

## 1. What remains to prove in the two logarithms

Use $\Phi(s)=a\cosh s$ and the coordinates
$$
          z=\Phi(s),\quad w=\Phi(t),\qquad
              u=e^s,\quad v=e^t,\qquad L=s+t .
$$
The entire functions $T_+,T_-$ for $U,\bar U$ from [Section 1 of the segment argument](two-nonparallel-waves-near-any-segment.md#1-two-independent-complex-coordinates) satisfy
$$
 \begin{split}
    T_{st}&=-\tfrac14\Phi'(s)\Phi'(t)T,\\
    T(s+2\pi i,t-2\pi i)&=T(s,t),\qquad T(-t,-s)=-T(s,t).
 \end{split}                                                       \tag{1}
$$
Thus joint zeros can be studied in $(u,L)\in\mathbb C^*\times\mathbb C$, with $v=e^L/u$. With $d=d_x+i d_y$ the incident factors for the two signs are
$$
                 P_\pm(z,w)=\exp\big(\pm i(\bar d z+d w)/2\big).
$$
We use three facts proved for a single wave in the segment argument.

* By (11) there, each $T$ has the form
$$
                     T=G(u,v)+L M(z,w),                           \tag{2}
$$
with $G$ holomorphic on the product of punctured planes and $M$ entire in $z,w$. It is the logarithm coefficient in the exterior Green formula. In particular $M$ is an integral of $J_0(\sqrt{(z-b)(w-\bar b)})$ and first source derivatives over a fixed circle of source points $b$.
* There are no joint zeros with $L=X$ real tending to $+\infty$ and $|\log|u|-X/2|$ bounded. This is precisely the argument of (9)–(10) there once comparability is assumed. Both scattered terms tend to zero and the two incident factors have product one.
* For $x=\log|u|\ge y=\log|v|$ and $x+y>0$, at joint zeros with $x$ large we have
$$
     |\Im(\bar d u)|\le
        C\left(1+e^{|y|}+|L|
                      +\sqrt{|u|(1+e^{|y|}+|L|)}\right).           \tag{3}
$$
Indeed apply (7) of the segment argument to both signs, then use $z=(a/2)(u+1/u)$ and $|w|\le C e^{|y|}$. For $y\ge x$ interchange $u,v$ and conjugate the direction in (3). This follows by conjugate interchange of $s,t$. In particular, over compact sets of $\Re L>B$ with $B$ sufficiently large, a large $u$ lies in small sectors about $\pm d$, and a large $v$ in small sectors about $\pm\bar d$. The sectors can be chosen of half-angle less than $\pi/8$ by increasing $B$.

We will prove that **no irreducible joint zero curve with nonconstant $L$ enters $\Re L>B$**. First we prove properness over this half-plane for such a curve. This is the main step. In contrast to two nonparallel waves, estimate (3) only confines the possible directions of escape. We need the asymptotics of both fields when $u$ goes to infinity and $v$ goes to zero together. After proving properness we use the sectors in (3) once more to rule out the curve.

## 2. Removing the change on circling an endpoint

In this section work with either sign, writing $T,P,M$ without the subscript. On the physical slit exterior the difference between $U$ and its reflection in the real axis is exactly the corresponding difference of the incident waves. Indeed the difference of the scattered fields has zero trace on the slit and is outgoing, and hence vanishes. One can prove uniqueness by Green's identity on the cut disk and Rellich's lemma. The zero-trace test is justified by first truncating boundedly and cutting off the two endpoints with logarithmic cutoffs, then using zero trace on the straight pieces. Equivalently the odd difference of the scattered fields extends as a free solution across the line by odd reflection and the endpoints are removable in $H^1$. Thus by diagonal continuation
$$
                  T(s,t)-T(t,s)=P(z,w)-P(w,z).                    \tag{4}
$$

Let $\Re s$ be large positive and $\Re t$ large negative. Subtract the value with the second parameter reflected,
$$
                      D(s,t)=T(s,t)-T(s,-t).
$$
By (1) and (4) this is even in $s$. By (2) it is $2\pi i$ periodic in $s$. Consequently $D$ is entire in $z$, including $z=\pm a$ by evenness at the branch points. For $|w|$ large use the lift $\Re t<0$ with logarithm
$$
                 \ell_w=-t+\log(a/2)+\log(1+e^{2t}).
$$
Increasing $\ell_w$ by $2\pi i$ decreases $t$ by $2\pi i$, and $D$ changes by $-4\pi i M(z,w)$. In these developed variables $D_{zw}=-D/4$.

For complex order $\nu$ put
$$
 B_\nu(z,w)=\sum_{j\ge0}
       \frac{(-z/2)^j(w/2)^{j+\nu}}{j!\,\Gamma(j+\nu+1)} .
                                                                    \tag{5}
$$
Write $\dot B_n$ for the order derivative at the integer $n$. Each function in (5) satisfies the same mixed equation and is entire in $z$. At integral order $B_n$ is also entire in $w$ and $\dot B_n$ increases by $2\pi i B_n$ on increasing $\ell_w$ by $2\pi i$. By [the Bessel series](https://dlmf.nist.gov/10.2#E2), when $z,w$ are large, put
$$
     \ell_z=s+\log(a/2)+\log(1+e^{-2s}),\quad
     \lambda=(\ell_z+\ell_w)/2,\quad \xi=(\ell_z-\ell_w)/2,
           \qquad r=e^\lambda,\quad q=e^\xi .
$$
Then $z=rq,\ w=r/q$ and $B_\nu=e^{-\nu\xi}J_\nu(r)$ with the indicated logarithm of $r$.

We claim the exact expansion
$$
       D=\sum_{n\in\mathbb Z}\big(e_n B_n-2m_n\dot B_n\big),\qquad
                       M=\sum_{n\in\mathbb Z} m_n B_n              \tag{6}
$$
on the lift of $|w|$ sufficiently large, with coefficients satisfying for $h\ge0$
$$
        |m_{\pm h}|+|e_{-h}|\le C^{h+1}/h!,
                       \qquad |e_h|\le C^{h+1}.                   \tag{7}
$$

First, the entire mixed equation determines $M$ by its two axis values. In (5) the axis terms are $(w/2)^h/h!$ at $z=0$ for $n=h\ge0$ and $(-z/2)^h/h!$ at $w=0$ for $n=-h\le0$. The axis values of $M$ are bounded by $C\exp(C\sqrt{|w|})$ and $C\exp(C\sqrt{|z|})$ respectively by its source formula and the order-zero series. Cauchy estimates on circles of radius $h^2$ give the claimed bounds on $m_{\pm h}$. The resulting normally convergent series agrees on both axes and hence everywhere by the mixed equation.

For $|w|$ sufficiently large, the sum $\sum m_n\dot B_n$ converges normally. For fixed such $w$ with bounded logarithm it is bounded by $C_w\exp(C_w\sqrt{|z|})$, uniformly on compact subsets of the lifted region. At $z=0$ with bounded argument of $w$ it is bounded by $C\exp(C\sqrt{|w|})$. Here are details for the potentially singular orders. Differentiating a term with $j+n\ge0$ costs at most a factor $C(1+|\ell_w|+\log(2+j+|n|))$ in the absolute series. For $n=-h<0$ and $j\ge h$, use $j!\ge h!(j-h)!$ and (7) for $m_{-h}$, giving two factorial-square sums in $h$ and $j-h$. For $j<h$, differentiation of the reciprocal gamma function contributes $(h-j-1)!$ in modulus. Including $m_{-h}$, this term is bounded by
$$
                    C\,\frac{(C|z|)^j}{(j!)^2}
                              (C/|w|)^{h-j} ,
$$
by $h!\ge j!(h-j)!$. This tail is geometric. For $n\ge0$ use $(j+n)!\ge j!n!$ directly. These estimates prove all the assertions.

It follows that $E=D+2\sum m_n\dot B_n$ is entire in $z$, single valued for $|w|$ large and satisfies $E_{zw}=-E/4$. In fact $E$ is entire in both variables. Write $E=\sum_{j\ge0}E_j(w)z^j$. Since $E_j=-4(j+1)E_{j+1}'$, each $E_j$ has primitives of all orders in that exterior annulus. Its Laurent expansion therefore has no negative terms. Equivalently the negative Laurent coefficients in $w$ of $E$ vanish identically in $z$, which proves joint extension by the Cauchy formula.

For $w$ on a fixed large circle, $D$ is bounded by $C\exp(C\sqrt{|z|})$ for a bounded choice of arguments. Indeed choose $\Re s$ positive and large with bounded imaginary part for large $|z|$. Apply (7) of the segment argument with the path to the fixed second parameter of bounded length, both for $t$ and $-t$. The incident terms cancel since $\Phi(t)=\Phi(-t)$. At $z=0$ formula (4) of that argument gives $|D(0,w)|\le C\exp(C|w|)$ for bounded arguments, taking $s=i\pi/2$ and paths through the imaginary axis. Thus $E(z,0)$ has the square-root exponential bound by the Cauchy formula in $w$, and $E(0,w)$ has the exponential bound. Expand on the axes again, using radii $h^2$ and $h$, respectively. This gives (6)–(7). In particular a one-sided factorial bound is sufficient for the $e_n$.

## 3. The expansion as the two coordinates approach different ends

For $\Re\xi>B_1$ sufficiently large and $|r|\to\infty$ we have, for each sign,
$$
  T_\pm(s,t)-P_\pm(z,w)=
    r^{-1/2}\big(e^{ir} A_{\pm,+}(\xi)+ e^{-ir} A_{\pm,-}(\xi)
                                     +o(e^{|\Im r|})\big).         \tag{8}
$$
The error is uniform on compact subsets in $\xi$ and on each fixed closed sector $|\Im\lambda-j\pi|\le3\pi/4$, $j$ an integer. The four coefficients are holomorphic on that half-plane of $\xi$, for each such choice of sector. No one of them is identically zero.

To verify (8), first consider $T_\pm(s,-t)-P_\pm(z,w)$. This is the ordinary large-end Green representation. The logarithm for a source $b$ equals
$$
                 2\lambda+\log(1-b/z)+\log(1-\bar b/w).
$$
The corresponding square root is
$$
              r-(b/q+\bar b q)/2+O(1/r).
$$
These estimates are uniform also after one source derivative. Use the [large-argument Hankel expansions](https://dlmf.nist.gov/10.17#E5) on the principal sector, and [continuation](https://dlmf.nist.gov/10.11) on rotated sectors. Rotation by integral multiples of $\pi$ only takes fixed linear combinations of the two order-zero solutions and changes the phases of their square roots. This gives (8) for this part with holomorphic coefficients.

For the other part, $D$, insert
$$
              B_n=q^{-n}J_n(r),\qquad
           \dot B_n=q^{-n}(\dot J_n(r)-\xi J_n(r))                 \tag{9}
$$
in (6). At every fixed integer order the functions $J_n,\dot J_n$ admit the same type of two exponential expansion. Indeed $\dot J_0=(\pi/2)Y_0$, $\dot J_1=(\pi/2)Y_1+J_0/r$, from [the order derivatives](https://dlmf.nist.gov/10.15) or differentiating the order reflection formula and the radial recurrence. Use the [order recurrence](https://dlmf.nist.gov/10.6#E1) and its derivative in both directions. On rotated sectors one can also use $J_\nu(e^{ij\pi}r)=e^{ij\pi\nu}J_\nu(r)$ on the continued branch.

Here is justification for summing the expansions. For $|r|\ge1$, the [integer integral for $J_n$](https://dlmf.nist.gov/10.9#E2) gives
$$
               |J_n(r)|\le C(1+|n|)|r|^{-1/2}e^{|\Im r|}.
$$
For example use the full periodic integral with phase $r\cos\theta$ and amplitude of modulus one with derivative bounded by $|n|$. Remove intervals of length $O(|r|^{-1/2})$ at the two stationary points and integrate by parts once on the remainder, using the derivative of the complex exponential itself. The factor $1/\sin\theta$ and its derivative cost at most $C\sqrt{|r|}$ after including the endpoints and integration. This suffices for the geometric positive tail of the $e_n$ when $|q|$ is large.

For the order derivatives a coarser bound suffices. Starting with orders zero and one, the recurrence and its derivative give for $h=|n|$
$$
      |J_n(r)|+|\dot J_n(r)|\le
       C_j |r|^{-1/2}e^{|\Im r|}
               (1+C(h+1)/|r|)^{h+1}.                             \tag{10}
$$
At each step bound both functions and their preceding values by a common maximum, using the multiplier $1+(2h+2)/|r|$ up to index $h$. After the factorial weight in (7) and multiplication by $|q|^{\pm h}$ on a fixed compact set, the last factor costs at most a polynomial in $h+1$ times $[C'(1/h+1/|r|)]^h$ for $h\ge1$. This is summable uniformly for large $|r|$. Truncate first and then increase the truncation to obtain (8), including local normal convergence of the leading coefficients.

To prove nonvanishing, $M$ for each sign is nonzero. In the Green formula its kernel is a nonzero multiple of $J_0$ and the corresponding source derivatives, in place of the Hankel kernel and those derivatives. In physical directions one of the two leading radial exponentials in this $J_0$ representation has coefficient a nonzero constant times the original scattered far field, or its conjugate. This follows from $2J_0=H_0^{(1)}+H_0^{(2)}$ with the same Green data. That pattern cannot vanish identically since then the incident plane would vanish on the segment. Moreover each radial exponential in the large-$r$ expansion of $M$ has a coefficient not identically zero in $\xi$. Indeed by (6) that coefficient has Laurent series in $q$ with terms $m_n q^{-n}$ multiplied by nonzero constants from the two exponentials of $J_n$. On a rotated sector the integer order changes only by an overall phase per order and a possible interchange. The series converges normally by (7).

Increase $\xi$ by $2\pi i$ holding $\lambda$ fixed. This changes $s,t$ by $2\pi i$ each, so the left side of (8) increases by $4\pi i M$ by (2). The same identity holds separately for each leading coefficient. To see uniqueness of those coefficients, take $r$ on the central real ray of the sector, of either sign, and separate the two oscillations there. Thus each $A_{\pm,\pm}$ has nonzero increment as a function, proving the assertion.

## 4. Properness, including at the exceptional coefficients

Let $X$ be the normalization of a closed irreducible joint zero curve in $(u,L)$ on which $L$ is nonconstant. The normalization map is proper. Take $B$ sufficiently large for the sector conclusions of (3) and for $B/2>B_1$. Write $\mathcal H=\{\Re L>B\}$.

Suppose $L\to L_0\in\mathcal H$ and $|u|\to\infty$. Then $v\to0$ and in the notation of Section 2,
$$
              \xi=L/2+o(1),\qquad
              |r|\sim (a/2)|u|e^{-\Re L/2}\to\infty .
$$
By the simultaneous period in (1) keep $\Im\lambda$ between $-\pi$ and $\pi$. Only the sectors $j=0,1,-1$ are needed. We first treat a point $L_0$ at which all coefficients of (8) at $\xi=L_0/2$ for these sectors are nonzero. Also require the same at $\bar L_0/2$ to handle $|v|\to\infty$ by conjugate interchange. This excludes a discrete subset of $\mathcal H$ by Section 3.

At a joint zero the two remainders on the left of (8) have product one. Hence $|\Im r|$ must tend to infinity along an escaping sequence. After extraction use a single sector and let $\epsilon\in\{1,-1\}$ be the sign for which $|e^{\epsilon i r}|=e^{|\Im r|}$. The other exponential is negligible. Therefore
$$
       1=\frac{e^{2\epsilon i r}}{r}
             \big(A_{+,\epsilon}(L_0/2) A_{-,\epsilon}(L_0/2)+o(1)\big).
                                                                    \tag{11}
$$
It follows that $|\Im r|=\tfrac12\log|r|+O(1)$, and both remainders individually have moduli bounded above and away from zero. In particular
$$
         \left|\Im\left(r\,\frac{\bar d q+d/q}{2}\right)\right|=O(1).
$$
Since $r/|r|$ tends along a subsequence to $1$ or $-1$, a necessary condition is
$$
                    \Im(\bar d e^{L_0/2}+d e^{-L_0/2})=0.          \tag{12}
$$

Even when (12) holds, (11) supplies a further restriction. Since $\Re r=\pm |r|+o(1)$ on the corresponding subsequences, the possible limits of $e^{2i|r|}$ belong to a finite set. Indeed the phase of (11) fixes that limit for each choice of sector, sign of $\Re r$ and $\epsilon$. Choose $\theta$ with $e^{2i\theta}$ outside this finite set. There is a small disk $B'$ about $L_0$ and an integer $N$ such that on the large-$u$ end there are **no** joint zeros with
$$
                         L\in B',\qquad |r|=\theta+n\pi,
                                                    \quad n\ge N. \tag{13}
$$
Otherwise a sequence with $L\to L_0$ and $n\to\infty$ contradicts the phase restriction. The modulus $|r|=\sqrt{|zw|}$ is single valued. Here the large-$u$ end can be defined by $|u|>C$ for a fixed sufficiently large $C$ over $\overline{B'}$, and $N$ taken so large that (13) lies above the values on $|u|=C$.

On $X$ consider $L\in B'$ and $|u|>C$ with $|r|$ between two successive forbidden radii. Projection to $B'$ is proper on this portion. Over compact subsets $|u|$ stays bounded by the upper radius and away from the cutoff $C$, and both ends of the interval of radii are excluded. Its image is also open by nonconstancy of $L$. Thus if this portion is nonempty its image is all of $B'$. If infinitely many bands were occupied there would be escaping points at a fixed $L_1\in B'$ violating (12), since the holomorphic expression in (12) is nonconstant. This proves local boundedness of $|u|$ on the curve over a neighborhood of $L_0$. Apply the same argument after conjugate interchange for $|v|$. This proves properness locally off the discrete exceptional set.

Now isolate one exceptional value $L_0$ in a small disk within $\mathcal H$. Over the punctured disk the map on $X$ is proper and has finite degree if nonempty, by connectedness of the punctured disk and discreteness of the fibers. We explain why sheets cannot disappear at its center. Over this disk the sectors of (3) omit a neighborhood of some fixed sufficiently large value $u_0$ of $u$ (take its direction perpendicular to $d$). The function $h=1/(u-u_0)$ is bounded there. The elementary symmetric functions of its values on the fibers, counted with multiplicities, extend holomorphically through the puncture by boundedness. They are holomorphic at branch values by the same removability argument. Thus the multiset of $h$ values has a limiting multiset at the center, by continuity of the roots of a monic polynomial.

A cluster of roots tending to zero would consist of $|u|\to\infty$. Separate the cluster from all other roots by a fixed small circle in the $h$-plane. On a smaller punctured disk the sum over that cluster of
$$
                            \Re\big((d/u)^2\big)
$$
is strictly positive by the sectors in (3). It is harmonic, since it is the real part of the sum of a holomorphic function over the cluster, and it tends to zero at the puncture. Removability and the minimum principle contradict this. Likewise a cluster tending to $-1/u_0$ would have $u\to0$ and $|v|\to\infty$, so the same proof uses $\Re((\bar d/v)^2)$. This excludes escape on the punctured disk. A point of $X$ over the center is approached by points over the punctured disk since $L$ is nonconstant, so the same bounds hold at the center. Properness over $\mathcal H$ follows.

## 5. The growth contradiction

Suppose $X$ enters $\mathcal H$. Its image there is open and closed, so $X$ covers $\mathcal H$ with some finite positive degree $p$. For $L=X_0$ real tending to $+\infty$, along every sheet
$$
                     |\log|u|-X_0/2|\longrightarrow\infty         \tag{14}
$$
uniformly, by the second fact in Section 1. Each point thus has either $|u|/e^{X_0/2}$ or $|v|/e^{X_0/2}$ tending to infinity, with the other tending to zero. We must rule out such sheets even when they are ramified. The following argument shows that the dominant coordinate cannot grow rapidly enough.

For $|L-X_0|<1$, take a large fixed $K$. When $|u|\ge K e^{X_0/2}$, (3) implies that $u$ lies in the sectors of half-angle $\pi/8$ about $\pm d$, for sufficiently large $K$ and all large $X_0$. In fact
$$
                \frac{e^{|y|}}{|u|}
              =\max\left(\frac{e^{\Re L}}{|u|^2},e^{-\Re L}\right)
              \le \max(e/K^2,e^{1-X_0}) ,
$$
and $|L|/|u|$ tends uniformly to zero there. Here the number $e$ in $e/K^2$ is the base of the natural exponential. If $|u|/e^{X_0/2}\to\infty$ the sector widths tend to zero. The analogous assertions hold for $v$ about $\pm\bar d$.

On this disk of $L$ values form the $p$ values with multiplicities of
$$
                H=\left(1+\frac{(\bar d u)^2}{4K^2 e^{X_0}}\right)^{-1}.
$$
They are uniformly bounded with positive real part. Below the cutoff $K e^{X_0/2}$ the added term has modulus at most $1/4$, and above it that term has positive real part. At the center all roots approach the set $\{0,1\}$ uniformly as $X_0$ increases, by (14). On a disk $|L-X_0|<\rho$ with $\rho>0$ independent of large $X_0$, these roots split into clusters $|H|<1/4$ and $|H-1|<1/4$, of fixed sizes locally. Indeed the elementary symmetric functions are holomorphic and bounded independently of $X_0$ on the unit disk. Cauchy's estimate bounds their variation and the polynomials at the centers approach the finite list $H^b(H-1)^{p-b}$, $0\le b\le p$. Apply Rouché's theorem on the two small circles.

On the cluster near zero the sum of the real parts is positive harmonic if the cluster is nonempty, and tends to zero at the center. Harnack's inequality gives convergence to zero uniformly on the disk of radius $\rho/2$. Since $|H|<1/4$ requires the sector condition, $|\arg H|<\pi/4$ there. Consequently $|H|$ tends to zero uniformly on this smaller disk for every member of that cluster. This gives $|u|/e^{X_0/2}\to\infty$ there. Perform the same construction with $v$ and $\bar d$ in place of $u$ and $d$. Its small cluster is disjoint from the first, since $|uv|=e^{\Re L}$. The two clusters exhaust all sheets by their sizes at the center. Thus on the smaller disk the first cluster consists exactly of the sheets with $|u|>|v|$, and the second of those with $|v|>|u|$.

For real $X_0$ sufficiently large the number $b$ of sheets of the first type is therefore constant. If $b>0$, consider the locally holomorphic sum
$$
                  S(L)=\sum_{|u|>|v|}
                                  \log\big((\bar d u)^2\big)
$$
with principal logarithms. This is well defined on the disk of radius $\rho/2$ since the sectors shrink to the two rays and the squares point close to the positive real axis. The sum extends across ramification and the definitions agree on overlapping disks. Its imaginary part tends uniformly to zero on these disks as $X_0\to\infty$. The interior gradient estimate for the imaginary part and the Cauchy–Riemann equations imply $|S'(X_0)|\to0$. Hence $\Re S(X_0)=o(X_0)$. But $\Re S(X_0)=\sum 2\log|u|\ge b X_0$, a contradiction. If $b=0$ use the $v$ cluster in exactly the same way, summing $\log((d v)^2)$. This excludes the curve from $\mathcal H$. The identity $T(-t,-s)=-T(s,t)$ excludes $\Re L<-B$.

## 6. Concluding on the physical sheet

By [Section 3 of the segment argument](two-nonparallel-waves-near-any-segment.md#3-descending-the-common-zeros-to-two-punctured-planes), a real common zero arc of $U,\bar U$ gives a closed irreducible curve $Y$ in $(u,v)\in(\mathbb C^*)^2$. The descent there uses only one conjugate pair. Its minor is nontrivial by (12) of that argument and the nonvanishing of $M$ proved above. On the normalization, the quotient $-G/M$ gives a holomorphic logarithm of $uv$ for which the joint equations hold, unless the germ lies entirely in $M=G=0$, when all logarithms work. If $uv$ is nonconstant, these lifted germs lie on joint zero curves with nonconstant $L$ in the coordinates (5) of that argument. To be explicit, the preimage of $Y$ under $(u,L)\mapsto(u,e^L/u)$ is analytic, and the local lifted branches satisfying the two equations continue on irreducible components of their common zero set. Thus Sections 4–5 give $e^{-B}\le |uv|\le e^B$ on $Y$, including exceptional points by continuity.

Projection to $u$ is now proper and nonconstant, and the bounded symmetric functions of the products $uv$ in its fibers are constant on $\mathbb C^*$. Therefore $uv$ must be constant. On the physical arc this is $|u|^2$. The resulting ellipse is impossible by [Section 4 of the segment argument](two-nonparallel-waves-near-any-segment.md#4-a-confocal-ellipse-cannot-be-a-zero-wall), which uses only one field. This proves Theorem 2. $\square$

**What worked.** The difference $T(s,t)-T(s,-t)$ is entire in the first developed coordinate. Removing its logarithmic increment by order derivatives gives an expansion with different bounds in positive and negative orders. A product of the two scattered remainders then restricts escaping zeros to separated bands, and the shrinking angular sectors rule out a finite covering of the half-plane.

**What did not suffice.** The sector estimate alone leaves open escape along the two directions where the incident exponential has negligible real exponent. Ignoring isolated zeros of the leading coefficients would also leave a gap in properness. The proof uses a single limiting segment. It gives no rigidity for an arbitrary obstacle with curved boundary. The [checks](check_one_wave_near_any_segment.py) address the sheet changes, Bessel series, asymptotic expansions and sector estimates. They do not replace the analytic proof.

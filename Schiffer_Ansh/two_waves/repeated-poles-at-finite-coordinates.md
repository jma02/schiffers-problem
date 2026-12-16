# A finite second coordinate at a pole of arbitrary order

We prove a local exclusion used in the two-wave problem. The exclusion itself needs only **one** incident direction. The main issue is a pole of order $m\ge2$. The kernel in a full turn about this pole can be exponentially large, so the bounded-kernel proof for a simple pole does not apply.

Use the planar rational exterior map
$$
 f(w)=a w+b+\sum_{j=1}^N\sum_{\ell=1}^{m_j} c_{j,\ell}(w-p_j)^{-\ell},
 \qquad 0<|p_j|<1,\quad a c_{j,m_j}\ne0,                                \tag{1}
$$
regular and injective on the closed exterior in the sphere, with distinct $p_j$. In the notation of the [continuation formula](rational-exteriors-and-algebraic-arcs.md), put
$$
 X=A(t)=f(1/t)-f(1),\qquad Y=B(u)=\overline{f(\bar u)-f(1)},\qquad
 \lambda=k^2/4,\qquad J(s)=\sum_{n\ge0}\frac{(-\lambda s)^n}{(n!)^2}.
$$
Fix lifts of $t=0$ and $u=1/p_j$. Here $X$ has a simple pole, and $Y$ has a regular parameter $y=Y-B(1/p_j)$ since $B'(1/p_j)\ne0$. Write
$$
 P(y)=A(u)=c y^{-m}(1+O(y)),\qquad c\ne0,\quad m=m_j .
$$

**Proposition.** The two lifts cannot have a nonzero common part of their singular height measures on the parameter disk of a reached off-rim zero curve of the total field and its physical conjugate. More precisely, the zeros cannot satisfy the conclusion (1)–(3) of the [all-scale comparison](affine-comparison-on-every-scale.md) at this pair with any slope $q>0$.

We give details of the input so the result can be used independently of any assertion about which lifts must meet. The logarithms are
$$
                    z=\log X,\qquad v=-\log y .
$$
Each differs from its holomorphic half-plane coordinate by a constant plus a holomorphic error exponentially small in the real part. These two local parameters have degree one even when $P$ has a multiple pole. The all-scale comparison uses only the singular measures and these charts. It gives centers with $R=\Re v_c\to\infty$, $H=\Re z_c=qR+o(R)$ and imaginary parts $o(R)$. In every disk $|v-v_c|\le(1-\theta)d$ with fixed $0<\theta<1$ and $1\le d\le(1-\gamma)R$ for any fixed $\gamma>0$, we have choices of zeros satisfying
$$
                    z=z_c+q(v-v_c)+o(d)                                    \tag{2}
$$
except on a set whose projections on **both** axes have length $o(d)$, uniformly in $d$. Centers may be selected after fixing $\gamma$. The simple pole case follows from [Section 4 there](affine-comparison-on-every-scale.md). We assume $m\ge2$.

For one signed plane $e^{\alpha X+\beta Y}$ with $\alpha\beta=-\lambda$, normalized at the base point, we use three facts.

* The horizontal trace minus $e^{\alpha X}$ is bounded by $\exp(C(1+|\Im z|+\sqrt{|X|}))$. The vertical total trace $L(Y)$ at $X=0$ is bounded by $\exp(C(1+|\Im v|+|y|^{-m/2}))$.
* On this lifted neighborhood $L(Y)=g(y)+l(y)$ with $l$ holomorphic through zero. There is a solution $M(X,y)$, entire in $X$ for each lifted $y$, satisfying
$$
 M_{Xy}=-\lambda M,\qquad M(0,y)=g(y),\qquad M(P(y),y)=0 .                 \tag{3}
$$
On a fixed small cutoff circle with $O(R)$ previous turns, $M$ on every fixed compact $X$ disk costs $\exp(O(1+R))$.
* At each zero, after subtracting the incident wave, the integrated characteristic formula gives, with $h=L-e^{\beta Y}$,
$$
 h(Y)+\int^Y X J'(X(Y-W))h(W)\,dW
            =-e^{\alpha X+\beta Y}+E.                                     \tag{4}
$$
Here we may begin the integral after a chosen initial path, including its contribution in $E$. The horizontal history can be chosen separately at every zero.

These are the splitting (6) and equation (9) of the [continuation proof](rational-exteriors-and-algebraic-arcs.md). To justify the change of order, the physical vertical trace extends through this point. The possible singular change comes from the space of diagonal solutions with a small entire horizontal trace. This gives (3) by the integral representation there. On compact access paths, continuation and the estimates for successive turns use only compact charts, as in [Section 1 of the degree two proof](rational-exterior-degree-two.md). On the final ray the lengths used in the ordered integrals are $O(|y|^{-m})$ and $O(1)$, giving exactly the stated square root bound. The analogous lengths at $t=0$ are unchanged. The splitting is fixed before the turns, so $l$ remains bounded.

## 1. What the zeros force on the vertical trace

Put $r=e^{-R}$ and $T=|\alpha|e^H$. Choose a bounded real shift $\psi$ so $\alpha e^{z_c+iq\psi}=T$. Put
$$
      a_0=e^{-v_c-i\psi},\qquad y=a_0\zeta,\qquad
      G(\zeta)=g(a_0\zeta),\qquad h_q(\zeta)=\max(0,\Re\zeta^{-q}),
$$
using the lifted logarithm zero at $\zeta=1$. We prove the following assertions.
$$
\begin{aligned}
 &q\le m/2,\qquad T\le C r^{-m/2},\\
 &|G(\zeta)|+|G'(\zeta)|\le\exp\{T(h_q(\zeta)+o(1))\}
           &&\text{on compact subsets of the logarithmic cover},           \tag{5}\\
 &\liminf T^{-1}\log\sup_{|\zeta-1|<\epsilon}|G'(\zeta)|\ge1
           &&\text{for every sufficiently small fixed }\epsilon>0.          \tag{6}
\end{aligned}
$$
In addition, for fixed $0<\delta<1$ with $m\delta/2<q$ and any bounded interval of lifted angles, the upper logarithmic rate for $|G|+|\zeta G'|$ on $K\le|\zeta|\le r^{\delta-1}$ tends to at most zero as first $R$ and then $K$ tend to infinity.

Indeed a zero arbitrarily close in $v$ to $v_c+i\psi$ in (2) gives $\Re(\alpha X)=(1+o(1))T$. Using both trace bounds in the characteristic formula costs at most $C(1+R+\sqrt T+r^{-m/2})$ in the logarithm after subtraction of the plane. This proves the first line.

Here are path details for the other conclusions. Start at $\Re v=\delta'R$ with $0<\delta'<\delta$ and $m\delta'/2<q$. Use (2) with $\gamma<\delta'/4$. Write $s=R-\Re v$. For scales $\ell=(1-\delta')R, (1-\delta')R/2,\ldots$ down to a sufficiently large constant, use rectangles
$$
 \ell/3\le s\le(1+\epsilon_0)\ell,\qquad
            |\Im(v-v_c)|\le \epsilon_0\ell,
$$
with $\epsilon_0>0$ sufficiently small in terms of $\delta'$. They lie in the smaller disks of (2) with $d=(1+3\epsilon_0)\ell$, for example $\theta=\epsilon_0/4$. Choose horizontal lines avoiding the missed imaginary projections, and vertical connectors at $s\in[\ell,(1+\epsilon_0)\ell]$ avoiding the missed real projections for scales $\ell$ and $2\ell$. This gives continuous paths toward the center with independent choices of $z$ and
$$
                 |\alpha X|\le T\exp(-qs/2)
$$
on these rectangles. For a target with large $s$ and bounded imaginary displacement, stop in a rectangle containing it with a margin proportional to $s$ (choose the scale with $s/\ell$ between $0.4$ and $0.8$). Such scales exist throughout the tail in question, enlarging the first ratio up to $(1-\delta)/(1-\delta')<1$ if needed. Rectangles can be reached from their larger-$s$ end. Stop on any nearby good vertical line and travel vertically within the rectangle. The same construction reaches both horizontal and vertical sides of a small fixed box about the target chosen on good lines. As shown below, the rate bound up to these sides is $C e^{-c_q s}$ in units of $T$, with $c_q>0$.

For a compact set of targets, stop the large-scale construction at a large fixed $s=L_0$ up to a bounded factor. Use a sufficiently large fixed disk in (2) for the rest, choosing the joining vertical line good for both constructions. Move to a good horizontal line near the target angle, then horizontally toward the target. On this line $\alpha X/T=\zeta^{-q}+o(1)$, and the positive part of its real part increases weakly on moving inwards. Use good sides of boxes of arbitrarily small fixed size as before. On the joining vertical line the rate costs at most $C e^{-c_q L_0}$. Good lines can always be chosen in fixed positive margins since the missed projections on fixed disks have length $o(1)$. For growing scales the boxes for the tail can instead have sides proportional to $s$ in $v$, small enough to stay inside the rectangle.

To see that these rates bound the trace, the path length in $Y$ is $O(R e^{-\delta' R})$, and $|X|\le C T$. In (4) the prefix up to $\delta'R$ and the horizontal terms give $|E|\le\exp(o(T))$, since their log costs are $O(1+R+\sqrt T+e^{m\delta' R/2})$ up to logarithmic factors. The kernel is bounded by
$$
               C T\exp(C\sqrt{T|Y-W|})\le C' T\exp(C'T|Y-W|).
$$
Weight by $\exp(-C'T\,\text{length traversed})$ and apply the integral Gronwall inequality. The extra log cost on the whole path is $o(T)$. Thus one uses just the largest positive incident rate encountered. Maximum modulus inside the boxes, followed by Cauchy estimates in $v$, gives the assertions for $G$ and its derivatives, letting the fixed margins shrink and $L_0$ grow in the compact case. This also explains the uniformity on the tail, where only a bound tending to zero is needed.

Finally if (6) failed on a subsequence, $G$ itself would have rate strictly less than one on a smaller disk, by integrating from a fixed real point slightly greater than one and using (5) there. Approach $\zeta=1$ along good horizontal lines as above. Before entry into that smaller disk the rate is bounded strictly below one, by the same path estimates, and afterwards it is bounded strictly below one by the assumed derivative loss. The integral in (4) then has rate strictly below one, whereas the incident rate tends to one. This proves (6).

## 2. Excluding $T r^{(m-1)/2}\to\infty$

Pass to such a subsequence if it exists. We show that (3) then transports an upper rate zero to a neighborhood of $\zeta=1$, contradicting (6). All rates in this proof are upper bounds for $T^{-1}\log^+$ of a modulus.

Fix a large constant $K$, and let $y_*=a_0 K e^{i\pi/q}$ with the indicated lifted angle. For every fixed $D>0$ we claim
$$
                \sup_{|X|\le D r^{-m}} |M(X,y_*)|=\exp(o(T))               \tag{7}
$$
as an upper bound. Along any ray in $X$ with $|X|\ge x_0$ sufficiently large and fixed, choose an inverse $y(X)$ of $P$ with limiting angle relative to $a_0$ in
$$
                [\pi/q-\pi/m,\ \pi/q+\pi/m].
$$
There are $m$ equally spaced leading angles and the actual error is $O(|X|^{-1/m})$, by inversion in the local coordinate $P^{-1/m}$. All these limiting angles have $\cos(q\arg\zeta)\le0$ by (5). For a target $X_f$ on the ray follow $y(X)$ up to $X_f$, then append a circular connector at $|y(X_f)|$ to the angle of $y_*$ and a radial segment to $y_*$. Denote the path by $\Gamma$. On this path $g,g'$ have rate zero uniformly for $x_0\le|X_f|\le D r^{-m}$. Indeed $|\zeta|$ stays bounded below by a positive constant depending on $D,K$. On compact ranges of $|\zeta|$ the angle error tends to zero, with the entire connector in the same limiting interval. For large $|\zeta|$ use the tail in Section 1, then the original trace bound for $|y|\ge r^\delta$ with $m\delta/2<q$, using Cauchy on a slightly larger range. Factors of order $r^{-1}$ cost zero rate.

Let $X_0$ be the starting point of this ray at radius $x_0$. We have rate zero for $M_y(X_0,y)$ on $\Gamma$, by the characteristic formula with horizontal data on a fixed small cutoff circle and vertical data $g$ along $\Gamma$. The access to its start stays at fixed positive radii with $O(R)$ turns, since $x_0$ is fixed. The same bounded-$X$ calculation covers $|X_f|\le x_0$ at $y_*$. Now put $V=M_y$ and use
$$
 V_X(X,y)=-\lambda\int_{y(X)}^y V(X,w)\,dw .
$$
The primitives on the lifted disk are independent of the path there. Iterate from $X_0$ along the ray. For $V(X_f,y)$ on the appended part, the nested $w$ variables run in order on $\Gamma$ from the innermost to the outermost, since the lower limits occur in ray order. In a dyadic ray interval $L\le |X|\le2L$ the entire remaining length in $y$ is at most $C(L^{-1/m}+Kr)$ by the inverse expansion, including the appended part. Thus $j$ integrations in this interval cost at most
$$
               \frac{(C L (L^{-1/m}+Kr))^j}{(j!)^2}.
$$
One factorial comes from the ordered ray variables, the other from the ordered path variables, dropping ordering across intervals for the upper bound. The iteration converges by the same estimates with the finite supremum of the solution on the relevant compact sets for fixed $r$. Summing over the intervals, the logarithmic cost is bounded by
$$
       C\sum_{L\le D r^{-m}}\sqrt{L(L^{-1/m}+Kr)}
                    =O_{D,K}(r^{-(m-1)/2})=o(T).
$$
Integrating $V(X_f,\cdot)$ on the appended part from the point $y(X_f)$ where $M(X_f,y(X_f))=0$ proves (7).

Join $y_*$ to points near $a_0$ on paths of length $O_K(r)$, bounded away from zero in units of $r$, with $P(y)$ tracing length $O_K(r^{-m})$. Choose $D$ in (7) larger than needed for these paths. By Cauchy the initial $M_X$ has rate zero on a slightly smaller disk. The equation
$$
        (M_X)_y=-\lambda \int_{P(y)}^X M_X(\xi,y)\,d\xi
$$
and the identical ordered integration, following the $P$ path then a segment to the target, cost $O_K(r^{-(m-1)/2})$ in the logarithm. Integrate in $X$ from $P(y)$ to zero to obtain rate zero for $g$ there. Cauchy now contradicts (6).

## 3. Choosing a contour in the remaining cases

After a subsequence,
$$
 C_R=\frac{-\lambda c a_0^{1-m}}{T^2}
$$
either tends to $C\ne0$ finite or tends to infinity in modulus. In the first case $q=(m-1)/2$. For any nonzero $\tau$ with $|a_0\tau|$ small, (3) gives the exact identity
$$
 \int_\Gamma J\big(P(a_0\tau)a_0(\tau-\zeta)\big) G'(\zeta)\,d\zeta=0 .       \tag{8}
$$
Here $\Gamma$ starts at $\tau$ and ends at $\tau$ after one or more full turns in the punctured disk, with lifts retained. Indeed, fix $X=P(a_0\tau)$ and use the characteristic formula for $M$ based at the initial $y=a_0\tau$ and $X=0$. At the returned coordinate the horizontal part is unchanged and both total values are zero. This identity holds for every nearby complex choice of $\tau$.

Write $J(P(a_0\tau)a_0(\tau-\zeta))=I_0(2T\sqrt{D_R(\tau)(\tau-\zeta)})$ where
$$
         D_R(\tau)=-\lambda P(a_0\tau)a_0/T^2
                        = C_R\tau^{-m}(1+O(a_0\tau)).
$$
We use $I_0(2w)=\pi^{-1}\int_0^\pi e^{2w\cos\theta}\,d\theta$, obtained by the power series. Hence the modulus is at most $e^{2|\Re w|}$, and for $|\arg w|\le\pi/2-\epsilon$ as $|w|\to\infty$ it is given, as a complex value, by $e^{2w}(4\pi w)^{-1/2}(1+O_\epsilon(|w|^{-1}))$. For the latter formula substitute $s=2\sin(\theta/2)$, expand $(1-s^2/4)^{-1/2}=1+O(s^2)$ near zero and bound the rest by Gaussian decay. All differentiated estimates below follow on smaller complex neighborhoods by Cauchy.

**Finite $C$.** Choose a root
$$
                  q^2 t^m(t-1)=C,\qquad \Re t<1/2                           \tag{9}
$$
as specified below. Use the contour going radially from $t$ to the unit circle, around that circle, then radially back. It passes $\zeta=1$ on its chosen lift. Near there use the exponent
$$
          F(\zeta)=2q\sqrt{(1-t)(\zeta-t)},\quad F(1)=2q(1-t),
                   \qquad F'(1)=q .
$$
For $|\zeta|=1$ one has
$$
 |\Re F(\zeta)|\le q|1+\bar\zeta-2\Re t|\le 2q(1-\Re t) .                   \tag{10}
$$
Indeed square the real part of the square root, then use $2|1-t||\zeta-t|\le |1-t|^2+|\zeta-t|^2$. The loss from the last bound is strict away from the physical point $1$, and at least quadratic near it. Along each radial segment $|\Re F|$ is bounded by its value at the unit-circle end since the argument of the square root is a nonnegative multiple of that endpoint argument.

We choose the root and the lifts so that
$$
             h_q(\zeta)+|\Re F(\zeta)|-\Re F(1) <1                         \tag{11}
$$
off the chosen point $1$, with a strict uniform gap away from any small neighborhood of that point on the contour. The following details cover all orders. Write $t=\rho e^{i\theta}$. For $\pi/3\le\theta\le5\pi/3$, $\rho^m|\rho e^{i\theta}-1|$ increases strictly from zero to infinity. In fact the numerator in its logarithmic derivative in $\log\rho$ is $(m+1)\rho^2-(2m+1)\rho\cos\theta+m>0$. Along the level of modulus $|C|/q^2$, $\arg(t-1)$ increases strictly with $\theta$ on the left half-plane, since $\rho'=-\rho^2\sin\theta/((m+1)\rho^2-(2m+1)\rho\cos\theta+m)$ and
$$
 \frac{d}{d\theta}\arg(t-1)=
       \frac{\rho^2-\rho\cos\theta-\rho'\sin\theta}{|t-1|^2}.
$$
Thus any left half-plane angle interval of width $2\pi/m$ supplies a root by the change of argument of $t^m(t-1)$.

* For even $m$, choose a root in $[\pi-\pi/m,\pi+\pi/m]$. Use **two** turns. Of the two starting angles differing by $2\pi$ in $(-4\pi,0)$ choose one with $\cos(q\theta)\le0$. The ending angle has the same cosine. The other passage through the physical point $1$ has $h_q=0$.
* For odd $m$ use one turn, starting with angle $\theta-2\pi$ and ending with $\theta$. If $q$ is odd take the interval centered at $\pi$ of half-width $\pi/m$. If $q$ is even and at least four take the interval centered at $\pi-\pi/q$ of half-width $\pi/m$. These intervals lie in the left half-plane and have $\cos(q\theta)\le0$.
* For $m=5$, $q=2$, if $|C|/q^2\le1$, use $[\pi/3,3\pi/4]$. Here $\rho\le1$ since $|e^{i\theta}-1|\ge1$. The increase of $5\theta$ is $25\pi/12$, and the endpoint value of $\arg(t-1)$ increases too. Indeed the angular deviation from $\pi$ has tangent $\rho\sin\theta/(1-\rho\cos\theta)$, larger at the first endpoint since $\rho$ decreases and $\sin(\pi/3)>\sin(3\pi/4)$. A root lies in the interior, giving $\Re t<1/2$ and $\cos(2\theta)\le0$. If $|C|/q^2>1$ use the interval centered at $\pi$ of half-width $\pi/5$. For $\rho\ge1$ the radial portions have $h_q\le1$ and strict kernel loss. For $\rho<1$ one has $\rho>2^{-1/5}$ and there
$$
             h_q+|\Re F|\le 2^{2/5}+4\sqrt{2(1-2^{-1/5})}<5
                              \le1+\Re F(1).
$$

This proves (11). For $\tau$ near $t$ the local limiting kernel exponent is $2\sqrt{C\tau^{-m}(\tau-\zeta)}$, with branch fixed by $F$. Its $\zeta$ derivative at $1$ is a local parameter $p$ near $q$, since its square is $C\tau^{-m}/(\tau-1)$ and $t\ne m/(m+1)$. Use $\tau=\tau(p)$ for the actual kernels. Perturb only the radial ends with the parameter, retaining the fixed unit arc. By continuity (11) still gives a uniform gap outside a fixed small arc about $1$ for all $p$ sufficiently close to $q$.

**$|C_R|\to\infty$.** Choose $t_R^{m+1}=C_R/q^2$ within $\pi/(m+1)$ of the negative ray, taking a subsequence of convergent angles. Use
$$
                     \tau=t_R(q/p)^{2/(m+1)}
$$
for $p$ near $q$. Use one turn with the same radial construction and the passage through lifted angle zero. We have $\Re t_R\le-|t_R|/2$ and $|a_0\tau|=r^{2(1+q)/(m+1)+o(1)}\to0$. On every bounded $\zeta$ disk the branch
$$
 F_R(p,\zeta)=2\sqrt{D_R(\tau)(\tau-\zeta)}
$$
chosen with positive real part at $p=q,\zeta=1$ has $F_R(p,1)\sim-2p\tau$ and
$$
             F_R(p,\zeta)-F_R(p,1)\longrightarrow p(\zeta-1)
$$
locally uniformly. Thus on the unit circle the normalized real kernel exponent at $p=q$ tends to $q(\Re\zeta-1)$, with strict quadratic loss. On the radial portions the kernel exponent before normalization is again maximal at the unit-circle endpoint. The upper rate for $G'$ on the radial portions is at most $1+o(1)$ by (5) and the tail estimate with $\delta<2(1+q)/(m+1)$ sufficiently small. These give the same strict gap outside a fixed small arc, also for nearby $p$. The length and all square root prefactors have logarithms $O(1+R)=o(T)$.

## 4. Extracting a derivative from the contour identities

We give the details because taking absolute values on the entire contour in (8) would lose the effect of cancellation. Let $I$ be a small fixed arc of the unit circle through $1$ on the indicated lift. Denote its oriented endpoints by $\zeta_-,\zeta_+$. For $a$ in a sufficiently small complex disk about $1$ let
$$
 K(p,\zeta,a)=
 \frac{J(P(a_0\tau)a_0(\tau-\zeta))}
      {J(P(a_0\tau)a_0(\tau-a))}.
$$
Use the choices of $\tau$ above. On a fixed complex product neighborhood of $q,1,1$ the kernels in the quotient have no zeros for large $R$, by the integral estimate after (8). The normalized logarithm $T^{-1}\log K$, zero at $\zeta=a$, converges there on smaller neighborhoods, with derivatives, to
$$
                 F_p(\zeta)-F_p(a),\qquad F_p'(1)=p ,
$$
where $F_p$ is the finite limiting exponent above, or $p(\zeta-1)$ in the infinite case. In particular
$$
 b(p,\zeta,a)=\frac{\partial_p\log K}{T(\zeta-a)}
$$
extends holomorphically, uniformly bounded and bounded away from zero on a fixed smaller product, because its limit at $q,1,1$ equals one. Choose $I$ strictly inside this product. By (8), the strict gap proved in Section 3, and (5),
$$
          \left|\int_I K(p,\zeta,a)G'(\zeta)\,d\zeta\right|
                          \le e^{(1-c_1)T}                                \tag{12}
$$
for $c_1>0$ uniform as $p,a$ range sufficiently close to $q,1$. The complementary contour need only vary continuously. This estimate concerns its integral, which equals minus the integral on the fixed arc.

We construct bounded holomorphic functions $f(p,\zeta,a),B(p,a)$ on smaller fixed neighborhoods such that $f(p,a,a)=1$ and
$$
 \partial_p\left(\frac{f K}{\zeta-a}\right)
                =K\big(T B+O(e^{-c_2 T})\big)                              \tag{13}
$$
for a uniform $c_2>0$. Suppress $a$ and start with $f_0=b(p,a)/b(p,\zeta)$. Define
$$
 h_j=\frac{\partial_p f_j}{\zeta-a},\qquad
 f_{j+1}=\frac{h_j(p,a)-h_j(p,\zeta)}{b(p,\zeta)}.
$$
All quotients are regular since $f_0(p,a)=1$ and $f_j(p,a)=0$ for $j\ge1$. On a fixed closed $\zeta$ disk containing $I$ with $a$ in its inner half, division by $\zeta-a$ on functions vanishing there costs a fixed constant by the maximum principle. Use $N+1$ equal losses of $p$ radius totaling half its initial radius. Cauchy gives $\|f_j\|\le C(C'(N+1))^j$ and the corresponding next-power bound for $h_j$. Take
$$
 f=\sum_{j=0}^N T^{-j} f_j,\qquad
 B=b(p,a)+\sum_{j=0}^{N-1}T^{-j-1}h_j(p,a).
$$
The residual after division by $K$ is $T^{-N}h_N$ by telescoping. Choosing $N=\lfloor\epsilon_1 T\rfloor$ with $\epsilon_1$ small proves (13).

First take $a$ off the arc. Integrate (13) against $G'(\zeta)\,d\zeta$ on $I$ and over the real interval $p_-=q-\sigma\le p\le q+\sigma=p_+$. Choose $\sigma>0$ small and $a$ close enough to $1$ that (12) holds and $|KG'|\le e^{(1+c_2/2)T}$ on the arc by (5) and (10) or its limit. The difference of the endpoint integrals
$$
         \int_I \frac{f K}{\zeta-a}G'(\zeta)\,d\zeta
                    \quad\text{at }p_+,p_-                                \tag{14}
$$
has modulus $\le e^{(1-c_3)T}$ for some $c_3>0$.

For $p_+$ move the middle of the arc slightly **inside** the circle, and for $p_-$ slightly **outside**, leaving the endpoints fixed. Both resulting integrals are exponentially smaller than $e^T$. To see this at $a=1$, the limiting upper rate on the arc's neighborhood is
$$
            \Re(\zeta^{-q}+F_p(\zeta)-F_p(1)).
$$
It has value one at $\zeta=1$, zero tangential derivative for real $p$, radial derivative $p-q$, and strictly negative second angular derivative there for $p=q$ by (10) and $\cos(q\theta)$, or by the limiting linear exponent. Thus on the unit arc it is at most $1-c\theta^2$ for nearby real $p$, making $I$ small at the outset. For the two fixed endpoints in $p$ the radial derivative has the indicated strict sign in a smaller neighborhood of $1$. Use a small smooth radial displacement supported there and nonzero at $1$ with the indicated sign. This gives strict uniform loss on each deformed arc. The loss persists on a small fixed disk of $a$ about $1$ between the two arcs, a positive distance from both. Equations (5) and the uniform kernel estimates prove the assertion.

On changing the contours in (14) exactly one residue, up to sign, is $2\pi i G'(a)$, because $f=K=1$ at $\zeta=a$. Thus $|G'(a)|\le e^{(1-c_4)T}$ on a fixed smaller disk for some $c_4>0$, extending across the original arc by continuity. This contradicts (6) and proves the proposition.

**What worked.** When propagation of the mixed equation costs less than the measured exponential, different inverse branches give low starting data. At the other scales, varying the starting point of the turn and integrating in that parameter produces a Cauchy residue. The use of two turns for even orders keeps both radial ends under control.

**Where this stops.** This rules out a finite physical coordinate at the specified additional pole. A second growing physical coordinate requires a separate argument. The proof uses the pole expansion and the entire-in-$X$ solution in (3). It does not supply those properties for a general smooth boundary.

[Checks](check_repeated_poles.py) test the angle choices, the real-part inequality, the radial estimates and the algebra in (13).

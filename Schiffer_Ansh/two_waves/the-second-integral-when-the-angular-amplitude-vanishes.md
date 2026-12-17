# A second integral when the angular amplitude vanishes

Let $W$ solve $W_{XY}=-\lambda W$, $\lambda>0$, on the continued product of characteristic charts used in the [opposite wave argument](opposite-waves-for-rational-exteriors.md). Suppose $W$ is nonzero and both traces $F(X)=W(X,0),\,G(Y)=W(0,Y)$ are small on their fixed accesses to logarithmic exteriors, with bound $C\exp(C\sqrt{|X|})$ and its vertical counterpart on bounded angular intervals. We require continuation on the product of the access paths and these exteriors, as there. Put $W_0=W(0,0)$.

Choose a determination on which $X=T/s,\ Y=-sT/\lambda$, with $s$ near a fixed nonzero $s_*$ and $T$ large in a sufficiently small sector about a ray of $|\arg T|<\pi/2$. Use compatible lifted angles as in (6) of that argument. Put $w=\log s$ on a fixed branch, and define
$$
 P(w)=\int_0^\infty e^{-e^w p}\,dF(p),\qquad
 Q(w)=\int_0^\infty e^{\lambda e^{-w}p}\,dG(p).
$$
The terminal integration rays make the coefficients of $-p$ positive after multiplication by their unit directions. More precisely for $w=\log s$ they have the lifted angles of $X,Y$ at positive $T$ and varying $w$ changes the angles by $-\Im(dw),+\Im(dw)$. This absorbs the two opposite index shifts of (6) into the definitions. Compact prefixes remain fixed. These functions are entire in $w$ by ray rotation. Write $D=W_0+P+Q$.

**Proposition.** Suppose $D$ vanishes identically. Then
$$
 W(T/s,-sT/\lambda)=
       \int_{-\infty}^\infty e^{-2T\cosh v} A(w+v)\,dv,\qquad
           A(z)=\frac{P(z+i\pi)-P(z-i\pi)}{2\pi i}.                       \tag{1}
$$
Here $A$ is entire and **not** identically zero. In particular the zero equation of $W$ gives a second comparison integral even on this determination. With $y=\log(s/s_*)$, $w_*=\log s_*$, it has the form
$$
 \sqrt{2T/\pi}\int_0^l e^{-2Tp}B(p,y)\frac{dp}{\sqrt p}
                             =O(e^{-c|T|}),\qquad
 B(p,y)=\frac{A(w_*+y+v)+A(w_*+y-v)}{\sqrt{2+p}},\qquad
                       \cosh v=1+p,                                     \tag{2}
$$
for every fixed $l>0$ on closed subsectors, with some $c>0$. Its only possible other finite branch value is $-2$. In particular it is regular across every positive point, including $2$.

## 1. Closing the two integration paths

Set $\zeta=s e^v$ and work on $-\pi\le\Im v\le\pi$. Use the tails
$$
 \begin{aligned}
 P_X(v)&=e^{\zeta X}\left(P(w+v)-\int_0^X e^{-\zeta p}\,dF(p)\right),\\
 Q_Y(v)&=e^{-\lambda Y/\zeta}\left(Q(w+v)-\int_0^Y e^{\lambda p/\zeta}\,dG(p)\right).
 \end{aligned}
$$
First take $T>0$. Uniformly on the strip, for fixed endpoints,
$$
       P_X(v)=O_X(e^{-\Re v})\quad(\Re v\to+\infty),\qquad
       Q_Y(v)=O_Y(e^{\Re v})\quad(\Re v\to-\infty).                         \tag{3}
$$
We specify the lifts since no periodicity is being assumed. In the first expression continue the finite path by $X+r\omega$ for $r\ge0$. Choose the angle of $\omega$ relative to $X$ by clipping $-\Im v$ to $[-3\pi/4,3\pi/4]$. Its difference from the required terminal direction is at most $\pi/4$ on the prescribed lift. The ray stays at distance at least $c_0(|X|+r)$ from zero, since it stays away from the reverse direction. For large $|X|$ all its points belong to the exterior, and a terminal rotation in the decay sector computes exactly $P(w+v)$ with the initial access unchanged. The tail therefore costs at most
$$
           C_X\int_0^\infty e^{-|\zeta|r/\sqrt2+C_X\sqrt r}\,dr
                        =O_X(1/|\zeta|).
$$
Here we used Cauchy's estimate for the derivative on the slightly extended angle interval. For the other tail clip $+\Im v$ instead and use $-\lambda/\zeta$ as the spectral variable. This proves (3).

The finite Goursat formula with its circle kernel, as in Section 3 of the opposite wave argument, and $D=0$ give
$$
 W=-\frac1{2\pi i}\int_{-i\pi}^{i\pi}
             \left(e^{-\lambda Y/\zeta}P_X(v)+e^{\zeta X}Q_Y(v)\right)\,dv .
$$
Move the first path to the right and the second to the left. The two remote vertical segments vanish by (3). The top and bottom traces of the finite integrals in the tail definitions agree because $\zeta$ has the same value there. At $v=x\pm i\pi$ the full exponential is $e^{-2T\cosh x}$. Including the overall minus sign, the right rectangle contributes the upper minus lower difference of $P$ for $x>0$. The left rectangle contributes the lower minus upper difference of $Q$ for $x<0$. Because $D=0$ these differences coincide. This proves (1) for positive $T$.

For $w$ in a fixed small disk,
$$
                   |A(w+x)|\le C\exp(C e^{|x|})\qquad(x\in\mathbb R).
$$
For example the compact parts of the $P$ integrals cost $\exp(C e^x)$, and on the rays the bound follows by integrating $\exp(-c e^x r+C\sqrt r)$, starting in a fixed exterior region. The bound gives normal convergence in a right half-plane of $T$, so (1) extends to the stated sectors by holomorphy. It also bounds the two tails with $\cosh x\ge1+l$ after division by $e^{-2T}$ by $O(e^{-c|T|})$ there. If $A$ vanished identically (1) would contradict $W\ne0$. Substitution gives (2).

## 2. Use with a second field

In particular suppose $T\to+\infty$, $y\to0$ are common zeros of $W$ and a field giving a usual angular integral with exponentially small normalized error. When $D\not\equiv0$ use its usual integral, with possible branch point $2$. When $D\equiv0$ use (2). The [formal and exponential root estimates](different-poles-of-the-two-angular-integrals.md) apply in the second case as well, with one change. For a zero of $A$ of order $n$ at $w_*$ the scaled polynomial is proportional to
$$
                    \sum_{j=0}^{\lfloor n/2\rfloor}
                      \frac{n!\,z^{n-2j}}{2^j j!(n-2j)!} ,
                  \qquad z=\sqrt{2T}\,y .
$$
Indeed the first terms of the two angular arguments in (2) are $y\pm\sqrt{2p}$ in place of $y\pm i\sqrt{2p}$. Thus the polynomial is a constant times the usual Hermite polynomial at $iz$, with simple purely imaginary roots. The Taylor coefficient bounds, order losses of at most two per moment, and estimates on straight regular segments are unchanged. A simultaneous usual integral forces the common scaled limit to be zero since its Hermite roots are real. A lone equation from $W$ still forces a bounded scaled parameter with a real or purely imaginary subsequential limit. These assertions extend to fixed rays in the right half-plane with the corresponding determination of $\sqrt{2T}$.

**What worked.** The two open edges left by contour deformation give one exact integral instead of an upper bound on the missing contribution. Its branch point is on the opposite real ray from the one for the circular integral. **Limitation.** The result assumes two small traces and applies separately on each fixed determination. It supplies no uniform lower bound for varying accesses. [Checks](check_other_saddle.py) test the orientations, normalization and Hermite signs.

# A single prescribed wave for rational exteriors against algebraic arcs

Let $D$ be a planar sound-soft Jordan solid whose exterior is parametrized regularly and injectively on the closed unit exterior by
$$
              f(z)=az+b+\sum_{j=1}^N\frac{c_j}{z-p_j},
                \qquad a\ne0,\quad 0<|p_j|<1 .
$$
The poles are distinct and simple. Fix any $k>0$ and **one** incident direction $d$.

**Theorem.** If a bounded sound-soft solid $D'$ with $C^2$ boundary and connected exterior gives the same complete complex far field, every regular open algebraic arc of $\partial D'$ lies on $\partial D$. In particular every different semialgebraic competitor is distinguished by this wave alone. This includes the case of two opposite prescribed directions.

We use the [two-wave proof](rational-exteriors-and-algebraic-arcs.md), keeping its notation and equation numbers for reference. That proof needs nonparallel directions at just two places. In Section 2 there is a possible constant shift when $t,u\to0$. In Section 3 the real part of the incident exponent can have zero leading coefficient at a saddle. We remove these requirements in turn. The two signs available below are the measured field and its physical complex conjugate, which both vanish on the proposed real arc. No illumination from the opposite side is assumed.

## 1. No constant shift at the original reflected end

As in the earlier proof take $X=A(t)$, $T=A(u)$, $Y=B(u)$ with $t,u\to0$. The two zeros have first coordinates $X,T$ on possibly different determinations, with exactly the same vertical history. Near this end write
$$
        Y=y(T)=y_0+a_m T^{-m}+O(T^{-m-1}),\qquad m\ge1,\quad a_m\ne0 .
$$
This is a convergent series because $A$ has a simple pole and $B$ is regular at zero. The order $m$ need not be one. From the two uses of (8) of the earlier proof, through the comparison of leading rates and phases, we have
$$
             X-T=C+o(1),\qquad e^{\alpha C}=1,\qquad \alpha\beta=-\lambda .
                                                                            \tag{1}
$$
Indeed a single growing sector suffices for this much. The difference is a convergent series in fractional powers of $1/T$ on the normalization of the proposed algebraic zero curve. Its coefficients, including $C$, are the same for both signs $(\alpha,\beta)$ and $(-\alpha,-\beta)$, on continuing the same local parameter. Work on a fixed ray with $\Re(\alpha T)\ge c|T|$ and later on such a ray for the opposite sign.

Put $E(T)=e^{\alpha T+\beta y(T)}$ and $h(Y)=L(u)-e^{\beta Y}$, the vertical scattered trace. We claim, uniformly for $|Z-T|\le |C|+2$ on the proposed horizontal determination,
$$
  \frac{U_X(Z,y(T))}{E(T)}
     =\alpha e^{\alpha(Z-T)}
          +\lambda\left(\frac{y'(T)}{\alpha}
                        -\frac{y''(T)}{\alpha^2}\right)+O(|T|^{-m-3}).       \tag{2}
$$
The order $m=1$ needs a cancellation between two terms from the integral equation.

To verify (2), take the final path for the second coordinate as $w=y(v)$ with $v$ on the chosen ray up to $T$. On the actual diagonal, (9) of the earlier proof gives
$$
 h(y(T))=-E(T)-\int^T T J'(T(y(T)-y(v)))\,h(y(v))y'(v)\,dv
                                 +O(e^{C_1\sqrt{|T|}}).                    \tag{3}
$$
As before $J(z)=\sum_{n\ge0}(-\lambda z)^n/(n!)^2$. The lower limit denotes a fixed point on the ray. Equation (8) there, or the weighted estimate in its proof with $T$ as parameter, gives $h(y(v))=O(|E(v)|)$ on the growing ray.

After division by $E(T)$ the part $|v|\le |T|/2$ is exponentially small. On the rest put $l=T-v$, so the backwards lag $l$ is on the same ray from zero. There
$$
 \frac{E(v)}{E(T)}=e^{-\alpha l}(1+O(|l|\,|T|^{-m-1})),\qquad
 y(T)-y(v)=l y'(T)+O(|l|^2 |T|^{-m-2}).
$$
In particular $|T(y(T)-y(v))|$ is bounded. Using $J'(0)=-\lambda$ first gives $h(y(T))/E(T)=-1+O(|T|^{-m})$ in (3). Substitute once more, using the Taylor estimate $J'(z)=-\lambda+O(|z|)$ on this bounded range. We obtain
$$
          \frac{h(y(T))}{E(T)}
                =-1-\frac{\lambda T y'(T)}{\alpha}
                         +O(|T|^{-m-1}).                                  \tag{4}
$$
Indeed the error from the first substitution or from the kernel correction is $O(|T|^{-2m})$ and the variation of $y'$ costs $O(|T|^{-m-1})$. We used $\int_0^\infty l^j e^{-\alpha l}\,dl=j!/\alpha^{j+1}$ on the ray.

Next differentiate the integrated-by-parts formula for the scattered field in its first coordinate at fixed $Y=y(T)$. The horizontal scattered trace and its compact history contribute $O(e^{C_2\sqrt{|T|}})$ on the indicated disk, also after differentiation by Cauchy's estimate. Since $(zJ'(z))'=-\lambda J(z)$, the vertical contribution to $U_X$ is
$$
                -\lambda\int^T J(Z(y(T)-y(v)))h(y(v))y'(v)\,dv
$$
up to such an error. Factor $+\lambda E(T)$ out of the expression and use (4). The remaining integrand is
$$
 e^{-\alpha l}
   \left(1-\lambda T l y'(T)\right)
   \left(1+\lambda T y'(T)/\alpha\right)
   \left(y'(T)-l y''(T)\right)
$$
up to a term bounded by $C e^{-c|l|}(1+|l|)^4 |T|^{-m-3}$. To see the power, the first two parentheses have errors bounded by $C(1+|l|)^2 |T|^{-m-1}$, including the change from $T$ to $Z$, the exponential ratio and the quadratic kernel remainder. They multiply $y'=O(|T|^{-m-1})$. The last parenthesis has error $O(|l|^2 |T|^{-m-3})$. The two corrections proportional to $T(y')^2$ integrate to zero together because
$$
                      \int_0^\infty e^{-\alpha l}(1/\alpha-l)\,dl=0.
$$
All other products beyond the two terms in (2) are $O(|T|^{-m-3})$ after integration. This proves (2).

Now $U(T,y(T))$ on the proposed determination differs from the genuine diagonal zero by $O(e^{C_3\sqrt{|T|}})$, by the horizontal history comparison at the end of Section 2 of the earlier proof. Also $U(X,y(T))=0$. Write $X-T=C+\epsilon(T)$ and integrate (2) from $T$ to $X$. By (1),
$$
      e^{\alpha\epsilon}-1+
         \lambda(C+\epsilon)\left(y'/\alpha-y''/\alpha^2\right)
                                      =O(|T|^{-m-3}).
$$
First $\epsilon=O(|T|^{-m-1})$, then
$$
             \epsilon=-\frac{\lambda C y'}{\alpha^2}
                     +\frac{\lambda C y''}{\alpha^3}
                     +O(|T|^{-m-3}).                                      \tag{5}
$$
The coefficient of $T^{-m-2}$ in the second term changes sign for the conjugate field, whereas the first term stays fixed. Both computations concern the same convergent fractional-power expansion. One can use a common root parameter $T^{-1/l_0}$, with $l_0$ the pole order on the normalization. Integer powers agree under every turn, and the remainder in (5) excludes any intervening fractional powers through the order compared. Therefore $C\,m(m+1)a_m=0$ and $C=0$.

With $X-T=o(1)$ the derivative estimate (2) gives a lower bound $c_1 |E(T)|\,|X-T|$ on the difference of the two values on the proposed determination, by integrating the leading term and bounding the error. Hence $X-T$ is exponentially small on the ray. Convergence in fractional powers gives $X=T$ identically and then $t=u$.

## 2. An exponentially decaying remainder when the saddle amplitude vanishes

Use the comparable-pole case of Section 3 of the earlier proof. With $X,Y$ the two large coordinates let
$$
             R=2\sqrt{-\lambda XY}>0,\qquad s=R/(2X)\to s_*\ne0 .
$$
The following estimate is for a solution $V$ with small traces $h,l$ in the two physical coordinates, on the chosen determinations. Thus the traces are holomorphic on the lifted exteriors after compact accesses, with growth bounded by $C e^{C\sqrt{|v|}}$ on every bounded range of lifted angles in their own variable $v$. Denote the initial value by $v_0$. Let
$$
 H(\zeta)= v_0+\int_0^\infty e^{-\zeta v}\,dh(v)
                    +\int_0^\infty e^{\lambda w/\zeta}\,dl(w)
$$
on the determinations of (13) of the earlier proof, using terminal rays through $X,Y$. We strengthen the smallness statement following (14) there to
$$
          H=0\ \text{as a germ at }s_*
                    \quad\Longrightarrow\quad |V(X,Y)|\le C e^{-cR}
                           \quad\text{for some }c>0 .                      \tag{6}
$$

Use the circle $\zeta=s e^{i\theta}$ in the contour formula for (5) of that proof. On $2\pi/3\le|\theta|\le\pi$ the finite contour integrands are exponentially small. Indeed on each terminal segment the real exponents interpolate between $R\cos\theta$ and $R\cos\theta/2$, and the trace cost is only $O(\sqrt R)$ in the logarithm. Compact accesses add bounded costs to the exponent.

On $|\theta|\le2\pi/3$ extend the integrals beyond their endpoints along
$$
               v=X+X e^{-i\theta}t,\qquad
               w=Y+Y e^{i\theta}t,\qquad 0\le t<\infty .
$$
These stay at distance at least a constant times $R(1+t)$ from zero and use bounded turns. They give the continuation of $H$ by contour rotation. For nearby angles the decay persists on intermediate rays, so Cauchy's theorem applies on successive small angular intervals. Thus on this whole arc the infinite expression vanishes, leaving just the two subtracted tails.

Consider the horizontal tail, including the exponential and contour differential. Apart from a constant it is
$$
 e^{-\lambda Y/\zeta} T_X(\zeta)\,\frac{d\zeta}{\zeta},\qquad
 T_X(\zeta)=\int_X^\infty e^{-\zeta(v-X)}h'(v)\,dv .                         \tag{7}
$$
Move the arc to $\zeta=M s e^{i\theta}$ with a large fixed $M$, joining it by radial connectors at the two ends. The same tilted paths give holomorphy throughout the deformation. On $\zeta=\rho s e^{i\theta}$, $1\le\rho\le M$, the real exponent from the integrand in (7) is
$$
                        \frac{R\cos\theta}{2\rho}-\frac{\rho R t}2.
$$
Thus on the connectors the cost is at most $e^{-R/(4M)+O(\sqrt R)}$ up to polynomial factors.

On the enlarged arc there is a uniform finite expansion for $N=\lfloor R\rfloor$,
$$
 T_X(\zeta)=\sum_{j=0}^{N-1}\frac{h^{(j+1)}(X)}{\zeta^{j+1}}
                                +O(e^{-2R}) .                              \tag{8}
$$
Here and below $M$ is chosen sufficiently large independently of $R$. We give the estimates to justify deformation of the polynomial part through infinity. For some fixed $0<d_0<1/4$, the disk $|v-X|\le 2d_0 |X|$ on this sheet has $|h'(v)|\le C e^{C\sqrt R}$. On $0\le t\le d_0$ the Taylor remainder of $h'$ after $N$ terms is bounded by $C e^{C\sqrt R}(t/(2d_0))^N$. Including $|dv|$ and integrating against $e^{-MRt/2}$ gives at most
$$
              C e^{C\sqrt R}\, |X|(2d_0)^{-N}
                              \frac{N!}{(MR/2)^{N+1}} .
$$
On $t\ge d_0$ the original derivative costs at most $C e^{C\sqrt{R(1+t)}}$ and the Taylor polynomial costs at most $C N e^{C\sqrt R}(1+t/(2d_0))^N$. Both tails are bounded by $O(e^{-2R})$ after the same damping for large fixed $M$, using $\log(1+t/(2d_0))\le t/(2d_0)$. The integrated monomials give (8).

Multiplying the error by $e^{-\lambda Y/\zeta}$ costs at most $e^{R/(2M)}$. For the finite sum, the differential in (7) with this substitution is holomorphic at infinity, since the sum starts with $1/\zeta$. Its integral on the enlarged arc is therefore the negative of its integral on the complementary arc of that circle. There the exponential has size at most $e^{-R/(4M)}$. The finite sum is $O(e^{C\sqrt R})$ on the whole circle by the same Cauchy estimate, since $j!\le R^j$ for $j<N$ and $|\zeta X|=MR/2$. This proves exponential decay of the horizontal tail. The change $\zeta\mapsto-\lambda/\zeta$ interchanges the two coordinates and reverses angular orientation. The same argument gives exponential decay of the vertical tail, proving (6).

Now if both traces carry the incident terms, subtract the full incident wave and put
$$
                 b(s)=\tfrac12(\alpha/s+s/\alpha).
$$
Use whichever sign gives $\Re b(s_*)\ge0$. If equality holds, the incident wave has size $\exp(o(R))$, which cannot cancel a remainder satisfying (6). Hence in this case too the remainder has a nonzero amplitude germ. Since $\Re b(s_*)<1$ here, the normalized central integral must be exponentially small as required for (16) of the earlier proof. The argument applies separately at both signs of the square root. If only one trace carries an incident term, the contour choice for (15) of the earlier proof already uses just a choice of sign. All the coefficient comparisons (16)–(17) there use the same algebraic curve and allow different amplitude germs for the two rays.

This supplies the missing comparison when the incident direction is perpendicular to the direction selected by a saddle. Together with Section 1 above it removes every use of a second direction. The continuation back to $\partial D'$ is unchanged, proving the theorem.

**What worked.** At the reflected end the first sign-sensitive term survives after two kernel corrections cancel. At comparable poles, deforming a finite Taylor sum through infinity gives exponential decay even when no positive leading incident rate is available.

**Where this stops.** The algebraic arc and the pole hypotheses of the preceding result remain. In particular this does not exclude a rival whose boundary has no algebraic portion.

[Checks](check_one_wave_rational_arcs.py) verify the coefficient cancellation, the two signs and the decay estimates for the tilted paths.

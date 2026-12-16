# Two prescribed waves for rational exteriors against algebraic boundary arcs

Work in the plane at any $k>0$. Let the exterior of the sound-soft Jordan solid $D$ be parametrized by
$$
       f(z)=az+b+\sum_{j=1}^N\frac{c_j}{z-p_j},\qquad
       a\ne0,\quad c_j\ne0,\quad 0<|p_j|<1,                                 \tag{1}
$$
where the $p_j$ are distinct. Assume regularity and injectivity on the closed unit exterior in the sphere. There is no bound on $N$. For example, $\sum_j |c_j|/(1-|p_j|)^2<|a|$ suffices by taking divided differences.

**Theorem.** Fix any two directions $d_1\ne\pm d_2$. Let $D'$ be any bounded sound-soft solid with $C^2$ boundary and connected exterior. Suppose
$$
          u^\infty_D(\hat x,d_i)=u^\infty_{D'}(\hat x,d_i)
                       \quad(\hat x\in\mathbb S^1,\ i=1,2).                 \tag{2}
$$
Every regular open algebraic arc of $\partial D'$ lies on $\partial D$. In particular $D'=D$ if such arcs are dense in $\partial D'$, for example for **any semialgebraic competitor**. The competitor may have several components. An algebraic arc here is a regular real analytic arc contained in the zero set of a nonzero real polynomial.

In fact any such arc on a reached continuation of the two total fields on which they both vanish must come from the original rim on the continued parameters. We prove this stronger statement. A rational exterior parametrization for the competitor is unnecessary. The [degree two theorem](rational-exterior-degree-two.md) treats $N=1$ even without algebraic arcs. The [comparison of two rational exterior maps](../scratchpad2/rational-centered-continuation.md) allows more types of pole but requires rational maps for both exteriors.

The main issues are additional finite poles and branches of an algebraic curve with several turns at infinity. Section 2 uses a full turn around a finite value to exclude a second zero relation there. Section 3 compares the two opposite directions of growth of a Bessel integral. They force an algebraic branch with comparable poles to have an ordinary Laurent expansion.

## 1. Continuation from the true boundary

Use independent characteristic coordinates $x_1+i x_2,x_1-i x_2$, translated to zero at $f(1),\overline{f(1)}$ respectively. Set
$$
 A(t)=f(1/t)-f(1),\qquad B(u)=\overline{f(\bar u)-f(1)},\qquad
                         \lambda=k^2/4 .
$$
For a total field $U$ write $V(t,u)=U(A(t),B(u))$, with the translation understood. We also use the physical conjugate of each field. The incident terms after division by their constant phases are
$$
 e^{\alpha X+\beta Y},\qquad (\alpha,\beta)=\pm(ik\bar d/2,ikd/2),
        \qquad \alpha\beta=-\lambda,\quad X=A(t),\quad Y=B(u),              \tag{3}
$$
where a direction is a complex unit number. Use this normalization separately for each field. Initially
$$
          V_{tu}=-\lambda A'(t)B'(u)V,\qquad V(t,t)=0                       \tag{4}
$$
near the rim point $(1,1)$. Physical points use $u=1/\bar t$. The poles of $A$ are $0,s_j=1/p_j$ and those of $B$ are $\infty,r_j=\bar p_j$. Let $E$ be the sphere with all these points removed.

Here are the continuation facts used below. We give details of the dependence on the paths. At any two lifted arguments the solution is given by its traces $F(t)=V(t,1)$ and $L(u)=V(1,u)$ using
$$
\begin{aligned}
 J(v)&=\sum_{n\ge0}\frac{(-\lambda v)^n}{(n!)^2},\\
 U(X,Y)&=U(0,0)J(XY)+\int_0^X J((X-v)Y)\,dF
                        +\int_0^Y J(X(Y-w))\,dL .                          \tag{5}
\end{aligned}
$$
The integrals use the parametrized coordinate histories. This formula follows by checking the traces and the mixed equation. We write $F,L$ also in their physical coordinates on regular charts. A trace called small below is bounded by $C\exp(C\sqrt{1+|X|})$ or the corresponding bound in $Y$ on each bounded interval of lifted arguments. Constants may depend on the access path.

* The traces continue along all paths in $E$, independently in (5). At $t=0$, $F=e^{\alpha X}$ plus a small trace. At $u=\infty$, $L=e^{\beta Y}$ plus a small trace. At $u=r_j$, $L$ is small. All statements apply after **any** compact access, on every fixed bounded interval of turns.
* At $u=s_j$ the coordinate $Y=B(u)$ is finite and regular with $B'(s_j)\ne0$ by exterior univalence. With $y_0=B(s_j)$, on each determination
$$
     L(u)=g(Y)+l(Y),\qquad |g(Y)|\le C\exp(C/\sqrt{|Y-y_0|}),               \tag{6}
$$
where $l$ is holomorphic near $y_0$. The function $g$ is the vertical trace at $X=0$ of a solution $M(X,u)$ entire in $X$ for fixed lifted $u$, with $M(A(u),u)=0$ on the continued diagonal.

For these facts use the [continuation argument, Sections 1–2](../scratchpad2/rational-no-centered-pole.md) and the [decomposition (1)](../scratchpad2/rational-centered-continuation.md). In brief, a known trace on a path determines the other via the diagonal zero. Differentiating (5) on it gives an integral equation with coefficient one on the new trace derivative. Iteration on compact paths has a factorial bound. On the inside of the rim the horizontal trace is available from the physical Green formula, and on the outside the vertical one is available. The contour can be moved slightly inside the solid by analytic boundary regularity. Loops on either side change the corresponding trace by a small entire function of its physical coordinate, by the logarithm in the Hankel kernel.

For arbitrary loops use the two spaces of solutions of (4) having a small entire horizontal or vertical trace respectively. Each space continues by the diagonal equation and is invariant under simultaneous continuation around a loop. The change of the other anchor adds just a compact history in (5), small entire in the varying coordinate. Based loops on the two sides generate the fundamental group, so the change of the physical diagonal germ under any loop is a sum from the two spaces. Using a loop on just one trace instead introduces another compact history in that trace. On an access to any end only one coordinate of the diagonal has length $O(R)$ while the other has bounded length, with $R$ the size of the pole coordinate. The [ordered integral estimate (4)](rational-maps-of-the-gap.md) bounds transport of a small entire trace by $C e^{C\sqrt R}$, also after turns. The same estimate applies to a regular trace supplied on its physical side. This proves the stated bounds by comparison with the direct accesses. In particular at $s_j$ the direct vertical trace is regular. The only possibly singular change of $L$ comes from the space with small entire horizontal trace. Formula (5) makes that solution entire in $X$ for each fixed $u$, giving exactly (6). We used simplicity of the pole of $A$ there.

Complexify a proposed algebraic zero arc on a real continuation from the rim. Its lift to $(t,u)$ is algebraic by rational substitution. On the compact normalization of the irreducible component containing its regular germ both projections are nonconstant. Indeed this holds already on the real arc, in regular coordinate charts. Delete the finitely many points above the omitted ends in either parameter. The surface remains connected, and each zero identity continues along every path there by (5). We may therefore approach **a point with $t=0$**, since a nonconstant meromorphic function on a compact surface is onto. The $X$ trace there contains the incident exponential on every determination. Use convergent series in a local parameter on the normalization, or equivalently convergent series in fractional powers after using $1/X$ as variable. The following arguments examine all possibilities for $u$ at this point.

## 2. A bounded second coordinate

First suppose $Y=B(u)$ tends to a finite value $y_0$. Write $y=Y-y_0$. Along the zero curve we have
$$
                X=X(y)=a_* y^{-q}(1+O(|y|^\delta)),
                 \qquad q>0,\quad a_*\ne0,\quad\delta>0,                   \tag{7}
$$
on the lifted angles under consideration. The exponent $q$ is rational. The relation $U(X(y),y_0+y)=0$ forces growth of $L$ as follows. Put $R=|y|^{-q}$, $\theta=\arg y$ on the lift and $\mu(\theta)=\Re(\alpha a_* e^{-iq\theta})$. Then
$$
\begin{aligned}
 |L(u)|&\le C_\epsilon \exp((\max(0,\mu(\theta))+\epsilon)R),\\
 L(u)&=-e^{\alpha X(y)+\beta Y}(1+o(1))\qquad(\mu(\theta)\ge c>0).
                                                                            \tag{8}
\end{aligned}
$$
The bounds are uniform on compact intervals of lifted angles for fixed $\epsilon,c>0$.

To check this, subtract the incident solution in (5). Integrate by parts on the vertical trace, with $h=L-e^{\beta Y}$. The zero gives
$$
      h(Y)+\int^Y X J'(X(Y-w))h(w)\,dw
                    =-e^{\alpha X+\beta Y}+O(e^{C\sqrt R}).                 \tag{9}
$$
The horizontal scattered trace is small at $t=0$, and the integral over any fixed prefix, absorbed into the error, has this same bound by the series for $J$. Use a final radial path $w=y_0+e^{i\theta}v^{-1/q}$ up to $v=R$. For $R/2\le v\le R$ the kernel including the path derivative is bounded by
$$
                C R^{-1/q}\exp(C\sqrt{(R-v)R^{-1/q}}).
$$
For the earlier part a polynomial times $e^{C\sqrt R}$ suffices. With the increasing weight $e^{\rho v}$, $\rho>0$, the integral divided by the endpoint weight has operator norm tending to zero on a late tail, by the factor $e^{-\rho(R-v)}$. Take $\rho=\max(0,\mu)+\epsilon$ and use the running supremum in (9). For the second bound use the actual weight $|e^{\alpha X+\beta Y}|$, whose logarithmic derivative in $v$ is at least $c/2$ sufficiently far out by the convergent expansion. The same argument bounds the quotient, and substitution in (9) gives the relative error $o(1)$.

An ordinary point $u\in E$ is impossible by (8) on a growing ray. There are just two other finite-$Y$ cases.

**An additional pole $u=s_j$.** From (6) and (8) we need $0<q\le1/2$. Set $X_*=A(u)$ at a starting point on $|y|=\rho$. Continue once around this small circle. Both endpoint values of $M(X_*,u)$ vanish, because $A(u)$ returns to $X_*$, the diagonal identity continues, and $M$ is entire in its first coordinate. In (5) with $M$ in place of $U$ at fixed $X_*$, only the added part of the vertical integral changes. Consequently
$$
                0=\int_{\text{one turn}} J(X_*(Y-w))\,dg(w).                \tag{10}
$$
Here $Y$ is the common coordinate at the two ends of the turn. Integration by parts, $J(0)=1$ and $|X_*|\le C/\rho$ imply
$$
 |g_{\rm end}-g_{\rm start}|
       \le C\int_{\theta_*}^{\theta_*+2\pi}
                         |g(y_0+\rho e^{i\theta})|\,d\theta .               \tag{11}
$$
Indeed the argument of $J'$ is bounded and $|X_*dw|\le C\,d\theta$. The zero curve itself may change sheet on this turn. It supplies (8) throughout the turn by continuing the path in its local parameter.

Choose $\theta_0$ where $\mu(\theta_0)=|\alpha a_*|$. In a fixed small closed interval centered at $\theta_0$, take $\theta_*=\theta_*(\rho)$ maximizing the exact modulus $|e^{\alpha X+\beta Y}|$ at that radius. Then $\theta_*\to\theta_0$. Since $0<q\le1/2$, the leading rate is strictly smaller throughout $(\theta_0,\theta_0+2\pi]$. On the initial short interval the quotient $|g|/|g_{\rm start}|$ stays bounded by (6), (8) and maximality. On the rest of the turn it tends uniformly to zero by the strict rate loss and (8). For every fixed positive angular displacement it tends to zero. Dividing (11) by $|g_{\rm start}|$ and applying dominated convergence now gives $1\le0$. This excludes every $s_j$.

**The original reflected end $u=0$.** There is another relation on the same vertical determination, the original diagonal $(u,u)$ on the path of the second parameter. The horizontal trace on that path also has the incident term by Section 1. Thus (8) applies twice on the same vertical path, with first coordinates $X$ and $T=A(u)$. The two pole orders in a common local parameter must agree. Otherwise choose an angle maximizing the leading growth of the larger pole and use the upper bound for the smaller one.

Write $T=c_0 X+o(X)$. For each field, on any ray where the first leading rate is positive the second must be positive and equal to it, and conversely. This follows by the two bounds in (8), dividing logarithms by $|X|$. Equality of the real linear forms on an open interval gives $c_0=1$. Hence on a smaller sector with strict growth
$$
                         e^{\alpha(T-X)}=1+o(1).
$$
A positive power in the expansion of $T-X$ would have nonzero real part after multiplication by $\alpha$ on some ray of this sector. Thus $T-X$ tends to a constant $C_0$ with $e^{\alpha C_0}=1$. The two nonparallel directions give $\Re(\alpha_i C_0)=0$ for two independent real linear forms, so $C_0=0$.

In fact $T=X$ exactly. To see this compare the two zeros for fixed $u$. On the horizontal history of the proposed arc use the local inverse of $A$ at zero to evaluate $U(Z,Y)$ for $|Z-T|\le1$. At $Z=T$ the value is $O(e^{C\sqrt{|T|}})$ by comparison with the genuine diagonal on the vertical history. Only the horizontal determination changes. The two traces at the same horizontal coordinate differ by small terms, and their compact histories in (5) cost $O(e^{C\sqrt{|T|}})$ since $Y$ stays bounded. The same estimate along the terminal path follows by integrating the small trace difference against the kernel. For clarity one may arrange identical terminal paths to $T$ on the two lifts after fixed access paths, since $A$ has a simple pole at zero.

Choose a ray with $\Re(\alpha T)\ge c|T|$. On the disk $|Z-T|\le1$, (5) gives uniformly
$$
             U(Z,Y)=e^{\alpha Z+\beta Y}+L(u)+o(|e^{\alpha T}|).
$$
Indeed use (9) with $Z$ in place of $X$ to bound the integral term on the diagonal's vertical history, with the same actual weight and $Z=T+O(1)$. The bounded incident vertical term is absorbed by the error. By Cauchy's estimate the error derivative on the half disk is also $o(|e^{\alpha T}|)$. Subtract the values at $Z=X$ and $Z=T$. Since $X-T=o(1)$ the leading difference has modulus at least a fixed multiple of $|X-T|\,|e^{\alpha T}|$. It follows that $|X-T|\le C e^{-c'|T|}$. A nonzero convergent series in fractional powers cannot have this decay on a ray. Therefore $X=T$ and $t=u$ locally, hence identically on the component.

## 3. When both physical coordinates go to infinity

Here $u=\infty$ or $u=r_j$. The first trace is $e^{\alpha X}$ plus a small trace. The second is $e^{\beta Y}$ plus a small trace at $\infty$, and just a small trace at $r_j$. All these estimates are available on the product of the lifted terminal exterior regions in $X,Y$ because both coordinate maps have simple poles there.

If $|Y|=o(|X|)$, the incident term on a growing ray of $X$ dominates. Subtract the incident solution in (5). The second remainder trace costs at most $e^{C(1+|Y|)}$, the first is small, and the kernels on compact accesses and terminal rays cost at most $C\exp(C\sqrt{(1+|X|)(1+|Y|)})$. Thus the error has logarithmic size $o(|X|)$. The reverse inequality $|X|=o(|Y|)$ is excluded in the same way when both traces carry incident terms.

When $|X|=o(|Y|)$ and only the first trace carries an incident term use the [unequal-order Laplace test](../scratchpad2/unequal-track-laplace-test.md), taking its shorter variable to be $X$. We specify the extension from integer to rational order used here. On a common local parameter $v$ tending to infinity let $X\sim a_1v^l$, $Y\sim a_2v^m$, $0<l<m$ integers, with convergent Laurent series. In Sections 1–4 of that test put
$$
 R=2\sqrt{-\lambda XY},\qquad s=R/(2X),\qquad r=|s|,\quad K=|R|.
$$
Choose a lifted ray with $R$ asymptotically positive. Then $d\log s/d\log v\to(m-l)/2\ne0$, so the same fixed disks in $\log s$ are available. The sizes are $K\asymp r^{(m+l)/(m-l)}$, $|X|\asymp K/r$, $|Y|\asymp Kr$. In particular $r=o(K)$, $|X|+\sqrt{|Y|}=o(K)$, and $\log(K/r)$ is a fixed positive multiple of $\log r$ up to $O(1)$. These give exactly the tail estimates in (7), the truncation at $\lfloor r\rfloor$ in (8) and the error in (12) of that proof. The differential recurrence (9) there is independent of the parametrization. Thus the same transform must vanish despite its nonzero incident pole, a contradiction.

It remains to consider
$$
                         Y/X\longrightarrow c\ne0 .                         \tag{12}
$$
We first prove that the graph must then have $Y=cX+\delta(1/X)$ with $\delta$ holomorphic at zero. A priori fractional powers are possible, even with unbounded $Y-cX$.

### The two signs of the square root

Keep $R,s$ as above. Start on a lifted ray $R>0$ with $s\to s_0\ne0$. The local parameter can be chosen this way because $R$ has a pole, passing to a double cover if needed. Use first this ray, then continue $R$ through a half-turn to negative real values and use the opposite square root there. In both calculations the running square root is positive real, and the limiting parameters are $s_0$ and $-s_0$ respectively. Write $s_*$ for the appropriate limit in either calculation. We may choose different signed fields for the two comparisons, since all four vanish on the same graph.

For the parts with small traces define the integral
$$
 H(\zeta)=v_0+\int_0^\infty e^{-\zeta v}\,dh(v)
                  +\int_0^\infty e^{\lambda w/\zeta}\,dl(w).                \tag{13}
$$
Here $h,l$ are the small horizontal and vertical data of a solution with value $v_0$ at the anchor. Use the prescribed compact accesses and terminal rays continuing past $X,Y$, respectively. Initially $\zeta$ is near $s_*$ so both integrals decay at infinity. The two integrals continue separately along all paths off zero by rotating their terminal rays. Small trace bounds on bounded turns justify the deformation by exponential decay on overlapping sectors. Derivatives obey the same bounds by Cauchy's estimate.

Use the contour formula
$$
        J(XY)=\frac1{2\pi i}\oint
                      e^{\zeta X-\lambda Y/\zeta}\,\frac{d\zeta}{\zeta}.
$$
With $\zeta=s e^{i\theta}$ the exponent is $R\cos\theta$. For any sufficiently small fixed $\theta_0>0$ the small-data solution equals
$$
       \frac1{2\pi}\int_{-\theta_0}^{\theta_0}
            e^{R\cos\theta} H(s e^{i\theta})\,d\theta
                    +O(e^{(1-\epsilon)R})                                  \tag{14}
$$
for some $\epsilon>0$. Indeed insert the contour into (5). On this angular interval the two tails beyond $X,Y$ cost at most $e^{R/2+O(\sqrt R)}$ up to polynomial factors. Outside the interval the real exponent on a terminal segment interpolates between $R\cos\theta$ and $R\cos\theta/2$, while on compact prefixes the extra cost in the exponent is bounded. This proves (14).

We need one refinement. If the germ $H$ vanishes identically at $s_*$, the small-data solution on this ray is $O_\epsilon(e^{\epsilon R})$ for **every** $\epsilon>0$. In fact extend the same tail calculation to $|\theta|\le\pi/2-\eta$ for any fixed small $\eta>0$. Throughout this interval the two infinite integrals converge and their sum with $v_0$ is zero. The complement costs at most $e^{R\sin\eta+O(\sqrt R)}$ up to polynomial factors. For the subtracted horizontal tail from $X$ to infinity deform the arc of $\zeta$ to radius $M|s|$ with two radial connectors, $M>1$. This is allowed by holomorphy and exponential convergence on that sector. On $v=tX$, $t\ge1$, $\zeta=\rho s e^{i\theta}$, the real exponent is
$$
                   \tfrac R2\cos\theta\,[\rho(1-t)+1/\rho].
$$
On the new arc it is at most $R/(2M)$ at $t=1$, and on the connectors at most $R\sin\eta/2$. In both places it decreases at a uniform positive rate times $R$ in $t$, absorbing the $O(\sqrt{Rt})$ trace cost up to $O(\sqrt R)$. For the vertical tail shrink the radius by the factor $M$ and exchange $\rho,1/\rho$. Taking $\eta$ small and $M$ large proves the refinement.

### Choosing the field in (14)

If only the first trace carries the incident term, separate the solution with horizontal data $e^{\alpha X}-1$ and vertical data zero. Its contribution is exactly
$$
       \frac1{2\pi i}\oint
       e^{\zeta X-\lambda Y/\zeta}
                   \frac{\alpha}{\zeta-\alpha}\,\frac{d\zeta}{\zeta}         \tag{15}
$$
on a circle enclosing zero and $\alpha$. To check this integrate $\alpha e^{\alpha v}$ in (5). The other contour term has factor $e^{\alpha X-\lambda Y/\zeta}\alpha/(\zeta(\zeta-\alpha))$ and vanishes by expansion at infinity. Choose the sign so $\Re(\alpha/s_*)\le0$. The contour in (15) can then agree with the circle in (14) near the saddle $\theta=0$, bulging radially outward near the argument of $\alpha/s$ if necessary to enclose the pole. On the added pieces the real exponent is at most $(1-\epsilon)R$. Indeed the required radius factor is bounded, and on an angular interval around the limiting argument the positive part of the cosine can be made arbitrarily small. Keep a fixed positive distance from the pole. Thus (14) applies to the whole solution with amplitude
$$
                         H(\zeta)+\alpha/(\zeta-\alpha).
$$
This germ is nonzero since $H$ continues through $\alpha$. The central integral must be $O(e^{(1-\epsilon)R})$ by the zero identity.

If both traces carry incident terms, subtract the full incident wave. Its exponent is $R\,b(s)$ with
$$
                  b(s)=\tfrac12(\alpha/s+s/\alpha).
$$
Choose a direction and sign giving $\Re b(s_*)>0$. This is possible because the real part has the sign of $\Re(\alpha/s_*)$, and the two directions are nonparallel. On this ray $H$ for the remainder cannot vanish identically, by the refinement after (14). If $\Re b(s_*)<1$, (14) again requires the central integral to be $O(e^{(1-\epsilon)R})$. If $\Re b(s_*)>1$, the incident term dominates. If $\Re b(s_*)=1$ and $\Im b(s_*)\ne0$, rotate $R$ by a small fixed angle making $\Re(R b(s_*))>\Re R$. On that ray the small-data part is bounded by $\exp(\Re R+O(\sqrt{|R|}))$ up to polynomial factors, directly on the original circle contour, so this too is impossible.

The remaining case $b(s_*)=1$ means $s_*=\alpha$. If $s-s_*=O(R^{-1/2})$, then $R(b(s)-1)$ stays bounded and the incident term dominates (14), whose size is $O(e^R/\sqrt R)$. If $s-s_*\sim C R^{-p}$ with $0<p<1/2$, the central integral with a nonzero amplitude germ of vanishing order $n$ has size asymptotic to a positive constant times $e^R R^{-1/2-np}$, by the Gaussian calculation below. The zero requires
$$
                \Re(R(b(s)-1))=-(1/2+np)\log R+O(1),
$$
impossible for a convergent series in fractional powers with finitely many positive powers. This disposes of that case.

### Eliminating fractional powers

In each comparison still possible we have a holomorphic amplitude $H_*$ near $s_*$, not identically zero, such that the central integral in (14) using $H_*$ is $O(e^{(1-\epsilon)R})$. Set
$$
               x=\log(s/s_*),\qquad a(x)=H_*(s_* e^x).
$$
Let $n$ be the order of vanishing of $a$ at zero, with leading coefficient $a_n\ne0$. The central integral multiplied by $\sqrt{2\pi R}\,e^{-R}$ has a full asymptotic expansion
$$
                     \sum_{j\ge0} R^{-j} P_j(x),\qquad P_0=a.               \tag{16}
$$
The $P_j$ are holomorphic near zero, of order at least $\max(0,n-2j)$. Indeed substitute $v=2\sin(\theta/2)$ and expand
$$
                \frac{a(x+2i\arcsin(v/2))}{\sqrt{1-v^2/4}} .
$$
The even coefficient of degree $2j$ is multiplied by $(2j-1)!!$ from the normalized Gaussian moment. Odd terms integrate to zero. Taylor remainders after degree $2J+1$ cost $O(R^{-J-1})$ on a fixed smaller $x$ disk, by the Gaussian integral and exponentially small tails. This proves (16) to each fixed order, including the claimed size above for $x\sim C'R^{-p}$ with $0<p<1/2$. In that case the first term dominates by the order bounds, which contradicts exponential smallness here. Also $n=0$ is impossible.

Thus $x=O(R^{-1/2})$. Put $z=\sqrt R\,x$. The leading expression in (16) for bounded $z$ is
$$
 a_n R^{-n/2} \mathrm{He}_n(z),\qquad
 \mathrm{He}_n(z)=n!\sum_{j=0}^{\lfloor n/2\rfloor}
                \frac{(-1)^j z^{n-2j}}{2^j j!(n-2j)!},                     \tag{17}
$$
with error $O(R^{-(n+1)/2})$. This is just the normalized Gaussian average of $(z+iv)^n$ in a real standard Gaussian variable $v$. All roots of $\mathrm{He}_n$ are real and simple. For example its Rodrigues formula follows by expansion of $e^{zt-t^2/2}$, and integration by parts makes it orthogonal to lower powers against $e^{-z^2/2}$. Multiplying by the product of the factors at its real sign changes proves there are $n$ such changes.

A nonzero coefficient of $R^{-1/2}$ in $x$ would therefore be real. Continue through the half-turn described above. Replacing $s$ and $s_0$ by their negatives leaves their ratio unchanged. With the new positive running radius the coefficient is multiplied by $-i$. On this other ray the same analysis, possibly with a different signed field and a different $n$, requires it to be real again. This is impossible.

We have $z\to0$, so $n$ is odd and the root zero is simple. Write $\tau=R^{-1/2}$. In (16) substitute $x=\tau z$ and divide by $\tau^n$. The resulting formal series in $\tau$ has polynomial coefficients in $z$, by the order bounds, and constant term $a_n\mathrm{He}_n(z)$. The expansion of $z$ in fractional powers of $\tau$ must solve this formal equation to all orders by exponential smallness. The simple root forces an ordinary series in $\tau$, recursively, since each first discrepancy would multiply the nonzero derivative of the constant term. Moreover replacing $(\tau,z)$ by $(-\tau,-z)$ changes only the overall sign. Uniqueness makes $z$ an odd series in $\tau$. Thus $x$ expands in integer powers of $1/R$ only. This series converges since we began with a convergent fractional-power expansion.

Consequently $s=s_0+O(1/R)$ is holomorphic in $1/R$. The relation $X=R/(2s)$ has an ordinary inverse at infinity, and $Y=-s^2 X/\lambda$ gives $Y=cX+\delta(1/X)$ as claimed. Now the [equal-order Laplace test](../scratchpad2/equal-track-laplace-test.md) excludes the graph. In detail, translate to a large base $(X_0,Y_0)$ on the appropriate lifts with $Y_0=cX_0+\delta(0)$. Variation of either fixed coordinate over a compact history preserves the small remainders by (5), after subtracting the incident term where present. Thus the horizontal trace has leading term $a_0 e^{\alpha(X-X_0)}$ with $a_0=e^{\alpha X_0+\beta Y_0}\ne0$. The vertical one is small or has leading term $a_0 e^{\beta(Y-Y_0)}$. Apply the cited test with variables exchanged, using the inverse line slope $1/c$. It forces a pole of coefficient $-a_0$ in the vertical Laplace transform at $\alpha/c$. The actual transform has either no pole away from zero or only a pole of coefficient $+a_0$ at $\beta$. The small remainder continues off zero by rotation of the integration ray. This contradiction excludes (12).

## 4. Returning to the obstacles

The only possibility in Sections 2–3 was the identity $t=u$. On the real arc $u=1/\bar t$, so this gives $|t|=1$ and the arc lies on the original wall.

For a boundary arc of $D'$ in (2), start far away in the common exterior, where the fields agree by Rellich uniqueness. Reach a regular point of the arc through the connected exterior of $D'$. The path can avoid all finite critical values of $f$ and the finite images under $A$ of excluded parameters, translating coordinates as before. We may omit finitely many points of the arc for this purpose. Lift the path starting on the original exterior branch. The rational inverse continues away from the critical values by the finite covering property. Along the lift the two real parameters are $t,1/\bar t$, both in $E$. The continued fields agree with the physical competitor fields all the way to the arc from the fluid side. In a regular inverse chart at the endpoint they extend through it by (5), so both vanish on the arc. The preceding conclusion applies, and the finitely many omitted points are recovered by closure.

If the arcs are dense we have $\partial D'\subseteq\partial D$. Each boundary component is a closed embedded curve and must fill the connected Jordan wall it lies in, since it is relatively open and closed there. Boundedness and the one-sided solid condition then give $D'=D$. For a semialgebraic boundary the required arcs are dense by decomposing the finitely many defining polynomial zero sets into irreducible curves, deleting singularities and pairwise intersections. Away from those finitely many points a smooth boundary contained in the union is locally an open arc of a regular algebraic curve.

**What worked.** The small loop (10) makes growth at a reflected simple pole incompatible with the fractional order needed by a second algebraic zero. The two signs of the square root in Section 3 exclude a half-power that one sector alone would allow. Together these tests work independently of the number of poles.

**Where this stops.** We used two nonparallel incident directions and the particular pole assumptions in (1). A competitor with nonalgebraic boundary portions is only constrained on its algebraic arcs. There is no argument here that every different competitor must have such an arc.

[Checks](check_rational_arc_ends.py) test the coefficients in the saddle calculation, the two signs and the estimate behind the one-turn obstruction.

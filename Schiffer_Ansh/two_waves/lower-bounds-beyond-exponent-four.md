# A lower bound on the second pattern through cost eight

Consider two prescribed plane waves in the plane at $k=1$, with distinct directions, possibly opposite. Use the [preparation cost theorem](sharp-cost-of-preparing-two-waves.md), assumptions (1)–(3) there. Thus a common array of separated small sound-soft disks in $R\le|y|\le2R$ surrounds one central component which changes from $K$ to $W$. These two components tend to the circles of radii $a,b$ of the example with angular orders 1 and 20. The actual inputs for the smaller configuration approximate the two regular circular inputs to accuracy $\exp(-(1-o(1))M\log M)$ on a sufficiently large fixed disk. We have $R^\gamma\le M=o(\sqrt R)$, $R\max_y\eta_y\to0$, with disk strengths $\eta_y=\pi/(2\log(1/t_y))$ for radii $t_y$. Write
$$
   \mathcal E_R=\frac{2R}{\sqrt3 M}\sum_y\eta_y^2,\qquad
   B_R=\frac{-\log\|F_{20}\|_2}{M\log M},
$$
using normalized angular measure, with $B_R=+\infty$ for an exact second match. Throughout, the full first pattern agrees exactly, $F_1=0$.

**Theorem.** If $\limsup\mathcal E_R\le C$ with $4\le C\le 8$, then
$$
 \limsup B_R\le
 \begin{cases}
       C-2,&4\le C\le6,\\
       2C-8,&6\le C\le8 .
 \end{cases}                                                       \tag{1}
$$
In particular at cost tending to 6, exponent 4 is optimal even if one allows an arbitrarily small fixed increase in the desired exponent. At cost at most 8 in the limit the second full pattern has norm at least $\exp(-(8+o(1))M\log M)$. This conclusion holds also in the supremum norm.

The [construction with unequal numbers of positive and negative orders](sharp-tradeoff-for-the-second-pattern.md) attains equality in (1) throughout $[4,6]$. For $6<C\le8$ it gives an attainable exponent at least $2C/3$, by using $\lfloor CM/6\rfloor$ in place of $M$ with its endpoint construction. The stronger input approximation is allowed, and conversion to the original normalization multiplies the cost and exponent by $C/6$. We do not claim equality in (1) beyond 6.

The key is that even a very small **nonzero** measured difference permits the quadratic and fourth-order tests previously used for an exact match, but only below a suitable angular order. We prove the local statement first.

## 1. A comparison with a small outgoing error

Use the [quadratic comparison](quadratic-obstruction-to-distant-arrays.md), including its notation and assumption (1) there. In particular the regular solutions $p_j=p_j^0+f_j$, $j=1,20$, are bounded by $\exp(o(M))$ on $B_{8M}$, and $\|f_j\|_{C(\overline B_L)}\le\exp(-(1-o(1))M\log M)$. Write $f_{j,m}$ for the coefficient in $J_{|m|}(r)e^{im\theta}$. Suppose
$$
   (S_K-S_W)p_1=0,\qquad
   v=(S_K-S_W)p_{20},\qquad
   \|(v_m)_m\|_2\le\exp(-(2u-o(1))M\log M),                     \tag{2}
$$
where $v_m$ are coefficients in $H^{(1)}_{|m|}(r)e^{im\theta}$, and $u>2$ is fixed. Then the following two implications hold.

* For any $0<t<\sigma=\min(2,u/2)$, along every sequence $|m|/M\to t$ we have
$$
        \limsup M^{-1}\log|f_{j,m}|\le t\log(t/\sigma).             \tag{3}
$$
* For $u>4$ there is $\epsilon(u)>0$ such that
$$
        |f_{j,m}|\le e^{-\epsilon(u) M}
                \quad (|m|\le(2+\epsilon(u))M)                  \tag{4}
$$
for all sufficiently large $M$.

**How many orders may be compared?** Fix $0<c<\min(5,u)$ and retain relative orders $\ell<cM$ in the positive-order calculation of the quadratic comparison. Use the four labels $j=1,-1,20,-20$, negative labels referring to the conjugate fields, so the absolute order is $n=\ell+j$ on the high positive band. We justify using the same finite Taylor calculations up to this new cutoff.

The equality for the first input gives the moving walls with one free scalar as in Section 2 of that proof. In place of the actual scalar, first use the one making a real component of $v_{20}$ zero, choosing the component with nonzero derivative there. Here $v_{20}$ is the coefficient at angular order 20. The derivative stays bounded away from zero by the slope inequality, so (2) and the mean value theorem change this scalar by at most $\exp(-(2u-o(1))M\log M)$. The adjusted walls are analytic functions of the inputs and satisfy the same rotation identity. Their outgoing traces on the fixed circle $r_0>b$ change by at most a constant times this bound. This adjustment is for the local comparison only.

On each retained order the trace of the original difference costs a factor $|H_n^{(1)}(r_0)|\le\exp(\ell\log M+O(M))$ relative to its coefficient. The angular weight $z^\ell$, $0<z\le C_0 M$ for fixed $C_0$, costs at most the same exponential again. The two transports from $r_0$ to the fixed reference radii and any fixed exponential weight in $\ell$ together cost only $\exp(O(M))$. Thus in the weighted outgoing equality, the total new error, including the scalar change, is at most
$$
               \exp(-(2u-2c-o(1))M\log M).                       \tag{5}
$$
The factor two in front of $c$ is essential.

The other remainders are as in Section 3 of the quadratic comparison. In detail, retain only input orders $\delta M\le\ell<cM$ with $\delta<1$, and truncate the analytic Taylor series at a fixed degree $k_0$ with $k_0\delta>6$. Before weighting, the part above absolute order $6M$ in the inputs costs $\exp(-\sqrt{32} M\log M+O(M))$ and the Taylor remainder costs $\exp(-(k_0+1-o(1))M\log M)$. Both are negligible since $c<5$. For other discarded terms, relative orders add. A factor below $\delta M$ gains at least $(1-\delta)M\log M$ from the single term estimate (3) of that proof after subtracting its angular weight in the exponent. A factor at or above $cM$ can enter only with some negative order. These estimates absorb polynomial numbers of terms and fixed exponential transports. They also work with $\delta=\delta_M\uparrow1$ sufficiently slowly, so $(1-\delta_M)\log M\to\infty$ and $1-\delta_M$ dominates the errors in the single term estimate. Consequently (6)–(9) of the quadratic comparison hold in the retained orders with errors smaller than every inverse power of $M$, exponentially small in $M\log M$ for fixed $\delta$.

## 2. Two comparisons with different cutoffs

**Quadratic terms.** For (3) the case $t<1$ follows from the fixed-disk estimate by angular projection on a small circle. Otherwise if (3) fails, choose
$$
     t<\rho<\mu<\sigma,\qquad \mu/2<\delta<1,\qquad
                       2\mu<c<\min(5,u)
$$
with $\rho$ close enough to $\sigma$ to have a subsequence with
$$
       \liminf M^{-1}\log|f_{j,m}|+t\log(\rho/t)>0 .
$$
The cutoff $c$ thus leaves room for products of two orders below $\mu M$. Conjugate if necessary so the violating order has positive relative order. Set
$$
       x_{j,\ell}=z^\ell J_{\ell+j}(b)f_{j,\ell+j},\qquad
       \delta M\le\ell<cM .
$$
As in (5) of the quadratic comparison, at $z=2\rho M/(eb)$ the violating coefficient grows exponentially by Stirling's formula, and the tail $\ell\ge\mu M$ is exponentially small. Decrease $z$ until the joint Euclidean norm $X$ is $e^{-\sqrt M}$. The tail still has norm at most $e^{-c_1 M}$ for some $c_1>0$.

We give the details of how the cutoff enters the projection argument. Let $H,T$ be the two weighted log displacements at $b,a$ as in Section 3 of that proof. The uniformly bounded linear left inverse in its (10), applied in successive blocks of width $\delta M$, gives
$$
 \|(H,T)\|_2\asymp X,\qquad
 \|(H,T)_{\ell\ge\mu M}\|_2\le C e^{-c_2M}+M^d X^2
$$
for fixed $c_2>0,d<\infty$. Indeed every nonlinear product in a block uses earlier blocks only, and the error (5) here is $o(X^p)$ for every fixed $p$. Equation (12) of that comparison therefore gives the two products
$$
                         H^2,\qquad T^2-2HT
$$
up to $o(X^2)$ in Euclidean norm as a bounded projection of the weighted linear input difference. This uses the order-independent first correction to the Hankel ratios in its (7) and the invertible four-column matrix in its (9). The projection acts separately at each order, so it can be restricted to our shorter band without changing the calculation. The products start at $2\delta M>\mu M$, where the projected input has exponentially small norm. Terms at or above $cM$ in the full products contain a factor from $\ell\ge\mu M$, since $2\mu<c$. They too have norm $o(X^2)$ by the tail estimate and the $O(\sqrt M)$ convolution bound. Hence the full product pair has norm $o(X^2)$. The pointwise inequality
$$
       |H^2|^2+|T^2-2HT|^2\ge c_3(|H|^2+|T|^2)^2
$$
for complex numbers follows by compactness on the unit sphere. Integrate over the angular variable and use Parseval to obtain the contradiction. This proves (3).

**Beyond order $2M$.** Suppose $u>4$. Choose
$$
                     4<c<\min(u,19/4).
$$
Apply the [fourth-order argument](past-twice-the-prepared-order.md) with this $c$ in place of $19/4$. To justify the change we detail the estimates that use this number. If (4) fails for every $\epsilon>0$, a diagonal subsequence has $|m|/M\to t\le2$ with $|f_{j,m}|\ge e^{-o(M)}$. Take $\delta_M\uparrow1$ as in Section 1. The fixed-disk estimate permits it to be chosen so that the violating order is retained, since $t\ge1$. Normalize the polynomial $x$ above to have supremum 1 on the unit circle. The same Stirling argument as in Section 1 of the fourth-order proof gives $z\le(4+o(1))M/(eb)$ and an exponentially small tail above $(2+\eta)M$ for each fixed $\eta>0$.

Products of five retained positive perturbations vanish modulo the cutoff since $5\delta_M>c$. The weighted trace errors from Section 1 are negligible. The substitutions in Section 2 of that proof are unchanged through degree four, and the induction on bounded representatives in Section 3 now uses the five cutoffs $lcM/5$ for $l=1,\ldots,5$. Indeed $\delta_M>c/5$ for large $M$. The preliminary polynomial bounds and the $O(1/M)$ gain in the linear iteration there are unchanged since the retained orders are between $\delta_M M$ and $cM$. The rescaling $w=w_M e^{\zeta/M}$ at a point of maximum gives the same entire limit $x$ with $|x(0)|=1$ and growth (4) of that proof, namely $e^{\Re\zeta}$ on the left and $e^{2\Re\zeta}$ on the right. Errors with a zero of order at least $cM$ are now $O_c$ in the limit, where $O_\alpha$ denotes $O(e^{\alpha\Re\zeta})$ uniformly on a far left half-plane.

Consequently equations (5)–(6) there hold modulo $O_c$. Integration against the derivative of a perturbation increases the decay exponent by at least one, so the change of remainder affects no term through degree four. In the four coordinates $p,q,r,s$ of Section 4 there, we still have
$$
               r=p^2+O_3,\quad s=q^2+O_3,\qquad
               r=P^2 e^{2\zeta},\quad s=Q^2 e^{2\zeta}.
$$
The last two equalities follow from the growth bounds by Liouville's theorem. If $P Q\ne0$, the contradictions in Section 5 use coefficients only through degree four. If $P\ne0,Q=0$ the fourth coefficient test still applies, and if $P=0,Q\ne0$ the test uses only the exponent $7/2$. In particular the [interval calculations](check_endpoint.py) are identical. If $P=Q=0$ one gets $p,q=O_{3/2}$ as before. The improved square estimates in this case are
$$
         p^2,q^2=O_{\min(c,9/2)} .
$$
Indeed all terms of degree at least three in $p,q$ have decay exponent at least $9/2$, and the remaining error is $O_c$. The minimum is strictly greater than 4. Division of $p,q$ by $e^{2\zeta}$ now gives bounded entire functions tending to zero on the left, hence both vanish. This again contradicts $|x(0)|=1$ and proves (4).

## 3. From the coefficients to the two measured patterns

Work along a subsequence of bounded cost on which $B_R\ge 2u-o(1)$ for fixed $u>2$. We verify (2). In [the comparison with the measured pattern](sharp-error-after-calibrating-two-waves.md), use (5)–(8) with the truncation $4M$ in the proof of (6) replaced by $\lceil(2u+1)M\rceil$. The discarded error is now at most $\exp(-(2u+1)M\log M+O(M))$ by the same Hankel recurrence. On the retained orders the factor $\exp(n(n+1)/s)$ for $s\ge R/2$ is uniformly bounded since $M^2/R\to0$. Powers of $R$ are absorbed by $\exp(O(M))$ since $R^\gamma\le M$. The norm bound $\|\eta\|_2=O(\sqrt{M/R})$ follows from bounded cost, and $R\|\eta\|_\infty\to0$ gives the small interaction bound. Thus equation (8) there gives (2) for the second incidence. The first exact match gives the first central equality by the same comparison. The growing-disk bound follows from the cost theorem, equation (5), since $8M<R/2$ eventually.

For $2<u\le4$, (3) gives exponentially small coefficient errors on the positive orders through $(u/2-\delta)M$ for each fixed small $\delta>0$. This follows uniformly on closed subintervals of $(0,u/2)$ by subsequence extraction, with the fixed-disk estimate covering small orders. In addition Section 3 of the preparation cost theorem applies with parameter 2, since $u>2$. Its equation (11) and the two negative rows give errors tending uniformly to zero down to $-(2-\delta)M$. Hence both inputs have squared coefficient error $o(M)$ on the consecutive orders
$$
                   [-(2-\delta)M,(u/2-\delta)M].
$$
Equation (7) of the cost theorem bounds the cost from below by twice the limiting interval length in units of $M$. Letting $\delta\downarrow0$ gives
$$
                  \liminf\mathcal E_R\ge 4+u
                      \qquad(2<u\le4).                            \tag{6}
$$
For $u>4$ use (4) on both sides of the origin instead. The same length estimate gives
$$
                  \liminf\mathcal E_R\ge 8+4\epsilon(u)>8 .       \tag{7}
$$

For $4\le C<6$ the result follows directly from part 3 of the preparation cost theorem by choosing $C-2<2u<\min(4,\limsup B_R)$ in case of violation, and restricting to a subsequence with $B_R\ge2u$. For $6\le C<8$ a violation permits $C-4<u<\min(4,(\limsup B_R)/2)$ and contradicts (6) on a subsequence. At $C=8$ take any $4<u<(\limsup B_R)/2$ and apply (7). This proves (1).

**What worked and what remains.** Transport to the wall and angular weighting each consume one copy of the order in the exponent. Cutting off strictly below $uM$ preserves both the quadratic calculation and, when $u>4$, the fourth-order one. The latter is needed at cost 8. Between costs 6 and 8 the constructive and necessary exponents still differ. The argument requires the prepared inputs and the exact first pattern.

The [checks](check_pattern_cutoffs.py) test the cutoff inequalities and the numerical exponents and rerun the fourth-order certificate.

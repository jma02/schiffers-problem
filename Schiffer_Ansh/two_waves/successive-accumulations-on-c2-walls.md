# Three successive accumulations on a planar $C^2$ wall

For a wall set $S$ let $S'$ denote its set of accumulation points relative to the wall. Write $\Sigma$ for the closed set of points at which the wall is not real analytic. All boundary conditions in this note are sound-soft.

**Theorem.** Let $\mathcal K$ be a compact family of bounded nonempty planar $C^2$ obstacles with connected exteriors in the topology of regular $C^2$ boundary parametrizations. Fix $0<k_-\le k_+<\infty$. There is a length $\ell>0$ depending only on $\mathcal K$ and this band with the following property. If $D\in\mathcal K$, $k\in[k_-,k_+]$, $d\in S^1$ and a different bounded $C^2$ obstacle $D'$ with connected exterior satisfies
$$
             u_D^\infty(\hat x,d,k)=u_{D'}^\infty(\hat x,d,k)
                                 \qquad (\hat x\in S^1),
$$
there is an open arc $I\subset\partial D$ of length at least $\ell$ with
$$
                              I\cap\Sigma'''=\varnothing .               \tag{1}
$$
Thus one prescribed direction suffices if every length-$\ell$ arc meets $\Sigma'''$. This also applies to two distinct directions fixed in advance. There is no compactness assumption on the competitors. We can decrease $\ell$ below the shortest component length in the family.

The [smooth-wall proof](one-wave-with-short-dense-analytic-arcs.md) used Taylor expansions of arbitrary order. Here we obtain its one-wave conclusion for general $C^2$ walls. The [countability proof](countable-nonanalytic-points.md) already excludes a perfect set of nonanalytic points on the required arc. A countable compact set can still have arbitrarily many successive accumulations. We replace its perfect set argument by one at a converging sequence, keeping track of two analytic functions that need no longer vanish identically.

## 1. The local alternatives

Use the regular interval of Section 1 of the countability proof. We retain its notation, including the graph parameter $z=x+i y(x)$, $s=\bar z$, the complexified real quadratures $V$, the common remote graph $B_a$ and the columns $q^a=V_z(z,s)$, $R^a=V_w(z,B_a)$. The second coordinate is in the open conjugate fluid. The hypotheses are
$$
           q^a\ne0,\qquad R^a\ne0,\qquad B_a'\ne0,\qquad
                        \det(R^a,(R^a)')\ne0 .
$$
At each nonanalytic point $-B_a'R^a=U_a q^a$ by matching orders. Define $U_a$ on a smaller interval by the quotient in a fixed real row with $q_1^a,R_1^a$ nonzero.

**Claim.** No sequence of distinct nonanalytic points tending to a nonanalytic point on this interval can satisfy either of the following conditions when the limit is included.
* $U_a=1$ on the sequence and at the limit.
* $|U_a-1|$ is bounded below by a positive constant on the sequence and at the limit.

If this holds, $U_a=1$ at every point of $\Sigma'$ in the interval by continuity and the second alternative. A point of $\Sigma''$ would violate the first alternative. Thus
$$
                  \Sigma''\ \text{misses the regular interval}.         \tag{2}
$$

Center at the proposed limit with $x=0$ and use $x_j\to0$ for the other points. Write $t$ for the real parameter of the fixed conformal chart $Z$, chosen with $x(0)=0$, $x'(t)>0$ and $x(t_j)=x_j$. Write $R_j=|t_j|$ in scale estimates. The letter $R$ without an index denoting a center continues to denote the remote derivative column when used in the field equations.

### The reference equations with a residual trace

Take the state of equations (4)–(6) of the [countability proof](countable-nonanalytic-points.md), with profile $A(w)$ and moments $I_m$. Recall that $p=k^2/4$, $L$ is a fixed length larger than twice all coordinates in the local paths, and
$$
 R=A_w(B),\quad c=R_2/R_1,\quad c_w=(A_{2,ww}(B)-cA_{1,ww}(B))/R_1,
 \quad D=-pI_0,\quad J=L I_1-s I_0 .
$$
Write $Q=-\beta R$, $q=Q-D$, $v=1+i\Re q_1/\Im q_1$. Dots denote derivatives in $x$. Include one additional real state variable $T$, initially zero. Use the same evolution for $z,B,A$ and add the endpoint term to the moment equation as follows.
$$
 \begin{aligned}
   \dot z&=v,\qquad \dot B=\beta v,\qquad
   \dot A(w)=v\left(Q+p\int_w^B A(u)\,du\right),\qquad
   \dot T=2\Re(q_2 v),\\
   \dot I_m&=v\left(Q\int_s^B (u/L)^m\,du+
              \frac{pL}{m+1}(I_{m+1}-(s/L)^{m+1}I_0)\right)
                         -\bar v(s/L)^m (0,T)^{\mathsf T}.             \tag{3}
 \end{aligned}
$$
Here the superscript $\mathsf T$ indicates a column. Set $M=D_2-cD_1$. The remote value $A(B)$ stays zero by the profile equation. Then $\dot c=c_w\beta v$ and
$$
 \dot D_1=-pv[-\beta R_1(B-s)+pJ_1],\qquad
 \dot M=v[-p^2(J_2-cJ_1)-c_w\beta D_1]+p\bar v T .                    \tag{4}
$$
In the first alternative choose $\beta$ to make $\dot D_1=0$. In the second choose it to make $\dot M=0$. For the latter equation divide by $v$ before applying the real analytic implicit function theorem to the complex unknown $\beta$. At $T=0$ its derivative is multiplication by $-c_w D_1\ne0$. At the limit point these choices give exactly $B_a'(z)$, since the corresponding actual $D_1^a$ or $M^a$ is zero along the sequence and thus has zero derivative at the limit. Both $c_w$ and $B_a'$ are nonzero. The graph coordinate ensures $\Im q_1\ne0$. The choices stay regular near this initial state, also at the nearby centers. At $x_j$ the reference velocities need not agree with the actual ones.

The analytic flow and the field realization in Sections 1–2 of the countability proof apply with this modification. For clarity, $\Re(q_1v)=0$ and the reference physical trace in row two now evolves by $\dot T$. The difference of path integrals there and the pair of physical traces solve the same linear system as $I_m$ and $(0,T)^{\mathsf T}$ with identical initial data. Hence the analytic physical fields $P_i^0$ have traces $0,T$ along $z_0(x)=x+i\phi(x)$, and
$$
   D(z)=Y_z(z,B(z))-P^0_z(z,S(z)),\qquad
                   S(z_0(x))=\overline{z_0(x)}
$$
agrees with the state on this curve. As before $Y$ denotes the analytic remote comparison and $B$ the corresponding holomorphic graph. The first alternative has $D_1\equiv0$, the second has $M\equiv0$, since the required identity holds initially at every chosen center. All comparison fields have uniform analytic bounds on smaller patches. The state, including $M,T$, depends uniformly Lipschitz continuously on the initial state in the analytic norm on a smaller disk.

In both cases $T=M=0$ at each reference's own center. The actual ratio $c$ there is real by matching orders, so $\dot T=0$ there as well. Define $r_*=P^0_{2,y}/P^0_{1,y}$ on the reference wall. The chain rule gives
$$
           (c(z_0)-r_*)P^0_{1,z}(z_0,\bar z_0)=M+\dot T/2 .            \tag{5}
$$
Indeed $P^0_{2,z}-cP^0_{1,z}=-M$ and $P^0_{2,z}-r_*P^0_{1,z}=\dot T/2$. The divisor is bounded away from zero.

## 2. Sizes of the analytic residuals

Use the notation of Section 3 of the countability proof. For the base reference at the limit point put
$$
 \begin{aligned}
    H_i(z)&=V_i(z,B(z)),\quad F=H_1,\quad g(t)=F(Z(t)),\\
    \Delta&=B_a-B,\quad \rho=y-\phi,\qquad h=(\Delta,H_1,H_2,\rho),\\
    E(r)&=\left(\frac1{2r}\int_{-r}^r |g(t)|^2dt\right)^{1/2}.
 \end{aligned}
$$
When using the functions along the actual wall we suppress composition with $z(x)$. Write $[\cdot]_r$ for root mean square on the physical $x$ interval corresponding to $|t|<r$. All these conventions can be translated to the moving center $t_j$, indicated by a subscript $j$. The first trace and the simple root give $[h]_r\le C E(r)$ and (9) of the countability proof at every center. In particular $E(r)>0$.

At the base, $h(0)=h'(0)=0$ since the velocities agree. The uniform oscillation estimate (11) of the countability proof holds. The mean of $h''$ is at most $C(1+|\log r|)$ in norm by bounded mean oscillation and successive doublings. Therefore
$$
                 E(r)\le\sup |h|\le C r^2(1+|\log r|).                  \tag{6}
$$
As in (14)–(15) of the countability proof, at the selected points we have
$$
             |F(x_j)|+|\rho(x_j)|+|\Delta(x_j)|
                                      \le C R_j E(R_j).                \tag{7}
$$
Indeed in the first case $D_1^a=0$ at $x_j$ and $D_1\equiv0$ on the base reference. In the second $M^a=0$ at $x_j$ and $M\equiv0$ on the base reference. The same cancellation of the first derivatives in the transfer formula applies. In the first case (7) and the derivative comparisons (14) there also give
$$
                    |M(x_j)|\le C R_j E(R_j).                          \tag{8}
$$
Here $M$ is evaluated on the base reference at real $x_j$. Moving from the actual first argument to the reference first argument costs at most $C|\rho(x_j)|$ by analyticity. In the second case (8) is automatic.

On the base reference let $m$ be the analytic order of $M$ and $l$ the analytic order of $T$, using infinity for an identical zero. By (6)–(8), $m\ge3$ and $l\ge2$. Define
$$
                     B_0(r)=E(r)+r^{m-1}+r^{l-2},                      \tag{9}
$$
omitting each term with infinite order. This scalar bounds the sizes used in rescaling and is unrelated to the holomorphic graph $B$.

The undifferentiated trace satisfies
$$
          [T]_r\le C(r^2+r^m+r^{l-1}+\sup |h|)\, E(r).                 \tag{10}
$$
Use equation (16) of the [mean square proof](twice-continuously-differentiable-walls.md) with $L$ there replaced by $T$. Its integral kernel has the factor $v-x$ in physical interval coordinates. The linear coefficient on the reference is given by (5), and all remaining terms are products controlled by (9) of the countability proof. In particular $\dot T$ in (5) is evaluated on the analytic reference. The products of a coefficient with the error are bounded using the supremum of the coefficient and root mean square of the error. Substituting (6) into (10) first excludes $l=2,3$ by comparing powers, so $l\ge4$.

We claim
$$
                           B_0(R_j)\le C E(R_j).                       \tag{11}
$$
The term $R_j^{m-1}$ is controlled by (8) and the first nonzero analytic coefficient if $m$ is finite. For $l$ finite the claim can fail only along a subsequence where $E(R_j)=o(R_j^{l-2})$, hence $o(R_j^2)$. Estimate (11) of the countability proof then gives $\sup |h|=o(R_j^2)$, so (10) contradicts the first nonzero coefficient of $T$. This proves (11).

As a consequence the references at the moving centers satisfy, on smaller common complex disks,
$$
       \sup |g_j-g|\le C R_j E(R_j),\qquad
       \sup (|M_j-M|+|T_j-T|)\le C R_j E(R_j).                          \tag{12}
$$
For $g_j,g$ use the common upper half-disk. For $M_j,T_j$ use analytic continuation in the real graph parameter with the same absolute $x$ origin for both references. To verify this repeat the state comparison following (15) in the countability proof, using (7). The only additional initial difference is $T(x_j)$, bounded by $C R_j^l\le C R_j^2 E(R_j)$ by (11). The state estimate includes the profile on the free disk and all the path moments. Apply uniform Lipschitz dependence for (3) and invert the first coordinate as there. The second bound also holds for any fixed finite number of derivatives on smaller disks by Cauchy's estimates.

## 3. Rescaling with the two extra terms

We give the modifications to the polynomial limit argument of Sections 4–5 of the countability proof. To make (9) a norm, use the vector of boundary functions
$$
                      G(t)=(g(t),t^{m-1},t^{l-2}),
$$
omitting absent entries. Let $b(r)$ be its Euclidean root mean square on $(-r,r)$. Then $b(r)$ and $B_0(r)$ are comparable with fixed constants. In particular $r b(r)^2$ is nondecreasing.

Choose a noninteger $N>2$ larger than the finite exponents present in this vector, increasing $N$ as needed. Suppose we have a sequence $r_i\to0$, $b_i=b(r_i)$ with
$$
          b(s)\le C b_i(s/r_i)^N \quad (r_i\le s\le r_0),\qquad
                         b_i\ge c_0 r_i^N .                            \tag{13}
$$
Then $G(r_i v)/b_i$ has a subsequence converging in $L^2$ on every bounded real interval to a vector polynomial of degree at most $\lfloor N\rfloor$, of root mean square one on $(-1,1)$.

Indeed the explicit powers have bounded scaled coefficients. For $g$, if $b_i/r_i^2$ stays bounded below, (11) of the countability proof gives a quadratic limit, possibly zero. Otherwise take $b_i/r_i^2\to0$. On every interval of radius $K r_i$ with $K\ge1$ fixed, the oscillation bound gives
$$
    [h'']_{K r_i}=o(1),\qquad \sup|h'|=o(r_i),\qquad \sup|h|=o(r_i^2).
$$
Differentiate the subtracted trace twice in $x$ as in (12) of the countability proof. We obtain, for its nonzero complex constant $a$,
$$
            [\,\Re(aF)+\ddot T/2\,]_{K r_i}=o(b_i).                    \tag{14}
$$
The only new term to estimate is the product of $F+\mathcal I F$ with the reference coefficient in (5). Here $\mathcal I$ is the integral in the transfer formula (10) of the countability proof evaluated at the physical endpoint. The coefficient and its first two derivatives are $O_K(r_i^{1-j}b_i)$ for derivative orders $j=0,1,2$, by (9) and analyticity of $T,M$. The second, first and zeroth derivatives of the other factor have respective norm bounds $o(1),o(r_i),o(r_i^2)$. The remaining products have bound $o(E(Kr_i))$ by the mean oscillation product estimate (8) of the mean square proof. This proves (14).

Thus the scaled real part of $a g$ converges on compact intervals along a subsequence to a polynomial of degree at most $l-2$ if $l$ is finite, and to zero otherwise. We use $x(r_i v)=x'(0)r_i v+o(r_i)$ uniformly on bounded intervals. The Schwarz integral argument from Section 4 of the countability proof gives the vector polynomial conclusion, with the following clarification for the possible nonzero real part. Before using that argument, subtract from $a g(t)$ the real Taylor monomial in $t$ corresponding to $-\ddot T(x'(0)t)/2$ in degree $l-2$ (zero if $T=0$). The subtracted monomial satisfies the same growth bound by (9), (13). The scaled real parts of the difference tend to zero on every bounded interval. The integral argument therefore applies directly. Adding back the monomial proves the assertion.

There exists an $N$ as above for which $b(r)/r^N$ is unbounded. This is immediate if either explicit power is present. If neither is present then (8) in the countability proof holds on this reference by (5), so the weighted argument at the start of its Section 4, under the heading on a fixed center, excludes vanishing to all orders.

We can now apply the grid and coefficient arguments of that section with $b$ in place of $E$. They use only monotonicity of $r b(r)^2$, compactness under (13), and polynomial norm comparison. To recall the grid step, take a large fixed $A>1$ such that a unit polynomial of degree at most $\lfloor N\rfloor$ has root mean square strictly greater than $A^{-N}$ after the substitution $v\mapsto v/A$. The same constant works for vectors by summing squares. Start where $b(r)/r^N$ is maximal over all larger radii up to $r_0$. A first failure of $b(r/A)\ge A^{-N}b(r)$ for arbitrarily small starts gives (13) at the failing radii and contradicts the polynomial limit. This yields
$$
          b(s)\le C(s/r)^N b(r)\quad(0<r\le s\le r_0),\qquad
                            b(r)\ge c_0 r^N .                          \tag{15}
$$
Projection of $G(rv)$ to vector polynomials and restriction to half the interval act on the coefficient blocks, up to $o(b(r))$, by the scalars $2^{-k}$ in each degree $k$. As in (18)–(19) there, the norm ratio of higher to lower blocks across any fixed degree cut either tends to infinity or, once bounded on a late subsequence, contracts to zero. The finitely many cuts leave one degree. Hence every rescaling limit of the normalized vector is a single vector monomial. On the specific sequence $R_j$ the coefficient of its **first component** is nonzero by (11).

## 4. The second center

Take a subsequence with $t_j/R_j=\sigma=\pm1$. From (12) and Section 3 we obtain, after another subsequence,
$$
            g_j(t_j+R_j v)/b(R_j)\ \longrightarrow\ c_0'(\sigma+v)^k,
             \qquad c_0'\ne0,                                         \tag{16}
$$
in $L^2$ on every bounded interval. At its own center $g_j(t_j)=0$, though its first derivative need not vanish. Maximize $E_j(s)/s^\lambda$ on $0<s\le R_j$ at $s_j$, with $\lambda=1/2$. As in Section 5 of the countability proof, (16) gives, with $d_j=E_j(s_j)$,
$$
          s_j/R_j\to0,\qquad
             b(R_j)(s_j/R_j)^\lambda=o(d_j).                          \tag{17}
$$
For example evaluate the quotient at $\delta R_j$, then let $\delta\downarrow0$ in (16). The maximum exists since $g_j$ is $C^1$ with value zero at the center. The growth bounds
$$
      E_j(s)\le C d_j (s/s_j)^N\quad(s_j\le s\le r_0/2),\qquad
                      d_j\ge c_1 s_j^N                               \tag{18}
$$
follow from maximality up to $R_j$ and from (12), (15) and interval inclusion above it.

We check that $g_j(t_j+s_j v)/d_j$ still admits a polynomial limit on bounded intervals. In these computations use intervals of radius $K s_j$ about $t_j$ for arbitrary fixed $K\ge1$. Their physical lengths are comparable to $K s_j$. Since $h_j$ vanishes at the center but its first derivative may differ from zero, the mean oscillation estimate becomes
$$
 h_j(x)=h_j'(x_j)(x-x_j)+\tfrac12(h_j'')_{\rm av}(x-x_j)^2
                                             +O_K(s_j^2\omega(C_Ks_j)).
$$
This follows by integration exactly as for (11) of the countability proof. If $d_j/s_j^2$ stays bounded below on a subsequence, the resulting limit has degree at most two by (18). The linear term is allowed. Otherwise take $d_j/s_j^2\to0$. Norm equivalence on the linear and quadratic terms now gives
$$
     [h_j'']_{K s_j}=o(1),\qquad \sup|h_j'|=o(s_j),\qquad
                                \sup|h_j|=o(s_j^2).                    \tag{19}
$$
The product estimate (8) of the mean square proof applies with a constant tending to zero. The only use there of zero initial slope was to get $\sup|h|\le\epsilon |I_0|^2$ on the working interval $I_0$. Here increase $\epsilon$ to include $\sup|h_j|/|I_0|^2$, still tending to zero. The rest of that argument, including the dyadic decomposition and the maximal inequality, is unchanged.

For the analytic residuals (12), (15), (17) and their orders at zero give on these intervals
$$
 \begin{aligned}
    \sup|\dddot T_j|&\le C_K b(R_j)/R_j,\qquad
    \sup|\dot M_j|\le C_K b(R_j),\qquad
    \sup|\ddot M_j|\le C_K b(R_j)/R_j ,\\
   M_j(x_j)&=T_j(x_j)=\dot T_j(x_j)=0 .
 \end{aligned}                                                         \tag{20}
$$
For example $T'''=O(R_j^{l-3})$ on the indicated base range when $l$ is finite, and the shift to $T_j$ costs $O(R_j E(R_j))$ for three derivatives. It follows that $s_j\sup|\dddot T_j|=o(d_j)$.

Write $u_j=|\ddot T_j(x_j)|$. Taylor expansion gives a quadratic term of absolute coefficient $u_j/2$ and a remainder $o_K(s_j^2 d_j)$. We show $u_j=O(d_j)$ using the undifferentiated subtracted trace at $K=1$. The coefficient in (5) on this interval is $O(s_j(b(R_j)+u_j+o(d_j)))$ by (20). Consequently
$$
    c s_j^2 u_j\ \le\ o(s_j^2 d_j)+
       C\big(s_j^2+s_j b(R_j)+s_j u_j+\sup |h_j|\big)d_j .
$$
This uses the same integral kernel and quadratic bounds as (10). By (17), $s_j b(R_j)=o(d_j)$, and $d_j=o(s_j^2)$. Absorb the term with $u_j$ to obtain the bound.

In particular the coefficient in (5) at the moving center and its first two derivatives have supremum bounds
$$
                    o_K(d_j),\quad o_K(d_j/s_j),\quad o_K(d_j/s_j^2)
$$
on the scale $K s_j$ by (17), (20) and the bound on $u_j$. The denominator in (5) stays bounded away from zero with bounded derivatives. The differentiated trace calculation giving (14), now with (19), yields
$$
              [\,\Re(a_j F_j)+\ddot T_j/2\,]_{K s_j}=o(d_j).
$$
Here $a_j$ is the endpoint coefficient of the integral kernel at the moving center. It stays away from zero by continuity from the base, since the reference graph velocities converge to the actual nonzero velocity at the limit. The actual wall velocity is used for the integral parametrization. The residual $\ddot T_j/d_j$ differs from its value at $x_j$ by $o_K(1)$, by (20). Thus the scaled real parts after multiplication by $a_j$ have a subsequential constant limit.

In applying the Schwarz integral argument, subtract the constant $-\ddot T_j(x_j)/2$ from $a_j g_j$. This constant is $O(d_j)$ and preserves (18) as an upper bound up to a fixed factor. The scaled real part of the difference tends to zero. We obtain the asserted polynomial limit, after adding the scaled constant back and taking $a_j$ convergent. Its root mean square on $(-1,1)$ is one, whereas on every $(-u,u)$ it is at most $u^{1/2}$ by maximality. As in the countability proof no nonzero polynomial can satisfy both bounds. This proves the claim and (2).

## 5. From the local assertion to the necessary arc

In the projected interval of Section 6 of the countability proof, fix any point. The argument there shows that in a punctured neighborhood all nonanalytic points belong to regular intervals. It uses the two physical orders on the punctured wall, splitting of remote roots and the tangency theorem. Hence that punctured neighborhood misses $\Sigma''$ by (2), so the original point is outside $\Sigma'''$. This holds throughout the projected interval. The uniform projection and limiting obstacle argument in [the distribution theorem](distributed-nonanalytic-points.md) now gives (1) with no extra smoothness assumption.

**Example separating (1) from countability.** Start with $K_0=\{0\}$ and put
$$
       K_{j+1}=\{0\}\cup\bigcup_{m\ge1}(2^{-m}+2^{-m-2}K_j).
$$
These are countable compact subsets of $[0,1]$, with disjoint separated copies accumulating at zero. In particular $K_3'''=\{0\}$. Divide the angle circle into $n$ equal closed intervals and place an affine copy of $K_3$ in each, mapping $0$ to its left endpoint. Use the same gap perturbations of the polar radius as in Section 7 of the countability proof. By the estimates there the walls are $C^2$ and converge to the unit circle in $C^2$. Every isolated point of the union is nonanalytic, because the one-sided cubic coefficients of the radial perturbation have opposite signs. Every accumulation point is nonanalytic by the zeros of the radial perturbation accumulating there and the nonzero values on arbitrarily close gaps. The angle is a regular local coordinate.

Thus the entire nonanalytic set is countable. Its third derived set contains all $n$ division points. The maximum arclength between these points tends to zero, so applying (1) to the sequence and its limit gives uniqueness in each prescribed direction for all sufficiently large $n$ throughout the fixed band. The countability conclusion alone would allow the entire wall.

**What worked.** Tracking the second physical trace and the derivative comparison in the reference equations allowed us to start with a single converging sequence. Their leading powers can be included in the rescaled vector, and the endpoint identities ensure the actual field still has a nonzero component in the limit.

**Where this stops.** At a regular accumulation point the ratio $U_a$ must be one. The argument still allows isolated nonanalytic points tending to it along which $U_a$ differs from one and tends to one. The necessary arc may also be entirely analytic. This does not resolve the unrestricted two-wave question.

[Checks](check_successive_accumulations.py) cover the endpoint correction, the two derivative equations, the trace identity and the exponents in the moving-center estimate.

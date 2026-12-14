# Adding weak obstacles cannot complete the two-plane-wave construction

Consider planar sound-soft scattering at $k=1$ with **two actual prescribed incident plane waves** in distinct directions $d_1,d_2$. Opposite directions are allowed. The examples in [the calibration argument](sharp-error-after-calibrating-two-waves.md) have exactly equal first patterns and second patterns differing by as little as $\exp(-2M\log M+O(M))$. Here $M$ is the number of positive angular orders controlled near the center, and the negative orders are controlled as well.

One possible way to get exact agreement is to insert an additional collection of small common obstacles between the center and the distant array, and change both central walls. The new obstacles could be much closer to the center than the array and therefore much more effective at large angular orders. We show that this cannot work in the geometries below, **at any rate at which their total capacity tends to zero**. The proof uses both low and high angular orders.

## 1. Statement

Use the [circular pair](two-prescribed-annulus.md) of radii $a<b$ with orders $1,20$. Use the index set $j=1,20$ for the two inputs and put $e_1=d_1$, $e_{20}=d_2$. The reference regular and outgoing fields are
$$
 p_j^0=(c_j+i s_j)J_j(r)e^{ij\theta},\qquad
 w_j^0=-i s_j H_j^{(1)}(r)e^{ij\theta}.
$$
Their sum $U_j^*=Z_j(r)e^{ij\theta}$ vanishes on both circles. Write $S_D$ for the outgoing correction of an obstacle $D$. The two obstacles being compared are
$$
                 A_R\cup C_R\cup K,\qquad A_R\cup C_R\cup W.
$$
Here the central walls $\partial K,\partial W$ are $C^2$ radial graphs tending to the two circles in $C^2$. They are not prescribed by the calibration. The components are separated, and the obstacles have connected exteriors. All comparisons and asymptotic statements are along sequences with $R\to\infty$.

**Distant array.** Take $A_R$ to be any of the calibrated arrays from Section 4 of the [sharp error proof](sharp-error-after-calibrating-two-waves.md), keeping the distant array fixed when $C_R$ is inserted. Thus $M=\lfloor c_*\sqrt R\rfloor$ for a sufficiently small fixed $c_*>0$. The proof below allows the more general conditions (3)–(5).

**Added obstacles.** Fix a sufficiently large $L>b^2/a$. Take $C_R$ in a fixed compact region outside $\overline B_L$ with
$$
 \begin{aligned}
 t&=\min\{\|h\|_{H^1(\mathbb R^2)}^2:h=1\text{ a.e. on }C_R\}\longrightarrow0,\\
 &\sup_{y\in C_R}\operatorname{dist}(y,S)\longrightarrow0 .
 \end{aligned}                                                    \tag{1}
$$
The empty collection is allowed with $t=0$. The compact set $S$ is outside $\overline B_L$ and
$$
           |Z_1(|y|)|+|Z_{20}(|y|)|>0\qquad(y\in S).
$$
Allow either of the following.

* $S$ is contained in finitely many concentric circles centered at zero, missing an open arc of each.
* $S$ satisfies the path conditions of [the branching curves proof](weak-sources-on-branching-curves.md). For example the added obstacles may approach a long radial segment or a tree of curves as specified there.

There is no uniform bound on the number of added components and no lower bound on their mutual distances.

Let $F_j$ be the difference of the full far fields of the displayed obstacles at direction $e_j$. Use the $L^2$ norm on the observation circle with normalized angular measure.

**Theorem.** If $F_1=0$, then for all sufficiently large $M$,
$$
 \begin{aligned}
        \|F_{20}\|_2&\ge \exp(-2M\log M-CM),\\
                   t&\le C\big(\|F_{20}\|_2+\exp(-2M\log M+CM)\big).
 \end{aligned}                                                    \tag{2}
$$
The constant may depend on the fixed setup. There are choices of the central walls with $F_1=0$ and $\|F_{20}\|_2\le C(t+\exp(-2M\log M+CM))$. In particular the scale of the second error is comparable to $t$ when the added capacity dominates the displayed upper error. For arbitrarily small $t$, including zero, the first inequality of (2) still excludes equality.

### More general calibration

Use the uniform norm $X$ of regular solutions on $\overline B_L$ and let $\mathcal P_m$ retain the angular orders of absolute value at most $m$. Define
$$
 P_e(x)=e^{ie\cdot x},\quad V_j=P_{e_j}+S_{A_R}P_{e_j},\quad
 T w=S_{A_R}w,\quad E_j=V_j+Tw_j^0-p_j^0 .
$$
These are restrictions to a neighborhood of the center when used as inputs. In particular $E_j$ is defined using **fixed circular outgoing fields**. It does not depend on the new obstacles or on the final walls.

Allow any disks $A_R$ centered at $R\le|y|\le2R$ with center separation at least $1/16$, radii $r_y<1$ and
$$
 \eta_y=\frac{\pi}{2\log(1/r_y)},\qquad
 \|\eta\|_\infty\le\epsilon/R,\qquad
 \|\eta\|_2\le C\sqrt{M/R},\qquad M\asymp\sqrt R ,                \tag{3}
$$
with $\epsilon$ sufficiently small. For some $0<\beta\le1$ suppose
$$
 \|E_j\|_X\le\gamma=\exp(-M\log M+C_0 M),\qquad
 \|\mathcal P_{\lfloor\beta M\rfloor}E_j\|_X
                  \le\exp(-(1+\beta)M\log M+C_0M).              \tag{4}
$$
Write $E_{j,m}$ for the coefficient of $J_{|m|}(r)e^{im\theta}$ and set $N=M+1$, $l=N+20$. Require
$$
      |E_{20,-N}|\ge c_0>0,\qquad
      |E_{1,1+l}|+|E_{1,1-l}|=o(M^{19}).                         \tag{5}
$$
Under (3)–(5) the first inequality of (2) holds without change. In its second inequality and in the upper bound for a choice of walls replace the upper error by
$$
                         H=\exp(-(1+\beta)M\log M+C_1 M)
$$
for a sufficiently large fixed $C_1$. We increase $C_1$ when needed to absorb fixed exponential factors in the input estimates. In particular $\gamma^2=O(H)$ and $H=o(\gamma)$.

## 2. Three groups of obstacles

Choose concentric observation circles of fixed radii $r_0,r_+$ with $b<r_0<L$ and $r_+$ strictly enclosing the entire fixed region of (1). Let $Y_0,Y_+$ denote the outgoing Cauchy data norms (supremum of value plus supremum of radial derivative) there. For an outgoing field $w=\sum_m w_m H_{|m|}^{(1)}(r)e^{im\theta}$ outside its observation circle write $B(w)=\|(w_m)\|_{\ell^2}$. Its far field has norm $\sqrt{2/\pi}\,B(w)$.

We recall three estimates and explain their use with the extra obstacles.

**The distant array.** For either fixed circle, write $Y$ for its norm. The [distant disk estimates, Section 1](sharp-error-after-calibrating-two-waves.md) give
$$
 \begin{aligned}
      \|Tw\|_{C(\overline B_{R/2})}&\le C\sqrt{M/R}\,\|w\|_Y,\\
      \|Tw\|_X&\le o(1)B(w)+E_*,\\
 c B(w)-E_*\ \le\ \|(w+S_{A_R}w)^\infty\|_2&\le C B(w)+E_*,
 \qquad E_*=\exp(-4M\log M+CM).
 \end{aligned}                                                    \tag{6}
$$
The last two estimates are for bounded $\|w\|_Y$. For the upper $L^2$ estimate use the second line of (6) of that proof and the triangle inequality. The proof uses only fixed observation radii and (3). In particular it works on $r_+$ for the sum of the central and added radiation. The first line holds also for the larger physical disk indicated, by the same kernel bound. On any fixed interior compact set it controls derivatives as well.

We will need $V_j\to p_j^0$ with derivatives near the added obstacles. Here the rate in (4) matters, since continuation from an inner disk is not a bounded map on arbitrary fields. In $\overline B_{R/2}$, $E_j=O(1+\sqrt M)$ by the disk estimates for $V_j$ and (6), since $p_j^0$ is bounded on the physical plane. The tail above order $M$ on any fixed larger disk is $O((C/M)^M)$ by [estimate (14) of the sharp error proof](sharp-error-after-calibrating-two-waves.md), applied with the larger fixed radius. For the first $M$ orders the cost of enlargement is at most $\exp(CM)$ by the fixed-radius Bessel series, comparing each coefficient to its value at a small positive radius where no $J_m$ vanishes. Thus $E_j=o(1)$ on each such disk. Use (6) and interior estimates for the asserted convergence.

**The added obstacles.** Write $Q f=S_{C_R} f$ for input $f$ regular on a fixed neighborhood of $S$. We use the following estimates with the input measured on a slightly larger closed neighborhood $U$ of $S$, away from $\overline B_L$ and inside $B_{r_+}$,
$$
      \|Q f\|_X+\|Q f\|_{Y_+}\le Ct\|f\|_{C(U)}.                 \tag{7}
$$
For $t>0$ there is a subsequence and a probability measure $\sigma$ supported on $S$ such that for inputs tending to $f^*$ uniformly on $U$,
$$
      (Q f)/t\longrightarrow
       -\frac i4\int_S H_0^{(1)}(|x-y|) f^*(y)\,d\sigma(y)
                 \qquad\text{in }X .                           \tag{8}
$$
The measure is the same for both inputs. These are the estimates in [Section 4 of the small-capacity proof](weak-arrays-on-incomplete-rings.md) with no central component in the Green operator. In detail, the minimum-energy extension of $f$ on $C_R$ has $H^1$ norm $O(\sqrt t)\|f\|_{C(U)}$ by multiplying the extension of one by a cutoff times $f$ and using interior estimates. The projected difference of the outgoing and modified Helmholtz resolvents has norm $o(1)$ there by compactness. Thus the source paired with any fixed smooth test is bounded by the product of two extension bounds, giving (7) also for the differentiated kernels at $r_+$. The limiting pairing is minus the integral of the input times the test against the weak limit of the normalized energy densities, as in equations (10)–(12) there. This yields (8).

**The central walls.** For each $j$ and $D=K,W$ write $p_D$ for the actual input at the center, $w_D$ for the outgoing contribution of $D$ and $q_D$ for that of $C_R$, suppressing $j$ temporarily. They solve
$$
 \begin{aligned}
 p_D&=V_j+T(w_D+q_D)+q_D &&\text{in } X,\\
 w_D&=S_Dp_D,\\
 q_D&=Q\big(V_j+T(w_D+q_D)+w_D\big).
 \end{aligned}                                                   \tag{9}
$$
The last input is taken on $U$. These equations follow by checking each boundary after summing the outgoing contributions. They are uniquely solvable by contraction in $Y_0$ for $w_D$ and in $X$ and $Y_+$ for $q_D$. Indeed $S_D:X\to Y_0$ is uniformly bounded, propagation from $Y_0$ to $U$ and $Y_+$ is bounded by Green representation, and the $q_D$ equation has operator bound $O(t)$ on the two unknowns. In the simultaneous iteration give the $q_D$ norms a fixed large weight to absorb their bounded coefficient in the $w_D$ equation, then use (6) and (7). All fields in the indicated norms are bounded. We get $q_D=O(t)$, $p_D\to p_j^0$, $w_D\to w_j^0$ and convergence of the input of $Q$ to $U_j^*$ on $U$.

Write $w=w_K-w_W$, $q=q_K-q_W$ and $v_j=(S_K-S_W)p_K$. Subtraction gives
$$
 \|q\|_X+\|q\|_{Y_+}\le Ct\|w\|_{Y_0},\qquad
 v_j=w-S_W\big(T(w+q)+q\big),\qquad
 F_j=(w+q+S_{A_R}(w+q))^\infty .                                  \tag{10}
$$
In particular
$$
 \begin{aligned}
 B(v_j)&\le C\big(\|F_j\|_2+t\|w\|_{Y_0}+E_*\big),\\
 \|F_j\|_2&\le C\big(B(v_j)+t\|w\|_{Y_0}+E_*\big),\\
 \|w\|_{Y_0}&\le C\|v_j\|_{Y_0}.
 \end{aligned}                                                   \tag{11}
$$
For the first two inequalities, the absolute difference of $B(v_j)$ and $B(w+q)$ is at most $Ct\|w\|_{Y_0}+o(1)B(w+q)+CE_*$ by (6), (7), (10) and the uniform bound for $S_W$. Use (6) on the combined wave and absorb the $o(1)$ term. For the last inequality use the first line of (6) instead.

When $F_1=0$ we have the stronger exact statement $v_1=0$. The common exterior fields coincide by Rellich uniqueness. Their normal traces agree on $A_R,C_R$, so the outgoing terms from these common components agree separately by Green representation using the total normal traces. Hence the central regular inputs are the same and the central outgoing terms agree outside $W$.

## 3. The error visible in fixed angular orders

From now on $p_j$ denotes $p_K$ at incidence $e_j$. By the [inner-wall continuation](continuation-through-the-inner-wall.md) and [the moving-wall parametrization](two-prescribed-annulus.md), every first match sufficiently near these circles has both graphs given by an analytic function of $p_1$ and one real scalar $g$, with $g\to g_0$ at the reference pair. The hypotheses hold by the convergence in Section 2. The maps into $C^2$ graphs and outgoing traces on $r_0$ are real analytic. Use the normalization fixing a real component of the outgoing order-one coefficient as in [the sharp error proof](sharp-error-after-calibrating-two-waves.md). With $p_1=p_1^0$ varying $g$ moves the radii along the order-one radial zero curve. At $g=g_0$ the derivative of the order-20 coefficient of $v_{20}$ in $g$ is nonzero. Indeed the disk multiplier $-J_{20}(s)/H_{20}^{(1)}(s)$ has nonzero derivative by the Wronskian and the two radial zero curves have different slopes at the crossing, as in [the quadratic calculation](quadratic-obstruction-to-distant-arrays.md).

Put
$$
 D_j=p_j-p_j^0-E_j,\quad
 x=|g-g_0|+\|D_1\|_X+\|D_{20}\|_X,\qquad f=\|F_{20}\|_2 .
$$
We record the estimates
$$
        x=O(t+H+f),\qquad
        \|D_j-q_{K,j}\|_X\le o(1)x+O(H)+o(t) ,                   \tag{12}
$$
where $q_{K,j}$ restores the incident index.

Here are details of the angular orders used to prove (12). Regard $w_{K,j}$ and $v_j$ as analytic functions of $(p_1,p_{20},g)$. Their linear changes at the reference from $(E_1,E_{20},0)$ have $Y_0$ norm $O(\gamma)$. The low part of these changes from $|m|\le\lfloor\beta M\rfloor$ has norm $O(H)$ by (4). For the other part all output orders have absolute value at least $\beta M-22$. Indeed the first input order $m$ gives only ordinary graph orders $\pm(m-1)$ by equivariance under rotation with the first phase removed. Its contribution to the outgoing field in row $j$ shifts those orders by $j$. The direct contribution of an input to its own row keeps its order. This also follows by differentiating the two circle traces. The angular rule extends from finite sums by uniform approximation for the inputs in (4), which extend beyond $\overline B_L$.

For a $Y_0$ trace with this high support, division by $H_{|m|}^{(1)}(r_0)$ gives a factor at most $\exp(-\beta M\log M+O(M))$ in the coefficient norm $B$, by Parseval and the fixed-argument Hankel asymptotic. The high changes thus have $B$ norm $O(H)$. In particular **all** linear changes just considered have $B$ norm $O(H)$ and the high changes vanish at every fixed order for large $M$. The Taylor remainders are $O((\gamma+x)^2)$ in $Y_0$.

By (9), $D_j-q_{K,j}=T(w_{K,j}-w_j^0+q_{K,j})$. Apply the second line of (6) to the linear term in $E$, and the first to the terms of size $O(x+(\gamma+x)^2+t)$. This proves the second estimate of (12). Also $\|v_{20}\|_{Y_0}=O(\gamma+x)$. The fixed order-20 coefficient and its nonzero scalar derivative give
$$
 |g-g_0|\le C\left(B(v_{20})+\sum_j\|D_j\|_X+H+x^2\right).
$$
Use (11), $\gamma^2=O(H)$ and $\|q_{K,j}\|_X=O(t)$, absorbing $o(x)$ since $x\to0$. This proves (12).

**We claim $t=O(f+H)$.** Otherwise pass to a subsequence with $t>0$ and $f+H=o(t)$. By (12), $x=O(t)$ and by (8) we have
$$
   \frac{D_j}{t}\longrightarrow
    L_j(x')=-\frac i4\int_S H_0^{(1)}(|x'-y|)U_j^*(y)\,d\sigma(y)
                   \quad\text{in }X.                              \tag{13}
$$
Pass further so $(g-g_0)/t$ converges to some real $g_*$. Now $B(v_{20})=o(t)$ by (11) since $\|w\|_{Y_0}=o(1)$, and $v_1=0$. In the Taylor expansion of each $v_j$, the linear term in $E$ is $O(H)$ in $B$ and $(\gamma+x)^2=o(t)$. After division by $t$ only the derivative in $(L_1,L_{20},g_*)$ remains. It has $B$ norm zero, hence zero outgoing difference.

The corresponding graph derivatives are common real displacements on both circles. Differentiating the boundary traces gives equation (1) of [the branching curves proof](weak-sources-on-branching-curves.md) with the two sources in (13). For incomplete rings the same linear implication is proved in [Sections 2–3 of the rings proof](weak-arrays-on-incomplete-rings.md). Both source measures must vanish. This is impossible since $\sigma$ is a probability measure and the two factors $U_j^*$ do not vanish simultaneously on $S$. The claim follows.

## 4. The first uncontrolled negative order

It suffices to consider $f\le H$, since otherwise the first lower bound in (2) holds after increasing its constant. The claim and (12) give $t+x=O(H)$. In particular
$$
 \|p_j-p_j^0\|_X=O(\gamma),\qquad
 \|p_j-p_j^0-E_j\|_X=O(H).
$$
Extraction of a regular coefficient of absolute order $M+O(1)$ costs at most $\exp(M\log M+O(M))$ in $X$ by evaluation on a fixed small circle. Thus (5) persists for the actual $p_j-p_j^0$, with $c_0$ replaced by $c_0/2$.

For clarity, write $a',b'$ for the circular radii given by $(p_1^0,g)$, and write the actual walls as these radii plus real displacements $h_{a'},h_{b'}$ of size $O(\gamma)$ in $C^2$. At fixed $g$ the angular order $m\ne j$ of the difference satisfies
$$
\begin{aligned}
 H_s^{(1)}(b')(v_j)_m
   ={}& \big[J_s(b')-D_s' J_s(a')\big]\, (p_j-p_j^0)_m\\
      &+ q_{j,b'}'(h_{b'})_{m-j}
            -D_s' q_{j,a'}'(h_{a'})_{m-j}
       +O\left(\gamma^2|H_s^{(1)}(b')/H_s^{(1)}(r_0)|\right),\\
 s={}&|m|,\qquad D_s'=H_s^{(1)}(b')/H_s^{(1)}(a').
\end{aligned}                                                     \tag{14}
$$
Here $q_{j,d}'$ is the radial derivative of the disk total at $d$ with regular input $p_j^0$ after removing $e^{ij\theta}$. This is [equation (10) of the sharp error proof](sharp-error-after-calibrating-two-waves.md), just the first variation at two disks and the quadratic remainder transported from $r_0$. It concerns the central operators alone, so the presence of $C_R$ changes only the inputs.

Use $j=1$ at $m=1+l,1-l$, conjugating the latter equation. The two rows on $(h_{b'})_l,(a'/b')^l(h_{a'})_l$ tend to
$$
           (Z_1'(b),-\lambda Z_1'(a)),\qquad
           (Z_1'(b),-\lambda^{-1}Z_1'(a)).
$$
They are independent. The ratios $J_{N+19}(b')/J_N(b')$ and $J_{N+21}(b')/J_N(b')$ are $O(M^{-19})$ and $O(M^{-21})$. The Taylor errors of (14) at these orders are $O(\exp(-2M\log M+CM))=o(J_N(b'))$. By $v_1=0$ and (5), both unknowns are $o(J_N(b'))$. On row $j=20$, $m=-N$, the wall index is $-l$. The real displacements therefore contribute only $o(J_N(b'))$, since $|D_N'|\le C(a'/b')^l$. The regular multiplier is $(1+o(1))J_N(b')$. We conclude
$$
            B(v_{20})\ge c\,J_N(b')/|H_N^{(1)}(b')|
                         \ge\exp(-2M\log M-CM).
$$
Finally (11) costs an extra term bounded by $Ct(\gamma+x)+CE_*=O(H\gamma+E_*)$. Its ratio to the last lower bound tends to zero since $\beta>0$. This proves (2). In particular the return from the added obstacles cannot be discarded merely on the ground that $t$ is small. Its **difference** on the two configurations gains the additional factor $O(\gamma)$.

## 5. Attainment and the specified arrays

For the upper bound fix $g=g_0$ and solve (9) for the first wave using the central solution $K(p_1,g_0),W(p_1,g_0)$ and its common outgoing field $w(p_1)$ from [the one-wave parametrization](two-prescribed-finite-receivers.md). Explicitly, given $p_1$ near $p_1^0$, first solve the last line of (9) with $w_D=w(p_1)$. Its operator in $q_D$ has norm $o(1)$ by (6)–(7). The solution has size $O(t)$ and Lipschitz constant $O(t)$ in $p_1$ since $w(p_1)$ is locally Lipschitz. The first line of (9) then defines a contraction of a fixed small closed ball about $p_1^0$ into itself for large $M$. The common correction outside $W$ supplies exactly the same input to $C_R,A_R$ from either central domain. This gives $F_1=0$. Solve the second-wave equations on the resulting obstacles. With $g$ fixed, the second estimate in (12) alone gives $x=O(t+H)$. The Taylor bounds of Section 3 give $B(v_{20})=O(t+H)$, hence $f=O(t+H)$ by (11). All central walls tend to the two circles as required.

We verify that the original calibrated arrays have (3)–(5) with $\beta=1$. Equation (3) and the three omitted-order bounds in (5) follow from [Section 3 of the sharp error proof](sharp-error-after-calibrating-two-waves.md), applying its (13) with $w=w_j^0$. Take $c_*$ small enough that the scattered regular coefficients there have absolute value at most $1/2$. The plane-wave coefficients all have modulus one.

In Section 4 of that construction, **before** any $C_R$ is added, the prepared inputs $p_j^{\rm ref}=V_j+Tw_j^{\rm ref}$ at the smaller central domain have differences from $p_j^0$ supported on $|m|>M$ with norm at most $\exp(-M\log M+CM)$, and the first scalar is fixed at $g_0$. By the same rotation and division argument used in Section 3 above,
$$
  B(w_j^{\rm ref}-w_j^0)\le\exp(-2M\log M+CM).
$$
The quadratic remainder already satisfies this bound on $r_0$. Thus (6) gives the same bound in $X$ for $T(w_j^{\rm ref}-w_j^0)$. Applying $\mathcal P_M$ costs at most $2M+1$ in $X$ by the integral formula for each angular projection. This proves (4) with $\beta=1$, increasing $C_0$ if needed. Only the distant components are kept from that construction. The final $C^2$ central walls in the lower bound can be chosen afresh.

The [scale checks](check_weak_additions.py) verify the factorial comparisons and the effect of dividing a high angular mode by its Hankel factor. They complement the [interval checks on the three signed orders](check_first_omitted.py).

**What worked.** If the added capacity is larger than the allowed low-order error, the response in fixed orders forces an impossible pair of source measures. If it is smaller, the regular input at order $-M-1$ still has a nonzero coefficient. The two estimates cover every relative rate.

**Limit.** This rules out using the indicated added obstacles to turn the calibrated examples into exact two-wave counterexamples. It needs the indicated limiting support, the nonvanishing condition and the calibration and omitted-order tests. It leaves other arrays and general obstacles undecided.

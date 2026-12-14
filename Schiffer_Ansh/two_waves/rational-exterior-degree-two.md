# Two prescribed nonparallel waves for a rational exterior map of degree two

**Theorem.** In the plane let the exterior of a sound-soft obstacle $D$ be the image of $|z|>1$ under

$$
                         f(z)=a z+b+\frac{c}{z-p},
 \qquad ac\ne0,\qquad 0<|p|<1 .
 \tag{1}
$$

Assume $f$ is injective and regular on the closed exterior, with the usual interpretation at infinity. Let $D'$ be any admissible bounded sound-soft competitor with $C^2$ boundary and connected exterior. For **any** $k>0$ and any two incident directions $d_1\ne\pm d_2$ fixed in advance,

$$
 u^\infty_D(\hat x,d_i)=u^\infty_{D'}(\hat x,d_i)
           \quad\text{for every }\hat x\in S^1,\quad i=1,2
           \quad\Longrightarrow\quad D'=D .
$$

No rationality, analyticity or connectedness of the competing solid is assumed. For example $a=1,b=0$, $0<|c|<(1-|p|)^2$ gives the hypotheses by the divided difference. The case of a pole at zero is outside this proof. The [earlier comparison of rational maps](../scratchpad2/rational-no-centered-pole.md) required a rationality hypothesis on the other obstacle.

The main point is to deal with the two extra poles of the continued parametrization. Each can account for at most half as much logarithmic growth as an incident exponential. A count alone would allow equality. We show that equality would make two explicit rational expressions in the continued coordinates have small logarithmic means. Together those expressions determine the coordinates up to a quadratic equation, which is impossible at the required growth.

## 1. The continued field

In independent characteristic coordinates $Z=x_1+i x_2$, $W=x_1-i x_2$, put

$$
 A(t)=f(1/t),\qquad B(u)=\overline{f(\bar u)},\qquad
 r=\bar p,\quad s=1/p,\qquad
 X=\widehat{\mathbb C}\setminus\{0,\infty,r,s\}.
$$

The physical exterior uses $|t|<1$ and $u=1/\bar t$. The rim has $u=t$. The poles of $A$ are $0,s$, those of $B$ are $\infty,r$, all simple and disjoint. The involution $x\mapsto1/\bar x$ exchanges the two pairs $0,\infty$ and $r,s$ internally.

Use both total fields and their physical conjugates, continued holomorphically. For any of the four fields $U$, write

$$
 G(t,u)=U(A(t),B(u)),\qquad
 G_{tu}=-\lambda A'(t)B'(u)G,\qquad G(t,t)=0,\qquad \lambda=k^2/4.
 \tag{2}
$$

The incident terms are $e^{\alpha A(t)+\beta B(u)}$ with $(\alpha,\beta)=\pm(ik\bar d/2,ikd/2)$ for the two complex unit directions $d$. In particular $\alpha\beta=-\lambda$. The identities initially hold at $(1,1)$ by analytic Dirichlet regularity. We continue on the product of the universal covers of $X$. We give the growth details, since keeping track of the determinations and the exponent $1/2$ is essential.

Put $J(x,y)=\sum_{m\ge0}(-\lambda xy)^m/(m!)^2$. With $Q(t)=G_t(t,t)$, $F(t)=G(t,1)$ and $L(u)=G(1,u)$ we have

$$
 G(t,u)=\int_u^t Q(v)J(A(t)-A(v),B(u)-B(v))\,dv .
 \tag{3}
$$

For any solution of the mixed equation we also have

$$
 \begin{aligned}
 G(t,u)={}&F(t)+L(u)-G(1,1)J(A(t)-A(1),B(u)-B(1))\\
 &+\int_1^t J_x(A(t)-A(v),B(u)-B(1))F(v)A'(v)\,dv\\
 &+\int_1^u J_y(A(t)-A(1),B(u)-B(v))L(v)B'(v)\,dv .
 \end{aligned}
 \tag{4}
$$

These follow by differentiation and uniqueness for the analytic data. We use $|J|\le e^{2\sqrt{\lambda |xy|}}$, with additional factors $\lambda|y|,\lambda|x|$ for $|J_x|,|J_y|$. In (3) differentiation of $F$ or $L$ gives a Volterra equation of the second kind for $Q$ with leading coefficient $1$ or $-1$. No division by $A'$ or $B'$ is involved. Continuation on compact paths follows from the ordered-integral factorial bound whenever the corresponding trace is known.

For reference paths on $|t|\le1$ one knows $F$ from the physical exterior, and for $|u|\ge1$ one knows $L$. A collar is available on both sides of the rim. Indeed use Green representation with its contour moved slightly into the analytic solid. The order-zero Hankel kernel has an entire part and a coefficient times the sum of two logarithms of the characteristic differences, by the [Bessel series](https://dlmf.nist.gov/10.8). On the indicated sides, loops in that variable change the trace by an entire function of its physical coordinate, bounded by $C e^{C\sqrt{1+|z|}}$ for a fixed loop, with $z$ denoting the physical coordinate. Call this a small entire trace.

We recall the continuation argument of [Sections 1–2 of the rational-map proof](../scratchpad2/rational-no-centered-pole.md). For (2) there are two spaces of germs with a small entire trace, either $F=H(A)$ or $L=H(B)$. Such a germ continues along every path by (3). Each space is preserved by simultaneous loops in the two variables. For instance after a loop in the first variable the horizontal trace $H(A)$ is unchanged, and moving the lower endpoint of (3) around that loop adds a compact history integral with a small entire kernel in $A(t)$. The same reasoning applies to the other trace. On each based generating loop of $X$ taken on one side of the rim, the native simultaneous change belongs to one of these spaces by the physical loop calculation and the same endpoint integral. Thus any word of loops changes the diagonal germ by a sum of the two types. Subdivide paths at the collar, inserting trips back to 1 and their reverses there at changes of side. This continues $Q$ on every path and gives (3) on the product of the covers.

We need a quantitative version. Use paths with a prefix in a fixed compact part of $X$ of length at most $\ell$, followed near an end by a ray in the pole coordinate $A$ or $B$ from a fixed large radius. For a compact path of length $\ell$, the comparison with a bounded reference path uses $O(1+\ell)$ generators. For example subdivide into arcs shorter than a Lebesgue number of a finite disk cover of the compact part, using fixed access paths and bounded local connectors to the chart centers. The finitely many transition loops suffice, or use a finite good cover. On a generator, solving the fixed-path Volterra equation for $Q$ bounds the new small entire trace by the former bound times a fixed constant. More explicitly use the norm $\sup |H(z)|e^{-C_0\sqrt{1+|z|}}$ with $C_0$ large enough for the finitely many generator kernels and physical period functions. Cauchy's estimate on their compact arguments controls $H'$ and hence $Q$ there. The endpoint history has bounded norm by (3). Starting with the two zero changes and adding the native generator changes gives norm at most $e^{C(1+\ell)}$. This also bounds the continued germs and $Q$ on the compact prefixes. To compare a trace after a loop in just its own variable to the simultaneous calculation, subtract the extra endpoint integral, again of this bounded small entire type.

**Growth of the changes.** For a pole approached along a ray with pole coordinate of modulus $R$, the cost of either type of change on either trace is at most

$$
                         \exp\{C(1+\ell)+C\sqrt R\}.
 \tag{5}
$$

Here is the ordered-integral argument, including the case where the other coordinate has the pole. For $F=H(A)$ put

$$
 V(Z,1)=H'(Z),\qquad
 V_u(Z,u)=-\lambda B'(u)\int_{A(u)}^Z V(\xi,u)\,d\xi .
$$

Then $\int_{A(u)}^{A(t)} V(Z,u)\,dZ$ satisfies (2) with the specified horizontal trace. Along the bounded reference prefix and ray let $l_A,l_B$ denote lengths in the two physical coordinates, increased by one. In the iterated equation the ordered $B$ integrations cost $l_B^j/j!$. The nested $Z$ primitives cost $l_A^j/j!$ up to a fixed factor to power $j$, by following the ordered subpaths of $A$ and a final segment to the evaluation point. More explicitly, order the integration parameters $u_j\le\cdots\le u_1\le u$ by path time, with $u_1$ the outermost. Follow the $A$ path **forward** through $A(u_j),\dots,A(u_1),A(u)$, then append a return portion to $Z$, of total length at most $2l_A$. For the $i$-th spatial integral go from the indicated occurrence of $A(u_i)$ to the preceding spatial variable on this same parametrized path. The nested spatial variables then occur in increasing order from the innermost to the outermost on the common path. This gives $(2l_A)^j/j!$. Since the primitives are entire the paths may be so chosen. The final evaluation for the trace $L(u)$ uses $Z$ along the path from $A(u)$ back to $A(1)$. One of $l_A,l_B$ is bounded, the other $O(1+R)$, and the initial derivative is bounded on these paths by $e^{C(1+\ell)+C\sqrt R}$. Summing the factorial series proves (5). The horizontal trace itself is immediate. Exchange variables for $L=H(B)$.

On native reference paths the same estimate holds for the **total** traces at $r,s$. For instance at $s$ the vertical trace $L$ is regular from the physical $B$ side. Use the preceding primitive argument with roles exchanged to compute $F$ on that path. The spatial primitives now use the bounded path in the physical $B$ exterior from $B(1)$ to $B(s)$, with the native derivative along this path in place of an entire derivative. Take the reference on $|t|\ge1$ and use a simple path in the exterior chart, possible by univalence, so the primitives exist on a thin simply connected neighborhood of the path, including its end at $B(s)$. The other length is $O(1+R)$. At $r$ exchange the roles.

### The two remaining punctures

At $t\to0$ the original trace $F$ is the incident term $e^{\alpha A(t)+\beta B(1)}$ up to (5), by the physical layer bound. Likewise at $u\to\infty$ the original trace $L$ is $e^{\alpha A(1)+\beta B(u)}$ up to (5). There are also two reflected contributions, at $t\to\infty$ for $F$ and $u\to0$ for $L$. We record the one for $F$. Write $T=B(t)=R e^{i\theta}$ near $t=\infty$, $\mu=\Re(\beta e^{i\theta})$. For any $\epsilon>0$ we have

$$
 \begin{aligned}
 |F(t)|&\le C_\epsilon e^{(\max(\mu,0)+\epsilon)R}
                         +e^{C(1+\ell)+C\sqrt R},\\
 F(t)&=-e^{\alpha A(t)+\beta T}(1+O_\delta(1/R))
                         +O(e^{C(1+\ell)+C\sqrt R})\quad(\mu\ge\delta>0).
 \end{aligned}
 \tag{6}
$$

At $u\to0$ exchange $A,B$ and $\alpha,\beta$ for $L$. It suffices to prove (6) on the reference lift with $t$ in $|t|\ge1$, by (5). Use (4) on the diagonal for the scattered solution. The left side is minus the incident wave, the vertical scattered trace is of small growth, and $A$ is holomorphic as a function of $1/T$ at zero. The kernel of the final horizontal integral with $B(v)=x e^{i\theta}$ is bounded by

$$
              C R x^{-2}\exp(C\sqrt{(R-x)/x})\,dx,
                          \qquad R_0\le x\le R.
$$

All other terms except the unknown horizontal scattered trace cost $C e^{C\sqrt R}$. After multiplication by $e^{-\rho(R-x)}$ the integral of the kernel is $O_\rho(1/R)$ for $\rho>0$ by splitting at $R/2$. Divide the equation by $e^{\rho R}$ and use the running supremum where this last bound is below $1/2$. Taking $\rho=\max(0,\mu)+\epsilon$ proves the first estimate, and taking $\rho=\mu\ge\delta$ and substituting once more proves the second. The incident term at the fixed horizontal anchor is bounded there.

## 2. The parameter disk and path costs

Suppose a regular physical common zero arc on some continuation along a real path in $X$ is not on the original rim. Here a real path means $u=1/\bar t$, starting at the physical base. Complexify the arc and take its irreducible component in the joint zero set on the product of the two universal covers. Normalize and take a universal disk parameter $\zeta$. Indeed $X$ is a sphere with four punctures and has disk cover, so the nonconstant coordinate projections rule out parabolic and compact uniformizations. We use $t,u$ also for these parameter functions.

Choose the origin on the real arc. The antiholomorphic involution exchanging the two projections via $t\mapsto1/\bar u$ fixes the arc and preserves the joint zeros since the physical conjugates were included. It acts on the two covers by taking each path to its exchanged reflected path from 1. On the normalization the component is preserved by the fixed arc, and its lift fixing the origin of the disk is, after rotation, conjugation. Consequently

$$
                         u(\bar\zeta)=1/\overline{t(\zeta)} .
 \tag{7}
$$

Write $h_\infty(x)=\log^+|x|$, $h_j(x)=\log^+(1/|x-j|)$ for $j=0,r,s$, and $h_*(x)=h_r(x)+h_s(x)$. Up to bounded errors these functions are supported in disjoint end neighborhoods. We can equally cut them off outside those neighborhoods for estimates. Circle means on $|\zeta|=\rho<1$ are denoted by angle brackets, and $M=\langle h_\infty(t)\rangle$. All eight end heights have means $M+O(1)$. For $t$ this follows from the harmonic functions $\log|t-j|$ with constant means and $\log^+|t-j|=h_\infty(t)+O(1)$. For $u$ use (7).

We recall the disk metric estimate of [Section 1 of the two-disk proof](two-disks-against-arbitrary-competitors.md), here applied to the four-punctured sphere $X$. Let $d_t,d_u$ be hyperbolic distances of the two lifted projections from their base lifts. There is a positive harmonic function $P$ on the parameter disk such that the two paths can be chosen with total compact prefix length $\ell$ satisfying

$$
 \log(2+\ell)\le P+C\log(2+d_t+d_u),\qquad
     \langle d_t+d_u\rangle\le C(1+M),\qquad M\longrightarrow\infty .
 \tag{8}
$$

For clarity, in the cover coordinate $v$ based at zero, $\log(1/(1-|v|^2))$ equals distance up to a bounded error and has hyperbolic Laplacian one. On $X$ construct another function with Laplacian one, bounded above by $C+C h_\infty$. In a standard cusp coordinate $q$ use $-\log\log(1/|q|)$ at each puncture, adding $(\operatorname{area}(X)/2\pi)\log(1/|q|)$ just at infinity. Cut off and correct by the smooth Poisson problem on the filled sphere, whose integral condition holds by the boundary flux. The lifted difference is harmonic, proving the mean bound. Both cover coordinates have radial limits almost everywhere and cannot both be interior there, since local properness and finite fibers of normalization would imply convergence inside the parameter disk in a covering chart. Fatou's inequality gives divergence of the distance means, hence of $M$.

For the path assertion take radial geodesics in the two covers and project cusp excursions to fixed boundary circles, retaining a final radial segment if needed. The disjoint lifted cusp horoballs at base distance in $[m,m+1)$ number at most $Ce^m$ by hyperbolic area packing. Each casts an angular interval of length at most $Ce^{-m-y}$ for rays penetrating to depth $y$. Thus the supremum of penetration depth minus $3\log(m+2)$, with negative values discarded, has an integrable boundary majorant. Its Poisson extension bounds the maximal penetration up to any given point modulo $C+C\log(2+d)$, since rays in an interval of harmonic measure bounded below there stay within bounded hyperbolic distance up to that point. Projection to a fixed circle costs at most a constant times the exponential of penetration depth per unit of metric length, by the cusp metric $|dq|/(|q|\log(1/|q|))$. A regular change at zero from $q$ to the reciprocal pole coordinate preserves these estimates. This proves (8) as in the cited argument. In particular the nonnegative bound

$$
               E=1+P+\log(2+d_t+d_u)
                       \quad\text{satisfies}\quad \langle E\rangle=o(M).
 \tag{9}
$$

## 3. What can accompany each incident exponential?

We claim the pointwise estimates

$$
 \begin{aligned}
 h_\infty(t)&\le \tfrac12 h_*(u)+C E, &
 h_0(u)&\le \tfrac12 h_*(t)+C E,\\
 h_0(t)&\le h_\infty(u)+h_0(u)+h_*(u)+C E .
 \end{aligned}
 \tag{10}
$$

We give details for the first one. If it fails with every constant, take a sequence on which $(h_\infty(t)-\tfrac12 h_*(u))/E\to\infty$. Then $t\to\infty$, $T=B(t)$ has modulus $R$ dominating every fixed power of $2+\ell$, and if the opposite coordinate tends to $r$ or $s$ its pole size $S$ satisfies $S=o(R^2)$. Pass to a subsequence with $u$ either in a fixed compact part or approaching one puncture.

If $u$ stays compact or approaches $r,s$, use for $S$ one plus the size of the large pole coordinate, or a fixed constant on the compact part. Choose one of the four fields so that $\Re(\beta T)\ge\delta R$ with a fixed $\delta>0$, possible by nonparallelism. Its leading horizontal term in (6) dominates. Indeed $A(t)$ stays bounded, and the opposite trace, both compact histories and the errors (5) in (4) cost at most

$$
                  \exp\{C(1+\ell)+C\sqrt R+C\sqrt S\}.
$$

The horizontal terminal integral of the growing part, divided by $e^{\Re(\beta T)}$, costs at most

$$
 C\int_{R_0}^R S x^{-2}
       \exp\{C\sqrt{S(1/x-1/R)}-\delta(R-x)\}\,dx .
 \tag{11}
$$

On the first half use $C\sqrt S-\delta R/2$ in the exponent. On the second half use $C\sqrt{S(R-x)}/R-\delta(R-x)$, giving $O(S/R^2)$. Both go to zero. This contradicts the joint zero. The square root at both extra punctures is the reason for the coefficient $1/2$ in (10).

It remains to discuss $u\to0$ or $u\to\infty$. Put $S=A(u)$ in the first case and $S=B(u)$ in the second, now using $S$ for the complex coordinate, and $R_*=\max(|T|,|S|)$. There are two candidate leading terms in (4),

$$
              -e^{\alpha A(\infty)+\beta T},\qquad
  \begin{cases}
      -e^{\beta B(0)+\alpha S} & u\to0,\\
      +e^{\alpha A(\infty)+\beta S} & u\to\infty .
  \end{cases}
 \tag{12}
$$

We justify when these approximations can be used. Pick a field maximizing the larger of the two real linear growth rates in (12) over all four fields. The maximum is at least $\delta R_*$ by the same angular bound. Both rates for that field must be at least $\delta R_*/2$ for large $R_*$. Otherwise the larger term dominates by (5)–(6) and (11) with the terminal size of the larger term comparable to $R_*$ and the other size at most $R_*$. In detail, when $u\to0$ both physical coordinates $A(t),B(u)$ stay bounded. Apply (6) separately to both traces with bounded opposite coordinates, using its upper bound with $\epsilon<\delta/8$ on the smaller term. When $u\to\infty$, apply (4) to the scattered field. Its vertical trace has bound (5) and the full incident term is $e^{\alpha A(t)+\beta S}$. If the horizontal term is smaller use the first bound of (6) and the kernel bound $C(1+R_*)^C e^{C\sqrt{R_*}}$ along the horizontal ray. If the horizontal term is larger use (11). In both cases all history errors of the form $e^{C(1+\ell)+C\sqrt{R_*}}$ are negligible. This proves comparability of the two moduli $|T|,|S|$ and strict growth of both terms for the selected field. In this range each expression in (12) has relative error $O(1/R_*)$ by (6), (11), the simple-pole charts and the scattered-field calculation.

We spell out the continuation step, since comparability at a sequence of points is insufficient by itself. Write the two terms as $b_1 e^{\beta T},b_2 e^{\gamma S}$, with $\gamma=\alpha$ or $\beta$ as appropriate. At one sufficiently far point $(T_*,S_*)$ choose a constant $C_0$ with

$$
      b_2 e^{\gamma C_0}=-b_1,\qquad
      S_*=(\beta/\gamma)T_*+C_0+O(1/R_*).
$$

Follow $T=T_*+x/\beta$, $x\ge0$, and a small open sector around this ray. On a small fixed tube about $S=(\beta/\gamma)T+C_0$ both real growth rates stay above a positive multiple of $R_*+x$, and both moduli stay comparable to it. Rotate the terminal rays continuously at the cutoff, adding bounded lengths to the prefixes. Thus on this tube the scalar equation divided by $b_1 e^{\beta T}$ is

$$
           1-e^{\gamma(S-(\beta/\gamma)T-C_0)}
                         +O(1/(R_*+x))=0 .
$$

Rouché's theorem in a fixed small disk in $S$ gives one simple root there, holomorphic in $T$ and passing through the chosen point. It follows that all four equations hold on this graph. Indeed the smooth scalar zero graph contains the original joint curve germ, and the other identities continue from it. In particular on a sector at infinity along fixed continuations,

$$
                     S=(\beta/\gamma)T+C_0+O(1/T).
 \tag{13}
$$

If $u\to0$, the other direction would have to give the same ratio $\beta/\alpha$. Otherwise choose a ray of this sector where the two real rates for that direction differ and choose the sign so the larger is positive. The estimates for (12) then exclude the zero. The ratios agree only for parallel or antiparallel directions. This rules out $u\to0$.

If $u\to\infty$, the slope is one. The leading identities for each direction give $e^{\beta C_0}=1$, choosing a growing sign on a smaller sector. The two independent real forms $\Re(\beta C_0)$ give $C_0=0$. We must still show $S=T$ exactly. Both parameters here are in the same simple-pole chart of $B$ near infinity. At $S=T$ the value of $G$ is zero on the matching diagonal lift by (2). On the chosen lifts it is $O(e^{C\sqrt{|T|}})$ for each fixed finite angular continuation. To see this compare the two pairs of traces in (4) by (5) on the terminal rays, and estimate each compact history separately. The physical first coordinate is bounded and the second is $O(|T|)$.

On any closed interval where some signed $\Re(\beta T)$ is at least a fixed positive multiple of $|T|$, the normalized scalar equation near $S=T$ is $1-e^{\beta(S-T)}+O(1/|T|)=0$ up to an overall sign. Its value at the center is exponentially small by the preceding paragraph. Its unique root in a fixed small disk has $|S-T|\le C e^{-c|T|}$ by a Cauchy estimate for the error and the nonzero leading derivative. The signed growth intervals from both directions cover all angles. On overlaps the new root equals the old one by local uniqueness since all four equations hold, and these identities then continue. As in [Section 6 of the two-disk proof](two-disks-against-arbitrary-competitors.md), use finitely many intervals to obtain one holomorphic difference on a sector wider than $\pi$ with uniform exponential decay. It must vanish, since on a translated closed half-plane within that sector a nonzero bounded holomorphic function has integrable negative boundary logarithm against harmonic measure by Jensen's inequality, whereas $e^{-c|T|}$ makes the integral diverge. Thus $S=T$ and $u=t$. The diagonal identity for the projections continues to the original arc, which would be on the rim. This was excluded. We have proved the first inequality of (10). The second follows by the same proof interchanging the coordinates and using the opposite end, or by (7) with a symmetric enlargement of $E$.

For the last inequality, if it fails along a sequence with excess divided by $E$ tending to infinity, then $t\to0$ and $R=|A(t)|$ dominates every power of $2+\ell$ and also the size $S$ of either pole coordinate of $u$ in the sense $S/R\to0$. Use $S=O(1)$ off the end charts. Choose $\Re(\alpha A(t))\ge\delta R$. The incident modulus is at least $e^{\delta R-C S}$. In (4) for the scattered field the horizontal trace has (5), the opposite trace is bounded by $e^{C(1+\ell)+C S}$ by (5)–(6) and the incident bound, and all kernels cost at most a polynomial times $e^{C\sqrt{RS}}$. This prevents cancellation and proves (10).

## 4. Equality in the growth bounds is impossible

Use $\|g\|_1=\langle |g|\rangle$ on a parameter circle, writing $o(M)$ as its radius tends to one. From the first two inequalities of (10), the means in Section 2 and (9), we get

$$
 \|2h_\infty(t)-h_*(u)\|_1+
 \|2h_0(u)-h_*(t)\|_1=o(M).
 \tag{14}
$$

Indeed each signed difference has bounded mean and its positive part has mean $o(M)$. On the end $t\to0$, the heights $h_\infty(t)$ and $h_*(t)$ are bounded. Thus (14) bounds the integrals of $h_*(u)$ and $h_0(u)$ on this part of the circle by $o(M)$. Off that end $h_0(t)$ is bounded. The last inequality of (10) and equality of the two means up to $O(1)$ therefore give

$$
                         \|h_0(t)-h_\infty(u)\|_1=o(M).
 \tag{15}
$$

Put $x=1/t$ and form the nowhere-zero holomorphic functions on the parameter disk

$$
                P_1=t^2(u-r)(u-s),\qquad
                P_2=\frac{(1-rx)(1-sx)}{u^2}.
 \tag{16}
$$

Both satisfy $\|\log|P_i|\|_1=o(M)$. Indeed $\log|z-j|=h_\infty(z)-h_j(z)+O(1)$ for each fixed finite $j$. Hence

$$
 \begin{aligned}
 \log|P_1|&=2h_\infty(t)-h_*(u)+2(h_\infty(u)-h_0(t))+O(1),\\
 \log|P_2|&=2h_0(u)-h_*(t)+2(h_0(t)-h_\infty(u))+O(1).
 \end{aligned}
$$

We now use the actual positions of the poles. We have $rs\ne0$, $r\ne s$ and $r+s=\bar p+1/p\ne0$. From (16),

$$
      u^2=V(x),\qquad
      (r+s)u=V(x)+rs-P_1 x^2,\qquad
      V(X)=\frac{(1-rX)(1-sX)}{P_2}.
$$

Consequently $x$ is a root of the polynomial in $X$

$$
          \big(V(X)+rs-P_1 X^2\big)^2-(r+s)^2 V(X).
 \tag{17}
$$

Its coefficients are holomorphic functions on the disk. It cannot be the zero polynomial, even pointwise, since $V$ has two simple zeros and a nonzero constant times $V$ cannot be a polynomial square. Every coefficient $b_j$ satisfies $\langle\log^+|b_j|\rangle=o(M)$ by (16). Take the highest coefficient $b_m$ not identically zero. Jensen's inequality, factoring out a possible zero at the origin, gives $\langle\log^+|1/b_m|\rangle=o(M)$ as well. The elementary polynomial root bound now yields

$$
         \langle\log^+ |x|\rangle
         \le O(1)+\sum_{j\le m}\langle\log^+ |b_j|\rangle
                      +\langle\log^+|1/b_m|\rangle=o(M).
$$

Isolated zeros of $b_m$ on a circle do not affect this inequality of integrals. But the left side is $\langle h_0(t)\rangle=M+O(1)$, a contradiction. We conclude that every physical common zero arc on a reached determination lies on $|t|=1$.

## 5. Comparison with the competitor

By Rellich uniqueness both total fields agree in the unbounded common exterior. If some point of $D'$ lies outside $D$, take an interior such point and follow a path to infinity in the connected exterior of $D$. The last exit from $D'$ gives an open patch of its wall free of $D$ and adjacent to the common exterior. Both true fields vanish there. The patch contains a regular analytic zero arc by the local nodal structure of a nontrivial real quadrature. In the physical parameter chart this would be a common zero arc with $|t|<1$, contradicting Section 4. Hence $D'\subseteq D$.

If the boundaries touch, the true fields are analytic through the rim. They agree with the competing fields on the local exterior side of $D'$ by continuation, so the nearby competitor wall is a common zero arc up to isolated singular points. Local regularity of the map and Section 4 put it on the rim by continuity. Thus contact is open and closed on the connected rim. The connected exterior of $D'$ forces inclusion of the entire solid.

Suppose instead that $D'$ is strictly inside $D$. In the parameter region $|t|>1$ remove infinity, $s$, and the finitely many zeros of $A'$. The remaining region is connected. A collar of the rim maps into the exterior of $D'$. Some point of the region maps into the interior of $D'$. Indeed choose a point of that interior avoiding the finitely many critical values and $f(0)$. All preimages under the rational map $f$ lie in $|z|<1$, since the closed exterior maps to the original closed fluid side. There is at least one preimage by surjectivity on the sphere, and its reciprocal is admissible. Join the collar to such a parameter point in the remaining region. The first contact with $D'$ occurs on a regular local chart. Continue the true fields along this real physical path on $u=1/\bar t$ up to the contact. They agree with the competitor on the reached local fluid side by analytic continuation from the collar, so they vanish on a patch of its wall there. This again contradicts Section 4, now in $|t|>1$. No injectivity assumption inside the rim is required. This finishes the proof.

## Checks and scope

The [exact checks](check_rational_degree_two.py) test the two logarithmic identities by their orders at the four punctures, the coefficient balance, polynomial elimination, and the ordered-integral bound on polynomial examples. The estimates and continuation arguments are analytic.

The equality in (14) uses exactly two additional simple punctures each costing half of a height. For maps with more poles this argument only gives an inequality. A pole of $f$ at zero also changes the estimates because the two coordinate maps can blow up at the same point. Finally, opposite waves do not give the two distinct ratios used in Section 3.

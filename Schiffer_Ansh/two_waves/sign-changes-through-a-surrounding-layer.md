# Alternating signs through a surrounding layer

Work in the plane at $k=1$. Lengths for other wavenumbers are measured in units of $1/k$. Put
$$
      L(s)=\frac{\pi}{2\sqrt{1+1/(4s^2)}}\qquad(s>0).
$$

**Theorem.** In the setting of [Theorem 2 on three real fields](three-rows-at-the-transition.md), suppose two distinct plane waves give exact agreement for every $n$. The incident directions can vary and can be opposite. Write $c=b^2/a$ for the radius determined by the limiting annulus. Then for **every** $t<c+L(c)$,
$$
    \liminf_n\operatorname{cap}_{H^1(\mathbb R^2)}
                 (C_n\cap\{|x|\ge t\})>0 .                         \tag{1}
$$
In particular there is no such sequence with all material in the disk of radius $36$. We have $c=34.47097\ldots$ and $c+L(c)=36.04160\ldots$.

Here the two configurations are $K_n\cup C_n$ and $W_n\cup C_n$ with connected exteriors, $C^2$ boundaries and a fixed enclosing ball. The central solids are given by radial graphs converging in $C^2$ to the circles of the [crossing of orders 1 and 20](two-prescribed-annulus.md), of radii $a,b$, respectively. The common material $C_n$ is disjoint from $W_n$. It may approach the outer wall. We assume
$$
    \int_0^1\limsup_n\sup_y\operatorname{cap}_{H^1(\mathbb R^2)}
                (C_n\cap\overline B_\rho(y))\,\frac{d\rho}{\rho}<\infty .
                                                                    \tag{2}
$$
Agreement means equality of the full complex far fields between the two obstacles for each wave.

## 1. A sign count with no hypotheses on the angular modes

Let $0<s<R$, with $R-s\le L(s)$, and let $m=\lfloor 2R/\pi\rfloor\ge 2$, with $2R/\pi$ nonintegral. In the closed annulus take a continuous real $H^1$ function $u$ satisfying, weakly in the open annulus,
$$
                        (\Delta+1)u=u\gamma ,
$$
where $\gamma$ is a finite nonnegative measure. Assume $\gamma=0$ in an outer collar and $u$ is smooth there up to $r=R$. We also allow finitely many smooth closed holes strictly inside the annulus with zero Dirichlet data, extending $u$ by zero. For the case with holes below we only need $\gamma=0$.

**Lemma.** Suppose the value and radial derivative at $r=R$ are those of
$$
                          P(x)=\sin(R+\epsilon-x_1)
$$
for any sufficiently small fixed $\epsilon>0$. Then there are at least $2m-2$ points on $r=s$, in circular order, with nonzero values alternating in sign, including across the end of the list. This remains true for sufficiently small errors in $C^1$ for the outer value and $C^0$ for its radial derivative. The error tolerance may depend on $R,\epsilon$.

**Proof.** First consider a component $G$ of $\{u\ne0\}$ in the open annulus. A nonzero outer boundary point belongs to one such component by approach from inside, and an entire open arc of nonzero values belongs to the same component by connectedness. Use this convention on both circles. Suppose $G$ reaches no nonzero point on $r=s$. Write $w=u$ on $G$ and zero elsewhere, taking continuous traces. Then
$$
     \int_{s<r<R} (|\nabla w|^2-w^2)\,dx +\int w^2\,d\gamma
             =\int_{r=R} w\partial_r u\,dS .                        \tag{3}
$$
Indeed $w$ is continuous with zero inner trace and belongs to $H^1$ with gradient $\mathbf1_G\nabla u$. To see this, truncate its magnitude from below by using $(|u|-\eta)_+$ with the sign of $G$ on $G$ and zero off it. These functions vanish near the interior boundary of $G$ and converge in $H^1$ and uniformly as $\eta\downarrow0$. For each truncation first cut off in the smooth outer collar. The remaining test away from the outer circle is supported away from the inner boundary and holes. Mollification approximates it uniformly and in $H^1$, sufficient also for the measure. Integration by parts in the collar gives (3) on passing to the limit.

For almost every angle put $v(r)=\sqrt r\,w(r)$. Then
$$
 \int_s^R r(|w_r|^2-w^2)\,dr
   =\int_s^R\left(|v'|^2-\left(1+\frac{1}{4r^2}\right)v^2\right)dr
       -\frac12 w(R)^2\ \ge -\frac12 w(R)^2 .
$$
Indeed $v(s)=0$ and even reflection at $R$ gives the Dirichlet inequality on an interval of length $2(R-s)$. The angular energy and measure term in (3) are nonnegative. Consequently the outer arcs assigned to $G$ must have nonnegative **sum** of
$$
              I(J)=\int_J u\partial_r u\,dS+\frac12\int_J u^2\,d\theta .
                                                                    \tag{4}
$$

We now compute (4) from the data. Start at $\epsilon=0$ and consider the arcs in either semicircle with
$$
                  R-j\pi<x_1<R-(j-1)\pi,\qquad 1\le j\le m .
$$
With $x=x_1$ increasing from the left endpoint to the right endpoint of this interval,
$$
 \int_J P\partial_r P\,dS
    =\int P P_x\,\frac{x}{\sqrt{R^2-x^2}}\,dx
    =-\frac12\int P^2\,\frac{R^2}{(R^2-x^2)^{3/2}}\,dx
    <-\frac12\int_J P^2\,d\theta .
$$
The boundary term vanishes even at $x=R$ since $P=O(R-x)$ there. The last inequality is strict since $R^2/(R^2-x^2)>1$ except at $x=0$.

For $\epsilon>0$ sufficiently small there are exactly $2m$ simple zeros on the circle, at $x_1=R+\epsilon-j\pi$, $1\le j\le m$, on either side of the axis. There are $2m$ alternating arcs. The two arcs formerly adjacent to the right tangency now form one arc whose integral tends to the sum of the two old integrals by continuity in the angular variable. Thus $I(J)<0$ on every arc except possibly the one containing $(-R,0)$, which we call the left arc. The same conclusions persist under the stated small errors since the zeros are simple and all the inequalities used are strict.

Every arc of sign opposite to the left arc must therefore reach a nonzero inner point. Indeed its component cannot include the left arc and (4) would fail if the component did not reach the inner circle. Any other arc besides the left arc must reach the inner circle too. Otherwise its component would have to include the left arc. Join a point of each by a simple path in that component, with only its endpoints on the outer circle. This path splits the disk into two sides and the closed inner disk lies on just one side. Each of the two intervening parts of the outer circle contains an arc of opposite sign. The one on the side away from the inner circle cannot reach the inner circle without crossing the path, a contradiction.

Omit the left arc and one immediate neighbor. The $2m-2$ remaining arcs alternate cyclically. Their components are distinct. For two of the same sign a path joining them in one component would again separate an intervening opposite arc from the inner circle. Choose paths from these arcs to nonzero inner points in their respective components. They are disjoint, so their endpoints have the same circular order on the two circles. For instance cut the annulus along one simple joining path and use planar separation for the other paths in the resulting disk. This proves the lemma.

## 2. The radius bound

If (1) fails, pass to a subsequence with vanishing capacity in (1). By [Theorem 2](three-rows-at-the-transition.md) both far fields tend uniformly to zero. Take the first complex total field for $K_n\cup C_n$ and pass to a limiting incident direction $d$ and a limiting field $U$ on $|x|>a$. By [the capacity argument, Sections 1–3](vanishing-local-capacity-near-the-crossing.md) this field is continuous and locally in $H^1$ and satisfies $(\Delta+1)U=U\gamma$ with a finite nonnegative measure. In that proof $\gamma=\mu/w$ with $w$ bounded below by a positive constant and $\mu$ a weak limit of equilibrium measures $\mu_n$ supported on $C_n$. Inequality (4) there bounds $\mu_n(\{|x|\ge t\})$ by the capacity in (1). Hence $\gamma=0$ in $|x|>t$. In the far exterior $U=e^{id\cdot x}$ by the zero far field and Rellich's lemma. The equality continues throughout $|x|>\max(a,t)$.

On the other hand, in $a<r<b$ the limiting field belongs to the complex span of the circular Dirichlet eigenfunctions of orders 1 and 20. This follows from the two zero traces and convergence in the gap, as in [the gap calculation](local-field-growth-at-the-nearest-component.md). Continue this finite sum by its radial Bessel formulas. It still equals $U$ up to and including $r=c$. In fact in a Hausdorff limit of $C_n$ the first hit along every ray except finitely many is at $c$ by [the outer wall result](common-material-up-to-the-outer-wall.md). Every compact segment from inside the gap to a point before $c$ on such a ray has a free neighborhood. Ordinary continuation gives equality there, then continuity gives it on the omitted rays and on the circle. This step does not assume that the limiting measure gives zero mass to the exceptional rays.

Choose
$$
                \max(t,11\pi)<R<c+L(c)<23\pi/2 .
$$
Here $11\pi>c$, so the lemma applies with $s=c$ and $m=22$. Rotate so that $d=(1,0)$ and set
$$
                  u=\Im\big(e^{i(R+\epsilon)}\overline U\big).
$$
This is a real combination of the two parts of the first wave and requires no new illumination. Its outer data are exactly those of $P$. The lemma gives at least 42 alternating signs on $r=c$. But $u$ there is a real trigonometric polynomial of degree at most 20. If nonzero it has at most 40 zeros counted with multiplicity, by multiplication by $e^{20i\theta}$ and the ordinary polynomial bound. If identically zero it has no strict signs. This contradiction proves (1).

## 3. A version for actual holes without (2)

**Proposition.** Keep the central graphs and the other geometric assumptions but drop (2). Assume that for some $s_0>b$ and $R_0<s_0+L(s_0)$ all $C_n$ lie in $s_0\le r\le R_0$. Even for a **single** incident direction, possibly varying, if the two far fields agree for every $n$ and
$$
                         11\pi<s_0+L(s_0),
$$
then the common far field has supremum norm bounded away from zero along the sequence. In particular this applies to $s_0=34.46$, $R_0=36$. It also applies if $\liminf_n\inf_{x\in C_n}|x|\ge c$ and $\limsup_n\sup_{x\in C_n}|x|<c+L(c)$ by taking $s_0<c$ sufficiently close to $c$.

**Proof.** Otherwise extract a subsequence with limiting direction $d$ and far fields tending uniformly to zero. The complex total fields $U_n$ for the smaller obstacle converge smoothly on compact subsets of $r>R_0$ to $e^{id\cdot x}$ after extraction. In detail the [exterior estimate](unrestricted-planar-enclosure.md) and interior estimates give convergence after extraction far away. The outgoing representation on a fixed large circle and Rellich's lemma identify the limit there. The [fluid disk estimate](planar-doubling-along-fluid-paths.md), Sections 1 and 4, propagates local bounds inward to every compact subset of $r>R_0$ for each real part and imaginary part separately, since both have nonzero limits far away. Then use interior estimates and continuation. All these arguments are sequential and allow $d_n\to d$.

Choose $R$ strictly between $\max(R_0,s_0,11\pi)$ and $s_0+L(s_0)$, avoiding multiples of $\pi/2$. Take $s$ just below $s_0$, above $b$, so that $R-s<L(s)$ and neither of the two radial factors of the circular Dirichlet modes vanishes at $s$. These factors are nontrivial analytic functions for positive radii, so this is possible. Rotate as before and put
$$
                 u_n=\Im\big(e^{i(R+\epsilon)}\overline{U_n}\big).
$$
For fixed small $\epsilon>0$ the lemma with holes gives at least 42 cyclic sign changes at $s$ for all large $n$.

Divide $u_n$ by its positive $L^2$ norm in the gap. The norm is nonzero by continuation from the gap to infinity. The normalized fields have zero traces on both moving edges by agreement, Rellich's lemma and continuation in the connected exterior of the larger obstacle. The equalities of their gradient and function norms in the gap give compactness there. More explicitly extend the gap restrictions by zero and use boundedness in $H^1$ of a fixed disk, strong $L^2$ compactness, and the convergence of the graphs. The limit has norm one, vanishes outside the closed limiting gap, and solves the equation inside. Hence it is a nonzero real linear combination of the four circular modes. Interior estimates give smooth convergence on compact gap subsets. On $a<r<s_0$ the same convergence follows by the sequential fluid disk estimate applied now from inside the gap. Its doubling inequality is unchanged by normalization and was applicable before normalization because the real fields tend to the nonzero $P$ far away. On this larger open annulus the limit is again fixed by continuation.

At $r=s$ the limit is a nonzero trigonometric polynomial of degree at most 20 by the choice of $s$. Around each zero of order $l$ choose a disjoint interval on which the derivative of order $l$ stays away from zero. Smooth convergence and Rolle's theorem bound the number of distinct zeros of the normalized traces there by $l$ for all large $n$. On the compact remainder there are no zeros. Thus the total is eventually at most 40, a contradiction.

For two distinct incidences in this band we can therefore apply the [three-field forced circle theorem](three-real-fields-near-the-crossing.md) even if the directions approach opposites. In particular a uniform analytic arc of the inner wall, or any fixed open disk meeting $r=c$ that stays free of common material, rules out a sequence of matches without (2).

**What worked.** One real combination of a plane wave has strictly negative integrals (4) on all but one of its alternating arcs. The one-dimensional inequality forces the signs through a layer even when its interior is highly perforated. The phase perturbation gives simple outer zeros and makes the proof stable for actual scattered fields.

**What remains.** A thicker layer need not satisfy the radial inequality. In the version without (2), ruling out small scattering alone does not rule out a pair with nonzero scattering and common material covering the critical circle in the limit. The argument uses the circular limit for the bound of 40 on the inner count.

[Checks](check_layer_signs.py) certify the numerical inequalities at the crossing and check the arc counts and signs used in the separation argument.

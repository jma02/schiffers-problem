# Paired continuation with very slow convergence at the outer circle

Compare planar sound-soft obstacles $A\cup K$ and $A\cup W$, where $K,W$ are Jordan domains with $\overline K\subset W$ and the common components $A$ are separated from $\overline W$ and lie outside it. Allow $A$ empty. Both obstacles have $C^2$ walls and connected exterior. Let $F$ map $a<|t|<1$ conformally onto $W\setminus\overline K$, with $|t|=a$ going to $\partial K$. Assume $F$ is holomorphic and one-to-one on a neighborhood of the closed annulus and continues holomorphically to $\rho<|t|<1/\rho$, where $0<\rho<a$. No injectivity farther out or growth bound at the inner circle is assumed.

Set
$$
 B=-\log\rho,\qquad X(w)=F(e^w),\qquad h=B-\Re w,\qquad
 \beta(s)=\sup_{0<h<e^{-s}} h|X'(w)|.
$$
Use $s$ large enough that this collar lies inside the strip of definition.

**Theorem.** Suppose
$$
                   \int_{s_0}^{\infty}\beta(s)\,ds<\infty.       \tag{1}
$$
If the full complex far fields agree at one prescribed plane wave with wavenumber $k>0$, then there is a nonempty open interval $I$ such that $F$ continues holomorphically through both arcs
$$
           \rho e^{i\theta}\quad\text{and}\quad
           \rho^{-1}e^{i\theta},\qquad \theta\in I.
$$
Consequently a natural boundary on either circle rules out agreement at any two prescribed directions, already for either wave.

For example, writing $s=\log(1/h)$, one can have $h|X'|\le C/(s(\log s)^{1+\alpha})$ for any $\alpha>0$. The error in the boundary values can then be of order $(\log s)^{-\alpha}$. We give an example with $\alpha=1$ that falls outside the [short detour theorem](simultaneous-edges-by-short-detours.md). The point of (1) is to control how much the coordinate changes on each scale. The proof below does not require comparing areas reached at different scales.

## 1. Reduction to a path problem

Increase $s_0$ so that $\beta(s_0)$ is finite and $s_0>1$. Condition (1) gives a continuous extension of $X$ to the edge. Indeed the variation remaining on each normal segment from depth $h$ is at most $\int_{\log(1/h)}^\infty\beta(s)\,ds$, uniformly in angle. Thus the continuous functions at positive depths converge uniformly. We can use the supremum in $\beta$ also at the endpoint depth, by continuity inside the strip.

Write $Y(w)=\overline{X(-\bar w)}$ and $Z(w)=X(w+2\log a)$. Assume agreement and failure of paired continuation. By [Sections 1–2 of the edge proof](simultaneous-edges-without-an-inner-bound.md), as summarized in [Section 1 of the short detour proof](simultaneous-edges-by-short-detours.md), we may work on an edge interval on which $X$ and $Z$ lie in disjoint disks, $X$ is accessible from the physical exterior and $Z$ is regular. No rectifiable approach from the strip to this open interval can have finite variation in $Y$. These inputs use only continuity of $X$ at the edge.

Choose the two nearby points on that interval with four distinct endpoint values as in the short detour proof. At each, fix a finite rooted tree of steps, each with prescribed complex velocity $v$ and duration one. We will obtain the following at arbitrarily large **common** scales $M$, with $y=Y/M$.

* Each tree has one starting point accessible by bounded parameter length and $o(M)$ variation in $Y$ from a fixed interior point.
* For each step there is an absolutely continuous path $\gamma$ from the corresponding vertex, with its endpoint serving all children, such that
$$
 \int_0^1\left(|(y\circ\gamma)'-v|+|\gamma'|+|(X\circ\gamma)'|\right)\,dt=o(1).
 \tag{2}
$$
* The entire tree tends to the chosen edge point.

These are precisely the paths needed in [Section 5 of the short detour proof](simultaneous-edges-by-short-detours.md), using its estimate with the two actual moving zeros. That section gives the contradiction from the mixed Helmholtz equation. In particular the analytic argument there uses the small variation in (2), without any rate for the convergence of $X$ on approach to the edge.

## 2. The starting area and the cost of a step

Work in one patch first. Choose a base point on the normal at depth $d_0$ so small that an open half-disk of radius $5d_0$ about the chosen boundary point is available within the patch and $5d_0<e^{-s_0}$. Fix $C_0>1$, let $M=C_0T$ and use the conformal length and area
$$
                 g|dw|,\qquad g^2=1+|y'|^2,\qquad d\mu=g^2\,dA .
$$
Let $m$ be the maximum number of steps on a branch and $V_0$ the maximum speed. Put $\delta=d_0/(2(m+2))$. Let $U_j$, $0\le j\le m+1$, consist of points reachable from the base with parameter length and $Y$ variation strictly below the respective bounds
$$
                2d_0+j\delta,\qquad T+j M(V_0+1).
$$
Each $U_j$ is open and has compact closure in the patch for fixed $T$. The length bound excludes all sides except the open edge. For a sequence approaching that edge, parametrize by arclength and pass to a uniformly converging subsequence, extending shorter paths constantly. Up to first edge contact the limit still has bounded variation in $Y$, by testing finite partitions. If needed, approximate on successive compact pieces by polygonal lines with summable extra variation and lengths, as in [Section 2 of the short detour proof](simultaneous-edges-by-short-detours.md). This contradicts the edge property.

We have $\mu(U_0)\to\infty$. First displace the base parallel to the edge by at most $d_0/4$, then go along the normal toward the edge until the normal segment has $Y$ variation $T/2$. This must occur, and the whole segment lies in $U_0$ for large $T$. In the last strip of any fixed width $r<d_0$, the segment contributes at least $(T/2-C_r)^2/r$ to the integral of $|Y'|^2$ for large $T$, by Cauchy–Schwarz and the uniform interior bound $C_r$ on the earlier variation. Integrate in the parallel displacement, divide by $M^2$ and then let $r\downarrow0$.

For a step of velocity $v$ set $c=1/16$ and define
$$
 \mathcal A_v(\gamma)=\int_0^1
 \left(\frac{|(y\circ\gamma)'-v|^2+|\gamma'|^2}{4}
             +c\frac{|X'(\gamma)|^2}{g(\gamma)^2}\right)\,dt.    \tag{3}
$$
Fix $\tau>0$ with $2\sqrt\tau<\min(1,\delta)$. For cost below $\tau$, even on a partial step,
$$
 \begin{aligned}
 \|(y\circ\gamma)'-v\|_2,\ \|\gamma'\|_2&\le 2\sqrt\tau,\\
 \|g(\gamma)|\gamma'|\|_2&\le |v|+2\sqrt\tau,\\
 \int |(X\circ\gamma)'|\,dt&\le (|v|+2\sqrt\tau)\sqrt{\tau/c}.
 \end{aligned}                                                    \tag{4}
$$
The middle bound uses conformality and the triangle inequality for the pair of velocities. The last uses Cauchy–Schwarz. In particular a step from $U_j$ stays in $U_{j+1}$.

We prove the following estimate with $C_\tau$ independent of $T$ and $S$, allowing dependence on the patch, velocities and (1). For $j<m$, let $S\subset U_j$ be compact and $B_0\subset U_{j+1}$ measurable. Suppose every step of velocity $v$ from $S$ having cost $<\tau$ ends in $B_0$. Then
$$
                         \mu(B_0)\ge\mu(S)-C_\tau .                \tag{5}
$$

## 3. A weight that vanishes at finite cost

Extend $\beta$ by its value at $s_0$ for smaller arguments. We need a positive nonincreasing integrable function $\eta$ on $[0,\infty)$ satisfying
$$
      \eta(u)\ge \max\{\beta(u/4),(1+u/2)^{-2}\},
                \qquad |\eta'(u)|\le\eta(u)\quad\text{a.e.}
$$
Take
$$
     \eta(u)=(1+u/2)^{-2}+\int_{-\infty}^u e^{t-u}\beta(t/4)\,dt .
$$
Monotonicity gives the lower bound and the derivative estimate, and integration in the other order gives integrability by (1). This function is locally absolutely continuous.

Choose $D>0$ so large that, writing $r(\lambda)=\eta(D+\lambda)$,
$$
               H_D=\int_0^\infty r(\lambda)\,d\lambda<\tau .
$$
For a cost $0\le q<H_D$ define $\lambda$ by $q=\int_0^\lambda r(t)\,dt$ and put $\Phi(q)=e^{-\lambda}$. Put $\Phi(q)=0$ for $q\ge H_D$. Thus $\Phi(0)=1$ and $\Phi'=-\Phi/r$ on the positive part, with derivative tending to zero at the cutoff by the polynomial lower bound on $r$. Also define $G(q)=\sqrt{r(\lambda)\Phi(q)}$ there and zero beyond. Then $G$ is Lipschitz and
$$
             |G'(q)|\le \sqrt{\Phi/r},                            \tag{6}
$$
since the derivative where it exists is $(r'/r-1)\sqrt{\Phi/r}/2$. Ratios involving zero weights below are taken to be zero off the positive part.

Write velocities as vectors in $\mathbb R^2$. With $D y$ the real differential, set
$$
             b=\frac{(D y)^t v}{g^2},\qquad
             P=\frac{|v|^2/4+c|X'|^2}{g^2}.
$$
The integrand of (3) at velocity $z$ equals $g^2|z-b|^2/4+P$ by conformality. Also $\operatorname{div}(g^2b)=0$ since both components of $y$ are harmonic.

Take an open neighborhood $S^+$ of $S$ with closure in $U_j$, and a smooth initial cost $0\le q_0\le H_D$ zero on $S$ and equal to $H_D$ off $S^+$. For $0\le t\le1$ put
$$
 q(t,w)=\inf_{\gamma(t)=w}
  \left(q_0(\gamma(0))+\int_0^t
            \left(\frac{g^2|\gamma'-b|^2}{4}+P\right)ds\right),
             \qquad f(t,w)=\Phi(q(t,w)).                          \tag{7}
$$
At each fixed $T$ extend the coefficients smoothly from a neighborhood of $\overline U_{m+1}$ to a large coordinate torus, keeping $g>0$ and $P\ge0$ by cutting off to constants. The continuation of these coefficients does not affect the positive part of $f$. Paths with total cost below $H_D$ start in $S^+$ and stay in $U_{j+1}$ by (4) up to any potential exit, so they cannot reach the changed coefficients. Thus $f$ is supported on a compact subset of the open patch.

Here are details of the differential inequality needed from (7). At fixed scale the value $q$ is Lipschitz. Constant paths bound its value and near-minimizers then have bounded integrated squared speed. Translating a path on the torus by a distance $d$ changes the initial plus integrated cost by at most $C d$ on this family, giving the spatial bound. Staying fixed for an extra time $u$ costs $O(u)$. Conversely a last segment of duration $u$ and displacement $d$ costs at least $c_1d^2/u-C_1u$. Subtract the spatial bound $C d$ and minimize in $d$ for the reverse time estimate. These Lipschitz constants need not be uniform in $T$.

At differentiability points append a short step of arbitrary velocity $z$ to get $q_t+z\cdot\nabla q\le g^2|z-b|^2/4+P$. Minimizing after moving $(z-b)\cdot\nabla q$ to the right gives
$$
      q_t+b\cdot\nabla q\le P-|\nabla q|^2/g^2.
$$
Multiply by the nonpositive $\Phi'(q)$, integrate against $d\mu$ and use the divergence identity on the support of $f$. For almost every $t$ we obtain
$$
 \frac{d}{dt}\int f\,d\mu\ge
 \mathcal I-\int \frac{f}{r}\bigl(|v|^2/4+c|X'|^2\bigr)\,dA,
 \qquad \mathcal I=\int\frac{f}{r}|\nabla q|^2\,dA.               \tag{8}
$$
In particular all integrals on the right use ordinary plane area.

On the positive part of $f$ split the patch according to $s=\log(1/h)$.

* Where $4s\ge D+\lambda$, we have $h|X'|\le\beta((D+\lambda)/4)\le r(\lambda)$. The contribution of $(f/r)|X'|^2$ here is bounded by
$$
       \int \frac{G(q)^2}{h^2}\,dA
          \le 4\int|\nabla G(q)|^2\,dA\le 4\mathcal I .          \tag{9}
$$
  For the first inequality extend by zero to the half-plane and integrate by parts in $h$, using $(1/h)'=-1/h^2$ and Cauchy–Schwarz. The compact support justifies this step. The second uses (6).
* Where $4s<D+\lambda$, we have $f/r\le C_D e^{-\lambda/2}\le C'_D h^2$ by the polynomial lower bound on $r$. Here $h|X'|\le\beta(s_0)$, so the integral over this part is bounded independently of $T$.

The term with $|v|^2$ is also bounded independently of $T$ since $f/r\le C_D$ and the patch has finite ordinary area. As $4c<1$, (8) gives
$$
                    \int f(1,w)\,d\mu\ge\mu(S)-C_\tau.
$$
Shrink $S^+$ to $S$ at fixed $T$. At each $w\notin B_0$, the upper limit of $f(1,w)$ must be zero. Otherwise there are paths ending there with cost bounded strictly below $H_D$ starting in shrinking neighborhoods of $S$. A subsequence converges uniformly with weakly converging square-integrable velocities, by the fixed-scale energy bound. The cost is lower semicontinuous by the completed square and uniform convergence of the coefficients along the paths. The limit stays in the unchanged region, starts in $S$ and has cost $<\tau$, contrary to the assumption on $B_0$. Since $0\le f\le 1$ and $\mu(\overline U_{j+1})$ is finite at this scale, this proves (5). There is no need to estimate this last area as a function of $T$.

## 4. Simultaneous choice of paths

At a vertex of depth $j$ consider the points of $U_j$ from which the remaining tree cannot be followed with each cost $<\tau$. Success is open by translating a successful finite collection slightly within the patch. The bad sets are therefore measurable. At a leaf the bad set is empty. For any child, apply (5) with $B_0$ its bad set and $S$ any compact subset of the parent starts from which no allowed step reaches success at that child. By inner regularity the measure of these starts is at most the child's bad measure plus $C_\tau$. Taking the union over children and inducting back to the root gives a bound by $C_\tau$ times the number of edges of the tree. A successful start exists in $U_0$ for **every sufficiently large** $T$, since $\mu(U_0)\to\infty$.

For both patches shrink $d_0$ to zero, let $C_0\to\infty$ and $\tau\to0$ subject to (4), and at each stage choose the same $T$ large enough for both trees. Choose it also so large that the finite $Y$ variations on the normal approaches to these bases from fixed interior points are $o(M)$. From each base to its chosen start the variation is below $T=M/C_0$. The lengths stay bounded, the trees remain within $5d_0$ of their edge points and (4) gives (2). This proves the theorem by the reduction in Section 1.

## 5. An example outside the earlier modulus bound

Take $a=1/2$, $\rho=1/4$, $n_j=2^{2^j}$, and set
$$
 F(t)=t+\gamma\left(
       \sum_{j\ge1}e^{\sqrt{n_j}}(\rho/t)^{n_j}
       +\sum_{m\ge2}\frac{(\rho t)^{2^m}}{m(\log m)^2}\right).
$$
The series converge locally uniformly on the larger open annulus. On $0.49\le|t|\le1.01$, the divided differences of the expression in parentheses are uniformly bounded, by factoring the differences of powers of $t$ and of $1/t$. Thus all sufficiently small $\gamma>0$ give injectivity and regularity on a neighborhood of the physical annulus. The images of its two rims bound strictly nested domains, by smallness in $C^1$ there. Both limiting circles are natural boundaries. At each dyadic fraction of a turn all sufficiently high powers on the relevant side have phase one, and the radial derivatives diverge in magnitude with one sign. The other terms are regular there. Such angles are dense.

At the outer edge write $u=\rho e^w$, so $|u|=e^{-h}$. Let $N=\lfloor\log_2(1/h)\rfloor$. For the positive series the bound on $h|X'|$ is given up to a constant by
$$
          \sum_{m\ge2}\frac{h\,2^m e^{-h2^m}}{m(\log m)^2}
                   \le \frac{C}{N(\log N)^2}.                    \tag{10}
$$
Indeed $m<N/2$ contributes $O(2^{-N/2})$, and for the rest use the coefficient bound $C/(N(\log N)^2)$ and sum $2^{m-N}\exp(-2^{m-N-1})$. The regular remainder contributes $O(h)$. The bound is decreasing in $N$ for large $N$, so (1) follows.

For $u$ going from $1$ to $\exp(-2^{-N})$ along the radius, the decrease from $m\ge N$ alone is at least
$$
          \gamma(1-e^{-1})\sum_{m\ge N}\frac{1}{m(\log m)^2}
                   \ge \frac{\gamma(1-e^{-1})}{\log N}.
$$
The other positive powers have the same sign and the regular remainder changes by $O(2^{-N})$. By continuity the same lower bound up to a constant holds for the modulus taken from inside the circle. Thus the $o(1/\log(1/h))$ bound of the short detour theorem fails. Also the integral of $|F'|^2$ over an outer collar is infinite by orthogonality, since the sum of $2^m/(m^2(\log m)^4)$ diverges.

The [finite checks](check_weighted_paths.py) test the completed square, the weight identities, the one-dimensional inequality and the example. The analytic proof uses (1) to make the weight vanish at a cost smaller than any prescribed $\tau$. Mere continuity does not supply the integrable majorant used in that step. Paired continuation through some arcs also leaves possible obstructions at other angles. This is a restriction on a particular geometry, and the general two-wave implication is unresolved by this argument.

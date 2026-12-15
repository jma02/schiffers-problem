# Paired continuation using selected scales of the gap map

Let $\overline K\subset W$ be strictly nested bounded planar Jordan domains. Compare the sound-soft obstacles $A\cup K$ and $A\cup W$, with $C^2$ boundaries and connected exteriors. Common material $A$ outside $\overline W$ may be empty and otherwise has positive separation. Let $F$ be a conformal map from $a<|t|<1$ onto $W\setminus\overline K$, with the inner circle mapped to $\partial K$, holomorphic and one-to-one on a neighborhood of the closed physical annulus.

Suppose $F$ is holomorphic on $\rho<|t|<1/\rho$ for some $0<\rho<a$. Near the **outer** circle assume $F$ extends continuously up to the circle. No growth condition is imposed at the inner circle. Write
$$
 B=-\log\rho,\qquad X(w)=F(e^w),\qquad h=B-\Re w,\qquad
 \beta(s)=\sup_{0<h<e^{-s}}h|X'(w)|.
$$
Use a fixed small closed outer collar in strip coordinates for the modulus
$$
 \omega(r)=\sup_{|w-v|\le r}|X(w)-X(v)|.
$$
It tends to zero by continuity and periodicity. The interior Cauchy estimate gives $\beta(s)\to0$.

**Theorem.** Fix $s_0$ large enough for the collar. Suppose
$$
        \liminf_{R\to\infty}
        \frac{1+\int_{s_0}^{R}\beta(s)\,ds}
             {\log(1/\omega(e^{-R}))}=0 .                         \tag{1}
$$
If the full complex far fields agree for a single prescribed incident plane wave at $k>0$, then for some nonempty open angle interval $I$, $F$ extends holomorphically through **both** arcs
$$
               \rho e^{i\theta},\qquad \rho^{-1}e^{i\theta},
                                \qquad \theta\in I .
$$
Consequently, if either circle is a natural boundary, each of any two prescribed directions distinguishes these obstacles, including opposite directions.

For instance it suffices to have $\beta(s)=o(1/s)$ and $\omega(e^{-s})=O(s^{-\alpha})$ for any $\alpha>0$. Indeed the numerator is then $o(\log R)$ and the denominator is at least $\alpha\log R-O(1)$. Condition (1) includes the [integrable derivative criterion](simultaneous-edges-by-weighted-paths.md) but allows its integral to diverge. Section 5 gives an example that also violates the [short detour modulus bound](simultaneous-edges-by-short-detours.md).

## 1. Reduction to constructing paths

Suppose agreement holds without paired continuation. We use the reduction in [Sections 1 and 5 of the short detour proof](simultaneous-edges-by-short-detours.md). Write $Y(w)=\overline{X(-\bar w)}$ and $Z(w)=X(w+2\log a)$. The two zero walls give two zeros of the continued field at the common second coordinate $Y(w)$, with first coordinates $X(w)$ and $Z(w)$. Here $Z$ is regular across the edge. On an open edge interval one has access to the physical exterior in the first coordinate at $X$, with $X$ and $Z$ separated and $Z'\ne0$. No rectifiable approach to this interval can have finite variation of $Y$. These conclusions use just continuity of $X$ as explained in [the proof with unrestricted inner growth](simultaneous-edges-without-an-inner-bound.md).

For two selected points in this interval take small patches at the two points. In each patch a fixed finite rooted tree prescribes steps of constant complex velocity $v$, each for unit time. By the reduction it suffices to construct paths at arbitrarily large **common** scales $M$ satisfying the following conditions as the patches shrink. Put $y=Y/M$.

* Each start has an approach of bounded parameter length with variation $o(M)$ in $Y$.
* Each step has an absolutely continuous path $\gamma$ from its assigned vertex, sharing its end with the next starts, such that
$$
          \int_0^1\left(|(y\circ\gamma)'-v|+|\gamma'|\right)\,dt=o(1).
                                                                    \tag{2}
$$
* On each tree either the total variation of $X$ is $o(1)$ or $X$ stays within $o(M^{-1/2})$ of its value at the start. The choices for the two trees can differ.

The last alternative allows the exponential estimates for the Helmholtz equation to use a fixed center instead of a moving one. We will use it when the available area is large, and control variation when this area is smaller.

Fix the patches for now. In each use a base at depth $d_0$ with the half-neighborhood of radius $5d_0$ at the chosen edge point available. Let $E_T(r)$ consist of points reachable from this base by paths of parameter length less than $r$ and $Y$ variation less than $T$. For $2d_0\le r\le4d_0$ put
$$
             L_T(r)=\log\left(T^{-2}\int_{E_T(r)}|Y'|^2\,dA\right).
$$
For finite $T$ the sets are relatively compact in the open patch. Otherwise bounded-length paths would have a uniformly convergent subsequence up to first edge contact, giving finite variation of $Y$ by finite partitions. Also $L_T(2d_0)\to\infty$. Indeed use a short displacement parallel to the edge followed by a normal approach until $Y$ variation $T/2$. In the last strip of any fixed small width $h_0$ the squared derivative has line integral at least $(T/2-C_{h_0})^2/h_0$ by Cauchy–Schwarz. Integrate in the displacement and let $h_0$ decrease. These are the reachable sets of Section 2 of the short detour proof.

Fix a large $C_0>1$, use $M=C_0T$ and let $m,V$ bound the tree depths and speeds in both patches. Fix a multiplier $K_0>3+C_0(m(V+1)+V+5)$. All constants in the scale arguments may depend on these choices.

## 2. A cost estimate between two area levels

Extend $\beta$ constantly to smaller positive arguments. Choose a positive nonincreasing function $\eta$ on $[0,\infty)$ with
$$
 \eta(u)\ge\max\{\beta(u/4),(1+u/2)^{-2}\},\qquad
 |\eta'|\le\eta,\qquad \eta(u)\longrightarrow0 .
$$
One choice is the polynomial term plus $\int_{-\infty}^u e^{t-u}\beta(t/4)\,dt$, with the same constant extension on negative arguments. Derivative bounds are understood almost everywhere. Set $J(l)=\int_0^l\eta(u)\,du$. In particular
$$
           J(4R)\le C+4\int_{s_0}^R\beta(s)\,ds.                 \tag{3}
$$

For $r\in[2d_0,3d_0]$ denote
$$
  L=L_T(r),\qquad L'=L_{K_0T}(r+2e^{-L/8}),\qquad
  \Lambda=(L'-L)_++\sqrt{1/\eta(L)} .
$$
Fix a small $\tau>0$ with $2\sqrt\tau<1$. We claim that for all sufficiently large $T$, the condition
$$
                      J(L')-J(L)\le\tau/2                         \tag{4}
$$
suffices to obtain the tree from a start in $E_T(r)$ with errors in (2) and variation in $X$ at most $C\sqrt\tau$ per step. The constant is independent of $T,\tau$. The starting approach costs less than $T$ variation from the patch base.

Write $g^2=1+|y'|^2$, $d\mu=g^2dA$, $D=R_0 e^{L/8}$ and use distance $d$ from $E_T(r)$ for the length element $(g+D)|dw|$. With $R_0=m(V+1)+V+5$ the region $d<R_0$ is relatively compact, since it lies in $E_{K_0 T}(r+R_0/D)$. In particular $R_0/D=e^{-L/8}$, and
$$
 \mu(E_T(r))\ge C_0^{-2}e^L,\qquad
 \mu\{d<R_0\}\le C(1+e^{L'}).                                    \tag{5}
$$
Choose a Lipschitz cutoff $\chi$ equal to one for $d\le R_0-2$ and zero for $d\ge R_0-1$, with $|\nabla\chi|\le C(g+D)$ in plane coordinates. Call its transition region the band.

For one step consider the cost at velocity $z$ at point $w$,
$$
 \frac{|\mathrm{D}y\,z-v|^2+|z|^2}{4}
       +\frac{c|X'|^2+D^2}{g^2}
      =\frac{g^2|z-b|^2}{4}+P,\qquad
 b=\frac{(\mathrm{D}y)^t v}{g^2},\qquad
 P=\frac{|v|^2/4+c|X'|^2+D^2}{g^2},                              \tag{6}
$$
where $\mathrm{D}y$ is the real differential, $D$ without $y$ is the scalar fixed above, and $c=1/64$. The equality uses conformality. The vector field satisfies $\operatorname{div}(g^2b)=0$. Cost below $\tau$ over any interval of length at most one implies
$$
 \begin{aligned}
 \|(y\circ\gamma)'-v\|_2,\ \|\gamma'\|_2&\le2\sqrt\tau,\qquad
 \|g|\gamma'|\|_2\le |v|+2\sqrt\tau,\\
 \int D|\gamma'|&\le(|v|+2\sqrt\tau)\sqrt\tau,\qquad
 \int|(X\circ\gamma)'|\le (|v|+2\sqrt\tau)\sqrt{\tau/c}.
 \end{aligned}                                                     \tag{7}
$$
Choose $\tau$ small enough that such a path increases $d$ by at most $V+1$. The two last inequalities are Cauchy–Schwarz applied to the potential terms.

## 3. Paying only for the increment of $J$

Define $a(\lambda)=\eta(L+\min(\lambda,\Lambda))$ for $\lambda\ge0$. Define $q$ and two weights by
$$
 q=\int_0^\lambda a(t)\,dt,\qquad
       \Phi(q)=e^{-\lambda},\qquad G(q)=\sqrt{a(\lambda)e^{-\lambda}} .
$$
The function $a$ is held constant after $\Lambda$, so $q$ ranges over all nonnegative values. By (4) the cost at $\Lambda$ is bounded by
$$
       (J(L')-J(L))_+ +\sqrt{\eta(L)}<\tau                         \tag{8}
$$
for large $T$. Hence $\Phi(q)\le e^{-\Lambda}$ at costs $q\ge\tau$. Also $\Phi'=-\Phi/a$ and $|G'|\le\sqrt{\Phi/a}$ by $|a'|\le a$.

For one step at depth $j<m$ take compact $S$ in $d\le j(V+1)$. Suppose every path of cost less than $\tau$ from $S$ ends in a measurable set $B_0$ in $d<R_0$. We prove
$$
                        \mu(B_0)\ge\mu(S)-o(e^L) .                \tag{9}
$$
The error will be uniform in $S,B_0$. Start the minimum cost $q(t,w)$ with a smooth nonnegative function zero on $S$ and equal to $\tau$ off a small neighborhood $S^+$ within $d\le j(V+1)+1/2$. At time $t$ take the infimum of initial cost plus the integral of (6) over paths ending at $w$. Use a smooth extension to a coordinate torus at this fixed scale, unchanged on $d\le R_0-1/2$, with $g$ positive and the potential nonnegative. By (7) paths of cost less than $\tau$ cannot reach the band or leave the unchanged region. Thus $f=\Phi(q)$ satisfies $f\le e^{-\Lambda}$ on the band.

On the unchanged region the minimum-cost inequality gives almost everywhere
$$
       f_t+b\cdot\nabla f\ge
       \frac{f}{a g^2}\big(|\nabla q|^2-|v|^2/4-c|X'|^2-D^2\big).
                                                                    \tag{10}
$$
Here $a$ is evaluated at $\lambda(q(t,w))$. Indeed appending a path of arbitrary velocity gives $q_t+b\cdot\nabla q\le P-|\nabla q|^2/g^2$ by completing the square. The value is Lipschitz at each fixed scale by the translation and short-segment argument in [Section 3 of the weighted path proof](simultaneous-edges-by-weighted-paths.md), so the argument at differentiability points suffices. All integrations below use the ordinary plane gradient.

Multiply (10) by $\chi^2$ and integrate against $d\mu$. Set
$$
                       \mathcal I=\int \chi^2(f/a)|\nabla q|^2\,dA .
$$
The drift after integration by parts costs at most $C e^{-\Lambda}(1+e^{L'}+D^2)=o(e^L)$, using $|gb|\le |v|$, (5) and the band bound on $\nabla\chi$. Since $f/a\le C e^{-\lambda}(1+L+\lambda)^2$, the loss from $|v|^2/4+D^2$ is $O((1+L)^2(1+D^2))=o(e^L)$.

For the remaining term put $s=\log(1/h)$. Where $4s\ge L+\lambda$ one has $h|X'|\le a(\lambda)$, also after $\lambda$ has passed the cutoff. On this part the integral of $\chi^2(f/a)|X'|^2$ is bounded by
$$
 \begin{aligned}
 \int\frac{\chi^2G(q)^2}{h^2}\,dA
 &\le 4\int|\nabla(\chi G(q))|^2\,dA\\
 &\le 8\mathcal I+C e^{-\Lambda}(1+e^{L'}+D^2).
 \end{aligned}                                                     \tag{11}
$$
The first inequality follows by integration by parts in $h$ with the compactly supported function $\chi G(q)$ and Cauchy–Schwarz. The second uses the derivative estimate for $G$ and the band estimate. Where $4s<L+\lambda$, boundedness of $h|X'|$ gives
$$
           (f/a)|X'|^2\le C(1+L+\lambda)^2 e^{(L-\lambda)/2},
$$
whose integral is $o(e^L)$ on the bounded patch. Since $8c<1$, (10)–(11) give
$$
                     \int\chi^2 f(1,w)\,d\mu\ge\mu(S)-o(e^L).
$$
Shrink $S^+$ to $S$ at fixed scale. Outside $B_0$ the upper limit of $f$ on the support of $\chi$ is at most $e^{-\Lambda}$. Otherwise a sequence of paths would have cost bounded strictly below $\tau$ by (8), with starts tending to $S$. Compactness of paths with bounded squared speed on the fixed torus and lower semicontinuity in (6) give a forbidden path from $S$. The outside mass therefore costs at most $C e^{-\Lambda}(1+e^{L'})=o(e^L)$. Upper Fatou proves (9).

As in Section 4 of the weighted path proof, success for a finite subtree is open by a small translation of its paths. Work backwards from the leaves. If a vertex cannot be completed, some child has no step of cost below $\tau$ ending in its success set. Apply (9) to compact subsets of these failed starts for that child, using its failed set at depth $j+1$ as $B_0$. By (7) every cheaper endpoint lies within that depth's distance bound. Inner regularity and summation over the finite tree give failed root mass $o(e^L)$. Equation (5) supplies a successful start. This proves the claim in Section 2.

## 4. Common scales

Take $R\to\infty$ along (1) and set
$$
 N=\left\lfloor\frac{\log(1/\omega(e^{-R}))}{\log K_0}\right\rfloor ,
       \qquad T_n=K_0^n,\qquad \lceil N/2\rceil\le n\le N .
$$
Then $N\to\infty$ and $J(4R)=o(N)$ by (3). For each patch write $L_n(r)=L_{T_n}(r)$. Uniformly in this block and $r\in[2d_0,3d_0]$ the minimum of $L_n(r)$ tends to infinity.

If $L_n(r)\ge4R$ for some $r$ in the interval, use the exact lifts of [Section 2 of the short detour proof](simultaneous-edges-by-short-detours.md). To recall the estimate, lift the finite paths in the $y$ coordinate from starts in $E_{T_n}(r)$ until parameter length $e^{-L_n(r)/4}$. Critical hits cost a null set by local inversion and countability of the critical values. At fixed traveled length the map from surviving starts to their images is injective by path reversal with Jacobian $|Y'(\mathrm{start})/Y'(\mathrm{image})|^2$. Cauchy–Schwarz and change of area bound the mean squared stopped length, with normalized weight $|Y'|^2$ on starts, by $C C_0^2 e^{-L_n(r)}$. There is a common start with every branch shorter than the cutoff, since there are finitely many of them. Finite length and finite variation in $Y$ preclude escape to the edge. Along each entire branch the error of replacing $X$ by its starting value is at most
$$
       \omega(e^{-R}),\qquad
          \sqrt{C_0 T_n}\,\omega(e^{-R})
                         \le\sqrt{C_0\omega(e^{-R})}\to0 .         \tag{12}
$$

For the other indices it suffices to have (4) for some $r$. Call an index bad for this patch if **neither** option works at any $r$ in the interval. Consider the average over $r$ with normalized length of
$$
              B_n(r)=\min\{J(L_n(r)),J(4R)+\tau\}.
$$
The average decreases by at most $o(1)$ per step uniformly in the block, since inclusion gives $L_{n+1}(r)\ge L_n(r)-2\log K_0$ and $\eta$ tends to zero.

At a bad index, $L_n(r)<4R$ everywhere and
$$
  J\big(L_{n+1}(r+2e^{-L_n(r)/8})\big)
                        >J(L_n(r))+\tau/2 .
$$
Except on a set of lengths $o(1)$, this implies $B_{n+1}(r)\ge B_n(r)+\tau/4$. Indeed for $l\le L_n(r)<l+1$ with $l$ integral and large, $J(l+1)-J(l)<\tau/8$. Failure of the asserted increment requires $J(L_{n+1}(r))<J(l)+3\tau/8$, whereas at $r+2e^{-l/8}$ it exceeds $J(l)+\tau/2$. Monotonicity restricts all such $r$ for this $l$ to length at most $2e^{-l/8}$. The sum tends to zero since the minimum $l$ tends to infinity. The cap leaves room for the increment, even if the next area is extremely large.

Thus the average increases by at least $\tau/4-o(1)$ at bad indices. Its total range is at most $J(4R)+\tau=o(N)$, so there are only $o(N)$ bad indices. This works for each patch. We can select a common good index, even for any fixed finite number of patches.

Finally shrink the patches, let $\tau\downarrow0$ and $C_0\to\infty$, choosing $K_0$ anew at each stage. Choose the block large enough at each stage that the fixed initial approaches to the bases have variation negligible compared with $M=C_0T_n$. The final approaches from the bases cost at most $T_n=M/C_0$. Equations (7) and (12) give exactly the two alternatives in Section 1. The cited Helmholtz argument now contradicts failure of paired continuation, proving the theorem.

## 5. An example with divergent derivative integral

Take $a=1/2$, $\rho=1/4$, $n_j=2^{j^2}$ and $c_j=1/(j^2\log j)$ for $j\ge2$. Put
$$
      F(t)=t+\gamma\sum_{j\ge2}
           \big[e^{\sqrt{n_j}}(\rho/t)^{n_j}
                                  + c_j(\rho t)^{n_j}\big].
$$
The series converges locally uniformly on the open annulus. On $0.49\le |t|\le1.01$ the divided differences of the sum are bounded by factoring differences of powers, also for the reciprocal terms. Hence small positive $\gamma$ gives regularity and injectivity on a neighborhood of the closed physical annulus. The images of the two physical circles bound the required strictly nested domains by closeness to the identity. At every dyadic fraction of a turn the high terms have equal phase. The radial derivatives of the series of positive powers are unbounded toward the outer circle there, and the series of negative powers itself is unbounded toward the inner circle there. Each opposite series is regular at the circle in question. Density gives two natural boundaries.

The series of positive powers is continuous up to the outer edge by summability. Put $\sigma=\log(1/h)$ and take $j_*$ with $j_*^2\log 2\le\sigma<(j_*+1)^2\log 2$. The terms $j\le j_*/2$ in $h|X'|$ cost $O(e^{-3\sigma/4})$. For $j>j_*/2$ use $c_j\le C/(j_*^2\log j_*)$ and $\sum_j h n_j e^{-h n_j}\le C$, by geometric spacing on either side of $h n_j=1$. The other terms of $F$ are regular here. Thus $\beta(s)\le C/(s\log s)$ for large $s$. Conversely at $h=1/n_{j_*+1}$ and zero angle the $(j_*+1)$st term alone gives a lower bound $\gamma c_{j_*+1}/e$ before an $O(h)$ regular error. Consequently $\beta(s)\ge c/(s\log s)$ on the corresponding intervals as well. Its integral diverges.

For the modulus at $e^{-\sigma}$ sum the low derivative bounds through $j_*/2$ and use $2\sum_{j>j_*/2}c_j$ for the remaining terms. The result is $O(1/(j_*\log j_*))$. The radial decrease between the edge and $h=e^{-\sigma}$ at zero angle gives a matching lower bound, since all $j\ge j_*+1$ contribute at least $(1-e^{-1})\gamma c_j$ and the regular error is $O(h)$. Thus
$$
            \omega(e^{-\sigma})\asymp
                         \frac{1}{\sqrt{\sigma}\log\sigma}.
$$
The modulus is too large for the short detour bound. Yet in (1) the numerator is $O(\log\log R)$ and the denominator is at least $\tfrac12\log R-O(1)$. This is an example of the new uniqueness criterion. The competing walls themselves are real analytic on the physical annulus.

**What worked and what remains.** Holding the weight fixed after $\Lambda$ makes the error from the next area level negligible. The increment estimate (8) then allows a divergent integral, since only a small fraction of the scales can use a fixed positive increment before (12) applies. The [checks](check_selected_scales.py) cover the identities in the path estimate and test the example on finite ranges. The argument still needs (1) and continuity on the outer side. It guarantees continuation through some paired arcs and leaves possible singularities elsewhere. It does not address arbitrary geometries or establish two-wave uniqueness in general.

# Paired singularities of a gap map with infinite outer area

Let $A\cup K$ and $A\cup W$ be two admissible planar sound-soft obstacles with $\overline K\subset W$ strictly nested Jordan domains and any common material $A$ at positive distance outside $\overline W$. Let $F$ map $a<|t|<1$ conformally onto the gap, taking the inner circle to $\partial K$, and be holomorphic and injective on a neighborhood of this closed physical annulus. Suppose $F$ extends holomorphically to $\rho<|t|<1/\rho$ for some $0<\rho<a$.

**Theorem.** Suppose that in a collar of $|t|=1/\rho$, at all sufficiently small distances $d=|t-t'|>0$,

$$
           |F(t)-F(t')|\le C\exp\!\left(-c(\log(1/d))^\beta\right),
       \qquad c>0,\qquad \tfrac12<\beta<1 .
\tag{1}
$$

There is no condition at $|t|=\rho$. Equality of the full complex patterns at even one prescribed plane wave of positive frequency implies holomorphic continuation of $F$ through a pair of arcs $\rho e^{i\theta},\rho^{-1}e^{i\theta}$ for $\theta$ in one nonempty open interval. Thus if either circle is a natural boundary, the pair is distinguished by any two prescribed directions, including opposites.

In particular **every positive Hölder exponent on the outer side suffices**. The integral of $|F'|^2$ may be infinite. The proof uses the finite variation argument of [the preceding note](simultaneous-edges-without-an-inner-bound.md), then replaces its finite-area estimate by a choice of scales. A single scale has to work at two different points for subtraction of the two Cauchy integrals in that argument.

## 1. The paths needed in the proof

Suppose equality holds but the claimed continuation fails. Use the coordinates of [Sections 1–2 of the preceding note](simultaneous-edges-without-an-inner-bound.md),

$$
 B=-\log\rho,\qquad X(w)=F(e^w),\qquad
                   Y(w)=\overline{F(e^{-\bar w})}.
$$

Continuity at the outer edge, which follows from (1), supplies an open interval on $\Re w=B$ where $X$ reaches a fixed disk in the physical exterior. The other endpoint $F(a^2 e^w)$ is regular and separated from this disk. After shrinking the interval, (1) holds for $X$ in the $w$ variable with possibly changed constants. The argument there through the end of Section 2 uses only continuity of $X$ up to the edge. Consequently **no approach to an interior point of this interval has finite variation in $Y$**. It suffices here to exclude rectifiable paths that are piecewise smooth on each compact initial portion.

Choose two distinct edge points with all four endpoint values distinct as in Section 3 there. We give a simultaneous construction in arbitrarily small half-rectangles about the chosen points. Fix a finite family of polygonal paths from zero in the $Y$ plane, each of length at most $D$. The shapes can differ at the two points. Let $M$ be the scale multiplying these paths. We need a start at each point such that the translated scaled paths lift by $Y$ with the following bounds.

* The approach to the start has bounded parameter length and variation $o(M)$ in $Y$.
* Each lift has parameter length $o(1)$ and remains near the chosen edge point.
* During the lift the moving endpoint $X$ can be followed by a curve of length $o(1)$, with uniform error $o(M^{-1/2})$.

Exact tracking was used in the earlier note. Section 4 below verifies the stated replacement. All estimates take limits first for fixed path shapes and fixed neighborhoods. A diagonal choice then shrinks the neighborhoods and the relative variation of the approach.

## 2. Computing the cost of the lifts

Work first at either point. Take a small $d_0>0$, a base point at horizontal depth $d_0$ from the edge, and a patch large enough to contain the inside portion of the closed disk of radius $5d_0$ around the base point. Its intersection with the edge is in the interval above. For $2d_0\le r\le4d_0$ define $E_T(r)$ as the set reachable from the base by paths of length less than $r$ and variation in $Y$ less than $T$. Both inequalities are strict, so these are open sets. The budgets are separate.

For each finite $T$ the sets stay away from the edge. Otherwise parametrize paths by arclength, extend them constantly to a common interval, and pass to a uniformly convergent subsequence. Up to the first edge contact the limit has variation in $Y$ at most $T$, by evaluating finite partitions on compact initial intervals. If needed, approximate it on successive compact subintervals tending to this contact by polygonal paths with the same intermediate endpoints and summably small extra variation. Indeed $Y'$ is uniformly continuous on each compact interior neighborhood, so on fine subintervals the variation on a chord is at most that on the original arc plus its length times an arbitrarily small constant, by comparison with the linearization. This would give a forbidden finite variation approach.

Set

$$
       G_T(r)= T^{-2}\int_{E_T(r)}|Y'|^2\,dA,\qquad
                         L_T(r)=\log G_T(r).
$$

These numbers are finite and nondecreasing in $r$. Also $G_T(2d_0)\to\infty$. To see this, travel vertically from the base point by at most $d_0/4$ and then horizontally toward the edge up to additional variation $T/2$. The initial vertical variations are bounded. On the last width $h$ the horizontal variation before cutoff is at least $T/2-C_h$, uniformly in the chosen heights. Apply Cauchy–Schwarz along the segments, integrate in height, then let $h\downarrow0$. This is the estimate (12) of the preceding note. Finally, for $K_0>1$,

$$
                 L_{K_0T}(r)\ge L_T(r)-2\log K_0 .
\tag{2}
$$

Fix a large $C_0$ and take $M=C_0T$, $K_0>3+DC_0$. For starts in $E_T(r)$, $r\in[2d_0,3d_0]$, lift each translated path up to completion or parameter length $\delta$, with $0<2\delta<d_0$. It lies in $E_{(K_0-1)T}(r+\delta)$ up to the stop, since the variation cost of the path is at most $DC_0 T$. A premature stop at the edge is impossible. The starts leading through a critical value can be discarded, as their $Y$ values lie in a countable union of translated polygonal arcs. For any holomorphic $g$ on the patch, the length $\ell_g$ of the stopped lift after applying $g$ satisfies

$$
   \frac{\int_{E_T(r)}\ell_g^2 |Y'|^2\,dA}{\int_{E_T(r)}|Y'|^2\,dA}
       \le \frac{(DC_0)^2}{G_T(r)}
                \int_{E_{(K_0-1)T}(r+\delta)}|g'|^2\,dA .
\tag{3}
$$

The change of area is (13) in the preceding note. For each fixed projected arclength, the surviving lift map is injective by reversing the path. The ratio of its derivative to the lift speed in modulus is $|Y'|$ at the start. Integrate the squared speed by Cauchy–Schwarz and change area.

Take $L=L_T(r)$ and $\delta=e^{-L/4}$. In (3) with $g(w)=w$, dividing the bound by $\delta^2$ still gives $O(e^{-L/2})$. Thus the set of starts stopping for length has vanishing relative weight. We give two sufficient conditions under which (3) also controls the outer endpoint. All constants may depend on the fixed patches and paths.

**First condition.** Suppose for a small fixed $\gamma>0$ that

$$
                 L_{K_0T}(r+2\delta)\le L+\gamma L^\beta .
\tag{4}
$$

Then

$$
           \int_{E_{(K_0-1)T}(r+\delta)} |X'|^2\,dA=o(e^L).
\tag{5}
$$

For the proof let $U=E_{(K_0-1)T}(r+\delta)$. Use a cutoff $\chi$ equal to one on $U$, decreasing linearly to zero at distance one from $U$ in the path metric with element
$(\delta^{-1}+|Y'|/T)|dw|$ inside the patch. Its positive set lies in $E_{K_0T}(r+2\delta)$ by adding the two costs to the approach to $U$. The cutoff has compact support in the patch by the separation from the edge proved above. The distance bound on short segments shows that $\chi$ is locally Lipschitz with gradient bounded almost everywhere by $\delta^{-1}+|Y'|/T$. Hence

$$
             \int|\nabla\chi|^2\le C(\delta^{-2}+G_{K_0T}(r+2\delta)).
\tag{6}
$$

Cover the patch by squares of side $l=e^{-L/4}$ with cutoffs supported on doubled squares, equal to one on their original squares, with derivatives bounded by $C/l$ and bounded overlap. On a doubled square meeting the support choose a value $X_0$ of $X$ in its intersection with the patch. There $|X-X_0|\le C e^{-c_1 L^\beta}$ by (1) for a fixed $c_1>0$ and all large $L$. For the product $\psi$ of a square cutoff with $\chi$, testing the real and imaginary harmonic equations against $\psi^2(X-X_0)$ componentwise gives

$$
                \int\psi^2|\nabla X|^2
                          \le4\int |X-X_0|^2|\nabla\psi|^2 .
$$

Summing and using (6) bounds the left side of (5) by

$$
            C e^{-2c_1 L^\beta}
               \left(l^{-2}+\delta^{-2}+\exp(L+\gamma L^\beta)\right).
$$

Choose $0<\gamma<c_1$, uniformly for the two patches. This proves (5), so (3) works with $g=X$ itself.

**Second condition.** For a sufficiently large fixed $A$, suppose

$$
                             L\ge A(\log T)^{1/\beta}.
\tag{7}
$$

Use $g(w)=X(w-h)$ with $h=\exp(-b(\log T)^{1/\beta})$ and $b$ large enough that the right side of (1) at $h$ is $O(T^{-2})$. The patch can be enlarged slightly on its three interior sides. The error of this replacement is $O(T^{-2})$ and $|g'|\le C/h$ by Cauchy's estimate and boundedness. Thus (3) tends to zero if $A>2b$, with no restriction on the growth of $G_{K_0T}$. The error is $o(M^{-1/2})$ for fixed $C_0$.

Under either condition one start serves the whole finite list. Indeed sum the left sides of (3) for the desired tracking functions, adding the corresponding squared parameter lengths divided by $\delta^2$. The weighted average tends to zero, so there is a start where the sum tends to zero. No length stop then occurs. The approach to this start costs at most $3d_0$ in length and $T=M/C_0$ in variation.

## 3. One sequence of scales for both patches

Take $T_n=K_0^n$, $L_n(r)=L_{T_n}(r)$, and work first on one patch. Call $n$ bad for this patch if **no** $r\in[2d_0,3d_0]$ satisfies either (4) or (7). We show that the number of bad indices up to $N$ is $o(N)$. The proof must allow $L_n$ to grow extremely rapidly and to vary discontinuously with $r$.

If $n$ is bad, then, throughout that interval,

$$
 \begin{aligned}
  L_n(r)&<A(n\log K_0)^{1/\beta},\\
  L_{n+1}(r+2e^{-L_n(r)/4})&>L_n(r)+\gamma L_n(r)^\beta .
 \end{aligned}
\tag{8}
$$

For such indices we have, except on sets of length tending to zero,

$$
                  L_{n+1}(r)\ge L_n(r)+(\gamma/2)L_n(r)^\beta .
\tag{9}
$$

Indeed, on the set $m\le L_n(r)<m+1$, failure of (9) places $L_{n+1}(r)$ below $m+1+(\gamma/2)(m+1)^\beta$, while (8) places $L_{n+1}(r+2e^{-m/4})$ above $m+\gamma m^\beta$. For all large $m$ the second threshold exceeds the first. By monotonicity the set of these $r$ has length at most $2e^{-m/4}$, even if the increase is by a jump. Sum over $m\ge\lfloor L_n(2d_0)\rfloor$, which tends to infinity. This proves (9).

For all sufficiently large $n$ define

$$
     P_n=\int_{2d_0}^{3d_0}
       \min\!\left(L_n(r),\,2A(n\log K_0)^{1/\beta}\right)^{1-\beta}\,dr .
$$

By (2) the integrand can decrease in a single step by at most $o(1)$ uniformly, since the cutoff increases and the derivative of $x^{1-\beta}$ tends to zero as $x\to\infty$. At every sufficiently late bad index the integrand increases by a fixed positive amount wherever (9) holds. In fact the cutoff at the next step is at least twice the current $L_n$ by (8), and

$$
           (x+(\gamma/2)x^\beta)^{1-\beta}-x^{1-\beta}
                         \longrightarrow (1-\beta)\gamma/2 .
$$

Thus $P_{n+1}-P_n$ is bounded below by a fixed positive number on bad steps and by $-o(1)$ on the other steps. On the other hand

$$
                  0\le P_N\le C N^{(1-\beta)/\beta}=o(N)
$$

by $\beta>1/2$. Summing proves the count of bad indices. The union of the two sets of bad indices also has count $o(N)$. In particular there are arbitrarily large common good indices, with possibly different radii and different choices of tracking function on the two patches. This is a deterministic count.

## 4. Using the approximate endpoint

Apply Section 2 at these common indices. For each stage fix the two patches, $C_0$, and the finite set of paths in the four-quadrant construction of [Section 3 of the preceding note](simultaneous-edges-without-an-inner-bound.md). Take a sufficiently large common good index, then pass to smaller patches and larger $C_0$ at subsequent stages. The base points can be joined from a fixed interior point by horizontal segments and compact access. Their parameter lengths are bounded, and their finite variation costs at each stage can be made negligible compared with the chosen scale by increasing the index. This gives the three path properties in Section 1.

We check the only change needed to use those paths. The actual primitive in the mixed equation is based at the true zero, whose position we denote by $z$ in the final physical disk. Let $\tilde z$ be the tracking position, with $|z-\tilde z|\le e$. In the earlier weighted norm with factor $\exp(-\mu\,\mathrm{dist}(s,\tilde z))$, first integrate from $z$ to $\tilde z$ in the disk, then along the shortest chain from $\tilde z$ to $s$. The primitive operator, including multiplication by the bounded chart derivative, has norm at most

$$
                              C(e\,e^{\mu e}+1/\mu).
$$

Moving the center now costs only the length of $\tilde z$. If $\eta\downarrow0$ bounds the tracking length and distance to the limiting endpoint, the earlier calculation uses $\mu=N/\sqrt\eta$ where $N$ is a fixed positive multiple of $\sqrt M$ at each of the two points. We may enlarge $\eta$ to ensure $\mu e=o(1)$ since $\sqrt M e\to0$. Thus the norm is at most $C'/\mu$, as required. At the other endpoint and along the initial approach the regular zero is available unchanged. All estimates of the four-quadrant calculation, including the $e^{o(N)}$ bounds at the **fixed** endpoints, therefore hold. The exact zeros and the integration identities have not been shifted.

Subtract the two Cauchy integral approximations and continue the jump along the physical loop as in [the last part of that proof](simultaneous-edges-without-an-inner-bound.md). The same scale $M$ has been used on both patches. The approximations force the physical derivative to return unchanged, contrary to its nonzero change from the outgoing Green kernel. This proves the theorem. $\square$

## Example beyond finite area and all Hölder classes

Take $a=1/2$, $\rho=1/4$, $n_j=2^{2^j}$, and fix $\beta=2/3$. Use

$$
 F(t)=t+\varepsilon\sum_{j\ge1}\left[
          e^{\sqrt{n_j}}(\rho/t)^{n_j}
            +\exp(-(\log n_j)^\beta)(\rho t)^{n_j}\right].
$$

The sums of divided differences are bounded on $0.49\le |t|\le1.01$ by factoring differences of powers. Small positive $\varepsilon$ therefore gives the required univalence and regularity there. The inner series has unbounded minimum modulus along the circles in the [preceding example](simultaneous-edges-without-an-inner-bound.md), while the outer series stays bounded.

For the outer sum put $u=\rho t$ and $d=|u-v|$ in the closed unit disk. In the difference, orders $n_j\le d^{-1/2}$ cost at most $\sqrt d$ times the summable coefficient sum. The remaining terms cost at most twice the tail of the coefficients, bounded by $C\exp(-2^{-\beta}(\log(1/d))^\beta)$ since successive logarithms double. This proves (1). The positive Fourier coefficients on $|u|=1$ preclude every positive Hölder exponent. Indeed shifting the boundary argument by $\pi/n_j$ would bound the coefficient at $n_j$ by $C n_j^{-\alpha}$ under an exponent $\alpha>0$, contrary to its value. Also $\sum_j n_j\exp(-2(\log n_j)^\beta)$ diverges, so the integral of $|F'|^2$ on the outer collar is infinite by orthogonality. At every dyadic fraction of a turn the radial derivatives of all sufficiently late terms have the same phase and unbounded sum at the rim. Thus the outer circle is a natural boundary as well. No separated common exterior array can make the two patterns agree even for the first wave.

[Checks](check_common_scales.py) exercise the removal of the radius shift for discontinuous monotone functions, the scale exponents and the example coefficients.

**What worked.** Separate bounds on parameter length and variation allow the cutoff in (6) to pass to a slightly larger radius while multiplying the variation budget by only a fixed factor. When even that larger set has too much area, a small inward shift can replace exact tracking. The truncated integral in Section 3 ensures there are arbitrarily large scales suitable for both endpoints together.

**What remains.** The estimate for $P_N$ ceases to be sublinear at $\beta=1/2$. The argument gives neither arbitrary boundary growth on both sides nor a classification of the isolated singularities that can remain after extension through paired arcs.

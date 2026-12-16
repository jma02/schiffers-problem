# Small energy and short paths when only one field is zero on the edge

This lemma is for the [common harmonic arc problem](common-harmonic-arc-at-limiting-pairs.md). Earlier we excluded a rapid change of a two-dimensional coordinate when the corresponding rectangle of values stayed clear of the material. Here we allow paths at whose ends only **one real field** is required to approach zero. We do not use a smooth boundary or a bound on its length.

## 1. Local hypotheses

Work in a bounded open fluid region in the plane. From each of a sequence of starting points consider continuations along fluid paths of length $<r$, for some fixed small $r>0$, until a local chart is left. The sequence index is suppressed. On the reached open set let $U,V$ be smooth **single-valued** real functions with bounded values. Use the orientation such that $J_0=U_{x_1}V_{x_2}-U_{x_2}V_{x_1}$ is the signed Jacobian. Assume uniform constants with
$$
 \begin{aligned}
 (\Delta+k^2)U&=0,\qquad
 |\nabla V|\le C(1+|\nabla U|),\\
            |\nabla U|^2+|\nabla V|^2&\le C J_0+C .                \tag{1}
 \end{aligned}
$$
Allow charts to have other, possibly multivalued, variables. The following are the precise access requirements used here. The chart is followed in one determination along each individual path.

* The starting values tend to $(0,0)$. There is a constant $b>0$ so paths can be continued while $|V|<b$, with $|U|$ uniformly small as specified below. Reaching a nonfluid point will be called contact. Paths of length $<r$ confined with strict margin in the chart up to a contact have at least a sequence tending to that end on which $U\to0$. An interior limit with such margin can always be continued. Use rectifiable paths, and allow their final points by limits. In this lemma the chart can be stopped on reaching $|V|=b$.
* There are two fixed nonparallel real directions such that a segment in either direction with open interior in the reached set cannot have contacts at both ends if it is accessible from an interior point with enough length slack to reach both ends, staying with margin in the chart. The angle between the directions is bounded away from zero and $\pi$.
* In a small physical disk use a positive Helmholtz solution $\phi$ with $\phi,\phi^{-1},|\nabla\phi|$ uniformly bounded, for example a cosine centered at the starting point. Put
$$
          u=U/\phi,\qquad A=\phi^2\nabla u,\qquad
          dT=-A_2\,dx_1+A_1\,dx_2 .                               \tag{2}
$$
  Thus $\operatorname{div}A=0$ and $dT$ is closed. Write $T_\gamma$ for its integral from the starting point along a path. A global single-valued primitive is **not** assumed. Suppose there is a fixed $a>0$ such that along every allowed path of length $<r$, an endpoint with $|T_\gamma|\le a$ has $|V|<b/2$, and $|V|\le a_1$ implies $|T_\gamma|<a/4$ for a fixed $a_1>0$. For example it suffices that $T_\gamma$ be uniformly close to the change of $V$ by a sufficiently small fraction of $b$.
* On the reached set the sup norm of $U$ is bounded by a constant independent of the sequence. The preceding chart and primitive requirements are assumed on the whole accessible patch. In uses with neighborhoods shrinking to a limit, $r$ can be fixed after discarding finitely many starts by choosing the chart and upper bound on $|U|$ first.

**Lemma.** There cannot be paths from the starts of lengths $s\to0$ in the chart on which $|V|$ reaches any fixed positive level.

A small constant upper bound on $|U|$ is needed only to the extent that it guarantees the chart and primitive requirements. All constants in the proof can depend on the chosen patch. We prove the lemma in three steps.

## 2. A cutoff constant in the direction of the flow, up to a length cost

For a reached point $x$ let
$$
       h(x)=\sup_{\gamma:\ {\rm start}\to x}
                (1-l(\gamma)/r-|T_\gamma|/a)_+ .                 \tag{3}
$$
Use the allowed paths of Section 1. Whenever $h>0$, paths nearly attaining the supremum have length slack and end in $|V|<b/2$. The function is locally Lipschitz in the reached fluid. Indeed append a short segment and bound the change of the integral by length times a local bound on $|A|$. If the available slack is smaller than that required to append, the value under consideration is at most the segment length divided by $r$. This reasoning applies in both directions, also near an interior zero of $h$. Along the flow of $A$ the integral does not change. Thus
$$
                          |A\cdot\nabla h|\le |A|/r               \tag{4}
$$
almost everywhere. This is the purpose of using (3) in place of a cutoff in $V$.

For $J>16$ use a radial cutoff $\chi$ centered at the start, one up to radius $\sqrt J s$, zero from radius $Js$ onwards, linear in log radius between them. We take $Js<r/8$. We claim
$$
         \int \chi^2 h^2 |A|^2\le C\big((\log J)^{-1}
                                               +J^2s^2/r^2\big),   \tag{5}
$$
integrating over the reached fluid alone, counted once.

Here are details for the possibly irregular boundary. For the positive part use the forward flow of $A$ and the nonnegative bounded function $f=\chi^2 h^2 u_+$. On an open time interval of positivity,
$$
      \frac{df}{dt}\ge c\chi^2 h^2 |A|^2
                      -C\big(|\nabla\chi|^2+\mathbf 1_{B_{Js}}/r^2\big)
                                                                    \tag{6}
$$
by (4), $A\cdot\nabla u=|A|^2/\phi^2$ and Young's inequality. The derivative estimate holds along trajectories using the append argument directly and a bound for the radial slope, including the endpoint slopes of the cutoff. The negative lower bound in (6) is bounded for each fixed $s,J$. Outside positivity the derivative is zero almost everywhere.

Stop a trajectory at its first exit from the reached open set, setting $f=0$ thereafter. There is no downward jump at a finite exit. In fact a positive upper limit there would imply a positive limit, by the bounded negative slope. Then (6) makes $\int |A|^2\,dt$ finite on the final interval since $\chi h$ is bounded below. The final arc has finite Euclidean length by Cauchy–Schwarz. Start it at a late point with a path from (3) having uniformly positive slack. The remaining arc has arbitrarily small length and stays in $|V|\le b/2$. An interior limit would allow continuation in the reached set; at contact the subsequence with $U\to0$ contradicts the positive limit. This proves the assertion.

The flow is injective and preserves area up to exit, by the zero divergence in (2). Consequently the integral of the stopped value at any positive time is at most the initial integral of $f$. Divide the difference by time and apply Fatou's lemma from below as time decreases to zero. The fixed lower bound on slope gives an integrable constant on the bounded set, including for stopped trajectories. At almost every initial point the directional derivative exists by local Lipschitz regularity. Thus the integrated derivative at zero is nonpositive. Use (6), and repeat for $-u$ and $-A$. The zero set of $u$ has zero gradient almost everywhere there. The bound $\int|\nabla\chi|^2\le C/\log J$ proves (5).

## 3. Relative area estimate

Suppose the transition in the lemma occurs. Stop at the first passage to a small fixed level $b_1<\min(b/8,a_1/4)$ of $|V|$, using the same upper length bound $s$. We use the smooth metric with length factor
$$
        \Lambda^2=(10t/s)^2+|\nabla U|^2+|\nabla V|^2,               \tag{7}
$$
where $t>0$ is a fixed sufficiently small number compared with $b_1$. Take a center on this short path. Every point of the intrinsic ball of radius $2t$ in the reached open set can be reached by an added path with Euclidean length $<s/4$ and change in $V$ less than $3t$, by (7). Such a path stays within the chart and can be appended to the original access of length at most $s$. In particular $h\ge1/2$ and $\chi=1$ on the ball, for small $s$. It follows from (1), (2) and (5) that $\Lambda^2$ is integrable there. Closure inside the fluid is **not** required.

For almost every radius $0<\rho<t$ we will use the area bound
$$
                         \int_B\Lambda^2\le
                      C\left(\int_{\Gamma}\Lambda\,dl\right)^2,   \tag{8}
$$
where $B$ is a smooth approximation to the ball and $\Gamma$ is its boundary **inside the reached open set**. We give the precise version. On the intrinsic $2t$ ball approximate the intrinsic distance to the center by a smooth function $g$ with error $<\gamma$, and $|\nabla g|\le 2\Lambda$. This can be done locally by convolution and a locally finite smooth partition of unity. On each small patch choose the oscillation of the positive $\Lambda$ within a factor $3/2$, since the distance is locally Lipschitz with gradient at most $\Lambda$ almost everywhere. Choose the individual uniform approximation errors smaller than $\gamma$ and small enough that the sum of the products of these errors with the partition gradients is at most $\Lambda/2$ pointwise, by a summable allocation on relatively compact patches. Use $B=\{g<\rho\}$ in the $2t$ ball for $2\gamma<\rho<t-2\gamma$. Only regular values with $\int_\Gamma\Lambda\,dl<\infty$ are needed. Almost every level has these properties by Sard's theorem and the coarea formula, since $\int\Lambda^2$ is finite there.

First, the Euclidean area of $B$ is at most a constant times the square of the ordinary length of $\Gamma$. In either of the two prescribed directions, every line meeting $B$ meets $\Gamma$. Indeed an open interval of intersection with $B$ has length at most $s/2$, with the whole interval in the small $V$ range. From any of its points we have enough slack for both subsegments. If neither end is on $\Gamma$, both must be contacts by the continuation assumption. An endpoint interior to the reached open set cannot be on the outer intrinsic $2t$ sphere since $g$ is within $\gamma$ of the distance. This contradicts the segment hypothesis. Thus the width of each orthogonal projection, in the sense of one-dimensional measure, is at most the length of $\Gamma$. Taking the two projections as linear coordinates proves the area bound, with constant controlled by the angle.

For the other term in (7) we use
$$
                   \int_B J_0=\int_\Gamma U\,dV ,                 \tag{9}
$$
with positive boundary orientation. To justify the omission of all boundary contributions outside the fluid, let $\eta$ be a smooth cutoff in $g$ supported below $3t/2$, equal to a constant at low levels, with $0<\gamma<t/8$. Then
$$
                         \int d(\eta U)\wedge dV=0 .              \tag{10}
$$
Indeed slice by regular levels of $V$ inside the $2t$ ball using coarea. The integral is the integral of the tangential derivative of $\eta U$ on the oriented level curves. Absolute integrability follows from (7) and $|\nabla g|\le 2\Lambda$. For almost every such level the portions of its curves where $g<3t/2$ have finite total $\Lambda$ length, since $\int\Lambda|\nabla V|$ is finite. On a closed curve the integral of the derivative is zero. On each open piece ending where the cutoff is zero the endpoint value is zero. At an end staying in the cutoff region with nonzero limiting product, the curve has finite length and its $V$ stays in the small range. A late point admits the short access above, so the remaining tail stays within the allowance. A limit in the fluid would give a continuation of this regular level; a contact has a subsequence with $U\to0$. Thus no nonzero endpoint term occurs. Limits of the products exist on the open pieces by integrability of their tangential derivatives. This proves (10). Now approximate the indicator of the sublevel by cutoffs in (10) and apply coarea in $g$ at Lebesgue points of the boundary integral to obtain (9) for almost every $\rho$.

On each closed curve of $\Gamma$ subtract a constant from $U$ in (9) to bound its contribution by the square of its $\Lambda$ length. On an open component the two limiting values of $U$ are zero, by the same finite-length argument and the contact hypothesis. Its contribution has the same bound. Summing over the components and using (1) and the Euclidean estimate, with $10t/s\ge1$, gives (8).

Put $M(\rho)=\int_B\Lambda^2$. Coarea gives $M'(\rho)\ge\frac12\int_\Gamma\Lambda\,dl$ almost everywhere; any singular part of the monotone increase only helps. Since $M$ is positive above $2\gamma$, (8) gives $(\sqrt M)'\ge c$ almost everywhere. Integrate and let $\gamma$ decrease to zero. The intrinsic ball of radius $t$ has area at least $c't^2$ in (7).

## 4. Conclusion

Take at least $b_1/(10t)$ centers with $|V|$ separated by $3t$ on the transition. Their intrinsic balls of radius $t$ are disjoint. The lower bounds give a total area at least $c b_1 t$. On the other hand they are all in the physical disk of radius $2s$ about the start, with $h\ge1/2$ and $\chi=1$. Using (1), (2), (5) and the uniform bound on $u$ gives
$$
          c b_1 t\le C t^2+C\big((\log J)^{-1}+J^2s^2/r^2+s^2\big).
$$
Choose $t$ small, then $J$ large and then $s$ small, a contradiction. This proves the lemma.

**What worked.** The stream integral is conserved along the divergence-free flow even when it changes around loops. This permits an energy test with a length penalty. Two directions of forbidden segments give the relative area estimate for the base plane, and a single zero field removes the boundary term in the other two coordinates.

**Where this stops.** The segment and access assumptions must be proved in a scattering application. The integral in (2) cannot in general be taken as a single-valued coordinate. [Checks](check_free_zero_energy.py) test the flux, the length penalty on loops, and the two-projection bound.

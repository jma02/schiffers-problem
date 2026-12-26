# 355. One fixed plane wave has arbitrarily large finite lists

## Verdict and precise statement

Lean proves the lower bound and finiteness together. For every $k>0$, $d\in S^1$ and positive integer $q$, [Schiffer.problem_one_many](../../verification/lean/ProblemOneMany.lean) constructs a nonzero complex far-field pattern $F$, a single function $u$, and open obstacles $D_T$ indexed by $T\subseteq\{1,\dots,q\}$. They satisfy

$$
 D_S\subseteq D_T\ \Longleftrightarrow\ S\subseteq T,\qquad
 2^q\le |\mathcal L_{k,d}(F)|<\infty.
$$

All the constructed obstacles are nonempty bounded open subsets of the plane with one-sided $C^2$ boundary and connected exterior. The material can be disconnected. The restriction of $u$ to each exterior solves the Helmholtz equation with the prescribed incident wave, vanishes on that obstacle's boundary and satisfies the Sommerfeld condition and uniform far-field expansion. The [field definition](../../verification/lean/WaveClassical.lean) leaves values inside the obstacle immaterial.

[Schiffer.Incidence.unbounded_fibers](../../verification/lean/ProblemOneMany.lean) gives the corresponding statement about the forward map on its domain of solvable solids. Its output is a complex function on the unit circle. For every prescribed $k,d$ and integer $n\ge0$ some nonzero output has more than $n$ preimages. Its list is finite. The pattern, array size and spatial scale can depend on $n$.

## Argument and dependencies

Work at unit wave number. At a single central site, [the moving-wall equations](../../verification/lean/OneWaveSite.lean) give a residual $G(c,p)$ depending on the central outgoing coefficients $c$ and a regular incoming wave $p$ in a disk of radius $L$. The derivative in $c$ is onto at a reference solution $(c_*,p_*)$. Every nearby exact zero gives two strictly nested analytic walls on which the total field vanishes.

[Simultaneous feedback](../../verification/lean/OneWaveManyFeedback.lean) gives a tolerance $\delta>0$ for $q$ copies of these equations with the maximum norm. Whenever $\|b-\mathbf p_*\|<\delta$ and $\|T\|<\delta$, the equations

$$
 G(c_i,b_i+(Tc)_i)=0,\qquad i=1,\ldots,q,
$$

have a common solution near the reference. Here $\mathbf p_*$ repeats the reference input at every site. The tolerance is chosen before the physical perturbations.

1. [Direct returns](../../verification/lean/OneWaveManyDirect.lean) cost less than $\delta/2$ in operator norm when the sites are sufficiently far apart. Each row omits its own emitter. Restricting a regular solution on a larger disk to all reporting disks has norm at most one.
2. [One angular average](../../verification/lean/OneWaveManyTarget.lean) approximates the reference input to within $\delta/2$ at every site. Its density sums the translated reference densities. Decay of each translated average controls its effect at other sites.
3. [One finite array](../../verification/lean/OneWaveManyArray.lean) approximates that average on the larger disk to strictly less than $\delta/2$ under the original plane wave. Its return operator on the entire tuple of outgoing coefficients also has norm strictly less than $\delta/2$. This is the same system of disks in both estimates.
4. [Combine the fields](../../verification/lean/OneWaveMany.lean) by adding the direct and array returns. Both tolerances are met, so the simultaneous equations hold exactly. On the $i$-th disk the sum over $j\ne i$ plus the local $i$-th emitter is the global sum. The scattered field used in this identity enforces the zero values on the array.
5. [Install the walls](../../verification/lean/OneWaveManyInstall.lean) and [scale the open obstacles](../../verification/lean/OneWaveManyOpen.lean). A point between the two walls at a site detects its choice independently of every other site. This [proves the inclusion equivalence](../../verification/lean/OneWaveManyOrder.lean). The direction is fixed by $\theta=\arg(-d)$ and spatial coordinates by $x\mapsto kx$. The measured amplitude scales by $k^{-1/2}$.
6. [The public theorem](../../verification/lean/ProblemOneMany.lean) restricts the field of the least constructed obstacle to each larger exterior. Exterior agreement for nested matches gives the boundary values. Nonemptiness rules out a zero measurement. The [finite-list theorem](../../verification/lean/WaveOpenObstacle.lean) bounds the full fiber.

## Checks, limitations and remaining question

- At $q=1$ the direct sum is empty. At $q=2$ the two singletons give incomparable obstacles between the least and greatest constructed choices. The empty subset leaves all the small central pieces.
- A separate review checked the obstacle class against the original problem, the field definition, spatial scaling, and restriction of the observation to the unit circle. An independent construction of the point witnesses strengthened injectivity to an order embedding. Fresh compilation and kernel replay passed for 5,668 declarations in the 267 registered modules. The only axiom dependencies are `propext`, `Classical.choice` and `Quot.sound`.
- Solving $q$ isolated scattering problems and taking the union would omit the direct terms and the response of the disks to those terms. Approximate zeros fail to give equality of complex observations. The simultaneous solve addresses both issues.
- The order embedding alone does not show that every match occurs in the family. The [exact-count manuscript](../../counterexample/one_wave_exact_count.tex) has additional arguments to exclude extra walls. In particular, a simple outer reference root need not be the next root. Even a zero-free shell says nothing about other bounded chambers beyond the largest choice. The remaining question is how to certify those exclusions for the physical array.
- This result formalizes the many-site construction in the existing [companion paper](../../counterexample/one_wave_construction.tex). No claim of literature priority is made. Forward existence on every possible obstacle and the problem for two fixed incident directions are separate questions.

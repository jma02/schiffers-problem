# How many small components does a vanishing trace require?

Use the [annular comparison](vanishing-traces-on-the-critical-circle.md) at unit wavenumber. Write $S_p$ for the circle of radius $p=b^2/a$ and $B_L$ for a fixed larger disk. For closed common material $C\subset B_L$ put
$$
     T(C)=\sup_{f\ne0,\ f=0\ {\rm a.e.\ on}\ C}
      \frac{\displaystyle\int_{S_p}|f|^2\,ds}
           {\displaystyle\int_{B_L}(|\nabla f|^2+|f|^2)\,dx},
                     \qquad f\in H^1(B_L).                         \tag{1}
$$
This is the **square** of the trace norm. By [Theorem 1 there](vanishing-traces-on-the-critical-circle.md), exact matches for two prescribed nonopposite directions near the indicated annulus require $T(C_n)\to0$. The same is true for opposite directions with at least one pattern bounded away from zero. The fixed clearance and enclosing ball assumptions in that theorem apply. The estimates below for (1) itself use no scattering assumptions.

**Theorem.** Suppose $T_n=T(C_n)\to0$ and $C_n$ is covered by $N_n$ disks of positive radii $r_{nj}$ with $\ell_n=\sum_j r_{nj}\to0$. Then
$$
                 \liminf_n\frac{N_n T_n}{\log(1/\ell_n)}\ge p .      \tag{2}
$$
The constant is sharp. If $C_n$ consists of $N_n\to\infty$ equal disks of radius $\ell_n/N_n$ centered at equal arc spacings on $S_p$, and $\log(1/\ell_n)=o(N_n)$, then
$$
                 T_n=(p+o(1))\frac{\log(1/\ell_n)}{N_n}.          \tag{3}
$$
For arbitrary covers in (2), let $x_{nj}$ be their centers. For every continuous nonnegative function $\varphi$ compactly supported in $B_L$,
$$
  \liminf_n\frac{2\pi T_n}{\log(1/\ell_n)}
                 \sum_j\varphi(x_{nj})\ \ge\ \int_{S_p}\varphi\,ds. \tag{4}
$$
Hence attaining equality in the limit in (2) forces the empirical center measures to converge to uniform probability on $S_p$.

For a match with common components of total perimeter $P_n\to0$, one can use one covering disk per component and replace $\ell_n$ by $P_n$ in (2) and (4). Indeed a closed connected smooth solid is covered by a disk centered at any one of its points of radius the length of its outer boundary. The outer boundary encloses the solid and bounds its diameter. Use the full perimeter of each component as its disk radius.

In particular the [exponential approximation with four rows](four-rows-in-one-ball.md) uses at most $C_0 n$ disks of total perimeter at most $e^{-c_0 n}$. With both prescribed directions fixed and nonopposite, **no rearrangement** retaining those two bounds, the fixed clearance and ball, and convergence of the central walls to the prescribed circles in $C^2$ can achieve equality of both patterns for arbitrarily large $n$. An exactly matching sequence with that perimeter would need a component count growing faster than $n$, even locally in each fixed open neighborhood of an arc by (4). In the opposite case the same reasoning uses the nonvanishing condition on one limiting pattern. For the exponential resource bounds alone the [bounded cutoff theorem](two-bounded-fields-exclude-the-critical-circle.md) also excludes opposite directions regardless of the patterns.

## 1. A lower bound for arbitrary arrangements

Drop the index $n$. Put $M=\log(1/\ell)$, $\delta=e^{-\sqrt M}$. For large $M$, enlarge each radius $r_j$ to $s_j=\delta r_j/\ell$. Take $\chi_j$ equal to one up to $r_j$, linear in log radius from one to zero on $[r_j,s_j]$ and zero beyond. Thus
$$
       \int_{\mathbb R^2}|\nabla\chi_j|^2=\frac{2\pi}{M-\sqrt M},
                  \qquad \sum_j s_j=\delta .                       \tag{5}
$$
Let $\chi=\max_j\chi_j$. Its squared gradient is at most the sum of the individual squared gradients almost everywhere by the Sobolev maximum rule. The part of $S_p$ meeting the enlarged disks has length $O(\delta)$ since each disk of small radius $s$ cuts an arc of length at most $C s$. The function $1-\chi$ is admissible in (1). We get
$$
                2\pi p-O(\delta)
         \le T(C)\left(\pi L^2+\frac{2\pi N}{M-\sqrt M}\right).      \tag{6}
$$
This proves (2).

For (4) we localize the test without assuming a bound on $NT/M$. For a nonnegative continuous $\varphi$ as in the theorem and any $\epsilon>0$, choose smooth $g\ge0$ supported in $\{\varphi>\epsilon\}$ with
$$
                        g^2\le(\varphi-\epsilon)_+
$$
and approaching $\sqrt{(\varphi-2\epsilon)_+}$ in uniform norm as closely as desired. Such functions follow by mollifying the latter square root on a sufficiently small scale and using uniform continuity of $\varphi$. Extend $\varphi$ by zero. For large $n$ the supremum of $g^2$ on each enlarged disk is at most $\varphi(x_j)$. Testing with $g(1-\chi)$ and using the triangle inequality for the norm thus gives
$$
 \left(\int_{S_p} g^2\,ds-O_g(\delta)\right)^{1/2}
     \le \sqrt{T(C)}\|g\|_{H^1(B_L)}
        +\left(\frac{2\pi T(C)}{M-\sqrt M}\sum_j\varphi(x_j)\right)^{1/2}.
$$
One may replace the expression inside the left square root by its positive part. Pass to the lower limit, approximate the indicated square root and send $\epsilon$ to zero. This proves (4). Under equality in the limit in (2), (4) gives the asserted convergence since both limiting total masses are one. In detail, use one compactly supported bump equal to one around $S_p$ to exclude mass escaping the disk, then apply the inequality to nonnegative continuous tests and their complements on that compact region.

## 2. An arrangement attaining the bound

Put $d=2\pi p/N$, $r=\ell/N$ and $s=d/8$. For all large $n$ all $B_s(x_j)$ are disjoint. Write $I_j$ for the arc of length $d$ centered at $x_j$, partitioning $S_p$ up to endpoints. Denote by $m_j$ the mean of $f$ on $\partial B_s(x_j)$. Since $f$ vanishes on the disk of radius $r$, radial integration and Cauchy–Schwarz give
$$
                         |m_j|^2\le
                   \frac{\log(s/r)}{2\pi}\int_{B_s(x_j)}|\nabla f|^2 .
$$
Also
$$
             \int_{I_j}|f-m_j|^2\,ds
                   \le C d \int_{B_d(x_j)}|\nabla f|^2 .             \tag{7}
$$
Indeed scale the disk of radius $d$ to unit size. Subtract its area mean. The ordinary Poincaré inequality bounds the resulting $H^1$ norm by the gradient norm. Apply the trace inequality on the circle of radius $1/8$ and on the rescaled arc. The latter lies in the half disk and is a graph over its tangent with uniformly bounded slope for large $N$, so normal integration on a fixed rectangle gives a uniform trace constant. This bounds the difference of the two means and proves (7) after scaling.

The disks of radius $d$ have bounded overlap, by the chord length formula. The triangle inequality on the disjoint arcs now yields
$$
          \|f\|_{L^2(S_p)}
                \le\left(\sqrt{\frac{d\log(s/r)}{2\pi}}+C\sqrt d\right)
                        \|\nabla f\|_{L^2(B_L)} .
$$
As $\log(s/r)=\log(1/\ell)+\log(\pi p/4)$, this gives the upper bound in (3), in particular $T_n\to0$. Apply (2) for the lower bound. $\square$

**What worked.** Enlarging all disks by the same factor keeps the cost per component fixed even for disks of very different sizes. The matching upper estimate comes from subtracting the mean on one small circle per arc.

**Limit.** Formula (3) is sharp for the trace requirement only. It does not construct a pair giving identical far fields. In fact the [equal-disk theorem](opposite-incidences-at-all-layer-radii.md) excludes the displayed equal-disk rows for the central comparison. The [checks](check_trace_cost.py) test the energy constant, the equal-spacing scales and the lower estimate on a nonuniform cover.

# One passage through the surrounding material

Work at $k=1$ in the planar sound-soft problem. Let $a<b$ be the [order 1 and 20 crossing](two-prescribed-annulus.md) and put $p=b^2/a=34.47097\ldots$. Compare the configurations
$$
                   K_n\cup C_n,\qquad W_n\cup C_n .
$$
Use closed solids with $C^2$ boundaries and connected exteriors. The two central radial graphs tend in $C^2$ to radii $a,b$, respectively. Assume $C_n$ lies in $b+\delta\le |x|\le R$ with fixed $\delta>0$ and $R>p$.

**Theorem.** Let $P$ be a fixed connected open subset of $\{|x|>a\}$ meeting both $|x|<p$ and $|x|>R$. On each compact part of $P$ assume there exist real cutoffs equal to one on the common material there, bounded in $H^1(\mathbb R^2)$ and tending to zero in $L^2(\mathbb R^2)$. For instance, suppose the material in a fixed neighborhood of a curve joining those two regions can be covered by disks with radii tending uniformly to zero and with
$$
                     \sup_n\sum_j 1/\log(1/r_{nj})<\infty .         \tag{1}
$$
This is a sufficient condition for the cutoff hypothesis. There is **no condition of this kind outside the passage**.

If $R\le p+\pi$, then for every sufficiently large $n$ any two distinct prescribed incident directions distinguish the configurations. The directions can depend on $n$ and can be exactly opposite. The passage can wind, be arbitrarily narrow, and contain material with positive limiting capacity. In particular the result applies with $R=37.6$ since $34.46<p<34.48$ by the [crossing intervals](check_center_value.py). For general $k$ use coordinates $kx$.

Here is a version allowing larger $R$. Define the real space
$$
 \mathcal V=\{v\in H^1(\mathbb R^2;\mathbb R):
     v=0\text{ a.e. outside }\{p<|x|<R\}\setminus P\}.
$$
If matches persist, $\mathcal V$ contains a nonzero function satisfying
$$
                    \int|\nabla v|^2\le \int |v|^2.                \tag{2}
$$
For pairs bounded away from opposition it must contain a subspace of dimension **three** on which (2) holds. These necessary conditions allow tests based on the shape of the region left outside $P$. We give explicit ones below.

## 1. From matching fields to functions supported outside the passage

Suppose both full complex far fields agree for each $n$. Pass to subsequences, also taking limits of the two directions. The [early contact lemma](high-angular-orders-and-arbitrary-surrounding-material.md), Lemma 2, applies since $Z_1,Z_{20}$ have no simultaneous zero in $b<r<p$ by [the radial test](weak-obstacles-at-every-exterior-radius.md), Section 2. In any chosen Hausdorff limit of $C_n$, all except at most countably many rays are clear up to but excluding $p$ after leaving the central solids. This statement uses neither a bound on the patterns from below nor any condition on the distribution of the common material. In particular the limiting material has area zero in $b<|x|<p$. Empty arrays cannot persist by the same lemma.

Use the four-dimensional real span of the measured total fields on the smaller configuration, with norm on $\Omega_n=\operatorname{int}W_n\setminus K_n$. Use zero extension on the material. We choose a real subspace of measured combinations of dimension $d\ge2$ with the following property: in a fixed choice of coefficient coordinates every convergent sequence of unit coefficient vectors gives, on a subsequence, a nonzero smooth limit in the far exterior. This is an assertion about the fields **before** normalization on $\Omega_n$.

* The two quadratures of the first wave suffice for $d=2$. Their limiting incident combinations are nonzero sinusoids. Use the [uniform exterior estimate](unrestricted-planar-enclosure.md), Theorem 2, and interior compactness outside a large disk. The scattered limits decay.
* For nonopposite limiting directions use $d=4$. When the limits are distinct the four real incident terms are independent modulo decaying fields by averaging their squares. If the directions coalesce use the first wave and the angular divided difference as in [the divided difference proof](continuation-across-one-inner-arc.md), Section 1. That proof gives exterior compactness and the required independence also for these coefficients.
* More generally $d$ can be the real dimension of the limiting exterior span after extraction. For opposite limits this gives $d\ge3$ if at least one limiting scattered field is nonzero, by [the rank argument](three-real-fields-near-the-crossing.md), Section 1. Take a fixed coefficient subspace on which the limiting map is injective.

For each $n$ let $T_n$ be restriction of this space, with gap norm, to $L^2(B_L)$ for a fixed sufficiently large $L>R+2$. The gap norm is nondegenerate by independence and continuation. In order of increasing singular value, the second singular value of $T_n$ tends to infinity. Otherwise the first two right singular vectors on a subsequence would give two gap-normalized rows bounded on $B_L$. This contradicts [the two-field theorem](two-bounded-fields-exclude-the-critical-circle.md), Theorem 2. In its formulation with every fixed disk, bounds outside $B_L$ follow here as well: take $L$ large enough to include an open annulus of smooth exterior convergence. The limiting functions for the chosen coefficient basis are independent there, so bounds on $B_L$ bound the coefficients and hence the fields on all farther compact regions.

Take the last $d-1$ singular vectors, renormalized to be orthonormal on $B_L$. Each resulting field $v_n$ has gap norm tending to zero. Their coefficients stay bounded by the same exterior annulus argument. They have local uniform $H^1$ bounds on the whole plane by the cutoff energy inequality, since they have $L^2$ bounds on $B_L$ and on larger disks, and vanish on the material. Take simultaneous weak local $H^1$ and strong local $L^2$ limits $v$. They are still orthonormal on $B_L$.

Each limit vanishes a.e. on $|x|<p$. In the central solid this follows from zero extension and in the gap from the small gap norm. On each ray given by the early contact lemma, compact portions strictly before $p$ in the central exterior have clear access from the gap. Interior estimates and continuation along the ray give zero on each such portion. The exceptional angles have measure zero.

In $P$ use [propagation with bounded cutoff energy](bounded-energy-cutoffs-for-surrounding-obstacles.md), Sections 1–2. The limiting function vanishes on a nonempty open subset, hence throughout $P$. The local cutoff assumption suffices since the annuli used for each propagation step are compactly contained in $P$. Take one cutoff sequence for a compact neighborhood of such an annulus. The central solid is eventually absent there. This argument can be applied on successive disks, without requiring a common limiting measure for different disks. The disk covering (1) supplies the cutoffs by the logarithmic maximum construction in that proof. By free continuation from $P\cap\{|x|>R\}$ the limit vanishes throughout $|x|>R$. It therefore belongs to $\mathcal V$.

Finally take any fixed real combination of these $d-1$ limits and the same combination $v_n$ of the approximating fields. Test the Dirichlet equation with $\chi^2 v_n$ for a fixed smooth cutoff supported in $B_L$, identically one on $B_{R+1}$. Then
$$
       \int \chi^2 |\nabla v_n|^2
             =\int\chi^2 |v_n|^2-2\int\chi v_n\nabla\chi\cdot\nabla v_n.
$$
The last term tends to zero by strong $L^2$ convergence to zero on the support of $\nabla\chi$ and the gradient bound. Weak lower semicontinuity gives (2). Thus a whole $(d-1)$-dimensional subspace satisfies (2).

## 2. The thickness estimate

Let $w(r,\theta)=\sqrt r\,v(r,\theta)$ for $v\in\mathcal V$. The traces at $p,R$ vanish by zero extension. Integration by parts in $r$ gives
$$
 \int|\nabla v|^2
      =\int_p^R\int_0^{2\pi}
        \left(|w_r|^2+\frac{|w_\theta|^2-|w|^2/4}{r^2}\right)
                                                        d\theta\,dr .      \tag{3}
$$
Also $\int |v|^2=\int_p^R\int_0^{2\pi}|w|^2\,d\theta\,dr$. Every intermediate circle meets $P$ in a nonempty open subset, by connectedness, the two end conditions and openness. For almost every $r$ the one-dimensional $H^1$ representative vanishes there. Cutting at a zero and using the Dirichlet inequality on an interval of length $2\pi$ gives
$$
                     \int |w_\theta|^2\ge\tfrac14\int |w|^2
$$
at that radius, strictly if the slice is nonzero because it vanishes on an open arc. This cancels the negative term in (3) even for a winding passage. The radial Dirichlet inequality now gives, for every nonzero $v\in\mathcal V$,
$$
                  \int|\nabla v|^2>
                        \frac{\pi^2}{(R-p)^2}\int|v|^2 .
$$
This excludes (2) including equality of the width with $\pi$.

**Further tests.** If the angular gaps outside $P$ on each intermediate circle have length at most $\ell\le2\pi$, the lower bound with a weak inequality improves to
$$
                    \frac{\pi^2}{(R-p)^2}
                                  +\frac{(\pi/\ell)^2-1/4}{R^2}.
$$
Here one can take $\ell$ bounding the component lengths of the closed angular complement. On each nonzero slice use the interval inequality on the open set where its continuous representative is nonzero. Even a wide annulus is excluded if this displayed number exceeds one.

If the entire possible support is confined to one fixed angular sector of width $\ell<2\pi$, use the sine basis of that sector and the radial interval. For this test the sector is fixed in angle throughout $p<r<R$. All traces on its sides are zero. The quadratic form in (3) bounds from below the diagonal form in the product sine basis with entries
$$
                   \left(\frac{i\pi}{R-p}\right)^2+
                   \frac{(j\pi/\ell)^2-1/4}{R^2},
                            \qquad i,j=1,2,\ldots .
$$
Indeed after the angular expansion each angular coefficient before division by $r^2$ is nonnegative, so replace $r$ by $R$ before the radial expansion. At least $d-1$ entries must be at most one, or some nonzero vector in the subspace is orthogonal to all such basis functions, contradicting (2). For example if $R=p+3.2$ and $\ell=\pi/4$, only the entry $(1,1)$ can be at most one. This excludes all pairs bounded away from opposition and any opposite limiting pair with at least one nonzero limiting pattern.

**What worked.** The first-contact argument clears the inner side of the critical circle up to a set of area zero. One passage then carries vanishing to the far exterior. The remaining fields would have to fit in the part of the annulus outside that passage. The angular Dirichlet inequality is important at the endpoint $R=p+\pi$.

**Limit.** A passage with the stated cutoff bound need not exist, for example for an increasingly dense opaque ring. The two central walls must also be near the specified crossing and stay separated from the common material as stated.

[Checks](check_one_passage.py) test the radial identity, the endpoint and the sector counts. They concern the elementary estimates in Section 2.

# Varying all residues by one factor

The [rational image theorem](rational-images-of-several-disks.md) gives a deterministic result in one real parameter. No change of the parameter disks, the pole sites, or the ratios between residues is needed.

Let $G$ be the exterior of $m\ge2$ disjoint closed disks and
$$
                f(z)=az+b+h(z),\qquad
                h(z)=\sum_{j=1}^N\frac{r_j}{z-t_j},\qquad ar_j\ne0 .
$$
Suppose $f$ is regular and injective on the closed exterior, and the distinct $t_j$ satisfy only the first pole hypothesis of that theorem. In detail, they are in open reflected tiles of finite depth. Their projections and those of the conjugate poles are all distinct on the doubled exterior and different from the infinities. No assumptions on the derivatives at the disk centers, on longer lists, or on neighbor values are needed.

**Theorem.** Put
$$
                  f_s(z)=az+b+(1-s^2+i s)h(z),\qquad s\in\mathbb R .       \tag{1}
$$
Among the parameters where $f_s$ is regular and one-to-one on the closed exterior, all but a countable set give the following simultaneous conclusion. At **every** $k>0$ and for **every** two prescribed distinct directions, including opposites, the two complex far-field patterns determine the solid with exterior $f_s(G)$ against every admissible planar sound-soft competitor. The hypotheses on the closed exterior hold throughout an interval about $s=0$.

For any $K<\infty$ the possible exceptions for $0<k\le K$ form a finite set on each compact interval avoiding zeros of the first coefficients $v_1(s)$ of the rational image theorem. The latter zeros form a finite set. In particular, if all $v_1(0)\ne0$ then **every sufficiently small nonzero real $s$** works simultaneously on this whole band. The directions do not have to be separated by any given angle.

## 1. The geometric tests

Write $u=1-s^2+i s$. It has no real-parameter zeros. Small $s$ preserve the exterior conditions by uniform approximation with derivatives on a collar in the sphere. In fact in a sufficiently small local disk the variation of the derivative in regular coordinates is less than half its central modulus, also for sufficiently close maps. Integrating on straight segments then gives local injectivity. At infinity use reciprocal coordinates. Pairs outside these neighborhoods remain separated by compactness.

The four real functions
$$
             1,\quad\Re u,\quad\Im u,\quad |u|^2=1-s^2+s^4               \tag{2}
$$
are linearly independent polynomials. A nonzero real linear combination has at most four real roots. We use this even if testing the auxiliary choice $u=0$ would remove all poles.

For a fixed reduced list the final parameter point at infinity and the derivative of the list in the reciprocal starting parameter are independent of $u$. The derivative of the reciprocal inverse exterior coordinate at physical infinity equals $a$ or $\bar a$, also independent of $u$. Thus the first physical coefficient $v_l$ after any $l$ steps is affine in $u$ or in $\bar u$, according to the terminal plane. In particular $|v_1|^2$ and $|v_l|^2-|v_1|^2$ for $l\ge2$ are real linear combinations of (2). At the auxiliary choice $u=0$ the first is positive and the second is strictly negative by contraction of a circle inversion on each different disk, with equal absolute affine scales in the two planes. Neither polynomial is identically zero. The tests therefore fail at only countably many $s$ over all lists, and at only finitely many for the first steps.

On a compact interval avoiding the first-step zeros, $\min|v_1|$ over all steps and parameters is positive. The derivative estimate (6) of the rational image theorem is uniform on this interval. Indeed the parameter images approach the limit set geometrically and the poles stay fixed off it. On a fixed neighborhood of that set the derivatives of all the maps in (1) and their conjugates stay bounded, and finitely many short lists give only finitely many more evaluation sites. Thus all sufficiently long lists satisfy the strict comparison uniformly.

For each pole, its neighbors are distinct finite parameter points. They belong to distinct tiles in the opposite plane by the tree description in the rational image theorem. The difference of their physical values is affine in $u$ or $\bar u$, nonzero at $u=0$. This gives only finitely many further exceptions.

## 2. Uniformity over frequencies

Fix a finite pole $t_j$ of the first map and let $P$ be a step to the opposite plane. In the expansion of the neighbor in the reciprocal large physical coordinate the coefficient is
$$
 c_B(s)=u r_j P'(t_j)
                 \big(\bar a+\bar u\,(h^\#)'(P(t_j))\big)
            =A u+B|u|^2,\qquad A\ne0 .                                   \tag{3}
$$
Here $h^\#(z)=\overline{h(\bar z)}$. The step is finite and has nonzero derivative since $t_j$ does not project to an infinity. For a pole in the opposite plane the formula is conjugated.

For each $\nu\in\mathbb Z+1/2$ the entire function $\Phi_\nu$ in (4) of the rational image theorem equals one at zero, so the union of all their zero sets is countable and omits zero. For one such zero $w$, the equation
$$
                     -k^2 c_B(s)/4=w
$$
at **any** real $k>0$ requires $\Im(\bar w c_B(s))=0$. This last polynomial is not identically zero by (2)–(3), since the two coefficients from $Au$ could vanish together only if $\bar w A=0$. The same holds for the conjugate formula. This proves countability of the additional exceptions and hence the first assertion.

On a compact parameter interval and $0<k\le K$ it suffices to consider $w$ in a fixed bounded disk by (3). Only finitely many such zeros occur. Indeed in the series for $\Phi_\nu$ the $j$-th term is bounded in modulus by $(2|w|)^j/j!$ and for fixed $j>0$ tends to zero as $|\nu|\to\infty$. Thus the functions tend uniformly to one on the disk. The remaining finitely many have isolated zeros. This proves the assertion on a bounded band.

**What worked.** The quadratic multiplier separates all four coefficients in (2). A real multiplier alone could keep (3) on the same ray as a zero while $k$ varies. The [checks](check_common_residue_factor.py) verify both separations by exact polynomial coefficients.

**Scope.** The conclusion holds along a family through the given map. It does not transfer injectivity to an exceptional parameter by convergence. In particular the original $s=0$ requires its own argument if the tests fail there. Unlike [approximation on a fixed double](density-with-fixed-exterior-and-prescribed-derivatives.md), this result keeps the given finite poles in the reflected planes and varies only a common factor.

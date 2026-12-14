# Fixed inner components and reflection of the outer wall

This test is for a **fixed pair** of planar obstacles. It does not use a limit, small capacity or a bound on $k$. The method is to continue a zero of the smaller obstacle's total field around a loop. The field picked up on returning is an entire solution. A Green identity tests its source against all the fields that vanish on the two walls.

## 1. Geometric conclusions

Let $W$ be a bounded Jordan domain with real analytic boundary. Compare the two sound-soft obstacles
$$
               A\cup K,\qquad A\cup W,\qquad
         K=K_1\cup\cdots\cup K_m,\qquad \overline K\subset W .
$$
All the $K_j$ are nonempty $C^2$ Jordan domains with disjoint closures. The common part $A$ is any admissible finite collection of components with closure outside $\overline W$, possibly empty. Exteriors are connected. Write $E=\mathbb R^2\setminus\overline{A\cup K}$. Identify the physical plane with $\mathbb C$.

In a neighborhood of $\partial W$ let $S$ be the holomorphic function with $S(z)=\bar z$ on the boundary. It exists by inverting the complexified analytic parametrizations locally and gluing by uniqueness. The map $z\mapsto\overline{S(z)}$ reflects the inside of a sufficiently small collar to the outside. The following test can use a larger region.

Suppose $S$ continues as a single-valued holomorphic function on a connected open neighborhood $G$ of $\partial W$ and that
$$
          z\in G\cap W\quad\Longrightarrow\quad
                   \overline{S(z)}\in\mathbb C\setminus\overline{A\cup W}.
                                                                    \tag{1}
$$
We use a component $K_j$ in the test if $\overline K_j\subset G$ and a small surrounding loop in $G\cap W$ can be reached from $\partial W$ through $(G\cap W)\setminus\overline K$. A loop may be taken as a sufficiently close parallel curve outside $\partial K_j$ encircling only $K_j$. Call the set of such indices $I$.

**Theorem.**

1. If all the inner closures are in $G$, $G\cap W$ is connected and $A$ is empty, **even a single prescribed plane wave distinguishes the pair for every $k>0$**. Thus for every fixed $W$ there is an inward collar of positive width depending only on the geometry in which the whole of $K$ cannot be confined for a match. There is no bound on the number of components. They can extend around almost the whole wall. With a common exterior part $A$, agreement under the same geometric hypotheses requires that **$A$ alone already gives the patterns**. It also requires $d(W),d(K_1),\ldots,d(K_m)$ all at least 2 for one wave, or all at least 4 for two waves, with $d$ as defined below.
2. Suppose the full complex patterns agree for two distinct directions chosen in advance, including the antipodal case. Write $d(B)$ for the real Dirichlet multiplicity of $k^2$ in a domain $B$, zero if it is not an eigenvalue. Then
$$
                     d(W)\ge\sum_{j\in I}\max(0,4-d(K_j)).        \tag{2}
$$
In particular, even **one** component in the test with $d(K_j)=0$ requires at least four independent Dirichlet eigenfunctions in $W$, independently of how many untested components are farther inside. In the one-wave version replace 4 by 2.
3. Let $N_B^{<},N_B^{\le}$ count Dirichlet eigenvalues below and at most $k^2$, respectively, with multiplicity. Write $\Omega=W\setminus\overline K$. If some $K_j$, tested or not, has $d(K_j)=0$, the two-wave comparison also requires
$$
        N_W^{\le}\ \ge\ N_\Omega^{<}+4+
                       \sum_{j=1}^m N_{K_j}^{\le}
                          +\sum_{j\in I}\max(0,4-d(K_j)).         \tag{3}
$$
All these statements concern the ordinary Dirichlet spectrum of bounded domains. In particular (2) is a condition on the entire domain $W$, separate from the known multiplicity bound on the intervening region $\Omega$.

We prove a more general test below. It allows the reflected path to pass through the gap fluid, to fold, and to follow different branches, provided the graph returns to its original germ. The position of other obstacles matters only along the paths themselves.

## 2. The field after a closed continuation

For $q=1$ or $2$ prescribed distinct directions, suppose the complete complex patterns agree. Use the $p=2q$ real fields $u_\alpha$ given by the real and imaginary parts of the smaller total fields. They vanish on $\partial K$ and $\partial W$ by the boundary condition, Rellich uniqueness and continuation. They are independent in $\Omega$ by [the real independence argument](two-prescribed-eigenspaces.md). Briefly, for nonparallel directions a combination vanishing in an open fluid set vanishes throughout $E$ and its nondecaying plane terms force all coefficients to vanish. For opposite directions a possible combination whose incident terms cancel would make a complex combination of the two outgoing corrections purely imaginary in $E$. A real or purely imaginary outgoing field is zero, so the same complex combination of the incident waves would vanish on $\partial K$. The zero set of a nontrivial combination of the two opposite exponentials is empty or a family of parallel lines. It cannot contain the boundary of a bounded Jordan domain.

List **all** components of $A\cup K$ as $B_j$, with $B_j=K_j$ for $1\le j\le m$. Let $b$ be the total number. The extended fields, zero through the solids, satisfy
$$
     (\Delta+k^2)u_\alpha=\sum_{j=1}^b \nu_{j,\alpha},\qquad
       d\nu_{j,\alpha}=\partial_{\nu_j}u_\alpha\,ds|_{\partial B_j},
$$
where $\nu_j$ points from material into fluid. Define maps into real entire Helmholtz solutions by
$$
       T_j c(x)=\int_{\partial B_j} J_0(k|x-y|)
                        \sum_{\alpha=1}^p c_\alpha\,d\nu_{j,\alpha}(y),
                       \qquad c\in\mathbb R^p .
$$
Here real entire means defined on the full physical plane. These fields have single-valued continuations in both complex coordinates. Their angular densities are
$$
    a_j(c,\theta)=\int_{\partial B_j}e^{-ik\theta\cdot y}
                         \sum_\alpha c_\alpha\,d\nu_{j,\alpha}(y),
                  \qquad\theta\in S^1 .
$$
Indeed $T_j c$ is the average of $e^{ik\theta\cdot x}a_j(c,\theta)$ over $S^1$ by the circular integral for $J_0$. Uniqueness of Fourier transforms of finite measures identifies the field and its density.

Use independent coordinates $z=x_1+ix_2$, $w=x_1-ix_2$. Start on the complexified outer wall at a physical base point. Take a closed path of continuation of the graph $w=S(z)$ in $E\times\{\bar z:z\in E\}$ returning to the original graph germ. Parametrized analytic arcs are sufficient, including at folds, with the zero identities continued from chart to chart. For each $B_j$ put
$$
       l_j=\operatorname{wind}(z,y_j)
                     +\operatorname{wind}(w,\overline{y_j}),
                           \qquad y_j\in B_j .                   \tag{4}
$$
Both integers are constant on the corresponding component. Let $\mathcal L\subset\mathbb R^b$ be the real span of all the vectors $l$ so obtained, allowing different starting points.

For every $l\in\mathcal L$ and every $c$, the following entire field vanishes on $\partial W$,
$$
                                T(l,c):=\sum_{j=1}^b l_j T_j c .    \tag{5}
$$
To verify this for a path, subtract the real fundamental solution $\tfrac14 Y_0(k|x-y|)$ applied to the sources of $u_\alpha$. The remainder is regular on the entire plane by the distributional equation. Its continuation in $z,w$ is single-valued, for example by the regular Fourier series on arbitrarily large disks. The singular part of the kernel is
$$
    \frac{1}{4\pi}J_0\left(k\sqrt{(z-y)(w-\bar y)}\right)
                 \big(\log(z-y)+\log(w-\bar y)\big)
$$
up to an entire function of $(z-y)(w-\bar y)$, by the [order-zero series](https://dlmf.nist.gov/10.8#E2). Thus the field change on return is $i/2$ times (5) for the corresponding combination. Both determinations vanish on the same graph germ. Their difference therefore vanishes on a physical subarc, and then on all of $\partial W$ by real analyticity and connectedness. Linearity gives the full assertion.

## 3. A Green identity and a dimension bound

Write $a(l,c)=\sum_j l_j a_j(c,\cdot)$ and let $h$ be the vector which is 1 on all inner components and 0 on the exterior ones. Then
$$
          \big\langle a(h,c'),a(l,c)\big\rangle_{L^2(S^1)}=0
                \quad(l\in\mathcal L,\ c,c'\in\mathbb R^p).       \tag{6}
$$
Indeed apply Green's formula in $W$ to the zero extension of $\sum_\alpha c'_\alpha u_\alpha$ and the entire solution $T(l,c)$. Both have zero trace on $\partial W$. Thus the integral of (5) against the sum of the inner sources of the first function is zero. Substituting the circular integral gives (6), with normalized angular measure and complex conjugation in the first factor. The densities of real sources obey $a(-\theta)=\overline{a(\theta)}$, so the inner products are real.

In particular if $h\in\mathcal L$, $a(h,c)=0$ for every $c$. By Rellich uniqueness the outgoing single layer from the sum of the inner sources for each complex total field is zero off $\overline K$. Indeed its far field is a fixed nonzero factor times its density on the circle. The total field, reconstructed by adding the outgoing layers for $(\Delta+k^2)u$ to the incident wave with the fundamental solution of the same sign, is therefore the plane wave plus the layers on $A$ alone there. Those layers have the required trace on $A$, so the field is precisely the total field of $A$. When $A$ is empty this contradicts the zero on $\partial W$ since the incident wave never vanishes. For nonempty $A$ the continued fields from $A$ are regular throughout $W$, and vanish on $\partial W$ and on every $\partial K_j$. Their $p$ real components are still independent by continuation from $\Omega$. Hence all the indicated multiplicities are at least $p$.

To get a dimension bound we use two elementary facts.

* The ranges of the $T_j$ form a direct sum. If $\sum_j T_j c_j=0$, the sum of the angular densities is zero and the corresponding sum of outgoing layers vanishes in $E$. Fix $j$. The other layers are regular throughout a neighborhood of $\overline B_j$, so their negative gives a continuation of the $j$-th layer through that body. Gluing to the original $j$-th layer outside gives an entire outgoing solution, hence zero. This gives $a_j(c_j,\cdot)=0$ for each $j$.
* Each rank satisfies
$$
                     \operatorname{rank}T_j\ge p-d(B_j).          \tag{7}
$$
Indeed for $c\in\ker T_j$ the outgoing layer of the corresponding real source on $\partial B_j$ vanishes on the outside, so by continuity its interior field has zero Dirichlet trace. Its imaginary part is zero too, since the imaginary part of the outgoing kernel is a constant times $J_0$ and $T_j c=0$. Thus we obtain a real Dirichlet eigenfunction or zero. The map into that eigenspace is injective. If the layer vanishes on both sides then its distributional source is zero. The combination of total fields has both Cauchy data zero there, hence is zero throughout the connected exterior by zero extension and unique continuation. Independence forces $c=0$.

For any subset $P$ of component indices such that projection of $\mathcal L$ onto those coordinates is surjective,
$$
                 d(W)\ge\sum_{j\in P}\operatorname{rank}T_j .    \tag{8}
$$
Indeed choose vectors of $\mathcal L$ projecting to the individual coordinate vectors in $P$. For each such vector use (5) with coefficients giving a basis of the corresponding $T_j$ range. Independence of the resulting fields follows by projecting any linear relation to the direct summands just proved. Their restrictions to $W$ remain independent by unique continuation. All have zero boundary trace by (5).

For $j\in I$ go from the base point to the loop in Section 1, go once positively round it, and retrace the access path. The $z$ winding is the $j$-th coordinate vector. The $w$ winding is zero on **every** component, since $S$ is holomorphic on the filled small neighborhood bounded by that loop and omits all conjugate material points there by (1). This proves that the $j$-th coordinate vector belongs to $\mathcal L$. Thus (7)–(8) give (2). When all inner closures lie in $G$ and $G\cap W$ is connected, removing these finitely many disjoint closed Jordan domains leaves that region path connected. Detour any intersecting path around the close outer parallels which lie in the region. Hence $h\in\mathcal L$ by summation, proving the first assertion. The geometric collar follows by using local reflection across $\partial W$ and compactness.

Finally, take the span of the Dirichlet eigenfunctions of $\Omega$ and of all $K_j$ with eigenvalues at most $k^2$, extending by zero to $W$. The supports have disjoint interiors between domains, so the form $\int_W(|\nabla f|^2-k^2|f|^2)$ is nonpositive on this space. If $d(K_j)=0$ for even one inner component, the space meets the $k^2$ eigenspace of $W$ only at zero. Indeed a vector in the intersection has zero trace on the component and solves the equation inside, hence vanishes there and throughout $W$. Adjoin that full eigenspace of $W$. The form stays nonpositive since its pairing with an eigenfunction at $k^2$ vanishes on $H^1_0(W)$. Counting dimensions and using the $p$ independent gap solutions gives
$$
        N_W^{\le}\ge N_\Omega^{<}+p+\sum_{j=1}^m N_{K_j}^{\le}
                                        +d(W).
$$
This and (2) prove (3).

### A noncircular example with a large accessible region

Identify the plane with $\mathbb C$ and take $f(t)=a(t+t^2/10)$, $a>0$, $W=f(\{|t|<1\})$ and $A$ empty. The map is one-to-one on $|t|<2$ since the difference factors as $a(t-s)(1+(t+s)/10)$. On $1/2<|t|<2$ use
$$
                 S(f(t))=a(1/t+1/(10t^2)).
$$
The reflected point is $f(1/\bar t)$, outside $\overline W$ when $1/2<|t|<1$. Thus **every** finite union of disjoint Jordan solids with closures inside $f(\{1/2<|t|<1\})$ is distinguished from $W$ by one wave, for any scale $a$ and any frequency. Here and throughout, the solid boundaries are $C^2$. This condition constrains the location of the material. It does not require the diameter of $K$ to be small in wavelengths.

For example take inner disks in parameter space centered at $3/4$ and $3i/4$ with radii $1/20$, and use their images as the two components. Going around one center at radius $1/10$ gives the corresponding coordinate vector in (4). On the other hand the parameter circle $|t|=1$ gives zero in (4), as it must. The second winding for a component centered in parameter space at $s$ is the winding of
$$
                  a(1/t-\bar s)(1+(1/t+\bar s)/10).
$$
There is one zero inside the unit circle and a double pole at zero, while neither small test circle encloses a zero or a pole.

**What worked.** Closed continuation paths give entire solutions whose angular densities satisfy the exact orthogonality (6). The individual inner components can be tested separately using (8), even if deeper components cannot be reached. The [checks](check_reflection_winding.py) illustrate the winding signs and the dimension calculation.

**Limit.** A return path with useful winding is a geometric condition. Following just the real boundary gives opposite windings that cancel. For an inner component occupying the central part of the domain the reflection may leave the fluid or enclose material in its second coordinate. With shared exterior obstacles, even vanishing of every inner radiation term leaves the possibility that the exterior part already matches the larger obstacle.

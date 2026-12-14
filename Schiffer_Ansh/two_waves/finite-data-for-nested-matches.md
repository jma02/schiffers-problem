# How many parameters can a nested match have?

Fix $k>0$ and a plane wave $P(x)=e^{ikd\cdot x}$ in the plane. Consider two sound-soft obstacles
$$
                    A\cup K,\qquad A\cup W,\qquad \overline K\subset W.
$$
Here $W$ is a Jordan domain and $K$ is a nonempty finite union of Jordan domains with disjoint closures. Their boundaries are real analytic. The common part $A$ is fixed, possibly empty, with $C^2$ boundary and connected exterior, separated from $\overline W$ and lying outside it. We also allow $A$ to vary over **all finite arrays of separated closed disks** outside $\overline W$, using the interiors as obstacles. The number of disks need not be bounded.

Suppose the two obstacles have identical full far fields for $P$. Write $u$ for the total field of $A\cup K$. By Rellich's lemma and continuation it vanishes on both walls $\partial K,\partial W$. Write $f$ for the common far field.

## The extra hypothesis and the result

Put $z=x_1+ix_2$, $y=x_1-ix_2$ and continue the two real components of $u$ as a column $\Phi$ in independent complex variables. Thus
$$
 \Phi(z,\bar z)=(\Re u,\Im u)^t,\qquad
 \Phi_{zy}=-p\Phi,\qquad p=k^2/4.
 \tag{1}
$$
Assume $u$ extends as a Helmholtz solution across $\partial K$ into a collar. At each point of $\partial K$ use the following hypothesis on a small disk in the $z$ plane.

* There are two holomorphic functions $Y_0,Y_1$ on the disk with $\Phi(z,Y_j(z))=0$. On the inner wall $Y_0(z)=\bar z$. At the center, $\overline{Y_1(z)}$ is strictly in the exterior of $A\cup K$, and $\Phi_y(z,Y_1(z))$ is not identically zero as a vector on the disk.
* The determination in (1) is the one on $U\times U^\#$ from the physical diagonal, where $U^\#=\{\bar z:z\in U\}$. Here $U$ is a simply connected patch of the extended fluid containing the disk and both reflected images after shrinking. One can go from the inner wall point to $\overline{Y_1(z)}$ in $U$ through the fluid, staying strictly outside the obstacles after leaving the wall.

The first graph is just the analytic reflection of the inner wall. The substantive condition is access to the other zero. For instance, it suffices to continue the reflection of the outer wall on such a patch up to the inner wall, with its reflected endpoint still in the fluid. The zero identity continues with it. The condition is local around each point. No single-valued reflection around the entire gap is required.

**Theorem.** All these matching pairs are covered by countably many families, each with the following property. For some finite list of observation directions $\theta_1,\ldots,\theta_m$ the data
$$
         \big(\text{disk centers and radii if variable},\
                       f(\theta_1),\ldots,f(\theta_m)\big)           \tag{2}
$$
determine **both** walls in the family, with a Lipschitz estimate in $C^2$ boundary coordinates. The directions can be taken in any prescribed open observation arc. Both walls may vary, with no finite-dimensional parametrization assumed for either. There is no claim of a uniform $m$.

**Consequence for two illuminations.** Choose any sequence of distinct directions $e_j$ in any open incident arc. There are absolutely summable complex coefficients $c_j$, chosen independently of the obstacles and of the measurements, such that
$$
                      Q(x)=\sum_{j\ge1} c_j e^{ik e_j\cdot x}        \tag{3}
$$
distinguishes every pair in the theorem. For each fixed choice of $A$, or for all finite disk arrays together, the coefficients may be taken in any prescribed open ball of $\ell^1$. In particular $Q$ can be uniformly as close as desired to a single prescribed wave by including its direction in the sequence. This follows from $\sup_x|Q_c(x)-Q_{c'}(x)|\le\|c-c'\|_1$ for sums with coefficient vectors $c,c'$. The argument does not give a second **single direction**.

The [construction matching finitely many receivers](two-prescribed-finite-receivers.md) supplies examples for the hypotheses. In that construction take the local input disk larger than $b^2/a$ at unit frequency. The auxiliary disks are far outside it. The first total field converges locally to $Z_1(r)e^{i\theta}$ on the annulus with radii $a,b$. In the [continuation proof](continuation-through-the-inner-wall.md), the two zero graphs on the inner edge are $y=\bar z$ and $y=b^2/z+o(1)$ on narrow sectors. The solution extends across the edge, and the second zero is simple in $y$ for one complex component, hence extends holomorphically there. The second reflected point is strictly in the fluid. The result below does not require closeness to circles.

## 1. Comparing two matches

Work locally at a reference match. Use finitely many of the disks and patches above to cover the inner boundary. Keep the zeros with the configurations when taking limits. Require convergence on slightly smaller compact patches of the continued fields and graphs, and $C^2$ convergence of the boundaries. In particular we use a common collar of continuation of positive width for the inner walls. We explain countability at the end.

There is one subdivision of the family to make before working locally. On each graph let
$$
       L_j(z)=\big(-(\Phi_2)_y,(\Phi_1)_y\big)(z,Y_j(z)).
$$
This row annihilates $\Phi_y(z,Y_j(z))$. The inner row never has constant projective direction on an open set. Otherwise a nonzero constant complex linear combination of the two components of (1) would vanish there with its $y$ derivative. The zero trace also gives the $z$ derivative, hence zero Cauchy data on an inner arc. Real and imaginary parts and uniqueness would give a real dependence of $\Re u,\Im u$. This is impossible at infinity since the scattered field decays and $\cos(kd\cdot x),\sin(kd\cdot x)$ are independent even modulo decaying functions. In particular
$$
                  \det\binom{L_0}{L_0'}\not\equiv0 .
$$
On each disk separate configurations for which $\det\binom{L_0}{L_1}$ vanishes identically from those for which it does not. We work within the same choices as the reference, including at the limit.

Choose a smooth contour $S$ just **inside** each component of $K$, writing $S$ also for their union. Use small inward parallel displacements of the reference boundary. All fields under comparison are defined on and outside $S$ except at their common or varying auxiliary obstacles. The following choices are possible.

1. Cover $S$ by finitely many short arcs. For each arc there is a path in a graph disk from a point $z_b$ strictly exterior to $S$ to the arc. The path stays exterior to $S$ up to its endpoint. For $z$ on the path and arc, both $\overline{Y_j(z)}$ are strictly exterior to $S$ and accessible from $z_b$ through that exterior within the patch.
2. On each such compact path and arc both rows are nonzero and $\Delta=Y_1-Y_0\ne0$. In the independent case the two rows are independent there. In the proportional case $L_0,L_0'$ are independent there.

Indeed the reflection $z\mapsto\overline{Y_0(z)}$ sends nearby inner points to the fluid side, and the other reflected image has a strict margin. Take $z_b$ just outside $S$, still inside the reference wall. The path to the second reflected image can use the fluid path in the hypothesis, with a short initial extension. The excluded zeros in item 2 are isolated on each disk and finite on smaller compact disks. Choose the displacement to miss those points, then use short paths and arcs. All margins persist for close configurations. We work on a finite cover so all constants can be taken uniform.

Consider two nearby matches, indexed by $a,b$ (the subscript in $z_b$ denotes an anchor only). Denote by $\alpha$ the vector of auxiliary disk parameters, omitted if fixed. Set
$$
 V=u^a-u^b,\qquad
 \epsilon=\max_S|V|+|\alpha^a-\alpha^b|.
 \tag{4}
$$
The incident fields cancel. The following two facts about (4) will be useful.

**Exterior estimates.** On compact parts of the common exterior of $S$ and the auxiliary obstacles, including up to $S$, $V=O(\epsilon)$. On compact subsets strictly in that exterior the estimate holds for all fixed derivatives. If both configurations in a sequence of comparisons tend to the reference, $\epsilon>0$, and
$$
        |\alpha^a-\alpha^b|=o(\epsilon),\qquad
        f^a-f^b=o(\epsilon)\quad\text{pointwise on a dense subset of an arc},
        \tag{5}
$$
then $V/\epsilon\to0$ with all derivatives on those strict interior compact sets. Here the statement about the arc means that the quotient tends to zero at each fixed point of the dense set.

To see this, regard each scattered field as the outgoing Dirichlet solution outside $S$ and its own auxiliary obstacles, with values $u-P$ on $S$ and $-P$ on the auxiliaries. First change the data on $S$, keeping the auxiliaries fixed. Then change the auxiliary parameters while keeping those data fixed. The first difference is bounded by $C\max_S|V|$, the second by $C|\alpha^a-\alpha^b|$. These estimates also hold for the far field in the uniform norm.

Here are details on the operator bounds used throughout. Pull back the combined double and single layer equation with coupling $-i$ to fixed curves, as in [the finite observation proof, Section 2](two-prescribed-finite-receivers.md). Its inverse on continuous data stays bounded near a fixed configuration. The operator is locally Lipschitz in regular $C^2$ parametrizations. For the double layer, the normal numerator vanishes to second order in parameter separation, also after differencing with a factor equal to the $C^2$ distance. This follows by subtracting the tangent term before taking the scalar product. The squared distance in the denominator is comparable to the squared parameter separation and its difference obeys the same second-order estimate. The remaining logarithmic terms for both layers are bounded in difference by a constant times the $C^2$ distance times $1+|\log|s-t||$ in a local parameter. Separate components have smooth kernels. The inverse identity gives the corresponding Lipschitz estimate on the densities. Evaluation off the curves and in the far field has smooth kernels. For the uniform bound up to $S$ use the bounded absolute layer integrals there, as in [the collar estimate, Section 1](continuation-through-the-inner-wall.md). During the change of auxiliaries the kernel based on $S$ itself stays fixed. The data held on $S$ are uniformly bounded.

Under (5) the auxiliary change thus disappears after division. Bounded densities for the normalized first difference have subsequences converging weakly against continuous tests, for instance by weak compactness in $L^2$ on the fixed parameter curves. Their potentials converge on strict compact sets with derivatives and in the far field to the corresponding outgoing potential on the limiting curves. Its far field vanishes by (5), continuity and analyticity. Rellich's lemma gives zero in the connected exterior. This works for every subsequence, proving the asserted convergence.

**Control of both walls.** Their $C^2$ distances are bounded by $C\epsilon$. To verify this even at a critical zero, work at any reference wall point, inner or outer, strictly exterior to $S$. Use a small physical disk and the corresponding product in (1). The difference $\Phi^a-\Phi^b$ is $O(\epsilon)$ on smaller compact products by the integration estimate below. Let $Y^a,Y^b$ be the two versions of the analytic reflection of this same wall, close on a fixed disk. On a small circle around the point some fixed component of $\Phi_y(z,Y(z))$ for the reference is everywhere nonzero. Such circles exist since zero Cauchy data on an arc are impossible. Subtract the two zero identities. The divided difference in $y$ for that component stays bounded away from zero on the circle, so $|Y^a-Y^b|\le C\epsilon$ there. The maximum principle and Cauchy's estimates give the bound with derivatives on a smaller disk. The wall is given locally by $Y(z)=\bar z$. One real component of this equation has nonzero normal derivative there, since its real differential has rank one. Taking normal graphs over the reference wall, the implicit function theorem with the uniform higher derivative bounds gives the claimed $C^2$ estimate on short charts. A finite cover suffices. In particular $\epsilon=0$ forces identical configurations in this neighborhood.

## 2. Recovering the trace on the inner contour

We show that (5) is impossible for any sequence of distinct pairs approaching the reference in the same subdivision. Write
$$
         \Psi=\Phi^a-\Phi^b,\qquad y_b=\overline{z_b}.
$$
We use the following elementary facts about the continuation in (1).

* The product continuation on a simply connected physical patch can be obtained on smaller patches from Green's representation on a surrounding contour inside the patch. For each source $w$ on the contour, take logarithms of $z-w$ and $y-\bar w$ fixed by the physical diagonal. The two-dimensional fundamental solution is a sum of an entire function of $(z-w)(y-\bar w)$ and another entire function times the sum of these logarithms. Normal differentiation causes no problem away from the contour. Patches can be exhausted by simply connected subdomains with smooth boundary.
* For uniform estimates join $z$ to $\bar y$ in the physical patch by a path $\gamma$ of bounded length $l$ parametrized by arclength. Put $H(s,t)=\Psi(\gamma(s),\overline{\gamma(t)})$. On $0\le s\le t\le l$,
$$
 H(s,t)=H(s,s)+\int_s^t H_t(q,q)\,dq+
 p\int_s^t\int_s^q\gamma'(r)\overline{\gamma'(q)}H(r,q)\,dr\,dq.
 \tag{6}
$$
The iterates are bounded by the series with terms $p^j l^{2j}/(2j)!$. Thus the physical $C^1$ norm controls the product values. To bound $\partial_z^r\Psi$ for $r=1,2$ integrate $\partial_y\partial_z^r\Psi=-p\partial_z^{r-1}\Psi$ from $y=\bar z$. The starting values are physical derivatives in complex notation. These arguments also prove the product estimate used for the two walls.
* Split $\Psi=M+N$ by solving (1) for $M$ with
$$
 M(z,y_b)=\Psi(z,y_b),\qquad M(z_b,y)=\Psi(z_b,y_b).
$$
Then $M$ is entire in $y$ and $N$ is entire in $z$. Indeed use the two given traces, subtract their common corner value and iterate the double integral of $-pM$ from $(z_b,y_b)$. On paths of lengths $l_1,l_2$ the $j$th iterate has bound $(pl_1l_2)^j/(j!)^2$ times the initial bound. For $N$ the horizontal trace is zero and the vertical trace is $\Psi(z_b,y)-\Psi(z_b,y_b)$. Since $\Psi$ is real on the physical diagonal, uniqueness from the two traces also gives
$$
 \Psi(z,y)=M(z,y)+\overline{M(\bar y,\bar z)}
     -\Psi(z_b,y_b)\sum_{n\ge0}\frac{(-p(z-z_b)(y-y_b))^n}{(n!)^2}.
 \tag{7}
$$

Fix one path and arc as in Section 1. From now on use $Y_j,L_j$ of configuration $a$. At $y=Y_j(z)$, the term $N$ and its derivatives through order two are $o(\epsilon)$. Indeed its vertical data are $o(\epsilon)$ along paths strictly exterior to $S$, by (5), (6) and the exterior estimates. The compact paths can be thickened there. Use the double integral estimate, then Cauchy's estimates. The entire dependence on the first variable in $N$ is important at $z\in S$.

We next prove
$$
            g_j(z):=L_j(z)M(z,Y_j(z))=o(\epsilon)
                  \quad\text{with two }z\text{ derivatives}.       \tag{8}
$$
All estimates here are uniform along the path and arc. Ordinary exterior convergence does not immediately give (8) on $S$.

In the closed exterior collar at $S$, the physical difference has size $O(\epsilon)$ and uniformly bounded derivatives through order eight, by the common extension. Its physical derivatives through order two are $O(\epsilon^{3/4})$. Indeed interpolate on line segments directed into the fluid of step $\epsilon^{1/8}$, using eight sample points and Taylor remainder of order eight. For a derivative of order $r$ this costs $O(\epsilon^{1-r/8})$. A finite choice of directions inside an exterior cone recovers all partial derivatives, also at $S$. On paths away from this collar use the interior estimates.

By (6) the same $O(\epsilon^{3/4})$ bound holds for $\Psi,\Psi_z,\Psi_{zz}$ at $y$ in small fixed neighborhoods of both $Y_j(z)$. Use paths from $z$ that stay on or outside $S$ and then in the strict exterior. Cauchy's estimate in $y$ gives the bound also after any fixed number of $y$ derivatives on smaller neighborhoods. Set $\delta_j=Y_j^a-Y_j^b$. Subtracting the zero identities gives
$$
   -\Psi(z,Y_j^a)=\Phi^b(z,Y_j^a)-\Phi^b(z,Y_j^b)
      =\delta_j\int_0^1\Phi_y^b(z,Y_j^b+t\delta_j)\,dt .
$$
On short pieces one component of the integral stays bounded away from zero by our contour choices. Division gives $\delta_j=O(\epsilon^{3/4})$ through two derivatives. The integral differs from $\Phi_y^a(z,Y_j^a)$ by $O(\epsilon^{3/4})$ with two derivatives, using the estimate for $\Psi_y$ and bounded higher derivatives of the unscaled fields. Multiplication by $L_j$ kills the latter vector exactly. Thus $L_j\Psi(z,Y_j)=O(\epsilon^{3/2})$ through two derivatives. Subtract the estimate for $N$ to obtain (8).

## 3. Two scalar equations for a vector

Let $B$ be a fixed large closed disk in the $y$ plane containing $y_b$, the two graphs and the conjugate arc strictly inside. Write
$$
 T(z)=M(z,y_b),\quad D(z,y)=M_y(z,y),\quad
 (JD)(z,y)=\int_{y_b}^y D(z,t)\,dt .
$$
Use the uniform norm on $B$ for the holomorphic vector functions of $y$. Then
$$
 M=T+JD,\qquad D_z=-p(T+JD),\qquad D(z_b,\cdot)=0.               \tag{9}
$$
If the rows are independent, (8) gives
$$
          L_j T=g_j-L_j(JD)(z,Y_j).
$$
The bounded inverse gives $|T|\le C\|D\|+o(\epsilon)$.

Suppose the rows are proportional on the graph disk. On short pieces rescale the second row to equal $L=L_0$ and rescale $g_1$ with it. The multipliers and their first two derivatives are uniformly bounded. We have
$$
          LT=g_0-L(JD)(z,Y_0),\qquad
          g_1-g_0=L\int_{Y_0}^{Y_1}D(z,y)\,dy.
$$
Differentiation and (9) give
$$
 g_1'-g_0'+p\Delta g_0=\mathcal K(z)D(z,\cdot),
$$
where for any vector function $v$ on $B$,
$$
 \mathcal K v=L'\int_{Y_0}^{Y_1}v(y)\,dy
     +L\big(Y_1'v(Y_1)-Y_0'v(Y_0)\big)
     -p L\int_{Y_0}^{Y_1}\int_{Y_0}^y v(t)\,dt\,dy.
 \tag{10}
$$
Both $\mathcal K$ and $\mathcal K'$ are bounded. Evaluation of $v'$ at the moving endpoints is bounded by Cauchy's estimate with the margin in $B$. Differentiate once more. By (8) and (9),
$$
           o(\epsilon)=\mathcal K'D-p\mathcal K(T+JD).
$$
On a constant vector $T$ we have
$$
      \mathcal K T=\Delta L'T+
             \big(Y_1'-Y_0'-p\Delta^2/2\big)LT .                \tag{11}
$$
Since $p>0$ and $\Delta$ stays away from zero, this bounds $L'T$ as well as $LT$. The rows $L,L'$ have bounded inverse on the chosen path and arc. Thus in both cases
$$
                  |T|\le C\|D\|+o(\epsilon).
$$
Integrate (9) from $z_b$ to and along the arc. Gronwall's inequality gives $\|D\|=o(\epsilon)$ and hence $\|M\|=o(\epsilon)$. By (7), $\Psi(z,\bar z)=o(\epsilon)$ on the arc, since $\Psi(z_b,y_b)=o(\epsilon)$. The finite cover contradicts (4) and (5). This proves the assertion of Section 2. A [symbolic check](check_nested_comparison.py) tests (7), (10), (11) and the second differentiation.

## 4. Finite observations and a second illumination

Enumerate a countable dense set of observations in the specified arc. In some neighborhood of the reference within its subdivision, for some $m,C$,
$$
 \epsilon\le C\left(|\alpha^a-\alpha^b|
                      +\max_{1\le i\le m}|f^a(\theta_i)-f^b(\theta_i)|\right).
 \tag{12}
$$
Otherwise take the first $n$ observations, constant $n$ and a neighborhood shrinking to the reference. Violating pairs would give (5), which we just excluded. The wall estimate from Section 1 proves the asserted inverse Lipschitz bound.

For countability, one can use the following precise choice of local data. Keep labels for the finitely many components and regular $C^2$ parametrizations of their boundaries. Cover the walls by finitely many disks with rational centers and radii, retaining the analytic reflection graphs on slightly larger closed disks. On the inner disks retain also the second graphs. Keep the physical field on compact collars and patches slightly larger than those needed, using finite unions of closed rational boxes inside its domain of extension. Such choices are possible by shrinking the original disks and taking thin neighborhoods of finitely many connecting paths. For the product determinations one can use simply connected interiors of finite unions of boxes inside the given patches, containing the smaller disks, reflected images and paths. For instance take a fine grid neighborhood of a compact connected set and fill its bounded complementary components within the simply connected patch. Use positive margins throughout. Include the subdivision by identical proportionality on each disk. This gives countably many choices of domains and labels. Within each choice use the $C^2$ topology on parametrizations and uniform convergence on these compact sets for the fields and graphs. Interior estimates, (6) and Cauchy's estimates give all the derivative convergences used on smaller patches. These data spaces are second countable, being subspaces of finite products of separable metric function spaces and Euclidean spaces. Thus the local neighborhoods giving (12) have a countable subcover. Forgetting the auxiliary graph choices and parametrizations proves the theorem for the pairs themselves.

For (3) write $X=\ell^1(\mathbb N;\mathbb C)$ and let $B_\xi:X\to C(\mathbb S^1;\mathbb C)$ be the difference of the two outgoing far fields at the configuration with parameters $\xi$ from (2). On each local family $\xi\mapsto B_\xi$ is locally Lipschitz in operator norm by (12) and the layer estimates. Indeed the input and all its fixed derivatives on the physical plane are bounded by constants times $\|c\|_1$. The map $B_\xi$ has infinite rank. A vector of its kernel gives a Dirichlet eigenfunction at $k^2$ on $W\setminus\overline K$ by restriction of the smaller total field. The restriction is injective on the kernel. A zero restriction would imply that the incident sum decays at infinity by continuation and radiation. Averaging the sum times $e^{-ik e_j\cdot x}$ on growing balls recovers $c_j$, by absolute summability and the distinct directions. Thus all $c_j=0$. The eigenspace is finite dimensional.

For clarity, let $s$ be the real dimension of the parameter space in (2), counting real and imaginary parts separately. At any one parameter choose $r>s$ coordinate vectors $v_i$ in $X$ whose images are real-linearly independent, and a bounded real-linear map $\Lambda$ from the output to $\mathbb R^r$ making the matrix
$$
                  H_\xi=(\Lambda B_\xi v_i)_{i=1}^r
$$
invertible, with these vectors as columns. This is possible by infinite rank and density of finite sequences, then finite-dimensional duality and Hahn–Banach. Shrink the parameter neighborhood so that $H_\xi^{-1}$ stays bounded, $B_\xi$ is Lipschitz and bounded and the parameters are bounded. Countably many such neighborhoods suffice.

Extend $B_\xi$ to the compact closure of this parameter subset by Lipschitz continuity. The inverse bound persists. The set of $c$ for which $\Lambda B_\xi c=0$ for some point of the closure is closed by compactness. It has empty interior. Indeed through any $c$ perturb by $\sum_i t_i v_i$ with real $t_i$. The excluded parameters $t$ are contained in the image
$$
                     \xi\longmapsto -H_\xi^{-1}\Lambda B_\xi c .
$$
This is a Lipschitz image of a bounded subset of $\mathbb R^s$ in $\mathbb R^r$ with $s<r$. It cannot contain a ball, since covering the source by $O(h^{-s})$ cubes of side $h$ covers the image by as many balls of radius $O(h)$. Baire's theorem now supplies a dense set of coefficients outside all these closed sets. This proves (3) without requiring a continuous choice of matching walls.

**What worked.** Measuring the difference on a contour a little inside the inner wall leaves room to use both reflected points on its exterior side. The two equations control the difference even if their rows are proportional, by differentiating twice. This is a comparison of actual matches.

**Limit.** The argument needs the second accessible zero at every inner point. It also uses the extra incident degrees of freedom in (3). The excluded sets could contain the whole curve of single plane waves. The argument neither supplies nor rules out a pair matching two individual plane waves.

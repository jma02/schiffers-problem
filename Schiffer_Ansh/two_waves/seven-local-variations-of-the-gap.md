# Seven local variations of a region between two walls

Fix a bounded connected open region $C\subset\mathbb R^n$, $n\ge2$, with one nonempty $C^2$ boundary patch. Locally the region is on one side there. Choose **any** smaller open piece of that patch. We use smooth real vector fields supported in a small closed ball meeting the boundary only in that piece. No smoothness of the rest of $\partial C$ is required.

For the inverse problem let $C$ be a connected component of $E_i\setminus\overline G$ for two distinct admissible sound-soft obstacles, where $G$ is the unbounded common exterior. A basic example is $C=W\setminus\overline K$ between nested walls. Either wall may be chosen for the patch. The obstacles can include any common components outside and separated from $\overline W$. Both incident directions, including an opposite pair, can vary freely. We call a region **realized** at $k$ if such a comparison with identical full complex patterns for two distinct directions gives this region. Only the necessary eigenvalue condition is used below. A nonempty component as above has a smooth patch: join a point in it to $G$ by a path in $E_i$ and use the first exit from the component. There the other obstacle gives a smooth wall with the local exterior side in $G$.

For small real parameters use
$$
              C(V,z)=\left(I+V+\sum_{j=1}^d z_j X_j\right)(C).     \tag{1}
$$
Here $I$ is the identity map, the $X_j$ are the chosen vector fields, and $V$ is any fixed sufficiently small $C^2$ vector field with bounded derivatives, not required to be supported on the patch. Smallness makes the map a diffeomorphism. We count parameter choices admitting **any** realization, not the possible obstacles for one choice.

**Theorem.** There are seven $X_j$ with the following properties, chosen simultaneously for every Dirichlet eigenvalue $\lambda$ of $C$ of multiplicity $h\ge4$.

1. With $d=7$, fix $\kappa=k^2$ sufficiently close to $\lambda$. In a neighborhood of $z=0$, at most $(h-3)^7$ choices of $z$ can give a realized region at $k$.
2. With $d=6$ using the first six $X_j$, allow the frequency to vary too. In a neighborhood of $(0,\lambda)$, at most $(h-3)^7$ **pairs** $(z,\kappa)$ can give a realized region at $\sqrt\kappa$.

In both statements the neighborhoods are uniform for all sufficiently small $V$ and may depend on $\lambda$. The same bounds hold just for having Dirichlet multiplicity at least four at the specified value. At the unperturbed center ($V=0$, $\kappa=\lambda$ in part 1, $V=0$ in part 2), the only possible exceptional point is the center itself. When $h=4$, even after the perturbation there is at most one point.

**Consequence.** In any fixed compact interval of positive wavenumbers, for $d=6$ and small fixed $V$, there are only finitely many small $z$ for which *any* two distinct incident waves at *any* wavenumber of the interval can match in a comparison realizing $C(V,z)$. One may sum $(h-3)^7$ over the eigenvalues of multiplicity at least four in the squared interval. This statement concerns a specified changed region, with the rest of the configuration unrestricted. It does not say that an arbitrary competitor of a chosen obstacle must give one of these regions.

Indeed each realization forces four independent real Dirichlet eigenfunctions there, the two real and two imaginary parts of the measured fields, by [the restriction and independence argument](polynomials-of-the-four-real-fields.md). Compactness of the Dirichlet resolvent gives only finitely many eigenvalues in a bounded interval. Pullback in (1) changes the energy and mass forms by uniformly small relative errors, so the min-max principle bounds the contributing indices uniformly, and the corresponding eigenvalues converge to those on $C$ as $(V,z)\to0$. This proves the consequence from part 2.

## 1. What one patch can change

Fix $\lambda$ and a real $L^2$-orthonormal basis $f_1,\ldots,f_h$ of its eigenspace. Write $g=(\partial_\nu f_1,\ldots,\partial_\nu f_h)^t$ on the patch with $\nu$ the outward unit normal. Let $\mathcal A$ be the real vector space of symmetric matrices
$$
                 A(X)=-\int_{\partial C} (X\cdot\nu)\,gg^t\,dS      \tag{2}
$$
as $X$ varies in the allowed space. Only the patch is integrated. Local elliptic regularity gives continuous normal derivatives on the patch. They can be obtained by local Dirichlet $W^{2,p}$ estimates and Sobolev embedding, iterating on smaller charts with right side $-\lambda f_i$. No nontrivial complex linear combination of the entries of $g$ vanishes on any open subpatch. The same combination of eigenfunctions would have zero Cauchy data there. Its extension by zero across that subpatch solves Helmholtz distributionally and would vanish by continuation, contrary to independence on the connected region.

For any complex $h$-by-$r$ matrix $B$ of rank $r$, the complex span of $B^t A(X) B$ has dimension **at least $2r-1$**. This is a bilinear restriction, without conjugating $B$. The vectors $u(x)=B^t g(x)$ on every open subpatch span $\mathbb C^r$. Choose $2r-1$ points in the part of the patch inside the support ball so that any $r$ of the vectors are independent. Inductively avoid the finitely many proper spans of at most $r-1$ previously chosen vectors. Each inverse image is closed with empty interior by Cauchy uniqueness. The matrices $u(x_i)u(x_i)^t$ belong to the indicated span by localized smooth bumps pointing along the fixed normal at $x_i$, taking limits in a finite-dimensional space. They are independent. To isolate one coefficient in a relation, partition the remaining $2r-2$ indices into two groups of $r-1$ and use one linear form killing each group, neither killing the chosen vector. Evaluate the relation on this pair of linear forms.

It follows that the matrices of nullity at least four in $\mathcal A_\mathbb C$ are covered by countably many smooth submanifolds of complex codimension at least seven in that space. The analogous real assertion holds in $\mathcal A$. To see this, work on a stratum of nullity exactly $r\ge4$. At a given matrix split the coordinates by congruence into a nonsingular block and the kernel. The nearby matrices of the same nullity have zero Schur complement of the nonsingular block. Its derivative at the point is restriction to the kernel, so at least $2r-1$ scalar equations have independent derivatives by the preceding paragraph. The implicit function theorem gives the local covering manifold. Use a countable subcover for each stratum. In the real case choose a real kernel basis. Finitely many nullities suffice. The same conclusions hold in the enlarged space $\mathcal A+\mathbb R I_h$ and its complexification, and on an affine translate of $\mathcal A$ with the same derivative argument.

## 2. Choosing the seven variations

We claim we can arrange, for every nonzero $z\in\mathbb C^7$,
$$
 \begin{aligned}
  &\operatorname{nullity}\sum_{j=1}^7 z_j A(X_j)\le3,\\
  &\operatorname{nullity}\left(\sum_{j=1}^6 z_j A(X_j)-z_7 I_h\right)\le3.
 \end{aligned}                                                       \tag{3}
$$
Here is a deterministic dimension argument. The first property is open on tuples of real matrices in $\mathcal A^7$ by compactness of the complex unit sphere. For density, divide the coefficients by one of them so that it is 1. For real remaining coefficients there are six real parameters, and the map from the tuple to the resulting matrix is onto $\mathcal A$ with surjective derivative. By Section 1 the exceptional tuples together with these parameters are covered by manifolds of codimension at least seven in the product. Their projections have empty interior even after taking the union. Indeed use countably many compact coordinate boxes in the manifolds. On each, the projection is Lipschitz from a lower-dimensional box, so its compact image has empty interior by a mesh covering estimate. Apply the Baire theorem. For nonreal coefficients in the normalized tuple there are twelve real parameters and the matrix map is onto $\mathcal A_\mathbb C$ as a real map, by varying two entries with real-independent complex coefficients. The codimension bound is now fourteen, giving the same conclusion.

For the second property a failure requires some nonzero coefficient among the first six. Normalize one of these to 1. If the first six coefficients are all real, $z_7$ must be real since the matrix is real symmetric. If they are not all real, the same surjectivity onto $\mathcal A_\mathbb C$ in the variable part applies. The constant term $-z_7 I_h$ causes no change to the derivative rank of the kernel restrictions. More explicitly use the Schur complement at each failure directly on the product of tuples and parameters, differentiating in the tuple variables alone. The same counts six versus seven and twelve versus fourteen apply. This proves open density for both properties.

The map $X\mapsto A(X)$ onto its finite-dimensional image has a continuous real linear right inverse by choosing finitely many preimages of a basis. Hence the conditions pull back to open dense subsets of the seven-tuples of smooth vector fields supported in the chosen closed ball. This is a complete metrizable space in the topology of uniform convergence of all derivatives. There are only countably many $\lambda$ to handle. Baire's theorem gives simultaneous choices. For a numerical search at a single eigenvalue, (3) is an explicit polynomial test on seven matrices.

**Example for the linear algebra.** For the model vectors $(1,t,\ldots,t^{h-1})^t$ the outer products span the matrices constant on each antidiagonal by Vandermonde interpolation. Taking seven individual outer products as controls would fail (3) for $h\ge5$, since each has rank one. But for the first line of (3) one can use the seven central antidiagonals individually, numbered $h-4,\ldots,h+2$ with numbering starting at zero. In a nonzero combination, if the first nonzero antidiagonal has index $j\le h-1$, the leading square block of size $j+1$ is nonsingular by reversing its columns. If all the nonzero antidiagonals have higher indices, reverse the entire row and column orders and use the same reasoning. The rank is at least $h-3$ in either case. This model illustrates the selection step and is not an assumption on the actual normal derivatives.

## 3. A symmetric matrix for a possibly split eigenvalue

Use the Dirichlet energy as inner product on $H^1_0(C;\mathbb R)$. Write $T$ for the map in (1), $J=DT$. Pulling back the Dirichlet equation at $\kappa$ gives the symmetric form
$$
    \int_C \left(\nabla f^t J^{-1}J^{-t}\nabla g-\kappa fg\right)
                                      \det J\,dx .                 \tag{4}
$$
Here $\nabla f^t$ means $(\nabla f)^t$. Pullback preserves $H^1_0$ by approximation with compactly supported functions and local smoothing. The corresponding bounded operator at the reference is the identity minus a compact operator and has kernel precisely the selected eigenspace. On the orthogonal complement it is invertible. This remains true of the complementary block for small perturbations, by the Neumann series. Inverting that block in the two equations for the kernel reduces (4) to an $h$-by-$h$ symmetric Schur complement $M$ on the eigenspace, written as a form in the basis $f_i$. Its nullity is exactly the perturbed multiplicity, also when other eigenvalues in the cluster have split off.

The entries of $M$ depend analytically on the seven scalar variables, extending holomorphically to a common complex neighborhood for all sufficiently small fixed perturbations by (4) and the Neumann series. We complexify the real operators and use ordinary transpose. The off-diagonal blocks vanish at the reference, so only the derivative of the direct eigenspace block contributes there. Variation of $\kappa$ gives $-I_h$ by the mass normalization. Variation of $T$ by $X$ gives (2). Indeed differentiating (4) at the reference gives the integral of the divergence of
$$
      X(\nabla f\cdot\nabla g-\lambda f g)
            -(X\cdot\nabla f)\nabla g-(X\cdot\nabla g)\nabla f
$$
for eigenfunctions $f,g$, by their equations. Its outward flux is $-(X\cdot\nu)\partial_\nu f\,\partial_\nu g$ since both traces vanish. All integration by parts is local to the smooth patch.

Use $z\in\mathbb C^7$ as variables for part 1 and fix $V,\kappa-\lambda$ as small offsets. For part 2 put $z_7=\kappa-\lambda$ and only $V$ is an offset. At zero offsets $M(0)=0$ and its linear term is the corresponding matrix of (3). Write $q=h-3$. All $q$-rowed square minors of $M$ must vanish for a realization. Their terms of degree $q$ at zero offsets are exactly the minors of the linear term and have **no common nonzero complex zero** by (3). There are no lower terms. In particular the origin is their only common zero locally at zero offsets, by the positive minimum of the norm of the vector of leading terms on the unit sphere and the higher order remainder.

## 4. A uniform bound after perturbation

For clarity we give the analytic counting argument. From the degree-$q$ minors select seven complex linear combinations $P_1,\ldots,P_7$ having no common nonzero complex zero. Indeed in each normalized coordinate chart of possible nonzero vectors there are six complex variables. At each such vector some minor is nonzero, and requiring all seven combinations to vanish there imposes seven independent complex equations on the combination coefficients. The projection argument of Section 2 gives a choice avoiding every failure. Denote the corresponding combinations of the actual minors by $G_j$. At zero offsets $G_j=P_j+O(|z|^{q+1})$.

In $R=\mathbb C[z_1,\ldots,z_7]$ the $P_j$ form a regular sequence by the [homogeneous parameter criterion for polynomial rings](https://www.omu.ac.jp/orp/ocami/publications/preprint-series/pdf/2013/13_17.pdf#page=10). Namely they are seven positive-degree homogeneous forms with only the origin as common zero. The dimensions of the graded pieces of $R/(P_1,\ldots,P_7)$ have generating polynomial
$$
      \frac{(1-T^q)^7}{(1-T)^7}=(1+T+\cdots+T^{q-1})^7 .           \tag{5}
$$
In fact regularity says multiplication by each next form is injective modulo the preceding ones, so passage to the next quotient multiplies the generating function by $1-T^q$. Thus choose a graded vector-space complement $H$ of the ideal, of dimension $q^7$, supported in degrees below $L=7(q-1)+1$.

Here are details of stability under small offsets without assuming that any of the perturbed zeros are simple. On the space of power series with finite norm $\|f\|_\rho=\sum_\alpha |f_\alpha|\rho^{|\alpha|}$ we can write linearly
$$
                 f=H_f+\sum_{j=1}^7 P_j B_j f,\qquad H_f\in H,
                 \qquad \|B_j f\|_\rho\le C\rho^{-q}\|f\|_\rho.    \tag{6}
$$
For monomials of degree at most $L$ choose homogeneous decompositions once using (5). In degrees below $q$ the ideal part is zero. Each higher monomial above $L$ is a multiple of some degree-$L$ monomial, whose complement is zero. Make a fixed choice of such a factor and multiply its decomposition through. This gives (6) by absolute summation with a constant independent of $\rho$.

First take $\rho$ small, then take the offsets sufficiently small. We have $\sum_j\|G_j-P_j\|_\rho C\rho^{-q}<1$. At zero offsets this follows from the extra order, and continuity in the norm follows from uniform holomorphic convergence on a larger closed polydisk and Cauchy estimates. The operator
$$
             f\longmapsto H_f+\sum_j G_j B_j f
$$
differs from the identity by norm less than one, hence is onto by the Neumann series. At all common zeros in the smaller polydisk every polynomial can therefore be interpolated by an element of $H$ on the entire zero set. On any finite set of distinct points polynomials realize arbitrary prescribed values, for example by products of affine linear functions. Hence the number of distinct common zeros cannot exceed $\dim H=q^7$. Real realizations are a subset, proving both claims.

**What worked.** Keeping the entire spectral cluster in the matrix controls nearby matches even if only four out of many eigenfunctions remain at the target eigenvalue. The seven variations need not prescribe all entries of a symmetric matrix. They only need (3), which follows from independence of the normal derivatives on each open subpatch.

**Where this stops.** The earlier [fixed-region finiteness argument](six-solutions-and-nonparallel-directions.md) uses a size or component bound to eliminate a growing chain of bounded common fluid regions. The local result here does not bound that chain. It counts changes to a specified region, not realizations with the region fixed. At an isolated admissible parameter it leaves the actual two-wave comparison undecided.

[Exact checks](check_seven_variations.py) illustrate the patch rank, the danger of selecting just seven point evaluations, and the count after splitting.

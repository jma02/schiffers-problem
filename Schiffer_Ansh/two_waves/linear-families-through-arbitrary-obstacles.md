# Linear families through arbitrary sound-soft obstacles

Fix a smooth compact reference boundary $\Gamma$ in $\mathbb R^n$, $n\ge2$. A function $f$ in a small open neighborhood $\mathcal U\subset X=C^2(\Gamma;\mathbb R)$ represents the obstacle $D_f$ with boundary
$$
                x+f(x)\nu_\Gamma(x),\qquad x\in\Gamma .
$$
Use an admissible reference obstacle, possibly disconnected, and a graph chart preserving admissibility, so the exterior is connected. Every admissible $C^2$ obstacle lies in such a chart. Indeed one can smooth a signed distance defining function in a compact collar in $C^2$ and use the resulting regular level surface as reference. The normal lines of the smooth approximation cut the original boundary once in the collar, by transversality and uniform closeness. Shrink the chart so that the transverse component of the reference normal stays positive.

Call a height $f$ exceptional if for **some** $k>0$ and **some** nonzero finite incident sum
$$
              P(x)=\sum_{r=1}^{Q_0} b_r e^{ik d_r\cdot x},
       \qquad d_r\in S^{n-1}\ \text{distinct},\qquad
                   \sum_{r=1}^{Q_0} |b_r|^2=1 ,
$$
there is a different bounded sound-soft obstacle with $C^2$ boundary and connected exterior having the identical full complex far field for $P$. There is no chart, size, topology or regularity bound on the competitor beyond these requirements.

**Theorem.** Let $\mathcal A\subset X$ be any countable union of Lipschitz images of compact subsets of finite-dimensional Euclidean spaces. There exists a dense real linear subspace $L$ of $X$ of countably infinite algebraic dimension such that
$$
    f\in\mathcal A,\quad 0\ne h\in L,\quad f+h\in\mathcal U
           \quad\Longrightarrow\quad f+h\text{ is not exceptional}.       \tag{1}
$$
In fact one can prescribe any nonempty open set for each vector in a countable independent generating sequence and obtain (1) by a dense countable intersection of open conditions on sequences. For the dense span choose the open sets from a countable base.

In particular, through *any given obstacle*, even one that has a competitor, there are straight lines of boundary graphs on which **every other point** in the chart is identified by every nonzero finite sum, including every single plane wave. The same works on planes of any finite dimension, for the full set of their nonzero parameters. Consequently every prescribed pair works there too, including opposites. In fact, for a fixed such deformed obstacle $D$ and **any** admissible competitor $D'\ne D$, at every positive frequency the functions of observation direction
$$
  u^\infty_D(\cdot,d)-u^\infty_{D'}(\cdot,d),\qquad d\in S^{n-1},
$$
are linearly independent over $\mathbb C$ in the sense of every finite sublist of distinct directions. This is (1) by linearity, as $P$ cannot be identically zero by independence of distinct exponentials. The same directions of deformation work at once for a prescribed family of starting heights as in (1). For example any two endpoints of a line segment in the chart can be joined by a quadratic path with no exceptional interior point. Add $t(1-t)h$ to the segment, taking a sufficiently small nonzero $h\in L$ and the segment as the starting family.

A residual set alone would not imply (1). A residual subset of a line can miss a dense sequence of parameters. Here one selects the deformations while treating *all* their nonzero coefficients, the starting height, the wave parameters and the positions of possible zeros as variables. The proof extends the [smooth multipoint argument](../scratchpad/all-waves-soft.md) to a $C^2$ reference at **each** parameter. The details of the low regularity step are in Sections 3–4.

## 1. Which exceptional heights need to be excluded?

Write $U$ for the total field for $D_f$ and $U'$ for that of a competitor. By Rellich's lemma and continuation they coincide on the unbounded component $G$ of the common exterior.

If the scattered field vanishes identically then $P$ vanishes on $\partial D_f$. A nontrivial real component of $P$ cannot also have zero normal derivative throughout a wall patch by Cauchy uniqueness. At a regular point the analytic implicit function theorem gives a smooth patch of the height. We can thus restrict the exterior probe test to nonzero scattering.

If some boundary point of $G$ lies in the exterior of $D_f$, a relatively open smooth competitor patch in that exterior is a zero wall of $U$. Indeed in a sufficiently small chart its fluid side is connected and meets $G$. For any positive integer $J$ the wall then crosses $J$ pairwise disjoint compact line segments with rational endpoints in the exterior of $D_f$. Choose the segments in disjoint balls transverse to the wall, with endpoints strictly on opposite sides, then approximate the endpoints.

Otherwise $\partial G\subset\partial D_f$, and $G$ is the entire exterior of $D_f$ by connectedness. The competitor is contained in the closed true solid. Strict difference gives a patch of $\partial D_f$ in the competitor exterior. To see this, follow a path in that connected exterior from a point in the interior of the true solid to infinity. The field $U'$ is analytic through this patch and vanishes there. Some smaller true patch is analytic. Indeed take a nonzero real component of $U'$. Its gradient cannot vanish on a whole open patch of its zero wall, by uniqueness from zero Cauchy data. Apply the analytic implicit function theorem at a regular point. In particular $f$ is smooth on an open set of $\Gamma$.

We shall exclude both the occurrence of the segment tests for sufficiently large $J$ and the existence of even one smooth open patch. Only the second exclusion uses deformations on the entire boundary.

## 2. The finite-dimensional variables

Fix one starting family $a(z)$ for $z$ in a compact subset of $\mathbb R^p$, one integer $m\ge1$ and compact coefficient ranges
$$
     f=a(z)+\sum_{i=1}^m t_i h_i,\qquad
                |t|\le l,\qquad |t_j|\ge 1/l                       \tag{2}
$$
for a specified $j\le m$ and integer $l\ge1$. We vary the $m$ heights $h_i\in X$. Fix $Q_0\ge1$. The wave variables are $k$, the $Q_0$ directions and the unit coefficient vector in $\mathbb C^{Q_0}$. There are $w=1+Q_0(n-1)+(2Q_0-1)=Q_0(n+1)$ real parameters. Take $J>p+m+w$ disjoint rational segments as above. Use a compact positive band for $k$ and a fixed positive lower bound on pairwise direction distances. Let $x$ denote the $J$ scalar segment positions and the wave variables, a total of $J+w$ real parameters. Put
$$
        F(f,x)=(U(p_1),\ldots,U(p_J))\in\mathbb C^J ,
$$
where $p_i$ are the selected points. Restrict attention to parameters for which $f$ stays a fixed positive distance from the complement of the chart and all the segments have a fixed positive distance from the closed true solid and the supremum norm of the scattered far field for $P$ has a fixed positive lower bound. The latter norm is continuous by the same pullback and outgoing representation used for the field values. These are closed conditions on the compact parameter ranges. Use reciprocal integer margins in the exhaustion.

We use the following assertion, proved below, with derivatives taken in the height chart. The map is twice continuously differentiable jointly in the shape, positions and wave parameters. For every unit real covector $\lambda$ on $\mathbb C^J$,
$$
    \lambda D_f F=0\quad\Longrightarrow\quad
             D_f^2(\lambda F)\text{ has infinite real rank}.          \tag{3}
$$
Here rank can be tested on finite matrices of values of the bilinear form, and all derivatives are at the specified $f,x$.

We claim that avoiding $F=0$ for this entire compact test is open dense in $X^m$. Openness follows by taking limits of witnesses. Here are the details of density, including the elimination of possible failures of surjectivity. We use the following elementary fact. Suppose a system of $r$ real equations depends locally Lipschitz continuously on $s$ auxiliary real variables and is continuously differentiable in $b$ freely variable coefficients with an invertible minor of size $r$ in the latter. If $r>s$, the coefficient vectors occurring at zeros have empty interior, even for countably many such local systems taken together. Indeed on sufficiently small boxes the derivative in the $r$ selected coordinates stays close to its invertible center value. Subtract the equations at any two zeros and integrate along the segment in those coordinates with the other parameters fixed. This expresses the selected coordinates on the zeros as a Lipschitz function of the remaining $b-r+s$ variables on a subset. Its projected graph in $\mathbb R^b$ is a countable union of nowhere dense sets, using bounded pieces, extension to their closures and the elementary subdivision bound for a Lipschitz image of dimension less than $b$. The argument applies to auxiliary parameters on arbitrary subsets using charts and a countable cover. No distribution of deformations is involved.

Start at arbitrary $(h_1,\ldots,h_m)$. Add the unit covector $\lambda$, introducing $2J-1$ more real variables. At points of this compact test where $\lambda D_f F\ne0$, choose a witnessing height and keep this strict inequality in a neighborhood. At every other point choose
$$
                    M>p+m+J+w+2J-1
$$
and $M$ pairs $g_i,w_i$ of heights for which the matrix $D_f^2(\lambda F)[g_i,w_s]$ is invertible by (3). The $M$ equations
$$
                      \lambda D_f F[w_s]=0,\qquad 1\le s\le M
$$
are necessary for annihilating the shape derivative. Vary $h_j$ in (2) along the $g_i$. The derivative matrix is multiplied by $t_j\ne0$. This test too persists on a neighborhood.

Choose finitely many neighborhoods covering the compact test at the starting tuple. Retain all the selected directions, allowing independent coefficients even for a redundant dictionary. For all small coefficient changes the new test still lies in the chosen neighborhoods, by closedness of the margins and compactness. Apply the elementary fact with $r=M$ to remove every annihilating covector by an arbitrarily small change of $h_j$. At this new tuple $D_f F$ is onto on the entire compact test. Choose finitely many more height directions, again by compactness, to have rank $2J$ there and throughout the test for small changes. Apply the fact once more without $\lambda$, now with $r=2J>p+m+J+w$. This removes every zero, as claimed. The known Lipschitz dependence on $z$ suffices in both applications.

To remove smooth patches, take a countable family of small closed coordinate balls $P$ on $\Gamma$ whose interiors form a base. Functions of bounded $C^3$ norm on $P$ have compact closure in $C^2(P)$. Requiring $f|_P$ to avoid any one such compact set for all of (2) is open dense. In fact with all other heights fixed, any bad $h_j|_P$ belongs to a compact set by solving (2) for that entry. Its preimage under restriction has empty interior, since the restrictions of bumps supported in the interior of $P$ contain the unit ball of an infinite-dimensional subspace up to a fixed factor. Use integer bounds on the $C^3$ norms.

Take the intersection of these open dense conditions in $X^{\mathbb N}$ over all the stated countable choices, using bands $[1/l',l']$ and counting all finite initial lists. Include independence of each finite list, which is open dense by infinite dimensionality. This gives the claimed sequences by the Baire theorem. To obtain dense span, also impose that each member of a countable base of open sets in $X$ contains at least one of the sequence entries. These too are open dense conditions in the product topology. Alternatively, if prescribing open sets separately for every index, take the product of their closures and restrict the dense open tests to the finitely many affected coordinates. Each test is still dense there because the product of the respective open sets is dense in the finite product of closures. Require membership in the prescribed open sets by one further countable intersection.

## 3. The derivative test at a $C^2$ boundary

The exterior problem can be pulled back to a fixed truncation with the exact outgoing boundary operator on a large sphere. Use a $C^2$ coordinate change supported in a collar away from the probes. The coefficients of the pulled-back energy and mass forms depend smoothly in operator norm on the chart heights, using only first spatial derivatives of the change. The outgoing condition depends smoothly on positive $k$ locally. Equivalently one can scale coordinates by $k$ first, keeping the wavenumber one and using a fixed truncation and a cutoff of the dilation away from the obstacle. In this version use the dilation also on a neighborhood of the probes and evaluate at their scaled positions. Invertibility by exterior well-posedness, differentiation of the inverse and interior estimates on free balls give the asserted regularity. In particular this argument does not require three spatial derivatives of the reference wall.

Use the normal into the fluid and let $G_D$ be the outgoing Dirichlet Green function, with $(\Delta+k^2)G_D=-\delta$. For $\lambda F=\Im\sum_i c_i U(p_i)$ put
$$
  q=\partial_\nu U,\qquad Q(y)=\sum_i c_i\partial_{\nu_y}G_D(p_i,y),\qquad
  N(y,z)=\partial_{\nu_y}\partial_{\nu_z}G_D(y,z)\quad(y\ne z).
$$
The height velocities give normal speeds $h$ equal to the height increments times the positive transverse factor in the graph coordinates. Their supports can be chosen arbitrarily small. The first field derivative has boundary value $-hq$. If the scalar first derivative vanishes for every increment then $\Im(Qq)=0$ pointwise. For two increments with disjoint supports the scalar mixed derivative has, against the two speeds and surface measures, the kernel
$$
             T(y,z)=\Im\{N(y,z)(Q(y)q(z)+Q(z)q(y))\}.                \tag{4}
$$
Indeed on a patch moving only under the first increment the mixed boundary value is minus its speed times the normal derivative of the second field derivative, and conversely. There is no tangential contribution since the other derivative has zero trace locally. The graph motion has no mixed acceleration. The Green formula and reciprocity give (4).

These trace differentiations can be justified first on a patch separated from the other velocity. The first Eulerian derivative is obtained by subtracting the displacement dotted into $\nabla U$ from the material derivative. Local $W^{2,p}$ boundary regularity of $U$ for finite $p$ and the fixed pulled-back trace justify this in $H^1$. Near the other support the first derivative solves the homogeneous equation with zero trace, hence has the same local regularity. Repeating the subtraction for it gives the mixed trace there. Equivalently differentiate the first boundary data in the other parameter, whose change of coordinates is the identity near those data. Local $W^{2,p}$ estimates on smaller fixed patches give convergence of the corresponding normal derivatives there. The two supports are separated, so these local computations and the unchanged part of the boundary cover all traces. This uses only the off-diagonal calculation of [the shape variation proof](../scratchpad/inner-variation.md).

On a smaller patch write $q=\rho e^{i\phi}$, $\rho>0$, and $Q=L\overline q$ with $L$ real. Such a patch exists by boundary uniqueness. Both $L$ and $\phi$ are $C^1$ there. To justify this for $C^2$ walls, use [De Silva and Savin, Theorem 1.1](https://arxiv.org/pdf/1403.2588#page=1) on ratios of harmonic functions vanishing on a $C^{1,\alpha}$ patch. Multiply each real Helmholtz component locally by $e^{kt}$ in one extra variable $t$ to make it harmonic. Use a fixed real rotation of $U$ with strictly positive normal derivative for the denominator. Its real part is positive on the fluid side in a smaller ball. The boundary quotient equals the ratio of normal derivatives by taking normal limits. This gives the assertion by taking ratios of the real and imaginary traces involved.

Neither $\phi$ nor $L$ is constant on any subpatch. For the former, a real component of a rotation of $U$ would have zero Cauchy data there, so after continuation that rotation of $U$ is real everywhere in the exterior. Its rotated incident part then has imaginary part tending to zero at infinity. This is a finite sum of exponentials after grouping equal frequencies, hence identically zero by averaging on a ray with distinct projected frequencies. The rotated scattered field would be real and outgoing, hence zero by the radiation condition and Rellich's lemma. The positive far-field margin forbids this, including for a standing incident wave. For the latter the same argument applied to $\sum c_iG_D(p_i,\cdot)-L\overline U$ contradicts the nonremovable pole at any $p_i$ with $c_i\ne0$. Hence on some open patch there is a tangential direction along which both derivatives are nonzero, by intersecting the open dense noncritical sets. The imaginary part of the bracket multiplying $N$ is
$$
             \rho(y)\rho(z)(L(y)-L(z))\sin(\phi(z)-\phi(y)).         \tag{5}
$$
Along this direction it has a nonzero quadratic leading term.

Here is a useful precise finite-rank implication. If the Hessian had rank $b<\infty$, every matrix of values of (4) with pairwise distinct row and column locations, also disjoint between lists, would have rank at most $b$. Approximate point evaluations by bumps with unit integral of the normal speed and use continuity off the diagonal. Choose a largest nonsingular square such matrix $M=(T(y_i,z_j))$. Away from those finitely many nodes, for $y\ne z$ the bordered determinant gives
$$
                T(y,z)= (T(y,z_j))_j\,M^{-1}\,(T(y_i,z))_i .       \tag{6}
$$
Rank zero means the kernel is zero off the diagonal. Restrict all locations to the chosen patch. This argument works also after multiplying by nonvanishing factors of $y$ and $z$ separately.

For $n\ge3$ the right side of (6) is bounded near a diagonal point away from the nodes. On the left $\Im N$ is locally bounded and $\Re N(y,z)\ge c|y-z|^{-n}$ for nearby distinct points. Thus (5) gives a contradiction.

Here are details of this last kernel estimate. In a small bounded local fluid domain with the same wall patch take the real Dirichlet Green function for $-\Delta-k^2$, choosing the diameter so the first Dirichlet eigenvalue exceeds $k^2$. The difference from the outgoing kernel has bounded mixed normal derivatives on a smaller patch. Indeed the poles cancel. On an artificial boundary away from the patch the data and their first derivatives in the source near the patch are bounded by separated-point boundary estimates. Solve the homogeneous problem with zero data on the common patch and use the maximum principle with a fixed positive supersolution and local boundary gradient estimates. One may use a smooth cutoff boundary inside the fluid meeting the shared wall away from the smaller patch. This also shows boundedness of the imaginary part. The real local kernel dominates the Laplace Green function by positivity and comparison. Its mixed inward derivative dominates the corresponding Laplace derivative by taking positive normal difference quotients at both zero traces.

For two wall points distance $r$ apart, take interior tangent balls of radius $r/8$. Their centers are at depth comparable to $r$ and joined by a chain of a bounded number of balls of comparable radii in the local fluid, by a $C^2$ graph chart. The Laplace Green function between centers is bounded below by $c r^{2-n}$, first by comparison with the Green function in the pole ball at half its radius, then by the positive harmonic Harnack inequality along the chain avoiding a smaller pole ball. The chain may follow a segment between centers after leaving the pole ball, since the graph departs from its tangent plane by $O(r^2)$. The same bound holds throughout the half-size ball at the other end. Comparison with the radial harmonic function on the outer half of that tangent ball, zero on its outer sphere, gives a factor $c\,t/r$ at inward normal distance $t$. Repeat in the other variable by symmetry, or use Harnack and radial comparison there for the first normal derivative. Dividing by both distances yields the asserted lower bound.

## 4. The planar diagonal at $C^2$ regularity

Use a conformal coordinate flattening the fluid locally to the upper half-plane with the chosen arc on the real line. Such a coordinate is obtained by taking a positive harmonic function zero along the patch for its imaginary part, and a local harmonic conjugate for the real part. One can solve on a small domain with positive data elsewhere. Boundary $C^{1,\alpha}$ regularity for $0<\alpha<1$ and the Hopf lemma give a $C^{1,\alpha}$ coordinate and inverse up to the arc after shrinking. In these coordinates the equation is
$$
               (\Delta+V)u=0,\qquad V=k^2|\psi'|^2>0 ,
$$
with $\psi$ the inverse chart and $V\in C^{0,\alpha}$. Use normal derivatives in the flat coordinates for $q,Q,N$. This multiplies (4) by nonvanishing factors of the two arguments separately, leaving the rank question unchanged. The Green function itself pulls back with unit pole strength by conformal invariance of the planar Dirichlet energy.

Fix the first boundary argument at zero after translation and write $s$ for the second. We need the following two pointwise facts. A Taylor expansion through degree $j$ below means a polynomial with error $o(|s|^j)$, without assuming continuous derivatives of order $j$.

1. Normal traces of local zero-Dirichlet solutions have expansions through degree two. The ratios of two such traces, with nonzero denominator, have expansions through degree three.
2. With $V_0=V(0)$,
   $$
       \Re N(0,s)=\frac{1}{\pi s^2}
                         -\frac{V_0}{2\pi}\log|s|+O(1).           \tag{7}
   $$
   The function $\Im N(0,s)$ has an expansion through degree two.

For the first fact extend solutions oddly and $V$ evenly. The equation holds across the line by the zero trace, and interior Schauder estimates give $u\in C^{2,\alpha}$ locally. In the constant coefficient equation $(\Delta+V_0)u=(V_0-V)u$ the right side is $O(|x|^{1+\alpha})$. If the normal trace at zero is zero it is $O(|x|^{2+\alpha})$, since the tangential derivative is already zero. Cut off the right side near zero and use a constant coefficient fundamental solution. After subtracting the particular solution the remainder solves the homogeneous equation near zero. The convolution contribution to the normal trace uses a kernel whose derivatives of order $j$ are $O(|x|^{-1-j})$ at the pole. For data of size $O(|x|^{d+\alpha})$, $d=1,2$, expand this kernel through $d+1$ in the tangential displacement $s$. On $|x|<2|s|$ both the shifted integral and all integrated Taylor terms are $O(|s|^{d+1+\alpha})$ by scaling and integrability. On the rest the error is bounded by
$$
      C|s|^{d+2}\left(1+\int_{2|s|}^1 r^{\alpha-2}\,dr\right)
                =O(|s|^{d+1+\alpha}).
$$
This proves the degree-two assertion and degree three for a zero normal trace at the base point. To divide two traces, first subtract the multiple canceling the numerator at zero. This numerator starts at order one, so the degree-two expansion of the reciprocal denominator suffices for degree three. This applies to the phase $\phi$ and $L$ by smooth composition of ratios as in Section 3.

For (7) compare with a real local Green kernel in a small upper half-disk as before. The difference solves the homogeneous equation with zero trace in each variable near the patch, also after taking the first normal derivative in the other variable at zero. The latter statement follows by taking the derivative in the separated artificial boundary data and solving the same local Dirichlet problem. The first fact now gives the expansion for the imaginary part. To replace the local potential by $V_0$, the resolvent identity for the two real Dirichlet problems bounds the change of mixed normal derivatives by
$$
              C\int_{B^+} |x|^{-1}|V(x)-V_0|\,|x-(s,0)|^{-1}\,dx .
$$
This is bounded uniformly. Split at $2|s|$, rescale the inner part and integrate $r^{\alpha-1}$ on the outer part.

For detail on the kernel bound here, in the reflected full disk the Laplace Dirichlet kernel is bounded by $C\log(2R/|x-y|)$ for disk radius $R$, with first derivative bounded by $C/|x-y|$ by the image formula. For bounded even potential on a sufficiently small disk, the Green kernel has the same logarithmic singularity up to a bounded function. The first correction is bounded by the integral of two logarithms, uniformly by Cauchy–Schwarz. The subsequent series converges in supremum norm since the integral of the Laplace kernel times the potential bound is $O(R^2)$. One differentiation in the integral against the corrected kernel costs only the uniformly bounded integral of $|x-z|^{-1}$ times a logarithm, by Hölder's inequality with exponent below two for the first factor. Subtract the reflected pole to get the half-disk bounds. Differentiation of the resolvent identity at distinct boundary points follows by these estimates, splitting into small neighborhoods of the two points and the separated remainder. In each neighborhood just one moving inverse-distance singularity occurs and its integral there is uniformly small.

Finally, for the frozen operator use the direct minus reflected fundamental solution up to a regular local correction. The real radial fundamental solution is
$$
       \Phi(r)=-\tfrac14 Y_0(\sqrt{V_0}r)
           =-\frac{1}{2\pi}J_0(\sqrt{V_0}r)\log r+B(r^2)
$$
with $B$ analytic near zero. Taking both inward derivatives gives $-2\Phi'(|s|)/|s|$, which yields (7) using $J_0(t)=1-t^2/4+O(t^4)$.

By (5) the bracket's imaginary part has an expansion through degree four beginning with $A s^2$, $A\ne0$. Indeed each of the two differences has an expansion through degree three and starts at degree one, and $\rho$ has one through degree two. The real part has one through degree two. Thus (4) along this line is
$$
           b_0+b_1s-\frac{V_0 A}{2\pi}s^2\log|s|+O(s^2).
$$
It has no expansion through degree two. In contrast every fixed off-diagonal entry on the right of (6) does have such an expansion, by the first fact applied away from the fixed nodes. Choose the base point off these nodes with both first derivatives nonzero. This contradiction completes (3) and the theorem.

**What worked.** In the plane two orders of cancellation hide the principal singularity. The nonzero frequency supplies a logarithmic term. Subtracting two solutions with proportional normal derivatives at one point gives exactly the extra expansion order needed to detect it on a $C^2$ wall. The infinite-rank test then leaves enough independent parameters to exclude a continuum of starting shapes and nonzero coefficients at once.

**What remains.** At $h=0$ the freely varying generators in (2) have zero effect. In particular taking a sequence $h\to0$ does not prove uniqueness at the prescribed starting shape. A fixed unperturbed pair with two matching waves is not ruled out by (1).

[Checks](check_linear_families.py) verify the planar coefficient and cancellation, the order of the expansion remainders and the dimension inequalities used for several parameter sizes.

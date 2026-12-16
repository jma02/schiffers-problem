# A two-pattern test on the observation sphere

Let $D,D'$ be distinct sound-soft obstacles in $\mathbb R^n$, $n\ge2$, at a fixed positive wavenumber. Assume bounded nonempty open solids with $C^2$ boundaries and connected exteriors. Suppose both full complex far fields match for two distinct prescribed directions $a,b$, including the possibility of opposites. Denote the common patterns by $F_a,F_b$.

**Theorem 1 (three dimensions).** Use an arbitrary orthonormal frame and put
$$
                z=\frac{\theta_1+i\theta_2}{1+\theta_3},
                    \qquad \theta\in S^2,\quad\theta_3\ne-1 .
$$
On any nonempty open subset of this coordinate chart the four functions
$$
                        F_a,\quad zF_a,\quad F_b,\quad zF_b        \tag{1}
$$
are linearly independent over $\mathbb C$. The conclusion also holds with $\bar z$.

Thus a fractional linear relation in the stereographic coordinate suffices for uniqueness at the two measured incidences. The required identity is tested after clearing denominators. There is no assumption that the patterns are holomorphic as functions of $z$.

This extends the [circle calculation](fractional-linear-ratios-of-two-patterns.md) to the sphere. We give the more general interior identity on which the proof rests. In three dimensions the only matrices needed are of size two.

## 1. A first order system for two plane waves

Scale $k$ to one. Let $\Gamma_1,\ldots,\Gamma_n$ be Hermitian matrices of the same size $d$ with
$$
       \Gamma_i\Gamma_j+\Gamma_j\Gamma_i=2\delta_{ij}I,\qquad
       \Gamma(v)=\sum_j v_j\Gamma_j,\qquad
       \mathcal D=-i\sum_j\Gamma_j\partial_j .
$$
Thus $\Gamma(v)^2=|v|^2I$ for real $v$ and $\mathcal D^2=-\Delta I$. Such matrices exist in every dimension. Starting with the one-by-one matrix $1$, replace each old matrix $A$ by the block matrix with diagonal blocks $A,-A$ and zero off-diagonal blocks, and adjoin the block matrix with identity off-diagonal blocks and zero diagonal.

Let $E$ be one individual exterior, $G$ the unbounded common exterior, and $C$ a nonempty connected component of $E\setminus\overline G$. At least one side has such a component. As in [Section 1 of the circle proof](fractional-linear-ratios-of-two-patterns.md), $C$ is bounded, and $\partial C$ away from the boundary of $E$ is locally a smooth piece of the other wall. This follows by taking a ball in $E$ at such a point. The other wall's local fluid side is connected and meets $G$, hence lies in $G$.

**Lemma.** Suppose $W$ is a $d$-component column of complex Dirichlet eigenfunctions at one in $C$, allowing zero entries. Assume the entries are smooth up to each wall patch inside $E$, have continuous first derivatives up to the native wall, and vanish on both walls of $C$ with tangential derivatives zero. More precisely, at contacts with the native wall assume the gradients admit continuous limits parallel to the native normal. These hypotheses hold for linear combinations of the total fields, by exterior continuation, the zero boundary conditions and local Dirichlet regularity. If
$$
         S=(I+\mathcal D)W=A e^{ia\cdot x}+B e^{ib\cdot x}
                     \qquad\text{on }C                           \tag{2}
$$
for constant columns $A,B$, then $W=0$.

**Proof.** Write $*$ for conjugate transpose and set $M=\int_C W^* W$. Since the entries belong to $H^1_0(C)$, formal self-adjointness and $\mathcal D^2=-\Delta I$ give $\|\mathcal D W\|_2^2=\|\nabla W\|_2^2=M$, by compactly supported approximation. The scalar identity $\int_C\bar f\partial_j g=0$ for any two such eigenfunctions follows by testing their weak equations against $x_j g$ and $x_j\bar f$ and integrating by parts. Thus
$$
                        \int_C S^*S=2M .                         \tag{3}
$$
We also have $\mathcal D S=S$, so $\Gamma(a)A=A$ and $\Gamma(b)B=B$ by the independence of the exponentials.

Let $e$ be the unit bisector and $c=|a+b|/2$. For opposites choose any $e\perp a$ and set $c=0$. Thus $a+b=2ce$, $\partial_e S=icS$ and $0\le c<1$. Define
$$
                     \rho=S^*S,\qquad j_e=S^*\Gamma(e)S .
$$
Both are real and $|j_e|\le\rho$. We claim
$$
                             \nabla\rho=c\nabla j_e .              \tag{4}
$$
Only the two cross terms depend on position. Their coefficients satisfy $2c A^*\Gamma(e)B=A^*(\Gamma(a)+\Gamma(b))B=2A^*B$. This includes $c=0$.

We next show
$$
 \begin{aligned}
             2M&=\int_C\operatorname{div}(x\rho),\\
        2\int_C W^*\Gamma(e)W
              &=\int_C \big((2-n)j_e-x\cdot\nabla j_e\big).       \tag{5}
 \end{aligned}
$$
We detail the second formula since the rotation terms change with dimension.

Write $N=\partial_\nu W$ at a smooth wall, with unit normal $\nu$. Since $W=0$ there,
$$
                      S=-i\Gamma(\nu)N,\qquad
                              N=i\Gamma(\nu)S .
$$
In particular the two fluxes
$$
             (x\cdot\nu)|N|^2,\qquad
                     N^*\Gamma(e)\Gamma(x)\Gamma(\nu)N           \tag{6}
$$
are equal to $(x\cdot\nu)\rho$ and $S^*\Gamma(\nu)\Gamma(e)\Gamma(x)S$, respectively. They are the normal components of $x\rho$ and the vector with entries
$$
                          B_j=S^*\Gamma_j\Gamma(e)\Gamma(x)S .
$$
Differentiating this vector, the term differentiating $S^*$ is $-i S^*\Gamma(e)\Gamma(x)S$. The matrix derivative gives $(2-n)j_e$ since $\sum_j\Gamma_j\Gamma(e)\Gamma_j=(2-n)\Gamma(e)$. For the remaining term use
$$
        \Gamma_j\Gamma(e)\Gamma(x)
          =\Gamma(e)\Gamma(x)\Gamma_j-2x_j\Gamma(e)+2e_j\Gamma(x).
$$
The first term cancels the contribution from $S^*$, by $\mathcal D S=S$. The last contributes only an imaginary number by $\partial_e S=icS$. Taking real parts proves
$$
                    \Re\operatorname{div} B=(2-n)j_e-x\cdot\nabla j_e .
                                                                    \tag{7}
$$

For completeness the volume integrals corresponding to (6) follow from the scalar tensor
$$
          T(f,g)=\nabla\bar f\otimes\nabla g+\nabla g\otimes\nabla\bar f
                      +(\bar f g-\nabla\bar f\cdot\nabla g) I
$$
for two entries of $W$. It is symmetric and divergence free, with $T(f,g)\nu=\nu\,\overline{\partial_\nu f}\partial_\nu g$ on a zero wall. The divergence of $T(f,g)x$ is its trace, with integral $2\int_C\bar f g$ by the eigenfunction identity. The divergence of $T(f,g)Jx$ is zero for every constant real skew matrix $J$. Sum the diagonal entries' identities to get the first flux in (6). For the second expand
$$
  \Gamma(e)\Gamma(x)\Gamma(\nu)
      =(x\cdot\nu)\Gamma(e)+\sum_{p<q}
              (x_p\nu_q-x_q\nu_p)\Gamma(e)\Gamma_p\Gamma_q .       \tag{8}
$$
For each matrix on the right use its entries as coefficients on $T(W_i,W_j)$, taking $x$ for the first vector and the indicated infinitesimal rotations for the others. The integrated divergence is $2\int_C W^*\Gamma(e)W$, since only the first matrix contributes.

In each computation the difference of the two vector fields giving the same normal component in (6) has zero integrated divergence. To justify this for nonsmooth contacts, first multiply by a cutoff supported at distance greater than $\eta$ from the native wall, equal to one beyond $2\eta$, with gradient bounded by $C_0/\eta$ along the distance normal. The other wall inside $E$ is locally regular, so integration by parts has no contribution there. In the native collar of volume $O(\eta)$, the difference has distance-normal component tending uniformly to zero by the stated continuity and tangential conditions. The error tends to zero and the divergences are bounded on $C$. This proves (5) using (7) and (8), without an assumption that the walls meet transversely.

By (3) and the first equation in (5),
$$
                -\int_C x\cdot\nabla\rho=2(n-1)M .
$$
For $c=0$ this and (4) already give $M=0$. Otherwise the second equation of (5) yields
$$
      2M\ \ge\ 2\int_C W^*\Gamma(e)W
        \ \ge\ -2(n-2)M+\frac{2(n-1)}{c}M .
$$
The right side exceeds $2M$ if $M>0$. This proves the lemma.

## 2. From the measured patterns to the system

**Theorem 2.** In any dimension under the stated matching hypothesis, a relation
$$
         (I+\Gamma(\theta))\big(u F_a(\theta)+v F_b(\theta)\big)=0
                    \qquad (\theta\in S^{n-1})                   \tag{9}
$$
for constant complex columns implies $u=v=0$.

Take $W=uU_a+vU_b$ for the two plane-wave total fields in the individual exterior giving $C$. They vanish on $\partial C$ by Rellich's lemma in $G$ and the native boundary condition. For each real and imaginary entry, truncation away from zero as in the circle proof gives membership in $H^1_0(C)$. The outgoing part of $(I+\mathcal D)W$ has pattern zero by (9), so it vanishes in the whole individual exterior by Rellich's lemma. Thus (2) holds with $A=(I+\Gamma(a))u$, $B=(I+\Gamma(b))v$. The lemma gives $W=0$ on $C$. Continue to infinity and compare the incident sum with the decaying correction to get $u=v=0$.

In dimension three take
$$
     \Gamma(\theta)=
      \begin{pmatrix}
          \theta_3&\theta_1+i\theta_2\\
          \theta_1-i\theta_2&-\theta_3
      \end{pmatrix}.
$$
Direct multiplication gives the required matrix relations. A dependence in (1) gives the first row of (9) on an open set after multiplication by $1+\theta_3$. The matrix $I+\Gamma(\theta)$ has rank one and the first row is nonzero on the chart. Thus both rows vanish on that set. Analyticity gives (9) everywhere. Theorem 2 proves Theorem 1, and conjugating the chosen matrices gives the assertion for $\bar z$. The same construction with $\theta_3=0$ gives the two-dimensional result.

**Scope in higher dimensions.** For $n\ge4$ the specific test (9) is actually automatic for two independent patterns, by a dimension argument. Indeed $u,v$ in a nontrivial relation would be independent. If dependent, a fixed nonzero column is killed on a whole open patch by $I+\Gamma(\theta)$, impossible on subtracting at two directions since $\Gamma(\theta-\theta')$ is invertible. The patterns themselves are independent, as a zero scattering combination of two plane waves would vanish on the obstacle boundary, which is impossible by following lines perpendicular to $a-b$ from inside the solid. On an open patch with $F_a\ne0$, any two directions giving the same value of $F_b/F_a$ would therefore give the same nonzero column killed by both matrices, again impossible. A smooth complex function on an open set of dimension at least three cannot be injective. At a point of maximal real differential rank, the constant rank theorem gives positive-dimensional local fibers. Thus it is the scalar test on the sphere in three dimensions that adds a new observation geometry here. The interior lemma holds in all dimensions.

**What worked.** The product in (8) has just one dilation and a sum of rotations. This allows the normal matrices in (6) to cancel. The term $(2-n)j_e$ in (7) disappears in the plane. Discarding it in higher dimensions would give an incorrect identity, but its size is controlled by (3).

**Check.** The test uses exact rational directions and normals in dimensions two through eight, including opposite incidences. Comparing the matrix products before expansion gave a false failure because their entries were written in different algebraic forms. Expanding their difference gives the zero matrix. The proof in (7)–(8) does not require a dimension cutoff.

**What remains.** The proof gives no reason every matching pair must satisfy a relation of type (9). It does not decide arbitrary ratios of the two measured patterns or show the special ratios are attainable. The [matrix checks](check_sphere_energy.py) test (4), (6)–(8) and the dimension-dependent inequality.

# Derivatives of the four real total fields at two prescribed incidences

Let $D$ be a nonempty bounded sound-soft obstacle in $\mathbb R^n$, $n\ge 2$, with $C^2$ boundary and connected exterior $E_D$. Allow disconnected material. At $k>0$ use two distinct prescribed unit directions $a,b$ and write
$$
             U_j=e^{ikj\cdot x}+w_j,\qquad F_j=w_j^\infty,
             \qquad j=a,b.
$$
Here $w_j$ is outgoing. Let $V$ be the real span of $\Re U_a,\Im U_a,\Re U_b,\Im U_b$. For any finite-dimensional real space $X$ of solutions on a connected open set define
$$
  L_m(X)=\dim_{\mathbb R}\operatorname{span}
               \{\partial^\alpha f:\ f\in X,\ |\alpha|=m\},
          \qquad s_m=\binom{m+n-1}{n-1},\qquad s_{-1}=0.
$$
Use only one copy of each mixed partial. These are dimensions of spaces of functions, computed on **any nonempty open patch** by analyticity. The derivatives need not have zero trace. Always $L_m(V)\le4s_m$.

**Theorem 1.** For the actual fields of any such obstacle the following hold.

* If $b=-a$, then $L_m(V)=4s_m$ for every $m\ge0$, in all dimensions.
* For any distinct directions, $L_m(V)\ge 4s_m-2s_{m-1}$ and $L_m(V)$ is even.
* In the plane, for any distinct directions, $L_m(V)\ge 2m+6$ for $m\ge1$. In particular **the eight first derivatives are linearly independent**. For opposite directions all $4(m+1)$ derivatives at each order are independent.

**Theorem 2.** Suppose $D$ and a different admissible obstacle $D'$ have the same full complex far field at both prescribed directions. Let $G$ be the unbounded common exterior. Take **any** nonempty connected component $C$ of $E_D\setminus\overline G$ or of $E_{D'}\setminus\overline G$. Put
$$
             X=\{f\in H^1_0(C;\mathbb R):\Delta f+k^2 f=0\}.
$$
Then $\dim X\ge4$, and $L_m(X)$ must satisfy all the lower bounds in Theorem 1. If $\dim X=4$ the evenness condition also holds, and the directions impose the more precise alternatives in Section 3.

For example, between planar nested walls with a four-dimensional eigenspace at the measured frequency, **one** nontrivial real constant-coefficient relation among the eight first derivatives of a basis suffices to prove uniqueness for this comparison at every prescribed pair. No assumption about components common to the two obstacles outside these walls is needed. In every dimension, one relation at any one derivative order rules out opposite incidences when $\dim X=4$. The result includes nonnested comparisons.

Indeed the real and imaginary parts of the two corresponding total fields belong to $X$, by the [disagreement region argument](two-prescribed-eigenspaces.md). At boundary points in the individual fluid, approach from $G$ and use equality of the total fields there and vanishing on the other wall. At native wall points use the boundary condition. Continuous vanishing gives the $H^1_0$ assertion by truncating each real row away from zero. Independence also follows below. This proves Theorem 2 from Theorem 1. A Gram matrix over any ball compactly contained in $C$ computes the ranks. No boundary differentiability of the eigenfunctions on all of $\partial C$ is required.

## 1. Reduction to polynomial relations on the sphere

We first recall why
$$
          \begin{pmatrix}
                 F_a(a)&F_b(a)\\
                 F_a(b)&F_b(b)
          \end{pmatrix}
                   \quad\text{is invertible}.                     \tag{1}
$$
The two patterns are linearly independent. A combination with zero far field would give a zero outgoing combination by Rellich's lemma, so the incident combination would vanish on $\partial D$. Divide by one exponential. The result is constant on each line perpendicular to $a-b$. Following such a line from a material point to an endpoint forces vanishing throughout the material, which is impossible for a nontrivial combination. For (1) use the optical identity from the [far-field isometry, Section 3](plane-waves-plus-regular-densities.md). For smooth incident densities $g$ and the far-field operator $\mathcal F$ with kernel $F_d(\theta)$, it reads
$$
      2\Re\langle g,c_k\mathcal Fg\rangle+\|c_k\mathcal Fg\|_2^2=0
$$
with $c_k\ne0$. Approximate any two weighted point masses at $a,b$ by smooth densities with uniformly bounded $L^1$ norm. The outputs converge uniformly to the combination of the columns by continuity of the kernel. If that combination vanishes at $a,b$ then the first term tends to zero, so the combination vanishes identically. This proves (1). The same argument with one mass gives $F_j(j)\ne0$.

Let $P,Q$ be complex homogeneous polynomials of degree $m$ in $n$ variables. All real linear relations among the $4s_m$ derivatives have the form
$$
              \Re\big(P(\nabla)U_a+Q(\nabla)U_b\big)=0 .            \tag{2}
$$
The coefficients of the real relation are recovered bijectively as real parts and negatives of imaginary parts of the polynomial coefficients. A relation in a patch holds throughout $E_D$. The real incident part is a trigonometric sum tending to zero at infinity and so vanishes identically. This follows by averaging the squared modulus on expanding balls, grouping equal frequencies first. The outgoing combination of differentiated scattered fields is therefore purely imaginary and must vanish. Indeed, conjugation also makes it incoming, so its far coefficient is zero. The differentiated asymptotics follow by differentiating the Green representation outside an enclosing sphere. In particular, after removing $(ik)^m$,
$$
                 P(\theta)F_a(\theta)+Q(\theta)F_b(\theta)=0
                                \qquad (\theta\in S^{n-1}).        \tag{3}
$$
If $b=-a$, evaluate also at $-\theta$. Both multipliers gain the same factor $(-1)^m$. The resulting matrix is invertible near $\theta=a$ by (1). Thus both polynomials vanish on an open patch of the sphere, hence identically by homogeneity. This proves the first assertion, including independence at $m=0$.

For $b\ne-a$ the four signed frequencies are distinct, hence (2) also forces
$$
                              P(a)=Q(b)=0.                         \tag{4}
$$
Conversely (3)–(4) give the **complex** zero identity in (2) before taking real parts, by Rellich's lemma. Consequently the real dimension of the relations at order $m$ is twice the complex dimension of the solution space of (3)–(4).

If (3) holds nontrivially at any order, choose such a pair and cancel all common polynomial factors, obtaining a coprime homogeneous pair $(P_0,Q_0)$ of degree $r$. It still satisfies (3) by continuity from the complement of the factors' zeros. Neither member vanishes identically, and $r\ge1$ by independence of the patterns. Every solution to (3) of any order has
$$
                       P Q_0 - Q P_0=0
$$
on the sphere where the pattern vector is nonzero, hence as an identity of homogeneous polynomials. Unique factorization gives
$$
                  (P,Q)=H(P_0,Q_0),\qquad \deg H=m-r               \tag{5}
$$
with $H$ homogeneous for nonzero solutions. This proves uniqueness of the reduced pair up to a common scalar. In particular the complex dimension of the relations is at most $s_{m-1}$. This proves the second assertion in Theorem 1.

## 2. A planar first derivative relation is impossible

Suppose $n=2$, $b\ne-a$ and there is a nontrivial relation at order one. Write $P(\theta)=v\cdot\theta$, $Q(\theta)=w\cdot\theta$ for constant complex vectors $v,w$, with the dot product extended bilinearly. By (3) both vectors are nonzero and they are independent over $\mathbb C$, since proportionality would give dependence of the two far fields on an open patch and hence everywhere. By (4) and the complex identity,
$$
                      Z=v U_a+w U_b,\qquad \operatorname{div} Z=0.
$$
Take a small simply connected exterior patch abutting a regular arc of $\partial D$. In that patch write $Z=J\nabla\psi$ with $J$ counterclockwise rotation by $\pi/2$ and $\psi$ complex. The potential exists by the divergence equation. Its gradient extends continuously to the arc and vanishes there. In particular $\psi$ has a constant boundary trace there, by tangential integration. The Helmholtz equations for the two components imply
$$
                       \nabla(\Delta\psi+k^2\psi)=0 .
$$
Adjust the additive constant of $\psi$ to make $\Delta\psi+k^2\psi=0$. Choose a unit complex number $\lambda$ making its constant boundary value real after multiplication by $\lambda$. The real solution $\Im(\lambda\psi)$ has both zero value and zero normal derivative on the arc. It vanishes by Cauchy uniqueness, for example by extending it by zero across the arc and applying interior analyticity to the distributional equation. Hence $\Im(\lambda Z)=0$ in the patch. Either component gives a nontrivial real linear relation among the four fields, since the matrix with columns $v,w$ is invertible. This contradicts independence at order zero.

The proof only requires a local potential on the fluid side. There is no condition on its periods around the obstacle components. It is important that (2) implies a complex identity for nonopposite directions. A divergence equation for just one real vector field would not give the contradiction.

## 3. Counting all orders and two further tests

Assume $b\ne-a$. If there is no reduced pair in (5), then $L_m(V)=4s_m$ at every order. Otherwise put
$$
       j=\mathbf 1_{\{P_0(a)\ne0\}}+\mathbf 1_{\{Q_0(b)\ne0\}} .
$$
For $m<r$ the rank is full. For $m\ge r$ the exact rank is
$$
                L_m(V)=4s_m-2\max(0,s_{m-r}-j).                   \tag{6}
$$
Indeed (4) asks for $H$ to vanish at the indicated directions. In positive degree the two point evaluations are independent because $a,b$ are nonparallel, as seen by raising separating linear forms to that degree. In degree zero one condition suffices. This proves (6).

In the plane $s_m=m+1$. If $r\ge2$ there are at most $m-1$ complex relations at order $m\ge1$. If $r=1$, Section 2 forces $j\ge1$, again giving at most $m-1$. Hence $L_m(V)\ge2m+6$, as asserted. In fact in the plane the deficiency at successive orders is either identically zero or
$$
            4(m+1)-L_m(V)=2\max(0,m+1-r-j),\qquad r+j\ge2 .
$$
Thus when $h=\dim X=4$, after the first deficient order the rank must increase by exactly two at every step. These tests use only the region $C$.

The actual patterns give a further shortcut. In any dimension, if
$$
        F_a(\theta)F_b(-\theta)-F_b(\theta)F_a(-\theta)
                         \not\equiv 0 ,
$$
then $L_m(V)=4s_m$ at every order by the same antipodal calculation as for opposite incidences.

## 4. All orders together in a hyperplane

There is a direction in which to test arbitrary orders simultaneously. Take the linear hyperplane
$$
                H=(a-b)^\perp.
$$
The following holds also in higher dimensions and for opposite directions. By derivatives along $H$ we mean derivatives in the spatial variable using a fixed orthonormal basis of $H$. The functions are still tested on an **open spatial set** in $\mathbb R^n$.

**Theorem 3.** The four fields and all their derivatives along $H$ of orders $1$ through $m$ are real linearly independent for every $m$. Thus for a matching comparison and the space $X$ of Theorem 2, the rank of these derivatives including order zero is at least
$$
                     4\binom{m+n-1}{n-1}.
$$
In fact for any fixed $D,k,a,b$ there are finitely many proper linear subspaces of $\mathbb R^n$ such that the conclusion holds with $H$ replaced by $v^\perp$ for **every** unit normal $v$ outside their union. Their union does not contain $a-b$. In the plane this leaves at most finitely many exceptional lines.

**Proof.** Write $\sigma_v$ for orthogonal reflection with normal $v$, and $\pi_v$ for projection onto $v^\perp$. Put $F=(F_a,F_b)$, a row. It suffices that
$$
                 \det\begin{pmatrix}F(\theta)\\F(\sigma_v\theta)\end{pmatrix}
                       \not\equiv0.                                 \tag{7}
$$
For $v=(a-b)/|a-b|$, $\sigma_v a=b$ and (1) applies. For general $v$ use (2) with arbitrary polynomials on $v^\perp$, now allowing mixtures of orders. The same outgoing argument gives
$$
       F_a(\theta)P(ik\pi_v\theta)+F_b(\theta)Q(ik\pi_v\theta)=0 .
$$
Reflection preserves the two arguments. Thus the multipliers both vanish on an open patch by (7). The patch avoids the fixed equator after shrinking, so it projects onto an open set in $v^\perp$. Both polynomials vanish identically.

Here are details for the finite union assertion. Consider
$$
     \mathcal H=\{T\in O(n):\det(F(\theta),F(T\theta))=0
                                    \text{ for all }\theta\},
$$
where the two rows go into the determinant. This is a closed subgroup. For composition work first on the dense open set where the three consecutive pattern vectors are nonzero, then use continuity. The inverse property follows by substitution. The group cannot act transitively on the sphere by (1). Let $\mathfrak h$ consist of the real skew matrices $B$ such that $\exp(tB)\in\mathcal H$ for all real $t$. It is a real subspace, by taking powers of $\exp(tB_1/j)\exp(tB_2/j)$ and passing to the limit as $j\to\infty$.

Every group element near the identity has logarithm in $\mathfrak h$. For completeness, split the skew matrices into $\mathfrak h$ and an orthogonal complement, and use $(B,C)\mapsto\exp(B)\exp(C)$ as local coordinates by the inverse function theorem. A sequence of group elements tending to the identity with nonzero complementary terms $C_i$ would give $\exp(C_i)\in\mathcal H$. Take a limit $Y$ of $C_i/\|C_i\|$ and integer powers nearest to $t/\|C_i\|$. Then $\exp(tY)\in\mathcal H$ for every $t$, a contradiction.

For each $v$ with $\sigma_v\in\mathcal H$ put
$$
                  M_v=\{u:uv^T-vu^T\in\mathfrak h\}.
$$
It contains $v$. Every unit vector in it is a reflection normal of the group, by rotating $v$ in the plane of $v,u$ and conjugating $\sigma_v$. Therefore it is proper by (1). Conversely every sufficiently close unit vector $u$ with $\sigma_u\in\mathcal H$ belongs to $M_v$. Indeed the product $\sigma_u\sigma_v$ is a small rotation on this plane, whose logarithm for $u\ne v$ is a nonzero scalar multiple of $uv^T-vu^T$. Compactness of the set of reflection normals gives the desired finite cover. No such subspace contains $a-b$, by (1).

## 5. A test using small translations instead of derivatives

Fix one of the good normals in (7), a point $x_0\in E_D$ and a small ball $B$ about it with closure in the exterior. For a sufficiently small closed ball $K$ about zero in $v^\perp$, the following family of vector functions of $h$ has dense real span in $C^p(K;\mathbb R^4)$ for every finite nonnegative integer $p$.
$$
 h\longmapsto\big(\Re U_a(x+h),\Im U_a(x+h),
                   \Re U_b(x+h),\Im U_b(x+h)\big),\qquad x\in B . \tag{8}
$$
The norm uses all derivatives through order $p$ on the closed ball in the hyperplane. The same coefficients must approximate all four components together. For a matching comparison with $\dim X=4$, this holds for **any** real basis of $X$ on every such ball compactly inside $C$, taking $K$ small enough. Indeed the basis is related to the four fields by an invertible real matrix.

To prove the assertion take a path from $x_0$ to the far exterior in $E_D$ and make the radius of $K$ small enough that $B$, the path, and the exterior of a sufficiently large sphere still avoid the obstacle under all the translations in $K$. This uses compact clearance of a finite path. Thus $B$ belongs to the unbounded component of the open set of $x$ satisfying $x+K\subset E_D$.

If density fails, by Hahn–Banach there are two continuous complex-linear functionals $A,B_1$ on complex $C^p(K)$, not both zero, with
$$
               \Re\big(A[U_a(x+\cdot)]+B_1[U_b(x+\cdot)]\big)=0
                              \qquad(x\in B).
$$
Indeed extend each of the four real scalar functionals complex linearly and pair them as in (2). This identity continues to the far exterior by real analyticity, using uniform analytic radii on compact sets of translates. The real incident terms again vanish separately from the real part of the outgoing sum. The far coefficient of that outgoing sum must therefore vanish. Translation gives
$$
        F_a(\theta) A[e^{ik(\pi_v\theta)\cdot h}]
             + F_b(\theta) B_1[e^{ik(\pi_v\theta)\cdot h}]=0 .
$$
The asymptotics hold in $C^p(K)$ by the differentiated exterior representation. The two multipliers are entire functions of $\pi_v\theta$ after complexification in $v^\perp$. By reflection and (7) both vanish on an open set, hence identically. Their Taylor coefficients show that both functionals annihilate every polynomial. Polynomials are dense in $C^p(K)$. To see this, dilate a function slightly inward in its argument to make it defined on a larger ball, multiply by a smooth cutoff there and convolve with a Gaussian. Letting the convolution width tend to zero gives approximation with derivatives through order $p$. Each convolution extends to an entire function and can be approximated with derivatives by its Taylor polynomials. This contradiction proves (8).

In particular, no nontrivial finite real linear combination of shifted rows and their derivatives along the hyperplane, at distinct shifts in such a small ball, can vanish throughout $B$. The evaluation functionals at distinct shifts and multi-indices are independent by local polynomial tests with smooth cutoffs. A single choice of the shift radius from this clearance works for all finite derivative orders.

## 6. Coefficients made of arbitrary plane waves

Both the independence in Theorem 3 and the translation assertion have the following strengthening. Let $\Gamma\subset\mathbb R^n$ be an arbitrary finite set of distinct vectors, with no unit length condition. Let $f_1,\ldots,f_4$ denote the four real rows. The vectors of functions on $K$
$$
         \left(e^{ik\gamma\cdot x} f_j(x+\cdot)\right)_{
                       \gamma\in\Gamma,\ 1\le j\le4},\qquad x\in B,
                                                                    \tag{9}
$$
have **complex** span dense in $C^p(K;\mathbb C^{4|\Gamma|})$. For example all the derivatives of Theorem 3 are independent over the field of quotients of finite complex linear combinations of plane exponentials, by applying evaluations of derivatives at zero and clearing denominators. This is a linear statement involving derivatives, complementary to the [polynomial tests without derivatives](polynomials-of-the-four-real-fields.md).

Indeed a continuous complex-linear relation on (9) can be written by a constant invertible change of rows with $U_a,U_b,\bar U_a,\bar U_b$ in place of the real rows. Continue it to infinity as in Section 5. The sum of all incident terms is a finite sum of plane exponentials tending to zero. It vanishes after grouping by frequency. Write $x=r\theta$ in the remaining relation and multiply by $r^{(n-1)/2}$. The leading sum has phases
$$
               \exp\big(ikr(\gamma\cdot\theta\pm1)\big),
                    \qquad\gamma\in\Gamma,
$$
and the error tends to zero. On an open dense set of $\theta$ all the displayed radial frequencies are distinct, by avoiding the finitely many proper affine sections of the sphere. Averaging in $r$ against each opposite phase gives zero for every coefficient. By continuity this holds for all $\theta$. For the plus sign at each $\gamma$ we have exactly the two-function equation of Section 5. For the minus sign the matrix in (7) is conjugated and the projected frequency has a minus sign. The same argument therefore kills all functionals, proving the assertion.

For opposite waves, independence at a single homogeneous order in Theorem 1 likewise holds over the same coefficient field even for derivatives in **all** spatial directions. After separating the phases, use $\theta,-\theta$ and (1) for the two homogeneous multipliers, and likewise for the conjugate pattern pair.

## 7. What changes if one adds undifferentiated terms in the plane?

Suppose $n=2$, $b\ne\pm a$. Consider a real linear relation among the four fields and their first derivatives on an open patch. The same argument separating the incident and scattered terms as in Section 1 gives a complex relation
$$
          v\cdot\nabla U_a+w\cdot\nabla U_b+\alpha U_a+\beta U_b=0
                                                                     \tag{10}
$$
with constant complex coefficients, and $\alpha=-ikv\cdot a$, $\beta=-ikw\cdot b$. If nontrivial, $v,w$ must be independent. Otherwise the derivative term is a single directional derivative $v_0\cdot\nabla f$ with $v_0\ne0$ and $f$ a nontrivial combination of $U_a,U_b$. On a boundary patch with $v_0\cdot\nu\ne0$ the normal derivative of $f$ would vanish, contradicting Cauchy uniqueness. Such a patch exists by taking a supporting point in a nonzero real or imaginary direction of $v_0$. If there is no derivative term, independence is immediate.

Let $\ell$ be the unique complex vector with $\ell\cdot v=-\alpha,\ \ell\cdot w=-\beta$. Then on each connected boundary component, with $\nu$ the normal into the exterior, there is a **nonzero** constant $c$ such that
$$
           v\,\partial_\nu U_a+w\,\partial_\nu U_b
                          = c\,e^{\ell\cdot x} J\nu .              \tag{11}
$$
To verify this set $Z=vU_a+wU_b$ and use (10) to write $e^{-\ell\cdot x} Z=J\nabla\psi$ locally. Applying the Helmholtz equation to $Z$ gives
$$
        \Delta\psi+2\ell\cdot\nabla\psi+(\ell\cdot\ell+k^2)\psi
                          =\text{constant}.
$$
On each arc $\nabla\psi=0$, so $\psi$ has constant trace and the Hessian kills the tangent. Its trace is constant there by the displayed equation. Hence the Hessian equals $c\nu\nu^T$ along that arc with constant $c$, giving (11). The boundary derivatives used here are continuous by local $C^1$ regularity of the original fields up to $C^2$ walls. The constants agree on overlapping patches by (11). Zero would give zero Cauchy data for both fields on a patch, which is impossible.

In particular **neither obstacle in a matching comparison can have an exposed transverse crossing with the other** if (10) holds for its fields. At such a point each total field vanishes along its own boundary and along the exposed arc of the other wall in its exterior. Taking the two independent tangential derivatives shows its gradient is zero. This contradicts (11). For a region with $h=4$ it follows that in the presence of such a crossing all twelve functions consisting of a real basis and its two first derivatives must be independent for a nonopposite match.

**What worked.** Reflection pairs two different observation directions without changing a tangential derivative multiplier. The optical identity supplies the two observation directions independently of the obstacle. In the plane a first-order homogeneous relation would give a complex potential whose boundary condition forces a real dependence.

**What remains.** The tests apply to one prescribed pair even if it fails in isolation. They do not show that the eigenspace of every possible region must violate one of these conditions. In particular the simultaneous approximation in (8) gives no control of the size of the coefficients or convergence at the walls.

[Finite checks](check_derivative_ranks.py) test the polynomial counts, reflection and projection formulas, separation of the exponential factors, and the signs in the local potential calculation.

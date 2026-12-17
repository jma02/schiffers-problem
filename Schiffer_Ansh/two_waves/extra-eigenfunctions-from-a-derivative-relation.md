# Extra eigenfunctions from a relation between first derivatives

Let two different bounded sound-soft obstacles with $C^2$ boundaries and connected exteriors in $\mathbb R^n$, $n\ge2$, give identical full complex far fields for two prescribed distinct directions $a,b$ at a fixed $k>0$. Allow disconnected material. Write $G$ for the unbounded common exterior. Let $C$ be **any** nonempty connected component of $E\setminus\overline G$, where $E$ is either individual exterior. Define
$$
 \begin{aligned}
  X &=\{f\in H^1_0(C;\mathbb R):\Delta f+k^2 f=0\},\\
  L_1(X)&=\dim_{\mathbb R}\operatorname{span}
                      \{\partial_l f: f\in X,\ 1\le l\le n\}.
 \end{aligned}
$$
The derivatives are functions in the interior and need not themselves be Dirichlet eigenfunctions. This count can be made on any one open ball in $C$ by analyticity.

**Theorem 1.** For every prescribed pair, including opposite directions,
$$
                     \dim X\ge4,\qquad L_1(X)\ge4n .              \tag{1}
$$
More precisely, write $V$ for the span of the real and imaginary parts of the two total fields of $E$ on $C$. Either their $4n$ first derivatives are independent or
$$
          L_1(V)=4n-2,\qquad \dim X\ge6,\qquad L_1(X)\ge6n-2.       \tag{2}
$$
The second alternative is impossible for opposite directions and in dimension two. In particular, for **any** dimension, if $\dim X=4$, a single nontrivial real relation among the first derivatives of a basis of $X$ rules out a match. For example in three dimensions the necessary count is twelve, and it is at least sixteen in (2).

This improves the [earlier bound on derivatives of the four physical fields](derivatives-of-the-four-real-total-fields.md) as a test on the whole eigenspace. No affine relation between measured patterns is assumed. There need be no smoothness of the entire boundary of $C$, no common enclosure and no restriction on additional components of the two obstacles.

## 1. Multiplication by a coordinate

There is at least one such $C$ since distinct solids differ on a nonempty open set. The regions are bounded since $G$ contains the exterior of a ball. Put $U_d(x)=e^{ikd\cdot x}+w_d(x)$ for the total fields of $E$ with outgoing corrections $w_d$. They vanish on the boundary of $C$. On the native wall this is the Dirichlet condition. Elsewhere on the boundary of $C$ in $E$ the other wall faces $G$ and we use equality of the fields there by Rellich's lemma and continuation. Truncating real and imaginary parts at small absolute heights proves membership in $H^1_0(C)$ as in the [disagreement region argument](two-prescribed-eigenspaces.md). Local boundary regularity on the native wall gives finite energy on this bounded region.

If $b=-a$, the four fields and their $4n$ first derivatives at order one are independent within each order by [the homogeneous derivative theorem, Section 1](derivatives-of-the-four-real-total-fields.md). Briefly, for a real relation one writes the real part of an outgoing combination plus an incident sum. The real incident sum must vanish at infinity, hence identically. The outgoing combination is then also incoming and vanishes. Its far-field equation at $\theta$ and $-\theta$ gives two equations for the same two polynomial multipliers up to a common sign. The two-by-two matrix is invertible near $\theta=a$ by the optical identity proved there. This yields (1). The exclusion of (2) in the plane for nonopposite directions is Section 2 of that theorem.

Now let $b\ne -a$. The four signed frequencies are distinct. This gives $\dim V=4$ by continuation from $C$ and independence of the four exponentials at infinity. Write each real relation at order one uniquely in the form
$$
            \Re\sum_{d=a,b} q_d\cdot\nabla U_d=0,\qquad q_d\in\mathbb C^n,
$$
with bilinear dot products. Continuing to $E$, then separating the incident and outgoing parts as above, gives
$$
        q_d\cdot d=0\quad(d=a,b),\qquad
        \sum_{d=a,b} q_d\cdot\nabla U_d=0                         \tag{3}
$$
as a complex identity. In particular the relation space is complex in these coordinates. It has complex dimension at most one by the [homogeneous count](derivatives-of-the-four-real-total-fields.md), Section 1. Indeed the far-field multipliers $q_d\cdot\theta$ of any nonzero relation are independent linear forms, since the two patterns are independent. The determinant of two rows of multipliers vanishes on the sphere and hence identically by homogeneity. The two forms of the first row are coprime, so any second row is a constant multiple. In a nonzero relation neither $q_d$ can vanish.

Assume (3) is nontrivial, so $L_1(V)=4n-2$. Define one complex function
$$
                       T(x)=\sum_{d=a,b}(q_d\cdot x) U_d(x).        \tag{4}
$$
Coordinate multiplication preserves $H^1_0(C)$ on a bounded set. Moreover
$$
                   (\Delta+k^2)T=2\sum_{d=a,b}q_d\cdot\nabla U_d=0 .
$$
Thus $\Re T,\Im T$ belong to $X$. They are independent modulo $V$ since the linear terms multiplying the incident exponentials in (4) cannot be canceled by any combination with constant coefficients.

Here and below, to check this last inference, continue a proposed equality from $C$ to $E$. On a ray $x=r\omega$ the outgoing terms from (4) and its first derivatives are $O((1+r)r^{-(n-1)/2})=o(r)$. Divide by $r$ and choose $\omega$ in the open dense set where the signed frequencies on the ray are distinct. Averaging after multiplication by the conjugate exponential of each frequency shows that every leading coefficient on this ray vanishes. Varying $\omega$ then gives vanishing of the coefficient vectors. For terms of degree zero alone use the same argument without dividing, since the outgoing fields and their derivatives decay.

## 2. Independence of all derivatives of the extra fields modulo the original ones

We claim that the $2n$ first derivatives of $\Re T,\Im T$ are independent modulo the first derivatives of $V$. Suppose to the contrary that
$$
         \Re\left(\alpha\cdot\nabla T+
                 \sum_{d=a,b} r_d\cdot\nabla U_d\right)=0,        \tag{5}
$$
where $\alpha\in\mathbb C^n$ is nonzero. The degree-one ray argument just given forces $\alpha\cdot a=\alpha\cdot b=0$. We use the lower-order terms of (5) as well.

Write $Q_d(\theta)=q_d\cdot\theta$, $R_d(\theta)=r_d\cdot\theta$, $A(\theta)=\alpha\cdot\theta$ and $F_d=w_d^\infty$. By (3),
$$
                          Q_a F_a+Q_b F_b=0 .                      \tag{6}
$$
The correction $T^s=\sum_d(q_d\cdot x)w_d$ in (4) is outgoing. Indeed it solves the Helmholtz equation by (3), and its potentially growing leading coefficient vanishes by (6). Explicitly, for $x=\rho\theta$, the expansion of each $w_d$ has the form
$$
 e^{ik\rho}\rho^{-(n-1)/2}
       \big(F_d(\theta)+\rho^{-1}G_d(\theta)+O(\rho^{-2})\big).
$$
This expansion with smooth coefficients and differentiable remainders follows by expanding the outgoing Green representation on a fixed enclosing sphere. For the kernel, expand $|\rho\theta-y|=\rho-\theta\cdot y+O(\rho^{-1})$ in powers of $\rho^{-1}$ for bounded $y$ and use the outgoing Hankel expansion through the next term. The same expansion under radial differentiation after removal of the exponential and power has remainder $O(\rho^{-3})$ for the differentiated bracket. Thus $T^s$ satisfies the radiation condition with smooth far field $F_T=\sum_d Q_d G_d$.

The incident sum in (5) now has degree zero, so separation at infinity again makes (5) a complex identity before taking real parts. In particular
$$
                     A F_T+R_a F_a+R_b F_b=0 .                     \tag{7}
$$
The forward value $F_a(a)$ is nonzero by the one-wave optical identity. Also $Q_b(a)\ne0$. Otherwise both $Q_d(a)$ would vanish by (3), and differentiating (6) at $a$ in tangent directions would give $q_a F_a(a)+q_b F_b(a)=0$ since both vectors are tangent. This contradicts their independence. Likewise $Q_a(b)\ne0$. Thus $A,Q_a,Q_b$ are independent linear forms by evaluating at $a,b$.

Eliminating $F_b$ in (6)–(7) near $a$ gives
$$
             K=R_a Q_b-R_b Q_a=-A Q_b F_T/F_a .
$$
The homogeneous quadratic polynomial $K$ is divisible by the linear form $A$ **as a complex polynomial**, even for nonreal $\alpha$. Indeed on a real neighborhood of $a$ in $\mathbb R^n$ we have $K(x)=A(x)h(x)$ with the smooth function
$h(x)=-Q_b(x)F_T(x/|x|)/F_a(x/|x|)$ by homogeneity. Since $A(a)=0$, the degree-two coefficient at $a$ along every real vector $y$ gives $K(y)=A(y)\,dh(a)[y]$. This is the claimed polynomial identity.

Use $A,Q_a,Q_b$ as the first three complex linear coordinates. Setting $A=0$ in $K$ gives $R_a Q_b=R_b Q_a$ there. Coprimality of the two coordinate forms on that hyperplane implies
$$
              r_a=\beta_a\alpha+\lambda q_a,\qquad
              r_b=\beta_b\alpha+\lambda q_b
$$
for complex scalars $\beta_a,\beta_b,\lambda$. The complex version of (5) and (3) now yield
$$
              \alpha\cdot\nabla(T+\beta_a U_a+\beta_b U_b)=0.
$$
The function in parentheses belongs to $H^1_0(C;\mathbb C)$. Extend by zero. Its Fourier transform vanishes almost everywhere since the symbol $\alpha\cdot\xi$ is nonzero off a real linear subspace of measure zero. Thus the function is zero, contradicting the independence proved after (4).

This gives $L_1(X)\ge(4n-2)+2n=6n-2$ and proves Theorem 1.

## 3. More prescribed directions

**Theorem 2.** Suppose the patterns agree for $m\ge2$ distinct directions $d_1,\dots,d_m$, no two of which are opposite. Let $V$ now denote the $2m$-dimensional real space given by those total fields. Put $r=(2mn-L_1(V))/2$. Then $r$ is a nonnegative integer and
$$
     \dim X\ge 2m+2r,\qquad L_1(X)\ge 2mn+2\mathbf 1_{\{r>0\}}.      \tag{8}
$$

**Proof.** As in (3), the complex space $R$ of relations consists of arrays $q=(q_1,\dots,q_m)$ with $\sum_j q_j\cdot\nabla U_{d_j}=0$. Each $q_j\cdot d_j=0$ by separation of frequencies. Its complex dimension is $r$. Each member gives (4) with the sum over all $j$. The leading coefficients of those functions are the arrays themselves. Hence a complex basis yields $2r$ real functions independent modulo $V$.

For a real vector $v$ let $D_v$ act on array entries by $(D_v q)_j=(v\cdot d_j)q_j$. The leading coefficients of the derivatives, up to the factor $ik$, span
$$
                   M=\operatorname{span}_{\mathbb C}\{D_v R:v\in\mathbb R^n\}.
$$
Thus $L_1(X)\ge 2mn-2r+2\dim_{\mathbb C} M$. Choose $v$ avoiding all the finitely many hyperplanes $v\cdot d_j=0$. Then $D_v$ is invertible. If $r>0$ and $\dim M=r$, we have $M=D_v R$, so $R$ is invariant under every $D_v^{-1}D_w$. Choose $w$ for which the $m$ numbers $(w\cdot d_j)/(v\cdot d_j)$ are distinct. This again excludes only finitely many proper hyperplanes, since no two directions are parallel. Polynomial interpolation in this one diagonal operator gives all projections to individual entries. Thus $R$ contains a nonzero array supported on one entry.

That is impossible. A nonzero vector $q$ with $q\cdot\nabla U_d=0$ would give $(q\cdot\theta)w_d^\infty(\theta)=0$ in all directions, since $q\cdot d=0$. By continuity the far field would vanish identically, forcing the single incident exponential to vanish on the wall. Hence $\dim M\ge r+1$ when $r>0$, proving (8). $\square$

**What worked.** A lost derivative supplies a function with zero trace through coordinate multiplication. Its derivatives can be distinguished at infinity even though the eigenfunctions are counted only on $C$. This yields (1) without deciding whether the original first derivatives are always independent.

**Limit.** High multiplicity with sufficiently many independent derivatives passes these tests. The result does not show that an arbitrary region of disagreement violates (1). The [checks](check_extra_eigenfunctions.py) test the counts on explicit entire wave sums and the quadratic divisibility step and the diagonal projection argument. These examples test the algebra and do not model obstacles.

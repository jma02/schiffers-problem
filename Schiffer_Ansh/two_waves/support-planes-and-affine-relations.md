# Support planes and a restriction on the two measured patterns

Fix any two different unit directions $a,b$ at any positive frequency in $\mathbb R^n$, $n\ge2$. Write $F_a,F_b$ for the complex far fields of a bounded nonempty sound-soft obstacle with $C^2$ boundary and connected exterior. The material may be disconnected. Suppose there is a nonzero relation
$$
         \sum_{j=a,b}(\gamma_j+i q_j\cdot\theta) F_j(\theta)=0      \tag{1}
$$
on an open patch of observation directions. Use complex coefficients and bilinear dot products. Put
$$
  p_j=\gamma_j+i q_j\cdot j,\qquad c=(a+b)/2,\qquad t=(a-b)/2,
  \qquad L=\operatorname{span}_{\mathbb C}\{q_a,q_b\}.
$$

**Theorem.** Suppose a real unit vector is perpendicular to both $q_j$. If at least one $p_j$ is nonzero, then
$$
               |p_a|=|p_b|>0,\qquad
      \text{there is a real vector }v\in L\text{ with }t\cdot v\ne0.      \tag{2}
$$
This holds for a single obstacle. The perpendicular vector always exists in $n\ge5$, and in $n\ge3$ when the two $q_j$ are proportional.

**Consequences.**

* If only one combination of the fields is differentiated, so that $q_j=u_j q$ for some $q\ne0$ and $(u_a,u_b)\ne0$, the case $p_a=p_b=0$ is impossible. In $n\ge3$ the vector $q$ must therefore be a complex multiple of a real vector with nonzero dot product with $a-b$. This includes nonopposite directions. The real case is subject to the [flux identity](a-directional-factor-between-two-patterns.md).
* If $\Re q_a,\Im q_a,\Re q_b,\Im q_b$ are independent and $n\ge5$, then both $p_j$ vanish. Indeed no nonzero complex combination of the $q_j$ is real.
* If two different obstacles give both patterns, **every** relation (1) with a common real perpendicular must either satisfy (2) or have
$$
                  \gamma_a=\gamma_b=q_a\cdot a=q_b\cdot b=0.       \tag{3}
$$
In particular, a nonzero constant term in either multiplier excludes this last alternative. At opposite incidences the [opposite-direction test](at-most-one-affine-relation-between-two-patterns.md) already excludes both alternatives. The new restriction concerns the other angles.

## 1. A support point and its perturbation

Scale to $k=1$. Write $U_j=e^{ij\cdot x}+w_j$ for the total fields, with outgoing corrections $w_j$. Analyticity on the sphere, differentiation of the far-field expansions and Rellich's lemma give
$$
  \sum_{j=a,b}(\gamma_j U_j+q_j\cdot\nabla U_j)=P,\qquad
                  P=\sum_{j=a,b}p_j e^{ij\cdot x}                  \tag{4}
$$
throughout the exterior. Denote the wall by $\Gamma$, the normal into the fluid by $\nu$, and put
$$
               H=\sum_{j=a,b}q_j\partial_\nu U_j .
$$
The fields vanish on $\Gamma$, so $\nu\cdot H=P$ there. The normal derivatives are continuous by boundary regularity, for example local $W^{2,p}$ regularity with $p>n$.

Let $m$ be a common real unit perpendicular. Maximizing $m\cdot x$ on the closed material gives a point with $\nu=m$ and hence $P=0$. Suppose $P$ is not identically zero. Then $|p_a|=|p_b|>0$. After a common phase change of the coefficients, write
$$
        P=e^{ic\cdot x}S(t\cdot x),\qquad
        S(s)=2|p_a|\cos(s+\alpha),\qquad Y=e^{-ic\cdot x}H .
$$
Thus $\nu\cdot Y=S(t\cdot x)$ is real at every boundary point and $Y$ takes values in $L$.

Suppose $t$ annihilates all real vectors of $L$. There is a fixed real vector $w$ such that
$$
                   w\cdot\Im z=t\cdot\Re z\qquad(z\in L).          \tag{5}
$$
Indeed the right side defines a real linear functional of $\Im z$, since two lifts of the same imaginary part differ by a real member of $L$. Extend the functional to $\mathbb R^n$.

For $\epsilon>0$ small choose a point $x_\epsilon$ maximizing $(m+\epsilon w)\cdot x$ on the closed material. Since $\nu$ is parallel to $m+\epsilon w$ there and $m$ annihilates $L$, the imaginary part of the wall equation implies $w\cdot\Im Y(x_\epsilon)=0$. By (5), $t\cdot\Re Y(x_\epsilon)=0$. Along a subsequence tending to zero these points converge to a support point $x_0$ with normal $m$. In particular
$$
                z_0=\Re Y(x_0)\in m^\perp,\qquad t\cdot z_0=0 .
$$

On the tangent space $m^\perp$ at $x_0$, the derivative $B=d\nu(x_0)$ is real symmetric positive semidefinite. In local graph coordinates with upward normal $m$, it is minus the Hessian of a graph attaining a maximum there. Differentiate the real part of the wall equation at $x_0$ along the wall to get
$$
                  B z_0=S'(t\cdot x_0)\big(t-(t\cdot m)m\big).       \tag{6}
$$
Only continuity of $Y$ is needed. Indeed $\nu\cdot Y=(\nu-m)\cdot Y$ on the entire wall and the first factor is zero at $x_0$. Taking the scalar product with $z_0$ gives $z_0\cdot Bz_0=0$, so $Bz_0=0$ even if the support has flat directions. All zeros of $S$ are simple. Hence (6) forces $t$ parallel to $m$. In particular $t\cdot q_j=0$ for both $j$.

## 2. The case of derivatives perpendicular to the difference of incident directions

We show directly that if $t\cdot q_j=0$ for both $j$, then $P=0$. This part does not require a support point or equal moduli. Consider
$$
                W=\sum_{j=a,b}(q_j\cdot\nabla-i q_j\cdot c)U_j .
$$
The incident terms vanish separately, so $W$ is outgoing. Its boundary data are
$$
           W=P,\qquad \partial_\nu W=\operatorname{div}_\Gamma H_T
                          -i c\cdot H,\qquad H_T=H-P\nu .
$$
This is the [boundary differentiation formula](a-directional-factor-between-two-patterns.md), equation (8), summed by complex linearity. It follows by integrating the antisymmetric derivatives of $q_{j,l}\partial_i U_j-q_{j,i}\partial_l U_j$ against an extension of a wall test. The second derivatives of the test cancel. The interior Laplacian term has zero trace by $\Delta U_j=-U_j$. Thus the formula is valid in weak boundary pairings on a $C^2$ wall.

Integration by parts along the wall now gives
$$
 \begin{aligned}
       \int_\Gamma\bar W\,\partial_\nu W
        &=\int_\Gamma \big(-H\cdot(\nabla\bar P+i c\bar P)
                                      +P\partial_\nu\bar P\big)\\
        &=\int_\Gamma P\partial_\nu\bar P .
 \end{aligned}
$$
The omitted product vanishes pointwise since $\nabla\bar P+i c\bar P$ is parallel to $t$. The last integral is real by Green's identity in the material for the entire field $P$. The outgoing flux identity in the exterior therefore gives $\int |W^\infty|^2=0$. Rellich's lemma makes $W=0$, and hence $P=0$ on the wall. A sum of these two plane waves vanishing on the entire wall is zero everywhere. In fact $e^{-ic\cdot x}P$ is constant on lines perpendicular to $t$. From each interior material point follow such a line to the wall, and conclude by analyticity. This contradicts the assumption in Section 1 and proves (2).

## 3. When the incident terms cancel

For $q_j=u_j q$ and $P=0$ the wall equation gives $(q\cdot\nu)\partial_\nu\sum_j u_j U_j=0$. On an open patch $q\cdot\nu\ne0$ because every direction occurs as a normal. Cauchy uniqueness forces the combination to vanish throughout the exterior, impossible at infinity.

For a general relation with $P=0$, suppose there is a different obstacle having the same two patterns. Take a bounded nonempty component $C$ of an individual exterior outside the closure of the common unbounded exterior, on a side where such a component exists. Use the total fields on that side in (4). Their restrictions lie in the Dirichlet eigenspace at one in $H^1_0(C)$ by the [disagreement region argument](two-prescribed-eigenspaces.md). Every function in this space is orthogonal to every first derivative of any function in the space, by testing the two weak equations against coordinate multiples of the other function and subtracting. In (4) the sums of order zero and one therefore vanish separately. The two fields are independent on $C$ by continuation and their distinct incident waves at infinity, so both $\gamma_j=0$. The definition of $p_j$ gives (3). This completes the proof. $\square$

**What worked.** Perturbing a supporting direction selects a point even on a nonstrict support face. At that point the sign of the second derivative of the wall forces the remaining incident direction difference to be perpendicular to all differentiated terms. The outgoing flux then vanishes.

**Limit.** A real directional factor with $q\cdot t\ne0$ survives this argument. Testing an unrelated real direction $e\perp t$ does cancel the incident waves, but if $\partial_\nu U=e^{ic\cdot x}\rho$ with $\rho$ real for the differentiated combination $U$, the imaginary boundary flux is $-\int_\Gamma(c\cdot\nu)(e\cdot\nu)^2\rho^2$. There is no justification here for setting that integral to zero. A general pair of patterns need not satisfy (1). [Checks](check_support_planes.py) cover the real linear algebra, a degenerate support, and the flux cancellation.

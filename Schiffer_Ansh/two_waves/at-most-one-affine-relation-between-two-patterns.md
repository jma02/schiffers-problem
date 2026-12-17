# At most one affine relation between two matching patterns

Let $D,H$ be distinct sound-soft obstacles with $C^2$ boundaries and connected exteriors in $\mathbb R^n$, $n\ge2$. They can be disconnected and need not be nested. Fix any $k>0$ and distinct unit directions $a,b$. Suppose the two full complex patterns agree between the obstacles and denote them by $F_a,F_b$. Consider relations
$$
  (\gamma_a+q_a\cdot\theta)F_a(\theta)
           +(\gamma_b+q_b\cdot\theta)F_b(\theta)=0                \tag{1}
$$
on an open set of observation directions $\theta$. The coefficients are complex and the dot product is bilinear.

**Theorem 1.** The space of coefficients in (1) has complex dimension at most one. Equivalently, the $2n+2$ measured functions
$$
        F_a,\ \theta_1 F_a,\ldots,\theta_n F_a,\quad
        F_b,\ \theta_1 F_b,\ldots,\theta_n F_b
$$
have complex rank at least $2n+1$. Thus two independent relations certify uniqueness from these two directions alone. Neither direction has to be chosen in response to data.

**Theorem 2.** When $b=-a$, every nonzero relation in (1) requires
$$
 \begin{aligned}
 |\gamma_a+q_a\cdot a|&\ne|\gamma_b+q_b\cdot b|,\\
 \operatorname{span}_{\mathbb R}
       \{\Re q_a,\Im q_a,\Re q_b,\Im q_b\}&=\mathbb R^n .            \tag{2}
 \end{aligned}
$$
In particular the rank must be the full $2n+2$ in every dimension $n\ge5$ for opposite directions. It is also full in every dimension at opposition if a nonidentity orthogonal map $S$ fixing $a$ leaves both measured patterns invariant, or if some orthogonal $S$ with $Sa=b$ exchanges the two patterns under the same change of observation direction.

The [directional factor test](a-directional-factor-between-two-patterns.md) already excludes complex proportional derivative vectors at opposition. Here the two differentiated fields can be independent and the relations in Theorem 1 may have completely unrelated coefficients.

## 1. The matrix of two relations

Scale to $k=1$. Analyticity extends any relation to the whole sphere. The columns $F_a,F_b$ are independent. Indeed, otherwise a nonzero combination of the incident waves would have zero trace on a whole obstacle by Rellich's lemma. After division by one exponential, the combination is constant along lines perpendicular to $a-b$. Following such a line from any material point to the boundary gives the contradiction of vanishing on an open set.

Suppose two independent relations exist. Write their rows as a matrix $M(\theta)$ of affine polynomials in the real coordinates of $\theta$. Then $\det M$ vanishes on the unit sphere wherever the measured column vector is nonzero, hence on the entire sphere. A polynomial of degree at most two vanishing there is a multiple of $1-\theta\cdot\theta$, by its odd part and the quadratic form on unit vectors.

This multiple is nonzero. The entries in either row are independent as affine polynomials, since a common scalar affine factor would give a constant relation after cancellation. Thus they are relatively prime in the polynomial ring and at least one is nonconstant. An identically zero determinant would make the other row a polynomial multiple of this row by divisibility, and that multiple would have to be constant by the degree restriction.

In particular $M(0)$ is invertible. Multiply on the left by $M(0)^{-1}$ and write the result as
$$
                  I+B(\theta),\qquad B(\theta)=\sum_{j=1}^n B_j\theta_j .
$$
Its determinant is $1-\theta\cdot\theta$. Comparing coefficients in $\det(I+tB(\theta))$ gives trace zero and determinant $-\theta\cdot\theta$ for $B(\theta)$. The two-by-two characteristic identity gives
$$
     B(\theta)^2=(\theta\cdot\theta)I,\qquad
     B_j^2=I,\qquad B_jB_l=-B_lB_j\quad(j\ne l).                    \tag{3}
$$
The group they generate is finite, since each product is, up to sign, an ordered product with each index used at most once. Average the ordinary Hermitian inner product over this group. In the resulting inner product all $B_j$ are isometries and involutions, hence self-adjoint. Use an orthonormal basis for this inner product from now on, transforming fields and matrices together. In particular $B(\nu)$ preserves length for every real unit vector $\nu$.

## 2. A directional energy identity

Put $\mathcal D=-i\sum_j B_j\partial_j$ and take the column $U$ of the two total fields for either obstacle. Use the same basis for the incident column $I_{\rm inc}$. By (1) and Rellich's lemma,
$$
              U+\mathcal D U=P,\qquad
                        P= I_{\rm inc}+\mathcal D I_{\rm inc}      \tag{4}
$$
throughout its exterior. Indeed the outgoing derivative has multiplier $i\theta_j$ at infinity. Choose a real unit vector $e$ perpendicular to $a-b$. Both terms of the incident sum pick up the same unit phase under real translation along $e$, so
$$
                            \partial_e |P|^2=0 .                    \tag{5}
$$

Let $G$ be the unbounded common exterior. Choose a nonempty connected component $C$ of $E\setminus\overline G$ for an individual exterior $E$ on which such a component exists. Use the total fields of that exterior. This region is bounded and the entries of $U$ vanish on its boundary and belong to $H^1_0(C)$ by [the disagreement region argument](fractional-linear-ratios-of-two-patterns.md), Section 1. In particular the entries are Dirichlet eigenfunctions at one. They are nontrivial by continuation. For any two such eigenfunctions $f,g$,
$\int_C\bar f\,\partial_jg=0$, by subtracting the two weak tests with $X_j g$ and $X_j\bar f$ as in that proof. Thus $U$ and $\mathcal D U$ are orthogonal on $C$.

By (3), $\mathcal D$ is formally self-adjoint with square $-\Delta I$. Consequently $\|\mathcal D U\|_2^2=\|\nabla U\|_2^2$, first by integration by parts for compactly supported functions, then by approximation in $H^1_0(C)$. The eigenfunction equation yields
$$
            \int_C |P|^2=2\int_C |U|^2=2\int_C|\nabla U|^2.          \tag{6}
$$
Yet on every smooth piece of wall where $U=0$, (4) gives
$$
                 P=-i B(\nu)\partial_\nu U,\qquad
                             |P|^2=|\partial_\nu U|^2 .             \tag{7}
$$
This holds on the entire native wall and on the other boundary pieces in $E$.

Define the real symmetric tensor
$$
       T_{jl}=2\Re\big((\partial_j U)^*\partial_l U\big)
                          +\delta_{jl}(|U|^2-|\nabla U|^2),
$$
where the real part applies to the scalar product in the first term. Direct differentiation using $\Delta U=-U$ gives $\operatorname{div}T=0$. On the indicated walls $T\nu=|\partial_\nu U|^2\nu$. Thus
$$
            Z=(e\cdot X)\big(Te-|P|^2e\big)
$$
has zero normal component by (7), and (5) gives
$$
      \operatorname{div}Z=2|\partial_e U|^2+|U|^2-|\nabla U|^2-|P|^2.
$$
Its integral over $C$ is zero. To handle possible contacts, cut off within distance $\epsilon$ of the native wall, using a smooth transition to one by distance $2\epsilon$ with derivative $O(1/\epsilon)$. Off that wall the boundary of $C$ consists locally of smooth pieces of the other wall facing $G$, so the integration by parts with this cutoff has zero wall term. The derivative of the cutoff pairs with the normal component of $Z$ along native normal segments. That component is uniformly $o(1)$ there by continuity and (7) on the whole native wall. The collar has volume $O(\epsilon)$, giving a vanishing error. The displayed divergence is bounded, which justifies removal of the cutoff.

We conclude that $\int_C|P|^2=2\int_C|\partial_e U|^2$. Comparing with (6) forces every derivative perpendicular to $e$ to vanish in $C$. The zero extension of $U$ has the same property by $H^1_0$ membership. A compactly supported function constant along almost every line of even one fixed direction is zero. This contradiction proves Theorem 1.

## 3. Opposite incidences

Let $b=-a$ and assume one nonzero relation. In the original basis, denote the two scalar total fields by $U_a,U_b$. As in (4), on the same side and same region,
$$
   \sum_{j=a,b}(\gamma_j U_j-i q_j\cdot\nabla U_j)
       =p_a e^{ia\cdot X}+p_b e^{ib\cdot X},\qquad p_j=\gamma_j+q_j\cdot j .
                                                                    \tag{8}
$$
If $|p_a|=|p_b|$, a common phase makes the right side real, including the case it is zero. The imaginary parts of the two sums on the left, of orders zero and one respectively, are orthogonal by the eigenfunction calculation above. Thus each vanishes on $C$. The four real and imaginary parts of the two fields are real-linearly independent, and so are all their $4n$ first derivatives at opposite incidences by [the homogeneous derivative theorem](derivatives-of-the-four-real-total-fields.md). Therefore every coefficient is zero, a contradiction.

The right side of (8) now never vanishes. On the entire native wall the left side reduces to $-i\sum_j(q_j\cdot\nu)\partial_\nu U_j$. Every real unit vector is a wall normal somewhere by maximizing a linear function on the closed material. A unit vector orthogonal to the four vectors in (2) would force a zero. This proves (2).

If $F_j(S\theta)=F_j(\theta)$ and $S$ fixes both directions, applying $S$ to (1) gives a relation with the same $\gamma_j$ and derivative vectors $S^tq_j$. By Theorem 1 this is a scalar multiple of the original. Since both $p_j$ stay unchanged and one is nonzero, the scalar is one. Condition (2) then forces $S=I$. If $S$ exchanges directions and $F_a(S\theta)=F_b(\theta)$, $F_b(S\theta)=F_a(\theta)$, the new relation instead interchanges $p_a,p_b$. Proportionality under this exchange would give equal moduli, again impossible. This proves Theorem 2. $\square$

**What worked.** Normalizing the two relations supplies a matrix acting isometrically at every wall normal. A single direction perpendicular to $a-b$ gives a boundary energy identity that conflicts with the volume energy, even without smoothness of the whole region of disagreement.

**Limit.** Two arbitrary measured columns may have no affine relation at all. This proves a rank requirement and a conditional uniqueness result. The [checks](check_affine_relations.py) verify the matrix algebra for nonorthonormal examples and the directional energy constant independently on a box.

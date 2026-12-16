# Two matching far fields cannot have a fractional linear ratio

Let $D,D'$ be distinct bounded nonempty sound-soft obstacles in the plane, with $C^2$ boundaries and connected exteriors. They may be disconnected, intersect, or have common components. Fix $k>0$ and two distinct incident directions $a,b$, including the possibility $b=-a$. Suppose the two full complex far fields agree between the obstacles for both incidences. Write
$$
      F_j(\theta)=u_D^\infty(\theta,j)=u_{D'}^\infty(\theta,j)
                    \quad(j=a,b),\qquad z=\theta_1+i\theta_2 .
$$

**Theorem 1.** The four complex functions of observation direction
$$
                       F_a,\quad zF_a,\quad F_b,\quad z F_b        \tag{1}
$$
are linearly independent over $\mathbb C$ on every open arc.

In particular if the measured columns have a ratio $(\alpha+\beta z)/(\gamma+\delta z)$, the two prescribed waves determine the obstacle uniquely. The test is the homogeneous identity after multiplying by the denominator, so it is unnecessary to divide by a pattern at its zeros. The theorem is a necessary condition for nonuniqueness and does not assert the existence of an obstacle producing such a ratio.

**Theorem 2.** In any nonempty connected region of disagreement specified below, the four real parts and imaginary parts of the two total fields, together with their eight first derivatives, are **twelve independent real functions**. For every $m\ge1$, all derivatives of orders **zero through $m$ together** have real span of dimension at least
$$
                                  4m+8 .                            \tag{2}
$$
Both statements hold on any nonempty open part of that region. In particular if its real Dirichlet eigenspace at $k^2$ has dimension four, one can use any real basis of it in these tests. A larger eigenspace must satisfy the same lower bounds for the span formed using its entire basis.

The proof of Theorem 1 uses a volume identity for two fields in a bounded region. It does not use an asymptotic regime of the obstacles, a genericity hypothesis, or bounds on their size or number of components.

## 1. What a dependence would imply inside a bounded region

Scale to $k=1$ and rotate so that $a,b$ have the same first component $c$, with $0\le c<1$. Use the bisector for the first axis, or an axis perpendicular to $a$ in the opposite case. Rotation multiplies $z$ by a constant phase and does not change the rank. Denote position by $(x,y)$ and put
$$
                 D_+=-i\partial_x+\partial_y,\qquad
                 D_-=-i\partial_x-\partial_y .
$$
They have symbols $z,\bar z$ on unit plane waves, $D_-D_+=-\Delta$, and they are formal adjoints of one another in the complex $L^2$ inner product.

The far fields are analytic on the circle by the boundary integral formula. If (1) were dependent on an arc there would be complex constants $u_a,u_b,v_a,v_b$, not all zero, with
$$
               z(u_a F_a+u_b F_b)+v_a F_a+v_b F_b=0               \tag{3}
$$
on the whole circle. For either obstacle let $U_j=e_j+w_j$ be its total field for $e_j(X)=\exp(ij\cdot X)$, where $w_j$ is outgoing. Put
$$
              U=u_aU_a+u_bU_b,\qquad V=v_aU_a+v_bU_b .
$$
An outgoing derivative $D_+w_j$ has far field $z F_j$ by differentiating the exterior representation. Hence the outgoing part of $D_+U+V$ vanishes by (3) and Rellich's lemma. In each individual exterior,
$$
 \begin{aligned}
           D_+U+V&=P,\qquad P=\sum_{j=a,b}((j_1+ij_2)u_j+v_j)e_j,\\
           D_-V+U&=Q,\qquad Q=D_-P .
 \end{aligned}                                                      \tag{4}
$$
The second line follows by applying $D_-$ to the first and using the Helmholtz equation. Both $P$ and $Q$ have $x$ derivative $ic$ times themselves.

Let $G$ be the unbounded common exterior and $E$ either individual exterior. Choose any nonempty connected component $C$ of $E\setminus\overline G$. Such a choice exists on at least one side since the distinct open solids are interiors of their closures. The set $C$ is bounded. Use (4) for the obstacle with exterior $E$. The two total fields vanish on $\partial C$. On the native wall this is the boundary condition. At a point of $\partial C$ inside $E$, the other wall is smooth, with its local exterior side in $G$ since this side is connected and meets $G$. Equality of the full patterns gives equality of the total fields on $G$ by Rellich's lemma, hence the zero traces there as well.

Each total field belongs to $H^1_0(C)$ on restriction. Its value and first derivatives are continuous up to the native boundary by the usual Dirichlet regularity on $C^2$ walls, and it is smooth elsewhere in $E$. For each real part or imaginary part, truncating to zero where its modulus is below $\eta$ by subtracting $\eta$ from the magnitude and taking the positive part gives functions supported compactly inside $C$, converging in $H^1$ as $\eta\downarrow0$. This uses no global boundary regularity of $C$. In particular $U,V$ are Dirichlet eigenfunctions there, allowing zero. They are not both zero, by continuation to infinity and independence of the distinct incident exponentials modulo decaying terms.

For any two complex eigenfunctions $f,g\in H^1_0(C)$ at one, we have
$$
                          \int_C \bar f\,\partial_j g=0
                               \qquad (j=x,y).                    \tag{5}
$$
Indeed use $x_j g$ in the weak equation for $\bar f$ and $x_j\bar f$ in that for $g$ and subtract. The resulting integral of $g\partial_j\bar f-\bar f\partial_j g$ is zero. Integration by parts gives (5). Also $\|D_\pm f\|_2^2=\|\nabla f\|_2^2=\|f\|_2^2$, since integration by parts cancels the two mixed terms, first for compactly supported smooth functions and then by approximation. Here norms are on $C$. Consequently (4) gives
$$
           \int_C |P|^2=\int_C |Q|^2=\|U\|_2^2+\|V\|_2^2=:M>0 .   \tag{6}
$$

## 2. A contradiction from the two boundary products

Write
$$
                   S=|P|^2+|Q|^2,\qquad R=P\bar Q .
$$
Both depend only on $y$. Indeed $P_x=icP$, $Q_x=icQ$. Equations (4) and $D_+Q=P$ imply
$$
              P_y=cP-Q,\qquad Q_y=P-cQ .
$$
It follows in particular that
$$
              R'=|P|^2-|Q|^2\ \text{is real},\qquad S'=2c R'.     \tag{7}
$$
We will prove
$$
 \begin{aligned}
              2M&=\int_C \operatorname{div}((x,y)S),\\
           2\int_C U\bar V&=\int_C
                  \operatorname{div}\big((1,-i)(x-iy)R\big).
 \end{aligned}                                                      \tag{8}
$$
The choice of the second vector field is important. It removes two factors of the complex normal from the boundary product.

For solutions $f,g$ put
$$
 T(f,g)=\nabla f\otimes\nabla\bar g+\nabla\bar g\otimes\nabla f
                 +(f\bar g-\nabla f\cdot\nabla\bar g)I .
$$
This is symmetric, has divergence zero by the equation, and has trace $2f\bar g$ in dimension two. Thus, writing $X=(x,y)$ and $JX=(-y,x)$,
$$
 \operatorname{div}(T(f,g)X)=2f\bar g,\qquad
                 \operatorname{div}(T(f,g)JX)=0 .                 \tag{9}
$$
Use bilinear dot products in these identities, with conjugation just as displayed. On any smooth wall on which $f=g=0$, for either unit normal $\nu$ we have
$$
                      T(f,g)\nu=\nu\,\partial_\nu f\,
                                            \overline{\partial_\nu g}.
$$
Let $n=\nu_1+i\nu_2$. Taking the traces in (4) gives
$$
              \partial_\nu U=i\bar n P,\qquad
              \partial_\nu V=i n Q .
$$
Consequently the sum of the two diagonal products is $S$ and the mixed product is $\bar n^2 R$. As
$$
              (X+iJX)\cdot\nu=(x-iy)n ,
$$
both vector fields
$$
 \begin{aligned}
     B_1 &= (T(U,U)+T(V,V))X-X S ,\\
     B_2 &= T(U,V)(X+iJX)-(1,-i)(x-iy)R
 \end{aligned}
$$
have zero normal component on each of these walls.

To justify integration on $C$, use a smooth cutoff in the distance to the native boundary, zero up to distance $\eta$ and one beyond $2\eta$, with derivative bounded by $C_0/\eta$ in the collar. On the support away from the native boundary, $\partial C$ is locally just a smooth arc of the other wall as in Section 1. Thus integration by parts against the cutoff has no wall term, using a finite partition on its compact support near $\overline C$. The term with the derivative of the cutoff tends to zero. The native collar has area $O(\eta)$ and the scalar product of $B_i$ with the distance gradient is $o(1)$ there by uniform continuity, since the gradient is the normal at the nearest native wall point. Here the zero normal component holds on the **whole native boundary** by (4). The divergences in (9) and those of the explicit subtracted fields are bounded on $C$. Passing to the limit proves (8), even for contacts where $C$ itself has no smooth boundary chart.

Finally use (6) to expand the first line of (8), and take the real part of the second. Since $(\partial_x-i\partial_y)(x-iy)=0$ and $R'$ is real, we obtain
$$
                  -2M=\int_C y S',\qquad
          2\Re\int_C U\bar V=-\int_C y R' .
$$
Substitution of (7) gives
$$
             M=2c\,\Re\int_C U\bar V
                  \le c\big(\|U\|_2^2+\|V\|_2^2\big)=c M .        \tag{10}
$$
This contradicts $M>0$ and $0\le c<1$, including $c=0$. Theorem 1 follows.

## 3. Counting derivatives of different orders together

The real and imaginary parts of $U_a,U_b$ are independent by [the four real fields proof](two-prescribed-eigenspaces.md). The [homogeneous derivative theorem](derivatives-of-the-four-real-total-fields.md), Sections 1–2, proves that their eight first derivatives are independent for any two distinct directions. Equation (5) makes the two spans orthogonal on $C$. This proves the twelve-function assertion without having to decide whether an [affine derivative relation in an individual exterior](flux-test-for-linear-derivative-relations.md) can ever occur. In fact (5) separates a Dirichlet eigenspace and the span of its first derivatives on any bounded open set in any dimension.

Represent constant coefficient differential operators of order at most $m$ by Laurent polynomials in $z$ with exponents $-m,\ldots,m$. Use $D_+^j$ for $z^j$ and $D_-^j$ for $z^{-j}$, $j>0$. This suffices since the ordinary derivatives are linear combinations of $D_\pm$ and $D_+D_-=1$ on Helmholtz solutions at $k=1$. Conversely each such power is a combination of ordinary derivatives. Thus the desired real span is the image of
$$
               (p,q)\mapsto\Re(p(D)U_a+q(D)U_b),                  \tag{11}
$$
where $p(D)$ denotes this substitution and the coefficients may be complex. The domain has real dimension $4(2m+1)$.

Every kernel element of (11) satisfies
$$
                          p(z)F_a+q(z)F_b=0 .                    \tag{12}
$$
Indeed the relation extends to the individual exterior. The real part of its incident sum decays and hence vanishes by averaging against the distinct frequencies along a generic ray. The outgoing remainder is purely imaginary, so also incoming and zero. One can see this by comparing the outgoing expansion and its conjugate along sequences of radii with $e^{2ir}=1$ and $e^{2ir}=-1$, then applying Rellich's lemma. With $\zeta_j=j_1+ij_2$ the conditions from the real part of the incident sum are
$$
 \begin{cases}
    p(\zeta_a)=q(\zeta_b)=0,& b\ne-a,\\
    p(\zeta_a)+\overline{q(\zeta_b)}=0,& b=-a .
 \end{cases}                                                       \tag{13}
$$
Conversely (12) and (13) suffice, again by Rellich's lemma.

If no nonzero ordinary polynomial pair satisfies (12), multiplying through by $z^m$ shows that the rank is $4(2m+1)$ at every order. Otherwise take an ordinary polynomial pair $(p_0,q_0)$ satisfying (12) and cancel its common factors. The identity persists by continuity. Neither entry is identically zero by Theorem 1. The reduced pair is unique up to scale, since the determinant of any two pairs vanishes on an arc and thus identically. Set $r=\max(\deg p_0,\deg q_0)$. Theorem 1 gives $r\ge2$. Coprimality gives all solutions to (12) in (11) as
$$
                (p,q)=z^{-m}H(z)(p_0,q_0),\qquad
                                \deg H\le2m-r .                   \tag{14}
$$
A negative degree bound requires $H=0$.

For $r\ge3$ the real dimension in (14) is at most $4m-4$ when $m\ge1$. For $r=2$ the kernel is zero at $m=1$ by the twelve-function assertion. Thus $p_0(\zeta_a),q_0(\zeta_b)$ cannot both vanish, or (14) with $m=1,H=1$ would satisfy (13). For $m\ge2$ the values $H(\zeta_a),H(\zeta_b)$ can be prescribed independently by affine interpolation. Consequently (13) imposes at least two real conditions, also for opposites. This leaves at most $2(2m-1)-2=4m-4$ real dimensions in the kernel. Subtraction from $4(2m+1)$ proves (2). Analyticity propagates any relation from a smaller open set, and inclusion of the four rows in the eigenspace gives the basis tests.

In particular for $b\ne-a$ the exact mixed rank in the rational case is
$$
           4(2m+1)-2\max(0,2m-r+1-j),\qquad
           j={\bf1}_{p_0(\zeta_a)\ne0}+{\bf1}_{q_0(\zeta_b)\ne0}.
$$
Indeed $H$ must be divisible by the indicated distinct linear factors. For opposites and $2m-r\ge1$ the same formula holds with $j$ replaced by $\mathbf1_{j>0}$, since the single complex condition in (13) is then onto when nontrivial. For $2m=r$ use (13) directly on the one complex scalar $H$.

**What worked.** A degree-one relation on the scattered patterns leaves the two plane waves in (4). Orthogonality (5) fixes the total mass of their two combinations. Dilation alone only gives the first identity in (8). Adding a rotation to the mixed stress gives the other identity, leading to the strict contradiction in (10). The cutoff at the native wall avoids assuming that the two walls meet transversely or that the bounded region is Lipschitz.

**Check.** The first comparison in the script initially tested an expanded polynomial against its factored form by structural equality. Expanding both gives the same polynomial in (7). The script also differentiates the two stress products before imposing the Helmholtz equations and checks the complex normal signs for a rational parametrization of the circle.

**What remains.** There is no argument here forcing (3) from a match. In particular the measured patterns could have a nonrational ratio, in which case (11) has full rank at every order allowed by the Helmholtz equation. The [symbolic checks](check_two_pattern_ratios.py) verify the flux, normal factors, scalar system and dimension bounds independently of particular obstacle shapes.

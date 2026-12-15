# A quadratic test for accumulating pairs of incident directions

Fix a nonempty bounded planar sound-soft obstacle $D$ with $C^2$ boundary and connected exterior. Fix $k>0$. An exceptional pair consists of two distinct incident directions for which the same admissible competitor $K\ne D$ gives both full complex far-field patterns of $D$. The competitor can change with the pair.

The [finite-limit theorem](finitely-many-limiting-directions.md) leaves a finite set of candidates for accumulation of exceptional pairs. The [first derivative test](four-real-equations-at-a-limiting-pair.md) requires a certain real matrix $M_b$ to have rank at most two. We give an additional test at rank two. It involves only the true fields along the same path and uses the second derivatives of the functions in the earlier test. It applies to opposite directions and to limits in which the directions coalesce.

## 1. Statement

Take a sequence of distinct exceptional pairs converging to $(d(\theta),d(\varphi))$, where $d(\theta)=(\cos\theta,\sin\theta)$. After passage to a subsequence fix one changed component of $D$ as in Section 1 of the finite-limit theorem. Use any of the paths for that component in Section 2 there. We recall the data so that the test can be applied directly.

Write $u_\theta$ for the total field of $D$. Take the column of four real functions
$$
 V=\begin{cases}
 (\Re u_\theta,\Im u_\theta,\Re u_\varphi,\Im u_\varphi)^t
                            & d(\theta)\ne d(\varphi),\\
 (\Re u_\theta,\Im u_\theta,\Re\partial_\theta u_\theta,
                    \Im\partial_\theta u_\theta)^t
                            & d(\theta)=d(\varphi).
 \end{cases}
$$
Use $V(x,y)$ for its continuation in the independent complex coordinates $x=x_1+i x_2$, $y=x_1-i x_2$. On the path the coordinates are $z=Z(w),w$, starting at $(z_0,\bar z_0)$ on the complexified rim of the changed component and tending to $(z_b,w_b)$. The second coordinate after the start stays in the conjugate of the exterior, including at $w_b$. Put $p=k^2/4$ and
$$
 \begin{aligned}
 A(w)&=V(z_0,w),\qquad
 J(s,t)=\sum_{m\ge0}\frac{(-pst)^m}{(m!)^2},\\
 P(x,y)&=\int_{\bar z_0}^{w}\mu(q)J(x-Z(q),y-q)\,dq,\\
 \mu(w)&=A'(w)-P_y(z_0,w),\\
 C&=P_x(z,\bar z)+\overline{P_y(z,\bar z)},\\
 M&=(\Re C,\ -\Im C,\ \Re\mu,\ -\Im\mu).
 \end{aligned}                                                   \tag{1}
$$
The path endpoint in the integral varies. Subscripts $x,y$ differentiate the evaluation arguments with endpoint fixed. Take the limits of these data at the end, indicated by a subscript $b$. In particular $M_b$ acts on real vectors $(\Re \xi,\Im\xi,\Re\eta,\Im\eta)$ as $\Re(C_b\xi+\mu_b\eta)$.

**Theorem.** We have $\Re P_b(z_b,\bar z_b)=0$ and $\operatorname{rank} M_b\le2$. Suppose the rank is two. Let $L=\ker M_b$, and use orthogonal projection $\pi$ onto $(\operatorname{im} M_b)^\perp$. Define the quadratic map on the real plane $L$ by
$$
 \begin{aligned}
 B&=(P_b)_{xx}(z_b,\bar z_b)+\overline{(P_b)_{yy}(z_b,\bar z_b)},\\
 H&=A''(w_b)-(P_b)_{yy}(z_0,w_b),\\
 Q(\xi,\eta)&=\pi\Re(B\xi^2+H\eta^2).
 \end{aligned}                                                   \tag{2}
$$
The two real quadratic forms comprising $Q$ must have a common nonzero zero **after complexification**. More precisely, if the forms are linearly independent, they vanish together on a unique real line in $L$. Every limit of unit tangents of the lifted competitor walls at the first contacts lies on that line.

For a numerical or symbolic test, write the forms in any real bases as $a s^2+b st+c t^2$ and $d s^2+e st+f t^2$. A necessary condition is
$$
                    (af-cd)^2-(ae-bd)(bf-ce)=0 .                 \tag{3}
$$
Indeed this is the determinant of the four cubics obtained by multiplying each quadratic by $s$ and by $t$, in the monomial basis. If the forms share a root the cubics cannot span all cubics. Conversely a dependence gives linear multipliers making their sum zero. Two coprime nonzero quadratics admit no such relation. All complexification here takes place **after** forming the real polynomials in $s,t$.

Thus for each component it suffices to discard each candidate limit in its finite list by the earlier tests or by nonvanishing in (3) at rank two, to conclude that only finitely many exceptional pairs occur for $D,k$. The conclusion uses compactness of the product of the direction circles, with diagonal limits included. This criterion does not exclude an isolated exceptional pair.

## 2. The derivative of the matrix on a contact arc

We use the contact construction and convergence in [Sections 2–3 of the first derivative test](four-real-equations-at-a-limiting-pair.md). In brief, after passage to a subsequence the competitors are contained and the first contacts on the path occur strictly before its end and tend to the end. Each contact lies on a small competitor arc lifted to the regular graph $z=Z(w)$. In the case of equal limiting directions, use the divided difference of the two total fields in place of the second field at each finite index. This does not change the simultaneous zero condition. The resulting data at the contacts converge to (1) at the endpoint. The $P$ functions converge uniformly on every fixed closed bidisk and $A$ with all derivatives on a fixed neighborhood of $w_b$. These are consequences of the finite length of the path in the free coordinate and the bounded integral kernel in (1).

The contact arcs are real analytic locally. In fact a real field continued across a preterminal contact is real analytic and a nontrivial real row vanishes on the competitor wall. At a critical zero its leading homogeneous harmonic polynomial gives simple angular roots and hence analytic branches with distinct tangent lines. The regular wall follows one such branch. Lifting uses a regular holomorphic coordinate there. Neither the size of these analytic neighborhoods nor any uniform curvature bound will be needed.

On each arc, with its own contact data, write $q=(\Re z,\Im z,\Re w,\Im w)$. For a real parameter the first derivative test gives
$$
 \dot P(x,y)=\mu J(x-z,y-w)\dot w,\qquad
 \Re P(z,\bar z)=0,\qquad M\dot q=0.                              \tag{4}
$$
It also gives the two assertions of the theorem preceding the rank-two assumption. Differentiation of (1) along (4) yields
$$
 \begin{aligned}
 \dot C &=(P_{xx}+\overline{P_{yy}})(z,\bar z)\dot z
                         -p(\bar z-w)\mu\dot w,\\
 \dot\mu&=(A''(w)-P_{yy}(z_0,w)+p(z_0-z)\mu)\dot w .
 \end{aligned}                                                   \tag{5}
$$
Indeed the coefficient of $\dot{\bar z}$ in $\dot C$ is $2\Re P_{xy}(z,\bar z)=-2p\Re P(z,\bar z)=0$. The endpoint terms follow from $J_s(0,t)=-pt$, $J_t(0,t)=0$ and $J_t(s,0)=-ps$.

For a velocity $v=(\xi,\eta)$ let $D M[v]$ denote the matrix change given by (5) with $\dot z=\xi$, $\dot w=\eta$. At the limiting data the terms with factor $\mu_b$ disappear under $\pi$ since the last two columns of $M_b$ span their real parts. Hence for $u=(\xi',\eta')$
$$
             \pi D M_b[v]u=\pi\Re(B\xi\xi'+H\eta\eta').          \tag{6}
$$
This expression is symmetric in the two velocities. In particular $\pi D M_b[v]v=Q(v)$ on $L$. The symmetry after projection is important because $P$ depends on the path.

## 3. Four derivatives at possibly very curved contacts

Suppose $M_b$ has rank two. Choose a subsequence on which the unit tangents converge to $v$. At the $j$th contact denote the initial matrix by $M_j$ and the unit tangent by $v_j$. For large $j$ the rank is either two or three, since $M_j v_j=0$ and $M_j\to M_b$. Select one rank along a further subsequence. In both cases $v\in L$.

At rank two, differentiate $M\dot q=0$ again along the arc with initial velocity $v_j$. Project off the image of $M_j$. This kills the acceleration exactly. The projections converge to $\pi$ by constancy of rank, so (6) gives $Q(v)=0$.

At rank three let $\delta_j>0$ be the smallest positive singular value of $M_j$. Then $\delta_j\to0$ and the other two positive singular values are bounded below. Choose real orthonormal right and left singular bases, passing to limits of all basis vectors. Write $u_j$ for the unit right vector of $\delta_j$ and $e_j=M_j u_j/\delta_j$. Take $v_j$ as the last right vector. Let $u,e$ be the limits of $u_j,e_j$. Thus $(v,u)$ is an orthonormal basis of $L$, and $e$ belongs to $(\operatorname{im} M_b)^\perp$. Write $\pi_j$ for projection off the first two left vectors, so $\pi_j\to\pi$ and
$$
              \delta_j^{-1}\pi_j M_j=e_j u_j^t.                  \tag{7}
$$

Parametrize each arc near its contact by $\sigma=v_j^t(q-q_j)$, with $q_j$ the contact position. Rescale the position using a real scalar $h$,
$$
                    X_j(h)=\frac{q(\delta_j h)-q_j}{\delta_j}.
$$
We have $v_j^t X_j(h)=h$ and $X'_j(0)=v_j$. The rescaled equation is
$$
                    M(h)X'_j(h)=0,\qquad M(0)=M_j.               \tag{8}
$$
Here $M(h)$ denotes the matrix on this rescaled arc. We use Taylor coefficients at zero only.

The derivatives of $X_j$ through order four are bounded at zero, uniformly in $j$. To see this, suppose they are bounded through order $l$, $1\le l\le3$. Then $q$ as a function of $h$ has derivatives of orders $1,\ldots,l$ of size $O(\delta_j)$. From (4) the same bounds hold for the derivatives of $P$ at fixed evaluation arguments, and hence of $M$ through order $l$. This follows successively by the product rule since each differentiated expression for $P$ contains a derivative of $w$, the initial data and their evaluation derivatives are uniformly bounded, and $\mu$ is given by (1). Differentiating (8) $l$ times gives
$$
                   M_j X_j^{(l+1)}(0)=O(\delta_j).
$$
The vector on which $M_j$ acts is perpendicular to $v_j$. On that space $|M_j x|\ge\delta_j |x|$, proving the next bound. This induction allows the original accelerations to be unbounded.

Take limits of the Taylor coefficients through degree four and denote the resulting polynomial by $X$. The same estimates show that $M_b X=0$ coefficientwise. Therefore
$$
           X(h)=h v+(\alpha h^2+\beta h^3+\gamma h^4)u.
$$
To degree three, coefficient by coefficient,
$$
             (M(h)-M_j)/\delta_j\ \longrightarrow\ D M_b[X(h)] .
$$
Indeed (5) is linear in the velocity, which after the rescaling is $\delta_j X'_j(h)$. Every positive-order derivative of its coefficients used here is $O(\delta_j)$ by (1) and (4). Differentiate and then integrate the Taylor coefficients, using $X_j(0)=0$.

Project (8) by $\pi_j$, divide by $\delta_j$ and take limits through degree three. Equations (6)–(7) and the symmetry in (6) allow integration, giving
$$
         e(\alpha h^2+\beta h^3+\gamma h^4)
                    +\tfrac12 Q(X(h))=0 \pmod {h^5}.             \tag{9}
$$
If $\alpha=0$, the quadratic term says $Q(v)=0$. Otherwise apply any nonzero functional $\ell$ on the two-dimensional target killing $e$. Write
$$
               \ell Q(sv+tu)=a_0s^2+b_0st+c_0t^2 .
$$
Successive coefficients of degrees two, three and four give
$$
              a_0=0,\qquad b_0\alpha=0,\qquad
                         b_0\beta+c_0\alpha^2=0.
$$
Thus $\ell Q$ vanishes identically and the two scalar forms are dependent.

In the dependent case any one nonzero homogeneous quadratic in two variables has a nonzero complex root, and the zero map imposes no condition. In the independent case we proved $Q(v)=0$ for every limiting tangent $v$. Two independent binary quadratics cannot share two distinct projective roots, since both would then be multiples of the same product of two linear factors. This proves the theorem.

**Scope of the additional test.** For instance, the abstract first derivative data $M(\xi,\eta)=(\Re(\xi-\eta),\Im(\xi-\eta),0,0)^t$ permit every tangent with $\xi=\eta$. If the two remaining quadratic forms on this plane are $\Re(\xi^2)$ and $\Im(\xi^2)$, (3) is nonzero. These algebraic data pass the rank test and fail the new one. This is a test of the equations, with no claim that these data arise from a specific obstacle. At rank below two or when (3) vanishes, this argument alone gives no exclusion of the candidate.

The [exact checks](check_quadratic_limiting_pairs.py) verify the differentiation, the fourth-degree coefficient calculation, the determinant and the example. The proof of convergence and the rescaling above are analytical.

# Four real equations at a limiting pair of prescribed directions

Fix a planar obstacle $D$ and $k>0$ as in the [finite-limit theorem](finitely-many-limiting-directions.md). Use closed solids, with $C^2$ walls and connected exteriors. Call an ordered pair $(d_1,d_2)$ of distinct unit directions exceptional when the full complex sound-soft patterns for **both** incident waves are matched by a single admissible $K\ne D$.

The previous theorem restricts the limit points of exceptional pairs to a finite set. Here we give an additional necessary test at those points. It involves only the true obstacle, the frequency and a path of the type constructed there. The test includes a pair limiting to coincident directions. It uses the two measurements together.

## 1. Statement and definition of the matrix

Write $d(\theta)=(\cos\theta,\sin\theta)$, and denote the total field of $D$ by $u_\theta$. For two limiting angles $\theta,\varphi$ form the following column $v$ of four real solutions.
$$
 v=\begin{cases}
   (\Re u_\theta,\Im u_\theta,\Re u_\varphi,\Im u_\varphi)^t,
              &d(\theta)\ne d(\varphi),\\
   (\Re u_\theta,\Im u_\theta,\Re\partial_\theta u_\theta,
                      \Im\partial_\theta u_\theta)^t,
              &d(\theta)=d(\varphi).
 \end{cases}                                                       \tag{1}
$$
The derivative is the limit of divided differences at two distinct directions. It is used only to test accumulation. Opposite directions are in the first case.

For a component $D_i$ with infinitely many matching directions $A_i$, choose **any** path supplied by Section 2 of the finite-limit theorem. Use that notation $w(t),z(t)=Z(w(t))$, $0\le t<b$, and $z_b,w_b$ for the terminal pair. The physical path is $z(t)$. The second point $\overline{w(t)}$ is in the true exterior after the start and still there at $b$. Write $z_0=z(0)$, $w_0=w(0)=\bar z_0$. In the independent coordinates $x=x_1+ix_2,y=x_1-ix_2$, write $V$ for the complexification of the real column (1), so $V_{xy}=-pV$ with $p=k^2/4$. Use the known edge $A(w)=V(z_0,w)$ along the chosen path. It is holomorphic through $w_b$ on the arriving determination by the free exterior access and analytic regularity at the starting wall.

Set
$$
 J(s,t)=\sum_{m\ge0}\frac{(-pst)^m}{(m!)^2}.
$$
At each reached $w$ form the following function of **two independent evaluation variables** $x,y$,
$$
 \begin{aligned}
     P(x,y)&=\int_{w_0}^w \mu(q)J(x-Z(q),y-q)\,dq,\\
     \mu(w)&=A'(w)-P_y(z_0,w).
 \end{aligned}                                                      \tag{2}
$$
The function $P$ changes as the endpoint moves. The subscript $y$ differentiates only its evaluation argument, holding that endpoint fixed. In the second line the $P$ belonging to endpoint $w$ is used. Equation (2) is a linear integral equation by substitution. The kernel for $\mu$ is bounded on the finite path and the successive integrals are bounded by the exponential series with path length in place of time. Thus $P$ has a limit $P_b$ in uniform norm on every fixed closed bidisk, and $\mu$ has a limit $\mu_b$. The same is true under convergence of the initial edge data and of their derivatives on the path. For each reached point, including the endpoint by limits, put
$$
     C=P_x(z,\bar z)+\overline{P_y(z,\bar z)},\qquad
     M=\begin{pmatrix}\Re C&-\Im C&\Re\mu&-\Im\mu\end{pmatrix}.        \tag{3}
$$
This is a real $4$ by $4$ matrix. Write $M_b$ for its terminal value.

**Theorem.** Suppose distinct exceptional pairs converge to $(d(\theta),d(\varphi))$. After passing to a subsequence fix a component $D_i$ changed by the corresponding contained rivals. For **each** path just specified for this component,
$$
               \Re P_b(z_b,\bar z_b)=0,\qquad
                         \operatorname{rank} M_b\le2.              \tag{4}
$$
One path for each component with infinite $A_i$ therefore gives a finite test on candidate limits. If for each such component and each candidate from its finite set $F_i\times F_i$ the matrix has rank at least three, then there are only finitely many exceptional pairs in total. A single nonzero $3$ by $3$ minor suffices to discard a candidate for that component.

No regularity or number of components of the rivals is required uniformly. A single zero arc would immediately give rank at most three at the contact points. The reduction to **two** at the limit uses the fact that those contacts occur on the same continued graph, for changing incident angles.

## 2. The equations on a wall

Take a converging sequence of distinct exceptional pairs. By Section 4 of the finite-limit theorem both coordinate sequences can be assumed individually distinct and the obstacles contained, with one fixed changed component. Select any one path for that component. Each competitor has a first contact with $z(t)$, and the contact times tend to $b$. We can assume the times are strictly less than $b$, since contact only at $b$ would make both directions zeros of the same nontrivial terminal angular function and there are only finitely many such directions.

At the $j$th pair use the first case of (1) with its two actual angles if the limiting directions differ. For coincident limits take local angle representatives tending to the same number and replace the second complex field by
$$
              \frac{u_{\varphi_j}-u_{\theta_j}}
                   {\varphi_j-\theta_j}.
$$
These four real entries have zero trace together on the competitor wall near the contact. Indeed the analytic spatial continuation of each true field agrees with its corresponding competitor field up to the wall from the free side, and the change of entries is real linear. The edge data for these columns converge with all derivatives on fixed continuation neighborhoods along the $w$ path, in particular in a fixed disk about $w_b$, by analytic angular dependence. Hence their contact states in (2) converge to $P_b$ on every fixed bidisk.

For the real column the value of the actual continuation on the physical path is
$$
                            -2\Re P(z,\bar z).                      \tag{5}
$$
In fact the other history in the [two characteristic formulas, Section 2](../scratchpad2/countable-planar-angular-exceptions.md) is the conjugate of the first because the original entries are real. The first equation there is $P(z_0,w)=A(w)$, whose differentiated form is (2). This also holds for the ratio of field differences above by linearity.

Locally at any preterminal contact, $Z$ is regular, so a small arc of the $C^2$ competitor wall lifts to $(z,w)$ on this same graph. Equation (5) is valid on the arc by local continuation in the graph coordinate from the contact. Denote derivatives along the arc by dots. The state and the zero relation give
$$
 \begin{aligned}
  \dot P(x,y)&=\mu(w)J(x-z,y-w)\,\dot w,\\
              0&=\Re(C\dot z+\mu\dot w).
 \end{aligned}                                                      \tag{6}
$$
Indeed in differentiating $P(z,\bar z)$ the endpoint term uses $J(0,\bar z-w)=1$. The real part of $P_y\overline{\dot z}$ equals that of $\overline{P_y}\dot z$. This explains all four signs in (3). In particular the wall tangent is in the kernel of $M$ in real coordinates $(\Re z,\Im z,\Re w,\Im w)$. Convergence gives the first equality of (4) and excludes rank four.

## 3. Rank three would give a common analytic extension

Suppose three rows and three columns give a nonzero minor at $b$. It stays bounded away from zero for the same rows and columns at all sufficiently late contacts. Write $h$ for the real coordinate of the omitted column. Every nonzero tangent solving those rows of (6) has nonzero $h$ component. Therefore $h$ is a local parameter on the lifted arc. Set $\dot h=1$ and solve the three rows by matrix inversion for the other three derivatives. Together with the first line of (6) and the expression for $\mu$ in (2), this is an autonomous analytic ordinary differential equation for the four coordinates and $P$. Only the edge $A$ varies with the chosen angle pair.

We justify a **uniform** existence disk. Choose a fixed closed bidisk in $x,y$ with the relevant evaluation points $(z,\bar z),(z_0,w)$ strictly inside, including fixed neighborhoods of the limiting points. Use the Banach space of four-component functions holomorphic inside and continuous on the closed bidisk, with supremum norm. Regard this as a real space when forming (3). Evaluation and all the evaluation derivatives in (2)–(3) are real analytic with uniform local bounds by interior Cauchy estimates. More explicitly one can complexify the real system by adjoining the independent reflected state $\overline{P(\bar x,\bar y)}$ on a bidisk centered at zero and using linear combinations of the four complexified real coordinates for $z,\bar z,w,\bar w$. The corresponding reflected edge data have uniform bounds on the reflected disk. The kernel in (6) is entire and defines a bounded holomorphic function of those coordinates with values in the chosen space on their fixed small neighborhoods. The minor remains bounded away from zero in a common small complex neighborhood by convergence and the uniform derivative bounds.

Consequently the solved vector fields there are holomorphic, uniformly bounded and uniformly Lipschitz on a smaller ball about the limiting state. Complex Picard iteration gives one positive radius about each initial $h_j$ for all sufficiently late contact states. Real-axis uniqueness identifies each solution with its original arc on a possibly very short real interval. Thus that arc is the restriction of holomorphic functions $z_j(h),w_j(h)$ on the common-size disks. The length of the real interval and the curvature of the competitor do not enter the disk radius.

If $h$ is a coordinate of $z$, then $|z_j'(h_j)|\ge1$. The uniform bounds give a uniform upper bound on second derivatives in smaller disks. The inverse function theorem with these bounds gives a fixed positive radius in $z$ on which
$$
                           w=W_j(z)
$$
is holomorphic about the contact point. For example restrict to a fixed radius on which the derivative differs from its central value by less than $1/2$. Integration on straight segments gives injectivity, and the image contains the disk of half that radius about the central value. We get the same conclusion with $z=Z_j(w)$ if $h$ is a coordinate of $w$. The derived holomorphic graph agrees as a germ with the original graph at the contact, because they agree on a real arc.

In either case take one sufficiently late contact. Both coordinate tails of the fixed path are as close to $z_b,w_b$ as desired, so the entire remaining tail projects inside the corresponding inverse disk. The graph identity continues along that tail. For example in the first case $W_j(Z(w))=w$ persists by analytic continuation of this identity from the contact point. This gives an analytic parametrization at the terminal pair. If the parameter is $w$ and the derivative of $Z_j$ vanishes at $w_b$, use its finite order there to write $z=z_b+\lambda^m$ by an analytic change of parameter. Neither coordinate is constant, by regularity of the earlier graph.

Such a parametrization was excluded in [Section 3 of the finite-limit theorem](finitely-many-limiting-directions.md). It would continue the angular family through the end and give infinitely many distinct incident angles with spatial zero arcs on one compact analytic chart, where an all-angle zero is excluded by the free endpoint pole. This proves (4). The finiteness criterion follows by compactness of the product of the two circles, including its diagonal.

## 4. What this test leaves undecided

The [algebra checks](check_limiting_pair_rank.py) verify the endpoint differentiation and the tangent normalization with each choice of omitted coordinate. Rank two can occur in the abstract linear equations, even when both complex coordinate velocities are nonzero. At rank two these equations alone leave at least two real tangent parameters before normalization. A further argument would be needed to control the continuation radius there. Neither the rank test nor the finite-limit theorem excludes an isolated exceptional pair.

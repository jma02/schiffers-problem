# A local finite test for the entire second pattern

Fix $k>0$ and an incident direction $d$ in the plane. Work with sound-soft pairs $A\cup K,A\cup W$ matching the complete first pattern $f$ at $d$, in the setting of [the comparison theorem](finite-data-for-nested-matches.md). In particular $\overline K\subset W$. The two zero graphs at each inner point are required there. Write
$$
   F(\theta,e)=u^\infty_{A\cup K}(\theta,e)-u^\infty_{A\cup W}(\theta,e)
$$
for any second incident direction $e$, including $-d$.

We allow a fixed common part $A$, or an unknown common part varying in a regular finite-dimensional family. More precisely, locally its boundary curves have regular parametrizations $X(t,\alpha)$ depending $C^1$ on $\alpha\in\mathbb R^l$ with values in $C^2$ in the curve parameters. Assume
$$
           \nu\cdot X_\alpha v=0\text{ on all curves}
                      \quad\Longrightarrow\quad v=0.             \tag{1}
$$
Here $\nu$ is the outward normal to $A$. Any finite array of unknown separated disks satisfies this condition, since on a disk the normal speed is $\dot r+\dot c\cdot(\cos t,\sin t)$ for center $c$ and radius $r$. We may take a countable union of such families, so there is no bound on the number of disks. The two changing walls $\partial K,\partial W$ have no finite-dimensional hypothesis.

**Result.** The matching pairs can be covered by countably many families. For each family there are finitely many receivers in any preassigned open observation arc with the following properties.

1. The samples of $f$ at the first $m$ receivers determine the full pair, **including $A$**, with a Lipschitz bound in $C^2$ boundary charts.
2. One can use $2m+2$ further receivers $\theta_i$ so that **for every pair in the family and every second incident direction $e$**,
$$
   F(\theta_i,e)=0\ \ (1\le i\le 2m+2)
                \quad\Longleftrightarrow\quad F(\cdot,e)=0.     \tag{2}
$$
The receivers can all be chosen before measuring. For a countable cover one common sequence suffices, with a different finite prefix allowed for each family.

There is also a local version in the ordinary $C^2$ topology at the configurations described in Section 3. In particular it applies near each sufficiently accurate member of the [finite receiver construction](two-prescribed-finite-receivers.md). In this version the nearby walls need only be $C^2$ initially.

The test detects whether the two **predicted** second patterns of a candidate pair coincide. If they differ, the selected measurements distinguish that pair. It does not establish that the patterns must differ. There is no uniform receiver count across all families. The finite receiver construction rules out one finite set working everywhere.

## 1. Recovering the common components

Use $\epsilon=\max_S|u^a-u^b|+|\alpha^a-\alpha^b|$ for two configurations approaching a reference in one subdivision of the comparison theorem. Here $u$ is the total field for the smaller obstacle, and $S$ is the fixed contour slightly inside the inner wall. As in that theorem, suppose $\epsilon>0$ and
$$
           (f^a-f^b)/\epsilon\longrightarrow0
           \quad\text{at each point of a dense set in the arc}.  \tag{3}
$$
We prove $|\alpha^a-\alpha^b|=o(\epsilon)$. This removes the auxiliary parameters from the input of estimate (12) of the comparison theorem.

First the normalized difference
$$
                           V=(u^a-u^b)/\epsilon
$$
tends to zero on compact subsets of the limiting open exterior of $S$ and $A$. Indeed the estimates for the combined layer equation used in Section 1 of the comparison theorem give bounded normalized differences of the pulled-back densities. The data change on $S$ by at most $\epsilon$ and on the moving curves by $O(|\alpha^a-\alpha^b|)$. The change in the evaluated layer kernels off the curves, divided by $\epsilon$, is bounded on strict compact subsets with all fixed spatial derivatives and also in the far field. For subsequential convergence take a limit of
$$
                       (\alpha^a-\alpha^b)/\epsilon\to v.
$$
The kernel quotients, including arclength factors, converge to parameter derivatives in direction $v$, by the $C^1$ hypothesis. The normalized density differences have weakly convergent subsequences in $L^2$ on the fixed parameter curves. The undivided densities converge since the data on $S$ and the configurations converge. Thus the limit is a sum of outgoing layers and derivatives of outgoing layers, solving Helmholtz in the limiting exterior. Its far field is the limit of the normalized far fields. By (3), analyticity and Rellich's lemma, the limit is zero. This proves the claimed convergence on compact sets.

We give the boundary argument since convergence away from the moving components alone need not control their motion. The unscaled fields converge in $C^1$ up to the moving auxiliary boundaries in local charts. This follows from the uniform layer bounds and the boundary $C^{1,\gamma}$ estimates on uniform $C^2$ charts for $0<\gamma<1$, with zero total trace, followed by compactness and interior convergence. In a thin tube of any one limiting auxiliary curve extend each total field by zero into its own obstacle. Then $V$ is uniformly bounded throughout the tube.

To check this, in the region between the two boundaries the nonzero field has size $O(\epsilon)$ by the gradient bound and the $O(\epsilon)$ separation of the graphs. The same boundary bound holds on the outer envelope of the two graphs. On a fixed exterior parallel curve we already have compact convergence of $V$. Apply the maximum principle separately to each real component and its negative in the thin intervening exterior strip. A positive supersolution there is $\cos(\lambda s)$ with $s$ the signed distance to the reference boundary and $\lambda>k$ fixed. Indeed $|\nabla s|=1$, $\Delta s$ is bounded, and
$$
   (\Delta+k^2)\cos(\lambda s)
        =(k^2-\lambda^2)\cos(\lambda s)-\lambda\sin(\lambda s)\Delta s<0
$$
for a sufficiently thin tube. Dividing by the supersolution rules out a positive interior maximum of the quotient. No smoothness of the envelope is needed. Thus $V\to0$ in $L^1$ of a smaller tube by bounded convergence.

Take a smooth test function $\phi$ compactly supported in this smaller tube. Multiply it by a defining function of the $b$ boundary to form $\psi_b$ vanishing on that boundary. We can choose these functions uniformly bounded in $C^2$ and converging in $C^1$ to the analogous $\psi$ on the reference. For example use vertical height above the local graph and restrict the support to one chart. Green's formula for the zero extensions gives
$$
 \int V(\Delta+k^2)\psi_b\,dx
       =\int_{\partial A^a}
              \partial_{\nu_a}u^a\,\frac{\psi_b}{\epsilon}\,ds .   \tag{4}
$$
The left side tends to zero. At $X(t,\alpha^a)$ the quotient on the right tends uniformly to $\nabla\psi(X(t,\alpha))\cdot X_\alpha(t,\alpha)v$ by subtraction at $X(t,\alpha^b)$. The limiting gradient is normal. Varying $\phi$ gives
$$
        \partial_\nu u\,(\nu\cdot X_\alpha v)=0
                          \qquad\text{on }\partial A .
$$
The normal derivative cannot vanish on an open arc, by zero trace, Cauchy uniqueness and the nonzero incident wave. Hence the normal speed vanishes everywhere. By (1), $v=0$. This holds for every subsequential limit.

We now have precisely (5) of the comparison theorem. Its contour argument contradicts (3). Enumerating any dense set of receivers in the arc and taking successively longer prefixes proves the local estimate
$$
       \max_S|u^a-u^b|+|\alpha^a-\alpha^b|
                 \le C\max_{1\le i\le m}|f^a(\omega_i)-f^b(\omega_i)| .
 \tag{5}
$$
Indeed failure for every prefix, constant and neighborhood would give (3). The wall estimate of that theorem gives assertion 1. The countable cover follows by the same second countability argument, now with the parameter charts for $A$.

## 2. Sampling the second pattern

Write $\xi\in\mathbb R^{2m}$ for the samples in (5), splitting real and imaginary parts. Use angles for $\theta$ and $e$ in local coordinates. Put $s=2m+1$ and write $x=(\xi,e)$. On the parameter subset under consideration the function $F(\theta,e)$, now written $G(x,\theta)$, is real analytic in $\theta$. Each fixed angular derivative is locally Lipschitz in $x$, uniformly on compact angular intervals. This follows by (5), the wall estimate and the same layer equation, since observation derivatives act on smooth far field kernels and the incident trace varies smoothly in $e$.

Take $r=s+1$. Consider all tuples $(x,\theta_1,\ldots,\theta_r)$ such that $G(x,\cdot)$ is not identically zero but $G(x,\theta_i)=0$ for every $i$. At each $\theta_i$ there is a choice of real or imaginary component $g_i$ and a finite integer $n_i\ge1$ such that
$$
  \partial_\theta^{n_i-1}g_i(x,\theta_i)=0,\qquad
  \partial_\theta^{n_i}g_i(x,\theta_i)\ne0.
$$
Separate the tuples by these countably many choices. In a small product neighborhood of such a tuple the second expression is bounded away from zero for each $i$. For two tuples of the same choice in that neighborhood, the mean value theorem in the angular interval and the Lipschitz bound in $x$ give
$$
                      |\theta_i-\tilde\theta_i|\le C |x-\tilde x|.
$$
Thus the receiver tuples in question lie in a countable union of Lipschitz images of bounded subsets of $\mathbb R^s$. Here we use a countable subcover within each choice and shrink to bounded charts. In particular this argument allows multiple zeros and requires no derivative in $x$.

Each image is contained in a compact set with empty interior in $\mathbb R^r$. Extend the Lipschitz map to the closure of its domain and cover the domain by $O(h^{-s})$ cubes of side $h$. The image is then covered by as many balls of radius $O(h)$, which cannot fill a fixed ball since $r>s$. Baire's theorem gives the receiver choice in (2), even with a separately prescribed open subarc for each receiver.

For a common sequence, take a closed angular interval of positive length inside the required arc. Use odd places for a fixed countable dense sequence in this interval in (5). For each family exclude the bad sets for its first $2m+2$ even places as above. In the countable product of intervals the inverse images of the compact nowhere dense sets under these finite projections are closed with empty interior. Excluding them all, and coincident receivers, still leaves a dense set by Baire's theorem. This proves the common sequence assertion.

## 3. When the neighborhood can be taken in $C^2$

Here are sufficient conditions solely at the reference match. The walls may initially be $C^2$. Use the complex coordinates $z,y$ and column $\Phi$ from (1) of the comparison theorem, with $p=k^2/4$.

* The total normal derivative is nonzero at every point of $\partial W$.
* At every inner point $z_*$ the outer zero can be followed to that point as a simple zero in $y$. Precisely, use a simply connected physical patch of the fluid with a short inner boundary arc containing $z_*$ and an interior point of $\partial W$. Follow a path in the patch from that outer point to $z_*$, interior until the endpoint. Along it there is a branch $y=T(z)$ of common zeros of $\Phi$, starting at $y=\bar z$ on the outer wall, with $\Phi_y(z,T(z))\ne0$ throughout. Require the reflected vertical values $\overline{T(z)}$ to stay in a compact interior part of the patch. Use the determination from its physical diagonal.
* At the endpoint the two columns
$$
                  \Phi_y(z_*,\bar z_*),\qquad
                  \Phi_y(z_*,T(z_*))                             \tag{6}
$$
are independent over $\mathbb C$.

Under these conditions one **ordinary neighborhood** in $C^2$ wall charts and the auxiliary parameters works for assertions 1 and 2, among pairs matching the first pattern.

We detail why the hypotheses of the comparison proof persist. Take a sequence of such matches tending to the reference. On the fluid side the real fields converge in $C^1$ up to the inner walls in boundary charts by the layer and boundary estimates from Section 1. On a slightly smaller patch this gives convergence of the continued fields and first partial derivatives up to the product edges by formula (6) of the comparison theorem and the once integrated equation. For this use a narrow tube around the compact interior paths, joined to a short graph neighborhood at the inner endpoint. Paths from edge points into the tube can be taken as short transverse segments followed by interior paths of uniformly bounded length. The same construction works for the moving edge. One can also transport the paths by $C^1$ maps tending to the identity in the boundary charts. The integral series converges uniformly there.

On the outer wall a real component with nonzero normal derivative gives an analytic graph by the implicit function theorem, uniformly on smaller complex disks, since the wall lies strictly in the smaller obstacle's fluid. Follow the simple zero from that graph using finitely many overlapping root disks along the chosen path. On each disk use a component with nonzero $y$ derivative and the small contour around its root. The other component vanishes there by the identity theorem, starting on the real outer arc. Switching components on overlaps gives the same root by local uniqueness. Near the endpoint use the root contour on the fluid side up to the moving edge. This gives $T$ for the varying configurations with uniform $C^1$ convergence up to the edge. Independence in (6) persists.

It remains to get a uniform collar across the inner edge. For clarity we give the equations underlying the [continuation argument, Section 2](continuation-through-the-inner-wall.md). On the edge put $\eta=\bar z$, $B=T(z)$ and $H(y)=\Phi(z,y)$, viewing $z,B,H$ as functions of $\eta$. The two zero identities and (1) of the comparison theorem give
$$
 \begin{aligned}
 H_y(B) B'-p z'\int_\eta^B H(y)\,dy&=H_y(\eta),\\
 \frac{dH}{d\eta}(y)&=-H_y(\eta)-p z'\int_\eta^y H(t)\,dt .
 \end{aligned}                                                    \tag{7}
$$
Primes are along the edge divided by the complex velocity of $\eta$. Since $|z'|=1$, the first line and (6) make the matrix for $B',z'$ uniformly invertible. No circular reference geometry is used in this implication.

Take the norm $\sup|H|+\sup|H_y|$ on a simply connected reflected patch containing the short conjugate edge in its boundary and $B$ strictly inside. Shrink to a patch with uniformly bounded connecting path lengths as above. Evaluation at the edge is bounded and derivatives at $B$ are controlled by the interior margin. Solving the first line gives a uniformly bounded and locally Lipschitz right side for (7) near the initial states, continuous up to the edge and holomorphic inside. The neighborhood of invertibility can be chosen uniformly by convergence and uniform continuity of the initial traces and first derivatives. In a short one-sided graph box of diameter $h$, points have connecting paths of length $O(h)$ in the closure. Integration from the edge point is a contraction for fixed small $h$ on a closed ball of continuous states holomorphic inside. Primitives extend to the edge by the same short-path estimate. The unique solution agrees with the given state on the boundary by uniqueness along the arc.

In a smaller box $z'$ stays close to its nonzero initial value. The graph boxes admit paths of length at most a fixed constant times endpoint distance, by detouring to the fluid side by at most the slope bound times the transverse separation. Integration gives a uniform local inverse for $z(\eta)$, and the edge values $z=\bar\eta$ put the image on the inner side. The other edges of a fixed smaller box stay a positive distance from the starting point. Thus for any fixed interior $y_b$ near the point, $H(y_b)$ in this inverse coordinate extends the horizontal trace across the inner wall by gluing equal continuous edge values. Conjugation gives the vertical trace. Iteration of the mixed equation from these traces gives bounded extensions on fixed smaller product disks around the inner point. A finite cover supplies a common collar. Convergence on smaller disks follows from normal families and agreement with the limiting field on the fluid side. The two graphs also extend and converge by the simple-root equation and (6).

Every sequence tending to this reference in the indicated physical topology therefore has the uniform continuations used to prove (5), with the independent row choice on every inner disk. The same contradiction by shrinking neighborhoods proves (5) directly in that topology. Section 2 then applies to a single neighborhood. For the finite receiver examples the two columns in the circular limit are, after the invertible change from real and imaginary components to the field and its conjugate, nonzero multiples of $(z/a,a/z)^t$ and $(z/b,b/z)^t$ with $a<b$. The simple outer root and the required fluid paths persist by [Section 1 of the continuation proof](continuation-through-the-inner-wall.md). This verifies the stated example.

The [circle check](check_local_receivers.py) evaluates (4) for inward and outward displacements of a radial Dirichlet wall and verifies the determinant in (7) symbolically.

**What worked.** The zero extension across the auxiliary obstacles detects every nonzero normal motion even when observations converge only away from the moving walls. A multiple zero of the second difference is handled by the last vanishing derivative before a nonzero one.

**What remains.** The local test is existential. It gives neither an explicit receiver list nor a uniform size for it. A true two-direction counterexample would pass every test of (2).

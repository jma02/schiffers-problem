# Independent quadratic forms exclude a limiting pair

Fix a bounded nonempty planar sound-soft obstacle $D$ with $C^2$ boundary and connected exterior, and a wavenumber $k>0$. An exceptional pair consists of two distinct incident directions for which one admissible $K\ne D$ matches both full complex far fields. Consider a limit of distinct exceptional pairs. The matching obstacles can change and have arbitrarily many components. Both opposite and coincident limiting directions are allowed.

Use the paths and endpoint data of the [quadratic test](quadratic-test-for-limiting-pairs.md), recalled below. At a rank-two endpoint the test gives a pair of real binary quadratic forms. It required them to have a common complex projective root.

**Theorem.** At every such rank-two endpoint the two forms must be **linearly dependent**. If in any bases they are $a s^2+b st+c t^2$ and $d s^2+e st+f t^2$, then
$$
                 ae-bd=af-cd=bf-ce=0.                           \tag{1}
$$
For example, $st$ and $t^2$ have a common root but fail (1). This is an example of the algebraic distinction only.

Together with the [finite-limit theorem](finitely-many-limiting-directions.md) and the [first derivative test](four-real-equations-at-a-limiting-pair.md), this gives a sufficient criterion for having only finitely many exceptional pairs. For each possible changed component with infinitely many exceptional angles, choose one of its paths. For every candidate in the finite product of endpoint angle sets, it suffices that the rank be at least three or that the rank be two and some minor in (1) be nonzero. Testing just the diagonal candidates this way gives positive separation between the directions of all exceptional pairs for that $D,k$.

## 1. The equations being continued

We recall the inputs to the proof. After passing to a subsequence the competitors can be taken inside $D$ and changing the same component. Along a path of the finite-limit theorem the complexified rim has coordinates $z=Z(w),w$, initially $z_0,\bar z_0$, with $z=x_1+i x_2,w=x_1-i x_2$ continued independently. The terminal pair is $(z_b,w_b)$ with $w_b$ strictly in the conjugate true exterior. The following facts are proved in Sections 2–3 of that theorem and Section 2 of the first derivative test.

* The competitors first meet the physical path at preterminal points tending to the terminal pair, after discarding finitely many indices. Small real analytic wall arcs at these contacts lift to the regular graph $z=Z(w)$.
* The tail of the graph admits no analytic parametrization at the terminal pair with both coordinate functions nonconstant. Such a parametrization would continue the true field for every incident angle to a compact parameter chart with a nonzero value at some angle. Infinitely many incident angles with zero arcs there contradict the angular zero-set theorem.
* The following contact data converge, with the two complex waves replaced by the first wave and the divided difference in angle when the limiting directions coincide. In this latter case the second limiting complex field is the angular derivative of the first.

Write $V$ for the complexification of the resulting four real rows. Put $p=k^2/4$, $A(w)=V(z_0,w)$ and $J(s,t)=\sum_{l\ge0}(-pst)^l/(l!)^2$. The history $P$ is a function of trial variables $x,y$. It starts at zero and along the path or a lifted wall arc satisfies
$$
 \begin{aligned}
   dP(x,y)&=\mu J(x-z,y-w)\,dw,&
   \mu&=A'(w)-P_y(z_0,w),\\
   C&=P_x(z,\bar z)+\overline{P_y(z,\bar z)},&
   M&=(\Re C,-\Im C,\Re\mu,-\Im\mu).
 \end{aligned}                                                     \tag{2}
$$
The contact histories converge uniformly on every fixed closed bidisk to $P_b$ and the edges $A$ converge holomorphically on a fixed neighborhood of $w_b$. On the lifted wall arcs we have
$$
     \Re P(z,\bar z)=0,\qquad M\,dq=0,\qquad
              q=(\Re z,\Im z,\Re w,\Im w)^t .                    \tag{3}
$$
The second equation is the derivative of the first using (2).

At the endpoint let $L=\ker M_b$ and let $\pi$ denote the quotient by $\operatorname{im}M_b$. For $v=(\xi,\eta)\in L$ in complex notation the vector of forms is
$$
 Q(v)=\pi\Re\!\left[
 \big((P_b)_{xx}(z_b,\bar z_b)+\overline{(P_b)_{yy}(z_b,\bar z_b)}\big)\xi^2
 +\big(A''(w_b)-(P_b)_{yy}(z_0,w_b)\big)\eta^2\right].            \tag{4}
$$
Assume henceforth that the endpoint rank is two and these forms are independent. We will obtain a uniform complex disk of continuation for the approaching arcs, which contradicts the second input above.

We use **complex** continuation of the real equations (2)–(3). Conjugates are independent reflected variables there. In particular $P$ and $\overline{P(\bar x,\bar y)}$ become independent variables on a fixed closed bidisk centered at zero, with the sup norm, holomorphic in its interior. Choose the bidisk large enough for every evaluation strictly inside. The four entries of $q$ are complexified as four scalars. Write $X$ for the whole state consisting of $q$ and the two histories. Formula (2) and its reflection lift any velocity $v$ of $q$ to a state velocity $\mathcal H_X v$, holomorphic in the state and linear in $v$. All the formulas have uniform local derivative bounds, by the interior evaluation estimates and convergence of the edges. The index of the current edge is suppressed. Complexifying (3) retains its zero identity on continued solution arcs.

At **any** state satisfying the zero identity with rank two, we use the symmetric bilinear map
$$
 (v,u)\longmapsto \pi\,(D M[\mathcal H_X v])u
                            \quad(v,u\in\ker M).                 \tag{5}
$$
Here the quotient and kernel refer to that state. The formula is the polarization of (4) there, with real operations complexified as above. Indeed in differentiating $C$ the mixed term vanishes by (3) and $P_{xy}=-pP$ and its reflection. The terms proportional to $\mu$ or its reflection drop out in the quotient. This is the calculation in (5)–(6) of the quadratic test. The history equation $P_{xy}=-pP$ holds throughout because every increment in (2) satisfies it, including on continuation and at norm limits. Independence of the two forms persists at nearby rank-two states with these identities.

## 2. A unique limiting tangent also at complex points

Use two rows and two columns giving an invertible minor of $M_b$. Eliminate these two velocity components with the chosen rows. Choose linear coordinates $h,y_1$ on the two remaining components, allowing any constant invertible change. The lifted velocity equations become
$$
       dX=F(X)\,dh+G(X)\,dy_1,\qquad
                  f(X)\,dh+g(X)\,dy_1=0,                         \tag{6}
$$
where $f,g$ are two-entry columns, the residuals of the other two rows. At a rank-two state both columns are zero. The derivatives there, applied to the indicated state velocities, satisfy
$$
       Df[F]=U,\qquad Df[G]=Dg[F]=V_1,\qquad Dg[G]=W,             \tag{7}
$$
where the forms in the remaining coordinates are $U s^2+2V_1 st+W t^2$. Indeed differentiating the eliminated velocities only adds terms in the image of $M$, removed by row elimination at rank two. This proves (7) by (5).

We need the following observation for sequences of holomorphic solution germs at **complex** points approaching such a rank-two state, with converging equations. Assume the two limiting forms are independent. Every limiting projective tangent of the germs is a common root of the forms. In particular there is only one such line if germs approach at all.

Here are details so that use at complex points does not require a real singular value argument. Pass to a limit of projective tangents in the two remaining coordinates and choose $h,y_1$ so the limiting tangent is $(1,0)$. The projection on these coordinates is nonzero for a nonzero velocity by the eliminated equations. Use $h$ as local parameter, setting $h=0$ at the mark. If the residual matrix is zero, differentiating its equation gives the common-root conclusion in the limit. Otherwise at the mark $g_j\ne0$, as $f_j+g_j y_1'=0$. Put $\delta_j=\|g_j\|\to0$, and take $g_j/\delta_j\to e$ of norm one. Define
$$
               Y_j(t)=\frac{y_1(\delta_j t)-y_1(0)}{\delta_j}.
$$
The first four Taylor coefficients are bounded. In fact $Y_j'(0)\to0$, and $dX/dt=\delta_j(F+G Y_j')$. Given the bound through order $l$, derivatives of $X,f,g$ through order $l$ at zero are $O(\delta_j)$ in positive orders. Differentiating $f+gY_j'=0$ then bounds the next coefficient by division by $\|g_j(0)\|=\delta_j$. This uses only Taylor coefficients, with no uniform radius assumed.

Write the limiting polynomial through degree four as $Y=\alpha t^2+\beta t^3+\gamma t^4$. In the residual equation divided by $\delta_j$, the constant parts converge to $0,e$ respectively, and the changing parts have first variations along $F t+G Y$ by (6). Integrating through degree four using (7) gives
$$
        eY+\tfrac12(U t^2+2V_1 tY+W Y^2)=0\pmod {t^5}.            \tag{8}
$$
If $\alpha\ne0$, any nonzero complex linear functional killing $e$ kills $U,V_1,W$ in turn by degrees two, three and four. This contradicts independence. Hence $\alpha=0$ and $U=0$, proving the observation. Two independent binary quadratic forms cannot have two distinct projective roots in common. At their common root the mixed column in coordinates centered on that line is nonzero. Otherwise both forms are multiples of the square of the other coordinate.

## 3. Passing through a point of rank two

Choose real coordinates $h,y_1$ with $h$ nonzero on the limiting tangent line. This line is real since the initial arcs are real. Section 2 gives a fixed neighborhood of the limiting state in which every regular complex germ of the continued arcs for all sufficiently large indices has $dh\ne0$ and $|dy_1/dh|$ bounded by a common constant. Otherwise a sequence approaching the limiting state with indices tending to infinity would contradict the unique limiting line. In (6) all state derivatives with respect to $h$ are therefore bounded there.

Consider one such arc followed along a straight parameter segment to a point $h_*$, with the state converging to $X_*$ inside this neighborhood. We show it extends holomorphically there. If the residual matrix at $X_*$ is nonzero, $g(X_*)\ne0$ by bounded slope. One row solves for the slope and gives a regular holomorphic ODE, with the remaining identities preserved by continuation.

At a rank-two limit the slope tends to some $m$ by Section 2 applied at $X_*$, since every subsequential limit is the same common root. Here the equations may be held fixed in that argument. Replace $y_1$ by $y_1-mh$, so $F$ changes to $F+mG$ and $f$ to $f+mg$. Continue to use (6) for the changed equations. At $X_*$ the common root is now $(1,0)$. By (7) some fixed scalar row $a,b$ of $f,g$ satisfies
$$
    a=b=0,\qquad Da[F]=0,\qquad Da[G]=Db[F]=\lambda\ne0
                                 \quad\text{at }X_* .             \tag{9}
$$
We emphasize that $m$ can be complex in this step.

Put $s=h-h_*$ and $F_*=F(X_*)$. On the arriving segment we can write
$$
               X=X_*+s(F_*+Y),\qquad Y\longrightarrow0,
$$
since the derivative tends to $F_*$. After substitution $a(X)/s$ and $b(X)/s$ are holomorphic functions of $(s,Y)$ at $(0,0)$ with values $0,\lambda$. Call them $\tilde a,\tilde b$. The row in (9) gives
$$
       sY'=F(X)-F_*-Y-G(X)\tilde a/\tilde b
            =-(I+\Pi)Y+N(s,Y),\qquad
       \Pi Y=G(X_*)\,Da(X_*)[Y]/\lambda .                         \tag{10}
$$
In particular $\Pi^2=\Pi$ by (9), and $N(0,0)=0$, $D_YN(0,0)=0$. All functions on the right are holomorphic in a neighborhood of the origin of the indicated scalar and Banach variables.

Every continuous solution tending to zero on the arriving ray satisfies
$$
    Y(s)=\int_0^1 \big((I-\Pi)+t\Pi\big)N(ts,Y(ts))\,dt.          \tag{11}
$$
Indeed on the two complementary subspaces the left sides of the rearranged (10) are $sY'+Y$ and $sY'+2Y$. Multiply the second by $s$ and integrate both from zero. On a small closed disk, (11) is a contraction on a small sup norm ball of continuous functions holomorphic in the interior. First make the Lipschitz constant of $N$ small in $Y$, then make $N(s,0)$ small enough to preserve the ball. The same contraction holds on a short radial segment. Its uniqueness there identifies the arriving solution with the disk solution. This extends $X$ holomorphically, and all equations persist by the identity theorem. No reality condition was needed at the potential singularity.

## 4. A uniform disk and the contradiction

Start each original germ at $h_j$, its contact value of $h$. Keep the state in a fixed ball about the limiting state on which the cone of allowed tangents and the uniform bound $\|dX/dh\|\le C$ of Section 3 hold. Take the initial values in its concentric quarter ball. A radius $\rho>0$ with $C\rho$ less than a quarter of the ball radius prevents exit on any radial segment of this length. These choices are uniform for large $j$.

If the Taylor disk at $h_j$ had radius smaller than $\rho$, the derivative bound along radii would give a limiting state in the ball at every point of its circle. Section 3 gives a holomorphic extension through each such point. The extension agrees with the original function on an inward segment and hence on the local intersection with the disk. Compactness of the circle would increase the radius, a contradiction. This proves the uniform disk assertion.

At the real centers, $dh/dh=1$ and $h$ is a fixed linear functional of $q$. Since the arc is real there, at least one of $|dz/dh|,|dw/dh|$ has a uniform positive lower bound. Uniform second derivative bounds on smaller disks follow by Cauchy's estimate. Inverting the chosen coordinate gives a holomorphic $w=W_j(z)$ or $z=Z_j(w)$ on a fixed-size disk about its contact value. The germ is the original rim graph by agreement on the real arc.

Take one sufficiently late contact. The rest of the path stays inside the inverse disk in the chosen coordinate, since both coordinates have terminal limits. The graph identity continues along the tail. If the chosen coordinate is $z$, the identity is $W_j(Z(w))=w$ along that tail. If it is $w$, it is $Z_j(w)=Z(w)$. Either gives an analytic parametrization at the terminal pair with nonconstant coordinates, forbidden in Section 1. This proves (1).

**What worked and what remains.** We applied the fourth-order tangent calculation at complex points of the continued arcs. Having a unique possible tangent controls the slope, and its nonzero mixed derivative makes (11) a regular integral equation even at the loss of rank. The [symbolic checks](check_dependent_quadratics.py) verify (8), the change of slope, the projection calculation and the example distinguishing the two tests. The analysis does not discard dependent forms, lower rank, or isolated exceptional pairs. In particular this is a restriction on possible accumulation, including collision of the two incident angles, without a general separation theorem.

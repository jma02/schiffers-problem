# A common null vector at limiting pairs without a regularity assumption on stopping times

Fix a bounded nonempty planar sound-soft obstacle $D$ with $C^2$ wall and connected exterior, and $k>0$. Consider all pairs of distinct plane-wave incidences at which **one and the same** different admissible obstacle has both complete complex patterns of $D$. Allow the obstacle to vary with the pair.

Suppose distinct such pairs accumulate. Use the [finite-limit theorem](finitely-many-limiting-directions.md) and the [first derivative test](four-real-equations-at-a-limiting-pair.md). They supply a sequence, a fixed changed component and a strip of paths with a positive length set of good finite stops. Write $M$ for the four by four real matrix at a stop. It has rank at most two. At rank two put $L=\ker M$ and let $\mathcal B$ be the pair of symmetric forms on $L$ defined in (3) below.

**Theorem.** Except on a set of path labels of length zero, at every good finite stop of rank two there is a nonzero $v\in L$ with
$$
                         \mathcal B(v,u)=0\qquad (u\in L).          \tag{1}
$$
Thus the two quadratic forms at such a stop are multiples of **one real square**, with zero multiples allowed. Indeed both symmetric forms factor through the one-dimensional real quotient by the line spanned by $v$. This applies to opposite limiting directions and to directions coalescing in the limit. There is no condition on how early intermediate paths may stop.

Previously this conclusion required [control on the stopping times](separation-of-terminal-paths.md), or else the path comparison only forced large drops between nearby paths. The proof here works around a single end in the physical plane. If (1) fails, two signs of a real field can be reached on very short extensions in an arbitrarily small physical neighborhood. We use area and energy estimates to prove this. Too many such ends would contradict the planar order of the paths. All length assertions refer to auxiliary path parameters. The incident directions in the assertion are deterministic.

## 1. The reached paths and the terminal data

We give the details of the setup to specify which continuations are used. Pass to contained competitors $K_j$ changing a fixed analytic rim of $D$ and unchanged outside that component. Both sequences of angles may be taken individually distinct. Pass to their material limit in Hausdorff distance inside this rim. Use $\Omega$ for the open fluid of the limit accessible from the rim, and $E^*$ for the complex conjugate of the true exterior. Each compact path from the rim into $\Omega$ is free of all sufficiently late $K_j$. The rim and the limit material are a positive distance apart.

In the two independent coordinates $z=x_1+i x_2,w=x_1-i x_2$, the complexified rim is locally $z=Z(w)$. It is continued from the rim along a strip of disjoint paths in $E^*$, while $Z$ is regular with nonzero derivative and $z=Z(w)$ stays in $\Omega$. Use the same strip and good finite stops as in [Section 2 of the finite-limit proof](finitely-many-limiting-directions.md). In particular $Z$ on the reached strip is injective. The paths in the strip coordinates have bounded smooth coordinate changes on compact rectangles. At a good finite stop $(z_b,w_b)$ the path in $w$ is smooth up to its end, the $z$ path has finite length and ends on the limiting material strictly inside the rim, and $w_b\in E^*$. The continued value at this pair is nonzero for at least one incidence. Use one common anchor $(z_0,w_0)$ on the rim, inserting short rim arcs if necessary.

Write $p=k^2/4$ and $J(x,y)=\sum_{m\ge0}(-p x y)^m/(m!)^2$. For the real and imaginary parts of any total field, let $A(w)$ be their complexification on the edge with first argument $z_0$, on the arriving determination. The histories $P$ are functions of two trial variables, satisfying
$$
  dP(x,y)=\mu J(x-z,y-w)\,dw,\qquad
  \mu=A'(w)-P_y(z_0,w),\qquad P_{\rm start}=0 .                    \tag{2}
$$
The evaluation derivatives always hold the endpoint fixed. The continued physical fields are $-2\Re P(z,\bar z)$. We use the formula also for real combinations and angular derivatives. On any fixed sufficiently large bidisk the equations are analytic with bounded local derivatives, by interior Cauchy estimates. They apply to all angles jointly with locally uniform holomorphic dependence on the complex angle. The real part convention for complex angles means to continue the real-axis formula holomorphically. These are the [characteristic formulas](../scratchpad2/countable-planar-angular-exceptions.md) used in the first derivative test.

For the limiting column use the four real parts and imaginary parts from the limiting pair, replacing the second field by the angular derivative of the first in case of coalescence. For the approximating columns use the corresponding divided differences in that case. Define
$$
 \begin{aligned}
  R&=\Re P(z,\bar z),\qquad
  C=(P_x+\overline{P_y})(z,\bar z),\\
  B&=(P_{xx}+\overline{P_{yy}})(z,\bar z),\qquad
  H=A''(w)-P_{yy}(z_0,w),\\
  M(\xi,\eta)&=\Re(C\xi+\mu\eta),\\
  \mathcal B((\xi,\eta),(\xi',\eta'))&=
                 \pi\Re(B\xi\xi'+H\eta\eta'),                    \tag{3}
 \end{aligned}
$$
where $\pi$ is the real quotient by the image of $M$ at the original stop. At that stop $R=0$ and $\operatorname{rank}M\le2$. In what follows a subscript $b$ denotes that stop.

We argue locally assuming rank two and failure of (1). Allow arcs in physical $z$ starting at a late point on the arriving path. On them we continue in the **inverse** direction $w=W(z)$. A zero of $W'$ is allowed. We make no global assertion of single-valuedness for $W$.

## 2. Two coordinates supplied by the fields

Freeze $z=z_b$ in (2) and solve in $w$ from $P_b$. Denote this analytic solution by $P^0(w)$, retaining the trial variables as arguments of each history. For any incident column we have
$$
 \partial_w P^0(w)(z_b,\bar z_b)=
                  A'(w)-(P^0(w))_y(z_0,w)=:\mu^0(w).              \tag{4}
$$
The first equality uses $J(0,\bar z_b-w)=1$.

We need two elementary facts about these frozen fields.

**First**, using real rows from all incident angles, the map $\eta\mapsto(\Re(\mu_b\eta))_{\rm rows}$ is injective on the complex plane as a real space. Here the two rows to be selected need not be among the four limiting rows. To verify this suppose a fixed nonzero $\eta$ gives zero for every angle. Replace the incident data in (2) by the outgoing Dirichlet Green field of $D$ with source $y$ in the true exterior. For a complex solution, denote the two endpoint derivatives on the edge and reflected edge by $\mu,\nu$, with $\nu$ formed by the reflected equation **without conjugating the complex solution**. The real two-row test is equivalent to $\eta\mu+\bar\eta\nu=0$ for the complex solution. As in the [reflected source argument, Section 3](../scratchpad2/countable-planar-angular-exceptions.md), this linear operation gives an outgoing field of the source off the conjugated simple path. Its far coefficient is zero by reciprocity. That complement is connected and so the output vanishes. For this calculation one can start at the path's own rim point, since the endpoint derivatives are those of the continued solution on the graph and are independent of a change of anchor along the initial rim.

But on approach to $y=\bar w_b$ transversely to the conjugated path, the leading terms of this output are
$$
           -\frac1{4\pi}\left(\frac{\eta}{w_b-\bar y}
                          +\frac{\bar\eta}{\bar w_b-y}\right)
                   +O(1+|\log|y-\bar w_b||).
$$
Indeed differentiate the bare source logarithms on the two anchored edges. The scattered source correction is bounded with its needed derivatives there. In (2) the integral part of $\mu$ costs at most a constant times the integral of $|A'|$ by ordered iteration with bounded kernels. This is $O(1+|\log|y-\bar w_b||)$ by the transverse approach on the smooth path. The reflected term has the same estimate. A transverse direction can be chosen with nonzero leading coefficient, a contradiction.

Select two real rows and take a real linear combination of their continued physical values, subtracting their values at $b$, to obtain a complex coordinate $Y$. Normalize the two by two real matrix so that for the frozen history
$$
                        Y^0(w)=w-w_b+O(|w-w_b|^2).                 \tag{5}
$$

**Second**, use as $u$ the real part of the total at the **first limiting direction**. Its frozen physical value has the form
$$
             u^0(w)=\Re\big(c_m(w-w_b)^m\big)+O(|w-w_b|^{m+1}),
                      \qquad m\ge1,\quad c_m\ne0 .                \tag{6}
$$
It vanishes at the stop. If it vanished identically, the corresponding holomorphic derivative in (4) would be identically zero. Equation (2) with frozen $z$ would give $P^0=P_b$ and $A(w)-P_b(z_0,w)$ constant. This is impossible. Continue that edge from the exterior to infinity. The incident cosine grows exponentially on a suitable ray, whereas the compact boundary layers and the fixed history grow at most as $\exp(C\sqrt{|w|})$ times a polynomial there by the fixed-first-coordinate Bessel series. The layer estimate can use a wall displaced through a short analytic patch at the anchor. This is the characteristic-fiber argument of Section 3 of the finite-limit proof.

For fixed small $\delta>0$ we now allow $|w-w_b|<10\delta$. The next estimate is independent of the length or winding in that disk. For each small $\rho>0$, follow the original tail **backwards** from its limiting state to the first point at $|z-z_b|=\rho$. This means the last such point in forward time. All intervening $z$ stay in the closed $\rho$ disk. The $w$ length on that part tends to zero. At this mark,
$$
                       \|P-P^0(w)\|=o(\rho) .                     \tag{7}
$$
Subtract the two equations along the tail and use the Lipschitz constant in $z$, integrated against $|dw|$. The norms can be taken uniformly on fixed complex angle compact sets.

For continuation in $z$ of length $l_z$ from this mark inside the indicated $w$ disk, with $|z-z_b|\le R_0$ small, we have
$$
                   \|P-P^0(w)\|\le o(\rho)+C\delta(R_0+l_z).       \tag{8}
$$
To see why no $w$ length occurs, let $\Phi(z,w,Q)$ be the flow of (2) at constant $z$ from $w_b$ with initial history $Q$. It is analytic on the small disk and invertible in $Q$ by reverse solution. It satisfies $\Phi_z=O(\delta)$ and $(\Phi_Q)^{-1}=O(1)$ on fixed neighborhoods. Writing $P=\Phi(z,w,Q)$ along the path gives $dQ=-(\Phi_Q)^{-1}\Phi_z\,dz$. Apply (7) at the mark and integrate. The bounds hold by continuation since the change of $Q$ is small. In particular the histories have limits whenever both coordinates have limits on a finite $z$ path confined as above.

## 3. Short extensions in a physical annulus cannot hit limiting material

Fix large constants $J_0,A_0$ for now. Let $s>0$ tend to zero. Use marks (7) at any radii $s/2\le \rho\le 2s$. Continue in $\Omega$ by paths satisfying
$$
      s/J_0<|z-z_b|<J_0 s,\qquad
      l_z<A_0 J_0 s,\qquad |w-w_b|<10\delta .                      \tag{9}
$$
We claim that for small enough $\delta$ depending on $J_0,A_0$, then sufficiently small $s$, a lift cannot end on the limiting material, even allowing equality in the bounds in (9). Interior continuation can always proceed until the bounds intervene. We give the details in order to handle multiple possible inverse continuations.

On a compact initial path in $\Omega$, including its access from the rim, every sufficiently late rival is absent. The continued characteristic identity of that rival is zero on the graph for its matching angles. The physical values $-2\Re P$ are its actual fields there at those angles, by continuation. These identities persist in the inverse coordinate, including through a critical point of $W$. For example the two integral legs in the characteristic representation can be parametrized by $z$ and $\bar z$, using $dW$ on the first leg, with no division by $W'$. In particular $\mu$ in (2) at those angles is the second-coordinate derivative of the rival field on the graph. If two accesses reach the same physical point, their continued physical values coincide at infinitely many distinct first angles, hence for **all** angles by angular analyticity. This proves that the physical family, in particular $Y$ and $u$, is single valued on the open sets reached this way. Its local representatives solve the Helmholtz equation, apart from the subtracted constant in $Y$.

Consider a finite-length path as in (9) tending to an interior point of $\Omega$. For one late rival the second-coordinate roots at the endpoint in the closed small $w$ disk are finite, since a real cosine row has a nonconstant characteristic fiber by the growth argument of Section 2. There is a single determination on the final product chart, since $w$ stays in the free disk. The cluster set of $w$ is connected, so $w$ converges. By (8) the limiting $\mu$ still has the rank of the two selected real rows in Section 2. If every late first angle gave zero for both entries of $\mu$, angular analyticity would contradict this. Some late rival therefore gives a simple equation in $w$, and the implicit function theorem continues the inverse graph at the endpoint.

Now suppose the path ends on the limiting material. If any rival of the sequence missed the entire closed path, the same root argument gives a limit and an analytic curve germ containing the tail. It is nonconstant in both coordinates since the starting rim graph is regular. This is impossible by the argument of [Section 3 of the finite-limit proof](finitely-many-limiting-directions.md). We recall the reason. A finite local parametrization $z=z_e+\lambda^m,w=W_e(\lambda)$ at the end would continue the angular family to a full parameter disk by (2), which uses $dW_e$ and no inverse derivative. A fixed incidence is nonzero at its center by (8) and the nonzero endpoint value at $b$, after making $\delta,s$ small. The [angular trace theorem](../scratchpad/soft-angular-exceptional-rivals.md) on a smaller compact parameter disk gives only finitely many angles with a spatial zero arc. But from a fixed preterminal point in the disk each sufficiently late rival can be reached there by a first contact, since its material approaches $z_e$. Lift the path avoiding the branch center to get a zero arc at its matching first angle. For use of this argument with a winding tail, the local graph lifts continuously in the normalization off the center and $\lambda\to0$. An analytic solution of (2) in the parameter disk agrees all along that tail by uniqueness, irrespective of winding.

Consequently all rivals meet the closed path. We also have a limit of $w$ if one of them first touches only at the endpoint. For this fixed rival the characteristic fiber is continuous to the one-sided physical wall and holomorphic in the free disk. This follows from the compact boundary single layer with continuous normal data, using an integrable logarithm in the first coordinate, with a fixed determination in the one-sided wall chart. Equivalently the singular Cauchy primitive is continuous up to a $C^2$ arc. The same growth argument gives a nonconstant fiber, so the cluster-set argument applies. If infinitely many first contacts were only at the endpoint, the physical terminal angular function, nontrivial by (8), would vanish at infinitely many angles. Hence all sufficiently late rivals first touch **before** the end. Their contact times approach the endpoint by compact avoidance.

Take a converging subsequence of contact $w$ values, allowing the possibility that no limit of $w$ had yet been established. By the flow proof of (8), $Q$ has a limit. For the limiting contact state $(z_e,w_e,P_e)$ we have
$$
                         R_e=0,\qquad \operatorname{rank}M_e\le 2 . \tag{10}
$$
For the first assertion, take limits of the physical zero identities for both columns, using divided differences if needed. For the second, each preterminal wall arc lifts by the local analytic graph $W$ in $z$ and gives a nonzero real tangent in the kernel by (3). If the limiting rank were three, the uniform analytic ordinary differential equation of [Section 3 of the first derivative test](four-real-equations-at-a-limiting-pair.md) gives analytic continuation disks at these contact marks. There is one detail when the independent coordinate there is in $w$. In the present paths $w$ need not yet be known to converge. We explain why the disks still suffice.

If the limiting tangent has a nonzero $z$ projection choose that real coordinate as the independent one. The uniform disk in $z$ then contains the remaining tail from a late contact and gives the forbidden parametrization. Otherwise the limiting tangent is vertical. Use a real coordinate of $w$ for the uniform ordinary differential equation. As in the first derivative test, the lifted arcs at the contacts give holomorphic graphs $z=Z_j(w)$ on disks of fixed size converging on smaller disks to the graph from the limiting ODE. The convergence follows from continuous dependence in the same complex neighborhoods, with a uniform inverse for the $w$ coordinate. If the limiting graph is nonconstant, choose a small circle about $w_e$ on which its $z$ value stays a positive distance from $z_e$. For late contacts the remaining $z$ tail stays inside half this distance of $z_e$, so the $w$ tail cannot exit the circle by the graph identity. Now the fixed late graph supplies the forbidden finite parametrization, since the cluster set consists of a single root.

It remains to exclude a limiting ODE arc of constant $z=z_e$. On it $R=0$ and (2) holds by analytic convergence of the arcs and their equations. We use this **whole arc**, since its tangent alone may give no contradiction. Suppose such arcs occur for arbitrarily small $\delta$ and arbitrarily small $s$ after $\delta$ is fixed. Pass to a sequence with $\delta\to0$ and $s\to0$. Write $t=|z_e-z_b|$ and take a subsequence with $(z_e-z_b)/t\to \xi$, $|\xi|=1$. The bounds in (9) give $s/J_0\le t\le J_0 s$. In the frozen flow coordinates the initial history $Q_e$ at $w_b$ of the limiting vertical arc satisfies
$$
                         Q_e=P_b+o(t).
$$
In fact the proof of (8) bounds the difference by $o(\rho)+C\delta(\rho+l_z)$, uniformly along the lifted tail. All estimates here are local at the original stop with $J_0,A_0$ fixed.

Use the independent complex variable $v=w-w_b$ and the real column of harmonic functions
$$
        F_e(v)=\Re\{\Phi(z_e,w_b+v,Q_e)(z_e,\bar z_e)\}.
$$
Denote by $F_b$ the function with $z_e,Q_e$ replaced by $z_b,P_b$. These functions are defined on a fixed disk, regardless of the size of the arcs. The vertical identity says $F_e=0$ on a nontrivial real analytic arc through $v_e=w_e-w_b\to0$. At zero the following estimates hold, with $D$ denoting the real derivative in $v$:
$$
 \begin{aligned}
   F_e(0)&=\Re(C_b(z_e-z_b))+o(t),\\
   DF_e(0)\eta&=\Re(\mu_b\eta)+o(t)|\eta|,\\
   D^2F_b(0)[\eta,\eta']&=
      \Re\{(H_b+p(z_0-z_b)\mu_b)\eta\eta'\}.
 \end{aligned}                                                     \tag{11}
$$
Indeed the flow at $v=0$ is $Q_e$. Its first derivative evaluated at $(z_e,\bar z_e)$ is $A'(w_b)-(Q_e)_y(z_0,w_b)$ since $J(0,\bar z_e-w_b)=1$. In particular the second line has **no first-order change from movement in $z$**. Differentiate (4) for the third line. The functions converge to $F_b$ in every fixed derivative norm on smaller disks. There are three possible real ranks for $\eta\mapsto\Re(\mu_b\eta)$.

* If the rank is two, a fixed pair of rows gives a local diffeomorphism near the mark, impossible for a zero arc.
* Suppose the rank is one. Let $\eta$ be a unit real null direction and $\eta'$ a perpendicular unit direction in the $v$ plane. Select one row nonzero on $\eta'$. Its zero curve is $v=x\eta+\phi_e(x)\eta'$ with real analytic $\phi_e$ on a fixed interval about zero, by the implicit function theorem with parameters. It contains the arriving arc near $v_e$. Hence **all** rows vanish on the curve throughout that interval by the identity theorem. We have $\phi_e(0)=O(t)$ and $\phi_e'(0)=O(t)$ by (11). Pass to a limit $\phi_e(0)/t\to \lambda$. The zero identity at $x=0$ gives $(\xi,\lambda\eta')\in L$. Differentiate it once at zero, apply $\pi$, divide by $t$ and use (11) to obtain
$$
          \mathcal B((0,\eta),(\xi,\lambda\eta'))=0 .
$$
  Here $\pi$ kills the leading first derivative and the term proportional to $\mu_b$ in the second derivative. The second derivative of the limiting zero identity gives $\mathcal B((0,\eta),(0,\eta))=0$. The two arguments $(0,\eta)$ and $(\xi,\lambda\eta')$ span $L$ since $\xi\ne0$. This proves (1), contrary to the assumption at $b$.
* If the rank is zero, $L$ is the whole vertical plane and $\xi\mapsto\Re(C_b\xi)$ is injective. Failure of (1) gives a real row $\ell$ killing the image of $M_b$ with $\ell H_b\ne0$. Thus $\ell F_e$ is the real part of a holomorphic function $f_e$ with $f'_e(0)=o(t)$ and $f''_e(0)\to\ell H_b\ne0$. Its nearby critical point $v_c$ satisfies $v_c=o(t)$. In a fixed disk, after shrinking, use the holomorphic coordinate
$$
       \zeta=(v-v_c)\sqrt{\frac{f_e(v)-f_e(v_c)}{(v-v_c)^2}} .
$$
  The analytic square root exists on a uniform disk and the inverse coordinates are uniformly Lipschitz on a fixed smaller image disk by convergence and the nonzero limiting derivative. We have $\Re f_e(v_c)=o(t)$ by the first line of (11). The scalar zero curve becomes $\Re\zeta^2=-\Re f_e(v_c)$. The branch containing the small arc of joint zeros reaches a point with $|\zeta|\le\sqrt{|\Re f_e(v_c)|}$ inside the coordinate disk. Indeed the branches of $X^2-Y^2=c$ run inward to $(\pm\sqrt c,0)$ or $(0,\pm\sqrt{-c})$ for nonzero $c$, and the two lines for $c=0$ reach the origin. The real analytic zero identities of the other rows persist on this branch, including the point in question. Consequently $F_e(v)=0$ at some $v=o(\sqrt t)$. By (11) and the uniform second derivative bound, $\Re(C_b\xi)=0$, a contradiction.

This excludes the constant-coordinate alternative and proves (10) with the stated choices of small parameters. More explicitly, a failure of (10) for arbitrarily small $\delta$ and arbitrarily small $s$ at each such $\delta$ would supply exactly the sequence just ruled out.

We now exclude (10). If $D_e=|z_e-z_b|+|w_e-w_b|$, (8) gives
$$
 P_e=P_b+\mu_b J(x-z_b,y-w_b)(w_e-w_b)
                 +O(D_e^2)+O(\delta A_0 J_0 s)+o(s).
$$
The estimates include the needed evaluation derivatives. Expand (3) at $b$ and put $\Delta=(z_e-z_b,w_e-w_b)$. By $R_e=R_b=0$,
$$
                   M_b\Delta=O(D_e^2+\delta A_0 J_0 s)+o(s).
$$
Also for unit $u\in L$,
$$
             \pi(M_e-M_b)u=\mathcal B(\Delta,u)
                                +O(D_e^2+\delta A_0 J_0 s)+o(s).
$$
The added history in the linear term is a multiple of $\mu_b$, killed by the real projection after taking the real part. The mixed evaluation term in $C$ is zero by $P_{xy}=-pP$ and $R_b=0$. A rank-two minor persists at $e$. By (10) one can perturb $u$ by $O(D_e+\delta A_0 J_0 s)+o(s)$ to a unit vector in $\ker M_e$, by solving in the pivot coordinates and normalizing. Thus the left side of the last equality has no first-order term. Since (1) fails, the combined map $v\mapsto(M_b v,\mathcal B(v,\cdot)|_L)$ is injective. It follows that
$$
              D_e\le C(D_e^2+\delta A_0 J_0 s)+o(s).
$$
The constant is independent of $J_0,A_0,\delta$. Take $\delta$ sufficiently small after the two large constants, then $s$ small. Absorbing the square contradicts $D_e\ge s/J_0$. This proves the claim about (9).

## 4. Reaching a prescribed sign near the endpoint

We will find extensions from the arriving path, in arbitrarily small physical neighborhoods of $z_b$, reaching $u>H_0$ while keeping $u>-H_0/4$. We also find extensions reaching $u<-H_0$ while keeping $u<H_0/4$. Here $H_0>0$ is fixed at this endpoint, and can be chosen arbitrarily small by reducing $\delta$. The initial part of the path before a sufficiently late tail is not included in these sign bounds.

Choose a unit complex number $\omega$ making $c_m\omega^m$ real positive for the first sign and real negative for the second. Put $y=Y/(\omega\delta)$ and write $X=\Re y,V=\Im y$. Use the rectangle
$$
                       -a_0<X<1,\qquad |V|<a_0
$$
for a small fixed $0<a_0<1/4$. By (5) and (8) the $w$ cutoff in (9) cannot be reached while $y$ stays in the closed rectangle, since $Y=w-w_b+O(\delta^2)+O_{A_0,J_0}(s)$ there. By (6),
$$
       \pm u=|c_m|\delta^m\Re(y^m)
                       +O(\delta^{m+1})+O_{A_0,J_0}(s).
$$
Take $a_0$ small enough for $\Re(y^m)>3/4$ on $X=1$ and $\Re(y^m)>-1/32$ throughout. With $H_0=|c_m|\delta^m/2$, reaching the right edge now suffices. To fix an exact numerical $H_0$ in a later grouping one may vary $\delta$ continuously.

Here is an energy argument proving that the right edge can be reached. The constants are chosen in the order $a_0$, then $J_0,A_0$ sufficiently large, then $\delta$ sufficiently small, then $s$ sufficiently small. Let $G$ be the open subset of the physical annulus reached by paths from any of the marks in (9), with the strict length bound there, staying in the rectangle. Each mark is inside it, with $y=o(1)$ uniformly as $s\to0$ at fixed $\delta$. Paths may be arbitrary rectifiable paths, with lift understood by ordinary analytic continuation. We use Euclidean lengths in $z$ here.

The function $y$ is a single-valued smooth map on $G$. With Wirtinger derivatives it satisfies
$$
        |y_{\bar z}|\le C\delta |y_z|+C/\delta,\qquad
                           |\Delta_z y|\le C/\delta .             \tag{12}
$$
Indeed the physical values come from (2). Their derivative from movement of the history is the real linear action of $\mu\,dW$ followed by the fixed matrix in (5). Its complex-linear coefficient for $Y$ is $1+O(\delta)$ and its conjugate-linear coefficient is $O(\delta)$ by (8). Evaluation derivatives in $z,\bar z$ are bounded. Eliminate $W'$ to obtain the first bound. The second follows from the physical equation and bounded values. There is no requirement of bounded derivatives of the inverse graph.

Suppose no path as above reaches the right edge, allowing equality at the final point only. Use on the rectangle the real function
$$
 f(X,V)=e^{\alpha X}\cos(\alpha V)-c_0+\epsilon(X^2+V^2),\quad
       \alpha=\pi/(2a_0),\qquad c_0=(1+e^{-\alpha a_0})/2 .
$$
For small fixed $\epsilon>0$ it is strictly negative on all three other sides, positive at zero, and has Laplacian $4\epsilon$. Fix $0<\beta<1/4$ so $|y|\le 2\beta$ implies $f(y)\ge c_1>0$ within the rectangle. By the chain rule and (12), with $\delta$ small and constants allowed to depend on $a_0$,
$$
           \Delta_z f(y)\ge c_2|\nabla y|^2-C/\delta^2 .           \tag{13}
$$
Indeed the Hessian acting on the complex-linear part alone gives $4\epsilon |y_z|^2$. The other terms cost at most $C(|y_{\bar z}|^2+|y_z y_{\bar z}|+1/\delta)$ and are absorbed by (12) and Young's inequality.

Write $d(z)$ for the infimum of admissible path lengths to $z$ from the marks. Locally this is 1-Lipschitz since a short straight segment can be appended and $y$ is single valued. The history estimate prevents the $w$ bound from intervening. Use a cutoff $\chi$ which is the product of the following two factors.
* A radial cutoff about $z_b$, one between $s/\sqrt{J_0}$ and $s\sqrt{J_0}$, zero outside the interval $(s/J_0,J_0 s)$, linear in log radius in the transitions.
* A cutoff one for $d<A_0J_0 s/3$, zero for $d>A_0 J_0 s/2$, linear between them.

The cutoff times $f(y)_+=\max(f(y),0)$ is a valid test function on $G$. We justify this compactness point below. Integration by parts in (13) and absorbing the cross term against $\chi^2|\nabla f(y)_+|^2$ give
$$
 \int_{\{\chi=1,\ |y|\le 2\beta\}} |\nabla y|^2
       \le C\left(\frac1{\log J_0}+\frac1{A_0^2}
                         +\frac{J_0^2s^2}{\delta^2}\right).         \tag{14}
$$
Here $\int |\nabla\chi|^2\le C/\log J_0+C/A_0^2$ by polar integration and the area of the annulus. That area is counted **once** in the physical plane.

For the test function justification take the radial cutoff with its support a little inside the two extreme radii, with the same bound, and first replace $f_+$ by $(f-\varepsilon)_+$ for small $\varepsilon>0$. Consider any converging sequence of test points with $f\ge\varepsilon$ and $d\le A_0J_0 s/2$. Choose paths of length below $2 A_0J_0 s/3$, parametrize with bounded speed, and pass to a uniformly converging subsequence. The starts converge on a compact part of the original tail. A limiting start still satisfies (7) with the same uniform estimate, and the germs converge there by regularity of the tail. Continue along the limiting path, allowing the closed rectangle and annulus. On each compact already continued piece the approximating paths have the corresponding lifts, by finite chains of open charts. This is valid for the Lipschitz limiting path by the same analytic continuation and integral estimates. By Section 3 no first encounter with limiting material or failure of interior continuation is possible. The $w$ bound cannot be reached even on the closed rectangle. Thus the endpoint has an open physical chart. If its $y$ is interior, a short final segment appended to a late approximating path reaches the point in $G$. If $y$ is on the boundary, it must be on the right side away from the corners. A short appended segment to the point reaches that side, contrary to assumption. This proves compact support for the test. The integration gives (14) uniformly for $0<\varepsilon<c_1/2$. The same compactness argument works for paths with any fixed slack in length and endpoints confined to compact subrectangles and compact subannuli.

## 5. Small energy forces a punctured disk

We show that under the no-exit assumption, for every $\rho\in[s/2,2s]$ the entire circle $|z-z_b|=\rho$ belongs to $G$. Begin at its mark and move along the circle. It suffices to prevent reaching $|y|=\beta$. The initial value is less than $\beta/8$ when $s$ is small, and length at most $4\pi s$ leaves ample slack. If this transition occurs, take a chain of points on it with $|y|$ separated by $3t$ in $[\beta/4,3\beta/4]$, for a small constant $t$ chosen below. The number can be taken at least $\beta/(10t)$ for small $t$.

Near these points use the smooth conformal length element
$$
                \Lambda |dz|,\qquad
                \Lambda^2=(10t/s)^2+|\nabla y|^2 .
$$
Each intrinsic ball of radius $t$ centered at such a point has Euclidean radius at most $s/10$ and $y$ displacement at most $t$, so these balls are disjoint, lie in $\{\chi=1,\ |y|\le 2\beta\}$ and have compact closure there by the preceding path argument. Here distances can be taken in $G$. Length bounds along paths to the centers and in the balls give the required fixed slack, and $J_0,A_0$ are large enough that this part of the annulus is inside the plateau of the cutoffs.

There is an absolute lower bound $c_3 t^2$ for the area of each such ball with area element $\Lambda^2\,dx_1dx_2$. To verify this, for a smoothly bounded compact subdomain $U$ of the ball neighborhood we have
$$
       \int_U\Lambda^2\le C\left(\int_{\partial U}\Lambda\,ds\right)^2.
                                                                    \tag{15}
$$
Indeed (12) gives $|\nabla y|^2\le C\det Dy+C'/\delta^2$, since $\det Dy=|y_z|^2-|y_{\bar z}|^2$. The last constant term is absorbed into a multiple of $(10t/s)^2$ by small $s$, with absolute final constants. Green's formula bounds the signed integral of $\det Dy$ by the sum of the squared lengths of the images of the boundary curves. On each subtract a constant from one coordinate in the line integral and bound its oscillation by the length. The ordinary area term has the same bound using the coordinates $10t z/s$. This proves (15), including regions with holes.

For detail on passing (15) to balls, approximate the distance to the center on a slightly larger compact neighborhood by smooth functions with gradient at most $2\Lambda$ and uniform error $\gamma\downarrow0$. This follows by local Euclidean convolution, since the distance is locally Lipschitz with gradient at most $\Lambda$ almost everywhere and $\Lambda$ is positive and smooth. Use an enclosing distance sublevel slightly larger than $t$, where the compactness argument has the same slack. For regular levels between $2\gamma$ and $t-2\gamma$ the sublevel area $V(u)$ of the approximation satisfies $V'(u)\ge \frac12\int_{\partial U}\Lambda\,ds\ge c\sqrt{V(u)}$ by the change of variables at a regular level and (15). Critical values have measure zero by Sard's theorem. Integrate the derivative of the nondecreasing function $\sqrt V$ to obtain the claimed lower bound on the original ball by letting $\gamma\to0$.

Summing over the disjoint balls now gives
$$
         c_4\beta t\le C t^2+
             C\left((\log J_0)^{-1}+A_0^{-2}+J_0^2s^2/\delta^2\right).
$$
Indeed the Euclidean term is integrated on $|z-z_b|\le 3s$ only, and the other term uses (14). First choose $t$ small enough compared with $\beta$, then $J_0,A_0$ sufficiently large, $\delta$ sufficiently small for the previous steps, and finally $s$ small. This is impossible. Hence each of the claimed circles is covered.

To conclude, suppose there were a neighborhood in which one of the two sign extensions of Section 4 was impossible. Then the preceding no-exit argument applies at **all sufficiently small scales** for that sign, since all the added paths stay in the neighborhood. The physical continuation family is single valued on a punctured disk about $z_b$ by Section 3. It is bounded there, locally uniformly on every fixed compact set of complex incident angles, by (7)–(8) and the flow estimate applied to the short paths around each circle. For angular bounds away from the original real angles one can use the same flow on any angle compact since (2) is linear and the operator coefficients are independent of the incident waves. The original finite angular growth estimate is preserved, by the same bounded linear operations applied to the anchored edges and the initial histories.

The bounded physical Helmholtz fields extend through the center, jointly analytically with the angles. For example expand on a small circle with no zero of any $J_n$ at its scaled radius. Boundedness removes the logarithmic and negative-power radial terms. The regular series on a smaller disk has geometric bounds after division by the original circle's radial factors, also on a smaller complex spatial neighborhood, uniformly for the angles on each compact set. Its central value at some incidence is nonzero by the original good stop. This contradicts the angular trace argument used in Section 3. Indeed the disk is connected to the approached paths, and infinitely many late rival walls give zero arcs in any smaller one. To check this last detail it suffices to start at a fixed reached point, connect it to material approaching $z_b$ by a path in the disk, and use first contact for the particular rival. The disk's continued field at its corresponding first angle agrees on the path up to contact and has zero trace on a wall arc there. This proves the assertion about reaching both signs. In particular the extensions can be taken inside $\Omega$ after the initial rim, with compact tracks and with the previously established inequalities for the actual limiting scalar $u$.

## 6. Excluding too many ends of this kind

Suppose a positive length set of path labels violated the theorem. Restrict to a bounded strip rectangle of finite times and a common rim interval. We can take a common $H_0>0$ in Section 4 on a positive outer length subset, since at each such stop both extensions work for all sufficiently small levels. The argument only needs the elementary countable union property of outer length. The final tail of the original track has $|u|<H_0/8$ eventually. Choose a common preterminal time and restrict to a positive outer length subset on which this holds from that time onward, using rational times. Take a small open physical disk in the regular strip image on which $|u|<H_0/8$, containing the points at that time of a further positive outer length subset. The disk can have closure in the reached image, disjoint from the limiting material. It can be chosen in a common local chart with fixed compact access for late rivals.

Infinitely many different physical endpoints are present. In fact the labels ending at any one physical point $a$ have length zero. To verify this, use the nonnegative weight $g(z)=1/(|z-a|\log(1/|z-a|))$ for $0<|z-a|<e^{-2}$ and zero farther out. Its square is integrable in the plane. By injectivity of the reached map and change of variables, the pullback of $g$ times the speed along the paths is square integrable over the bounded strip rectangle, hence has finite integral on almost every path there. A path approaching $a$ has infinite such integral by its radial distance change. One may take a countable union of bounded rectangles with the time coordinates bounded away from the start.

Select arbitrarily many labels with distinct endpoints. Their paths after the common time are disjoint up to and including their ends, since the ends lie on limiting material and the interiors in $\Omega$. The paths are compact after adjoining their limits. Truncate from the start at the last exit from the small disk. The resulting starts have a cyclic order on its boundary. Choose the extensions in this order alternately positive and negative. They can be confined in disjoint tiny neighborhoods of the selected ends, disjoint from the disk and the other selected paths. Each replaces the end of its own path. Thus the resulting truncated tracks are disjoint between different labels and lie outside the open disk. The positive tracks reach $u>H_0$ while avoiding $u\le-H_0/4$, and the analogous assertion holds for the negative tracks. All these strict inequalities on a fixed finite collection, and the bound on the disk with a slightly enlarged margin, pass to the first real fields for a single sufficiently late rival. This follows from compact avoidance and angular continuity. For the closed disk use compact access in its chosen chart and ordinary spatial continuation.

In the fluid inside the rim, the number of components of $\{u_j>H_0/2\}$ reaching $H_0$ is bounded uniformly in the rival, and likewise for $-u_j$. Here $u_j$ is its actual first real field. This is the superlevel estimate of the [finite-limit theorem](finitely-many-limiting-directions.md). The field has zero trace on the rim and the material. In a component of maximum $P\ge H_0$, compare $u_j-H_0/2$ with $k^2P$ times the potential of its indicator for the positive Dirichlet Green kernel on a fixed enclosing disk. The maximum principle gives a uniform positive lower bound for its area by logarithmic integrability. These high components avoid the whole small disk.

With enough consecutive positive-negative pairs, two pairs therefore have the same ordered high component labels. Join the two positive tips in their component and the two negative tips in theirs. Together with the tracks this would give disjoint connections of alternating boundary points in the closed exterior of the small disk on the sphere. The sign inequalities keep the connections disjoint even where a high component might cross other tracks. This contradicts planar separation and proves (1).

**What worked.** Freezing the first coordinate controls the histories using physical path length even with rapid winding in the second coordinate. A bounded-energy estimate in the physical plane forces both signs to be reachable unless the angular family extends through the endpoint. Starting the final tracks on a small interior disk avoids needing any control of earlier values on the way from the rim.

**Where this stops.** The argument leaves rank below two and the possible common null vector in (1). These are necessary conditions for an accumulating sequence of pairs. A single pair of different obstacles matching two prescribed incidences would not by itself give such a sequence.

[Finite checks](check_terminal_degeneracy.py) verify the frozen-coordinate change, the three-sided barrier, the area inequality at the differential level, the real linear algebra in (1), and the two calculations for vertical arcs in (11).

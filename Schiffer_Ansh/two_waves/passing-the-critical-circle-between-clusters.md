# Crossing the critical circle between clusters of common obstacles

Use closed planar sound-soft solids with $C^2$ boundaries and connected exteriors, scaled to wavenumber one. Let $a,b$ be the [annular crossing of orders 1 and 20](two-prescribed-annulus.md) and put
$$
                     p_*=b^2/a,\qquad \lambda=a/b .
$$
Compare $K_n\cup C_n$ with $W_n\cup C_n$, contained in a fixed ball. The central solids have radial graphs converging in $C^2$ to the circles of radii $a,b$, respectively. The common material $C_n$ is disjoint from $W_n$. Allow the two distinct prescribed directions to vary with $n$.

The capacity below is the squared $H^1(\mathbb R^2)$ capacity of [the capacity proof](vanishing-local-capacity-near-the-crossing.md), defined by minimizing the squared norm over smooth compactly supported functions at least one near the set. Put
$$
             m_n(x,s)=\operatorname{cap}(C_n\cap\overline B_s(x)).
$$

**Theorem.** Assume
$$
       \int_0^1\limsup_n\sup_x m_n(x,s)\,\frac{ds}{s}<\infty .     \tag{1}
$$
In a fixed open disk $O$ meeting $|x|=p_*$ assume the following two local conditions for some $h_n\downarrow0$.

* The portion $C_n\cap O$ is covered by balls of radius $h_n/1000$ whose centers are at pairwise distances at least $h_n$.
* We have
$$
       \lim_{t\downarrow0}\limsup_n
          \int_{h_n}^t\sup_{x\in O} m_n(x,s)\,\frac{ds}{s^2}=0 . \tag{2}
$$
Here for each fixed $t$ we use only $n$ with $h_n<t$.

Then for all sufficiently large $n$ the two full complex far fields cannot **both** agree. This includes exactly opposite waves, with no lower bound on either pattern or on any combination of them. The distance from $C_n$ to $W_n$ may tend to zero. Each covering ball can contain many components.

For example (2) holds for $m_n(x,s)\le M s^{1+\alpha}$ on $h_n\le s\le t_0$ in $O$, for any $\alpha>0$. It also holds with upper bound $M s/(1+|\log s|)^{1+\alpha}$. An example with nonvanishing total capacity is given at the end.

Under (1) alone, the [previous three-row theorem](three-rows-at-the-transition.md) required both limiting far fields to vanish and the limiting directions to be opposite for agreement to be possible. In that case only two real rows can be counted on to have local bounds after normalization in the gap. We use those two to carry the other two past the critical circle. The main issue is that the continuation has to change equations there, at a moving boundary with no uniform analytic extension.

## 1. The available fields

Assume agreement along a subsequence, passing to further subsequences as needed. Use the smaller obstacle's total fields. All four real and imaginary parts vanish on both central walls by the Dirichlet condition, Rellich uniqueness and continuation. They span a real space of dimension four even at exact opposition by [the independence argument](two-prescribed-eigenspaces.md). Give this space the $L^2$ norm on the gap $\operatorname{int} W_n\setminus K_n$. We use the following conclusions of the earlier proofs.

1. We can take a gap-orthonormal basis $U_n$ whose first two entries $G_n$ have uniformly bounded $L^2$ norms on every fixed disk after zero extension on material. Indeed take the two quadratures of the first wave and orthonormalize them first. Sections 1–3 of the [capacity proof](vanishing-local-capacity-near-the-crossing.md) and Section 2 of the [proof without clearance](common-material-up-to-the-outer-wall.md) give local boundedness and independent limits for those two entries before orthonormalization. Independence follows by propagation from the gap to the far exterior and the two incident quadratures. In the gap, $U_n$ converges to a basis $U^*$ of the real circular eigenspace, including $C^1$ convergence up to the moving inner wall, by [gap compactness](local-field-growth-at-the-nearest-component.md), Section 1. Write $G^*$ for its first two entries. Extend the references by the circular formulas, which are real analytic at all positive radii.
2. The [proof without clearance](common-material-up-to-the-outer-wall.md) gives a Hausdorff limit $C$ of the common material with first radial hit $p_*$ except at finitely many angles. Along any such ray, a compact segment starting in the gap and ending strictly before $p_*$ has a clear neighborhood for large $n$. The two bounded rows converge smoothly to the references on compact parts there by interior estimates and continuation.
3. For the two bounded rows let $T$ be their limiting two-by-four coefficient matrix in the signed circular basis $Z_{|m|}(r)e^{im\theta}$, $m=1,-1,20,-20$. Thus $Z_j$ is the real radial factor vanishing at $a,b$. The columns
$$
 B(z)=T\big(Z'_{|m|}(b)(z/b)^m\big)_m,\qquad
 A(z)=T\big(Z'_{|m|}(a)(\lambda z/b)^m\big)_m
$$
are independent for all positive radii on every ray except finitely many. This is the Laurent determinant calculation in [the two-row proof](two-bounded-rows-near-the-crossing.md), Section 1. In particular one can follow the outer zero near $v=b^2/z$ on each compact initial segment above, in independent variables $z=x_1+ix_2,\ v=x_1-ix_2$. All four fields and their characteristic integrals converge there by Section 2 of that proof. For this use only the indicated ray and its compact neighborhoods need clearance, including at the outer wall.

Choose a point $p$ of the circle in $O$ satisfying the last two ray tests. Rotate to $p=p_*>0$, incorporating the phases into $T$. All local estimates below are in these rotated coordinates.

## 2. A derivative estimate off the covering balls

Write $h=h_n$. Call a point safe here if its distance to every covering center is at least $h/100$. On a smaller neighborhood of $p$ we claim
$$
 \lim_{\delta\downarrow0}\limsup_n
 \ \sup_{\substack{|x-p|\le 3\delta\\ x\ {\rm safe}}}
               |\nabla G_n(x)-\nabla G^*(p)|=0 .                  \tag{3}
$$
A zero extension need not have small gradient right on the material.

Here are details. For a real row $u$ of $G_n$ we have a uniform local sup bound from the $L^2$ bound, since $\Delta |u|\ge-|u|$ for the zero extension and $e^t|u(x)|$ is subharmonic in three variables. On a small fixed disk around $p$ avoiding the central wall write
$$
                 (\Delta+1)u=\nu .
$$
This measure is the derivative into the fluid times arclength on material boundaries. Its variation on each compact $F$ in a smaller disk satisfies
$$
                      |\nu|(F)\le M\operatorname{cap}(F\cap C_n). \tag{4}
$$
Indeed $\sigma=(\Delta+1)|u|$ is nonnegative and dominates $|\nu|$ by the zero trace and the one-sided derivatives. This also follows by applying the distributional absolute value inequality separately in the fluid and adding the boundary term $|\partial_\nu u|$. The mass on a smaller disk is uniformly bounded by a fixed cutoff test. For the positive fundamental solution $g$ of $1-\Delta$, $g*(\chi\sigma)$ is uniformly bounded on a still smaller disk with $\chi=1$ there and nonnegative smooth cutoff supported in the original disk. To see this expand $(1-\Delta)(\chi|u|)$, using $(1-\Delta)|u|=2|u|-\sigma$. After convolution the cutoff derivative terms are bounded there by integration by parts away from the evaluation point. This proves the bound almost everywhere, hence everywhere by lower semicontinuity. For $\tau=|\nu|\big|_F$ the energy $\int (g*\tau)\,d\tau$ is therefore at most $M\tau(F)$. It equals the squared $H^{-1}$ norm by the positive kernel energy identity, or by heat regularization and monotone integration of the heat kernel with weight $e^{-t}$. Testing against capacity cutoffs gives (4).

Locally $u$ is the logarithmic potential with kernel $(2\pi)^{-1}\log|x-y|$ of $\nu-u\,dy$ restricted to a fixed small disk, plus a harmonic function. The latter has bounded local $C^2$ norm on a smaller disk by the uniform $L^1$ bound of the potential and interior estimates. For safe observation points near $p$, sources on the material are at least $9h/1000$ away. The contribution to the absolute gradient integral from distances below $t$ is bounded by
$$
        M'\left(t+\int_h^{4t}\sup_{x\in O} m_n(x,s)\frac{ds}{s^2}\right)
                    \quad (h<t/2).                               \tag{5}
$$
For the volume term integrate the inverse distance against bounded area density. For the boundary term use (4) and dyadic rings, with the innermost cost bounded by a constant times $m_n(x,h)/h$, controlled by the integral from $h$ to $2h$. All these disks are inside the chosen local patch for small $t$.

For fixed $t$ the remaining gradient with a smooth distance cutoff is uniformly Lipschitz with a constant depending on $t$. Hence two safe points tending to $p$ have gradients differing by $o(1)$ by (2) and (5). To identify this limit, compare with a point a small fixed distance before $p$ on the selected ray. That point has a fixed clear neighborhood, and can be moved by $O(h)$ to be safe if necessary. First take $t$ small, then the comparison distance small for this $t$, then $n$ large, using compact convergence in Section 1. This proves (3).

## 3. Passing through the inner edge once

Fix a small $\delta>0$. Start at $z=p-\delta+iy$ for $|y|\le l$, with $0<l<\delta/10$ sufficiently small for fixed $\delta$. The entire starting interval has compact clear access from the gap by the ray test. We can and do take $l$ small enough that the convergence and starting zero of Section 1 apply uniformly there. From each such point allow any safe piecewise smooth graph
$$
 z=x+iY(x),\quad p-\delta\le x\le x_1\le p+\delta,\quad
       Y(p-\delta)=y,\qquad |Y'|\le 1 .                            \tag{6}
$$
These paths stay within $3\delta$ of $p$. We claim that **all four physical rows** stay bounded by a fixed constant along them, uniformly for large $n$. For $\delta$ fixed the access width $l$ and how large $n$ must be can depend on $\delta$. All constants below can depend on the limiting basis and the selected ray.

We give the continuation details to address the lack of a fixed holomorphic neighborhood of the inner graph. Use the characteristic integrals (4)–(6) in [the two-row proof](two-bounded-rows-near-the-crossing.md), with a fixed anchor $c$ on the ray in the gap. For the vector of complexified fields $\Phi$, with $\Phi_{zv}=-\Phi/4$, use the representation
$$
 \begin{gathered}
 \Phi(z,v)=(P^z+Q^v)(z,v),\qquad
 dP^z=J_{z,\bar c}\,\alpha,\quad dQ^v=J_{c,v}\,\beta,\\
 \alpha=\Phi_z(z,\bar c)\,dz,\qquad\beta=\Phi_v(c,v)\,dv,\qquad
 J_{u,w}(X,Y)=\sum_{j\ge0}\frac{(-(X-u)(Y-w)/4)^j}{(j!)^2}.
 \end{gathered}                                                    \tag{7}
$$
The superscripts record the endpoints and continued branches. Derivatives with subscripts $X,Y$ below act on the trial arguments alone. The functions of those arguments start at $\Phi(c,\bar c)J_{c,\bar c}/2$ for each integral. Use the sup norm on a fixed large closed bidisk containing all evaluations in its interior, so trial derivatives are bounded on smaller bidisks. Along physical access the conjugate path gives
$$
             \partial_z U_n=P^z_X(z,\bar z)
                          +\overline{P^z_Y(z,\bar z)}+\alpha/dz.    \tag{8}
$$
In particular the first two entries of $\alpha/dz$ are known up to the bounded trial terms in (8) from $\partial_z G_n$. Their actual holomorphic germs exist along every path in (6), by physical continuation in one characteristic coordinate, as justified in Section 2 of the [forced circle proof](a-forced-circle-at-the-crossing.md). The vertical path used for the *zero* in (7) need not be the conjugate access in (8).

Initially continue the outer zero $(z,v)$ while $\bar v$ is on the fluid side of the inner graph. Put
$$
 A_o=(P^z_X+Q^v_X)(z,v),\qquad D_o=(P^z_Y+Q^v_Y)(z,v).
$$
Differentiating its four zero identities gives
$$
              \alpha=-A_o\,dz-(D_o+\Phi_v(c,v))\,dv .            \tag{9}
$$
Here the vertical integral and derivative are known up to the edge from the gap. At the circular state at $p$ the first two entries of the last column are a nonzero multiple of $B(p)$. Solve one of these equations for $dv/dz$, then use (9) and (7) to transport all four horizontal integrals. The identities persist by holomorphic uniqueness, so these integrals are the actual ones along the access. This last point follows also by taking the actual four horizontal germs, solving the simple row, and using the other equations to bound them.

For precision, work in a small fixed norm neighborhood of the circular integrals at $(p,a)$ and coordinate neighborhoods of $p,a$. At the start the state is within $O(\delta)+o_n(1)$ of that reference, by the convergence on the initial compact access. On this neighborhood (3), (8) and the nonzero entry in (9) give fixed bounds on $dv/dz$ and $dP^z/dz$ for all entries. The length of (6) is at most $2\sqrt 2\delta$. Consequently the state stays within $O(\delta)+o_n(1)$ up to first contact or the end, by taking $\delta$ small and then $n$ large. In particular $dv/dz$ is as close to $-\lambda^2$ as desired, by (3), continuity of the equations and the reference $v=b^2/z$. The vertical data are uniformly close to their reference values at the edge by the $C^1$ convergence there and characteristic integration on the fixed gap sector. Local continuation within the fluid follows by the simple root, with a limit at first contact from the derivative bounds.

If contact occurs write $I=\bar v\in\partial K_n$ there. Continue two zeros $(I,v),(z,v)$ together, using
$$
 \begin{gathered}
 A_i=(P^I_X+Q^v_X)(I,v)+\Phi_z(I,\bar c),\qquad
 D_i=(P^I_Y+Q^v_Y)(I,v),\\
 \alpha=-A_o\,dz+A_i\,dI+(D_i-D_o)\,dv,\qquad
 \beta=-A_i\,dI-D_i\,dv.                                         \tag{10}
 \end{gathered}
$$
Now $P^I$ and $\Phi_z(I,\bar c)$ are known on the fluid side of the inner arc and up to it, and $Q^v$ is transported by (7),(10). The first two entries of the columns $A_i,D_i-D_o$ span $A(p),B(p)$ at the circular state. In fact $A_i$ there is the inner horizontal derivative, and $D_i-D_o$ is the difference of the inner and outer vertical derivatives since their anchored terms cancel. Thus the two-by-two system for $dI/dz,dv/dz$ is uniformly invertible near that state. The reference derivatives are $\lambda^2,-\lambda^2$.

To justify starting (10) at the boundary, first use $I$ as independent variable. The determinant for $dz/dI,dv/dI$ is nonzero there since the determinant just checked is nonzero and its solution has $dI/dz$ close to $\lambda^2$. The outer zero can locally be written $z=Z(v)$ up to the edge from the vertical fluid side, since one of the first two horizontal derivatives at that zero is nonzero by (8)–(9) and the reference. Taking a small circle in the horizontal fluid neighborhood gives the simple root and its $C^1$ edge values. It is a common root by holomorphic uniqueness from the preceding path. On a short physical inner arc the data $v=\bar I,\ z=Z(\bar I)$ satisfy both zero identities and hence (10) along the arc. Apply the one-sided integration argument of [Section 5 of the first contact proof](weak-obstacles-at-every-exterior-radius.md) to (7),(10). In this formulation the actual anchored horizontal germs at $z$ can be used as given holomorphic coefficients, and the earlier coefficients at $I$ are continuous up to the boundary and holomorphic inside. The equations solved in $I$ are locally Lipschitz in the state, with constants allowed to depend on $n$ for this local construction. Integration along short paths in the fluid graph patch gives the solution continuous with its first derivative to the edge by contraction, agreeing with the arc data by uniqueness along the arc. All zero identities extend from the arc by extending each zero difference by zero and using Morera's theorem. No uniform radius for this step is required.

The inverse of this local $z(I)$ takes the next part of (6) into the fluid side. Indeed the derivative of the inverse is close to positive $\lambda^2$ and the fluid there is $\Re I>f_n(\Im I)$ with $|f_n'|$ small. This follows by the ordinary inverse function theorem after local $C^1$ extension across the boundary, or the graph argument in the same first contact proof. The assertion holds also at a corner of (6), since every outgoing slope lies in the same fixed cone.

Continue in $z$ from this initial piece. On the small fixed state neighborhood, (3), (8), (10) bound both moving coordinate derivatives and both integral derivatives for all four rows, using only the first two physical derivatives to solve for the coordinates. The same length bound keeps the state close to the reference. In particular we may arrange
$$
              |dI/dz-\lambda^2|\le\lambda^2/8,\qquad |f_n'|\le1/4 .
$$
Along (6) the derivative of $\Re I-f_n(\Im I)$ with respect to $x$ is then at least $\lambda^2/2$ almost everywhere. Thus there is no return to the edge, including for paths with arbitrarily many pieces. The fixed neighborhoods can be used for the entire short path by first choosing their margins and then reducing $\delta$ and increasing $n$. The bounded derivatives and invertible system allow ordinary interior continuation to the end. This proves the claim by (7) on conjugate physical paths. The proof did not estimate the two unbounded rows on the far side before starting the continuation.

## 4. Filling a disk and reaching the contradiction

Reduce $l$ if needed. Take any point $x_1+iy$ in $B_{l/2}(p)$ at distance at least $h/8$ from all centers. It is the endpoint of a path (6). Start on the horizontal segment at height $y$. For each center within vertical distance $h/100$ of the line with abscissa on the segment, insert a triangular detour with horizontal half-width $h/16$ and height $h/32$ directed away from the center. At equality of heights either choice works. The start must also be at distance at least $h/8$ from all centers. We can first discard covering balls missing $C_n\cap O$, so the fixed clear access guarantees this. The tents fit since the longitudinal endpoint clearance for such centers exceeds $h/16$. Their bases are disjoint by separation. Each tent is within $h/8$ of its own center and hence misses the other forbidden neighborhoods. Within horizontal distance $h/100$ of its center the detour height alone exceeds $h/100$. Centers just beyond the segment cannot affect the unmodified part by endpoint clearance. Thus the graph stays safe and its slopes are at most $1/2$ in absolute value.

We have bounded every row at all these endpoints. Balls of radius $h/8$ about the remaining nearby centers are disjoint and have safe boundary circles satisfying the same endpoint condition. For balls meeting $B_{l/4}(p)$ these circles lie inside $B_{l/2}(p)$ for large $n$. Inside each ball use the maximum principle in the fluid with zero material data, comparing both signs with a fixed multiple of $\cos(x_1-x_{1,\rm center})$. The first Dirichlet eigenvalue exceeds one by containment in the small ball. This gives a uniform local bound for all four rows on $B_{l/4}(p)$.

For clarity, here is the final application of the [local gradient argument](local-field-growth-at-the-nearest-component.md). Rotate as above and choose $o=p-\epsilon$ on the ray in the smaller disk. Pass to a limit $y_0$ of nearest points of $C_n$ to $o$. Its distance from $o$ is positive and at most $\epsilon$, so $|y_0|\le p$, with equality only at $p$. The inner part of this tangent disk has convergence by the local bound, the compact access to $o$ and continuation. Use the segment from $o$ to the moving nearest point. By Section 2 of that argument, with the translated disk as in [Section 3 of the three-row proof](three-rows-at-the-transition.md), at the first small fixed change of one nonzero row's gradient the four derivative changes equal a common complex scalar times $U^*(y_0)$ up to $o(1)$, with scalar bounded away from zero. The changes before the stop are uniformly small with integrals tending to zero. This estimate uses only local bounds about the endpoint and convergence before it. One chooses $\epsilon$ small enough that the selected reference row is nonzero throughout this patch.

If $|y_0|<p$, the outer zero stays before the inner edge up to that stop and (9) forces $U^*(y_0)$ into the outer derivative line by subtraction of the reference. If $y_0=p$, the final segment tends in direction to the positive real axis. The same subtraction uses either (9) or (10), according as the stop is before or after contact. At contact the two-column test applies even if the remaining length tends to zero. Thus $U^*(p)$ must lie in the span of the two full derivative columns. These are exactly the alternatives in Section 3 of the three-row proof, here using all four rows with no projection. Both are impossible by [the radial calculation (3)](weak-obstacles-at-every-exterior-radius.md), invariant under the fixed invertible change of basis. This finishes the proof.

## 5. Example and scope

Take a square grid of spacing $h\to0$ in a fixed square of positive area outside the central pieces and put disks of radii $\exp(-1/h^2)$ at its nodes. A cutoff linear in log radius between the disk and the unit circle bounds each capacity by $O(h^2)$, including the $L^2$ term. Subadditivity and counting give $m_n(x,s)\le C(s+h)^2$, proving (1),(2). The total capacity is bounded below. Indeed spread unit mass equally over the disks using uniform area on each. The self terms in the logarithmic energy sum to $O(h^2\log(\exp(1/h^2)))=O(1)$ and the other terms are bounded by dyadic summation using the grid count. The positive kernel of $1-\Delta$ differs locally from $(2\pi)^{-1}\log(1/|x|)$ by a bounded function, so duality gives the assertion. One can instead use a grid in an entire fixed annulus covering the critical circle, with the same estimates.

**What worked.** Crossing once on graphs of bounded slope allows the two available real rows to determine the moving coordinates and transport all four rows. The derivative estimate is needed only on the safe paths. Comparison then fills in the omitted balls.

**Limit.** A row of centers at spacing $h$ with capacity comparable to $h$ per center generally fails (2). The argument gives no exclusion of arbitrary surrounding material at this annulus or of general two-wave counterexamples.

[Checks](check_critical_circle_paths.py) test the path geometry, the outward derivative margin, the dyadic estimate and the limiting two-column algebra. The analytic estimates above are arguments on the actual fields.

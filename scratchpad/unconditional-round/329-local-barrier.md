# Concentrating a nested filling recovers the full determinant cost

Fix a single incident plane and wavenumber, and let a nonnegative volume potential be added in a bounded free open set $V$ of the exterior of a sound-soft native obstacle $K$. Write $p_q=(S_q-I)\delta_d$ for its scattered column. Use the normalization and the weak scattering identities of the [positive volume barrier](327-nested-barrier.md). For a nonnegative velocity $h$, let

\[
    a_q(h)=c_k\int_V h|U_q|^2,\qquad
    e_q(h)=\frac{\|\partial_h p_q\|^2}{a_q(h)},\qquad
    j_q(h)=\operatorname{tr}(iS_q^*\partial_h S_q).
\]

Set all three to zero for zero velocity. A path has column cost $E=\int e_q(\dot q)$ and determinant cost $D=\int j_q(\dot q)$. The following conclusions hold for arbitrarily large obstacles.

* Among monotone positive-potential paths from $0$ to $T1_V$ at fixed finite $T$, the supremum of $E$ equals the path-independent lifted determinant cost $D$. It is approached by cycling small contrast increments over disjoint, increasingly fine spatial cells, in any order.
* Fine rescheduling around a specified path in a fixed finite partition cannot decrease its cost in the limit. For the direct path $q=t1_V$, one can produce every limit between its cost and $D$ by mixing simultaneous and separate increments.
* An arbitrarily small, fixed local change of the spatial filling weight can ensure that the single plane column has **infinite-dimensional complex affine span on every contrast interval**. This generic-weight result applies in any one prescribed open patch in $V$, even for a rough inner wall. For a Lipschitz outer solid, a collision then has strictly positive finite-sample width and strictly more than $2\pi$ one-column cost along this straight weighted path. The rough-wall version gives a strict lower limit along smooth outer exhaustions.
* If $V=H^\circ\setminus K$ and its hard-barrier hypotheses hold, the same supremum statement holds up to the hard endpoint using paths which agree with the direct barrier after some finite contrast. For smooth strictly nested solids one can instead harden only an outer collar and leave the interior sealed. The supremum for sufficiently thin nonresonant collars drops by exactly $2\pi N^{<}_{H^\circ\setminus K}(k^2)$. At a matching plane it still exceeds $4\pi$ per connected returning shell room.

Thus driving the spatial resolution of serial local perturbations to zero approaches the largest cost in this class. A strict improvement on the direct one-plane condition must use simultaneous cancellation or change the path by a finite amount. These conclusions do not give a universal upper bound on the infimum.

## The exact cost lost to cancellation

Let $F_q$ map an incoming angular density to its interior total field. In the complex angular Hilbert space let $\varphi_q(x)$ denote the evaluation representer, so that $F_q f(x)=\langle\varphi_q(x),f\rangle$ for a.e. $x$. The kernel is Hilbert–Schmidt on the bounded region; it can be defined there as a Hilbert-valued $L^2$ function. Write $u(x)=U_{q,\delta_d}(x)$ and $I=\int h|u|^2$. The positive generator is $c_k F_q^*hF_q$ and the derivative of $p_q$ is its value on the atom multiplied by a unitary and by a scalar of modulus one. Consequently

\[
 e_q(h)=c_k\frac{\|\int h(x)u(x)\varphi_q(x)\,dx\|^2}{I},\qquad
 j_q(h)=c_k\int h(x)\|\varphi_q(x)\|^2\,dx .
\]

For $I>0$ their exact difference is

\[
 j_q(h)-e_q(h)
 =\frac{c_k}{2I}\iint h(x)h(y)
   \big\|\overline{u(y)}\varphi_q(x)-\overline{u(x)}\varphi_q(y)\big\|^2\,dx\,dy .
 \tag{1}
\]

This follows by expansion with the inner product conjugate linear in its first slot. It remains valid without division by individual pressures at their zeros. In particular, local cost per unit volume for shrinking uniform cells around an interior Lebesgue point with $u(x)\ne0$ tends to $c_k\|\varphi_q(x)\|^2$, independently of the pressure amplitude there. Formula (1) also shows that disjoint velocities $h_i$ have

\[
 \sum_i e_q(h_i)-e_q\Big(\sum_i h_i\Big)
 = \sum_i a_i\|v_i/a_i-\bar v\|^2,\qquad
 v_i=\partial_{h_i}p_q,\quad a_i=a_q(h_i),\quad
 \bar v=\frac{\sum_i v_i}{\sum_i a_i},
\]

with zero-cost terms omitted. This is the variance between the different normalized column derivatives.

## Realizing the trace by positive local schedules

Cut $V$ by dyadic cubes and discard null cells. On the direct path $q=t1_V$, $0\leq t\leq T$, the physical field has zero set of measure zero in $V$. In each open component it solves a constant-coefficient Helmholtz equation. Identical vanishing would contradict unique continuation for the bounded potential in the connected native exterior and the incoming plane at infinity. Equivalently, the usual strong unique-continuation zero-set property suffices. On this finite contrast interval the interior resolvent, the Hilbert–Schmidt interior Herglotz map, and the incident plane solution depend continuously on $t$ by the resolvent identity.

For a fixed $t$, the sum of the $e_q(1_{C_i})$ over the cells of a partition tends to $j_q(1_V)$ as the mesh tends to zero. Indeed, extend by zero to a fixed containing cube and divide the cell cost by the full cube volume. The resulting density is

\[
 c_k\,\frac{\|\operatorname{av}_{C}(1_Vu\varphi_q)\|^2}
                    {\operatorname{av}_{C}(1_V|u|^2)}
 \leq c_k\operatorname{av}_{C}(1_V\|\varphi_q\|^2),
\]

with the cube denoted here by $C$. At a.e. point in $V$, differentiation of the Hilbert-valued numerator gives the pointwise limit $c_k\|\varphi_q\|^2$. Fatou's lemma and the integrated upper bound give convergence of integrals. The same upper bound $j_q(1_V)$ is continuous and integrable in $t$, so the conclusion integrates over $[0,T]$.

For a fixed finite partition, subdivide $[0,T]$ into increments of size $\eta$. In each increment, raise every cell by $\eta$ separately, using any permutation, reaching the direct profile exactly at the end of the increment. During the increment the contrast differs from the direct profile by at most $\eta$ in $L^\infty$. The generator and plane column derivatives depend continuously on the finitely many contrast parameters. The work of a nonnull cell is positive throughout the direct compact path, so its quotient is uniformly continuous nearby. Positive homogeneity shows that the total cost tends, as $\eta\downarrow0$, to $\int_0^T\sum_i e_{t1_V}(1_{C_i})\,dt$. This is uniform over the orderings for the fixed partition. Now refine the partition, or take a diagonal sequence. Mixing a fraction $\theta$ of every increment simultaneously with a fraction $1-\theta$ sequentially gives the limit $\theta E_{\rm direct}+(1-\theta)D$.

The trace integral is independent of the path. At finite contrast it is minus the continuous change in argument of the Fredholm determinant of the scattering matrix. The cone of the bounded real nonnegative potentials used here is convex, finite states have unique outgoing solutions, and the relative matrix is continuous in trace norm along homotopies of these paths. The lifts agree since the endpoints are fixed. Integrating (1) gives $E\leq D$ on every such monotone path, proving the supremum statement.

For completeness, fix one finite partition and let continuous monotone schedules converge uniformly in their cell contrasts to a specified absolutely continuous monotone schedule. The measures $dq_{j,i}$ have fixed bounded total variation and converge weakly to the target measures. Finite-state continuity therefore gives weak convergence of $dA_j=\sum_i a_q(1_{C_i})\,dq_{j,i}$ and $dp_j=\sum_i\partial_{1_{C_i}}p_q\,dq_{j,i}$. The energy is lower semicontinuous by the dual formula

\[
 E=\sup_{z\in C([0,T];\mathcal H)}
  \left(2\Re\int\langle z,dp\rangle-\int\|z\|^2\,dA\right).
\]

It follows by completing a square and the density of continuous tests in vector $L^2(dA)$. Thus rapid local reordering cannot improve a given path in this limit. This assertion fixes the partition before passing to uniform path convergence.

For a nonresonant hard endpoint, or the full-volume barrier of the earlier note, the direct determinant lift has finite total variation. Atomize its initial segment $[0,T]$ and keep its original tail from $T$ to infinity. First make the finite-interval error tend to zero and then send $T$ to infinity. The resulting costs tend to the direct hard-endpoint trace lift; every path obtained by replacing any finite initial segment has the same total trace lift. This argument never inserts an exactly hard intermediate wall.

## Making one straight weighted path have infinite-dimensional column span

Let $P\Subset V$ be any open ball and start at the zero-potential native obstacle. Take the family $t w1_V$, $t\geq0$, with $w$ real, bounded, and bounded below by a positive constant on $V$. Perturbations to $w$ can be supported within $P$. For every positive integer $m$ the weights for which

\[
             p_w'(0),p_w''(0),\ldots,p_w^{(m)}(0)
                  \quad\text{are complex-linearly independent}            \tag{3}
\]

are open and dense in these local perturbations. Consequently the weights satisfying (3) for **every** $m$ form a dense residual set. For any such weight $p_w(t)$ is not contained in a finite-dimensional complex affine space on any nondegenerate finite contrast interval. This last conclusion also gives arbitrarily many affinely independent sample columns in every such interval. Neither hypothesis nor proof requires a collision, a simple shell spectrum, or an assumption on the fixed unweighted path.

Here are the details. Let $\Psi(x)$ be the outgoing far-field vector of the native point-source Green function $G(\cdot,x)$. For distinct interior points $x_i$ the vectors $\Psi(x_i)$ are complex-linearly independent. Otherwise their linear combination generates an outgoing field with zero far field. Rellich uniqueness and interior continuation force it to vanish in the connected native exterior punctured at these finitely many points; the isolated fundamental singularity at each $x_i$ then gives its coefficient zero. The point-source map is smooth into the angular Hilbert space on an interior ball. The native plane field $u=U_0$ is analytic there and not identically zero. Choose $m$ distinct points of $P$ where it is nonzero.

Take a fixed nonnegative smooth bump $\chi$ compactly supported in the unit ball, of positive mass. For distinct positive numbers $s_1,\ldots,s_m$ put $v_\epsilon(x)=\sum_i s_i\chi((x-x_i)/\epsilon)$. For small $\epsilon$ these bumps are disjoint and supported in $P$. The order-$j$ derivative at zero for the straight potential $t v_\epsilon$ is, up to the same nonzero dimensional conversion and the factor $(-1)^j j!$, the vector

\[
 \int \Psi(x_1)v_\epsilon(x_1)
       \prod_{l=1}^{j-1}\big[G(x_l,x_{l+1})v_\epsilon(x_{l+1})\big]\,
       u(x_j)\,dx_1\cdots dx_j .
 \tag{4}
\]

This is the convergent local resolvent expansion at $t=0$. Subscripts in the integral denote independent variables. In $n>2$ the common normalization for its leading terms is $\epsilon^{\,n+2(j-1)}$; in $n=2$ it is $\epsilon^{2j}|\log\epsilon|^{j-1}$. After dividing by this normalization the limit is a strictly positive scalar depending on $j,n,\chi$ times $\sum_i s_i^j u(x_i)\Psi(x_i)$.

Indeed if all variables lie in the same bump, rescaling each variable to the unit ball uses the positive leading Newtonian kernel $c_n|z-z'|^{2-n}$ or $c_2\log(1/|z-z'|)$. The outgoing native correction is regular in the chosen interior patch. In $n>2$ each same-bump link supplies $\epsilon^{2-n}$, while any distinct-bump link is uniformly bounded. A chain with at least one such transition loses a factor at least $\epsilon^{n-2}$. In $n=2$ a same-bump link gives $c_2|\log\epsilon|+O(1+|\log|z-z'||)$; any transition loses at least one power of $|\log\epsilon|$. Products of these chain kernels are integrable uniformly after rescaling, by successive integration from a chain endpoint using the bounded $L^1$ mass of a single singular kernel on the unit ball. This also justifies taking the Hilbert-valued limits against the smooth point-source vector. Rotations and translations of the bumps are unnecessary, so the same positive coefficient occurs at every $i$.

The $m$ limiting vectors for $j=1,\ldots,m$ are independent by the Vandermonde determinant and the point-source independence. Therefore the actual first $m$ derivatives are independent for some small $\epsilon$. Given any positive baseline weight $w_0$, consider $w=w_0+\tau v_\epsilon$. Choose $m$ continuous complex-linear observations of angular far fields detecting the independent derivatives for $v_\epsilon$. The determinant of their values on the derivatives in (3) is a polynomial in $\tau$ of degree at most $m(m+1)/2$. By (4) its top coefficient is the nonzero determinant for $v_\epsilon$. Thus all but finitely many arbitrarily small positive $\tau$ suffice. Openness follows from continuity of these finite resolvent products in the $L^\infty$ weight.

The observations can even be **any $m$ prescribed distinct receiving directions**. By point-source/plane reciprocity, $\Psi(x)(\omega_l)$ is a nonzero normalization factor times the native total field at $x$ with the opposite incident direction $-\omega_l$. These $m$ totals are linearly independent on $P$. A vanishing combination would continue throughout the native exterior, leaving a finite sum of distinct incident planes equal to a radiating correction. The spherical mean of the squared modulus of that sum tends to the sum of squared coefficients, while the correction decays. Hence the point vectors of these $m$ evaluations span $\mathbb C^m$ as $x$ varies in $P$. They still span after deleting the zero set of $u$, by density and continuity. Choose the points $x_i$ to give an invertible evaluation matrix. The same expansion and determinant then prove (3) already in the $m$ specified receiver coordinates; for these arguments the far fields and their parameter derivatives are smooth in direction. A countable list of distinct prescribed receivers can be treated by intersecting the residual properties for its successive initial segments.

For the Baire assertion one may fix a smaller closed ball in $P$ and use the Banach space of real $L^\infty$ perturbations supported there, restricted to the open set preserving $\operatorname*{ess\,inf}_V w>0$. Alternatively use smooth perturbations supported in that same closed ball, a closed Fréchet subspace of the ambient smooth functions; scaling the fixed smooth bump makes any prescribed finite set of seminorms arbitrarily small. The same polynomial proof gives density about each baseline in either topology. At finite real contrast the outgoing inverse exists and is locally analytic in the complex contrast parameter by the resolvent identity. Containment on any open time interval in an affine space of finite dimension would thus continue back to zero upon projection on its orthogonal complement, contradicting (3).

For $m=2$ at most three positive perturbation amplitudes can fail for the selected two-bump profile. The two independent derivatives give independent column differences at $t$ and $2t$ for all sufficiently small $t>0$, by Taylor expansion through order two. In particular **three** finite sample columns of a single perturbed straight path have positive distance from every common complex affine line in the width sense of [the column inequality](327-nested-column.md). Since the weight is bounded above and below on $V$, the hardening limit and the action estimate of [the positive barrier proof](327-nested-barrier.md) carry over with $F_t$ replaced in the generator by $\sqrt w F_t$. At a returning endpoint these samples give $E\geq2\pi+2\pi^2\,\mathrm{width}^2/A>2\pi$. The argument ensures this width for suitably perturbed weights; it does not assert it for $w\equiv1$. The fixed-weight residue mechanism is studied in [the uniform-return argument](329-uniform-return.md).

Every additional angular dimension can contribute to the quantitative obstruction. Parametrize a returning path by normalized accumulated work $s\in[0,1]$ and let $\mu_1\geq\mu_2\geq\cdots$ be the eigenvalues of the covariance $\int_0^1(p-\bar p)(p-\bar p)^*ds$, with $\bar p=\int_0^1p\,ds$. Then

\[
       A(E-2\pi)\ \geq\ 4\pi^2 \sum_{j\geq1}d_j\mu_j,\qquad
       (d_1,d_2,\ldots)=(0,2,2,6,6,12,12,\ldots).
\]

The closed-column Fourier identity expresses the left side as $4\pi^2\sum_{n\ne0}n(n+1)\|p_n\|^2$. Order the nonconstant temporal modes by increasing $n(n+1)$. The first $m$ coefficient vectors span a space of dimension at most $m$. Projection onto its orthogonal complement shows that the remaining Fourier mass is at least $\sum_{j>m}\mu_j$, the minimum covariance mass lost by a rank-$m$ projection. Sum these inequalities with the nonnegative increments $d_{m+1}-d_m$. For a generic localized straight path all $\mu_j$ are positive because its continuous column does not lie in any finite-dimensional affine space. Compressing the covariance to finitely many orthonormal angular observations gives individual eigenvalue lower bounds by the variational principle.

## Hardening only a smooth separating collar

Let $K\Subset H$ be smooth admissible solids, let $A=H^\circ\setminus K$, and let $H_\epsilon$ be the smooth inner parallel domain of $H$ at sufficiently small distance $\epsilon>0$, containing $K$. Add the potential only on the collar $V_\epsilon=H^\circ\setminus\overline{H_\epsilon}$ and set $C_\epsilon=H_\epsilon\setminus K$. At infinite contrast the outer exterior is the same as for $H$, while the buried Dirichlet domain $C_\epsilon$ is left free. Write $D_{\rm full}$ and $D_{\rm collar}$ for the determinant trace integrals of these two direct barriers. If $k^2$ is outside the Dirichlet spectrum of $C_\epsilon$, then

\[
            D_{\rm collar}=D_{\rm full}-2\pi N^{<}_{C_\epsilon}(k^2).
 \tag{2}
\]

The nonresonance ensures the ordinary hard-barrier convergence on both pieces. In the energy compactness argument the homogeneous weak limit vanishes in the outer exterior by outgoing uniqueness, and in the core by its Dirichlet nonresonance. The collar forces zero trace on both its smooth interfaces. The same argument on incident-direction derivatives yields trace-norm convergence of the scattering matrices. The positive finite-contrast determinant lift thus has a finite limit.

To see the integer in (2), use any regular outer standing cut for the two paths, with both endpoints transverse to the cut. At finite contrast the increasing standing form has positive crossing form on each crossing eigenspace, since an eigenfunction vanishing on the entire open collar would vanish throughout the connected finite-contrast domain. The crossing count is the decrease in its negative index. The limiting standing form for the collar is the direct sum of the outer standing form and the core Dirichlet form. Its index exceeds the full barrier's limiting index by $N^{<}_{C_\epsilon}(k^2)$. Monotone form convergence and endpoint invertibility give these limiting indices at all sufficiently large contrast. Both scattering paths have identical endpoints. Their determinant lifts differ by $2\pi$ times the difference of their clockwise crossing counts, giving (2). Equivalently use the regular relative cuts and their counting formula in the [relative phase-index proof](../../Schiffer_Ansh/scratchpad/soft-nested-relative-phase-index.md).

For all sufficiently thin collars $N^{<}_{C_\epsilon}(k^2)=N^{<}_A(k^2)$ and the nonresonance holds. The increasing smooth cores exhaust $A$, so each fixed Dirichlet eigenvalue decreases to the corresponding eigenvalue on $A$. Every component of $A$ loses an open outer collar patch: a path through the connected exterior of $K$ from that component to infinity must reach $\partial H$. Strict domain monotonicity then gives $\lambda_j(C_\epsilon)>\lambda_j(A)$ for every index, including multiplicities. Indeed equality would yield a nonzero eigenfunction on $A$ vanishing in the removed patch of each component, contradicting unique continuation. Together with the full relative phase count this gives

\[
 D_{\rm collar}=2\pi \dim\ker(-\Delta_A^{D}-k^2)
              +\sum_{\lambda\ne1}\beta(\lambda),
 \qquad \lambda\in\sigma(S_K^*S_H),
\]

where the nontrivial angles are counted with multiplicity. The remainder is positive for distinct smooth obstacles by the strict relative phase formula. A plane collision supplies two independent real eigenfunctions per shell room, whence the claimed strict $4\pi$ bound per room. Serial, fine-cell filling of any one of these positive-volume collars approaches this value even though the collar volume can be made arbitrarily small. An exactly surface-supported delta interaction is a different limit: at a collision its plane column is stationary at every finite coupling because the native pressure vanishes on $\partial H$. This last fact, and its converse via conormal orthogonality, are in the [distorted Born surface test](../../Schiffer_Ansh/scratchpad/soft-nested-distorted-born-and-single-wave-stopping.md).

More generally, take any smooth positive-volume separating mask $W\subset A$ whose hard limit splits into the exterior of $H$ and a finite union of smooth bounded Dirichlet components $C\subset A$, with $k^2$ outside their spectra. The same standing-cut proof gives $D(W)=D_{\rm full}-2\pi N_C^<(k^2)$. Domain monotonicity makes $N_C^<(k^2)\leq N_A^<(k^2)$. The thin collar realizes equality, hence

\[
 \inf_{\text{such separating masks }W}\
 \sup_{\text{finite initial local reschedulings on }W} E
    =2\pi\dim\ker(-\Delta_A^D-k^2)+\sum_{\lambda\ne1}\beta(\lambda).
\]

The inner supremum keeps the straight hardening tail after an arbitrary finite contrast; fine-cell schedules already approach it. This minimax computes exactly what choice of a shield and increasingly localized increments can achieve. The infimum over fully simultaneous schedules is a different problem.

## Where the one-column cost goes in a thin collar

For a hypothetical smooth strictly nested one-plane return there is a direct conclusion about the **uniform** collar path, even without subdividing it into cells. Write $e_\epsilon(t)$ for its cost density when the added potential is $t1_{V_\epsilon}$. Then for every fixed $B<\infty$,

\[
 \lim_{\epsilon\downarrow0}\int_0^{B/\epsilon}e_\epsilon(t)\,dt=0,\qquad
 \liminf_{\epsilon\downarrow0}\int_{B/\epsilon}^{\infty}e_\epsilon(t)\,dt\ \geq\ 2\pi .
 \tag{5}
\]

Thus a vanishing boundary-layer volume removes the entire contribution at bounded surface contrast. It gives no small upper bound on the remaining integral.

Use effective contrast $\eta=\epsilon t$ and one fixed enclosing sphere with its exact outgoing boundary condition. Denote the native truncated operator by $L:X\to X^*$ on its variational $H^1$ space, the trace on $\Gamma=\partial H$ by $\gamma$, and set

\[
 \langle M_\epsilon v,z\rangle=\epsilon^{-1}\int_{V_\epsilon}v\bar z,\qquad
 M=\gamma^*\gamma .
\]

In these formulas the form is linear in $v$. Smooth tubular coordinates give $\|M_\epsilon-M\|_{X\to X^*}=O(\sqrt\epsilon)$. Indeed the $L^2(\Gamma)$ norm of the difference between the traces at depth $s$ and zero is bounded by $C\sqrt s\,\|v\|_X$ by integration along normals; both individual traces are uniformly bounded in $L^2$, and the Jacobian is $1+O(s)$. The finite real surface-barrier operator $L+\eta M$ is invertible: an outgoing homogeneous solution vanishes in the outer exterior by flux and Rellich; transmission then gives zero Cauchy data in the smooth interior shell. Fredholm theory supplies surjectivity. The inverses are uniformly bounded on any compact interval $0\leq\eta\leq B$, so the volume inverses converge uniformly there in operator norm.

The matched native pressure $u=U_K$ vanishes on $\Gamma$ and is smooth on both sides. With $\xi=\partial_\nu u|_\Gamma$ for the outer normal, $u(y-s\nu)=-s\xi(y)+O(s^2)$. The same normal trace estimate, applied to test functions, gives

\[
 M_\epsilon u/\epsilon\ \longrightarrow-\gamma^*\xi/2\quad\text{in }X^*,\qquad
 \epsilon^{-2}\langle M_\epsilon u,u\rangle\ \longrightarrow\|\xi\|_{L^2(\Gamma)}^2/3 .
\]

The shell field $w=1_Au$, extended by zero beyond $H$, lies in $X$, has zero trace on $\Gamma$, and satisfies $Lw=\gamma^*\xi$ by Green's identity. Hence $(L+\eta M)^{-1}\gamma^*\xi=w$ at every finite $\eta$. Let $u_{\epsilon,\eta}$ be the total for $\eta M_\epsilon$. The resolvent identity, and then the differentiated equation, imply uniformly on $[0,B]$ that

\[
 z_{\epsilon,\eta}=(u_{\epsilon,\eta}-u)/\epsilon
     \longrightarrow \eta w/2,\qquad
 \frac{\partial_\eta u_{\epsilon,\eta}}{\epsilon}
   =-(L+\eta M_\epsilon)^{-1}(M_\epsilon u/\epsilon+M_\epsilon z_{\epsilon,\eta})
      \longrightarrow w/2 .
\]

The second convergence uses $Mw=0$. The limiting field $w$ vanishes near the enclosing sphere, so $\|\partial_\eta p_{\epsilon,\eta}\|/\epsilon\to0$ uniformly. Also $\langle M_\epsilon z_{\epsilon,\eta},z_{\epsilon,\eta}\rangle\to0$ uniformly. The triangle inequality in the $M_\epsilon$ seminorm now gives $a_{\epsilon,\eta}/\epsilon^2\to c_k\|\xi\|^2/3>0$. A zero conormal would give zero Cauchy data for the nonzero exterior plane field. Thus $e_{\epsilon,\eta}\to0$ uniformly on $[0,B]$. Cost is invariant under the change of parameter, giving the first limit in (5). For every sufficiently small $\epsilon$ the core is nonresonant and the complete collar endpoints match; the positive-volume closed-column inequality gives total cost at least $2\pi$. Subtraction proves the second limit.

In fact one may replace $B$ in both terms of (5) by **any $B_\epsilon=o(\epsilon^{-1/7})$**. First observe

\[
            \|(L+\eta M)^{-1}\|_{X^*\to X}\leq C(1+\eta).
\]

Otherwise there are $\eta_j\to\infty$, $\|v_j\|_X=1$ and $(L+\eta_j M)v_j=f_j$ with $\|f_j\|_{X^*}=o(1/\eta_j)$. The Gårding estimate bounds $\eta_j\|\gamma v_j\|^2$. A subsequence converges weakly in $X$ and strongly in $L^2$ to a field $v$ with zero surface trace. Tests vanishing on $\Gamma$ show it is zero in the outer exterior by outgoing uniqueness, and is a trapped Dirichlet eigenfunction on $A$, extended by zero. For each such trapped eigenfunction $e$, testing the equation with $e$ gives $\langle\gamma v_j,\xi_e\rangle_{L^2(\Gamma)}=o(1/\eta_j)$, with the pairing here linear in its first slot. Choose a fixed test with trace $\xi_e$, possible by smooth boundary regularity. Its surface-penalty term is $o(1)$; taking weak limits now gives $\langle\xi_v,\xi_e\rangle=0$. Taking $e=v$ gives zero Dirichlet and Neumann data for $v$ on the outer wall of every room, so $v=0$. Strong $L^2$ convergence and the Gårding estimate contradict $\|v_j\|_X=1$. This proves the inverse bound, including at the trapped frequency.

The explicit form error is $O(\sqrt\epsilon)$. Hence for $0\leq\eta\leq B_\epsilon$ with $\sqrt\epsilon B_\epsilon(1+B_\epsilon)=o(1)$, the Neumann series gives $\|(L+\eta M_\epsilon)^{-1}\|\leq 2C(1+\eta)$. Normal integration above gives $\|M_\epsilon u/\epsilon+\gamma^*\xi/2\|_{X^*}=O(\sqrt\epsilon)$ and $\|M_\epsilon w\|_{X^*}=O(\epsilon)$, since $w=u$ in this inner collar. Subtract the equations for $z_{\epsilon,\eta}$ and $\eta w/2$. Their residual before applying the volume inverse is bounded by $C(\eta\sqrt\epsilon+\eta^2\epsilon)$. Substitution in the differentiated equation then yields, throughout this range,

\[
 \|z_{\epsilon,\eta}-\eta w/2\|_X\leq C(1+\eta)^2\sqrt\epsilon,\qquad
 \|\partial_\eta u_{\epsilon,\eta}/\epsilon-w/2\|_X
                      \leq C(1+\eta)^3\sqrt\epsilon .
\]

In the $M_\epsilon$ seminorm the leading $\eta w/2$ is $O(\eta\epsilon)$. Thus the work divided by $\epsilon^2$ stays bounded below by a positive constant. The differentiated column divided by $\epsilon$ is bounded by $C(1+\eta)^3\sqrt\epsilon$, as $w$ is invisible outside. Therefore $e_{\epsilon,\eta}\leq C\epsilon(1+\eta)^6$. Its integral is at most $C\epsilon(1+B_\epsilon)^7$, which proves the assertion for $B_\epsilon=o(\epsilon^{-1/7})$. For example at least $2\pi$ of the limiting cost remains beyond physical contrast $\epsilon^{-1-\alpha}$ for every $0\leq\alpha<1/7$.

A spherical channel illustrates the larger scale where a genuine excursion can occur. In three dimensions at $k=1$ take native and outer radii $a,b=a+\pi$. The monopole component of a traveling plane has a returning scattering eigenvalue and its native total vanishes on both walls. For uniform $t>1$ in $b-\epsilon<r<b$, the reduced radial solution $v=rU_0$ has entrance logarithmic derivative $-\cot\epsilon$. Let $s=\epsilon\sqrt{t-1}$. Solving the constant-coefficient radial equation shows $v'(b)=0$ exactly when

\[
                 s\tanh s=\epsilon\cot\epsilon .
\]

For $0<\epsilon<\pi/2$ this has a unique positive solution, tending to the positive root of $s\tanh s=1$. The resulting contrast is of order $\epsilon^{-2}$. At this point the reduced outer boundary condition is Neumann, so the scalar $S$ eigenvalue is exactly the negative of its Dirichlet endpoint value; the partial-channel excursion has magnitude two independently of $\epsilon$. For $0\leq t\leq1$ the trigonometric transfer has strictly negative exit derivative when the entrance value is normalized to one, so there is no extra Neumann crossing there. Monotonicity of the lifted phase and this single antipodal crossing give exactly one full turn and pure normalized monopole cost $2\pi$. The other channels of the traveling plane are not asserted to return. Formula (5) applies directly under a *full* collision; the explicit $\epsilon^{-2}$ scale is established here only for the spherical channel.

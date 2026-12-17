# A two-wave match near the fifth ball level forces poles at other frequencies

Let $n\ge3$. Suppose that for each $j$ two distinct sound-soft obstacles $D_j,H_j$ in the unit ball $B$ give equal full complex far fields for two distinct incident directions at frequency $\kappa_j$, with
$$
             \kappa_j\longrightarrow\alpha=\sqrt{\lambda_5(B)} .
$$
The obstacles have $C^2$ boundaries and connected exteriors. Directions may vary, approach each other or be opposite. For enclosing radius $R_j$ we use scaled coordinates and $\kappa_j=k_jR_j$. Choose labels so that $H_j$ is not contained in $D_j$. If neither contains the other we may use **either** choice. Write $G_j$ for the unbounded common exterior.

**Theorem 1.** In dimension $n\ge4$ the scattering resonances of $D_j$ approaching the positive real axis converge locally, counting algebraic multiplicities, to **all the interior Dirichlet frequencies of the unit ball**. More precisely, around each such frequency $\beta$ every sufficiently small fixed disk eventually contains exactly its multiplicity in resonances, all converging to $\beta$. A compact positive real interval disjoint from these frequencies has a fixed complex neighborhood eventually free of resonances.

In particular the first cluster is a single simple resonance approaching $j_{n/2-1,1}$, and the next consists of exactly $n$ resonances approaching $\alpha=j_{n/2,1}$. This is a necessary condition on the individual obstacle $D_j$, even for pairs that are not nested. If $D_j\subset H_j$ then the larger obstacle has **no** resonances approaching any compact positive real interval.

**Theorem 2.** In dimension three the following assertions hold.

* There must be at least one pole approaching $\alpha$ and at least one additional pole tending, after extraction, to a strictly smaller positive frequency.
* At least **four** poles approach $\alpha$ if $\overline D_j\subset H_j$. It suffices that there be one fixed open ball $P$ centered on $\partial B$ such that $\partial G_j\cap P$ misses $\overline D_j$ for all large $j$. No lower bound on the separation is needed.
* The complete ball spectrum conclusion holds if the fourth Dirichlet eigenvalue of the region $\Omega_j$ defined below stays a fixed distance below $\alpha^2$.

All pole counts include multiplicity. In every dimension, after extraction there is a nondecreasing list of limiting frequencies with repetitions. The number at most $T$ on this list is asymptotic to
$$
                         \frac{|B|^2}{(2\pi)^n}T^n
                \qquad (T\to\infty).                              \tag{1}
$$
Here the limit of the obstacles is taken first. The statement concerns poles approaching the real axis, not all poles in large disks.

These conclusions concern arbitrary fixed frequency windows. For strictly nested pairs the [exponential estimate](resonances-for-the-smaller-obstacle.md) gives additional information about the distance of some poles to the measured frequency.

## 1. Vanishing traces on the whole sphere

Let $\Omega_j$ be a nonempty component of
$(\mathbb R^n\setminus\overline D_j)\setminus\overline G_j$.
It exists by the open material difference. By [Sections 1–2 of the opening theorem](one-opening-at-the-fifth-ball-eigenvalue.md), for large $j$ it is unique, $|B\setminus\Omega_j|\to0$, and there is a unit real combination of the interior fields, normalized in $L^2(\Omega_j)$, whose zero extension converges strongly in $H^1_0(B)$ along a subsequence to a ball eigenfunction at $\alpha^2$. Throughout, statements proved by extraction apply on any initial subsequence.

Identify the energy space for $D_j$ truncated at radius three with
$$
       V_j=\{v\in H^1(B_3):v=0\text{ a.e. on }D_j\}.
$$
We claim
$$
 \sup_{v\in V_j,\ \|v\|_{H^1(B_3)}\le1}
                      \|v\|_{L^2(\partial B)}\longrightarrow0 .       \tag{2}
$$
This statement is about **all** functions in $V_j$, with no equation imposed on $v$.

Indeed use [Sections 3–4 of the opening proof](one-opening-at-the-fifth-ball-eigenvalue.md) up to its test with a patch cutoff. They give a sequence $F_j$ of real total fields for $D_j$, extended by zero, converging strongly in $H^1(B_3)$ to a function $F$ equal to a multiple of the ball mode inside and a real exterior ball field outside. The normalization divides by the combined size of interior norm and incident coefficients in the average and divided difference coordinates. Either limit piece may vanish. Both vanish on the sphere, and
$$
              b=\partial_r F|_{1+}-\partial_r F|_{1-}
$$
is a real analytic function on the sphere which is not identically zero. In fact equality of the two derivatives would give a weak solution across the sphere, hence the forbidden continuation in equation (6) of that proof. This argument includes the purely imaginary standing incident combination at opposition. Analyticity of the derivatives also follows from the [ball series](independent-large-fields-near-the-ball-threshold.md).

Take $v_j\in V_j$ of norm at most one, weakly converging to $v$ in $H^1(B_3)$ after extraction. The trace converges strongly in $L^2(\partial B)$ by compactness. Test the weak equation for $F_j$ by $\zeta v_j$ for arbitrary smooth $\zeta$ compactly supported in $B_3$. Passing to the limit by strong against weak convergence and integrating by parts on the two sides gives
$$
                    \int_{\partial B} b\,\zeta v\,dS=0 .
$$
A nonzero analytic function on the connected sphere has zero set of surface measure zero. Thus the trace of $v$ vanishes. Applying this to a sequence contradicting (2) proves the claim.

## 2. Comparing the poles to a bounded Dirichlet problem

Let $X_j$ be the subspace of $H^1_0(B)$ vanishing almost everywhere on $D_j$. Use $\mu_{ij}$ for the Dirichlet eigenvalues defined by the energy on $X_j$, counted with multiplicity. This definition needs no regularity of the contact of the two boundaries. Min–max gives
$$
             \lambda_i(B)\le\mu_{ij}\le\lambda_i(\Omega_j).          \tag{3}
$$
The right side stays bounded for each fixed $i$. Indeed, by [interior concentration, Theorem 2 and its proof](interior-concentration-at-the-fifth-ball-level.md) we can pass to a subsequence and approximate every smooth function compactly supported in $B\setminus S$ strongly in $H^1_0(B)$ by elements of $H^1_0(\Omega_j)$. Here $S$ is empty in dimensions at least four, and in three dimensions it is at worst the zero cone of one nonzero traceless quadratic. Extract limits $\mu_{ij}\to\mu_i$ simultaneously for every $i$. Testing finite-dimensional subspaces gives
$$
                   \lambda_i(B)\le\mu_i\le\lambda_i(B\setminus S).   \tag{4}
$$

We prove that the limiting list of poles at the positive axis is precisely $\sqrt{\mu_i}$. The key point is that imposing an extra Dirichlet wall on $\partial B$ makes a negligible change to a uniformly invertible auxiliary problem, even when the original scattering problem is close to a pole.

Fix any positive frequency and use its small complex disk and the analytic forms $A(z)$ of [Section 2 of the pole count proof](resonances-for-the-smaller-obstacle.md). The forms on $V_j$ are the restriction of the same bounded form on $H^1(B_3)$ involving the outgoing radial derivative map on $\partial B_3$. Write $P_0$ for the fixed finite list of scaled Neumann coefficients called $P$ there. On both $V_j$ and
$$
              W_j=\{v\in V_j:v|_{\partial B}=0\},
$$
the form $B_0(z)=A(z)+P_0^*P_0$ is uniformly coercive. Denote the two reduced matrices by
$$
           I-P_0(B_0(z)|_Y)^{-1}P_0^*,\qquad Y=V_j,\ W_j,            \tag{5}
$$
with the functionals restricted to $Y$ in each case. The matrix size is fixed and the determinants count poles with multiplicity there.

The two matrices in (5) differ by $o(1)$ locally uniformly. To prove this take any convergent sequence $z_j$ in the disk and bounded coefficient vectors $a_j$. Put $u_j=(B_0(z_j)|_{V_j})^{-1}P_0^*a_j$. After extraction $u_j$ is bounded in $H^1$, converges strongly in $L^2$ to $u$, and $u|_{\partial B}=0$ by (2). Let $N_h$ be the $h$-neighborhood of $\partial B$. A smooth cutoff $\eta$ equal to one in $N_h$ and zero outside $N_{2h}$, with gradient bounded by $C/h$, gives
$$
        \int_{N_h}|\nabla u_j|^2
          \le C(1+h^{-2})\int_{N_{2h}}|u_j|^2+C\|u_j\|_{L^2(N_{2h})} .
$$
Indeed test by $\eta^2 u_j$ and absorb the gradient cross term. The finite-rank correction and right-hand side combine to a bounded $L^2$ source and the outer boundary term vanishes. On first taking the upper limit in $j$ and then $h\downarrow0$ the right side tends to zero, since
$$
              h^{-2}\int_{N_{2h}}|u|^2
                      \le C\int_{N_{2h}}|\nabla u|^2\longrightarrow0
$$
by integration along normals from zero trace. Thus cutting $u_j$ to zero in $N_{h/2}$ with transition in $N_h$ gives $\operatorname{dist}_{H^1}(u_j,W_j)\to0$. The solution on $W_j$ differs from $u_j$ by at most a fixed multiple of this distance, by subtracting the variational equations on $W_j$ and using coercivity. This proves the matrix assertion.

On $W_j$ the **uncorrected** problem splits as the direct sum of the interior problem on $X_j$ and the fixed outgoing problem outside the unit ball. Shrink the disk if necessary so the latter is invertible by exterior uniqueness and analytic inversion at its center. The only zeros for $W_j$ are then the positive square roots of $\mu_{ij}$ in the disk, with their usual multiplicities by the interior eigenbasis. On any compact subset avoiding all $\sqrt{\mu_i}$ the inverse on $X_j$ is bounded uniformly for large $j$, since
$$
                  \sup_i \frac{1+\mu_{ij}}{|\mu_{ij}-z^2|}
$$
is bounded by (3) and convergence of the finitely many low levels. Thus the $W_j$ matrix inverses are uniformly bounded there by the formula for $F_D^{-1}$ in Section 3 of the pole count proof, and their determinants are bounded away from zero. The same holds eventually for $V_j$. On a small circle about a limiting frequency, Rouché's theorem applied to (5) gives identical zero counts inside. This proves the spectral comparison.

If $D_j\subset H_j$ then $\Omega_j\subset H_j$ and $|B\setminus H_j|\to0$. Every bounded sequence of energy functions vanishing on $H_j$ has weak limits zero inside $B$, by strong $L^2$ compactness. In particular (2) holds for this side as well. The corresponding interior levels all diverge, since normalized functions of bounded energy supported on a set of vanishing volume contradict the same compactness. The comparison proves the assertion about the larger obstacle.

## 3. Consequences for the counts

When $S$ is empty (4) proves the complete spectrum statement. This also holds in dimension three under the fourth-level hypothesis by the interior concentration result. In dimensions $n\ge4$ the first nonradial level has multiplicity $n$ and precedes the second radial level as in the opening proof. The list is then independent of extraction, proving Theorem 1. In (4) both ends give the same leading counting term because $S$ has zero volume. For a direct proof, bracket by disjoint grid cubes with closures in $B\setminus S$ using the Dirichlet condition and by all cubes meeting $\overline B$ using the Neumann condition. For each fixed mesh the lattice point count on each cube gives $|B|/(2\pi)^n$ times its volume times $T^n$ at leading order. Both total volumes approach $|B|$ as the mesh tends to zero. This proves (1).

In three dimensions $\lambda_1(\Omega_j)$ stays bounded below $\alpha^2$ by a fixed positive gap by the opening proof. Since $\lambda_5(\Omega_j)\le\kappa_j^2$ by the four physical modes and the ground mode, (3) gives $\mu_1<\alpha^2$ and $\mu_5=\alpha^2$. We prove the stronger count under the patch hypothesis.

For a real projection of a unit coefficient vector in the average and divided difference coordinates of [Section 3 of the opening proof](one-opening-at-the-fifth-ball-eigenvalue.md), write $F_j$ for the total field of $D_j$, $v_j$ for its restriction to $\Omega_j$ extended by zero, and $T_j$ for its restriction to $G_j$ extended by zero. Thus $F_j=v_j+T_j$. We first show $\|v_j\|_{L^2}\ge c>0$ for every such vector. Otherwise take a sequence tending to zero in this norm and extract converging coefficient vectors and incident frames. The distributions $(\Delta+\kappa_j^2)T_j$ converge locally to the real exterior ball normal derivative times surface measure. That derivative is nonzero by [Section 1 of the pressure proof](independent-large-fields-near-the-ball-threshold.md), hence nonzero somewhere in $P$ by analyticity. After reversing the overall sign, choose a nonnegative bump $\psi$ compactly supported in $P$ giving a strictly positive limiting integral.

Put $w_j=(-v_j)_+$. The distributions $(\Delta+\kappa_j^2)w_j$ and $(\Delta+\kappa_j^2)(v_j)_+$ are nonnegative by the signed Dirichlet eigenfunction test in [Section 3 of the pressure proof](independent-large-fields-near-the-ball-threshold.md). Off $\overline D_j$ the first therefore dominates $(\Delta+\kappa_j^2)T_j$, since $w_j=(v_j)_+-F_j+T_j$. Test there with $\psi$ times a smooth cutoff between zero and one equal to one near $\partial G_j\cap\operatorname{supp}\psi$ and supported off $\overline D_j$. It exists for each $j$ by the patch hypothesis. Removing the cutoff increases the left side and does not change the right, which is supported on $\partial G_j$. Thus
$$
  0<c'\le\langle(\Delta+\kappa_j^2)T_j,\psi\rangle
                \le\int w_j(\Delta+\kappa_j^2)\psi .
$$
This contradicts $\|v_j\|_2\to0$.

Normalize now by $\|v_j\|_2$. The restriction of $T_j$ to $B$ tends to zero in $H^1(B)$ before normalization by exterior convergence, hence also after normalization by this lower bound. For any test $\varphi\in X_j$ the zero extension of $\varphi$ is an admissible test for $F_j$. Thus
$$
  \left|\int_B \nabla v_j\cdot\nabla\bar\varphi
                          -\kappa_j^2v_j\bar\varphi\right|
          \le o(1)\|v_j\|_2\,\|\varphi\|_{H^1(B)} .                  \tag{6}
$$
The estimate is uniform on the whole four-dimensional real space by the subsequence argument. Also $v_j\in X_j$ by zero extension from $\Omega_j$. If fewer than four eigenvalues $\mu_{ij}$ lay in a fixed small neighborhood of $\alpha^2$, a unit member could be chosen orthogonal to them. Its residual in the dual energy norm would be bounded below since $|\mu_{ij}-\kappa_j^2|/\sqrt{1+\mu_{ij}}$ is bounded below on the remaining spectrum. This contradicts (6). The comparison in Section 2 completes the proof. $\square$

**What worked.** Testing the matching field against arbitrary bounded-energy functions turns one nonvanishing analytic derivative difference into the whole trace estimate (2). Comparing coercive problems before counting poles allows this information to be used at frequencies other than the one measured.

**Limits.** The statement is conditional on a sequence of matches approaching the threshold. It gives no uniform rate for all the pole locations. In particular it does not exclude a sequence of obstacles acquiring the stated interior spectrum. The [model checks](check_sphere_decoupling.py) illustrate a large surface penalty and the reduced matrices near a repeated zero. They do not assume or construct matching obstacles.

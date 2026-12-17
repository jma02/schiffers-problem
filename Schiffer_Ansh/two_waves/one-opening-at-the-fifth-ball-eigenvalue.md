# One opening at the fifth ball eigenvalue

Consider bounded sound-soft obstacles with $C^2$ boundaries and connected exteriors in $\mathbb R^n$, $n\ge3$. Disconnected material is allowed. Both obstacles lie in a common ball of radius $R$. Scale to the unit ball $B$ at the origin and write $\kappa=kR$. Let
$$
             \alpha_n=\sqrt{\lambda_5(B)}
           =\begin{cases}
              j_{5/2,1}=5.7634591968\ldots,&n=3,\\
              j_{n/2,1},&n\ge4 ,
             \end{cases}
$$
where the zeros are the first positive zeros of the indicated Bessel functions and Dirichlet eigenvalues are counted with multiplicity.

**Theorem 1.** Fix $0<s<1$. There is an $\eta(n,s)>0$ such that if **either** obstacle misses a ball of radius $sR$ centered anywhere on the enclosing sphere, then any two distinct plane waves prescribed in advance distinguish the obstacles whenever
$$
                         kR\le\alpha_n+\eta(n,s).
$$
The pair can be opposite or arbitrarily close. The other obstacle can touch the enclosing sphere anywhere. There is no component bound. The surplus is qualitative. Below $\alpha_n$ even the opening is unnecessary by the eigenvalue count.

Here and below “distinguish” is for distinct obstacles and compares the full complex patterns. One can replace the opening by the following weaker condition for a sequence at the threshold.

**Theorem 2.** No sequence of distinct matching pairs in $B$ with $\kappa_j\to\alpha_n$ has the following property. For **one** of the two obstacles $D_j$ and a fixed open ball $P$ centered on $\partial B$, there exist functions $h_j$ on $P$ satisfying
$$
              h_j=1\ \text{a.e. on }D_j\cap P,\qquad
              \sup_j\|h_j\|_{H^1(P)}<\infty,\qquad
              \|h_j\|_{L^2(P)}\longrightarrow0 .                   \tag{1}
$$
Only the material in this patch matters. For example it may be covered by arbitrarily many balls whose largest radius tends to zero and whose radii satisfy $\sum_i r_{ji}^{\,n-2}\le C$. Take the maximum of smooth cutoffs equal to one on each ball, supported in the doubled balls and with gradient bounded by $C_n/r_{ji}$. Its squared gradient integral is bounded by the sum of the individual ones, and its squared norm is at most $C_n(\max_i r_{ji})^2\sum_i r_{ji}^{n-2}$. The same argument works for countable covers by weak limits of finite maxima.

Theorem 1 follows by taking a failing sequence with $\kappa_j\le\alpha_n+1/j$. The lower bound below gives convergence to the threshold. Pass to converging centers of the missing balls and use half the radius and $h_j=0$.

## 1. A physical combination converges to a ball eigenfunction

Use $G_j$ for the unbounded common exterior and $E_j$ for the exterior of $D_j$ from (1). The opposite obstacle will be denoted by $H_j$. All open regions of disagreement, that is, components of an individual exterior minus $\overline G_j$, are contained in $B$. On each such region the real and imaginary parts of the two total fields of its owner give four independent real Dirichlet eigenfunctions at $\kappa_j^2$. This follows from Rellich's lemma and the [independence argument including opposition](two-prescribed-eigenspaces.md), Experiment 1. In particular the eigenfunctions have zero trace in the sense of $H^1_0$, by truncation at small absolute heights. The first eigenvalue on this connected region is simple, so there is also a strictly lower mode. Zero extension and min–max give $\kappa_j^2\ge\lambda_5(B)$.

Put $L=\alpha_n^2$. We first show for **any** choice of one region $\Omega_j$ for each $j$ that
$$
                            |B\setminus\Omega_j|\longrightarrow0 .  \tag{2}
$$
Indeed take an orthonormal basis of the four physical modes on $\Omega_j$ and add the normalized positive ground state there. Extend by zero to $B$. Choose a unit linear combination $\phi_j$ of these five functions orthogonal to the first four ball modes. The energy is between $L$ and $\kappa_j^2$. By compactness, lower semicontinuity and equality in the spectral variational bound, a subsequence converges strongly in $H^1_0(B)$ to a unit ball eigenfunction $\phi$ at $L$. It is nonzero almost everywhere by analyticity. This proves (2), since a set of uniformly positive volume cannot have integral of $|\phi|^2$ tending to zero. The argument applies on every subsequence.

There is a region $\Omega_j$ on the $D_j$ exterior side for all sufficiently large $j$. Otherwise $H_j$ is contained in $D_j$ along a subsequence, by regularity of the domains. The opposite side has a region contained in $D_j$, so (2) makes $D_j$ fill $B$ in measure, contrary to (1). Take $\Omega_j$ on the $D_j$ side. There is eventually no second region on that same side by (2).

We need a combination of just the four physical modes converging strongly to a nonzero ball mode at $L$. For $n\ge4$ the ball has only one mode strictly below $L$, so the same proof works with only the physical modes, imposing orthogonality to that one mode. In three dimensions there are four lower modes. We will show that the ground eigenvalue of $\Omega_j$ stays a fixed distance below $L$. The ground coefficient in the five-term choice then tends to zero by the energy squeeze, giving the claim after dropping that term and normalizing.

For the ball spectrum, separation of variables gives orders $n/2-1+l$ for spherical harmonics of degree $l$. The first positive zeros increase strictly with $l$ by the radial Rayleigh quotient. The first degree-one zero precedes the second radial zero by Rolle's theorem applied to the regular radial solution, whose derivative is proportional to the degree-one solution. In three dimensions the second radial zero is $2\pi$, and the regular degree-two spherical Bessel function
$$
          (3/x^3-1/x)\sin x-(3/x^2)\cos x
$$
is negative there and positive near zero. This proves the counts since degree one has multiplicity $n$.

## 2. The ground mode cannot approach the same level in three dimensions

Suppose on a subsequence $\lambda_1(\Omega_j)\to L$. Take the five unit modes above and their five-term combination $\phi_j\to\phi$. After extraction all five modes have weak $H^1_0(B)$ and strong $L^2(B)$ limits, still orthonormal. For any of these sequences $v_j$ with limit $v$, and any smooth compactly supported $\chi$ in $B$, we have
$$
             \int_B \nabla|\phi|\cdot\nabla(\chi v)-L|\phi|\chi v=0 . \tag{3}
$$
Indeed apply Cauchy–Schwarz for the nonnegative form with energy $\int|\nabla f|^2-\lambda_1(\Omega_j)\int f^2$ on $H^1_0(\Omega_j)$ to $|\phi_j|$ and $\chi v_j$. The first energy tends to zero, the second stays bounded, and absolute value is continuous in $H^1$. Pass to the limit by strong against weak convergence.

Inside $B$, away from the origin, $\phi$ is a positive radial factor times a nonzero real homogeneous harmonic quadratic $x^T A x$, where $A$ is symmetric and traceless. This follows from the first radial zero at degree two. On a regular patch of the zero cone the left side of (3) is
$$
                         -2\int_{\{\phi=0\}}\chi v|\nabla\phi|\,dS
$$
by integration by parts on the two sides. Thus every one of the five limits has zero trace on every regular patch. The singular set is contained in the kernel of $A$, at most a line. A bounded line segment in dimension three can be cut out at arbitrarily small $H^1$ cost: in transverse distance $r$ take a cutoff zero up to $\epsilon^2$, one from $\epsilon$ onwards and linear in $\log r$ in between. Its squared gradient integral on the ball is $O(1/|\log\epsilon|)$. First truncate a Sobolev function at bounded heights, apply this cutoff, then remove the truncation. Away from the singular set the cone and the unit sphere meet transversely, since the normal to the cone is perpendicular to the radius. The local zero-trace characterization on Lipschitz charts and a partition of unity now show that $v$ restricts to $H^1_0$ on each nodal domain of $\phi$.

There are at most four such domains. For rank two the cone is two intersecting planes. For rank three, after possibly changing sign and making an invertible linear change, the quadratic is $x_1^2+x_2^2-x_3^2$. It has two negative cones and one connected positive region. Radial rescaling into the transformed ball preserves these component counts. In each nodal domain the restriction of $\phi$ up to sign is a positive first Dirichlet eigenfunction at $L$ (membership follows also by truncation). The Rayleigh quotient of each limit $v$ is at most $L$ by lower semicontinuity. Hence on each nodal domain it is proportional to $\phi$, by simplicity of the ground state. This gives room for at most four independent limits, contradicting the five orthonormal ones. This proves the assertion of Section 1.

## 3. The field on the common exterior

We give the convergence argument for real combinations, including coalescing angles. Use complex incident coordinates
$$
        I_{j,0}=(e_{j,1}+e_{j,2})/2,\qquad
        I_{j,1}=(e_{j,2}-e_{j,1})/(i|d_{j,2}-d_{j,1}|),
       \qquad e_{j,l}(x)=e^{i\kappa_j d_{j,l}\cdot x}.
$$
Let $c_j$ be the half sum of the directions and $\tau_j e_j$ the half difference with $|e_j|=1$. After extraction the frames and $\tau_j$ converge. For any converging complex coefficient pairs $(A_j,B_j)$ the incidents $I_j=A_j I_{j,0}+B_j I_{j,1}$ converge smoothly on compact sets to
$$
 I(x)= e^{i\alpha_n c\cdot x}
   \left(A\cos(\alpha_n\tau e\cdot x)
          + B'\frac{\sin(\alpha_n\tau e\cdot x)}{\tau}\right),       \tag{4}
$$
where $A,B'$ are the limiting coefficients, $c,e,\tau$ the limiting parameters, and the quotient at zero means $\alpha_n e\cdot x$.

Take the common complex total field in $G_j$ for this incident, extended by zero outside $G_j$, and denote it by $T_j$. It converges in local $H^1$ to the exterior Dirichlet total field $T$ of the **unit ball** for (4), extended by zero inside. Here are the details. Every boundary point of $G_j$ lies on at least one native wall. The common field has zero values there by continuation and continuity. Truncation as in Section 1 with a compact cutoff gives the zero extension and the usual energy identity. In particular on $B_4$,
$$
           \int_{B_4}(|\nabla T_j|^2-\kappa_j^2|T_j|^2)
                      =\Re\int_{\partial B_4}\bar T_j\,\partial_\nu T_j .
$$
If the $L^2(B_4)$ norms were unbounded, divide by those norms along a diverging subsequence. Interior estimates on $1<|x|<4$ and the outgoing representation for the correction on the sphere of radius three give smooth subsequential convergence on every compact subset outside $\overline B$, including near $\partial B_4$. The positive frequencies have a positive limit, so the kernels and their derivatives converge on separated compact sets. In this normalization the incident tends to zero. The identity gives bounded $H^1(B_4)$ norms, hence a unit $L^2$ limit, weakly in $H^1$. The limit vanishes inside $B$ by (2), since $\Omega_j$ misses $G_j$. Thus its exterior trace on the unit sphere is zero. Exterior uniqueness for the outgoing limit contradicts the unit norm. Without division the same argument identifies the limit as $T$, and the identity gives convergence of the gradient norms by comparison with the identity for $T$. This proves the claimed strong convergence.

## 4. Joining the two limits in the patch

Use the unit **physical** combinations $v_j$ obtained at the end of Section 1, extended by zero from $\Omega_j$, with $v_j\to\phi$ strongly in $H^1_0(B)$. Here $\phi$ denotes their limiting ball mode at $L$, of degree two for $n=3$ and degree one for $n\ge4$. On $\Omega_j$, $v_j$ is the real part of the total field of $D_j$ for some incident $a_j I_{j,0}+b_j I_{j,1}$. Put
$$
          \gamma_j=(1+|a_j|^2+|b_j|^2)^{-1/2},\qquad
                  A_j=\gamma_j a_j,\quad B_j=\gamma_j b_j .
$$
Extract convergent coefficients, writing $\gamma$ for the limit of $\gamma_j$. Thus
$$
                           \gamma^2+|A|^2+|B'|^2=1 .               \tag{5}
$$
Let $F_j$ be the real part of the total field of $D_j$ for the scaled incident with coefficients $A_j,B_j$, extended by zero through $D_j$. Almost everywhere
$$
                         F_j=\gamma_j v_j+\Re T_j .
$$
Indeed the two open sets account for the exterior of $D_j$ up to subsets of the smooth walls, by (2) and the absence of any second region on this side. Hence $F_j$ converges strongly in local $H^1$ to a function $F$ equal to $\gamma\phi$ inside $B$ and $\Re T$ outside.

Use a real test $\zeta\in C_c^\infty(P)$ in the patch of (1). In the weak equation for $F_j$ the test $\zeta(1-h_j)$ is admissible, since it vanishes on the material and the true wall is smooth. Replacing $h_j$ by its real part if necessary, $h_j\rightharpoonup0$ in $H^1(P)$ by (1). Strong convergence of the fields permits passage to the limit, giving
$$
                 \int_P \nabla F\cdot\nabla\zeta-L F\zeta=0 .
$$
Thus the two limits solve the same equation through the patch. The ball mode $\phi$ extends to an entire regular spherical mode $\Phi$ at wavenumber $\alpha_n$. By continuation from the interior portion of the patch and then through the connected exterior,
$$
                       \Re T=\gamma\Phi\quad (|x|>1).                \tag{6}
$$

This is impossible. The regular spherical mode decays at infinity, as does the scattered field. Thus $\Re I$ decays. For two distinct nonopposite limiting directions the four frequencies in $\Re I$ are distinct, so averaging the square on a separating ray gives $A=B'=0$. At coincidence the real part on a ray with $c\cdot x$ and $e\cdot x$ both nonzero is a sinusoid with affine coefficients in the ray parameter, giving the same conclusion. Then (6) forces $\gamma=0$, contradicting (5).

At opposition $c=0$ and $\tau=1$, so $I$ is purely imaginary by the same decay test. The real part of the outgoing correction $T-I$ then equals $\gamma\Phi$ outside. For each real spherical harmonic of degree different from that of $\Phi$, the corresponding radial coefficient of the correction is outgoing with zero real part. It must vanish since the regular and singular real radial solutions in the outgoing Hankel function are linearly independent. Therefore the trace of the correction on the unit sphere has just the one possible angular degree. But that trace equals $-I$ by the boundary condition. The function
$$
                  A\cos(\alpha_n t)+B'\sin(\alpha_n t),
                \qquad t=e\cdot x,\quad |x|=1,
$$
is a finite spherical harmonic sum only if $A=B'=0$. Indeed a polynomial restricted to the sphere and depending only on $t$ is a polynomial in $t$, as one sees by averaging over the two points $te\pm\sqrt{1-t^2}\,e^\perp$ for any fixed perpendicular unit vector $e^\perp$. The displayed function solves $f''+L f=0$ on $(-1,1)$, which has no nonzero polynomial solution. This again contradicts (5)–(6). Theorems 1 and 2 follow.

**What worked.** The five-mode count first forces an entire ball to be occupied in measure by a single region of disagreement on the chosen side. The nodal count then yields a strongly convergent combination of the four measured fields themselves. That strong convergence is what permits a weakly convergent cutoff in one patch. The phase argument at opposition uses the full complex exterior condition even though the interior limit is real.

**What remains.** Without (1), material can approach the enclosing sphere in a thin layer and the equation need not pass through it. No affirmative conclusion for general pairs at larger radii is asserted.

[Checks](check_fifth_ball_opening.py) cover the low ball levels, nodal signatures, normalization of the incident combinations and the obstruction at opposition. The surplus and the compactness proof are analytic.

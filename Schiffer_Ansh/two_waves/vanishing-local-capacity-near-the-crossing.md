# Two prescribed waves and common material with small capacity on small disks

Use planar sound-soft obstacles with $C^2$ boundary and connected exteriors. Scale to $k=1$. Let $a<b$ be the [radii of the crossing of orders 1 and 20](two-prescribed-annulus.md). Compare
$$
                 K_n\cup C_n,\qquad W_n\cup C_n                   \tag{1}
$$
inside a fixed ball. The central pieces have radial graphs converging in $C^2$ to the circles of radii $a,b$ respectively. The common material $C_n$ is outside $W_n$, and for some fixed $\delta>0$ lies in $|x|\ge b+\delta$. As usual use closed solids. For compact sets in the plane put
$$
 \operatorname{cap}(F)=\inf\{\|g\|_{H^1(\mathbb R^2)}^2:
                   g\in C_c^\infty(\mathbb R^2),\ g\ge1
                           \text{ near }F\}.
$$
Assume
$$
 \omega(s)=\limsup_{n\to\infty}\sup_x
                   \operatorname{cap}(C_n\cap\overline B_s(x)),
 \qquad             \int_0^1\omega(s)\frac{ds}{s}<\infty .         \tag{2}
$$
The limit superior is taken for each **fixed** radius. No uniform estimate down to the size of one component is required.

**Theorem.** For any two fixed nonparallel incident directions, the two full complex patterns cannot both agree for infinitely many $n$. This holds also for varying pairs staying a fixed positive distance from opposite incidence, including pairs of distinct directions tending to coincidence.

For a fixed opposite pair the conclusion holds under either of the following conditions.

* In the gap $\Omega_n=\operatorname{int}W_n\setminus K_n$ the real Gram matrices of the real and imaginary parts of the two total fields of the smaller configuration have least eigenvalue bounded below by a positive constant.
* No subsequence has a nonzero fixed real standing wave $P(x)=A\cos(d\cdot x)+B\sin(d\cdot x)$ whose scattered field for the smaller configuration tends to zero locally uniformly outside the enclosing ball. Here $d,-d$ are the directions.

In particular the first condition for opposite incidences holds for the circular preparation in the [four-row construction](four-rows-in-one-ball.md) whenever the actual fields converge on a compact subannulus with interior to the four independent target rows. Arbitrarily slow convergence is enough. More generally at opposite incidence a putative sequence of matches would require a standing wave as in the second condition with scattered fields tending to zero on a subsequence.

**Examples covered.** Each component may be of arbitrary shape inside its own disk of radius $t_{in}$ centered at $x_{in}$. Suppose $\max_i t_{in}\to0$ and for some $\alpha>0$
$$
  \limsup_{n\to\infty}\sup_x\sum_{|x_{in}-x|\le s}
                    \frac{1}{\log(1/t_{in})}\le C s^\alpha
                                  \quad (0<s<1).                   \tag{3}
$$
The disks used as covers may overlap. Then (2) holds. Indeed capacity is subadditive by taking maxima of nonnegative trial functions, with approximation by smoothing. Each disk costs at most $C/\log(1/t_{in})$ by taking a radial cutoff one up to $2t_{in}$ and logarithmically linear to zero at radius one. Its Dirichlet integral is $2\pi/\log(1/(2t_{in}))$ and its squared $L^2$ norm is $O(1/\log^2(1/t_{in}))$. Apply (3) at $2s$ for fixed small $s$.

This includes the [variable radius arrays](nearest-disk-at-variable-radii.md) in a fixed ball, since their weights are comparable to $1/\log(1/t_{in})$ by the small argument expansion. There is no lower bound on a nearest mass, no separation condition, and no rate hypothesis on the inputs. For nonparallel incidences there is **no preparation hypothesis at all**. For instance (3) includes $n$ disks of radii $e^{-n}$ equally spaced around a fixed outer circle. Total capacity need not tend to zero: the probability measures averaging uniform area on these disks have bounded $H^{-1}$ energies, by summing the logarithmic kernel on the circle, with self terms $O(n\cdot n/n^2)$. The capacity lower bound follows by duality.

## 1. A positive function on the limiting fluid

Here and below keep any subsequence necessary. The function $h_n$ minimizing $\|h\|_{H^1}^2$ subject to $h\ge1$ almost everywhere on the interior of $C_n$ satisfies $0\le h_n\le1$ by truncation. Put
$$
          \mu_n=(-\Delta+1)h_n,\qquad w_n=1-h_n .
$$
The empty set gives $h_n=0$. The variational inequality for nonnegative variations gives a nonnegative measure supported on $C_n$. The minimizer equals one there in the interior and has unit trace. Existence and uniqueness follow by projection on the closed convex constraint. Equivalently $h_n=G*\mu_n$ where $G$ is the positive kernel of $(-\Delta+1)^{-1}$ in the plane, with $G(y)=(2\pi)^{-1}\log(1/|y|)+O(1)$ near zero. These are the equilibrium functions used in [the weak-obstacle proof](first-contact-with-weak-obstacles.md). The measure masses and $H^1$ norms are uniformly bounded by a fixed cutoff of the enclosing ball.

We record a local measure inequality. For any restriction $\sigma$ of $\mu_n$ to a Borel subset contained in a compact $F$,
$$
                          \sigma(F)\le\operatorname{cap}(F).
                                                                    \tag{4}
$$
Indeed $G*\sigma\le1$ almost everywhere. To justify the energy estimate directly, smooth $\sigma$ by a nonnegative approximate identity of compact support. Its potential is still bounded by one, so its squared $H^{-1}$ norm is at most its mass by integration. Pass to the weak limit and test against the cutoffs for $F$ to obtain $\sigma(F)^2\le\sigma(F)\operatorname{cap}(F)$. This proof applies to the minimizer with any smaller open subset of the material as constraint as well, using its closure as support.

Pass to $\mu_n\to\mu$ weakly as measures and $h_n\rightharpoonup h=G*\mu$ weakly in $H^1$ and strongly in local $L^2$. By (4) on open balls,
$$
                         \mu(B_s(x))\le\omega(s) .
$$
Consequently $h$ is continuous. To see this, the integral against $\mu$ of the absolute logarithm over a ball of radius $s<1$ is bounded uniformly by
$$
                  \omega(s)\log(1/s)+\int_0^s\omega(t)\frac{dt}{t},
                                                                    \tag{5}
$$
with $2s$ usable in place of $s$ to include edges. Both terms tend to zero, the first by integrating the nondecreasing function from $s$ to $\sqrt s$ in (2). Truncate the kernel to get continuity.

We need a strictly positive lower bound for $w=1-h$. Fix $x$ and $0<s<1/4$. Let $\tilde h_n$ be the analogous minimizer with constraint just on $\operatorname{int}C_n\cap B_{2s}(x)$. Pass to a further weak limit $\tilde h=G*\tilde\mu$. The same estimates hold and $\tilde\mu$ is supported in $\overline B_{2s}(x)$. Thus $\tilde h(x)\le1/2$ for a sufficiently small fixed $s$, independent of $x$, by (5). In $B_s(x)$ compare
$$
       w_n(y)\ \ge\ \frac{s^2}{5}
                  \left(1-\frac{|y-x|^2}{s^2}-\tilde h_n(y)\right).
                                                                    \tag{6}
$$
The right side is nonpositive on the circle and in the material. Its image under $-\Delta+1$ is at most $(4+s^2)/5\le1$ in the fluid where $(-\Delta+1)w_n=1$. The positive part of the difference in the wrong direction gives the comparison by the weak equation. It has zero trace at the circle and vanishes on the material, so it is an allowed test by zero extension at the circle and the $C^2$ material boundary. Pass to the limit and use continuity at $x$. We have proved
$$
                      w\ge s^2/10>0,\qquad
                      \gamma=\mu/w,\qquad
                  \gamma(B_t(x))\le C\omega(t) .                   \tag{7}
$$
The quotient means multiplication of the measure by $1/w$. No uniform convergence of $w_n$ at the walls is being asserted.

## 2. Passing the equations to the limit

Work in $E=\{|x|>a\}$. Let $u_n$ be solutions for the smaller configuration, with zero trace, extended by zero over all material and bounded in $L^2$ on compact sets of the plane. We allow complex or real solutions. The cutoff and mean estimates of [the local field proof](local-field-growth-at-the-nearest-component.md), Section 2, give uniform local $H^1$ and $L^\infty$ bounds for the extensions. Pass to a weak $H^1$ and strong $L^2$ limit locally, denoted by $u$. We claim $u$ is continuous in $E$ and
$$
                      (\Delta+1)u=u\gamma\qquad\text{in }E .       \tag{8}
$$
For a smooth test $\varphi$ compactly supported in $E$, the central obstacle stays away from the support for all large $n$. Test the equation for $u_n$ with $w_n\varphi$, and that of $w_n$ with $u_n\varphi$. Both tests have zero trace on the common material. Subtracting gives after passage to the limit
$$
        \int (w\nabla u-u\nabla w)\cdot\nabla\varphi
                              =\int (2w-1)u\varphi .              \tag{9}
$$
The mixed gradient products cancel before passage to the limit. All remaining products converge by strong times weak convergence.

Use $\varphi=\psi/w$ in (9) with smooth compactly supported $\psi$ in $E$. The test belongs to $H^1$ by (7), and the vector on the left is locally square integrable. The left side becomes
$$
           \int \nabla u\cdot\nabla\psi
                      -\int \nabla w\cdot\nabla(u\psi/w).
$$
Since $(-\Delta+1)w=1-\mu$, this gives
$$
               \int\nabla u\cdot\nabla\psi
                         =\int u\psi-\langle\mu,u\psi/w\rangle .
                                                                    \tag{10}
$$
Initially the pairing is $H^{-1},H^1$. On compact sets its absolute value is bounded by a constant times $\int |\psi|\,d\mu$: approximate $u/w$ locally by uniformly bounded smooth convolutions converging in $H^1$. Thus the rightmost functional is a measure dominated in variation locally by $C\mu$. The logarithmic potential of that measure is continuous by (5). The same is true for the bounded volume term. Subtract these potentials locally in (10) and use harmonic regularity to get continuity of $u$. Now ordinary uniform convolution on smaller compact sets identifies the pairing in (10) with the integral against $u\gamma$. This proves (8).

We recall why a continuous solution of (8) vanishing on a full open annulus concentric with the inner circle vanishes throughout $E$. We only need propagation between circular sections, in either direction. Put $t=\log |x|$ and use the angular coordinate $\theta$. On every compact cylinder the equation is
$$
           (\partial_t^2+\partial_\theta^2)u=u\sigma ,
$$
where $\sigma$ is the image of $\gamma$ minus $e^{2t}\,dt\,d\theta$. On that cylinder $|\sigma|$ has uniformly small absolute logarithmic integrals on small balls by (5), (7) and the local metric comparison.

For propagation toward larger $t$ cut off the solution inside its zero band and beyond the circular section to be tested. This gives a compactly supported $v$ with
$$
          (\partial_t^2+\partial_\theta^2)v=v\sigma+f,
                  \qquad \operatorname{supp}f\subset\{t\ge t_1\},
$$
where $f\in L^2$ and $t_1$ is beyond that section. Use (7)–(8) of the [cylinder calculation](nearest-disk-at-variable-radii.md), Section 2, for positive half-integers $\alpha\to\infty$. For $q=e^{-\alpha t}v$ they give
$$
         q=G_\alpha*(q\sigma+e^{-\alpha t}f),\qquad
         |G_\alpha(y)|\le C(1+|\log |y||)
$$
on the fixed difference cylinder, using cylindrical distance, and $G_\alpha\to0$ uniformly away from zero. Those bounds for the inverse kernel of $(\partial_t+\alpha)^2+\partial_\theta^2$ and its angular partial sums are independent of the measure. The integral of $|G_\alpha|$ against translated $|\sigma|$ tends uniformly to zero by the small logarithmic integrals, first cutting out a fixed small ball. The volume error costs at most $C e^{-\alpha t_1}\|f\|_2$ by the square integrable logarithmic bound. These same estimates justify the convolution formula by angular projection, using distributional inversion and passage to the limit. Absorb the $o(1)\|q\|_\infty$ term and send $\alpha$ to infinity. The tested section is zero. Reverse $t$ for the other direction. This argument is also local in the radial interval, so no assumption at the inner circle is needed.

## 3. Uniform bounds and independence in the gap

For the prescribed plane waves the required local $L^2$ bounds hold. In fact the following proof works for entire incident solutions in any sequence converging smoothly on compact sets. Enclose all material strictly in a fixed disk of radius $R$. If the norm of a total field in $B_{R+3}$ diverges, divide by that norm. The incident part now tends to zero. In the free annulus interior estimates give uniform bounds for the normalized Cauchy data on $|x|=R+1$. The exterior Green formula for the outgoing part gives uniform bounds beyond $R+2$ on each compact set. We thus have local bounds on the whole plane and compactness as in Section 2. In particular the limit has unit norm on $B_{R+3}$. Beyond $R+1$ the limit is outgoing by that same representation. Its imaginary flux on $|x|=R+2$ is zero by Green's formula for the normalized total fields with real zero boundary conditions and smooth convergence near that circle. The outgoing expansion and Rellich uniqueness imply it is zero outside. By (8) and the propagation argument the limit vanishes in $E$. It also vanishes inside $|x|<a$ by the central material convergence. This contradicts its unit norm. This proves local bounds for all the total fields by the representation once more.

In the nonparallel case, pass to a subsequence with limiting directions. If these remain nonparallel, the limiting four real solutions are independent even on the open gap. Indeed a relation there would vanish throughout $E$ by Section 2. At infinity each limiting field is the corresponding plane wave plus an outgoing field decaying like $|x|^{-1/2}$ by the exterior representation. A real combination of the four incident terms cannot decay uniformly at infinity unless all coefficients vanish, by averaging its squared modulus on expanding disks and using the distinct frequencies.

If the directions coalesce, replace the second total field by its difference with the first divided by the signed small angular difference. These solve the same exterior problem with convergent smooth incident data, now tending to the angular derivative of the plane wave. The span is unchanged at every finite index. The limiting four real rows are again independent. Indeed a relation at infinity would first force the two coefficients of the derivative terms to vanish: on a ray with both longitudinal and transverse components nonzero these terms are the radial parameter times a sinusoid, while the other terms are bounded. The two original coefficients then vanish by the same oscillation argument. This covers varying pairs away from opposite incidence by compactness.

For fixed opposite directions a dependence in the limiting gap likewise continues to the exterior. It says
$$
                        \Re(\alpha U_++\beta U_-)=0
$$
there with complex constants not both zero, where $U_\pm$ are the limiting complex fields. The incident part has vanishing real part since the scattered parts decay. Thus this incident combination is $i$ times a nonzero real standing wave. Its outgoing correction is purely imaginary, hence also incoming and zero by the radiation condition. The scattered fields for the fixed standing wave consequently tend to zero on this subsequence in the exterior. The second alternative in the theorem precludes this. Under the first alternative independence is automatic by the given lower bound.

In each case the Gram matrix for the four chosen real fields in the gap is bounded below on the subsequence by a positive multiple of the identity. Indeed integrate first on any smaller concentric open subannulus compactly contained in the gap, using local convergence and the independence proof there, or use the assumed bound directly. Consequently the normalized fields of the [local field growth theorem](local-field-growth-at-the-nearest-component.md) have bounded $L^2$ norm on every fixed bounded set by the bounds just proved. If both patterns agree this contradicts that theorem, passing to a converging subsequence of nearest points. The segment version there uses only the four independent rows, zero traces and estimates in the gap and on the segment. It applies unchanged when the two directions vary. If $C_n$ is empty along a subsequence, (8) has $\gamma=0$ there. Each limiting total field then continues from its gap form (3) of the local field proof throughout $E$ by ordinary Helmholtz continuation. This is impossible since all those radial modes decay at infinity while the incident plane wave has modulus one. This completes the proof.

**What worked.** The equilibrium functions of all the common material give one test function shared by the fields. They can encode a large effect in the limit. The local capacity condition keeps the limiting complement of the equilibrium function strictly positive, which makes the same limiting equation available to every row. Its continuation property and the local growth result exclude the match.

**Where it stops.** Thin openings in a nearly solid barrier can fall outside (2). In particular an actual fixed boundary arc of positive length is not modeled by the small pieces in (3). The argument leaves a possible loss of real independence at opposite incidence and assumes the prescribed central limit geometry. It does not establish uniqueness for arbitrary obstacles.

[Checks](check_local_capacity.py) test the comparison barrier, the cancellation in (9)–(10), the uniform logarithmic cutoff estimates and the example of disks on a circle.

# Two prescribed plane waves and coverings of bounded total capacity

Consider planar sound-soft obstacles with $C^2$ boundaries and connected exteriors. Take $k=1$ by scaling. Use the [annular crossing of orders 1 and 20](two-prescribed-annulus.md), with radii $a<b$. Compare
$$
                K_n\cup C_n,\qquad W_n\cup C_n
$$
in a fixed ball, where the two central radial graphs converge in $C^2$ to the circles of radii $a,b$, respectively. The common material $C_n$ is disjoint from $W_n$ as closed material. There is no fixed clearance requirement.

**Theorem.** Suppose $C_n$ is covered by finitely many disks of radii $0<r_{nj}<1/2$ such that
$$
       \max_j r_{nj}\longrightarrow 0,\qquad
       \sup_n\sum_j\frac{1}{\log(1/r_{nj})}<\infty .                 \tag{1}
$$
Empty covers are allowed for empty material. There is no restriction on the locations, overlaps or clustering of these disks. For any two fixed nonparallel incident directions, at least one of the two full complex patterns distinguishes the obstacles for all sufficiently large $n$.

More generally, allow the two distinct prescribed directions to vary with $n$. If both patterns match for every $n$, then
$$
   |d_{1,n}+d_{2,n}|\longrightarrow0,\qquad
   \|u^\infty_{1,n}\|_\infty+\|u^\infty_{2,n}\|_\infty\longrightarrow0 .       \tag{2}
$$
In any Hausdorff limit of the common material, all rays except finitely many first meet it at $b^2/a$, and none first meets it farther out. Thus even for exact opposites a fixed open disk missing the material and meeting that circle precludes a sequence of matches. A uniformly analytic fixed arc of the inner graph, as in the [inner arc test](continuation-across-one-inner-arc.md), also precludes it.

It suffices in place of (1) that there exist real functions $\chi_n$ equal to one on the material with
$$
         \|\chi_n\|_{L^2(\mathbb R^2)}\longrightarrow0,\qquad
                  \sup_n\|\nabla\chi_n\|_{L^2(\mathbb R^2)}<\infty .        \tag{3}
$$
Equality on the interiors suffices by traces. For (1) take the maximum of cutoffs equal to one up to $r$, linear in log radius up to $\sqrt r$ and zero beyond. Their Dirichlet integrals are $4\pi/\log(1/r)$ and their squared $L^2$ norms are at most $\pi r$. Both costs for the maximum are bounded by the sums. In the second sum use $\sup_{0<r\le\max_j r_{nj}}r\log(1/r)\to0$.

The main step is a propagation result independent of the circular model. It replaces the [integrability assumption on local capacities](vanishing-local-capacity-near-the-crossing.md). The sum in (1) is a bound on a cover as the diameters vanish. Bounded capacity of the union alone would be automatic inside a fixed ball.

## 1. Limits of solutions off the material

Let $E$ be any connected planar open set. Consider real solutions $u_n$ of $(\Delta+1)u_n=0$ off $C_n$ in $E$, zero on the material and extended by zero. The same argument works if these hypotheses hold eventually on every relatively compact open subset. Assume (3) and local uniform $L^2$ bounds. Then every local strong $L^2$ limit which vanishes on a nonempty open set is zero on $E$.

We prove this assertion in Sections 1 and 2. By testing with a cutoff squared times the solution, the zero extensions have locally bounded $H^1$ norms. Extract a subsequence converging weakly in local $H^1$ and strongly in local $L^2$ to $u$. Pass also to weak limits of nonnegative measures on compactly supported tests,
$$
       |\nabla\chi_n|^2\,dx\ \longrightarrow m_0,\qquad
       |\nabla(u_n-u)|^2\,dx\ \longrightarrow A .
$$
Define $\nu=(\Delta+1)u\in H^{-1}_{\rm loc}(E)$. For a smooth compactly supported test $\varphi$ the following identities hold:
$$
 \begin{aligned}
       \langle\nu,\varphi u\rangle&=\int\varphi\,dA,\\
       \langle\nu,\varphi\rangle
           &=-\lim_n\int\varphi\,\nabla\chi_n\cdot\nabla(u_n-u)\,dx.       \tag{4}
 \end{aligned}
$$
Indeed test the free equation with $\varphi u_n$ for the first, expanding the squared gradient and using weak convergence for the cross term. For the second use $\varphi(1-\chi_n)$. Terms with undifferentiated $\chi_n$ go to zero by (3), and $\nabla\chi_n\rightharpoonup0$. Both tests vanish on the material.

In particular $\nu$ is a locally finite signed measure. The matrix of measures with diagonal $m_0,A$ and off-diagonal $\nu$ is nonnegative, by taking limits of squares of real linear combinations of $\nabla\chi_n,-\nabla(u_n-u)$. Taking densities with respect to $m_0+A$ gives $\nu=h\,m_0$ and $h^2m_0\le A$. A locally $H^{-1}$ measure in the plane has no atoms. Indeed test with bounded smooth logarithmic cutoffs shrinking to a given point, one there and tending to zero in $H^1$, and use dominated convergence for the measure. Thus we can discard **all atoms** of $m_0$ to get a nonatomic measure $m$ satisfying
$$
                     \nu=h\,m,\qquad h^2 m\le A .                         \tag{5}
$$
Only these two inequalities and the first identity in (4) will be used. In particular there is no need to divide by a limiting solution, evaluate it on an exceptional set, or prove continuity of a logarithmic potential.

## 2. Propagation for (4)–(5)

Use $t=\log|x-x_0|$ and the angle $\theta$ on a closed annulus in $E$. Work on a slightly larger annulus, using the same notation for the transformed function and the images of the measures. In cylindrical coordinates
$$
       (\partial_t^2+\partial_\theta^2)u=\nu-e^{2t}u .
$$
Indeed area transforms with factor $e^{2t}$ and the Dirichlet integral is unchanged. The pairing in (4) is preserved under this change of variables.

Suppose $u$ vanishes in an initial open band. Multiply it by a smooth cutoff $\psi(t)$ increasing from zero to one there and decreasing back to zero beyond a section to be tested, with the final decrease supported in $t\ge t_1$ strictly beyond that section. On the full cylinder put
$$
       q=e^{-\alpha t}\psi u,\qquad \rho=e^{-\alpha t}\psi\nu,\qquad
       M=\left\|e^{-\alpha t}\psi h\right\|_{L^2(m)}
$$
for positive half-integers $\alpha$. All sources and $q$ are supported in one fixed compact strip $J$. We use the real dual pairing between $H^{-1}$ and $H^1$. By (4)–(5),
$$
       M^2\le\langle\rho,q\rangle,\qquad
       ((\partial_t+\alpha)^2+\partial_\theta^2)q=\rho+f,\qquad
       \|f\|_2\le C\big(\|q\|_2+e^{-\alpha t_1}\big).                    \tag{6}
$$
Here $f=-e^{2t}q+e^{-\alpha t}(2\psi' u_t+\psi''u)$. The cutoff term at the initial band is zero.

Write $G_\alpha$ for the inverse of the displayed constant coefficient operator. Its multiplier at temporal frequency $\xi$ and angular integer $j$ is
$$
                       ((\alpha+i\xi)^2-j^2)^{-1}.
$$
It maps $H^{-1}$ to $H^1$ for each fixed $\alpha$, by the half-integer gap and the quadratic denominator at infinity. We need two estimates as $\alpha\to\infty$:
$$
 \begin{aligned}
  \|G_\alpha\rho\|_{L^2(J)}+\|G_\alpha^*\rho\|_{L^2(J)}
                                   &\le o(1)M,\\
                 \langle\rho,G_\alpha\rho\rangle&\le o(1)M^2.            \tag{7}
 \end{aligned}
$$
The first also holds with an $L^2$ source on $J$ and its $L^2$ norm on the right.

For the first estimate the inverse kernel is $(2\pi)^{-1}\sum_j g_{|j|}(s)e^{ij\theta}$ with $s$ the difference in $t$. Factoring the one-dimensional operators gives, for $l\ge1$,
$$
  g_l=(E_{\alpha-l}-E_{\alpha+l})/(2l),\quad
  g_0(s)=\mathbf1_{s>0}s e^{-\alpha s},\qquad
  E_d(s)=
  \begin{cases}
   \mathbf1_{s>0}e^{-ds},&d>0,\\
   -\mathbf1_{s<0}e^{-ds},&d<0 .
  \end{cases}
$$
Use continuous values of the combined kernels at zero. For $l<\alpha$ the bound is $C/\alpha$ uniformly in $s$: for $s>0$ use $e^{-\alpha s}\sinh(ls)/l$, increasing in $l$ up to $l=\alpha$. For $l>\alpha$ the bound is $1/(2l)$. Hence the squared $L^2$ norm in the angle is $O(1/\alpha)$ uniformly in $s$, by Parseval. Integrate over the fixed difference strip and use $\|\rho\|_{\rm TV}\le m(J)^{1/2}M$. Reflection gives the adjoint bound. Convolution with these kernels agrees with distributional inversion, for example by angular projection.

The second estimate is **one-sided**. For $|j|>\alpha$ the real part of the multiplier is nonpositive, since its numerator after rationalization is $\alpha^2-\xi^2-j^2$. The entire contribution of those modes to the real pairing is therefore nonpositive, by Plancherel or by smooth approximation in $H^{-1}$. No estimate of the absolute logarithmic integral against $m$ is needed.

For $|j|<\alpha$ the kernel is uniformly bounded by the preceding coefficient estimate. It tends uniformly to zero off any neighborhood of the diagonal on the difference strip. Indeed for $s>0$ the coefficients increase with $|j|$, so summation by parts gives $C/(\alpha|\sin(\theta/2)|)$ away from zero angle. For $s\ge\delta>0$ the terms with $l\le\alpha/2$ are bounded by $s e^{-\alpha s/2}$ and the others sum to $O_\delta(1/\alpha)$ by geometric decay in $\alpha-l$. For $s\le0$ the low kernel vanishes. As $m$ is finite and nonatomic on $J$, $\sup_x m(J\cap B_r(x))\to0$ by compactness. Integrating the absolute low kernel against $m$ in either variable therefore costs $o(1)$ uniformly. Its double integral against $\rho$ twice is bounded in absolute value by $o(1)M^2$ by Cauchy–Schwarz. This proves (7). The low kernel is continuous, so the integral represents the dual pairing even for the measure source.

Now $q=G_\alpha(\rho+f)$ and (6)–(7) give
$$
       M^2\le o(1)M^2+o(1)M\|f\|_2,\qquad
            \|q\|_2\le o(1)(M+\|f\|_2).
$$
Absorb to get $\|q\|_2\le C e^{-\alpha t_1}$. Sending $\alpha$ to infinity gives vanishing on every section strictly before $t_1$ where $\psi=1$, in the sense of vanishing on open subbands. Concentric annuli about a point of a zero disk now extend the zero to any larger concentric disk compactly contained in $E$. A chain of disks proves the assertion in Section 1. For a complex solution apply it to both real components.

## 3. Compactness at and away from the walls

For the smaller configuration the total fields of the two waves are bounded in $L^2$ on every fixed disk. This is also true for the angular divided difference when the directions coalesce. In fact it holds for any sequence of entire incident fields converging smoothly on compact sets. To see this, enclose the configurations strictly in $B_R$. If the norm on $B_{R+3}$ diverges, divide by it. By interior estimates around $|x|=R+1$ and the outgoing Green representation for the scattered part we now have bounds on every fixed disk. The same representation gives an outgoing limit beyond $R+1$ since the rescaled incidents tend to zero. The limit has zero imaginary flux on $|x|=R+2$ by Green's identity for each total field and smooth convergence near the circle. Thus the outgoing limit vanishes there and outside by the radiation condition and Rellich uniqueness.

In $E=\{|x|>a\}$ the hypotheses of Section 1 hold on each compact patch eventually. Propagation gives a zero limit there. It also vanishes in $|x|<a$ by the central convergence. The cutoff energy bound works across the central boundary too by zero extension, so local strong $L^2$ convergence contradicts the unit norm on $B_{R+3}$. This proves the claimed bounds. For bounded incidents the unscaled scattered limits are outgoing by the same representation, and the far fields converge uniformly on passing to a subsequence.

Assume matching. All real and imaginary parts vanish also on $\partial W_n$ by exterior uniqueness and the boundary condition. On the gap their limits are combinations of the four circular modes, with $C^1$ convergence from the gap side up to the moving walls in local coordinates, by [gap compactness](local-field-growth-at-the-nearest-component.md), Section 1. The independence of the limiting rows on the gap is determined in the far exterior by Section 2:

* With nonopposite, distinct limiting directions the four real incident terms are independent modulo decaying functions, by averaging their squares on expanding disks. For coincident limits use the first field and the angular divided difference. The second incident limit is $i(d^\perp\cdot x)e^{id\cdot x}$. A decaying real combination along a ray with both longitudinal and transverse components nonzero must have zero derivative coefficients, and then zero first-wave coefficients.
* With opposite limiting directions the first wave alone has two independent real rows. If at least one scattered limit is nonzero there are at least three independent real rows. Indeed a real relation $\Re(\alpha U_1+\beta U_2)=0$ forces $\beta=-\bar\alpha$ by the incident parts. The outgoing combination then has zero real part and so is incoming as well, hence zero. Two independent real relations exhaust this real coefficient plane and would make both scattered fields zero.

Any of these independent rows can be orthonormalized on the moving gap with bounded changes of coefficients since their limiting Gram matrix is positive definite. Thus the local bounds survive normalization.

We give details at the outer wall since continuity of the limiting field in the surrounding material is no longer available. At $p$ on the limiting outer circle write $u$ for any real row limit. In a fixed patch on either side,
$$
                         |u(x)|\le C|x-p|\quad\text{a.e.}                 \tag{8}
$$
Indeed the moving zero extensions have uniform local sup bounds by $\Delta |u_n|\ge-|u_n|$ and the mean inequality applied to $e^t|u_n(x)|$ in one extra variable. On the gap side use the boundary gradient estimates. On the outer side compare both signs to the distance barrier in [Section 1 of the moving wall proof](common-material-up-to-the-outer-wall.md), centered at each nearest wall point. In tangential and normal coordinates $y,d$ its form on a small fixed half disk of radius $l$ is a large multiple of $160d-32d^2/l+8y^2/l$. It is nonnegative on material, dominates the fields on the semicircle and has $(\Delta+1)$ nonpositive by uniform $C^2$ bounds and small $l$. On the normal it gives a bound by a constant times $d$. This proves (8) upon passage to the limit.

Testing with a cutoff on $B_{2r}(p)$ equal to one on $B_r(p)$ gives
$$
      \int_{B_r(p)}|\nabla u|^2+A(B_r(p))
                   \le C r^{-2}\int_{B_{2r}(p)} |u|^2\le C' r^2 .
$$
Use the cutoff estimate first for $u_n$ and then strong local convergence and the definition of $A$. Consequently (5) gives
$$
                  |\nu|(B_r(p))\le \sqrt{m(B_r(p)) A(B_r(p))}=o(r).
$$
It follows that $u(p+rX)/r$ tends in local $L^2$ to the linear function given by the inner gradient. Indeed on each fixed disk these rescalings are bounded in $H^1$ and have Laplacians tending to zero as distributions by the last estimate and (8). Every subsequential limit is harmonic and agrees with that linear function on the inner half.

This $L^2$ expansion suffices for the local exclusion lemma of [the moving wall proof](common-material-up-to-the-outer-wall.md), Section 1. We specify the replacement for its pointwise expansion. Use the two real rows of that lemma, with the first derivative normalized to one in the normal direction at $p$ and the second row of zero gradient there. On each fixed rescaled annulus $1<|X|<2$ the first row at scale $l$, divided by $l$, differs from the linear limit by $o_{l\downarrow0}(1)$ in $L^2$ with bounded $H^1$ norm. For the moving rows in their translated and rotated coordinates the same bounds hold in the limit superior as $n\to\infty$ for each fixed $l$, by the cutoff estimate on a slightly larger annulus and local strong convergence. The moving origin tends to $p$, and the row operations converge.

Select a circle in this annulus with squared $L^2$ trace error at most four times the integrated error and tangential energy at most four times the integrated energy, by averaging. The one-dimensional Sobolev inequality gives sup error tending to zero on these selected circles in the same order of limits. Back in physical units this is $o(l)$ on a circle of radius between $l$ and $2l$. This is exactly the input to barrier (5) in that lemma, with the same additional $O(l^2)+o_n(l)$ distance error. From that barrier onward the proof uses the resulting bounds at every smaller scale, the inner Taylor expansion of the independent second row, and local strong convergence. The dyadic selection for the second row uses only $L^2$ convergence. Thus the lemma still excludes contact at every $p$ where one limiting gradient is nonzero and there is an independent partner.

## 4. Conclusion and an example

If the two limiting directions are not opposite, the four bounded independent rows span the entire limiting eigenspace. At each point of $|x|=b$ some normal derivative is nonzero, since the radial zeros are simple. Thus Section 3 gives fixed clearance by compactness. [Theorem 1 for three bounded rows](three-rows-at-the-transition.md) excludes agreement, proving the first limit in (2).

For opposite limiting directions take the first two bounded independent rows. Their inner normal derivatives on the outer circle are nonzero trigonometric polynomials, so contact is possible at only finitely many angles. The final ray argument of [Section 3 of the moving wall proof](common-material-up-to-the-outer-wall.md) now applies. Specifically a passage to infinity would continue the first wave from decaying circular modes to its nondecaying incident field plus an outgoing correction. Thus there is nonempty limiting material and every ray hits it. Away from the finite contact and determinant exceptions the two bounded rows give the continuation on each compact initial ray segment and the first hit at $b^2/a$ by the [two-row calculation](two-bounded-rows-near-the-crossing.md), Sections 1–3. That argument needs local bounds on the two rows near the hit and convergence in the clear sector up to any preterminal mark. Both follow from Section 3 and interior convergence. Closedness gives the full circle and hence the upper bound on all first radii. The same two-row argument excludes a uniformly analytic inner arc. If one limiting pattern is nonzero we have three bounded independent rows. Sections 2–3 of the [three-row transition proof](three-rows-at-the-transition.md) exclude agreement at a ray of first radius $b^2/a$ outside its finite angle exceptions. Those sections use just the three local bounds and clear compact access on that ray, with no global clearance. This proves the second limit in (2) by subsequences.

Here is an example showing why (1) permits substantially different clustering. Use a fixed point $p$ strictly outside the central limit disk. On the circle about $p$ of radius $s_j=\exp(-4^j)$ put $n$ equally spaced closed disks of radius $r_{nj}=\exp(-2^j n)$, for $1\le j\le\lfloor(\log_2 n)/2\rfloor$. For large $n$ these disks are pairwise disjoint, since $2^j n/4^j\ge\sqrt n$. Take $p$ far enough for clearance. The sum in (1) is at most $\sum_{j\ge1}2^{-j}=1$.

In contrast, write $\omega(s)=\limsup_n\sup_x\operatorname{cap}_{H^1}(C_n\cap\overline B_s(x))$ as in the earlier theorem. For each fixed $j$ put equal probability on the $n$ disks of that ring, uniform in area on each. Its squared $H^{-1}$ norm is at most $C(1+4^j+2^j)$ with $C$ absolute, for all sufficiently large $n$ depending on $j$. Indeed the kernel of $(1-\Delta)^{-1}$ is at most $C(1+\log^+(1/|x|))$ on the relevant disk. Self interactions cost at most $C(1+\log(1/r_{nj}))/n$. Distinct disks at cyclic index distance $h\le n/2$ are separated by at least $c s_j h/n$, and $n^{-1}\sum_{h=1}^n\log(n/h)\le1$. Testing against any capacity cutoff proves $\omega(2s_j)\ge c/4^j$. Integration on $[2s_j,2s_{j-1}]$ for successive $j\ge2$ gives
$$
                         \int_0^1\omega(s)\,\frac{ds}{s}=\infty .
$$

**What worked.** The cutoff identity gives a positive energy cost for a source on the moving holes. In the weighted cylinder equation the high angular frequencies contribute with the opposite sign. Discarding those terms leaves a bounded kernel, so a finite diffuse measure suffices even if its local logarithmic integrals are large.

**Limit of the result.** The propagation proof is local and does not assume circles. Its application here still uses the specified four-mode limiting annulus. At opposite incidence (2) does not exclude both patterns tending to zero, and a dense layer with no cutoffs as in (3) requires a different estimate.

[Checks](check_bounded_cutoffs.py) cover the Fourier signs, low kernel bounds and the clustered example. They do not verify the compactness or continuation arguments.

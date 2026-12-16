# Short analytic portions of arbitrary planar walls, with no separation of the incident directions

Let $\mathcal K$ be a compact family of nonempty bounded planar sound-soft obstacles with $C^2$ boundaries and connected exteriors. Use $C^2$ convergence of regular boundary embeddings after labeling the finitely many components. Fix a band $0<k_-\le k\le k_+<\infty$. Let $A(D)$ be the relatively open set on $\partial D$ where the wall is real analytic, with length denoted by $|\cdot|$ and closure taken in $\partial D$.

**Theorem.** There is $\epsilon>0$ depending only on the family and the band with the following properties for every $D\in\mathcal K$.

1. If $|\overline{A(D)}|<\epsilon$, **each individual prescribed direction** identifies $D$.
2. If the wall is $C^\infty$ and $|A(D)|<\epsilon$, **any two distinct prescribed directions** identify $D$. They may be opposite or arbitrarily close. The analytic arcs can be dense in the wall.

Here identification means that equality of the full complex sound-soft far fields at the specified $k$ and direction or directions implies equality of the obstacles, for any admissible bounded $C^2$ sound-soft competitor with connected exterior. There are no restrictions on the competitor's size or number of components. Neither true nor competing material is required to be connected. Around every fixed admissible obstacle the conclusions hold with some neighborhood and a common positive threshold. Otherwise a counterexample sequence converging in $C^2$ with lengths tending to zero, together with its limit, would contradict the compact-family statement.

This is an alternative proof of the [earlier theorem for arbitrary directions](arbitrary-directions-and-short-analytic-boundary.md). The [one-wave result for smooth walls](one-wave-with-short-dense-analytic-arcs.md) also removes the second direction in part 2. We use the framework of the [previous short-boundary proof](two-prescribed-waves-and-short-analytic-boundary.md) and obtain uniform $L^p$ estimates, $1<p<2$, on the two continued Green functions using only one wave. These yield the power bound in (6). A second wave in part 2 of this proof is used only for a qualitative statement on contacts at smooth nonanalytic wall points.

## 1. Three restrictions on the angles

Take any convergent sequence of true obstacles and data in the stated ranges. Work at regular zero arcs in the physical fluid in a fixed compact subset of the limit fluid. As in Sections 1–2 of the previous proof, use the universal parameter disk of the normalization of the complex curve through the real arc on the product of the two exterior covering surfaces. Use both real quadratures of the first total field and in part 2 both of the second. The center is on the real arc. Use $z,w$ for the two independent characteristic coordinates, with $w=\bar z$ at physical points. Choose disks of radii $2r_j$ centered at $a_j$ staying in the respective material components, and write
$$
 u_j=\log((z-a_j)/r_j),\qquad v_j=\log((w-\bar a_j)/r_j),\qquad
 P=1+\sum_j(\log|1+u_j|+\log|1+v_j|).
$$
Choose bounded conjugate determinations at the center. Fix one component and write $u=u_1,v=v_1$, $U=1+\Re u,V=1+\Re v$. Both $U$ and $V$ are harmonic and bounded below by one, with uniformly bounded central values. The positive harmonic $P$ has uniformly bounded mean squares, since the holomorphic logarithms in it have bounded imaginary parts and bounded central values. The Green functions $g(z),g(\bar w)$ for this true obstacle, with pole at infinity and zero wall values, differ from $U,V$ respectively by uniformly bounded amounts, by (3) of the previous proof.

There exist fixed constants $K,C_0>1$ such that the following hold.
$$
 \begin{array}{ll}
 U\ge V+K,\quad U\ge C_0P
     &\Longrightarrow \Im u-\arg d\ \text{is within }1/8\text{ of }\pi\mathbb Z,\\
 V\ge U+K,\quad V\ge C_0P
     &\Longrightarrow \Im v+\arg d\ \text{is within }1/8\text{ of }\pi\mathbb Z,\\
 |U-V|\le K+2,\quad U\ge C_0P
     &\Longrightarrow \Im(u+v)\notin 2\pi\mathbb Z .                      \tag{1}
 \end{array}
$$
Here $d$ is the first direction identified with a complex unit number. The first two follow from the single-direction estimate of Section 2 of the previous proof,
$$
           |\Im(\bar d z+d w)|\le C(e^{(U+V)/2}+1+P).
$$
Indeed divide by $r_1 e^{U-1}$ or $r_1 e^{V-1}$ and choose $K$ and then $C_0$ large. This estimate uses the two reciprocal incident terms of the first field and its conjugate, and the single-layer bound on continued scattered terms.

For the third restriction suppose the sum of the arguments is a multiple of $2\pi$. Put $R=r_1 e^{(U+V-2)/2}$. Then $(z-a_1)(w-\bar a_1)=R^2$ and $|z|+|w|\le C_K R$ for $R$ large. Uniformly for wall points $y$,
$$
                    (z-y)(w-\bar y)=R^2+O_K(R).
$$
Consequently the principal square root times $k$ is $kR+O_K(1)$ with bounded imaginary part. On that strip the principal order-zero Hankel functions and $J_0$ are $O_K(R^{-1/2})$. For instance multiplying each Bessel solution by the square root of its argument gives $f''+(1+1/(4t^2))f=0$. On the positive real ray the derivative of $|f|^2+|f'|^2$ is bounded in modulus by $C t^{-2}$ times the same quantity. Integrating along bounded vertical segments then preserves the bound by the first order system.

Changing determination adds a multiple of $J_0$ with coefficient $O(1+\sum_j(|u_j|+|v_j|))=O(e^P)$ by the logarithmic Hankel series. The winding estimate follows by comparing each wall logarithm with the corresponding component center along the bounded interior paths of the previous proof. Its constants are uniform by the common tubular clearance and wall charts. Thus each continued scattered part has modulus at most $C_K e^P R^{-1/2}$ by the uniform wall length and conormal bounds of Section 1 there. For $U\ge C_0P$ and $|U-V|\le K+2$ this is less than one after increasing $C_0$. One of the reciprocal incident terms has modulus at least one, a contradiction. This proves (1).

## 2. A square integral for the gradient of the larger height

On a disk of radius $\rho<1$ write $\int_\rho F$ for integration with weight $\log(\rho/|\zeta|)/(2\pi)$ against area, and $\langle\cdot\rangle_\rho$ for normalized boundary means. In particular $\int_\rho\Delta F=\langle F\rangle_\rho-F(0)$. We prove
$$
     \int_\rho\big({\bf1}_{U\ge V}|\nabla U|^2+
                   {\bf1}_{V>U}|\nabla V|^2\big)\le C .                    \tag{2}
$$
All constants are independent of $\rho$ and the index of the sequence.

First $\int_\rho|\nabla P|^2\le C$ by the mean-square bound. For $W=U,V$ we have
$$
                  \int_{\rho,\ W\le C_0P+2}|\nabla W|^2\le C .
$$
Indeed apply the mean formula to $((C_0P+2-W)^+)^2$. Its boundary means are bounded by those of $(C_0P+2)^2$, and its Laplacian is twice the squared gradient of the harmonic difference on its positive set. The equality set causes no difficulty since the gradient of the difference vanishes almost everywhere there. Also
$$
                \int_{\rho,\ |U-V|\le K+2}|\nabla(U-V)|^2\le C .           \tag{3}
$$
Use a smooth convex function of $U-V$ with second derivative at least one on this interval and zero outside a slightly larger one. Its at most linear growth is paid for by $\langle U+V\rangle_\rho=U(0)+V(0)$.

For clarity, if $\Theta$ is a bounded local argument on the support of a smooth cutoff $0\le\chi\le1$, given by a single smooth harmonic branch locally there with consistent values, then
$$
             \int_\rho \chi^2|\nabla\Theta|^2
              \le C_\Theta\left(1+\int_\rho(|\nabla\chi|^2+|\Delta\chi|)\right).
                                                                            \tag{4}
$$
Expand $\Delta(\chi^2\Theta^2)$, use harmonicity of $\Theta$, and absorb the cross term by $8\chi|\Theta||\nabla\chi||\nabla\Theta|\le\chi^2|\nabla\Theta|^2+16\Theta^2|\nabla\chi|^2$. The boundary means on the left of the mean formula are bounded by $\|\Theta\|_\infty^2$.

Use smooth cutoffs with bounded first and second derivatives as follows. For $U\ge V+K+1$ and $U\ge C_0P+1$, take a product equal to one there, supported on $U-V\ge K$, $U-C_0P\ge0$, with transitions in the intervening intervals of length one. The first line of (1) gives the bounded signed difference $\Theta$ from a multiple of $\pi$ and $|\nabla\Theta|=|\nabla U|$. The integrals on the right of (4) are bounded by the preceding estimates, since the cutoff arguments are harmonic and the derivatives are supported in the transition intervals. The reversed cutoff treats $V$ larger. For $|U-V|\le K+1$ and $U\ge C_0P+1$ use a cutoff supported on $|U-V|\le K+2$, $U\ge C_0P$. The last line of (1) permits $\Theta=\Im(u+v)$ reduced to $(0,2\pi)$, giving a bound for the squared gradient of $U+V$. Together with (3) this controls both gradients there. Where $|U-V|\le K+1$ and $U<C_0P+1$, control $\nabla U$ by the low-height estimate and then $\nabla V$ by (3). This proves (2).

## 3. Uniform integrability and the wall estimate

Write $M=\max(U,V)$ and $m=\min(U,V)$. A direct estimate of $\Delta M^p$ would introduce a positive term where the two heights coincide. Instead fix any $1<p<2$ and put
$$
          b_p=\frac{p}{2-p},\qquad F=M^p+b_p m M^{p-1}.
$$
As a function of $U,V$ this is continuously differentiable across their diagonal by $p+b_p(p-1)=b_p$. Its first derivatives are locally Lipschitz for $U,V\ge1$. The distributional Laplacian therefore has no interface measure. Where $M=U$ it is
$$
 \Delta F=(p-1)\big(p U^{p-2}+b_p(p-2)V U^{p-3}\big)|\nabla U|^2
              +2b_p(p-1)U^{p-2}\nabla U\cdot\nabla V ,
$$
and elsewhere the variables are exchanged. The formula continues to hold almost everywhere in case the two harmonic functions agree identically. Put $N_\rho=\langle U^p+V^p\rangle_\rho$. By (2), Cauchy–Schwarz, and $M^{p-2}\le m^{p-2}\le1$,
$$
 \begin{aligned}
      N_\rho
        &\le 2\langle F\rangle_\rho\\
        &\le C_p+C_p\left(\int_\rho
              U^{p-2}|\nabla U|^2+V^{p-2}|\nabla V|^2\right)^{1/2}
         \le C_p+C_p\sqrt{N_\rho}.
 \end{aligned}                                                             \tag{5}
$$
In the last step apply the mean formula to $U^p+V^p$. This proves the desired uniform bound. In particular the harmonic difference $g(z)-g(\bar w)$ is the Poisson integral of an $L^p$ density of uniformly bounded norm by weak compactness and radial convergence.

Use $L=|\overline{A(D)}|$ for one wave, and $L=|A(D)|$ in the smooth two-wave case. The support of this density up to null sets has normalized circle measure at most $C L$. Here are the details of the contact argument and its dependence on the number of waves.

* The bounded analytic reciprocals of the translated coordinates give finite radial limits almost everywhere. Both cannot be in the open fluids by local properness of normalization and path lifting. If both end on walls the density is zero.
* When one coordinate ends on a wall with the other in the open fluid, the [one-wave free-coordinate result](../scratchpad2/finite-wall-free-characteristic.md) puts the wall endpoint in $\overline{A(D)}$. With a smooth wall and two distinct waves, the [isolation theorem](isolated-contacts-and-analytic-continuation.md) leaves only countably many possible nonanalytic endpoints. This is used separately for each actual pair of directions, including opposite directions. It requires no estimate uniform in their separation.
* The projection of circle measure on the radii ending on a wall is dominated by harmonic measure at the physical center. Compose the bounded Dirichlet extension of nonnegative continuous data with the corresponding coordinate and apply Fatou's lemma. The harmonic measure density is uniformly bounded by the compact-family estimates in Section 1 of the previous short-boundary proof. Countable exceptional sets contribute zero.

Hölder's inequality gives an $L^1$ bound $C_p L^{1-1/p}$ for the density. Differentiating its Poisson integral bounds the gradient of the difference at the disk origin. For a regular physical zero arc with complexified parametrization $(z(t),\overline{z(\bar t)})$ in the fluid product on $|t|<r$, centered at the point $x$ on the real arc, it follows that
$$
                  |\partial_\nu g(x)|
                       \le \frac{C_p}{r |z'(0)|}\,L^{1-1/p}.              \tag{6}
$$
Indeed the lift to the centered parameter disk has derivative at most $1/r$ by Schwarz's lemma, and the imaginary-direction derivative of the pulled-back difference has modulus $2|z'(0)|\,|\partial_\nu g(x)|$.

## 4. Applying the estimate to arbitrary competitors

We give the limiting step to specify why it needs no second direction in part 1 and no limiting distinctness in part 2. If a claimed threshold fails, take counterexamples with $L_n\to0$ and pass to a converging subsequence of true walls, frequencies and directions. Denote the true fluids by $E_n$ with limit $E$, the unbounded common exterior by $G_n$, and put $O_n=E_n\setminus\overline{G_n}$. The arguments of [Section 3 of the previous short-boundary proof](two-prescribed-waves-and-short-analytic-boundary.md) now apply using (6). We give the steps below.

1. The $O_n$ are uniformly bounded by the far-field decay of the scattered part of the first wave and Rellich uniqueness. If the competitor is contained in the true obstacle, the [same-sided contact argument](../scratchpad/contact-audit.md) forces every true boundary component to be shared or disjoint from the competing wall. A distinct competitor then gives a whole true component in its fluid. The competitor's analytic total field vanishes there, forcing that $C^2$ component to be analytic by the planar harmonic leading polynomial and the analytic implicit function theorem after radial division at critical points. Its length is bounded below by regular convergence. This contradicts $L_n\to0$.
2. Thus $O_n$ are eventually nonempty. The first real quadrature vanishes on $\partial O_n$ and gives a nonzero Dirichlet eigenfunction on a component. Truncation away from level zero gives membership in $H^1_0$ there. Faber–Krahn gives $|O_n|\ge c>0$ uniformly. No boundary estimates on the competitors enter this bound.
3. The first real quadratures converge on compact fluid subsets to a nontrivial field $u_0$. Off its zero set, indicator functions of $O_n$ are eventually constant in space on each compact fluid ball there. Diagonal extraction gives a limiting one set $O$ of positive area, since the zero set and the true limit wall have area zero. At every regular limiting zero interface separating different indicators, the approximating interface is the unique nearby implicit zero graph of the first real quadrature. The different indicators on its two sides force that whole graph into $\partial O_n\cap E_n$. Each measured field therefore vanishes on the graph. Complex interior convergence gives holomorphic graphs with fixed parameter radius and speed bounded below, by the simple-root contour formula. In part 2 the two actual directions can have the same limit. Only the first field was used to obtain these graphs.
4. Equation (6) implies $\partial_\nu g=0$ on each regular limiting interface, now with $g$ the limit Green function. Integration by parts gives $\int_O\nabla g\cdot\nabla\varphi=0$ for smooth tests supported compactly in $E$. Locally finitely many critical zeros can be cut out with error tending to zero since $\nabla g$ is locally bounded. Test with $(g-\delta)^+$ times a smooth cutoff equal to one near the bounded set $O$, then let $\delta\downarrow0$. We obtain $\int_O|\nabla g|^2=0$, impossible for a harmonic function with logarithmic growth in the connected exterior.

This proves both conclusions.

**What worked.** The larger height has a bounded angular branch when the two heights differ substantially. At comparable heights a positive real product of the translated coordinates gives a small scattered field, which confines the sum of their arguments. The function in (5) turns these estimates into a uniform integrability bound with no loss as directions coalesce.

**Where this stops.** The threshold is existential and depends on the true compact family and the frequency band. The proof supplies no general exclusion when a substantial part of the wall is analytic. For one wave it uses the length of the closure even for smooth walls.

[Checks](check_larger_height.py) test the matching derivatives in (5), the gradient comparison, the cutoff estimate and the translated product bound.

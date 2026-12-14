# Two prescribed waves for every regular polynomial lemniscate

**Theorem.** Let $P$ be any nonconstant complex polynomial and suppose

$$
                 P'(z)\ne0 \quad\text{when } |P(z)|=1 .
$$

Set $D=\{z\in\mathbb C: |P(z)|\le1\}$. Fix any $k>0$ and any two nonparallel incident directions $d_1,d_2\in S^1$. If a bounded planar sound-soft obstacle $D'$ with $C^2$ boundary and connected exterior satisfies

$$
 u^\infty_D(\hat x,d_i)=u^\infty_{D'}(\hat x,d_i)
        \quad\text{for all }\hat x\in S^1,\quad i=1,2,
$$

then $D'=D$. There are no restrictions on the degree, multiplicities of roots, number of components, convexity or size. In particular the competitor need not itself have any polynomial description. We take obstacles to be closed solids.

The boundary of $D$ consists of finitely many regular analytic Jordan curves by compactness and the regular value condition. There are no bounded complementary components by the maximum modulus principle. Each solid component contains a zero of $P$ by the minimum modulus principle.

**Corollary.** Among arbitrary planar $C^2$ obstacles with connected exterior, the ones identified against all competitors by **every** pair of prescribed nonparallel waves at **every** positive frequency include a dense class of analytic obstacles. Here density is in $C^2$ boundary parametrizations with the same number of components.

The proof extends the [Cassini calculation](cassini-ovals-two-prescribed-waves.md) to arbitrary degree. There can be many choices at a reflection and no integer counting turns need identify the path. We use only an estimate of the leading coefficient on each end. The decisive extra step is Jensen's inequality applied to the single holomorphic function in (15).

## 1. The surface of ordered roots and continuation of the data

Write $n=\deg P$, $P^*(w)=\overline{P(\bar w)}$. If $P$ has only one distinct root, the solid is a disk, already covered by [the disk proof](../scratchpad/soft-disk-angular-fibers.md). Assume at least two distinct roots.

Use independent coordinates $z=x_1+i x_2$, $w=x_1-i x_2$. Continue the two total fields and their physical conjugates as holomorphic functions. Their equations and incident terms are

$$
        U_{zw}=-pU,\qquad e^{\alpha z+\beta w},\qquad
        p=k^2/4,\quad
        (\alpha,\beta)=\pm(ik\bar d/2,ik d/2)
 \tag{1}
$$

for the two directions written as complex unit numbers. Both signs come from the original measurements. We use a real physical basepoint $b$ of sufficiently large modulus.

Over the parameter sphere with coordinate $\tau$ take **all orderings** of the two sets of roots

$$
                P(z_i)=\tau,\qquad P^*(w_i)=1/\tau,
                         \qquad 1\le i\le n .
 \tag{2}
$$

Over ordinary values these tuples form a finite covering. Fill the branch points by normalization, allowing a finite disjoint union of compact Riemann surfaces. Equivalently one can use the finite covering off the branch values, close each cyclic punctured-disk cover by its power coordinate and extend the roots meromorphically, using their polynomial bounds. Remove only the points over $0,\infty$ after filling, and denote the resulting union by $X$. All coordinate functions are holomorphic there. We allow independent points $x,y$ on the relevant components, taking the actual physical arguments to be $z=z_1(x),w=w_1(y)$. Choose $x_0$ with $z_1(x_0)=b$ over an ordinary value. Use $y_0=\iota(x_0)$ where the involution $\iota$ exchanges and conjugates the ordered root sets, taking $\tau$ to $1/\bar\tau$. On a real path take $y=\iota(x)$.

Each connected component of the filled surface maps onto the sphere. The punctured components have disk universal covers. To see the only possible issue, a sphere with only two punctures would require a covering totally ramified above both $0,\infty$, hence unbranched elsewhere by Riemann–Hurwitz. But $P$ has a finite critical value different from zero. Indeed the zeros of $P'$ at roots of $P$ account for $n$ minus the number of distinct roots, strictly less than $n-1$. The ordering cover is ramified over a nonzero critical value on every component, since a loop there moves at least two entries of every ordering. The remaining topological types here are hyperbolic by uniformization. On each component the inverse image of $|\tau|=1$ is a finite union of disjoint regular compact curves, called seams. No branch values occur on them.

For a single field let $F(z)=U(z,b)$ and $G(w)=U(b,w)$. In terms of paths from the basepoints and the kernel $J(u,v)=\sum_{j\ge0}(-p u v)^j/(j!)^2$,

$$
 \begin{aligned}
 U(z,w)={}&F(z)+G(w)-U(b,b)J(z-b,w-b)\\
 &+\int_b^z J_u(z-s,w-b)F(s)\,ds
   +\int_b^w J_v(z-b,w-s)G(s)\,ds .
 \end{aligned}
 \tag{3}
$$

The formula follows by differentiation with the two traces as data. Pull back all differentials by the coordinate functions, so no derivative of an inverse is required at their critical points. We use $|J|\le e^{2\sqrt{p|uv|}}$ and the same bound times $p|v|,p|u|$ for $|J_u|,|J_v|$.

**Reduction of a path.** Both traces continue on their respective universal covers. For a path of $x$ start on $|\tau|>1$, where $z_1$ is in the physical exterior. Continue $F$ by the exterior Green formula, including a collar through the first seam by analytic Dirichlet regularity. At its first crossing take the opposite path to have been $\iota(x)$ up to that point. At the crossing the two ordered tuples $x$ and $\iota(x)$ differ by permutations within the two lists, since the root sets agree as sets there. Use these same fixed permutations on the entire remaining $x$ path to obtain the suffix of the opposite path. This joins continuously on the ordered surface, and remains on the component of $y_0$. In particular the actual opposite coordinate is the root $w_j$ that agreed with $\bar z_1$ at the crossing. As a function of the first path parameter the actual pair now satisfies $P(z_1)P^*(w_j)=1$.

At the first crossing the Dirichlet condition gives zero on the holomorphic germ of this relation by regularity and the identity theorem. Continue the zero identity to determine $F$ by (3) with left side zero. The opposite path has one fewer crossing. Its first contact turns back on the exterior side and needs no new crossing. Given the opposite trace, (3) is a Volterra equation of the second kind for the missing trace, with leading coefficient one. The ordered-integral factorial bound on compact segments and solution on a short final chart give holomorphic germs. This construction also works starting with $G$, interchanging the coordinates. It proves continuation by induction, since changes of the root ordering are holomorphic on the normalized surfaces and (3) is regular on compact portions even at critical points. One can subdivide a general compact path into charts on the open sides and across the seams and use piecewise transverse representatives there. The construction continues to both sides in a seam chart, so local deformations give the same germs. Formula (3) now defines the continuation on the product of covers.

Only the branch agreeing with the physical conjugate was used at a crossing. There is no imposed zero condition on a different ordering on the initial sheet.

## 2. Estimates at the punctures

Choose the access paths to the two points with compact prefixes of total length $\ell$ and total number of seam crossings $N$, followed if necessary by a ray on each end. Use any smooth invariant metric on the compact parts, averaging over the finite permutations and $\iota$. Write

$$
                           M=2+\ell+N .
$$

The ray variable $T=t e^{i\theta}$ will be the actual large coordinate at the last stage of the path reduction, where the trace is known by the physical exterior representation. Near $\tau=\infty$ all $z_i$ are large and all $w_i$ bounded, while near $\tau=0$ the roles reverse. Thus after peeling all crossings the original exterior trace is necessarily in a large variable. A terminal ray in one large coordinate can be changed to a ray in the required large coordinate with a uniformly bounded adjustment on the compact cutoff circle. Indeed at each puncture the reciprocal of each large variable vanishes to the same positive order, and their ratios tend to nonzero constants. Use local power coordinates on a small chart. The image of an outgoing ray in the first coordinate in the second is asymptotic to a rotated ray with bounded angular variation, so adjust at the cutoff and straighten in the punctured chart, retaining the selected lift. These changes cost at most a fixed increase in $\ell$.

The successive terminal coordinates in the reductions alternate between the following two types, viewed on a fixed bounded angular continuation from this ray:

$$
 \begin{array}{ll}
 X(T)=\omega T+b_X+O(T^{-1}),&
            X'(T)=\omega+O(T^{-2}),\qquad |\omega|=1,\\
 Y(T)=b_Y+O(|T|^{-\nu}),&
            Y'(T)=O(|T|^{-1-\nu}),\qquad \nu\ge1 .
 \end{array}
 \tag{4}
$$

For the first line the large roots solve the same polynomial equation as $T$. Dividing by the leading power and using the simple roots of unity gives a Laurent expansion by the implicit function theorem. For the other line, the opposite polynomial equals the reciprocal of the large one. Near a root of multiplicity $m$ it has a local power coordinate of order $m$, giving $\nu=n/m$. All constants are uniform over the finitely many choices. The coordinate functions need not be single valued around a puncture. We use the expansions on lifted angular intervals.

Let $A,B$ be the incident coefficients of the chosen field in the order of the starting large coordinate and its opposite, so $(A,B)$ is $(\alpha,\beta)$ or $(\beta,\alpha)$ in (1). These depend on whether the end is over infinity or zero. Denote by $f$ the requested trace as a function of $T$ after all transfers. For $0<\epsilon<k/2$ it satisfies

$$
  |f(T)|\le \exp\{C_\epsilon M^{C_\epsilon}
                          +\max(\epsilon,\Re(Ae^{i\theta}))t\}.
 \tag{5}
$$

Given $\delta>0$, on a sector of growth $\Re(A T)\ge\delta t$ there is a nonzero constant $a_0$ depending on the path, the end and the signed illumination, constant as the endpoint varies in that sector on the same determination, such that

$$
 \begin{aligned}
   f(T)&=a_0 e^{A T}\big(1+O_\delta(M^2/t)\big)
                       &&(t\ge C_\delta M^{C_\delta}),\\
           |\log|a_0||&\le C(1+N).
 \end{aligned}
 \tag{6}
$$

We include a proof to address arbitrary changes of roots.

### Compact histories and ray operators

On compact prefixes all traces at all intermediate steps are bounded by $\exp(C M^C)$. The original Green representation uses contours slightly inside the analytic boundary components. Only logarithms of the characteristic differences have winding changes, by the [Hankel series](https://dlmf.nist.gov/10.8). The native physical prefix stays a fixed distance from those contours, and the winding counts are bounded by $C(1+\ell)$. On the ray the native scattered trace costs at most $C(1+\ell)e^{C\sqrt t}$. All intermediate prefix lengths are $O(1+\ell)$ since permutation and conjugation preserve the chosen metric. The kernels on them are bounded. Each Volterra step costs at most $C(1+\ell)e^{C(1+\ell)}$ by Gronwall. This proves the compact bound through all steps.

Read the reductions in reverse, beginning with the known trace. For neighbors $x(t),y(t)$ from (4), where the angle is fixed and derivatives in the next formula are in radius, use

$$
 \begin{aligned}
        L_{xy} f_x+L_{yx} f_y&=H(t),\\
 L_{xy} f(t)&=f(t)+\int_{t_0}^t
   J_u(x(t)-x(s),y(t)-b)x'(s)f(s)\,ds .
 \end{aligned}
 \tag{7}
$$

These are (3) on the continued zero pairs of Section 1. Symmetry of the kernel permits either order. The base and the compact histories in $H$ cost at most $e^{C M^C+C\sqrt t}$ since one coordinate is bounded. Each occurrence can have its own trace history.

Both operators and inverses are uniformly bounded in the norms $\sup e^{-\gamma t}|f(t)|$ on ray intervals starting at sufficiently large $t_0$, uniformly for $\epsilon\le\gamma\le k/2$. If $x$ is bounded the kernel is at most

$$
              C t s^{-2}\exp(C\sqrt{(t-s)/s}),
$$

so its integral against $e^{-\gamma(t-s)}$ costs $O_\epsilon(1/t)$ by splitting at $t/2$. If $x$ is large, replace $x(t)-x(s)$ by $\omega e^{i\theta}(t-s)$, $x'(s)$ by $\omega e^{i\theta}$ and $y(t)$ by $b_Y$. On $s\ge t/2$ the error kernel is bounded by $C t^{-1}(1+t-s)^C e^{C\sqrt{t-s}}$ by (4) and the kernel series, using $O((t-s)/t^2)$ for the error in the first difference. On $s<t/2$ use the exponential weight against $C(1+t)^C e^{C\sqrt t}$. The replaced operator is exactly

$$
            \exp(-p\omega e^{i\theta}(b_Y-b)\mathcal I),
                  \qquad \mathcal I f(t)=\int_{t_0}^t f(s)\,ds
$$

by the series. Its inverse changes the sign in the exponent. The two weighted bounds follow by perturbation. The same proof works for every larger lower limit. Applying these bounds in (7) at most $N$ times proves (5).

### Relative errors on a growing sector

On the constant amplitude exponential $e^{A T}$ the large-coordinate convolution has multiplier

$$
       1+\int_0^\infty \omega e^{i\theta}
           J_u(\omega e^{i\theta} v,b_Y-b)e^{-A e^{i\theta}v}\,dv
                              =e^{B\omega(b_Y-b)}
 \tag{8}
$$

by $AB=-p$. For the bounded coordinate take the multiplier one. Start with amplitude $e^{B b}$ and transfer by the negative ratio of the input multiplier to the output multiplier at each step. This defines $a_0$ in (6). These nonzero ratios and their inverses have a uniform bound. Just multiplying a relative error bound by that uniform bound at each step could cost an exponential in $N$, which we must avoid.

We use the local argument of [the Cassini proof, Section 3](cassini-ovals-two-prescribed-waves.md) with the replacement errors just estimated. At a point of modulus $t$ take a complex disk of radius $\kappa t$ so small that the growth margin on the disk is at least $\delta/2$ times the modulus. Decrease the radius by $4h$ per step with $h=\kappa t/(8(1+N))$. All the intermediate functions are holomorphic there on the chosen lifts. On every ray through this disk (5) applies to each history, since rotating at the cutoff adds only bounded length to each compact path, and the permutation choices stay fixed. After dividing by the proposed amplitude and $e^{A T}$ all earlier ray values are bounded by $e^{C M^C}$ there, taking $\epsilon<\delta/8$.

Suppose the normalized input has supremum at most $K\ge1$ on the current disk. At an endpoint $T'$ in the smaller disk put $t'=|T'|$. On the last interval $[t'-h,t']$ the normalized input differs from its endpoint value by at most $C K(t'-s)/h$ by Cauchy's estimate. Test the normalized output equation on the constant equal to this endpoint value. The residual at radius $v$ in that interval is at most

$$
        C_\delta K\{(1+t'-v)/h+1/t\}
                      +e^{C M^C-\delta(v-(t'-h))/4}.
 \tag{9}
$$

Indeed after division by the exponential the kernels have the additional weight $e^{-\mu(v-s)}$ with $\Re\mu\ge\delta/2$. The first term uses the variation just estimated, the two $O_\delta(1/t)$ replacement bounds on the last interval, and the exact cancellation of the proposed constants by (8). The second includes earlier trace values, the missing convolution tail and $H$. For $s\le v/2$ the polynomial factors and $e^{C\sqrt v}$ in the kernels are absorbed by exponential decay. For $s\ge v/2$ the normalized kernels are bounded by $C_\delta e^{-\delta(v-s)/3}$. The normalization of $H$ costs at most $e^{C M^C+C\sqrt v-\delta v/2}$.

Apply the inverse on the last interval in the norm $\sup e^{-\delta(t'-v)/8}|\cdot|$ of normalized functions. This is the previous weighted estimate with rate $\Re\mu-\delta/8$ before normalization. At the endpoint the output differs from the normalized input by at most

$$
                 C_\delta K/h+e^{C M^C-\delta h/8}.
$$

Taking $t\ge C_\delta M^{C_\delta}$ with sufficiently large constants makes the last term at most $1/h$. The starting normalized error on the initial disk is exponentially small by the native scattered bound. The normalized suprema therefore stay bounded by a constant times $(1+C_\delta/h)^N$, and summing the differences proves (6). This argument allows repeated roots at a finite end, since the weakest derivative bound it used there is $O(t^{-2})$.

## 3. A pointwise estimate on a joint zero curve

On a continued joint complex zero curve consider a point with the above paths. Put $z=z_1(x)$, $w=w_1(y)$ and

$$
     U_0=P(z),\qquad V_0=P^*(w),\qquad
     H=\log^+|1/U_0|+\log^+|1/V_0|.
$$

The two functions $U_0,V_0$ are finite and nonzero on this product of surfaces. We claim on the curve

$$
          \log\left|1-\frac1{U_0 V_0}\right|
                         \le C\log M-\frac{H}{2n}.
 \tag{10}
$$

The inequality at an exact zero of the expression uses $\log 0=-\infty$.

Use $R$ for the maximum of the two large-coordinate moduli, with a fixed bounded size off the end charts. On a given end the actual coordinate is either large, with logarithm of its polynomial modulus $n\log t+O(1)$, or bounded, with logarithm $-n\log t+O(1)$, by (2). If neither actual coordinate is at a bounded side of an end, (10) follows since $H$ is bounded. If $R\le C_0 M^{C_0}$, then $H\le C\log M$ and the crude upper bound $\log 2+H$ suffices. We can therefore assume an actual coordinate is on a bounded side and $R>C_0 M^{C_0}$, where the constants in this threshold may be increased finitely often. Label the bounded side first by exchanging variables if necessary. The large variables at the starts of the two transfers are called $T,S$ and the coefficients for the same signed field in their respective starting orders are $A,B$ and $A',B'$.

View (3) as the sum of the two traces each with its terminal integral, plus compact histories and the base term. The compact terms cost $e^{C M^C+C\sqrt R}$ since at least one actual coordinate is bounded. A contribution in the first variable has the crude upper bound

$$
         \exp\{C_\epsilon M^{C_\epsilon}+C\sqrt R+
                         \max(\epsilon R,\Re(A T))\}
 \tag{11}
$$

by (5) and the kernel estimates, with the corresponding bound for the other. Use just the compact bound if no terminal ray is present. At a bounded endpoint with $\Re(A T)\ge\delta R$, the contribution instead has leading value $a_0 e^{A T}$ with relative error $O_\delta(M^2/R)$. Indeed on the first half of the ray (11) with the growth rate halved is negligible. On the second half (6) is uniform and the terminal integral relative to the trace has bound

$$
 C\int_{t/2}^t R s^{-2}
       \exp\{C\sqrt{R(1/s-1/t)}-\delta(t-s)\}\,ds
                              =O_\delta(1/R)
$$

since $t=|T|$ is comparable to $R$. At a large endpoint with such a growing rate, use the multiplier (8), with $b_Y$ replaced by the actual bounded opposite endpoint. This follows by the same first-half estimate and the convolution calculation on the second half. The new multiplier is bounded above and below in modulus. Once the opposite unfolded radius is comparable to $R$ we may use its limiting finite root in the multiplier, with relative error $O(1/R)$ by (4).

Select among the four signed fields one maximizing the larger of $\Re(A T),\Re(A'S)$. This maximum is at least $\delta_* R$ for a fixed $\delta_*>0$ by linear independence of the two real forms in either starting order. Choose $\epsilon$ small compared with $\delta_*$. Both rates must then be at least $\delta_*R/2$ **for this same field**, by the lower estimate for the larger and the upper bound (11) for the smaller. The lower estimate only loses $e^{C(1+N)}$ as a factor by (6). The threshold on $R$ makes the error terms negligible. This argument also rules out a compact opposite endpoint. Both moduli are now comparable to $R$. Write the leading equation as

$$
                     a_1 e^{A T}+a_2 e^{A'S}=0
 \tag{12}
$$

up to relative errors $O(M^2/R)$ in its two terms and an exponentially smaller history error. Here $|\log|a_i||\le C(1+N)$.

To compare the second direction one needs a sector, not just this single point. At the point $(T_*,S_*)$ choose the constant $C_1$ so that

$$
       a_2 e^{A'C_1}=-a_1,\qquad
        S_*=(A/A')T_*+C_1+O(M^2/R).
 \tag{13}
$$

We have $|C_1|\le C R$ and $|\Re(A'C_1)|\le C(1+N)$. Follow $T=T_*+v/A$, $v\ge0$, and an open sector of sufficiently small aperture around this ray, starting slightly behind $T_*$. In a small fixed tube about $S=(A/A')T+C_1$ both real growth rates are bounded below by a positive multiple of $R+v$ and the moduli are at most $C(R+v)$. Rotate the terminal rays at the cutoff through bounded angles. The same branches, permutations and multipliers are used and the compact lengths change by bounded amounts. Thus the relative estimates for (12) are uniform on the tube, with $R$ replaced by $R+v$. Divide by $a_1 e^{A T}$. On a sufficiently small fixed circle in $S$ about the affine solution the model $1-e^{A'(S-(A/A')T-C_1)}$ has modulus uniformly separated from zero. Rouché's theorem gives exactly one simple root inside for the full field. This graph passes through the chosen point by (13). Since the scalar graph is smooth and contains the joint curve germ, all the other identities continue on it. On the sector at infinity with the paths fixed the graph satisfies

$$
                       S=(A/A')T+C_1+O(1/|T|).
$$

For the other direction the two starting coefficients must have the same ratio. Otherwise some ray of the sector gives unequal real growth rates for that field. Choose the common sign so that the larger is positive. Then (11) with sufficiently small $\epsilon$ and the leading estimate for the growing term preclude equality. Opposite starting orders would give ratios $d/\bar d$ or $\bar d/d$ for each direction, and these cannot agree for the two nonparallel directions. Thus the orders agree and $A=A'$ for each field.

It follows that **one actual coordinate is bounded and the other large**. Indeed a bounded first coordinate $z$ starts in the large $w$ variable by (2), so the second coordinate $w$ must now also start in the large $w$ variable and is itself large. In this case, on a smaller sector with a growing sign for each direction, the two leading equalities give $a_2 e^{A C_1}=-a_1$ with the appropriate coefficients for each field. Therefore $|\Re(A C_1)|\le C(1+N)$ for two independent real forms, so $|C_1|\le C(1+N)$. At the **original point** (13) now implies $|S_*-T_*|\le C M$. This is where the use of both directions removes the unbounded imaginary period in a single exponential equality.

Every large $w$ root belonging to the first path satisfies $P^*(T_*)=1/P(z)$, and every large $w$ root belonging to the second satisfies $P^*(S_*)=P^*(w)$. These identities are independent of the sequence of permutations. Consequently

$$
     \left|1-\frac1{U_0 V_0}\right|
        =\left|1-\frac{P^*(T_*)}{P^*(S_*)}\right|
                     \le C M/R .
 \tag{14}
$$

For the exchanged order use $P$ instead of $P^*$. As there is just one bounded endpoint, $H=n\log R+O(1)$, proving (10). This estimate does not assert that a particular sequence of root changes is forced.

## 4. The logarithmic mean contradiction

Suppose both physical fields vanish on a regular real analytic arc off the original boundary on a reached real determination. We may restrict away from the finite branch and puncture images of the two projections. Complexify the arc and take the irreducible component of the joint zero set on the product of universal covers through an ordinary point. Normalize and take the universal cover of the normalization. This is a disk since each projected coordinate maps nonconstantly to a disk. Write $v_1,v_2$ for these lifted disk coordinates with origins at their reference basepoints, $d_1^*,d_2^*$ for their hyperbolic distances to those origins, and $D_*=d_1^*+d_2^*$. The function

$$
                 \Psi=1-\frac1{P(z_1(x))P^*(w_1(y))}
 \tag{15}
$$

is holomorphic on the parameter disk. It is nonzero at a point of the initial arc by hypothesis. Move this point to the disk origin. Let $\langle\cdot\rangle$ denote means on concentric circles there.

We use the following bounds.

$$
 \langle D_*\rangle\longrightarrow\infty,\qquad
 \langle D_*\rangle\le C+C\langle H\rangle,
 \qquad
 \log M\le C+C\log(2+D_*)+P_0
 \tag{16}
$$

for some positive harmonic function $P_0$ on the parameter disk and appropriate choices of paths at every point. We include the metric details used in [the two-disk proof](two-disks-against-arbitrary-competitors.md), Section 1, to explain why these estimates do not depend on the degree.

First, almost every radius has disk projection limits by bounded holomorphy. They cannot both be interior. Otherwise the path converges in the product of covers, hence in the normalization by local properness, finite fibers and connectedness of the cluster set of the tail. An evenly covered chart then forces convergence inside the parameter disk. Fatou's inequality proves divergence of the distance means.

Next use the complete hyperbolic metric of curvature $-1$ on the finitely punctured compact surface of each projection. Near a puncture it has coordinate expression $|dq|/(|q|\log(1/|q|))$. Indeed peripheral circles have lengths tending to zero by Schwarz–Pick on a punctured disk. The nontrivial peripheral deck transformation is parabolic. Its cyclic cover is the standard punctured disk, and the lifted coordinate near the puncture has a simple zero by winding number one. Choose a puncture over $\tau=0$ for the first projection, and one over $\tau=\infty$ for the second. On each surface construct a function with hyperbolic Laplacian one, bounded above off the selected end and at most $C+C\log(1/|q|)$ on it. Use $-\log\log(1/|q|)$ at every end, adding $(\operatorname{area}/2\pi)\log(1/|q|)$ at the selected end only. Cut off smoothly and solve the remaining Poisson equation on the filled surface after conversion to a smooth metric. The right side has integral zero by the flux at the selected puncture. The resulting upper bounds are at most $C+C H$ in sum, since the corresponding polynomial values vanish at the selected ends. In the unit disk cover the difference from $\log(1/(1-|v_i|^2))$ is harmonic, and this latter function differs from hyperbolic distance by a bounded amount. Pull back and take means, proving the second bound.

Finally, choose paths by projecting radial geodesics in the two covers. Use disjoint compact collars of the seams. Each full passage costs a fixed positive length. Excursions returning to the same side may be replaced on that side and full traversals by one crossing with the same lifted angular endpoints, costing in total $O(1+D_*)$ on compact parts. Project cusp excursions radially to fixed cutoff circles, restoring a single final ray if needed. This costs at most $C$ times the exponential of maximum hyperbolic penetration per unit length by the cusp metric. For a pole coordinate of order greater than one, work in its local reciprocal power chart and count angles with that fixed multiplicity.

For completeness the penetration on a segment to a point of disk distance $d$ is bounded by $C+C\log(2+d)$ plus a positive harmonic function. Shrink the cusp collars so their lifts are disjoint horoballs away from the basepoint. At most $Ce^m$ start at distances in $[m,m+1)$, by packing fixed hyperbolic balls just inside their nearest points. Each subtends angular measure at most $Ce^{-m-s}$ for penetration $s$, since the deeper horoball is a tangent disk at distance at least $m+s$. The supremum over the ray of the positive excess of each penetration over $3\log(2+m)$ thus has integrable boundary values by summing these bounds. Its Poisson integral controls the excess on the segment up to fixed factors and an additive constant. Indeed an interval of directions of width comparable to $1-|v|$ about the direction of $v$ has harmonic measure bounded below at $v$, and rays there stay within bounded hyperbolic distance of that segment up to $|v|$. Pull the two harmonic bounds back to the parameter disk. This gives the last assertion of (16).

By (10), (16) and concavity of the logarithm,

$$
 \log|\Psi(0)|\le\langle\log|\Psi|\rangle
 \le C+C\log(2+\langle D_*\rangle)-\frac1{2n}\langle H\rangle
                           \longrightarrow-\infty .
$$

The first inequality is Jensen's inequality. The contradiction proves that every such real common zero arc is on the original level. Neither a finite number of analytic determinations nor a meromorphic extension of the competing wall was assumed.

## 5. Comparison with an unrestricted obstacle

By Rellich uniqueness the total fields agree in the unbounded common exterior. If the competitor has a point outside $D$, choose an interior such point and follow a path to infinity in the exterior of $D$. Its last exit from $D'$ exposes a wall patch free of $D$ adjacent to the common exterior, since the local fluid side is connected. The true fields vanish there. A regular analytic subarc can be chosen by the planar nodal structure of a nontrivial real quadrature. Indeed singular zeros are locally isolated by the leading homogeneous harmonic polynomial. Avoid the finitely many branch and puncture images and continue from the physical exterior, where coordinate paths avoiding these values lift to $X$. This contradicts Section 4. Hence $D'\subseteq D$.

If the boundaries touch, the true field extends analytically across the original wall and equals the competing field on its local exterior side by continuation. Thus the local competitor wall is a common zero arc up to isolated points and must be on the original level by Section 4 and continuity. Contact is open and closed on each original boundary component. Connectedness of the competitor exterior implies inclusion of the whole corresponding solid.

Suppose some original boundary component is missed. There is a free collar of that component. If any competitor material occupies the corresponding interior, reach an interior point of that material from the collar along a path in this original component, avoiding the finite set of branch values and puncture images. Reach the collar from the common exterior. Lift the path under $z_1$ from the base and take the exchanged conjugate path for the second variable. Such lifting is possible since $z_1$ is a nonconstant meromorphic function on the filled compact component. At first contact with $D'$ the chosen chart is regular. Agreement by analytic continuation on the local free side gives a physical zero arc off the original level, impossible.

If that entire component is omitted, choose a zero of $P$ in it. Near the zero there is an end chart of $X$ in which $z_1$ approaches that zero and an opposite root tends to infinity. The competitor field is regular at the zero. Approach on a physical path from the exterior crossing the original boundary just once, followed by a terminal ray in the starting large coordinate of Section 2. One may first choose the path to a small punctured neighborhood avoiding the finite exceptional values and then continue to the puncture on the reached lift. The root chosen at the crossing fixes which large coordinate to use there. Both actual coordinate paths have equal finite length by (4). The field of the competitor and its first derivatives stay bounded, so the same holds for the continued physical field and its two complex partials. Differentiating (3) along these bounded paths now bounds $|F'|+|G'|$ by a constant times one plus the sum of the two trace moduli and their arc-length integrals. The kernels and their derivatives are bounded and the endpoint terms are multiples of current traces. Integrating and applying Gronwall bounds both traces up to the zero. But a choice of signed field has a positive rate on the terminal ray by nonparallelism, and (6) forces exponential growth. This excludes a missing component and proves the theorem.

## 6. Approximation of general smooth obstacles

Here is a proof of the density corollary. Approximate regular periodic $C^2$ boundary parametrizations by trigonometric polynomials in $C^2$, for example by convolution with Fejér kernels applied also to their derivatives. Sufficiently close approximations stay embedded, disjoint and on the same isotopy type by the tubular neighborhoods. It suffices to approximate the resulting finite union $K$ with real analytic walls and connected exterior.

Let $g$ be the exterior Dirichlet Green function with pole at infinity, equal to $\log|z|+O(1)$ there and zero on the boundary. It can be constructed by inversion in a material point and the bounded-domain Green function. The exterior normal derivative from the solid into the fluid is strictly positive by Hopf's lemma. The analytic walls give a smooth collar extension by harmonic reflection. Thus sufficiently small positive levels of $g$ are regular and converge to the original curves in $C^2$, for example by the flow of $\nabla g/|\nabla g|^2$. Outside the collars $g$ stays away from zero by positivity and growth at infinity.

For some constant $b_0$ there is a positive measure of mass one $\mu$ on the walls such that

$$
             g(z)=b_0+\int_{\partial K}\log|z-y|\,d\mu(y)
                        \qquad(z\notin K).
$$

Indeed extend $g$ by zero on $K$. Its distributional Laplacian is the inward-to-fluid normal derivative times arc length, with total mass $2\pi$ by the flux at infinity. Divide this measure by $2\pi$ to obtain $\mu$ and subtract the logarithmic potential. The remainder is harmonic on the plane and bounded at infinity, hence constant.

Fix a small level $\eta>0$. Approximate $\mu$ by equal-weight point masses at $y_1,\ldots,y_m$ on the walls, allowing repetitions. For this, partition the walls into short pieces, approximate their masses by nonnegative multiples of $1/m$ summing to one, and choose the corresponding number of points on each piece. On $g\ge\eta/2$ the functions

$$
 g_m(z)=b_0+\frac1m\sum_{j=1}^m\log|z-y_j|
$$

can be made uniformly close to $g$ with their first two derivatives. The kernels and their derivatives are uniformly continuous in the source point on the separated region, using $\log|z-y|-\log|z|$ for the values at large $|z|$ since total masses agree. Set

$$
              P_m(z)=e^{m(b_0-\eta)}\prod_{j=1}^m(z-y_j).
$$

On $g=\eta/2$ we have $|P_m|<1$ for close enough approximation. The maximum modulus principle gives the same strict bound throughout the enclosed solids. For $g\ge2\eta$ we have $|P_m|>1$. In the intervening collars $g_m=\eta$ is a regular level arbitrarily close in $C^2$ to $g=\eta$, by the implicit function theorem in the flow coordinates and the derivative bounds. In particular there is exactly one graph per collar and no other boundary. Thus $|P_m|\le1$ gives the asserted approximation after first choosing $\eta$ and then $m$. The positive measure used here is just the boundary flux divided by $2\pi$. No random choice of points or directions is involved.

**Checks and limits.** The [algebra and numerical checks](check_polynomial_lemniscates.py) test root choices, opposite-plane products, the large-coordinate multipliers and one disconnected example. They are independent of the analytic proof. Density alone gives no conclusion at a prescribed limiting obstacle. This theorem also requires nonparallel directions. The signed growth comparison in Section 3 uses both real linear forms, which coincide up to sign at opposite incidence.

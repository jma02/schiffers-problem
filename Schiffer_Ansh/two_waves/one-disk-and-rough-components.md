# A disk together with arbitrarily many components having no analytic boundary arc

**Theorem.** In the plane let one sound-soft scatterer be a disk together with a nonempty finite collection of other components. Assume the closures are disjoint, the exterior is connected and the boundaries are of class $C^2$. Suppose **each of the other components** has no nonempty real analytic open boundary arc. For every $k>0$ and every prescribed incident plane wave, equality of the entire complex far-field pattern with that of any admissible sound-soft scatterer implies equality of the obstacles. The competitor needs only the usual $C^2$ boundary and connected exterior.

Thus either wave in the two prescribed measurements suffices here. The [earlier argument for boundaries without analytic arcs](../scratchpad2/green-heights-and-arbitrary-planar-walls.md) leaves the disk untreated, since a continued zero can end on a circular arc. The idea is to continue *through* the circle and to use a harmonic function with zero normal derivative on the circle. We have to control the changes in the field after repeated continuations and to deal with endpoints on the reflected boundaries. The [disk alone](../scratchpad/soft-disk-angular-fibers.md) is a separate case.

## 1. Continuing through the circle

Translate and rescale so the disk is the unit disk. This changes the wavenumber and an irrelevant constant phase. Use closed solids and denote the other components collectively by $K$. Put

$$
 I(z)=1/\bar z,\qquad
 X=\mathbb C^*\setminus(K\cup IK),\qquad X^*=\{\bar z:z\in X\}.
$$

In particular $1/z\in X^*$ for $z\in X$. Use independent complex variables $z=x_1+i x_2$, $w=x_1-i x_2$. Let $U$ be the column of real and imaginary parts of the total field, complexified at $(1,1)$. The Dirichlet condition on the analytic circle gives an analytic collar there and around the entire circle. With $a=k/2$, $p=a^2$, we have

$$
 U_{zw}=-pU,\qquad U(t,1/t)=0.
 \tag{1}
$$

For the two combinations $U_1\pm iU_2$ the incident terms are $\exp(\pm(\alpha z+\beta w))$, with $\alpha=ia\bar d$, $\beta=ia d$ and the direction $d$ written as a unit complex number.

We use the following two formulas with $J(u,v)=\sum_{j\ge0}(-puv)^j/(j!)^2$, $A(z)=U(z,1)$, $B(w)=U(1,w)$ and $Q(t)=U_z(t,1/t)$.

$$
 U(z,w)=\int_{1/w}^{z} Q(s)J(z-s,w-1/s)\,ds .
 \tag{2}
$$

$$
 \begin{aligned}
 U(z,w)={}&A(z)+B(w)-U(1,1)J(z-1,w-1)\\
 &+\int_1^z J_u(z-s,w-1)A(s)\,ds
 +\int_1^w J_v(z-1,w-s)B(s)\,ds .
 \end{aligned}
 \tag{3}
$$

Both follow by differentiation and local uniqueness. For (2) prescribe the value zero and the derivative $Q$ on the noncharacteristic graph in (1). Formula (3) needs just the mixed equation and works with other anchors and for the scattered field separately. We use $|J|\le e^{2a\sqrt{|uv|}}$ and the same bound multiplied by $p|v|,p|u|$ for $|J_u|,|J_v|$, respectively.

Here and below we call an entire function of one variable small if it is bounded by $C\exp(C\sqrt{1+|z|})$. On the outer side of the circle, including a thinner collar across it, the scattered parts of $A,B$ continue along all paths avoiding the respective physical solids $K,\bar K$. They satisfy the small growth bound at infinity on a fixed determination along rays of bounded argument. An outer loop in one variable adds to $U$ an entire solution of the mixed equation whose two traces are small entire. The change is linear in the ordinary winding numbers.

Indeed use Green representation outside a slightly smaller circle in the analytic collar and the original walls of $K$. The order-zero Hankel kernel is an entire function of $(z-y)(w-\bar y)$ plus an entire coefficient times $\log(z-y)+\log(w-\bar y)$ for a source point $y$. The [Bessel series](https://dlmf.nist.gov/10.8) give the stated bounds, including for differentiated kernels on the smaller circle. Only the logarithms change, with constant periods on each component. On $K$ only the single layer is needed since the total field is zero there (one may apply Green's identity to the incident part inside each component). Up to either physical edge the first derivatives extend continuously on fixed local determinations. The derivative of the logarithm gives a Cauchy integral of a Hölder density, with the coefficient evaluated at the pole modulo a continuous kernel. See the [edge regularity argument](../scratchpad2/finite-wall-free-characteristic.md). The conjugate solution has the same properties.

In (2), knowledge of $A$ along a path implies continuation of $Q$ there. Differentiate with $w=1$ to obtain a Volterra equation of the second kind with leading term $Q(z)$. Equally one may use $B(1/t)$ with leading term $-Q(t)$ after differentiation in $t$. The iterated integrals on a compact path have the factorial bound from ordered path lengths. Keeping each history and solving on a short final disk gives holomorphic germs, with continuous $Q$ up to any of the stated edges. This gives reference continuations on the outer side by $A$ and on the inner side by $B$, including a common collar. In (2) integrate through the basepoint along the chosen paths. The arguments are the same as for [a general parametrized diagonal](../scratchpad2/rational-no-centered-pole.md).

Here are details ensuring continuation along **arbitrary** paths. Use based generators at 1 consisting of the positive unit circle $\delta$, outer loops around the components of $K$ and inner loops around those of $IK$, the latter two with winding zero about 0. Use simple stems and small enclosing loops in the respective sides. The two sides overlap in an annulus. For an inner generator $c$, continue on the diagonal by $c$ in $z$ and the reciprocal loop in $w$. Write $V_c$ for the resulting germ minus $U$. It satisfies (1). Its vertical trace $V_c(1,w)$ is small entire. In fact, the change from the $w$ loop alone is an outer entire change, and the extra contribution on continuing $z$ is, by (2),

$$
 \int_c Q(s)J(1-s,w-1/s)\,ds .
$$

Here the $w$ loop may be performed first since its entire change continues unchanged in $z$. The compact history gives the bound. Starting with this vertical trace, the Volterra argument continues $V_c$ on the cover of $\mathbb C^*$ in $z$, and (3) makes it entire in $w$. The change from the $z$ loop alone is $V_c$ minus the outer entire change. For a paired outer loop exchange the roles, using a small entire horizontal trace. For $\delta$ both individual changes are entire.

Consequently every paired generator changes the diagonal germ by a solution continuable along all further paths away from 0. This includes inverse generators by the same argument. To see sufficiency, subdivide a path into finitely many pieces on the two overlapping sides and insert trips to the basepoint and back within the collar at changes of side. Completed loops on one side are products of its generators, with continuation on that side given by the corresponding outer trace. Induction now continues $Q$ on every path. Formula (2) gives a single-valued solution on the product of the universal covers of $X,X^*$. Every change from a $z$ loop is entire in $w$, and vice versa, so the two changes add. All differences of determinations extend across every finite nonzero edge locally. First derivatives up to fixed edge charts follow from the trace regularity, (2) and (3). No uniform bound in the number of turns has yet been used.

## 2. A bound for all determinations

First consider a solution $V$ of (1) with small entire vertical trace. We work componentwise. Write

$$
 Y(z,u)=V_w(z,u/z)=\sum_{n\ge0}y_n(z)u^n,\qquad
 q_n(z)=n!(-a)^{-n}y_n(z).
$$

The alternating sign in this normalization is important. Since $V(z,1/z)=0$,

$$
 zY_z=-uY_u-p\int_1^u Y(z,v)\,dv,\qquad zq'=Lq,
$$

$$
 (Lq)_n=-nq_n+a q_{n-1}\quad(n\ge1),\qquad
 (Lq)_0=a^2\sum_{j\ge0}\frac{(-a)^j q_j}{(j+1)!}.
 \tag{4}
$$

At $z=1$ the vector lies in every space with norm $\|q\|_b=\|e^{bN}q\|_{\ell^2}$, $b>0$, where $N$ multiplies by $n$. Indeed Cauchy's estimate on circles of radius $n^2$ for the entire derivative gives this conclusion. It also holds locally uniformly along each fixed angular journey in $z$ by (3), since the horizontal history is then compact and the vertical trace small. The vector specifies $V$ uniquely by integrating from $w=1$ on the vertical trace and using (2).

Let $S$ be the forward shift on $\ell^2(\mathbb N_0)$ and put $M=-N+a(S+S^*)$. Then

$$
 L=e^{aS^*} M e^{-aS^*}.
 \tag{5}
$$

Indeed $[S^*,-N]=-S^*$ cancels the upper shift, while $[S^*,S]$ is the projection onto index zero. Successive commutators give exactly the row in (4). The shifts preserve the domain of $N$ and the exponential series converge there in graph norm. Thus one positive turn acts on the initial vector by $T=e^{aS^*}e^{2\pi iM}e^{-aS^*}$, by uniqueness for (4) along angles and self-adjointness of $M$ on that domain.

For every fixed $b>0$ the norms of $T^j$ in $\|\cdot\|_b$ are bounded independently of $j\in\mathbb Z$. To verify the only nontrivial part, truncate $M,N$ to $0,\ldots,m$. Set $R_m(s)=e^{sN_m}e^{sM_m}$. Then

$$
 R_m'=e^{sN_m}(N_m+M_m)e^{-sN_m}R_m.
$$

The coefficient consists of the two truncated shifts times $ae^{\pm s}$. Consequently $R_m(b)$ and its inverse are bounded independently of $m$. Use

$$
 e^{bN_m}e^{itM_m}e^{-bN_m}=R_m(b)e^{itM_m}R_m(b)^{-1}.
$$

For each fixed $t$ the middle evolution converges strongly on finitely supported initial data. Indeed expand about the diagonal evolution by iterated integration. Each order stabilizes on such data and has norm bound $(2a|t|)^j/j!$ at order $j$. Fatou's inequality on the weighted sums and density give the uniform estimate. The two conjugating exponentials in (5) are bounded also in the weighted norm.

Fix $b$ for the moment. In an equivalent Hilbert norm $T$ is unitary. For instance take a subsequential limit of averages of the inner products of $T^j x,T^j y$ over $0\le j<m$, first on a countable dense linear set. The bounds in both directions give equivalence and shifting the averages gives invariance. The spectral theorem supplies $0\le B_0\le1$ self-adjoint in this norm with $e^{2\pi i B_0}=T^{-1}$.

For a based $z$ loop $\gamma$ the entire terms of Section 1 add with the ordinary integer winding counts. The remaining change is a sum of continuations of the $V_c$. Write $c_i$ for the initial vector of $V_c$ for inner generator $i$, using a direct sum for the two components of $U$. If $n$ is the total winding around 0 and $C_\gamma$ the initial vector of this remaining change, then

$$
 T^{-n} C_\gamma=\sum_{\text{inner letters }i^{\pm1}}
                    \pm T^{-n_{\rm before}}c_i .
 \tag{6}
$$

Indeed each contribution is continued by all subsequent letters, acting by $T$ to their total winding. An inverse inner letter contributes the negative vector since its winding about 0 is zero. This order dependence prevents simply summing ordinary winding numbers.

Choose $b_i$ inside the reflected component enclosed by generator $i$, fixing $\log b_i$ along its stem and in its enclosing region. On the logarithm cover put

$$
 \Omega=\sum_i\frac{1}{2\pi i}
 e^{(\log z-\log b_i)B_0}
 \left(\frac1{z-b_i}-\frac1z\right)c_i\,dz .
 \tag{7}
$$

Each noncentral generator has the desired integral by residues, namely $c_i$ for the corresponding inner loop and zero for an outer one. A prefix of winding $l$ multiplies this integral by $T^{-l}$. The $\delta$ letters contribute a sum of norm at most $C|n|$, since a step from $l$ to $l+1$ and its reversal cancel and no other letter changes $l$. Thus

$$
 \|C_\gamma\|_b\le C\left(\left\|\int_\gamma\Omega\right\|_b+|n|\right),
 \qquad \|\Omega/dz\|_b\le C/|z|.
 \tag{8}
$$

For the second estimate the exponential costs at most $C\max(1,|z|)$ by the spectral interval, while the difference of fractions decays quadratically at infinity. All $b_i$ have positive distance from $X$. This is the reason for subtracting $1/z$.

For an open path use a reference path to its endpoint and apply (8) to the given path followed by the reversed reference path. On a bounded annulus the reference paths can be chosen on the corresponding sides with uniformly bounded lengths and arguments, including up to the edges, by compactness and the smooth collars. Towards either end finish radially. Their integrals in (8) cost at most $C(1+|\log|z||)$ on any starting sheet. Ordinary windings of the closed comparison loop are bounded by a constant times one plus the sizes of the continued logarithms of $z$ and of $z-b$ for one interior point $b$ in each omitted solid. The same construction applies in $w$.

We record precisely the strength of this bound along a holomorphic disk in the product of the two covers. There is a positive harmonic function $P$ on the parameter disk, the Poisson integral of an $L^2$ density, such that the total size of the ordinary counts and the vectors in $\|\cdot\|_b$ for both comparison loops is bounded by $C e^P$.

To prove this, every lifted logarithm of $z-b$ has bounded means of its absolute value to power $\eta$, $0<\eta<1$. After a real shift its real part is positive, so apply the mean value property to the real part of its $\eta$-th power. The same works for $\log(1/z-c)$ with $c$ interior to a solid omitted by $1/z$. Choosing $1/c$ in an omitted solid of $X$ and using $1/z-c=-c(z-1/c)/z$ gives the assertion for $u=\log z$ too. In particular the logarithms of one plus the sizes of all these functions have bounded square means.

Let $F$ be the pulled back primitive of (7), with its appropriate initial value. Then $\|F'\|_b\le C|u'|$. Put $s=1+|u|^2+\|F\|_b^2$, $r=1+|u|^2$. Direct differentiation gives

$$
 \Delta(\log(e s))^2
 \le C\,\frac{\log(e s)}s |u'|^2
 \le C\,\frac{\log(e r)}r |u'|^2
 \le C'\Delta(\log(e r))^3 .
 \tag{9}
$$

For the last inequality the Laplacian on the right is
$[12(\log(e r))^2+24|u|^2\log(e r)]|u'|^2/r^2$.
By the disk mean formula with logarithmic kernel, (9) gives bounded square means of $\log(e s)$, since $\log(e r)$ has bounded cubic means. The same applies in the other coordinate. The finitely many nonnegative subharmonic logarithmic bounds have a common harmonic majorant with $L^2$ density by taking weak limits of their summed boundary values on increasing circles and using the submean inequality. This gives $P$ as claimed, with constants absorbed. In particular the contribution from complicated winding histories has no singular boundary measure after taking its logarithm.

## 3. What happens at zero and infinity

Write $R=\max(|z|,1/|z|)$, $S_0=\max(|w|,1/|w|)$. We give the estimates for $z$. Interchanging the variables gives those for $w$. The reference paths may always be chosen with uniformly bounded initial histories followed, near an end, by a ray. For the following estimates one needs the diagonal identity on the reference path towards 0. Choose its reciprocal as the outer path in the opposite coordinate.

For either incident sign absorb the sign into $\alpha,\beta$ in this section. Write $A_s,B_s$ for the scattered traces of that combination of the original $U$. At the outer end their reference growth is at most $C e^{C\sqrt R}$ in the corresponding variable. At the inner end put $z=1/T_0$, $T_0=t e^{i\theta}$ and $\lambda=\Re(\beta e^{i\theta})$. Then on reference paths

$$
 \begin{aligned}
 |A_s(1/T_0)| &\le C_\epsilon e^{(\max(0,\lambda)+\epsilon)t},\\
 A_s(1/T_0)&=-e^{\alpha/T_0+\beta T_0}+O_c(e^{\lambda t}/t)
                      &&(\lambda\ge c>0).
 \end{aligned}
 \tag{10}
$$

Indeed at $(1/T_0,T_0)$ the scattered field is minus the incident term by (1). In (3) for the scattered field all terms except $A_s$ and its final ray integral cost $C e^{C\sqrt t}$ by the outer estimate and compact histories. On parametrizing the last part of the $z$ integral by $1/(s e^{i\theta})$ the kernel with the differential is bounded by

$$
 C t s^{-2}\exp(C\sqrt{(t-s)/s})\,ds,\qquad t_0\le s\le t.
 \tag{11}
$$

Its integral with the additional weight $e^{-\rho(t-s)}$ is $O_\rho(1/t)$ for any $\rho>0$, by splitting at $t/2$. Divide the equation by $e^{\rho t}$ and take a running supremum beyond a fixed large threshold where the integral is at most $1/2$, including the initial bounded portion in the supremum. Taking $\rho=\max(0,\lambda)+\epsilon$ proves the first bound. Taking $\rho=\lambda\ge c$ and substituting the bound back once proves the second.

We need a version for the changes of determination with constants controlled by Section 2. Given any $\epsilon>0$ choose $b$ so large that $ae^{-b}<\epsilon/4$. For a diagonal change $V$ as in (4), its vertical trace is bounded by $C_\epsilon\|q(1)\|_b e^{\epsilon|w|/2}$, by the coefficient series and integration from 1. Its horizontal trace on the reference paths satisfies

$$
 |V(z,1)|\le C_\epsilon\|q(1)\|_b e^{\epsilon R}.
 \tag{12}
$$

On bounded histories this follows from (2) by the Volterra estimate with the given vertical trace. Near zero repeat (11) with no incident forcing and the stated vertical bound, using $\rho=\epsilon$. Near infinity first use (3) anchored at $(1,0)$, which is available for $V$ since it is entire in $w$. Evaluate at $(z,1/z)$. The kernel on the outgoing $z$ ray is bounded by $C/|z|$ because $|w|=1/|z|$. The remaining terms, apart from $V(z,0)$ and its ray integral, are bounded by $C_\epsilon\|q(1)\|_b$. Thus after division by the initial norm the horizontal trace at $w=0$ is bounded by a constant plus $C\int_{t_0}^t |V(s e^{i\theta},0)|\,ds/(s\|q(1)\|_b)$, and grows at most polynomially by Gronwall. The zero vector gives the zero solution separately. Transfer to $w=1$ with (3), at cost polynomial times $e^{C\sqrt t}$. This proves (12). It applies also to each finite sum in (6), since its vertical trace is small entire before estimating the constants.

For arbitrary lifts of a pair of endpoints, first perform the two comparison loops at the base and then the two reference paths. Equations (3), (8), (12) and their interchanged versions bound the sum of changes at the final point by

$$
 C_\epsilon\exp\{P+C\sqrt{R S_0}+\epsilon(R+S_0)\}.
 \tag{13}
$$

Here one may first use a smaller $\epsilon$ to absorb polynomial factors. Indeed the two trace paths have lengths $O(1+R)$ and $O(1+S_0)$, and the arguments of the kernels in (3) have product bounded by $C R S_0$. Fixed entire changes have the same estimate by their small traces. Importantly, $P$ is estimated at the endpoint of the parameter disk path. We use only the initial vectors of the changes and the fixed reference paths thereafter.

Let $g$ be the sum of the two Dirichlet Green functions on the sphere minus $K\cup IK$ with poles at $0,\infty$, each with logarithmic coefficient one. It is positive on $X$, zero on both sets of walls, invariant under $I$, and has zero normal derivative on the unit circle. On a holomorphic disk of **joint zeros** put

$$
 H=g(z),\qquad L_*=g(\bar w).
$$

Then $H=\log R+O(1)$ and $L_*=\log S_0+O(1)$. We claim that on

$$
 H-L_*-P-A_0>0
 \tag{14}
$$

with a sufficiently large constant $A_0$, the argument of $z$ on each connected component stays within an interval of length at most $2\pi$ on its logarithm cover. More precisely, for $c=a/2$ either $z$ is at the large end and $|\Re(\alpha z)|<c R$, or it is at the small end and $|\Re(\beta/z)|<c R$.

To see this, (14) makes $R/S_0$ arbitrarily large and $P/R$ arbitrarily small as $A_0$ increases. If $z$ is large and the asserted bound fails, choose the growing sign. The incident modulus is at least $e^{cR-aS_0}$. The reference scattered part is bounded by $C\exp(C\sqrt{R S_0}+C S_0)$ using (3), the outer bound in $z$ and (10) in $w$. The changes obey (13). Choose $\epsilon$ sufficiently small first, then $A_0$ sufficiently large. This precludes a zero.

If $z$ is small and the asserted bound fails, again choose the growing sign, now in (10) with $t=R$. The leading term of $A_s(z)$ has size comparable to $e^{\lambda R}$, $\lambda\ge c$. The incident term at the actual pair costs at most $C e^{a S_0}$, and the terms other than $A_s$ and its final ray integral have the preceding bounds. In this final integral the relative error after division by $e^{\lambda R}$ is at most

$$
 C_c\int_{t_0}^R S_0 s^{-2}
  \exp\{C\sqrt{S_0(1/s-1/R)}-\lambda(R-s)\}\,ds.
$$

This tends uniformly to zero for $S_0\le R$. On the first half use $C\sqrt R-cR/2$ in the exponent. On the second half use $C\sqrt{S_0(R-s)}/R-c(R-s)$, giving a bound $O_c(S_0/R^2)$. Thus the reflected leading term cannot be cancelled either. This proves the claim. Both allowed angular sets are unions of disjoint short intervals on the logarithm cover, and (14) keeps a component at just one end. The interchanged claim holds with the same $P$ after increasing constants.

One other consequence will be useful. For fixed $z$ up to any of the finite nonzero edges, $U_1(z,\cdot)$ is nontrivial on every free patch, and conversely. Indeed continue the free coordinate along a fixed path to the outer end, then along a ray where one sign of the incident cosine grows exponentially. Equations (3), (10) on the fixed compact history and (12) for the fixed changes give strictly smaller exponential growth for the scattered part. All constants here may depend on the lift. In particular joint zeros have no constant-coordinate curve.

## 4. A zero cannot reach just one wall

Suppose a path of joint zeros tends to a point with one coordinate on a finite nonzero wall and the other in the open coordinate domain. We prove that the corresponding *original* wall of $K$ contains an analytic open arc. This is where the assumption on $K$ enters.

Allow an interchange of the characteristic coordinates, including conjugating the planar sets in the notation. Denote by $q$ the original coordinate tending to a physical wall, and write the coordinate of the path that tends to a wall as $m(q)$. For a direct wall $m(q)=q$. For a reflected wall $m(q)=1/q$, so that $q$ is now in the opposite characteristic domain. Write $V(q,v)$ for the native physical pair in the order putting $q$ first, and $Y(q,w)$ for the continued pair on the path in the order putting $m(q)$ first. These are new local functions. Thus

$$
 V_{qv}=-pV,\qquad Y_{qw}=-p m'(q)Y .
 \tag{15}
$$

The tail lies on fixed local sheets, since a small one-sided edge patch and a small free disk are simply connected. Both functions and their first derivatives extend continuously up to the $q$ edge on bounded continuation patches in the second coordinate.

We explain the extraction of a second graph, as in [the direct endpoint proof](../scratchpad2/finite-wall-free-characteristic.md). At the limiting $q$ isolate the limiting zero of $Y_1$ in the free variable by a small circle, possible by Section 3. On a smaller one-sided $q$ neighborhood the roots within are encoded by a monic polynomial with holomorphic coefficients continuous with first derivatives up to the edge. Use the power sums given by contour integrals of $w^j Y_{1,w}/Y_1$ and Newton identities. The product of $Y_2$ over these roots with multiplicities is holomorphic, for instance by holomorphic matrix calculus on the companion matrix. It vanishes identically since the approaching path supplies a continuum of interior $q$ values. If $l$ is the maximum distinct-root count in the neighborhood, the determinant of power sums of orders $i+j$, $0\le i,j<l$, is nonzero somewhere by the Vandermonde formula. By one-sided boundary uniqueness it cannot vanish on an entire boundary interval. At an edge point where it is nonzero the count is exactly $l$ by continuity and separation. Isolate the clusters there. Each cluster remains a single distinct root, given by its mean. The vanishing product selects one graph $T(q)$, holomorphic on the free side and $C^1$ up to a smaller interval, satisfying $Y(q,T(q))=0$.

The graph is nonconstant by Section 3. On a smaller boundary interval $Y_w(q,T(q))\ne0$. Otherwise by one-sided uniqueness and the chain rule a nontrivial component has zero Cauchy data on a regular noncharacteristic part of the graph, contradicting local analytic uniqueness. We can also arrange $V_v(q,\bar q)\ne0$ on the physical lift, by boundary Cauchy uniqueness. The latter vector has real projective ratio, since it consists of the two real conormals times a common nonzero complex factor. The ratio cannot be constant on any interval where defined. A constant ratio would give a nonzero real combination of quadratures with zero Cauchy data on that interval, impossible by continuation and the traveling incident wave at infinity.

Flatten the edge by a conformal parameter $\tau$ with $h(\tau)$ mapping the upper half-disk to the free side of the conjugate physical edge, and $q(\tau)=\overline{h(\bar\tau)}$ on the lower half-disk. The maps are $C^1$ up to the interval with nonzero derivatives, for instance by harmonic flattening on a local smooth subdomain and Hopf's lemma. Put $T=T(q(\tau))$ on the lower half. In what follows a dot means differentiation along the real diameter. Suppress the first variable of $V,Y$, writing

$$
 A_1=V_v(h),\quad A_2=Y_w(T),\quad
 I_V=\int_h^1 V(v)\,dv,\qquad I_Y=\int_T^1 Y(w)\,dw .
$$

Here $A_1,A_2$ are two-component vectors. Integrals use fixed lifts chosen from the basepoint to the indicated patches. On the real diameter, differentiating the two zeros and using (15) gives

$$
 \begin{aligned}
 \dot V(v)&=-A_1\dot h-p\dot q\int_h^v V,\\
 \dot Y(w)&=-A_2\dot T-pm'(q)\dot q\int_T^w Y .
 \end{aligned}
 \tag{16}
$$

We next relate the values at 1. In the **direct case** $Y(q,1)-V(q,1)=E(q)$ is holomorphic through the edge by Section 1, since it is just a change of determination. Thus

$$
 A_2\dot T=A_1\dot h+\dot q\,D,\qquad D=p I_V-p I_Y-E'(q).
 \tag{17}
$$

In the **reflected case** write $G(v,q)=V(q,v)$, taking its $q$ path from 1 on the original side, and using the reciprocal path for $m(q)$ in the first coordinate. Then $G(m(q),q)=0$. The physical lift at $h$ is obtained using the conjugate of the original path. The remote lift at $T$ may have any history. Using a path in its free variable starting at 1, we have

$$
 Y(q,1)=G(m(q),1)+E(q)
$$

with $E$ holomorphic through the edge, again by Section 1. Apply (3) to $G(m(q),q)$ to get

$$
 0=V(q,1)+Y(q,1)+D_0(q).
 \tag{18}
$$

For clarity, cut both histories at an interior $q_0$ close to the edge. Then $D_0(q)=D_{\rm fixed}(q)+M(q,q)$, where $D_{\rm fixed}$ is holomorphic through the edge (including the term $-E$), and

$$
 \begin{aligned}
 M(x,q)=\int_{q_0}^q \big[&
 J_v(m(x)-1,x-s)V(s,1)\\
 &+J_u(m(x)-m(s),x-1)(Y(s,1)-E(s))m'(s)\big]\,ds .
 \end{aligned}
 \tag{19}
$$

Regard $M(\cdot,q)$ as an extra unknown holomorphic on a fixed disk in $x$ slightly larger than the working patch. Its evolution along the diameter is the integrand at $s=q$ times $\dot q$. Thus

$$
 D_0'(q)=D_{\rm fixed}'(q)+M_x(q,q)
 -p(m(q)-1)V(q,1)-p(q-1)m'(q)(Y(q,1)-E(q)).
 \tag{20}
$$

Equations (16) and (18) give

$$
 A_2\dot T=-A_1\dot h+\dot q\,D,\qquad
 D=-p I_V-pm'(q) I_Y+D_0'(q).
 \tag{21}
$$

All quantities on the right in (17) or (21) depend analytically on the unknowns and on the supplied upper-side data $h,\dot h$, with the boundary interpretation given below.

If $A_2,D$ are independent somewhere, (17) or (21) solves for $\dot T,\dot q$. If dependent throughout, $A_1,A_2$ are collinear. Reorder the two quadratures if necessary and shrink the interval so that the second entries do not vanish. The ratio

$$
 e=(A_2)_1/(A_2)_2=(A_1)_1/(A_1)_2
$$

is holomorphic from below and real on the interval. It extends across by Schwarz reflection and has $\dot e\ne0$ on a smaller interval. At the remote zero the mixed derivative vanishes by (15), so

$$
 \dot T=\frac{\dot e\,(A_2)_2}{Y_{1,ww}(T)-eY_{2,ww}(T)} .
 \tag{22}
$$

The denominator cannot vanish since the numerator is nonzero. If $D$ is nonzero anywhere, a component of (17) or (21) then determines $\dot q$ locally.

It remains to treat $D=0$ throughout this interval. Differentiate that identity using (16) and $A_2\dot T=\pm A_1\dot h$. The result, with $D_1$ an analytic expression in the same state, is

$$
 \begin{array}{ll}
 0=p(h-T)A_1\dot h+\dot q D_1 &\text{in (17)},\\
 0=p\{m(q)-h+m'(q)(T-q)\}A_1\dot h+\dot q D_1 &\text{in (21)} .
 \end{array}
 \tag{23}
$$

Indeed differentiating $I_V,I_Y$ costs respectively $-(1-h)A_1\dot h$ and $-(1-T)A_2\dot T$ modulo terms proportional to $\dot q$. The endpoint terms in (20) supply $p(m-1)A_1\dot h+p(q-1)m'A_2\dot T$, and $\dot M_x(q,q)$ is proportional to $\dot q$ by (19). In the direct case $h\ne T$ since one point is on the edge and the other is free. In the reflected case, if the coefficient vanishes throughout then $h=m(q)+m'(q)(T-q)$ has a holomorphic continuation from below agreeing with its upper value, so the wall is already analytic. Otherwise a nonzero component of the first term in (23) gives a nonzero component of $D_1$ and determines $\dot q$.

For completeness the differential system indeed implies analyticity. Use two separate bounded simply connected patches on the second-variable covers joining 1 to the physical edge and 1 to the remote point, respectively. Thicken simple joining paths, including a one-sided chart at $h$, and put $T$ in the interior of the second patch. Use the norm of uniform convergence of the functions and their first derivatives on the closures, with bounded internal path lengths for primitives. For (19) use the uniform norm on the larger closed disk. The actual boundary functions are differentiable in these norms by (15), (16) and (19). Evaluation of $V_v$ at $h$ is bounded, continuous for each function up to the edge, and holomorphic on the upper side. Derivatives at interior points such as $T$ and $x=q$ are controlled by Cauchy estimates. All divisions above are made locally with denominators separated from zero. Thus after substitution into (16) and (19) the system for $q,T,V,Y$ and, when needed, $M$ has continuous coefficients up to the diameter, holomorphic in the upper half-disk, uniformly locally Lipschitz in the state. The known $e$ in (22) is supplied by reflection.

Picard iteration along straight segments starting at a real point gives a solution on a small closed upper half-disk, holomorphic inside. Primitives starting on the diameter follow by limits from within. Uniqueness on the diameter identifies its traces with the original ones. Now $q$ continues from below across the interval by gluing, with derivative nonzero there. This proves the asserted analytic arc and excludes each such one-wall endpoint.

## 5. Zero arcs and the harmonic function

Take any regular real analytic joint zero arc on a physical determination continued along real paths in $X$, so $w=\bar z$. This includes arcs inside the unit circle reached by such continuation. Complexify the arc, take its irreducible curve component in the joint zero set on the product of covers, normalize and pass to the universal cover. This is a disk by uniformization since $1/(z-b)$ for $b$ interior to $K$ is bounded and nonconstant. Both coordinate projections are nonconstant. A regular point may be used since a nontrivial real Helmholtz solution has locally isolated critical zeros, by its first nonzero homogeneous harmonic term. On a physical zero arc its regular nodal line is analytic, so a smooth subarc of zeros suffices.

Almost every radius has finite nonzero limits for both coordinates. For example $1/(z-b)$ is bounded holomorphic with nonzero radial limit almost everywhere, and the boundary value corresponding to $z=0$ also occurs only on a null set by boundary uniqueness. Apply the same argument to $w$. The two limits cannot both be interior. Otherwise the tail converges in a product chart of the covers. Local properness and finite fibers of normalization imply convergence in the normalization (the tail cluster set is connected), hence in a single covering chart of the parameter disk, which contradicts approach to its boundary. By Section 4 it is impossible that just one limit is interior. Thus $H,L_*$ both have radial values zero almost everywhere.

We claim $H=L_*$. To see why the zero radial values suffice here, put $f=H-L_*-P-A_0$. On a connected component of $f>0$, choose the constant $\theta_0$ so $|\Im\log z-\theta_0|\le\pi$ by Section 3. For $\eta>0$ use

$$
 \left[f-\eta\{\Re((\log z-i\theta_0)^2)+\pi^2\}\right]_+
$$

on that component, extended by zero elsewhere. This is subharmonic by pasting and bounded, since the penalty is at least $\eta(\log|z|)^2$ while $f\le H\le|\log|z||+C$. Its radial upper limit is zero almost everywhere. The submean inequality on increasing circles therefore makes it zero. Letting $\eta$ decrease to zero and interchanging the coordinates proves $|H-L_*|\le P+A_0$. The latter majorant has bounded square means, so $H-L_*$ is a harmonic function with bounded square means and zero boundary values almost everywhere. It vanishes identically.

Locally take a holomorphic function $\Phi$ with real part $g$. On the zero curve the holomorphic functions $\Phi(z)$ and $\overline{\Phi(\bar w)}$ have the same real part, hence differ by an imaginary constant. Restricting to the real arc makes $\Im\Phi$ constant there. The Cauchy–Riemann equations imply

$$
                         \partial_\nu g=0
 \tag{24}
$$

along the arc. The conclusion extends by continuity over isolated singular zeros on a smooth arc. This part of the argument uses the [Green function comparison](../scratchpad2/green-heights-and-arbitrary-planar-walls.md), with the two ends and the additional winding estimate (9).

## 6. Comparison with an unrestricted competitor

Write $D$ for the true closed solid, $D'$ for a competitor, $E=\mathbb C\setminus D$, $E'=\mathbb C\setminus D'$, and $G$ for the unbounded component of $E\cap E'$. The total fields agree in $G$ by Rellich's lemma and continuation.

First $D'\subseteq D$. Otherwise $E\setminus\overline G$ is a nonempty bounded open set, containing an interior point of $D'$. Its boundary is contained in the original walls and $\partial G\cap E$. At a point of the latter set the local exterior side of the competitor is connected and touches $G$, so its wall here is a zero arc of the true field in $E$. Hence (24) holds there. On the unit circle $\partial_\nu g=0$ by reflection, and on $\partial K$ we have $g=0$. Integrating the divergence of $g\nabla g$ gives

$$
                 \int_{E\setminus\overline G}|\nabla g|^2=0 .
$$

To justify this even at complicated contacts, the boundary lies in finitely many compact $C^2$ curves and thus has finite length. The open set has finite perimeter. Almost everywhere on its reduced boundary the normal agrees up to sign with a containing curve normal, by rectifiability and the tangent theorem. At overlaps the normals agree up to sign almost everywhere as well. The Gauss–Green formula applies by smoothing a local $W^{2,r}$ extension of $g$ across each wall, with $r>2$ finite. Such extensions follow from local Dirichlet regularity and the $C^2$ charts. The gradients converge uniformly and the divergences in $L^1$ on compact sets. This zero integral is impossible since $g$ is nonconstant harmonic on connected $X$.

Now $E=G$. Every wall of $K$ must be contained in $D'$, since a missing point would expose a whole boundary patch to the analytic field of $D'$, giving an analytic nodal arc there. Connectedness of $E'$ implies $K\subseteq D'$. If $D'$ touches the unit circle, its touching wall is tangent on the inside. The true field extends analytically across the circle and agrees there on the local exterior side of $D'$ with its field by continuation. The touching arc is therefore a zero arc. A nontrivial real quadrature has just one nodal branch with the given tangent line, even at a critical zero, by the distinct lines of its leading harmonic polynomial. That branch is the circle. Contact is thus open as well as closed on the circle, and connectedness of $E'$ forces inclusion of the whole disk.

Suppose instead that $D'$ misses the circle. In

$$
       \{|z|<1\}\setminus(D'\cup IK\cup\{0\})
$$

let $O$ be the component adjoining the circle. It contains an annulus. Continuation of the true solution along real paths from the rim into $O$ agrees with the field of $D'$ by analytic uniqueness. This assertion only uses paths in $O$ and does not assume single-valued continuation through the entire disk.

We show $0\notin\overline O$. Otherwise $0$ is in $E'$ or on a $C^2$ wall of $D'$ and there is a truncated open cone of straight rays to 0 in $O$. Indeed $IK$ stays away from 0 and the local punctured exterior is connected. Choose a ray with $|\Re(\beta/z)|\ge c'/|z|$ for some $c'>0$, taking the growing sign. Approach along this ray on a fixed continuation from the rim, with $w=\bar z$. The field of $D'$ and its first derivatives stay bounded up to 0. So do both complex partial derivatives of the continued solution on that real path, since they are linear combinations of the physical derivatives.

Differentiating (3) on the fixed paired paths now bounds $|A'(z)|+|B'(w)|$ by a constant times one plus the sum of the two current trace moduli and their integrals along the paths. Indeed all arguments of $J$ stay bounded and the endpoint terms of the differentiated integrals are multiples of the current traces. The initial histories are fixed, and the two remaining rays have equal finite length. Integration and Gronwall bound both traces up to 0. But (10) with $\lambda\ge c'$ gives exponential growth of the horizontal trace. Its incident term at $w=1$ stays bounded, and the comparison with the reciprocal reference path uses a fixed loop along this ray, so (12) with $\epsilon<c'$ and the small entire changes cannot remove the growth. This contradiction proves the exclusion of 0.

Finally the same energy calculation on $O$ is now legitimate. On its outer rim the normal derivative of $g$ vanishes, on $\partial(IK)$ its value vanishes and at any remaining boundary point of $O$ the wall of $D'$ is a zero arc on a continued physical determination. For the latter assertion continue in a small disk within $X$ about that point, using agreement on the connected local fluid side and the Dirichlet trace. Equation (24) applies. Thus $\int_O|\nabla g|^2=0$, again impossible. This exhausts the possibilities and proves the theorem.

## What worked and what remains

The circle allows continuation to a reflected copy of the exterior and converts the unknown boundary contribution there into a zero normal derivative. The sum of ordinary winding numbers alone does not control these continuations. Equations (4)–(9) keep the order of the turns and give the harmonic bound needed in Section 5. For a general analytic component there is no corresponding global inversion in this argument. In particular the proof does not cover an arbitrary additional analytic wall or settle the unrestricted two-wave problem.

The [exact checks](check_disk_and_rough.py) test the series conjugation, the signs in (23), the kernel identities and the weighted loop calculation. They are independent of the analytic estimates and are not assumptions of the proof.

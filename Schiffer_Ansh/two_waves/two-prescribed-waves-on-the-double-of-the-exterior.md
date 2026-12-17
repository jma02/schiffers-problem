# Two prescribed waves on the double of the exterior

**Theorem.** Let $D$ be a bounded planar sound-soft solid with connected exterior and finitely many disjoint analytic Jordan boundary curves. Include infinity in the exterior. Form the compact Riemann surface $\Sigma$ by adjoining the mirror copy along all the boundary curves. Suppose the physical coordinate $z$ of the exterior extends to a meromorphic function on $\Sigma$ having **only simple poles**. Then for any $k>0$ and **every two distinct directions fixed in advance**, including opposites,
$$
       u_D^\infty(\hat x,d_i,k)=u_{D'}^\infty(\hat x,d_i,k)
            \quad(\hat x\in S^1,\ i=1,2)
                         \quad\Longrightarrow\quad D=D'
$$
for every bounded admissible $C^2$ sound-soft competitor with connected exterior.

Equivalently, a single meromorphic function on the exterior agrees with $\bar z$ on all boundary curves and has at most simple poles, including at infinity. Indeed, reflect this function onto the mirror copy and conjugate to extend $z$, or reverse the operation. The functions glue holomorphically in a boundary chart by continuity and Morera's theorem. This condition makes sense for a disconnected solid. The number of components and the number of poles are unrestricted.

For one boundary curve use the [rational exterior theorem](two-waves-for-all-rational-exteriors-with-simple-center.md), which also permits higher orders away from the center. Below we give the changes needed for several boundary curves. The difficult case is when both coordinate functions have poles at the same two points. The quotient of the parameters used in Section 4 of that theorem is unavailable. Instead we use a finite system of functions near one point, then simultaneous vanishing conditions at two points on $\Sigma\times\Sigma$.

## 1. Continuation across several boundary curves

Call the original half the front and write $\tau$ for the antiholomorphic reflection. In boundary charts the local parameter is real on the joined boundary. The front and the back are each connected. Write $P$ for infinity in the front, $Q=\tau P$ and $g$ for the genus. Subtract the physical coordinate of a boundary base point from the extension of $z$ to obtain $A$, and put
$$
 B(t)=\overline{A(\tau t)},\qquad X=A(t),\qquad Y=B(u).
$$
The other poles of $A$ besides $P$ and possibly $Q$ are points $s_j$ in the back. Put $r_j=\tau s_j$ and delete $P,Q,s_j,r_j$ from $\Sigma$ to obtain $E$. The case of several curves has $g>0$ by doubling the Euler characteristic. At least one $s_j$ exists. Otherwise $A$ has degree one, or $A,B$ have just the same two simple poles. In the second case cancel the principal parts at $P$ by $A-cB$. A nonconstant result has degree at most one, impossible on this surface. A constant result would put every boundary curve on a line or at a point since $B=\overline A$ there.

At an ordinary boundary point the complexified field $G$ and its diagonal derivative one-form $\omega$ satisfy
$$
 G_{tu}=-\lambda A'(t)B'(u)G,\quad G(t,t)=0,\qquad
 \omega(t)=G_t(t,t)\,dt,\qquad \lambda=k^2/4 .
$$
The notation for derivatives is local. The true diagonal is $u=t$, while the physical section is $u=\tau t$. Normalize the incident terms at the base to $e^{\alpha X+\beta Y}$, with $\alpha=ik\bar d/2,\ \beta=ikd/2$. Include the two complex conjugate fields on the physical section. All four continue to the product of universal disks of $E$.

Here are details of this last assertion and the estimates used below. The [diagonal continuation formula (2)](../scratchpad2/rational-no-centered-pole.md) is intrinsic:
$$
 G(t,u)=\int_u^t J((A(t)-A(v))(B(u)-B(v)))\,\omega(v),
 \qquad J(w)=\sum_{l\ge0}\frac{(-\lambda w)^l}{(l!)^2}.
$$
Knowing either characteristic trace along a parameter path continues $\omega$ by the differentiated Volterra equation there, with no division by either derivative. Call a germ with zero diagonal a horizontal change if its horizontal trace at its base is entire in $X$ with bound $C\exp(C\sqrt{1+|X|})$, and likewise for a vertical change. Either kind continues along any simultaneous path and remains of the specified kind at its endpoint. For example, for a horizontal change with initial trace $H(X)$ at $Y_0$, the rectangular formula (4) in the [trace proof](rational-exterior-degree-two.md) at a new fixed $Y_1$ integrates $H$ against an entire kernel along the horizontal segment and adds an integral over the compact vertical history. The horizontal segment can be taken straight by entireness. The first integral by itself can increase the coefficient of $\sqrt{|X|}$ in the bound. For **loops** the first integral vanishes since $Y_1=Y_0$, so the initial trace changes only by the compact history integral.

For the native physical germ let a path run on the closed front between any two boundary points, avoiding deleted points. A small collar is allowed. Move the Green contours a little into the solid, using analytic boundary regularity. The horizontal trace continues along the path since $A$ stays outside those contours. Thus the diagonal formula continues the germ along the path simultaneously. At the far endpoint compare with the physical germ there. For the latter use the same first path but the reflected second path, so that the physical coordinates stay conjugate. The vertical trace for the simultaneous path is supplied by the diagonal formula just continued. The vertical trace for this second path exists by the same Green representation. The two rectangular formulas have identical horizontal history, including its final germ, and identical final second coordinate. Their difference at that second coordinate is just the difference of the vertical history integrals. These are small entire in $X$ by the series for $J$ and its derivatives. The result is a horizontal change since both germs vanish on the diagonal at this endpoint. The argument on the back gives a vertical change. In particular this comparison works between **different** boundary components.

Subdivide paths by the two halves and collars, using the comparison at each switch. Switches inside a collar can be handled by a short trip to its boundary curve and back, using the two overlapping continuations. This gives continuation along arbitrary paths, including paths ending inside either half by the same single trace argument. The monodromy theorem now gives the asserted continuation. Around a based loop the change is a sum of the two kinds. On the compact part a path of length $\ell$ can be represented using $O(1+\ell)$ fixed based generators and a bounded final access, by a finite good cover. Each generator's native change is fixed. For changes already present, each generator preserves the respective entire trace norm with weight $e^{-C_0\sqrt{1+|X|}}$ or its vertical version up to a fixed factor, by the loop observation and the compact Volterra bound. Choose $C_0$ large for this finite list. Hence the cost is at most $C e^{C\ell}$, with a possible fixed increase of the weight constant on the last bounded access. Include turns at cutoff circles in $\ell$.

For clarity the resulting local data are as follows. Bounds here allow the above prefix factor and bounded final angular windows.

* Horizontally at $P$ the trace is $e^{\alpha X}$ plus a term bounded by $C e^{C\sqrt{|X|}}$. Vertically at $Q$ use $e^{\beta Y}$ and $Y$ instead. The native determinations follow from the exterior layer formula. At a pole where the other coordinate is finite use the ordered primitives of [Section 2 here](../scratchpad2/rational-no-centered-pole.md) for changes, since the other coordinate has bounded variation on the last ray.
* At $s_j$, $B$ is finite regular with nonzero derivative by exterior univalence. Its native vertical trace on the back is regular there. The horizontal trace at the pole is small by the same ordered integration. At $r_j$ interchange coordinates. For the finite side of a simple pole the ordinary bounded-kernel argument applies. In a turn of radius $\rho$ about $s_j$ the variations in $A,B$ are $O(1/\rho),O(\rho)$, respectively.
* When $A$ has a pole at $Q$, near $P$ the diagonal is $X=cY+\Delta(Y)$, $c\ne0$, with $\Delta$ holomorphic at infinity. It is nonconstant since additional poles exist on just one side for each coordinate. At $Q$ use the exchanged conjugate relation. For these shared poles the [simple pole trace estimate](equal-pole-small-traces.md) gives the above bounds for changes even when both coordinates are large on the diagonal. The direct reflected trace uses the diagonal equation with the direct ordinary trace, exactly as in the [shared pole calculation](fixed-lifts-with-shared-poles.md).

A distinct match supplies an off-diagonal real analytic arc of common zeros. For a point of the competitor outside $D$ use the last exit to infinity in the true exterior and Rellich uniqueness. For $D'\subseteq D$, every contact point with a true boundary curve has a neighborhood where the true fields continue across the boundary. They agree with the competitor on the local free side, by unique continuation there from the true exterior. Unless a common arc off the true boundary is already obtained, contact on each curve is therefore open and closed. The arc assertion uses that the singular zeros of a nonzero real Helmholtz solution in the plane are isolated, by the leading harmonic polynomial. A whole retained Jordan curve forces its filled interior into $D'$ by connectedness of the competitor exterior. We can thus start from a boundary curve disjoint from $D'$. Continue across it into the back. There is a point of the back mapping into the interior of $D'$ since $A$ plus the subtracted coordinate is onto and the front cannot map there. This works even if the starting component has been omitted entirely. Take a path in the back to such a point, avoiding the finite exceptional points and critical values by perturbation. Use $u=\tau t$. At first contact the continued physical germ agrees on the local free side and vanishes on the competitor boundary, giving the asserted arc in a regular chart. The empty competitor is excluded since the incident plane never vanishes. In all cases choose the arc short and away from the finitely many exceptional values.

## 2. What the local comparisons give

Take the irreducible component through the arc in the product of covering disks, normalize and take its universal disk. Both projections to the covering disks are nonconstant. Write $\xi,\eta$ for them, and $t,u$ for their projections to $E$. Take the origin on the real arc. By lifting the real symmetry and choosing the real diameter appropriately,
$$
                u(\bar\zeta)=\tau t(\zeta),\qquad t(0)\ne u(0).
$$
The normalization is proper over compact sets of the product. The universal disk itself need not be proper there.

We give the precise replacements for the sphere in the cited estimates. At each deleted point $a$ choose a coordinate $z_a$ and a small cutoff and set $h_a$ equal to the positive part of $\log(\epsilon_a/|z_a|)$ on its chart and zero outside. Choose disjoint supports and reflected choices. This is subharmonic on $E$. For any two deleted points $a,b$,
$$
                   h_a-h_b=\text{harmonic function on } E+O(1).          \tag{1}
$$
Indeed use smooth cutoffs of the logarithms instead. The Laplacian away from the points is smooth and has integral zero on the filled surface by the opposite fluxes. Solve the smooth Poisson equation there and subtract the solution. The bounded errors in (1) are uniform under every pullback. A lifted end has harmonic height $H$ given by the scaled Poisson kernel in the [paired cusp proof](paired-cusps-of-a-common-zero-curve.md), equal to $h_a+O(1)$ in its deep horoball. A positive common cutoff suffices for all lifts.

Use the estimates of Section 4 of the [surface comparison](all-regular-polynomial-lemniscates.md) on this finitely punctured compact surface. In particular for $D_i=\log(1/(1-|v_i|^2))$, $v_1=\xi,v_2=\eta$, the circular mean of $D_i$ is bounded by a constant plus $C$ times the mean of **any** puncture height of that projection. On a disk centered at $x$ the more precise bound is
$$
 \langle D_i\rangle\le D_i(x)+C(1+\langle h_a\rangle+
                            \textstyle\sum_b\log(2+h_b(x))).
$$
To see the central terms, the function with hyperbolic Laplacian one constructed there equals a positive multiple of $h_a$ minus $\sum_b\log(2+h_b)$ up to bounded terms. Subtract its value at the center. We retain the logarithmic error below.

For the lengths use the harmonic bounds $P_i$ of Section 2 of the paired cusp proof. The packing proof there only requires disjoint horoballs. Let $P_i^{[2]}$ be the Poisson integrals of the squared densities, which are integrable by the exponential tail. Write
$$
 \begin{split}
 E_0&=1+P_1(\xi)+P_2(\eta)+\log(2+D_1+D_2),\\
 \mathcal E&=1+P_1^{[2]}(\xi)+P_2^{[2]}(\eta)
       +\log^2(3+D_1+D_2+\textstyle\sum_a(h_a(t)+h_a(u))).
 \end{split}
$$
Then $\log(2+\ell)\le C E_0$ for the compact prefixes. The extra heights in $\mathcal E$ cover all central error terms.

Here are the local arguments used, identifying the former points $0,\infty$ with $P,Q$ respectively.

1. [Innerness, Section 1](one-wave-inner-projections.md) uses the ordinary incident trace at one pole with the other projection compact and the preceding distance bound. It gives inner projections and nonzero singular height measures. On original circles, with brackets denoting normalized means, put $M=\langle h_P(t)\rangle$. Then
$$
   M\longrightarrow\infty,\qquad
   \langle h_a(t)\rangle,\ \langle h_a(u)\rangle=M+O(1),\qquad
                      \langle\mathcal E\rangle=o(M).                      \tag{2}
$$
Indeed innerness forces the distance means to diverge. Use (1), reflection, harmonicity of the squared-density majorants and Jensen for the squared logarithm.

2. For every fixed lift of $t=P$, its measure is absolutely continuous relative to the sum over second lifts. When $B(P)$ is finite use the [one-wave argument](one-wave-paired-lifts.md), including separation at $u=P$ by the [reflected-end proof](one-wave-original-reflected-end.md). It needs $A$ simple and $B$ finite nonconstant there, with arbitrary order of its first nonconstant term. For a shared pole use Sections 3–4 of the [shared pole argument](fixed-lifts-with-shared-poles.md) with the omitted angle tests for the corresponding $c$. These arguments take place on a component of $H>A_*$ for the specified lift, where $A_*$ is large. The bounded distance means for the first projection follow using a puncture different from $P$ in the distance estimate. The second uses the angular bound for the height at $P$. The equality of height increments formerly obtained from logarithms of quotients is needed only up to an additive constant and follows from (1). The remaining steps use the disjoint lifts and the characteristic estimates of Section 1.

3. The second lift cannot be over $Q$ by the [oscillatory test, Section 4](affine-comparison-on-every-scale.md) for the two ordinary incident traces. At $s_j$ the [finite-side bound (1)](cost-of-a-repeated-pole-on-the-finite-side.md) gives density at most $(1-1)/2=0$. Its decomposition into a regular term and a horizontal change follows from Section 1 using the native back path to $s_j$. At $r_j$ the vertical trace is small in the growing coordinate. Sections 2–3 of the [two growing coordinate argument](rational-exteriors-with-multiple-poles.md) with $m=1$ exclude this pair using both directions. They use the two exact physical logarithms on fixed lifts, the small trace estimates and proper projection inside those charts. In the opposite case the solution with canceled incident terms is nonzero since otherwise an outgoing scattered field would also be incoming.

This already proves the theorem if $B(P)$ is finite. Otherwise only $t=u=P$ can share measure with a specified first lift. Use a common local coordinate $z_P$ in which $A=a/z_P+O(1)$ and $B=b/z_P+O(1)$, so $c=a/b$. The remaining local tests are those of the [nonparallel proof](two-nonparallel-waves-for-every-simple-center.md) and for opposites the [smaller](opposites-at-zero.md), [larger](opposite-waves-past-the-second-branch-point.md) and [equal](opposite-waves-for-equal-pole-moduli.md) residue proofs. In their notation replace $\bar b_1$ by $b$. After choosing the lifts the inputs are the two simple pole charts, $X=cY+\Delta(Y)$ with nonconstant correction, the small changes on compact accesses and the two incident signs. Their contour integrals and sector projections use only these charts. Consequently the remaining possibility is
$$
                         d_1=d,\quad d_2=-d,\quad c=d^2 .                 \tag{3}
$$
We finish this case without a global rational parameter.

## 3. Comparing near one puncture

Fix an additional puncture $R\ne P,Q$. Let $\Omega$ be a component of $H>A_*$ in the parameter disk as above. Write $v=h_P(u)$ there. We use two consequences of Sections 1–3 of the [contact proof](two-waves-for-all-rational-exteriors-with-simple-center.md). We specify the dependence on the choice of functions since it is important here.

First, $h_R(u)$ on $\Omega$ has a least harmonic majorant $T_R$ satisfying
$$
                   T_R\le h_R(u)+(H-v)^++C\mathcal E .                    \tag{4}
$$
Indeed at an arbitrary center $x$ of a conformal disk onto $\Omega$, the subharmonic inequality preceding (3) in that proof gives
$$
       \langle v\rangle\le\max(H(x),v(x))+C(1+\langle E_0^2\rangle).
$$
The means here are on that conformal disk. The means of $D_1+D_2$ are bounded by a constant times one plus their central values, the central logarithmic error of Section 2 and $\langle v\rangle$, using a puncture other than $P$ on the first side. The squared harmonic terms are bounded in mean by their majorants at $x$. Jensen for the squared logarithm and absorption of its sublinear growth now give $\sup\langle E_0^2\rangle\le C\mathcal E(x)$. By (1) the increment of $h_R(u)$ differs from that of $v$ by a bounded amount. Taking the limit proves (4).

Second, let $L$ be a nonnegative superharmonic function on $\Omega$ continuous with possible isolated logarithmic infinities. Suppose that at the comparisons in Sections 2–3 of the contact proof, for arbitrarily small fixed $\rho>0$, it satisfies
$$
                       L\ge (l-C\rho)H-O_\rho(1).
$$
Then $L\ge l(H-A_*)$. More explicitly the points at which the inequality is needed have $H\to\infty$ and
$$
 \begin{split}
 |z_P(t)|,\ |z_P(u)|&\asymp e^{-H},\\
 |z_P(t)-z_P(u)|&\le C_\rho e^{-(2-\rho)H}.                              \tag{5}
 \end{split}
$$
To see this, failure gives a density strictly below $l$ for the measure of the greatest harmonic minorant relative to that of $H-A_*$. The latter measure is singular on the conformal disk and absolutely continuous relative to the sum for the lifts of $u=P$, by the restriction argument in Section 1 of the contact proof. Its proof uses the bounded distance means just obtained. The recentering and Green potential estimate (5)–(8) there select points on which $L$ is bounded above by this smaller density times $H$ plus $o(H)$. Neither estimate uses a formula for $L$. The local ratio bound (9) there uses precisely (3), the two simple charts and the small changes. Since the leading coefficients satisfy $a=cb$, it gives (5) in the common coordinate. Taking $\rho$ sufficiently small contradicts the strict deficit. This proves the assertion. Reflection gives the corresponding assertions with $u$ near $Q$ and the variables exchanged, with a possibly different extra puncture. We may use $R$ again by choosing $\tau R$ before reflecting.

Choose an integer $D_0>4g$ and put $n=D_0-2g$. Write $\mathcal L(D_0 R)$ for the meromorphic functions on $\Sigma$ with poles bounded by $D_0 R$. For $t$ near $P$ choose a basis of the subspace vanishing at least to order $n$ at $t$, depending holomorphically on $t$, and let $F_t(u)$ be the vector of values of its members. By [Riemann–Roch, Theorem 5.1.11](https://www.math.uni-tuebingen.de/user/deitmar/LEHRE/Skripten/RS.pdf#page=78) the subspace has constant dimension $g+1$ since the residual degree is $2g$. Thus a fixed invertible minor in the jet equations gives the asserted basis after shrinking the chart. Requiring one more zero at any point drops the dimension by one, since the degree becomes $2g-1$. At $R$ this means requiring one less order of pole. Consequently
$$
 \|F_t(u)\|\asymp e^{D_0 h_R(u)}
    \begin{cases}
       |z_P(t)-z_P(u)|^n & u\text{ near }P,\\
       1 & u\text{ outside that neighborhood}.
    \end{cases}                                                          \tag{6}
$$
Indeed divide by the indicated vanishing factor near the diagonal and in a separate chart about $R$ clear the pole by multiplying by $z_R(u)^{D_0}$. The resulting local vectors have no common zero, so compactness gives both inequalities, taking $t$ in a smaller closed chart.

Apply the second assertion with $L=C+D_0 T_R-\log\|F_t(u)\|$. This is nonnegative superharmonic by (6), as the logarithm of the norm of a holomorphic vector is subharmonic. Its infinities are isolated since the arc is off the diagonal. At (5) we can take $l=2n$. Hence
$$
       \log\|F_t(u)\|\le D_0 h_R(u)+D_0(H-v)^+-2nH+C\mathcal E .           \tag{7}
$$
If $H>v+C_1$ with $C_1$ sufficiently large, (6) gives the lower bound $D_0 h_R(u)-nv-C$. It follows that $(2n-D_0)H+(D_0-n)v\le C\mathcal E$. Both coefficients are positive. Outside this case $H-v$ is bounded above. Enlarging the constant outside deep lifts gives
$$
                      (h_P(t)-h_P(u))^+\le C\mathcal E .                  \tag{8}
$$
By (2) the signed difference has bounded mean. Thus its absolute mean is $o(M)$. The analogous absolute mean at $Q$ is $o(M)$ by reflection.

## 4. Forcing a compact analytic curve

Take $D_0=20(g+1)$ in the previous construction and let $m=24(g+1)$. Use functions $F(t,u)$ in the tensor product of two copies of $\mathcal L(D_0 R)$. The dimension is $(D_0-g+1)^2$ by Riemann–Roch and independence in separate variables. Near $(P,P)$ require that in the variables
$$
                    z_P(t),\quad z_P(u)-z_P(t)
$$
all coefficients with exponents $i,j\ge0$, $i+2j<m$, vanish. At $(Q,Q)$ impose the same requirements using $z_Q(u),z_Q(t)-z_Q(u)$. Each set costs at most $(m/2)(m/2+1)$ conditions. Twice this is strictly less than $(D_0-g+1)^2$, so take a nonzero $F$ satisfying both sets.

We claim $F(t,u)$ vanishes identically on the continued curve. Otherwise use $L=C+D_0 T_R-\log|F(t,u)|$ on $\Omega$. This is nonnegative by the global pole bound and the fact that $t$ stays near $P$. At (5) the convergent Taylor series gives $|F|\le C_\rho e^{-(1-\rho/2)mH}$. Apply the second assertion of Section 3 with $l=m$ and use (4),(8). Thus on deep lifts over $t=P$,
$$
     \log|F(t,u)|\le D_0(h_R(t)+h_R(u))-m h_P(t)+C\mathcal E .
$$
There is the same estimate with $h_Q(u)$ on the other deep lifts, using the reflected error which also has mean $o(M)$. Everywhere the crude bound holds with no negative term. Taking the better bound subtracts $m\max(h_P(t),h_Q(u))$ up to the errors and a constant. The mean of the minimum is $o(M)$, since $h_P(u)$ and $h_Q(u)$ have disjoint positive sets and $h_P(t)-h_P(u)$ has absolute mean $o(M)$. Hence
$$
                 \langle\log|F(t,u)|\rangle
                          \le (2D_0-2m)M+o(M)\ \longrightarrow-\infty.
$$
This contradicts Jensen's inequality for a holomorphic function not identically zero, even if it has a finite order zero at the center. This proves the claim.

Let $C$ now denote the normalization of the irreducible compact component of the zero divisor of $F$ through the arc. Both maps $t,u:C\to\Sigma$ are nonconstant finite maps. Reflection $(t,u)\mapsto(\tau u,\tau t)$ preserves the component by the real arc, so the degrees are equal. Delete the finite inverse images of all punctures in either variable to obtain $C^\circ$. The parameter disk used above is a universal covering disk of $C^\circ$. Indeed pull the product covering of $E\times E$ back to $C^\circ$. The connected sheet through the given germ maps into the four common zeros by analytic continuation. Conversely the continued component lies over the compact curve by the identity just proved. Locally the product covering is biholomorphic, so after separating branches the sheet is precisely its normalization. This also proves the covering assertion at singular points of the image curve.

Take a point of $C$ over $t=P$ of order $a_0$. A radius to the corresponding cusp of this universal disk has
$$
              H=a_0 H_C+O(1),\qquad H_C\asymp(1-r)^{-1},
                         \qquad \mathcal E=o(H_C),                        \tag{9}
$$
where $r$ is the disk radius. For the last assertion both maps have convergent local power series on $C$, so all heights are $O(H_C+1)$, and the distance terms grow at most logarithmically by Schwarz–Pick. For the squared-density Poisson integrals, if a projection tends to a puncture it goes to a fixed lift with height comparable to $H_C$. Its distance to the unit circle is comparable to $1/H_C$ since the argument in the lifted logarithm stays bounded on this radius. A Poisson integral with integrable boundary density there is $o(H_C)$ by dominated convergence after division by $H_C$. At an ordinary image point the projection stays compact. This proves (9).

Equation (8) gives $u=P$ there with order at least $a_0$. Equality of degrees forces equality of all orders and equality of the fibers as divisors. Reflection gives the same conclusion at $Q$. Now $H-v=O(1)$ on this radius, so (6)–(7) show $|z_P(t)-z_P(u)|\le e^{-2H+o(H)}$. Thus the leading coefficients at $P$ agree.

Finally take the harmonic function in (1) for $P,Q$, with the prescribed positive logarithm at $P$ and negative one at $Q$, and denote it by $G_0$. It is harmonic also at every other point. Then $G_0(t)-G_0(u)$ extends harmonically across the entire compact $C$ by equality of orders. The constant is zero by equality of leading coefficients. Near $P$ there is a simple local coordinate $w$ with $G_0=-\log|w|$, obtained by absorbing the harmonic remainder with a local harmonic conjugate. Thus $w(t)/w(u)$ has constant modulus one and limit one. It is identically one. This forces $t=u$ everywhere, contradicting the original off-diagonal arc.

**What worked.** Comparing the two paths between boundary curves replaces the one-boundary loop decomposition. The two vanishing conditions force an exact analytic relation. Equal fibers at two points then force identity. [Checks](check_double_jets.py) cover the dimension inequalities, the height coefficients and explicit jets on a nonsingular cubic.

**Scope.** This proof uses a meromorphic exterior coordinate on the compact double with simple poles. It gives no conclusion for arbitrary smooth true obstacles by passage to a limit. The competitor only has to satisfy the original admissibility conditions.

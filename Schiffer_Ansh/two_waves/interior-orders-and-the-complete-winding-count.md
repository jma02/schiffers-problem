# A complete count for four planar fields, including curves of singular points

Let $f$ be a column of four independent real Helmholtz solutions in a connected plane domain. At a point $p$ list the four orders of vanishing
$$
                    m_1\le m_2\le m_3\le m_4
$$
of their span. Count each order $j$ with multiplicity equal to the drop in dimension from combinations vanishing to order at least $j$ to those vanishing to order at least $j+1$. The list has length four by analyticity. Order zero can occur once and a positive order at most twice, since a first nonzero term of positive degree is harmonic. Define
$$
 e(p)=m_2-m_1+m_4-m_3-2,\qquad
 Q=\det(f,f_x,f_y,f_{xx}-i f_{xy}).                               \tag{1}
$$

**Interior theorem.** Only a locally finite set of interior points have $e(p)\ne0$. On any positively oriented simple closed curve inside the domain on which $Q$ is nonzero, enclosing only points of the domain, the winding of $Q$ equals the sum of $e(p)$ inside. In particular the only negative contributions are $-1$ and $-2$. The formula still works if the curve passes through ordinary curves of zeros, using the continuous extension of $Q/|Q|$ specified below.

**Dirichlet theorem.** Let $C$ be a bounded region with $h$ holes and disjoint analytic Jordan boundary curves. Suppose $f$ extends analytically through them and vanishes there. Then
$$
                     \sum_{p\in C}e(p)
                   =-2(1-h)-\tfrac12\sum_{p\in\partial C} e(p).    \tag{2}
$$
Both sums have finite support. All boundary contributions $e(p)$ are nonnegative. The formula includes curves on which the rank of $(f,f_x,f_y)$ drops to two or less. At a corner of interior angle $\alpha\in(0,2\pi)$ between regular analytic sides admitting analytic extensions, with $f$ still extending through the corner, use $(\alpha/\pi)(m_2-m_1+m_4-m_3)-2$ in the boundary sum.

**Consequence for two prescribed incident waves.** In any simply connected such region of disagreement for two planar sound-soft obstacles, either there is a point where all four real fields vanish and the orders are $(a,a,b,b)$ with $1\le a<b$, or at least two distinct interior points have $e=-1$. If there is no common interior zero, then there are at least two distinct points with orders
$$
                              (0,1,b,b),\quad b\ge2 .              \tag{3}
$$
At each point of (3) the two combinations with zero value and gradient have independent leading harmonic polynomials spanning the whole degree $b$ space. In fact their number of points is exactly $2+\tfrac12\sum_{\partial C}e+\sum_{C:e>0}e$ in this case. These assertions apply to opposite directions as well. The fields are the real and imaginary parts of both total fields of the obstacle whose fluid contains $C$. See [the independence argument](winding-of-the-four-field-determinant.md) and [the construction of the region](four-nodal-domains.md). The case with no common interior zero follows since $m_1=0$ forces $m_2\ge1$.

The [previous count](all-boundary-orders-force-simultaneous-singular-points.md) gave the right side of (2) as a winding unless a curve of rank loss reached the boundary. The [original interior count](winding-of-the-four-field-determinant.md) assigned negative contributions under two nondegeneracy assumptions. Here we prove the full interior formula and include the previously excepted curves.

## 1. Passing through curves of zeros

We use the local estimates of the [boundary orders calculation](boundary-orders-in-the-four-field-count.md), denoted by I, and the [common ray calculation](all-boundary-orders-force-simultaneous-singular-points.md), denoted by II. We specify precisely how they apply when the local equations give an actual curve of zeros.

At an interior point translate the origin and use $x+iy=\rho e^{i\theta}$, $\sigma=\log\rho$. Take a basis $F$ adapted to the four orders. In the polar determinant
$$
 D_\rho=\rho^{-\sum m_j}
            \det(F,F_\sigma,F_\theta,F_{\sigma\sigma}-iF_{\sigma\theta}),
$$
the two last derivatives come from differentiating the original fields before removing the row powers. The change back to $Q$ subtracts two turns on a counterclockwise circle, by the square of the conformal derivative. The other factors are real of constant sign. With $M=\operatorname{diag}(m_j)$ the limiting determinant is
$$
 D_0=\det(Y,MY,Z,M^2Y-iMZ),\quad
       Y_j=\sin(m_j\theta+\alpha_j),\quad Z=Y'.                   \tag{4}
$$
Use $Y_j=1$ for $m_j=0$. At each repeated order take the two independent sine and cosine modes. The functions after removal of the row powers are analytic in $\rho,\theta$ down to zero. The limiting determinant is not identically zero. Indeed the four homogeneous harmonic functions are independent, and the nonvanishing argument of [Section 1 of the original count](winding-of-the-four-field-determinant.md#1-interior-signs) applies also with potential zero. Thus we only have finitely many angular zeros to examine.

We give a local assertion in a punctured neighborhood of the center. Away from finitely many disjoint arcs the determinant is nonzero. Along each arc it is a nonzero analytic complex factor times an **even** power of a real analytic defining function, at every positive sufficiently small radius. Its direction therefore has a unique continuous extension across that arc. As the radius tends to zero the limiting change of argument of $D_\rho$ is the change for (4) with these same-direction passages through its angular zeros. Here are the details.

* For four distinct orders, when all $Y_j$ are nonzero a zero of (4) requires $Z=aY+bMY$, by interpolation in I, (6). A single zero entry or two zero entries cannot give a zero of (4), by expansion in the corresponding rows. With three zero entries, $MY$ is proportional to $Y$. These are exactly the two frame cases of I, Section 2, apart from the four-zero case below. They apply with arbitrary constant phases. If there is an order zero, its entry of $Y$ is nonzero and all other entries have positive orders. The same two frames are independent by the Vandermonde determinants in I.
* In the two frame cases, I, (8)–(13), gives an analytic angular coordinate $c$ and an analytic scalar $d_0(\rho)$ at $c=0$. Up to a real factor nonzero after row reduction, the determinant is an invertible real-linear function of $(d_0,c^2)$ plus $o(|d_0|+c^2)$. If $d_0$ is not identically zero this gives a zero-free passage with limiting change zero on intervals shrinking about the exceptional angle. If $d_0$ vanishes identically, the same proof gives a double zero on $c=0$. Indeed the estimates for the first derivatives of $d$ there follow by absorption even for $d_0=0$, since $\rho d_0'=0$. Thus the constant and linear terms in $c$ vanish exactly, and the quotient after division by $c^2$ tends to the nonzero image of $(0,1)$. The analytic division gives the asserted continuation of the direction.
* If all four entries vanish, all orders are positive and distinct. After row signs the leading terms near that angle $\theta_*$ are $\sin(m_j(\theta-\theta_*))$. Apply II, Sections 2–5, which only use these leading terms and the analytic mixed derivatives in polar coordinates. In II, (3), if $b,c,e$ vanish identically, the fields vanish along $\theta=\theta_c(\rho)$. At each $\rho>0$ the determinant is divisible by $(\theta-\theta_c(\rho))^6$ by the local analytic wall calculation in [the original count, Section 2](winding-of-the-four-field-determinant.md#2-at-a-wall-including-zeros-of-3-of-any-order). The division holds analytically down to $\rho=0$ since the coefficients of the five lower derivatives and the value vanish for positive $\rho$. The quotient at the limiting angle is nonzero by the Vandermonde calculation for the four sine modes. This gives the sixth-power passage.
* In the other case of II, (3), the rescaling there gives the polynomial (7) of II. At its real zeros II, (10)–(13), again applies if $d_0$ vanishes identically. In fact the moving-center identity for $(d_1)_u$ and the bound for $(d_1)_t$ still give both derivatives zero at the center by absorption. Thus one divides by $c_1^2$ exactly as above when $d_0=0$ identically. The half-plane argument of II, Section 4, and the two outer intervals of II, Section 5, give net limiting passage zero. The arcs in this case can be parametrized analytically in a positive integer root of $\rho$ and are regular for $\rho>0$.

In each case the limit of the change on the small exceptional interval is understood by first letting $\rho$ tend to zero and then shrinking the interval. On its complement there is ordinary uniform convergence with derivatives. The repeated-order case is verified separately in Section 3.

## 2. Distinct orders in the interior

For four distinct orders let $\mathcal V=\prod_{i<j}(m_j-m_i)$. Divide (4) by $\mathcal V\prod_j Y_j$. Wherever defined, the quotient avoids the positive imaginary axis by I, (6). First suppose no angle has all four $Y_j=0$. Make arbitrarily small phase shifts separating the zeros of the positive-order sines and removing the angular zeros of (4). To see that this is possible, in the first frame case the first variation of $d_0$ tests the last frame coefficient of $\delta(Z-aY-bMY)$. Varying a positive-order phase gives the corresponding coordinate times $-m_j/Y_j$. Three distinct positive orders suffice since the frame's first column $Y$ is nonzero in the remaining coordinate. In the second case the three vanishing sines can be varied independently in $\delta(MY-A Y)$, where $A$ is the order of the nonzero entry. Again the last coefficient can be varied. The displacement of the center has no first-order effect since $d_\theta=0$ there. Avoiding finitely many proper hyperplanes gives the shifts. Section 1, or I, (13) for shifted modes, shows that this does not change the limiting winding.

Use the argument of the quotient in $(-3\pi/2,\pi/2)$. At a zero of the $j$th shifted sine its real part has principal part
$$
                    \frac{-1}{\prod_{\ell\ne j}(m_j-m_\ell)}
                                  \frac1{\theta-\theta_*}
$$
by interpolation, and the imaginary part has at most a simple pole by row expansion. Thus the argument jumps by $-(-1)^{4-j}\pi$. The numerator is continuous and nonzero. Between poles it has the same argument changes as the quotient, whose total change including jumps is zero by periodicity. Counting $2m_j$ poles in each row gives $m_2-m_1+m_4-m_3$ turns of (4).

If all entries vanish at one angle, rotate it to zero and change row signs. The full circle is two copies of the unshifted semicircle, up to a real sign. By II, Sections 1 and 5, each gives $\pi(m_2-m_1+m_4-m_3)$ radians in the polar determinant, with all intermediate shared rays handled as in Section 1. The limiting direction is the same on both sides at the ends by the sixth power there. Thus we get the same answer.

## 3. A repeated order

Take the pair of order $n>0$ first. Use an angular rotation of those two rows **after differentiation**, preserving determinants, so that their entries in $Y$ are $1,0$ and in $Z$ are $0,n$. Write $l\le h_0$ for the other two orders, $s,t$ for their two entries of $Y$, and $s',t'$ for the corresponding entries of $Z$. Subtract $nY$ from the second column, and subtract $n$ times the original second column and add $inZ$ to the fourth. Expansion gives
$$
      D_0=-n(l-n)(h_0-n)
             \big((h_0-l)st-i(st'-ts')\big).                      \tag{5}
$$
If $l=h_0$, the final Wronskian is constant nonzero. Otherwise the only zeros are simultaneous zeros of $s,t$, hence require $l>0$. At each such angle use a **fixed** row rotation chosen at the angle. Then $Y$ has just one nonzero entry. The second frame of I, (11), works since $Y,Z,MZ,M^2Z$ are independent by the distinct orders $n,l,h_0$ on the three vanishing entries. This is exactly the independence required in I, (9)–(13). Section 1 therefore applies. Shifting the phase of $s$ separates its zeros from those of $t$ without extra turns, by the same frame estimate for pure modes, or directly by (5).

For $l<h_0$ divide the parentheses in (5) by $st$. The real part is strictly positive. The argument in $(-\pi/2,\pi/2)$ jumps by $-\pi$ at zeros of $t$ and by $\pi$ at zeros of $s$. There are $2h_0$ and $2l$ such zeros, respectively. Thus (5) gives $h_0-l$ turns, valid also for equal orders. This is $m_2-m_1+m_4-m_3$ in all three possible positions of the repeated pair.

## 4. Adding the counts

By Sections 1–3 each point has a punctured neighborhood in which the direction of $Q$ is defined by continuity across every arc of zeros. On overlapping neighborhoods these continuations agree since the complement of the zeros is dense. The points at which the direction fails to extend form a locally finite set. The winding on any sufficiently small positive circle centered at $p$ is an integer independent of its radius. The limiting calculation, subtracting the two turns of the polar chart, gives exactly $e(p)$. In particular $e(p)=0$ wherever the direction extends. Removing small disks about the finitely many exceptional points in a compact region and adding the boundary windings proves the interior theorem, including when some failed extensions have index zero.

Near a Dirichlet wall use I and II with the even divisions of Section 1. At the two tangent directions to the wall the sixth power of the analytic defining function is removed as in II, Section 6. Thus in a sufficiently small interior collar the direction now extends even through curves of rank loss. In the calculation of II the only previous stops were precisely the identically zero cases treated in Section 1. Each passage contributes zero extra turn. Consequently the oriented winding on the interior approximations is the right side of (2), including the corner correction by II, Section 6. Compactness after collar removal and the interior theorem give (2).

**What worked.** The two equal orders reduce the leading determinant to (5). The even powers at ordinary points of a curve of zeros let one count isolated contributions without assuming isolated zeros.

**What did not suffice.** The equality allows a finite collection of negative contributions. It does not rule out the fields of two physical incident waves in a general region. In the [numerical checks](check_interior_orders.py) the perturbed $(1,2,4,4)$ example gave winding zero at radius $0.063$ and $-1$ on both smaller test circles. The local formula applies on sufficiently small circles, with no uniform radius asserted. These checks use harmonic polynomials to test the local computations, independently of the scattering hypothesis.

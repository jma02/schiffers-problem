# Three real fields suffice for the forced circle argument

Use the plane at $k=1$ and the [radii $a,b$ of orders 1 and 20](two-prescribed-annulus.md). As in the [forced circle theorem](a-forced-circle-at-the-crossing.md) compare the two sound-soft obstacles
$$
                       K_n\cup C_n,\qquad W_n\cup C_n
$$
in a fixed ball, with $C^2$ walls and connected exteriors. The two central radial graphs converge in $C^2$ to the circles of radii $a,b$, respectively. All common material lies in $|x|\ge b+\delta$ for fixed $\delta>0$. Take distinct prescribed directions $d_{1,n},d_{2,n}$, now allowed also to approach or equal an opposite pair. Suppose both complete complex far fields agree between the two obstacles for all $n$.

**Theorem.** Suppose on a subsequence the two directions have limits and the scattered fields for the smaller obstacle converge in the far exterior. If the limiting directions are opposite, assume that **at least one of the two limiting scattered fields is nonzero**. Then on this subsequence
$$
           \sup_{|x|=b^2/a}\operatorname{dist}(x,C_n)\to0.         \tag{1}
$$
In every Hausdorff limit of the common material along this subsequence, all rays have first hit radius at most $b^2/a$, and that radius equals $b^2/a$ except at countably many angles. Moreover the three conclusions of the [inner arc theorem](continuation-across-one-inner-arc.md) hold, including the impossibility of uniform analyticity on any fixed arc of the inner wall.

**Consequence.** In this separated circular limit, if the inner walls are uniformly analytic on one fixed arc, an exact two-wave match along a sequence forces
$$
             |d_{1,n}+d_{2,n}|\to0,\qquad
                    \|u^\infty_{j,n}\|_\infty\to0\quad (j=1,2),   \tag{2}
$$
where $u^\infty_{j,n}$ are the two common patterns. The same conclusion holds if the common material avoids a fixed open disk meeting the circle $|x|=b^2/a$. Thus an arbitrarily chosen **single** one of the two patterns bounded away from zero suffices for eventual distinction in either case. In particular it is no longer necessary to impose a condition on the scattering of every real standing wave.

For the consequence, the [uniform exterior estimate](unrestricted-planar-enclosure.md), interior estimates and the outgoing representation on a fixed large circle give smooth subsequential convergence on compact sets in the far exterior, and uniform convergence of the far fields on the unit circle. Zero outgoing limit is equivalent to zero limiting pattern. Apply the theorem to subsequences. The case of coincident limiting directions was proved by angular divided differences in Section 1 of the inner arc theorem.

## 1. The three real rows

Only the opposite limit needs proof. The limiting real span of the real and imaginary parts of the two total fields in the far exterior has dimension at least three. Indeed the kernel of the map sending complex coefficients $\alpha,\beta$ to the real part of the incident combination has real dimension two, with $\beta=-\bar\alpha$. The real kernel for the total fields lies in it by the decay of the outgoing corrections. For an element of this kernel the outgoing combination has real part zero, so is also incoming and hence zero. If the total kernel had real dimension two, taking $\alpha=1,i$ would make both outgoing fields zero.

Pick a fixed three-dimensional real coefficient space with injective map to the limiting real fields. Each nonzero row on it, even with varying coefficients normalized to unit length and a convergent subsequence, has a nonzero smooth limit in the far exterior. Use these three rows to obtain an orthonormal basis on the moving gap. This is possible by continuation from the gap. The component count and doubling of the [fluid disk estimate](planar-doubling-along-fluid-paths.md), Sections 1–4, apply after any invertible change of basis, by first renormalizing the coefficients back in that fixed space. Exactly as in Section 1 of the forced circle proof the three rows converge along a subsequence on compact sets of the limiting fluid accessible from the gap, and up to the moving inner boundary in $C^1$. The argument excluding a passage to infinity uses a single original complex wave and still applies. Thus we can assume a nonempty Hausdorff limit and finite first hit radii.

The three limiting gap functions are independent by strong compactness of their orthonormal restrictions extended by zero. They are linear combinations of the four real circular modes
$$
             Z_j(s)\cos(j\theta),\quad Z_j(s)\sin(j\theta),
                                      \qquad j=1,20,              \tag{3}
$$
with the normalization in Section 1 of the forced circle proof. Use a fixed invertible real change of rows to write them as an orthogonal projection $P$ of the four entries onto a real three-space with an orthonormal basis there. Denote its unit kernel vector by $N$. Below the same projection is extended complex linearly.

There are two issues. Two complex columns can be independent in the three rows but cannot give an injection from four real parameters. Section 2 replaces the area estimate that used this injection. We must also check that the projected limiting value stays outside the complex column space for sufficiently many rays. Section 3 treats the projection, allowing both radius and angle to vary.

## 2. Area from flux around a loop

We prove a replacement for (18) in Section 4 of the [forced circle proof](a-forced-circle-at-the-crossing.md). This step applies to any number of real rows. Use the hypotheses and notation of (6) there on a lift, in particular
$$
   \partial_z U=A+B\tau',\qquad
   |X'|+|\tau'|\le C(1+|\partial_z U|).
$$
Here $U$ consists of the actual real fields, $X$ is the state, and $A,B$ are uniformly Lipschitz in position and state in the chosen chart. In the one- and two-column formulas this follows from bounded trial derivatives on smaller bidisks and the known histories evaluated in fixed open patches. We require full **complex** column rank and
$$
               V\notin\operatorname{ran}_{\mathbb C} B_*           \tag{4}
$$
at the reference, with $V$ the limiting real value. Shrink the chart so that the distance of $V$ from each such column space stays bounded below. We do not require injectivity of $t\mapsto\Re(B_*t)$.

The barrier and cutoff arguments of Sections 3–4 of the forced circle proof through inequality (17) there only use the complex rank and (4). In particular the positive quadratic estimate follows from injectivity of projection perpendicular to $V$ on the complex column space. For three rows use two real projections perpendicular to $V$ instead of three, retaining the upper bounds with 3 in them. On the positive set of the function $H$ in (16) there, $|U-V|<D$, where $D$ is as small as needed, and a lift is available with fixed room in the chart. Write
$$
                   \Lambda^2=L^2+|\nabla U|^2,\qquad L\ge1 .
$$
Consider any smooth simple closed curve $\Gamma$ in this positive set, of length $l=\int_\Gamma\Lambda\,ds$. We claim, for a constant independent of $L,n$,
$$
                \left|\int_\Gamma\partial_\nu U\,ds\right|
                                                       \le C l^2. \tag{5}
$$
The normal here points out of the bounded interior of the curve. If $l$ exceeds a fixed small constant, the bound by $l$ suffices. Otherwise continue a positive starting lift around the curve. It need not remain positive, but stays in the chart by the derivative bound, with state and position varying by at most $Cl$. Freeze $A,B$ at their initial values $A_0,B_0$. Since $\int_\Gamma dz=0$ and $\int_\Gamma |\tau'|\,ds\le Cl$, on the positively oriented curve we have
$$
    \frac i2\int_\Gamma\partial_\nu U\,ds
       =\int_\Gamma\partial_z U\,dz
       = B_0\int_\Gamma \tau'\,dz+O(l^2).                         \tag{6}
$$
The first equality uses the single-valued real fields and $\int_\Gamma dU=0$. The last integral of $\tau'$ need not vanish.

To estimate the same flux by comparison, let $G$ be the fluid inside the curve. The whole interior fits in a disk of radius $l$ about a point of the curve and can contain material, which is disjoint from $\Gamma$. On $\Gamma$ we have
$$
       u_0=V\cdot U/|V|^2\ge1/2,\qquad |U-Vu_0|\le C D u_0 .
$$
These inequalities with $u_0\ge0$ in place of $u_0\ge1/2$ hold in $G$, using componentwise comparison and zero traces on the material. The maximum principle for $\Delta+1$ holds there since the enclosing small disk has first eigenvalue above one. Also $u_0\le C$ inside by comparison with a fixed multiple of $\cos(x_1-x_1^0)$ centered at the disk center $x^0$. The inequalities pass to derivatives into the fluid from the material. Thus for $m$ the integral of this inward-to-fluid derivative of $u_0$ on the material in the interior, $m\ge0$, and Green's formula gives
$$
                \int_\Gamma\partial_\nu U\,ds
                         =mV+O(Dm)+O(l^2).
$$
The area error is the integral of $-U$ over $G$. By (6), the distance of this flux to the complex range of $B_0$ is $O(l^2)$. The uniform separation in (4) now gives $m\le Cl^2$ after choosing $D$ small, proving (5).

For any smoothly bounded subdomain $T$ compactly contained in the positive set, integrate by parts:
$$
          \int_T |\nabla U|^2
             =\int_T |U|^2+\int_{\partial T}U\cdot\partial_\nu U .
$$
On each boundary curve subtract one value of $U$ in the boundary integrand. The resulting integral costs at most $l^2$ by oscillation and the removed term costs $Cl^2$ by (5), irrespective of orientation. The area term and $L^2|T|$ are bounded by the squared metric perimeter by the planar isoperimetric inequality. Therefore
$$
                  \int_T\Lambda^2\le C
                               \left(\int_{\partial T}\Lambda\,ds\right)^2 .
                                                                    \tag{7}
$$
With $L=10t/s$ this is exactly the input for coarea in Section 4 of the forced circle proof. It gives the same lower area bound $ct^2$ on each of at least $c'/t$ disjoint balls, against the upper bound $Ct^2+o(1)$ on their union. Thus the same conclusion about the two accessible signs holds with only (4) and full complex column rank.

## 3. Projection of the circular modes

At each angle $\theta$ rotate the two real pairs in (3) by $-j\theta$ in their respective planes. List the two cosine entries first and the two sine entries last. The kernel vector in these coordinates is $(n_c,n_s)$ with
$$
 n_{c,j}=N_{j,1}\cos(j\theta)+N_{j,2}\sin(j\theta),\qquad
 n_{s,j}=-N_{j,1}\sin(j\theta)+N_{j,2}\cos(j\theta).
$$
Write $q_{j,d}=Z'_j(d)$ and $z_*=b^2/a$. At radius $r>b$ put $x=\log(r/b)$, $y=\log(r/z_*)$. The unprojected value and columns of Section 2 of the forced circle proof are
$$
   V^0=(Z,0),\quad Z=(Z_1(r),Z_{20}(r))^T,\quad
   Q_b=(C_b,-iS_b),\qquad Q_a=(C_a,-iS_a),
$$
where
$$
 \begin{aligned}
  C_{b,j}&=q_{j,b}\cosh(jx),& S_{b,j}&=q_{j,b}\sinh(jx),\\
  C_{a,j}&=q_{j,a}\cosh(jy),& S_{a,j}&=q_{j,a}\sinh(jy).
 \end{aligned}
$$
All column entries here are rational functions of $r$ with fixed real or complex coefficients. This assertion concerns $Q_b,Q_a$, not $Z$. Write $C=(C_b,C_a)$ and $S=(S_b,S_a)$. The derivative ratios $q_{j,a}/q_{j,b}$ have opposite signs at the two orders. Thus $C$ is invertible for $r\ge z_*$ and $S$ for $r>z_*$. Recall from the [radial check](weak-obstacles-at-every-exterior-radius.md), Section 2, that $Z$ never vanishes as a vector for $r>b$ and that $V^0$ is outside the unprojected column space, using just $Q_b$ before the transition and both columns afterwards.

We claim that, outside a **finite set of angles** depending on $N$, for every radius in the fixed range $[b+\delta,R]$ containing all first hits, the following hold.

* For $r\le z_*$ the column $P Q_b$ is nonzero and $P V^0$ is outside its complex line.
* For $r>z_*$ the projected pair is complex independent and $P V^0$ is outside its complex span.

Here $P$ is understood in the rotated coordinates. The one-column statement at equality concerns the case of an available continuation across the inner arc.

Independence is immediate since these complex column spaces contain no nonzero real vector before projection. For one column use its nonzero real cosine and imaginary sine parts, and for two use the invertibility of both $C,S$. If instead the value test fails, $N$ in the rotated coordinates must be in the complex span of the value and the specified columns, by the unprojected value test. For $r>z_*$ write
$$
                  n_c=\alpha Z+Cw,\qquad n_s=-iSw.
$$
Since $n_s$ is real, $w$ is purely imaginary. Taking real and imaginary parts shows that $n_c$ is parallel to $Z$, and $n_s$ is parallel to $S C^{-1}Z$. For one column the same reasoning shows $n_c$ parallel to $Z$ and $n_s$ parallel to $S_b$. Angles with $n_c=0$ are finite and may be discarded. Thus, writing $\det(u,v)$ for the two-by-two determinant, failure requires
$$
 \begin{aligned}
  0&=n_{c,1} Z_{20}(r)-n_{c,20} Z_1(r),\\
  0&=
  \begin{cases}
     \det(n_s,S_b),& r\le z_*,\\
     \det(n_s,S C^{-1}n_c),& r>z_* .
  \end{cases}                                                    \tag{8}
 \end{aligned}
$$

For each fixed radius in the respective range the second line is a nonzero trigonometric polynomial. In the first case the two components of $S_b$ are nonzero and the frequencies are different. In the second put $M=S C^{-1}$. Both off-diagonal entries are nonzero, since within each row the ratios of sine to cosine in the two columns are $\tanh(jx)$ and $\tanh(jy)$ and $x\ne y$. In $\det(n_s,Mn_c)$ the frequencies 2 and 40 come only from $M_{21} n_{s,1}n_{c,1}$ and $-M_{12} n_{s,20}n_{c,20}$ respectively. At least one occurs. Cross terms have frequencies 19 and 21.

To exclude a continuum of **varying** radii satisfying (8), replace $e^{i\theta}$ by $t$ in the trigonometric polynomials. Write $p(t),q(t)$ for $n_{c,1},n_{c,20}$ after clearing a common Laurent denominator and canceling all common polynomial factors. Exclude the finitely many angles removed in doing so. When one entry is identically zero use the constant coprime pair $(1,0)$ or $(0,1)$ as appropriate. For either case let $D(t,r)$ be the second line of (8) with negative powers and rational denominators cleared. It is a nonzero polynomial. Over the field of rational functions in $r$, the polynomials $D(t,r)$ and $p(t)Y-q(t)$ in $t$ have no common root when $Y$ is an indeterminate. Indeed a root of $D$ is algebraic over that field and cannot annul the other polynomial for transcendental $Y$, by coprimality. Equivalently the Euclidean algorithm, with denominators cleared, gives
$$
         A(t,r,Y)D(t,r)+B(t,r,Y)(p(t)Y-q(t))=H(r,Y)              \tag{9}
$$
with polynomial coefficients and $H$ not identically zero.

The ratio $Z_{20}/Z_1$ satisfies no polynomial identity over rational functions of $r$. Otherwise take a nonzero identity of degree $h$ in the ratio, clear the powers of $Z_1$, and continue by real analyticity to all $r>b$. At the infinitely many zeros of $Z_1$ there, $Z_{20}$ is nonzero by the radial check. The leading polynomial coefficient must vanish at infinitely many points, impossible. The zeros of $Z_1$ go to infinity by the radial phase estimate in the same check. Consequently $Z_1^h H(r,Z_{20}/Z_1)$ with $h=\deg_Y H$ extends to a nonzero real analytic function of $r>0$ (possibly complex valued). Its zeros in the fixed compact range are finite. Add the finitely many radii there with $Z_1=0$. At each remaining candidate radius from this finite list the second line of (8) gives only finitely many angles. This proves the claim.

## 4. Applying the argument on the remaining rays

We detail why the continuation up to any one preterminal mark is available after the projection. At the outer wall $r=b$ the sole reference derivative $Q_b$ is real in the rotated basis. Discard the finitely many angles at which its projection vanishes. Indeed this requires $n_s=0$. At the transition $r=z_*$ the real vectors in the complex span of the two columns are exactly the real multiples of $Q_a$, since $S_a=0$, $S_b\ne0$ and $C$ is invertible. Discard the same angles with $n_s=0$. Hence the projected pair is independent there. This also gives independence at the inner edge in the [inner-wall continuation](continuation-through-the-inner-wall.md), equation (3). The two derivatives there are the real inner column and the outer column with exponential parameter $\log(a/b)$ instead of $\log(b/a)$, giving the conjugate span. The projection is real.

Along an individual radial segment the outer zero before transition is a simple zero in at least one projected row at every point. Indeed at intermediate radii $s$ its derivative in the second coordinate is a nonzero scalar times $P Q_b$ with $\log(s/b)$ as parameter. For $s\ne b$ this vector is nonzero even for negative parameter, by the cosine and sine parts. Start at the wall and cover the segment by finitely many simple-root neighborhoods. At a change of row, on the overlap the old common root is the unique nearby root of the new row. The other rows persist by holomorphic uniqueness. If the segment goes beyond $z_*$, apply the inner-wall continuation using a nonzero two-row minor at the edge as just checked. The other row continues by its linear equation there. After the switch the projected pair stays independent for all $s>z_*$, so ordinary continuation in (11) of the forced circle proof along compact segments uses finitely many nonsingular minors in the same way. This gives the starting histories and the estimates (6) of that proof. No estimate uniform to the actual material is needed for the individual preterminal marks.

Let $r(\theta)$ denote the first hit radius. If $r>z_*$ anywhere, it is so on an interval by lower semicontinuity. Choose a continuity point there outside the finite exceptional angles, as in Section 5 of the forced circle proof. At this hit the projected test (4) holds. All coefficients needed near the earlier point $(a/b)^2r$ have a fixed open patch by clearance along the continuity ray. Therefore a common chart and common finite list of rows and levels are available on arbitrarily many close rays. Sections 1 and 3–4 of that proof with (7) here give both signs of an excursion on every selected ray for some member of the list, contradicting the component count and planar separation. Hence $r\le z_*$ everywhere.

On any closed angular interval avoiding the finite exceptions there are only finitely many distinct angles with $r\le z_*-\epsilon$, for each $\epsilon>0$. Otherwise choose the smallest cluster radius on that interval from such distinct angles. The one-column test holds at every candidate cluster point by Section 3 here. The vertical coordinate near that point lies in a compact part of the open gap. For a common initial sector just below the cluster radius, only finitely many earlier hits need to be avoided on the interval, by minimality. Thus the second selection argument of Section 5 of the forced circle proof applies, choosing rays from inside the interval if the limiting angle is an endpoint. It gives the same contradiction. A countable cover of the complement of the exceptional angles by such intervals proves the stated countability. Closedness of the limit gives the whole circle, and Hausdorff compactness gives (1).

Finally a bounded analytic inner arc would extend the vertical histories of the three rows by equation (3) of the [inner arc proof](continuation-across-one-inner-arc.md). Choose a ray with $r=z_*$ on that arc outside the exceptional angles and use the projected **one-column** test at equality. As there, a common sector before the hit and arbitrarily many nearby rays with this same first radius give a contradiction. This proves the inner wall assertion. The assertions there for a single normalized field use only compactness in the gap, simplicity of each radial zero and the sign-change calculation. They hold for any member of the full real span, even outside the three rows chosen for the exterior estimate.

**What worked.** The flux around a small loop is almost in the complex column space by the continued zero equations. Comparison on the enclosed fluid forces that flux near the real line of the limiting value. Their separation yields the area estimate in three rows. A polynomial elimination in the angle and radius then shows exactly why losing one real field can affect only finitely many angles in the rank test.

**What remains.** If both opposite waves have scattered fields tending to zero, the exterior argument only supplies two independent real rows. At a general $C^2$ inner wall the transition at $b^2/a$ still needs continuation without the uniform arc hypothesis. The results concern the specified limiting central shapes.

[Checks](check_three_rows.py) illustrate the flux identities, the two off-diagonal coefficients and the elimination of a varying angle. These are checks of the calculations, not a test for all obstacles.

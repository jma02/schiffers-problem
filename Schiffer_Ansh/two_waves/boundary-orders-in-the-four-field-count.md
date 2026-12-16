# Boundary vanishing orders in the four-field count

Use the setting of [the winding theorem](winding-of-the-four-field-determinant.md). Thus $C$ is a bounded connected planar fluid region with $h$ holes and disjoint regular analytic Jordan boundaries, and $f$ is a column of four independent real Helmholtz solutions, analytic through these boundaries and zero there. For the two prescribed plane waves take the real and imaginary parts of both total fields on a region of disagreement, including for opposite incidences. Put
$$
     r_f=\operatorname{rank}_{\mathbb R}(f,f_x,f_y),\qquad
     Q=\det(f,f_x,f_y,f_{xx}-i f_{xy}).
$$

At a boundary point $p$ there are four distinct possible vanishing orders for nonzero real combinations,
$$
                        m_1<m_2<m_3<m_4 .
$$
Indeed in a conformal coordinate $z$ centered at $p$ with the fluid above the real axis, the first nonzero term is a harmonic homogeneous polynomial vanishing on the real axis, a multiple of $\Im z^m$. Successive elimination gives a real basis with these four leading terms. The orders equal one plus the four vanishing orders of the normal derivatives on the rim. Almost everywhere on a rim they are $1,2,3,4$. The only exceptions are at zeros of the analytic Wronskian of the four normal derivatives, a finite set by [Section 2 of the winding theorem](winding-of-the-four-field-determinant.md#2-at-a-wall-including-zeros-of-3-of-any-order).

**Theorem.** Suppose at every boundary point
$$
                       \gcd(m_1,m_2,m_3,m_4)=1 .                  \tag{1}
$$
In particular this holds if at every point some normal derivative is nonzero. Either $r_f\le2$ on an analytic arc in $C$ ending at a boundary point, or $Q$ has a zero-free open collar inside $C$ and its winding on the oriented inner approximations of the boundary is
$$
       -2(1-h)-\tfrac12\sum_{p\in\partial C}
                            (m_2-m_1-1+m_4-m_3-1).                \tag{2}
$$
Only finitely many terms are nonzero. In (2) the region is on the left. As in the winding theorem, negative winding forces an interior point with $r_f\le2$. The interior counting formula there holds with this sum in place of the boundary Wronskian count, under the same two local models at the points with $r_f\le2$.

**Corollary.** In every simply connected region as above satisfying (1), two independent real combinations of the fields have simultaneous singular zeros at some interior point. There is no rank hypothesis on the triple of boundary derivative vectors used in the earlier theorem. The same assertion holds in an annulus if there is a gap of at least two between $m_1,m_2$ or between $m_3,m_4$ at any boundary point.

Even without (1), in the simply connected case there is a simultaneous singular point inside or a combination has **at least five nodal domains** in $C$. Indeed failure of (1) gives $m_4\ge8$. A combination with that leading term has $m_4$ alternating sign sectors inside the wall at that point. To check the count, mark the sectors on a small interior semicircle. In each represented nodal domain join its marks by an embedded tree of strict sign. Draw short disjoint spokes through the sectors from the boundary point to the trees, stopping at first contact, using the local nodal arcs. One may equivalently use a still smaller semicircle disjoint from the trees and continue along the sectors to the original marks. Contract each tree to a vertex. The resulting bipartite plane graph has $m_4$ edges, one central vertex and one vertex per represented domain. Consecutive spokes have opposite signs including the last and first for even $m_4$. For odd $m_4$ omit the last spoke. With $2l=2\lfloor m_4/2\rfloor$ remaining spokes and only their represented domains retained, each face has length at least four. Two parallel edges bounding a two-sided face would be consecutive at the center and have the same sign, and a doubled bridge cannot bound a face by itself when the center has degree $2l\ge8$. Euler's formula now gives at least $l+1\ge5$ represented domains. In that alternative Faber–Krahn gives $k^2|C|\ge5\pi j_{0,1}^2$ with $j_{0,1}$ the first positive zero of $J_0$.

## 1. The local count and a difficulty with the leading terms

At a boundary point with unusual orders we calculate the change of argument on a small upper semicircle in the flattened coordinate, going **counterclockwise** for the local calculation. The desired change as its radius goes to zero is
$$
                      \pi(m_2-m_1+m_4-m_3-2).                     \tag{3}
$$
If instead a curve of rank loss enters the fluid we need no count there. As in (7)–(9) of the winding theorem, the determinant in the flat chart is multiplied under conformal substitution by a positive factor times the square of the complex derivative. It is divisible by the sixth power of the height and, after this division, its boundary value is $-i/9$ times the Wronskian of the four normal derivatives in the flat coordinate. These identities used no rank assumption. The Wronskian has order $\sum_j m_j-10$ by the leading Vandermonde determinant. Thus after factoring out that sixth power, the leading homogeneous term is nonzero at the two ends of the unit semicircle. In particular all limiting arguments near these ends can be taken after this real division.

Write $z=e^{\sigma+i\theta}$, $\rho=e^\sigma$, $0<\theta<\pi$, and let $F$ be the four solutions in these coordinates, after choosing the basis just described. They satisfy
$$
                 F_{\sigma\sigma}+F_{\theta\theta}=-P F
$$
with $P$ real analytic in $\rho,\theta$ down to $\rho=0$. Let $M=\operatorname{diag}(m_1,\ldots,m_4)$. For each column below we can remove the factor $\rho^M$ on the left **after** taking derivatives. The resulting columns are analytic in $\rho,\theta$ with limits
$$
      F\ \leadsto\ Y=(\sin m_j\theta)_j,\qquad
      F_\theta\ \leadsto\ Z=(m_j\cos m_j\theta)_j .
$$
Each $\sigma$ derivative on an original column acts on its reduced column by $M+\rho\partial_\rho$. Consequently the determinant
$$
     \det(F,F_\sigma,F_\theta,F_{\sigma\sigma}-i F_{\sigma\theta})   \tag{4}
$$
divided by $\rho^{\sum m_j}$ tends to
$$
                 D=\det(Y,MY,Z,M^2Y-iMZ).                          \tag{5}
$$
To return from (4) to the flat chart we must subtract $2\pi$ from the counterclockwise change of argument due to the square of the derivative $e^{\sigma+i\theta}$.

Even when (1) holds, (5) can vanish in $0<\theta<\pi$, for instance for $(1,2,4,6)$ at $\pi/2$. We must justify passing these angles. The following classification applies also to phase shifts, replacing $m_j\theta$ by $m_j\theta+\alpha_j$ in both $Y$ and $Z$.

* If all entries of $Y$ are nonzero, interpolate $p_j=Z_j/Y_j$ by the polynomial $\sum_{l=0}^3 a_l m^l$ of degree at most three at the four $m_j$. Put $\mathcal V=\prod_{i<j}(m_j-m_i)>0$. Then
$$
     \frac{D}{\mathcal V\prod Y_j}
                    =-a_3-i\,\frac{\det(1,m,p,mp)}{\mathcal V},    \tag{6}
$$
where $1,m,p,mp$ denote columns of their values at the four indices. When $a_3=0$ the last real quotient is $a_2^2$. Thus (5) vanishes exactly when $Z=aY+bMY$ for real $a,b$.
* With one zero entry of $Y$ the real determinant in (5) is nonzero by expansion in that row. With two zero entries the imaginary determinant is nonzero since the two corresponding rows of $(Z,MZ)$ are independent and so are the remaining two rows of $(Y,MY)$.
* With three zero entries, $MY$ is proportional to $Y$ and (5) vanishes. Four zero entries cannot occur for the unshifted phases in $0<\theta<\pi$ under (1).

The exceptional interior angles of the unshifted model are finite by analyticity and the nonzero leading behavior at the endpoints.

## 2. Passing an exceptional interior angle

We compare (4) near each exceptional angle with a small shift of the phases in (5). For the latter the calculation below is identical with $F_j=\rho^{m_j}\sin(m_j\theta+\alpha_j)$ and $P=0$, the shift constant under $\sigma$ differentiation. Frame coefficients are always computed before removing the row factors, or equivalently after removing the same row factors from every column. Hence their $\sigma$ derivatives are $\rho\partial_\rho$ on the coefficients, with no additional $M$.

There are two cases. We use a fourth column $L=\rho^M L_0$ with a suitable constant real $L_0$, chosen so the reduced frame is nonsingular at the limiting angle. Write $[\,\cdot\,]_3,[\,\cdot\,]_4$ for the last two coefficients in the frame.

**Case 1.** All entries of $Y$ are nonzero and $Z=aY+bMY$. Use the frame
$$
          (F,F_\sigma,X,L),\qquad X=F_{\sigma\sigma},
      \qquad F_\theta=A F+B F_\sigma+c X+d L .                    \tag{7}
$$
Its first three limiting members $Y,MY,M^2Y$ are independent. At the center of the limiting model $c=d=0$, $B=b$. Differentiating in $\theta$ and using the equation gives at that center $c_\theta=-(1+b^2)$, $d_\theta=0$, since $F_{\sigma\theta}$ there has reduced limit $aMY+bM^2Y$. Put $H=F_{\sigma\theta}$. Then (4) divided by the frame determinant equals
$$
                    -d-i\big(c[H]_4-d[H]_3\big).                  \tag{8}
$$
In particular
$$
          [H]_4=d_\sigma+\gamma d+c[X_\sigma]_4,\qquad
              [X_\sigma]_4\longrightarrow p_0\ne0                \tag{9}
$$
by differentiating (7) in $\sigma$. Here and below $\gamma$ is a bounded analytic coefficient. Nonvanishing follows from independence of $M^3Y$ of $Y,MY,M^2Y$. At points with $c=0$, differentiation of (7) in $\theta$ gives
$$
                             d_\theta=-B[H]_4.                    \tag{10}
$$

**Case 2.** Three entries of $Y$ vanish. Use
$$
        (F,F_\theta,X,L),\qquad X=F_{\sigma\theta},
          \qquad F_\sigma=A F+B F_\theta+c X+d L.                 \tag{11}
$$
The limiting first three members are $Y,Z,MZ$ and are independent. At the center $B=c=d=0$, and differentiation in $\theta$ gives $c_\theta=1$, $d_\theta=0$. Now let $H=F_{\sigma\sigma}$. Up to the constant sign from exchanging the middle two columns, (4) divided by the frame determinant equals
$$
                         c[H]_4-d[H]_3+i d .                       \tag{12}
$$
Again (9) holds, now by (11) and independence of $M^2 Z$ of $Y,Z,MZ$. On $c=0$ the equation gives $d_\theta=B[H]_4$.

**Common estimate.** Use $c$ as local angular coordinate at fixed $\rho$. Denote the angle for $c=0$ by $\theta_0(\rho)$ and put $d_0(\rho)=d(\rho,\theta_0(\rho))$. These are analytic at zero by the implicit function theorem. If $d_0$ vanishes identically, (7) or (11) gives the claimed arc of rank loss, parametrized by $\rho e^{i\theta_0(\rho)}$. Otherwise $d_0\ne0$ for all sufficiently small positive $\rho$ and
$$
        \left|\rho\frac{d}{d\rho}d_0\right|\le C |d_0|,\qquad
               \rho\frac{d}{d\rho}\theta_0=O(\rho).
$$
By (9), (10) or its counterpart in Case 2, on $c=0$ we have $|d_\theta|\le C(|d_\sigma|+|d_0|)$. Since $d_\sigma=\rho\,d d_0/d\rho-(\rho\,d\theta_0/d\rho)d_\theta$ there, absorption gives $|d_\sigma|+|d_\theta|\le C|d_0|$ there. For shifted pure modes with sufficiently small shifts these same bounds hold on $c=0$ with $d_\sigma=0$, even as the shifts go to zero.

By Taylor expansion, uniformly as the parameters and $c$ approach their limiting values,
$$
    d=d_0+\gamma_0 c^2+o(|d_0|+c^2),\qquad
    c[H]_4=p_0 c^2+o(|d_0|+c^2),                                 \tag{13}
$$
where $\gamma_0$ is half the limiting second derivative in $c$. Indeed the linear coefficient of $d$ is $O(|d_0|)$. In (9) the variation of $d_\sigma$ from $c=0$ is $O(\rho |c|)$ by analyticity, or zero for shifted pure modes. The constants $p_0,\gamma_0$ are the same for the two limits.

Thus (8) or (12) is an invertible real linear function of $(d_0,c^2)$ plus $o(|d_0|+c^2)$. The determinant of this linear function has magnitude $|p_0|$. For all sufficiently small nonzero $d_0$ the expression is nonzero throughout a small interval. Its change of argument across that interval tends to zero as we first let $\rho\to0$ and then shrink the interval about the exceptional angle, in the sense that the upper limit of its absolute value tends to zero. Indeed the relative error can be made arbitrarily small. The leading expression traces a straight segment and retraces it on $-c_*\le c\le c_*$. With fixed angular endpoints equally close to the exceptional angle, both limiting endpoint vectors point in the same direction as the image of $(0,1)$, and the same conclusion holds. The frame determinant is real and has constant sign. This proves that the passage contributes no extra turn, also for shifted pure modes as their shifts go to zero with $d_0\ne0$.

## 3. Computing the change of argument

We may therefore compute it using small phase shifts on $[\epsilon,\pi-\epsilon]$, taking the shifts to zero first and then $\epsilon$ to zero. The actual unshifted fields have uniformly negligible endpoint contributions as $\epsilon\to0$ by the division by the sixth power of height in Section 1. Away from the finitely many exceptional angles all limits of argument changes on closed subintervals follow from uniform convergence to nonzero functions.

Here is how to choose the shifts. In Case 1 the first variation of $d_0$ at zero shift is the fourth frame coefficient of the variation of $Z-aY-bMY$. The angular shift of the center has no first order effect since $d_\theta=0$. In row $j$ the derivative in $\alpha_j$ is $-m_j/\sin(m_j\theta)$, nonzero. In Case 2 use the variation of $MY-A Y$ at the center, where $A$ is the exponent of the one nonzero sine. Varying the other three phases spans the other three coordinate directions, so the fourth frame coefficient can be varied here too. Thus each condition of zero first variation excludes one proper linear hyperplane of shift directions. Choose one direction avoiding them all, and also making the shifts divided by the respective $m_j$ distinct to separate simultaneous sine zeros. Scale it by positive scalars tending to zero. By Section 2, (5) has no zeros on the truncated interval for these small shifts. On that interval each shifted sine has exactly $m_j-1$ zeros for small $\epsilon$ and sufficiently small shifts.

The quotient in (6) avoids the nonnegative imaginary axis wherever defined. Give it the argument in $(-3\pi/2,\pi/2)$. At a zero of the $j$th sine, the real part has a simple pole with leading term
$$
         -\frac{1}{\prod_{l\ne j}(m_j-m_l)}
                                \frac{1}{\theta-\theta_*}.
$$
This follows from interpolation and $p_j=m_j\cot(m_j\theta+\alpha_j)$. The imaginary part has at most a simple pole since the determinant in (6) is linear in each row. Just before the pole the sign of the real part is $\varepsilon_j=(-1)^{4-j}$. The argument in the chosen interval has jump $-\varepsilon_j\pi$. The numerator (5) is continuous and nonzero. Between poles its change of argument equals that of the quotient, since the denominator is real. Hence its total change equals the difference of the two endpoint arguments of the quotient **minus** the sum of the jumps.

At the endpoints as the shifts tend to zero and then $\epsilon\to0$, both quotient arguments tend to $-\pi/2$. In fact with $v=\theta$ or $v=\theta-\pi$,
$$
          p_j=v^{-1}-m_j^2v/3+O(v^3).
$$
Thus $a_3=O(v^3)$, while $\det(1,m,p,mp)/\mathcal V=v^2/9+O(v^4)$ by subtracting the constant and linear columns. This proves a total change of $\pi\sum_j\varepsilon_j(m_j-1)$ in (5). Subtract $2\pi$ as in Section 1 to obtain (3).

Finally, the inner approximations in the theorem traverse each detour in the reverse direction. Between detours the real boundary Wronskian contributes a fixed phase up to sign. The inverse tangent square contributes $-2(1-h)$ full turns as in the winding theorem. The local estimates and compactness give the collar unless there was a rank-loss arc. Adding the detours with their negative signs proves (2). $\square$

**What worked.** The two alternating gaps control the local winding. Passing to polar derivatives keeps the two exceptional configurations explicit. The fourth frame coefficient distinguishes an actual rank-loss arc from a detour that contributes no further turn.

**What did not suffice.** The leading homogeneous determinant alone can have extra zeros on the semicircle. For a common divisor greater than one all four leading terms vanish on some internal ray. The two frames above then fail, so the nodal alternative in the corollary is separate. A loss of rank remains a necessary test in the indicated cases and can occur for Helmholtz solutions. The [checks](check_boundary_orders.py) verify the factorization, pole count and selected exceptional passages.

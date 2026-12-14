# A sound-soft component cannot approach a regular zero wall with varying normal direction

The [exterior radius proof](weak-obstacles-at-every-exterior-radius.md) uses the value of a limiting field at the nearest extra obstacle. That value vanishes if the obstacle approaches the zero wall itself. Here we treat precisely this case. The local result uses just two real solutions. They can be the real and imaginary parts of **one** complex total field.

## 1. Statement and consequence for the two prescribed waves

Use coordinates $(x,y)$ in the plane. Work at a fixed $k>0$ on a fixed neighborhood of the origin, taking smaller disks as needed. Let $\Gamma_n$ be $C^2$ graphs $x=g_n(y)$ converging in $C^2$, with $g_n(0)=g_n'(0)=0$. Call $x>g_n(y)$ the outer side. Let $C_n$ consist of sound-soft bodies on that side with disjoint $C^2$ boundaries. Each configuration has finitely many bodies. Their number, shapes and mutual distances need no uniform bounds. Suppose
$$
     h_n\downarrow0,\qquad (h_n,0)\in\partial C_n,\qquad
       \operatorname{dist}(C_n,\Gamma_n)\ge h_n                  \tag{1}
$$
locally. It suffices to have these conditions in the fixed neighborhood. In applications we translate a closest point on the wall to zero and rotate the outward normal to $(1,0)$.

Take real solutions $u_n,v_n$ of $(\Delta+k^2)w=0$ off $\overline C_n$ which vanish on $\partial C_n$ and on $\Gamma_n$. They solve the equation **across** $\Gamma_n$, as happens on a second zero wall in the fluid of the smaller obstacle. Extend by zero in $C_n$. Suppose the following hold.

* On a fixed disk these extensions converge in $L^2$ to smooth Helmholtz solutions $u_*,v_*$. On the inner side up to $\Gamma_n$ the fields have bounded $C^{1,\alpha}$ norms for some $0<\alpha<1$.
* With $\nu$ the normal towards the outer side of the limiting curve and $\tau$ its unit tangent in the increasing $y$ direction,
$$
    \det\begin{pmatrix}
       \partial_\nu u_* & \partial_\nu v_*\\
       \partial_\tau(\partial_\nu u_*) & \partial_\tau(\partial_\nu v_*)
    \end{pmatrix}(0)\ne0 .                                         \tag{2}
$$

**Theorem.** No such sequence exists. The assumptions include no comparison between $h_n$ and the errors in the fields or graphs. No capacity assumption is needed in this local statement.

**Application.** In the plane at $k=1$ take the two distinct prescribed waves and the calibrated array of [the exterior radius theorem](weak-obstacles-at-every-exterior-radius.md), including its hypotheses on the two central walls. Add a nonempty common collection $C$ outside the larger wall, in $|x|\le R/4$. Assume
$$
  r_C=\min_{\overline C}|x|\ \text{is bounded},\qquad
  t\sqrt{1+\min(r_+,M)}\longrightarrow0,\qquad
  r_+=\max_{\overline C}|x|,\qquad
  t=\min_{f=1\ {\rm a.e.\ on}\ C}\|f\|_{H^1(\mathbb R^2)}^2 .     \tag{3}
$$
Then the two complete complex patterns cannot agree for both prescribed directions along the sequence. In particular for $C$ in any fixed bounded set, $t\to0$ suffices **without a fixed minimum gap**. The same extension holds for the local regular inputs of that theorem with its condition (1) and a fixed input disk containing a neighborhood of the limiting outer circle when $r_C\to b$.

We prove the local assertion first. After passing to a subsequence, the only use of monotonicity of $h_n$ is its convergence to zero. We suppress the index in estimates. Normalize by bounded real changes of the two solutions, converging to an invertible change, so that
$$
    \partial_x u_n(0)=1,\qquad \nabla v_n(0)=0,\qquad
                             \partial_{xy}v_*(0)=1 .             \tag{4}
$$
Indeed compactness on the inner side gives convergence of the gradients up to the edge. Choose the first derivative nonzero, divide by it, and subtract a multiple of the first field from the second. For the limiting second field the derivative of the normal contributes nothing since its gradient is zero, so (2) gives the last normalization by a constant factor. Both fields vanish on the curve. The limiting quadratic Taylor polynomial of $v_*$ is $xy$ by the equation and boundary condition.

## 2. Estimates on the inner side

We claim the uniform expansions on $x\le g_n(y)$,
$$
 \begin{aligned}
   u_n(x,y)&=x+O(|(x,y)|^{1+\alpha}),\\
   v_n(x,y)&=c_n xy+O(|(x,y)|^{2+\alpha}),\qquad c_n\to1 .
 \end{aligned}                                                     \tag{5}
$$
The second estimate matters because convergence with only one derivative would not give a quadratic bound at a shrinking scale.

For details flatten the graph by $s=x-g_n(y)$ and set $w(s,y)=v_n(s+g_n(y),y)$. Its divergence form equation has coefficient
$$
         A=\begin{pmatrix}1+(g_n')^2&-g_n'\\-g_n'&1\end{pmatrix}.
$$
Extend $w$ oddly in $s$ and reflect $A$ with the off-diagonal signs reversed. The weak equation persists by the zero trace, by using the difference of a test and its reflection. Near zero, in the new variables $X=(s,y)$,
$$
    \Delta w=\operatorname{div}F+f,\qquad
       F=(1-A)\nabla w,\quad f=-k^2w,\qquad
             |F|+|f|\le C|X|^{1+\alpha}.
$$
Here $1$ in the matrix difference is the identity. The bound follows from the vanishing gradient at the base point and $g_n'(0)=0$.

Convolve the right hand side, cut off in a fixed small disk, with the planar Laplace kernel $(2\pi)^{-1}\log|X|$, moving the divergence onto the kernel. The difference from $w$ is harmonic on a smaller disk with bounded norm. The potential has a quadratic Taylor polynomial with remainder $O(|X|^{2+\alpha})$ in value. Indeed for $l=|X|$ integrate first over $|Y|\le2l$. The inverse-distance kernel costs $O(l^{2+\alpha})$ there, also for its degree $j\le2$ Taylor terms since $l^j|Y|^{-1-j}|F(Y)|$ is integrable with that bound. Outside $2l$ the remainder costs at most $Cl^3\int_{2l}^{c}\rho^{\alpha-2}d\rho$. The logarithm has smaller costs, including $O(l^{3+\alpha}(1+|\log l|))$ on the inner part. Thus the expansion is uniform. Oddness and the zero gradient leave only the term $c_n sy$. Returning to $x$ changes this by $O(|(x,y)|^3)$. Evaluating at small fixed interior points $(-l,l)$, first passing to the limit and then taking $l$ to zero, gives $c_n\to1$.

## 3. The same two leading terms outside the wall

For **any** sequence of scales $\rho=\rho_n\to0$, use $(X,Y)=(x/\rho,y/\rho)$. We prove, on every fixed disk in these variables,
$$
   \frac{u_n(\rho X,\rho Y)}{\rho}\ \longrightarrow X,\qquad
   \frac{v_n(\rho X,\rho Y)}{\rho^2}\ \longrightarrow XY
                          \quad\text{in }L^2 .                     \tag{6}
$$
All fields are still zero inside the bodies. In this section the particular closest distance in (1) plays no role.

We give some details on weak estimates used below. A solution $w$ at wave number $\kappa$ with zero Dirichlet data on the bodies satisfies, after extension by zero,
$$
                    (\Delta+\kappa^2)|w|\ge0 .
$$
In the fluid this follows by smoothing the absolute value. Across a zero boundary the derivative towards the fluid of the absolute value is nonnegative. Equivalently test the equation by a nonnegative smooth test times $w/\sqrt{w^2+\epsilon^2}$, which has zero trace, and take the limit. This inequality gives local supremum bounds by $L^2$ norms with uniform constants for bounded $\kappa$ on fixed disks. Indeed $e^{\kappa t}|w(X,Y)|$ is subharmonic in three variables, so one can use the ball mean inequality. Testing by $\chi^2w$ with a smooth cutoff gives
$$
              \int\chi^2|\nabla w|^2
                \le C\int (|\nabla\chi|^2+\kappa^2\chi^2)|w|^2 .   \tag{7}
$$
These estimates apply across the zero wall since the solutions there are genuine solutions. In particular the original fields are uniformly bounded on smaller disks.

Write $d_n$ for signed distance to $\Gamma_n$, positive outside. In a common smaller neighborhood $|\nabla d_n|=1$, $|\Delta d_n|$ is uniformly bounded and $d_n(x,y)=x+O(|(x,y)|^2)$ by the graph bounds. The ordinary distance barriers give $|u_n|+|v_n|\le C d_n$ outside. Here is an explicit version also valid on rescaled disks. At a wall point take the tangential linear coordinate $T$ based there. For sufficiently large fixed $B$, then $A>2B$, on a sufficiently small disk of radius $l$ centered there the function
$$
                      A l d_n - B d_n^2+T^2
$$
is nonnegative on the outer side and has $(\Delta+k^2)$ strictly negative there. On the outer semicontour of the disk, either $d_n\ge l/2$ or $|T|\ge l/2$ for sufficiently small $l$. The barrier thus dominates a constant times $l^2$ there. Compare with both signs of the bounded solution, multiplying by a suitable fixed constant for a fixed small $l$, and evaluate on the normal. The comparison follows by testing the negative part since on small disks the first Dirichlet eigenvalue exceeds $k^2$. It is valid with any holes on which the compared solution vanishes. In particular a bounded rescaled solution on a disk obeys the same bound by a constant times rescaled distance on smaller disks, using wave number $k\rho$.

We need the sharp upper slope for the first field at the base point. For each sufficiently small **fixed** $l$, there is a radius $s_n\in[l,2l]$ on whose circle $u_n-u_*$ tends uniformly to zero. In fact average the squared $L^2$ error and the squared tangential derivative over the radii. The first integral tends to zero and the second is bounded by (7). Select radii where the first tends to zero and the second stays bounded. The one-dimensional estimate from integration of the derivative gives uniform convergence. On that circle the limiting function is $x+O(l^2)$. On the outer side it follows that
$$
                u_n\le d_n+C l^2+o(1),\qquad
                     -u_n\le C l^2+o(1).
$$
Compare in the outer part of this disk with the two barriers
$$
               (j+A l)d_n-Bd_n^2+L y^2,\qquad j=1,0
$$
respectively, with $L$ large compared with the error constant, then $B$ large compared with $L$ and the distance bounds, then $A$ large compared with $B,L$. For sufficiently small $l$ they are supersolutions and dominate the circle values by the same dichotomy for $d_n$ and $|y|$. For each fixed $l$ take $n$ large before sending $l$ to zero. Thus every local $L^2$ limit $U$ of $U_n=u_n(\rho X,\rho Y)/\rho$ satisfies
$$
                 0\le U\le X\quad(X>0),\qquad U=X\quad(X<0).
$$
Such subsequential limits exist by the rough bound, (5), (7) and compactness in $L^2$.

Replace $U_n$ by its absolute value only on the outer side, keeping it signed inside. The result satisfies the same subsolution inequality with wave number $k\rho$ on the whole disk. Indeed the outward derivative of $u_n$ is uniformly positive on the wall near the origin by (4) and the inner regularity. For each configuration there is a collar where no sign change was made, however thin. The modified fields still tend to $U$, so $\Delta U\ge0$ on the whole disk. The nonnegative superharmonic function $X-U$ vanishes on the inner half. The minimum principle gives $U=X$ everywhere. This proves the first convergence of (6).

The following observation is useful for the smaller second field. Suppose $V_n$ is **any** real constant multiple of $v_n(\rho X,\rho Y)$, bounded on a fixed disk and converging in $L^2$ on smaller disks to $V$. Then $V$ is harmonic across the entire limiting wall. To see this, the rough barrier above gives $|V_n|\le C d_n(\rho X,\rho Y)/\rho$ outside on smaller disks, and bounds its normal derivative on the wall. In particular $|V|\le C X$ outside. For sufficiently small fixed $\epsilon>0$, each of $U_n\pm\epsilon V_n$ has positive outward derivative along the wall there. Take the outer absolute value of each, keeping the inner part signed. As before both results are subsolutions. Both limits $X\pm\epsilon V$ are nonnegative on the outer side, so taking the absolute value leaves the limits unchanged. Consequently
$$
                   \Delta(X+\epsilon V)\ge0,\qquad
                   \Delta(X-\epsilon V)\ge0 .
$$
Since $X$ is harmonic this gives $\Delta V=0$. In particular the inner values determine the full limit. This step avoids any assumption about the density of holes on intermediate scales.

To prove boundedness for the second scaling in (6), suppose $\sup_{B_s}|v_n|/s^2$ becomes unbounded at radii $s$ tending to zero. For each such $n$ maximize this ratio over radii from that bad radius up to a small fixed radius. Denote the maximizing radius by $\rho$ and the maximum by $M_n\to\infty$. Uniform boundedness at fixed radii gives $\rho\to0$. Then
$$
             V_n=\frac{v_n(\rho X,\rho Y)}{M_n\rho^2}
$$
has supremum in absolute value one on the unit disk and at most 16 on the disk of radius four. By (7) take a local $L^2$ limit. It vanishes on the inner half by (5), hence everywhere by the preceding observation. The local supremum bound contradicts the unit normalization. This proves a uniform quadratic bound along the sequence, including at all shrinking scales. Now apply the observation to $v_n(\rho X,\rho Y)/\rho^2$ itself. The inner limit is $XY$, harmonic on the whole plane, proving (6).

## 4. Contradiction at the first change of gradient

Use (6) at $\rho=h_n$, write $U_n,V_n$ for the two scaled fields, $E_n$ for the scaled bodies, and $\kappa_n=k h_n$. A closest point is $P=(1,0)$ and the open unit disk is free of bodies by (1). On every compact subset of $\{X<1\}$ the fields converge with their derivatives to $X,XY$ by interior estimates, since the rescaled signed distance converges to $X$ there. In particular they converge in a full neighborhood of the zero wall at the origin.

Along the positive real axis let $s_n$ be the first $s\in[1/2,1)$ with
$$
       |\partial U_n(s)-1/2|=1/10,\qquad
         \partial=\tfrac12(\partial_X-i\partial_Y).
                                                                    \tag{8}
$$
The field at $P$ is zero, so such a point exists by the mean value theorem for large $n$. We have $s_n\to1$. We claim
$$
              \partial V_n(s)+is/2=o(1)
                        \quad (1/2\le s\le s_n).                  \tag{9}
$$
This is a derivative comparison at a point where the limiting transverse field $XY$ vanishes. We include the details so the use of the vanishing wave numbers and the position of the sources are explicit.

Choose a disk centered at $P$ of radius between $1/8$ and $1/4$ on whose rim $U_n,V_n$ converge uniformly to their limits, with the radius allowed to vary. This follows from (6)–(7) and the same averaging of the circle norms as in Section 3. There $U_n$ is strictly positive, so the rim misses all bodies. Comparison in the disk using $\kappa_n\to0$ gives $U_n\ge0$ and $|V_n|\le C U_n$. The measures
$$
       \mu_n=(\Delta+\kappa_n^2)U_n,\qquad
       \sigma_n=(\Delta+\kappa_n^2)V_n
$$
on the disk are the inward fluid derivatives on the boundaries of $E_n$ times arclength. Thus $\mu_n\ge0$, $|d\sigma_n|\le C d\mu_n$. By (6), $\mu_n$ tends to zero in distributions on the smaller fixed disk $B_{1/8}(P)$. Positivity gives total masses tending to zero for both measures in total variation on $B_{1/10}(P)$.

On $B_{1/16}(P)$ write
$$
 \begin{aligned}
 U_n(X,Y)&=X+\frac{1}{2\pi}\int\log|(X,Y)-q|\,d\mu_n(q)+o_{C^1}(1),\\
 V_n(X,Y)&=XY+\frac{1}{2\pi}\int\log|(X,Y)-q|\,d\sigma_n(q)+o_{C^1}(1),
 \end{aligned}                                                     \tag{10}
$$
with the measures restricted to $B_{1/10}(P)$. In fact the logarithmic potentials tend to zero in $L^2$ there by their masses and local square integrability of the kernel. The additional volume sources $-\kappa_n^2 U_n,-\kappa_n^2 V_n$ have potentials tending to zero in $C^1$ by uniform boundedness and integrability of the first derivatives of the logarithm. The residual harmonic parts converge with derivatives by (6). The error notation applies to the smooth remainders, even though the fields themselves have jumps of derivative at the bodies.

As in [the gradient comparison in Section 3 here](weak-obstacles-at-every-exterior-radius.md), take any sequence $s\le s_n$ tending to 1. For every sufficiently small $\delta>0$, uniformly along the sequence,
$$
                          \mu_n(B_\delta(s))\le C\delta .          \tag{11}
$$
Indeed the support lies in $|q|\ge1$ since the origin is on the original wall. Evaluate the horizontal derivative in (10) at $t=s-2\delta$. The integral of $(\Re q-t)/|q-t|^2$ against $\mu_n$ is bounded by (8). Its integrand is bounded below by $-1/(2t)$ everywhere and by $1/(9\delta)$ on the indicated disk. This proves (11). Splitting off distances smaller than $\delta$ gives uniform convergence of the values at $s$, since the local logarithmic cost is $O(\delta(1+|\log\delta|))$ by summing on dyadic annuli. Thus $\beta=V_n(s)/U_n(s)\to0$.

For clarity, the cancellation needed in the differentiated potential is
$$
       |d\sigma_n-\beta\,d\mu_n|
                    \le C\delta(1+|\log\delta|)\,d\mu_n
                             \quad\text{on }B_\delta(s).          \tag{12}
$$
Choose a circle about $s$ with radius between $\delta$ and $2\delta$ on which the oscillation from the center of both fields is at most $C\delta(1+|\log\delta|)$. For the contributions in (10) within $4\delta$ use (11) and average the supremum over the radii. For each source the average cost of the absolute logarithm is at most $C(1+|\log\delta|)$ by comparison with the logarithm of the radial separation. For farther sources the difference costs at most $C\delta/|q-s|$ each, giving the claimed bound by (11) and dyadic summation. The smooth parts cost $O(\delta)$. On the selected circle $U_n$ has a fixed positive lower bound and $|V_n-\beta U_n|\le C\delta(1+|\log\delta|)U_n$. Comparing inside and differentiating at the zero boundaries proves (12). The integral of $1/|q-s|$ against the measure on the left of (12) inside that disk now costs $O(\delta(1+|\log\delta|))$ by another dyadic sum. Outside the disk use the small masses. Since $\partial U_n$ stays bounded by (8) and $\beta\to0$, (10) proves (9) along every such sequence. Away from $P$ we already have the derivative convergence.

Use independent coordinates $z=X+iY,w=X-iY$, and denote the continued fields together by $\Phi_n$. The reference pair is
$$
                   \Phi^0(z,w)=
           \left(\frac{z+w}{2},\frac{z^2-w^2}{4i}\right).
$$
For $0\le s\le s_n$ and $w$ in a fixed thin neighborhood of $[-1,0]$,
$$
 \begin{aligned}
  \Phi_n(s,w)-\Phi^0(s,w)&=o(1),\\
  (\Phi_n)_w(s,w)-\Phi^0_w(s,w)&=o(1),\\
  (\Phi_n)_z(s,w)-\Phi^0_z(s,w)
                  &=(\partial U_n(s)-1/2,0)+o(1).
 \end{aligned}                                                     \tag{13}
$$
Indeed use a simply connected patch in the physical fluid containing the reflected neighborhood and the segment, narrowing around the ray if necessary. For each configuration product continuation there follows from the two logarithms of the planar fundamental solution as in [the characteristic integral proof](finite-data-for-nested-matches.md). Join $\bar w$ to $s$ first in the fixed neighborhood and then along the ray. The diagonal values and derivatives are bounded there by (8)–(9), interior convergence and integration. The product values are bounded by the triangle estimate (6) of that proof, with bounded path lengths and wave numbers. Thus the mixed derivative $-\kappa_n^2\Phi_n/4$ tends uniformly to zero. Integrating from the physical diagonal gives the two derivative assertions. Integration in $w$ then gives the values, since the physical values converge uniformly on the ray by the derivative bounds and convergence on strict initial segments.

The first row in (13) has a unique simple zero $w=T_n(s)$ near $-s$ throughout the segment by a fixed small circle in the $w$ plane. The roots form a holomorphic graph locally in $z$ by uniqueness. At zero this graph contains the physical arc of $\Gamma_n$ after scaling. By the identity theorem the second row vanishes on the same graph all along the segment. At $s_n$ we have $T_n(s_n)\to-1$. Differentiation of the second zero identity gives
$$
            0=\frac{1}{2i}+\frac{1}{2i}T_n'(s_n)+o(1),
$$
where the derivative is bounded by the first row. Hence $T_n'(s_n)\to-1$. The first row now gives $\partial U_n(s_n)\to1/2$, contradicting (8). This proves the local theorem.

## 5. Application to the circular limits and a local criterion

In (3) take a subsequence with $r_C$ converging. A limit larger than $b$ is already excluded by [the exterior radius theorem](weak-obstacles-at-every-exterior-radius.md). In the remaining case $r_C\to b$, a closest pair of points between $C$ and $\partial W$ has distance $h_n\to0$. The outer bodies are separated from the smaller wall $\partial K$ by a fixed margin.

If both complete patterns match, use the common regular inputs obtained by removing the distant disks as in Section 6 of that proof. The estimates there still give convergence to $p_j^0$ on fixed disks and small total variation of the sources on $C$. For this part take the central data circle and input disk strictly between $a$ and $b$, since only separation from $K$ is needed for the central solve. Use a cutoff narrower than the fixed distance from $K$ to $C$. The same argument uses the local inputs directly when they are given. By exterior uniqueness the smaller total field is zero on $\partial W$ and solves Helmholtz through it.

For the first input its total field extended by zero in $C$ tends locally in $L^2$ near $\partial W$ to $Z_1(s)e^{i\theta}$. Indeed the incident and central outgoing terms converge there in $C^1$, and the outgoing kernel from each source on $C$ has uniformly bounded $L^2$ norm on that fixed region by the logarithmic singularity and boundedness away from zero. The source representation in [equation (12) here](perturbations-on-a-growing-disk.md) uses the zero extension. On the inner side the field is uniformly bounded in a neighborhood of the wall by (7) and the absolute-value estimate preceding it. The local boundary gradient Hölder estimate for the homogeneous Dirichlet problem on the uniformly $C^2$ graphs gives the required uniform $C^{1,\alpha}$ bound there, as in [the inner-wall proof](continuation-through-the-inner-wall.md).

Translate and rotate at closest points as in (1), passing to a limiting point on the circle. For the real and imaginary parts of $Z_1(s)e^{i\theta}$ the normal derivative vector is $Z_1'(b)(\cos\theta,\sin\theta)$, and its derivative in arclength has determinant of magnitude $Z_1'(b)^2/b$ with that vector. This is nonzero. The local theorem applies and rules out the match.

More generally, suppose a sequence of zero walls and fields has the convergence of Section 1 on a regular limiting zero arc for one complex field. If its real and imaginary parts are independent, points where (2) fails are isolated on that arc. Indeed the regular zero arc is analytic by a nonzero real gradient. If the determinant vanished on an interval then the nonzero normal derivative vector would have constant direction there. A fixed nontrivial real combination would have both zero value and zero normal derivative there, contradicting Cauchy uniqueness and independence. Thus any limiting closest point as in (1) must belong to a discrete set. With the four real and imaginary parts of two fields one may apply this to every choice of two, so **all** two-row determinants must vanish at a possible limit point.

**What worked.** On the inner side the second solution can be chosen to have zero gradient at the point of contact. Its quadratic term is then fixed by the change of the vector of normal derivatives along the wall. Taking absolute values on the outer side for two small real combinations proves that the same quadratic term survives rescaling in the presence of the extra bodies. At the stopping point the second field forces slope $-1$ while the first forbids it. The [checks](check_wall_gap.py) test the scaling, slope equations and barrier constants on a model graph.

**Limit.** The proof assumes smooth limiting fields across the wall in the sense of Section 1 and condition (2) on the normal derivatives. It does not exclude contact at a zero of every determinant or treat arbitrary fixed, widely separated scatterers. In the calibrated plane-wave application it still assumes (3).

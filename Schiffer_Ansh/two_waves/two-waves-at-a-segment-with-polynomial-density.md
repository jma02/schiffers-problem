# Two prescribed directions at a segment with a polynomial density

Scale lengths by the wavenumber so that the free equation is $(\Delta+1)U=0$ in the plane. Identify the plane with $\mathbb C$. Fix $a>0$, the segment $I=[-a,a]$, and let $\mu$ be the probability measure
$$
             d\mu(t)=\frac{dt}{\pi\sqrt{a^2-t^2}},\qquad -a<t<a .
$$

**Theorem.** Let $P$ be any real polynomial nonnegative on $[-1,1]$. For each of two **nonparallel** unit directions let $U$ be a locally $H^1$ solution of
$$
      \int_{\mathbb R^2}(\nabla U\cdot\nabla\varphi-U\varphi)
                 +\int_I P(t/a) U(t,0)\varphi(t,0)\,d\mu(t)=0     \tag{1}
$$
for all compactly supported smooth tests, equal to its incident plane wave plus an outgoing field outside a disk. Then the common zeros of the two fields are locally finite off $I$.

The [constant density proof](one-wave-for-arrays-at-all-particle-sizes.md) separates variables. Here (1) couples the angular modes and the continuation can have a much larger growth bound on one side. The new point is to control **three linear combinations** out of the four fields in each of certain sectors. The combinations are constant in each sector. This is enough to confine possible joint zeros to a finite list of limiting directions, even when one combination can grow very rapidly.

We use [the two-variable segment argument](two-nonparallel-waves-near-any-segment.md) and [the one-sided continuation argument](one-sided-continuation-in-elliptic-coordinates.md), giving the modifications including the estimates at both ends. The implication for ordinary sound-soft obstacles is given in Section 7.

## 1. The two coordinates

Write $s=x+i\theta$, $\Phi(s)=a\cosh s$, and use the physical pullback $V(s)=U(\Phi(s))$ on $x>0$. Its equation there is $\Delta V+|\Phi'|^2V=0$. The part odd under $\theta\mapsto-\theta$ is just the corresponding odd part of the incident wave. Indeed the reflected field in the plane has exactly the same source in (1). Their difference after subtracting the incident difference is entire and outgoing, hence zero. The even part $V_e$ satisfies
$$
             (V_e)_x(0,\theta)=\beta(\theta)V_e(0,\theta),
                  \qquad \beta(\theta)=P(\cos\theta)/(2\pi).      \tag{2}
$$
This follows by the pullback of the weak equation with even tests as in [Section 3 of the array proof](one-wave-for-arrays-at-all-particle-sizes.md#3-continuation-of-the-field-in-6). The factor $2\pi$ accounts for both preimages of the segment. The pullback is locally $H^1$ up to $x=0$ by conformal invariance of energy and local integrability of $|U(z)|^2/|z\mp a|$ at the endpoints.

For use below $V_e$ is smooth up to this straight boundary. One verification uses tangential difference quotients in the weak equation with boundary term $\beta$. Testing the differenced equation by the difference quotient times a squared cutoff in $x$ bounds the gradient on a smaller strip. The undifferenced coefficient times the squared boundary value has nonnegative sign. Terms with a difference on the smooth coefficients involve the previous $H^1$ norm and are absorbed using the trace inequality $\|h(0,\cdot)\|_2^2\le \epsilon\|h_x\|_2^2+C_\epsilon\|h\|_2^2$ for cut-off functions. The interior $L^2$ norm of the difference quotient is bounded by the previous tangential derivative. This proves one tangential derivative in $H^1$ locally, and induction on smaller strips gives all of them. The equation then gives all normal derivatives. Thus (2) holds pointwise.

Take the four solutions $U_1,\bar U_1,U_2,\bar U_2$ as a column. We use complex linear combinations of this column. For any even part let $T(s,t)$ denote its complexification from $t=\bar s$. Initially it is holomorphic on $\Re s,\Re t>0$, smooth up to both edges, and
$$
           T_{st}=-\tfrac14\Phi'(s)\Phi'(t)T,\qquad T(s,t)=T(t,s).
                                                                    \tag{3}
$$
Indeed [the integral formula (4) for two coordinates](two-nonparallel-waves-near-any-segment.md#1-two-independent-complex-coordinates) applies along straight segments in the closed right half-plane. Symmetry is the evenness in angle.

We show that $T$ is entire. Put $A(s)=T(s,0)$. To extend to negative second coordinates write $B(s,r)=T(s,-r)$, $R(s)=B(s,s)$. Initially on the imaginary axes the following equations hold, with $p=1/4$:
$$
 \begin{aligned}
 B(s,r)&=R(r)+A(s)-A(r)
       -p\int_r^s\int_0^r B(z,w)\,d\Phi(w)\,d\Phi(z),\\
 R'(s)+\beta_*(s)R(s)&=2A'(s)-2p\Phi'(s)
                         \int_0^s B(s,w)\,d\Phi(w),\\
 R(0)&=A(0),\qquad \beta_*(s)=P(\cosh s)/(2\pi).
 \end{aligned}                                                     \tag{4}
$$
In fact $B_{sr}=-p\Phi'(s)\Phi'(r)B$ by evenness of $\Phi$. On the diagonal (2) gives $B_s-B_r=\beta_* R$, while $R'=B_s+B_r$. These identities prove (4).

Solve (4) for both variables in the closed right half-plane. Integrate the second equation from zero to eliminate $R$ from the first, integrating $A'$ exactly. On compact convex half-disks use straight paths. Every integral containing an unknown first integrates its second argument from zero to $r$ or to a point on that radius, while the other integrations have uniformly bounded lengths. Successive differences are bounded by a constant times $C^j |r|^j/j!$ at iteration $j$, using $R(r)$ and the supremum of $B(s,r)$ over the first variable. Equivalently keep both unknowns in the iteration and substitute the integrated right side for the undifferentiated $R(r)$ in the first equation. This proves existence and uniqueness, holomorphy in the interior, and continuity up to the edges. In particular the old data on the imaginary axes agree. Since $B(0,r)=A(-r)$ there by symmetry, glue $A(s)$ to $B(0,-s)$ across the axis by Morera's theorem. This makes $A$ entire. The two traces $A(s),A(t)$ and (3) now give an entire solution by double integration, with uniqueness on the original product. Its diagonal equation (2) extends by the identity theorem, so its values at $(s,-r)$ are precisely (4).

Add back the odd incident part and now denote the full continued column by $T$. Write
$$
            u=e^s,\qquad v=e^t,\qquad L=s+t,\qquad X=\Re L.
$$
The period $(s,t)\mapsto(s+2\pi i,t-2\pi i)$ follows from the physical diagonal. Thus $T$ is holomorphic in $(u,L)\in\mathbb C^*\times\mathbb C$, with $v=e^L/u$. A joint zero means a zero of all four entries.

## 2. Bounds along paths

For the moment return to the even parts in (4). Use the coordinate $q=e^s$ on paths in $|q|\ge1$ with bounded continuous arguments. Write
$$
        Z(q)=a(q+q^{-1})/2,\qquad
        b(q)=P((q+q^{-1})/2)/(2\pi q).
$$
In (4) the starting point becomes $1$, $d\Phi$ becomes $dZ$, and the scalar differential term becomes $b(q)R(q)$. We use the same letters for functions of the new coordinates on the chosen lifts. In particular $B(q,r)$ in this section means the earlier $B(\log q,\log r)$. Put $d=\max(1,\deg P)$, using $d=1$ for the zero polynomial.

First, with the arguments in any fixed bounded range,
$$
                     |A(q)|+|A'(q)|\le C e^{C |q|}.               \tag{5}
$$
For the full field, take a fixed large positive second coordinate $t_0$. With both arguments in the physical exterior at large positive real parts, the Green representation gives $Ce^{C\sqrt{|q|}}$ for the scattered part at $t_0$ and $Ce^{C |q|}$ for the incident term. Here and below either sign of the radiation condition is used as appropriate. This follows by the order-zero series as in [the two-coordinate estimate (7)](two-nonparallel-waves-near-any-segment.md#2-controlling-the-real-part-of-the-logarithm). To move $t_0$ to zero integrate the mixed equation from a fixed first coordinate along a path of developed length $O(1+|q|)$, using a bounded second path. The two ordered integrations at each step cost a total factor at most $\sum (C(1+|q|))^j/(j!)^2$. The odd plane terms satisfy (5) directly. Cauchy estimates on slightly enlarged angle ranges give the derivative bound.

We detail a useful estimate along any path starting at 1 with arclength parameter $t$ in the $q$-plane. All bounds can be taken on finite initial segments. Since $|Z'|$ is bounded, (4) gives, in path parameters $l,t$,
$$
 \begin{aligned}
 |B(l,t)|&\le |R(t)|+C e^{C(l+t)}
      +C\int_{\min(l,t)}^{\max(l,t)}\int_0^t |B(j,h)|\,dh\,dj,\\
 \dot R(t)+b(q(t))\dot q(t)R(t)&=F(t),\qquad
             |F(t)|\le C e^{Ct}+C\int_0^t |B(t,h)|\,dh .
 \end{aligned}                                                     \tag{6}
$$
Paths have bounded angular lifts as in (5) and may be piecewise smooth. It suffices in the first instance to use the triangle $l\ge t$, which is closed under the integrations on its right side.

For large fixed $H$ weight $R(t)$ by $e^{-2Ht}$ and $B(l,t)$ in this triangle by $e^{-H(l+t)}$. If $M$ is the weighted supremum for $R$, the first integral has weighted norm at most $C/H^2$ on the weighted space for $B$. Absorption and the second inequality give
$$
      \sup_{l\ge t} e^{-H(l+t)}|B(l,t)|\le C(1+M),\qquad
               e^{-2Ht}|F(t)|\le C+(C/H)M.                       \tag{7}
$$
The constants on the right can be kept fixed as $H$ increases. Once the upper triangle is bounded, the lower triangle obeys $|B(l,t)|\le C(1+M)e^{C t}$ for fixed $H$. Indeed in the portion $j<h$ of the integral for $l<t$, weight by $e^{-H'(2t-l)}$ with $H'>2H$. Its operator norm is bounded by $C/(H')^2$ by integrating $e^{-H'(2(t-h)+j-l)}$. The portion $j\ge h$ is already bounded using $j,h\le t$. This gives in particular the bound at $B(0,t)$.

These estimates give the crude bound on the trace of **all** four fields
$$
                   |T(0,-\log q)|\le C e^{C |q|^d}.              \tag{8}
$$
Take an initial circular turn followed by an outward radius. Replace $Ht$ in the weights by $H((1+t)^d-1)$. The same integral bounds hold by the derivative lower bound $H$. In the lower triangle use $H'(2((1+t)^d-1)-((1+l)^d-1))$. The scalar coefficient in (6) is $O((1+t)^{d-1})$. Integrating the scalar equation forward with the new weight absorbs its growth: the absolute value of the weighted integrating factor from $j$ to $t$ is at most $e^{-H(t-j)}$ for large $H$. Thus (7) bounds $M$ independently of the length, proving (8). The odd parts satisfy (8) directly.

## 3. Losing at most one linear condition

Let $d\ge2$ and write $b(q)=c q^{d-1}+O(|q|^{d-2})$ at infinity with real $c\ne0$. Set
$$
        \mathcal B=\{\theta\bmod 2\pi:\Re(c e^{id\theta})=0\}.
$$
When $d=1$ use the empty set. We claim that near each angle outside $\mathcal B$ there is a **fixed complex subspace $E\subset\mathbb C^4$ of dimension at least three** such that for $\lambda\in E$, $|\lambda|\le1$,
$$
                    |\lambda\cdot T(0,-\log q)|\le C e^{C|q|}    \tag{9}
$$
throughout that angular neighborhood. For $d=1$ this holds on the whole space by (8).

On radii with $\Re(c e^{id\theta})>0$ the coefficient in the scalar equation (6) has positive real part for large radius, uniformly on closed subintervals. The forward integration used for (8) works with the linear weights (7). This gives (9) on all four rows there.

Fix a ray with the other sign and a fixed initial circular turn to it. Beyond a fixed point the real part of the scalar coefficient is at most $-\kappa |q|^{d-1}$ for some $\kappa>0$. On a finite ray ending at length $N$ choose a complex three-dimensional subspace of the kernel of the linear functional $\lambda\mapsto\lambda\cdot R(N)$. In (6)–(7) use each such unit combination. Choose $H$ large, then take a fixed $t_0$ far enough along the ray that $\Re(b\dot q)\le-3H$ from there on. Integrating the scalar equation **backwards** from $R(N)=0$ bounds its weighted norm on $[t_0,N]$ by
$$
                \frac1H\left(C+\frac C H M\right).
$$
Indeed the weighted kernel from $j\ge t$ back to $t$ is bounded by $e^{-H(j-t)}$. Up to $t_0$ there is a fixed compact bound independent of the combination. Absorb the term in $M$ and pass to a convergent subsequence of these three-planes as $N\to\infty$, for instance using their orthogonal projections. Every unit vector of the limiting subspace is a limit of vectors from the finite subspaces. This proves the linear-weight bounds (7) and (9) along the whole selected ray for that subspace.

The same subspace works in a neighborhood. To reach $q=\rho e^{i\theta}$ take the original ray to $2\rho e^{i\theta_0}$ and then a straight segment to $q$, where $\theta_0$ is the selected angle. Along that segment $\Re(b\dot q)>0$ for all sufficiently large $\rho$ and all sufficiently close angles, by the leading term and the reversed direction of travel. The established bound for $R$ on the original ray controls the initial portion of this longer path. Apply (7) on the entire path, integrating the scalar equation forward only on the last segment, with the known initial value there. Again the weighted norm is bounded by a constant plus $C M/H^2$. The path length is $O(\rho)$, so the lower triangle estimate gives (9). This also shows why no continuous choice of subspaces on a whole circle is needed.

## 4. Narrow angular ranges at very unequal coordinates

Return to the full column. Put $U=|u|$, $V=|v|$, $W=1/V=U e^{-X}$, and initially take $U$ large. Denote by $T^i$ the four incident terms, with complex physical coordinates $z=\Phi(s)$, $w=\Phi(t)$. They have the form
$$
                 T^i_j=\exp(\alpha_j z+\gamma_j w)
$$
with the four distinct coefficients $\alpha_j$ given by $\pm i\bar d_1/2,\pm i\bar d_2/2$ in complex notation for the directions, and $\gamma_j$ given by the corresponding $\pm i d_1/2,\pm i d_2/2$.

For $|\Im L|$ in any bounded range and $N=1+V+W^d$ we have
$$
        |T-T^i|\le C\exp\big(C\sqrt U+CN+C\sqrt{UN}\big).         \tag{10}
$$
In the sectors of (9) for $\arg(1/v)$, we have the same bound for $\lambda\cdot(T-T^i)$ with $N=1+V+W$. In fact for bounded imaginary parts of $s,t$, start at fixed large positive $s_0,t_0$. The scattered trace on $t=t_0$ has the square root bound by the Green formula as in (5). On $s=s_0$ continue in $t$ to the endpoint by a bounded turn and then a horizontal path. When $\Re t\ge0$ use (5) and the corresponding estimate for the odd part, or the exterior representation. For $\Re t<0$ use (8) or (9) on $s=0$. Moving this trace to $s=s_0$ by double integration costs at most $\exp(C\sqrt{1+V+W})$ times a fixed constant. The argument on a bounded turn only requires compact bounds. Iterating on the long pair of paths from $s_0,t_0$ costs at most $C\exp(C\sqrt{U(1+V+W)})$, proving (10).

For clarity the constants in the exponent for bounded choices of the two principal arguments suffice even if $|\Im L|$ is large. Indeed by [the logarithmic identity (11)](two-nonparallel-waves-near-any-segment.md#3-descending-the-common-zeros-to-two-punctured-planes) changing the logarithms adds integer multiples of an entire column of order-zero Bessel kernels integrated over fixed sources. That identity uses only the large positive ends and entire continuation. Its increment is bounded by $C\exp(C\sqrt{(1+U)(1+V+W)})$ by the power series, also for a source derivative. Thus a factor $C(1+|\Im L|)$ outside the exponential suffices. Use finitely many lifts of angular intervals to include the cuts of principal arguments. The estimate with coordinates interchanged follows by conjugation, which interchanges the entries in each pair.

Let $\mathcal A$ consist of the finitely many directions $\phi$ where the four real numbers
$$
                     \Re(\alpha_j e^{i\phi})
$$
have a tie or include zero. Away from $\mathcal A$ exactly two of them are positive. In each sector of (9), there is a vector in $E$ with at least one nonzero coordinate in these two positions, by dimension. Choose one for each of the finitely many orderings. Thus on closed angular sets separated from $\mathcal A$ and $\mathcal B$, a joint zero with $U$ large is impossible if
$$
     (1+V+W)/U\ \text{is sufficiently small},\qquad
                    \log(2+|\Im L|)/U\ \text{is sufficiently small}. \tag{11}
$$
Indeed for the chosen fixed combination the term with highest real exponent among its nonzero entries is positive in its leading rate, separated from the others by a fixed positive gap. Its modulus dominates the whole scattered bound (10) with the smaller $N$, since $z=au/2+O(U^{-1})$ and $|w|\le C(V+W)$. Use a finite subcover for the closed set of allowed arguments of $1/v$.

Also, without any angular restrictions, at a joint zero with $|\Im L|\le2$,
$$
                             U\le C(1+V+W^d).                    \tag{12}
$$
In fact nonparallelism gives $\max_j\Re(\alpha_j e^{i\phi})\ge c>0$ for all $\phi$, so (10) on the individual entries suffices.

## 5. Exclusion of a curve reaching large $X$

Suppose a closed irreducible analytic curve of joint zeros in $(u,L)$ has nonconstant $L$. We work on its normalization and count with projection multiplicities. We show it cannot enter $X>B_0$ for a sufficiently large fixed $B_0$.

First, if it enters that half-plane, its projection is dense there. For each small disk in the half-plane there is an omitted neighborhood in the $u$-plane over that disk. Indeed choose $\arg u$ a fixed positive distance from $\mathcal A$ and from $\Im L+\mathcal B$, possible uniformly on disks of sufficiently small fixed radius by finiteness. Then take $U$ sufficiently large, depending on the disk. We have $V/U=e^X/U^2$, $W/U=e^{-X}$, and $\arg(1/v)=\arg u-\Im L$. Taking $B_0$ large first, (11) applies. With $u_0$ in this omitted neighborhood take over each $L$ fiber the supremum of
$$
                         \log |u/(u-u_0)^2|
$$
and $-\infty$ on empty fibers. This is subharmonic by [the local maximum argument](one-sided-continuation-in-elliptic-coordinates.md#2-reaching-the-strip). In detail the quantity tends to $-\infty$ at both ends, hence the supremum is attained on nonempty fibers and is upper semicontinuous by closedness. At a maximizing point the projection has the local form $L=L_*+\zeta^m$, so averaging over a small circle in $\zeta$ gives the submean inequality. If the disk meets the image, the supremum cannot be $-\infty$ on an open subset. A chain of overlapping disks proves density.

Over $|\Im L|<1$, as $X\to+\infty$ there are no joint zeros with $U/V$ in a fixed compact subinterval of $(0,\infty)$. This is [the Green kernel product estimate (6)](one-sided-continuation-in-elliptic-coordinates.md#1-estimates-for-the-two-complex-variables). Both logarithms have large positive real parts, and the square root of the developed squared distance to a fixed boundary source is $(a/2)e^{L/2}+O(1)$, with no extra turn. The outgoing and incoming Hankel exponentials cancel in the product of the two scattered parts for one wave and its conjugate, leaving $O(e^{-X/2})$. At a joint zero that product would be one.

Choose an open interval $J$ with closure inside $(-1,1)$ so that $\mathcal A$ and $h+\mathcal B$ are disjoint for all $h\in\bar J$, with a positive angular separation. We also require the corresponding separation for the conjugate interchange $L\mapsto\bar L$, which only excludes finitely many further heights. On the strip $X>X_0$, $\Im L\in J$ for sufficiently large $X_0$ the parts $U>V$ and $V>U$ of the curve are relatively open and closed. By density one is nonempty, and it suffices to take $U>V$, interchanging conjugate coordinates and reflecting $J$ if necessary. Here $V/U\to0$ uniformly. By (12), $d=1$ is already impossible. For $d\ge2$,
$$
                 W\ge c e^{X/(d-1)},\qquad U=e^X W\le C W^d.     \tag{13}
$$
By (11) as $X\to\infty$ either $\arg u$ tends to the finite set $\mathcal A$ or $\arg(1/v)$ tends to $\mathcal B$, in the sense that the smaller distance tends uniformly to zero. By the choice of $J$ these alternatives split into finitely many relatively open and closed parts in small disjoint angular neighborhoods. At least one is nonempty. Fix such a part, let $\theta_0$ be its designated angle, and write
$$
            \xi=u\quad\text{in the first case},\qquad
            \xi=1/v\quad\text{in the second}.
$$
On that part $\arg\xi$ tends uniformly to $\theta_0$.

For an integer $k_0>d$ consider on the strip
$$
                      H(L)=\sum (e^{i\theta_0}/\xi)^{k_0},         \tag{14}
$$
summing over the selected part of the fiber. We verify that this sum is holomorphic and $|H(L)|\le C e^{-(k_0-d)X/(d-1)}$.

Use shells $A\le W\le2A$. By (13) we need only $A\ge c' e^{X/(d-1)}$. In the scaled coordinates $\eta=(1/v)/A$, $L'$ in a fixed small disk about $L$, $u=A\eta e^{L'}$, the norm of the column on $1/8<|\eta|<8$ is bounded by $\exp(C A^d)$ by (10) and $e^X A\le C A^d$. At one fixed $\eta_0$ of modulus one, some scalar combination of the entries with coefficient norm one has modulus at least one, uniformly on the disk in $L'$. Indeed choose the angle of $\eta_0$ away from $\mathcal B$ and with $\arg\eta_0+\Im L'$ away from $\mathcal A$ there. Use the fixed combination in (11). The two small ratios are $O(e^{-X}+1/U)$ and $O(1/U)$ on this test set. By the proof of (11) the incident and hence total modulus grows exponentially in $U$. The choices and disk radii here can be uniform by finite angular coverings, using slightly larger strips just for these bounds.

These two estimates for the scalar holomorphic function give $O(A^d)$ points per fiber in the shell and $O(A^d)$ area on the normalized curve in the scaled coordinates above a smaller disk. Here are the details of the [counting and area argument](one-sided-continuation-in-elliptic-coordinates.md#3-a-holomorphic-sum-even-for-infinitely-many-sheets). For each $L'$ the integral of the absolute logarithm over $1/4<|\eta|<4$ is $O(A^d)$. Apply the mean inequality to $C A^d$ minus the log modulus, starting at $\eta_0$ and passing through a finite covering by overlapping disks, choosing in each overlap a point with value $O(A^d)$ by the previous integral bound. The Laplacian of log modulus in $\eta$, tested on a cutoff equal to one on the shell, bounds the root count there. Projection multiplicities are bounded by root multiplicities by counting on nearby regular fibers. Integrating this gives the area of the projection to $L'$, with multiplicity. For the projection to $\eta$ apply Jensen in $L'$ centered at $L$ and integrate the resulting bound using the absolute logarithm estimate. The isolated exceptional $\eta$ where the center value is zero have measure zero. A component constant in $\eta$ contributes zero to this second projected area. The sum of the two projected areas is the area of the holomorphic curve.

Each dyadic shell thus costs $O(A^{d-k_0})$ in (14) since $|\xi|\ge W$. This proves convergence and the indicated decay. To verify holomorphy on a small disk multiply the summands by a smooth cutoff in $(1/v)/A$ equal to one up to modulus one and zero beyond two. The cut-off sums are continuous by properness on compact shells and the local branched covering description. In testing the Cauchy–Riemann equation pull the integral back to the normalization and integrate by parts there. Only the differentiated cutoff contributes, since the selected part has no relative boundary over the strip. Its derivative in scaled coordinates is bounded, so the area bound gives $O(A^{d-k_0})$, tending to zero. The uncut sum is holomorphic as claimed.

Increase $X_0$ **before** selecting the nonempty part so all summands have arguments in $(-\pi/4,\pi/4)$. Their arguments tend uniformly to zero. Consequently $\Re H$ is nonnegative and positive somewhere, hence positive throughout by the minimum principle. The imaginary part of the principal $\log H$ tends uniformly to zero. The interior gradient estimate along the strip center and the Cauchy–Riemann equations give $(\log H)'\to0$ there. This contradicts exponential decay. The claimed exclusion follows.

## 6. Finishing the zero-arc proof

A real analytic common zero arc off $I$ gives a holomorphic curve germ in $(u,v)$ by complexifying $v=\bar u$ on it. We recall why it lies on a closed irreducible analytic curve $Y$ in $(\mathbb C^*)^2$ with $|uv|$ bounded above. Use
$$
                   T=G(u,v)+L M(\Phi(s),\Phi(t))
$$
from the logarithmic identity in Section 4. Here $G$ is holomorphic on the punctured product and $M$ entire in the developed coordinates. If $M$ vanishes on the germ, take a curve component of $G=M=0$ containing the germ, on which every lift works. Otherwise some minor $G_i M_j-G_j M_i$ is nontrivial by [the real-ray argument (12)](two-nonparallel-waves-near-any-segment.md#3-descending-the-common-zeros-to-two-punctured-planes), since the incident terms are plane waves and the remainders satisfy the radiation conditions. On the normalization of the component of that minor containing the germ, $-G_l/M_l$ with denominator nonzero on a subgerm has exponential $uv$ by continuation, so it cannot have poles. All four equations hold with this logarithm. If $uv$ is nonconstant, its lifted germs thus lie in closed joint zero curves with nonconstant $L$. Section 5 shows $|uv|\le e^{B_0}$ on $Y$.

For each $u\ne0$ take the supremum of $|uv|$ on $Y$ over $u$, assigning zero to empty fibers. Positive suprema are attained since $v$ is locally bounded above and escape to zero contributes zero. The function is upper semicontinuous and subharmonic by the same local submean argument as in Section 5. Boundedness gives a removable point for subharmonic extension at zero and constancy by Liouville's theorem. A positive maximum is attained on $Y$, forcing $uv$ constant. Thus in all cases the original arc has constant $x>0$ since $uv=e^{2x}$ there.

By real analyticity the whole ellipse $x=\text{constant}$ is then a common zero. For a direction with nonzero second component, the odd incident part
$$
                     i e^{i d_x X_1}\sin(d_y X_2)
$$
in physical coordinates cannot vanish on that ellipse, contradicting Section 1 and symmetry of the ellipse under $X_2\mapsto-X_2$. At least one direction has this property. Finally, off $I$ the nodal set of a nonzero real part is locally a finite union of analytic arcs at each zero by the leading harmonic term and the implicit function theorem on the angle. Accumulation of joint zeros on a compact subset off $I$ would yield a common arc. This proves the theorem.

## 7. Actual sound-soft obstacles

Use closed planar $C^2$ solids with connected exterior. They can have arbitrarily many components. Only the true obstacle $D$ is restricted. Put it strictly inside a finite union of disjoint closed disks $B_j$ each meeting $D$. In each disk solve for $\psi$ harmonic off $D$ with values zero on $D$ and one on the circle. Extend by zero on $D$ and by one off the disks. Define
$$
     m_j=\int_{B_j}|\nabla\psi|^2,\qquad
     M=\sum_j m_j,\qquad
      d\nu=\frac1M\sum_j\partial_n\psi\,ds\big|_{\partial B_j},   \tag{15}
$$
using the outer normal of the disks. This is a probability measure with mass $m_j/M$ on circle $j$.

**Corollary.** Fix $a>0$, an integer $d_0\ge0$, and $\gamma>0$. There is a $\delta>0$ such that $D$ is identified against **every admissible competitor** by any prescribed pair with $|\det(d_1,d_2)|\ge\gamma$ if
$$
 \bigcup B_j\subset\{z:\operatorname{dist}(z,I)<\delta\},\qquad
 \|\nu-P(t/a)\mu\|_{H^{-1}(B_{a+2})}<\delta                       \tag{16}
$$
for a nonnegative polynomial $P$ of degree at most $d_0$ normalized by $\int_I P(t/a)\,d\mu=1$. The norm is dual to $H^1_0$ of the open ball centered at zero. There is no condition on $M$. Translation and rotation of the coordinates are allowed.

Suppose otherwise and take a sequence with $\delta\downarrow0$. Pass to limits of the directions, $M\to M_*\in[0,\infty]$ and $P\to P_*$ in coefficients. The polynomials belong to a compact set by equivalence of norms on a space of bounded degree, using the $L^1(\mu)$ norm. The measures therefore converge strongly in the indicated dual space since $\mu$ acts continuously there by the trace theorem, the one-dimensional inclusion $H^{1/2}\subset L^4$ on bounded intervals and its $L^{4/3}$ density.

We give the details of the limiting comparison. Extend each true field $U_l$ by zero in the solid. They are bounded locally in $H^1$ by [the segment compactness argument](two-nonparallel-waves-near-any-segment.md#5-passing-from-thin-obstacles-to-the-segment), which for boundedness uses only concentration at a segment of zero area and connected complement. Extract weak local $H^1$, strong local $L^2$ and almost everywhere limits, with the prescribed incident parts and outgoing remainders. For any compactly supported $H^1$ function $f$ zero on the solid one has
$$
                    \int\nabla\psi_l\cdot\nabla f=M_l\int f\,d\nu_l
$$
by Green's formula. If $M_*$ is finite, $\psi_l\to1$ in local $L^2$ by shrinking support of the difference, and $\nabla\psi_l$ is bounded in $L^2$. Testing the physical equation with $\psi_l\varphi$ and the last identity with $U_l\varphi$ gives
$$
  0=\int\psi_l(\nabla U_l\cdot\nabla\varphi-U_l\varphi)
     +M_l\int U_l\varphi\,d\nu_l-\int U_l\nabla\psi_l\cdot\nabla\varphi.
$$
The last term tends to zero by strong $L^2$ convergence on the shrinking supports. Dual convergence, using a fixed cutoff equal to one near $I$, gives (1) with polynomial $M_*P_*$. If $M_*=\infty$, instead take $f=|U_l|$ times that cutoff. Dividing the identity by $M_l$ gives $\int|U_l|\,d\nu_l=O(M_l^{-1/2})$. The weak $H^1$ limit of the moduli is the modulus of the limiting field by strong local $L^2$ convergence. Since $P_*$ is nonzero and vanishes at most at finitely many points, the limit field has zero trace on $I$.

The common zeros off $I$ are locally finite by the present theorem in the finite case and by [the Dirichlet segment theorem](two-nonparallel-waves-near-any-segment.md) otherwise. To finish, use [the last step of the segment comparison](two-nonparallel-waves-near-any-segment.md#5-passing-from-thin-obstacles-to-the-segment). The far bound confines the competitors to a fixed ball. Containment of the competitor in $D_l$ is impossible by the area lower bound on any region of disagreement and $|D_l|\to0$. Otherwise there is a region of disagreement in the true fluid of area bounded below with zero Dirichlet data for both fields. Restrict both fields to it and extend by zero. The resulting bounded $H^1$ sequences have strong $L^2$ limits $W_1,W_2$, with $W_1$ nonzero by the area lower bound and almost everywhere nonvanishing of the first limiting field $U_1$. Off the segment and the common zeros,
$$
        \frac{W_1\overline U_1+W_2\overline U_2}{|U_1|^2+|U_2|^2}
$$
is a locally $H^1$ indicator by almost everywhere convergence. It is constant since this set is connected, and zero near infinity. This contradicts $W_1\ne0$.

**Examples.** Let $x_j=a\cos((j-1/2)\pi/N)$, $b_N=a/(4N^2)$, and take cells of radius $b_N$ centered at $x_j$, $1\le j\le N$. Give them weights
$$
       p_j=\frac1\pi\int_{(j-1)\pi/N}^{j\pi/N}P(\cos t)\,dt .
$$
For any $M_N>0$ such that $M_N\max p_j\le2\pi/\log 2$, use concentric closed disks of radii
$$
                         r_j=b_N\exp(-2\pi/(M_N p_j)).
$$
The weights are positive even if $P$ has roots. The logarithmic radial solution gives $m_j=M_N p_j$ exactly. The conclusion holds for all sufficiently large $N$, uniformly in these choices and the indicated polynomials. The shapes can vary as well, provided they lie in the inner half cells and have the same energy weights after normalization.

To verify (16), the conditional mass on each circle has density at most three times normalized arclength by [the disk Poisson estimate](one-wave-for-arrays-at-all-particle-sizes.md#1-a-criterion-allowing-different-shapes). The weights obey $p_j\le C/N$, and $|x_j-x_l|\ge 2a|j-l|^2/N^2$. Hence uniformly in $N$ the mass in any ball of radius $h<1$ is at most $C_a'\sqrt h$, where the constant may also depend on $d_0$. For $h\ge b_N$ count centers within $h+b_N$ by the separation estimate. For $h<b_N$ use the arc fraction $O(h/b_N)$ on the bounded number of intersected circles. The same mass bound holds for $P\mu$. The measures $\nu_N-P\mu$ tend weakly to zero by uniform continuity in the angular quadrature. They tend strongly in the dual norm as well. Indeed their squared Dirichlet dual norms for the gradient norm are the double integrals of the ball's Green kernel. On a fixed interior compact set this is $-(2\pi)^{-1}\log|z-w|$ plus a continuous function. The formula follows from the weak Dirichlet solution, or by smoothing the measures on small disks and passing to the limit. Smoothing preserves the ball mass estimate by averaging translates. The logarithmic integral on $|z-w|<h$ is uniformly $O(\sqrt h(1+|\log h|))$ by summing dyadic rings against the total variations. The continuous truncations tend to zero by weak convergence. This proves the claim.

**What worked.** The endpoint equation (4) has only one scalar term with a high power. One terminal constraint and backward integration control that term. Three fixed combinations then remain available in each angular interval. In the sum (14) the use of $1/v$ in some parts permits the exceptional angles of the endpoint equation to move relative to $u$.

**What did not suffice.** Using the crude bound (8) for every combination would allow escape at the rates in (13) without angular control. The proof needs nonparallel directions for the two positive incident rates and a fixed degree bound in the compactness step. It gives no uniform neighborhood as the degree increases and does not imply the result for arbitrary distributions on the segment. The [checks](check_polynomial_segment.py) concern the coordinate signs, growth directions, cancellation on a ray and the weighted examples. They do not certify a numerical thickness.

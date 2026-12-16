# A necessary arc with only countably many nonanalytic points on a planar $C^2$ wall

**Theorem.** Let $\mathcal K$ be a compact family of nonempty bounded planar sound-soft obstacles with $C^2$ boundaries and connected exteriors. Use $C^2$ convergence of regular parametrizations of the finitely many boundary components. Fix $0<k_-\le k_+<\infty$. There is an $\ell>0$ depending only on this family and band with the following property. Suppose $D\in\mathcal K$, $k\in[k_-,k_+]$, $d\in S^1$, and a different bounded $C^2$ sound-soft obstacle $D'$ with connected exterior satisfies
$$
            u_D^\infty(\hat x,d,k)=u_{D'}^\infty(\hat x,d,k)
                             \qquad(\hat x\in S^1).                     \tag{1}
$$
Then some open arc of $\partial D$ of length at least $\ell$ has **at most countably many points where the wall is not real analytic**.

Thus one prescribed wave identifies $D$ if every length-$\ell$ arc contains uncountably many nonanalytic points. This also suffices for any two distinct directions fixed before measurement. There is no restriction on the size or number of components of $D'$. We may decrease $\ell$ below the minimum component length in the family. As in the [previous theorem](twice-continuously-differentiable-walls.md), a common threshold exists on some $C^2$ neighborhood of any fixed admissible true obstacle.

The previous theorem gave a set of length zero in the conclusion. This distinction matters even for walls analytic almost everywhere. For example, if the closed set of nonanalytic points has no isolated points then every open arc meeting it contains uncountably many of them. A match now requires an entirely analytic arc of uniform length, even if the nonanalytic set has length zero.

We prove a local assertion at a common zero curve of the two real quadratures of one wave. The essential difficulty is that a closed uncountable set may have no density points of density one. We construct analytic comparison fields at points of a perfect set. Rescaling the error at one such point gives a single monomial. Moving the comparison to a second point gives a contradiction at its center.

## 1. The data on a perfect set

Use the notation of [the previous proof](twice-continuously-differentiable-walls.md). Let $V$ be the column of the two real quadratures continued in the independent variables $z=x_1+i x_2$, $w=x_1-i x_2$, with $V_{zw}=-pV$ and $p=k^2/4$. Write $z=z(x)=x+i y(x)$ on a graph interval of the true wall, $s=\bar z$. On a fixed determination let $w=B_a(z)$ be a common zero graph in the fluid reaching this interval, with second coordinate in the open conjugate fluid. Use paths from the physical lift at $s$ to the chosen lift at $B_a$, varying only at their ends in a smaller patch. Assume the regular conditions (3) of the previous proof, namely
$$
 q^a=V_z(z,s)\ne0,\qquad R^a=V_w(z,B_a)\ne0,\qquad
          B_a'\ne0,\qquad \det(R^a,(R^a)')\ne0 .                       \tag{2}
$$
Primes on the graph and the remote column denote complex derivatives from the fluid. Write $\dot{\ }$ for differentiation in $x$.

**Local assertion.** The set of nonanalytic points in this interval is countable.

Suppose it were uncountable. At each of these points, by [matching orders](matching-orders-at-a-wall.md),
$$
                  -B_a' R^a=V_z(z,B_a)=U_a q^a,\qquad U_a\ne0.         \tag{3}
$$
Indeed both lowest orders are one, giving identical kernels on the row coefficients. Work on a smaller interval on which the first entries of $R^a,q^a$ are nonzero, choosing real rows and retaining uncountably many points by a countable cover. Define $U_a$ by the quotient in that row. We can find a compact perfect subset $P$ of the nonanalytic set on which either $U_a=1$ throughout or $|U_a-1|$ is bounded below by a positive number. Use a countable union of compact restrictions, then the perfect set theorem for an uncountable closed set of the line. Perfect here means closed with no isolated points. All arguments are local around a point of $P$. We can shrink to an open subinterval, using the relative set of points of $P$ there. We also take it small enough that the two endpoint neighborhoods are disjoint and graph and path continuations use the same lifts.

### An analytic differential equation

We describe the values to be compared at all the centers in $P$. In the next formulas $B=B_a(z)$ denotes the actual remote value. Choose a fixed disk about a central remote value, with closure in the free patch, and $L$ larger than twice all absolute coordinates on the chosen paths and disk. The state consists of $z,B$, the holomorphic profile $A(w)=V(z,w)$ on that disk and the bounded sequence of column moments
$$
                   I_m=\int_s^B (v/L)^m V(z,v)\,dv,\qquad m\ge0 .
$$
Use sup norms on the closed disk and on the sequence. Work with $B$ in a smaller disk. Set
$$
 \begin{aligned}
  R&=A_w(B),\qquad c=R_2/R_1,\qquad c_w=(A_{2,ww}(B)-c A_{1,ww}(B))/R_1,\\
  D&=-p I_0,\qquad J=L I_1-s I_0,\qquad
  \Psi_m(v)=\frac{L}{m+1}(v/L)^{m+1}.
 \end{aligned}
$$
Then $D=V_z(z,B)-q^a$, $c_w\ne0$ by (2), and $\dot c=c_w\dot B$ since the mixed derivative vanishes on the graph. Writing $\beta=B_a'(z)$ and $Q=-\beta R$, direct integration gives
$$
 \begin{aligned}
  V_z(z,v)&=Q+p\int_v^B V(z,u)\,du,\qquad q^a=Q-D,\\
  \dot A(w)&=\dot z\left(Q+p\int_w^B A(u)\,du\right),\\
  \dot I_m&=\dot z\left(Q(\Psi_m(B)-\Psi_m(s))
          +\frac{p L}{m+1}\big(I_{m+1}-(s/L)^{m+1}I_0\big)\right).
                                                                        \tag{4}
 \end{aligned}
$$
Both moving endpoint terms vanish. The last line follows by integration by parts, also for a path on the covering surface. These equations hold on the whole edge with the actual velocity. The state is $C^1$ there, including in the indicated norms, by the continuous first derivatives and the geometric decay of the moment weights.

On $P$ the same state determines its velocity. In the first case differentiate $D_1=0$ on $P$, and in the second case differentiate $D_2-cD_1=0$ there. Differentiation of any $C^1$ identity on $P$ is valid at every point of $P$ by taking difference quotients along the set. From (4) we obtain
$$
 \beta=\begin{cases}
       pJ_1/((B-s)R_1),& U_a=1\text{ on }P,\\[2mm]
       -p^2(J_2-cJ_1)/(c_w D_1),& |U_a-1|\text{ bounded below on }P .
       \end{cases}                                                      \tag{5}
$$
In the second case $D_1=(U_a-1)q_1^a$ there. The two endpoints are distinct, since one is free. In either case set
$$
     q=Q-D,\qquad
     \dot z=1+i\,\Re q_1/\Im q_1,\qquad \dot B=\beta\dot z .             \tag{6}
$$
These are the actual velocities on $P$ because $\Re(q_i^a\dot z)=0$ for the real physical rows, and $\Im q_1^a\ne0$ in graph coordinates.

Equations (4)–(6) define a real analytic vector field in an open set of a real Banach space. The disk evaluations, derivatives and integrals are analytic by the interior Cauchy estimates. The sequence operations are bounded shifts and power series whose ratios in absolute value are uniformly less than one. Use $s=\bar z$ in these formulas. For every center in $P$ there is an analytic solution starting at its actual state. On a smaller neighborhood the time radii, norm bounds and Lipschitz dependence on initial data are uniform, including for small complex times. Indeed complexify the real analytic operations on a small ball, using independent copies for conjugates. On a smaller ball the vector field and first derivative are bounded. Picard iteration on a short complex time disk is a contraction, also giving the asserted Lipschitz estimate. We use the solution for real $x$ and its analytic continuation.

Every real analytic state identity holding on $P$ persists along each such solution. Its derivative by the vector field is another identity on $P$ by (4)–(6). Induct, then use analyticity in time. In particular along the reference solution
$$
           \Re(q_i\dot z)=0,\qquad D_2-cD_1=0,                         \tag{7}
$$
and $D_1=0$ in the first case. Here $q$ is defined by (5)–(6). We do not assert that the actual state follows the differential equation between points of $P$.

## 2. Realizing the reference by fields

At a center $x_*$ put $z_*=z(x_*)$, $s_*=\bar z_*$. In this section use $z_0=x+i\phi(x)$ for the analytic reference wall, and $B(z_0(x))$ for its remote value, a holomorphic germ in $z$ by local inversion. Both germs and the inverse have uniform radii at nearby centers since $\Re\dot z_0=1$ and the analytic bounds are uniform. Let $S(z_0(x))=\overline{z_0(x)}$. Use the comparison construction of [Section 2 of the Hölder wall proof](holder-walls-and-two-derivatives.md) translated to $(z_*,s_*)$. The remote field $Y$ has axis data $V(z_*,w)$ along the path and vanishes on $B$. The physical analytic field $P_i^0$ in each row has axes $Y_i(z,s_*)$ and its reflected conjugate. Use $P^0$ for the column. The construction is uniform on smaller disks by bounded path lengths, bounded data and the common remote disk.

The profile of $Y$ on the remote disk is the reference $A$ by uniqueness in (4). Indeed the equation for $A$ is the mixed equation integrated from the zero on $B$. We verify that the physical field has zero trace on the reference wall. At $z=z_0(x)$ set $s=S(z)$ and form
$$
   \widetilde I_m=\int_{s_*}^{B(z)}(v/L)^m Y(z,v)\,dv
                 -\int_{s_*}^{s}(v/L)^m P^0(z,v)\,dv,\qquad
                T=P^0(z,s).
$$
This is the difference of two path integrals with a common fixed endpoint. The equality of the first axes and (4) give $P_z^0(z,s)=Q+p\widetilde I_0$. Consequently
$$
              \dot T=2\Re((Q+p\widetilde I_0)\dot z_0).
$$
Differentiating $\widetilde I_m$ gives the last line of (4) with $\widetilde I$ in place of $I$, $\dot z_0$ in place of $\dot z$, and the additional term $-\dot s(s/L)^m T$. To check this, use the primitive $\Psi_m(v)-\Psi_m(s)$ on both paths. The two contributions at $s_*$ cancel since $Y_z(z,s_*)=P^0_z(z,s_*)$. This is a linear inhomogeneous system in $\widetilde I,T$ with bounded coefficients. By (7), $I,0$ solve it with the same initial data. Hence
$$
     T=0,\qquad \widetilde I=I,\qquad
     D^0(z):=Y_z(z,B(z))-P^0_z(z,S(z))=D .
$$
In particular with $R(z)=Y_w(z,B(z))$, $c(z)=R_2(z)/R_1(z)$,
$$
 \begin{aligned}
    D_2^0-cD_1^0&=0,\qquad D_1^0=0\ \text{in the first case},\\
    c(z_0(x))&=P^0_{2,y}(x,\phi(x))/P^0_{1,y}(x,\phi(x)).              \tag{8}
 \end{aligned}
$$
The first line holds as holomorphic identities. The second follows from $Q=-B'R$, (7) and the physical zero traces. The derivative $P^0_{1,y}$ is nonzero on a smaller patch. We now have exact reference identities, constructed without expansions of the actual wall beyond order two.

## 3. Uniform estimates and changing the center

Use one conformal chart $Z$ of the actual wall near a fixed point of $P$, with real edge parameter $t$ and $x(t)=\Re Z(t)$ increasing. Its derivative is nonzero and Hölder continuous. Label the centers by $t_*$, with $x(t_*)\in P$. Write $B_*,Y,P^0$ for the corresponding reference objects, often suppressing the center. Use the holomorphic function in the upper half-disk
$$
          g_*(\tau)=V_1(Z(\tau),B_*(Z(\tau))).
$$
All centers here are taken near the fixed one so these functions are defined and uniformly $C^1$ up to a common smaller diameter. They and their first derivatives vanish at their own centers by (5)–(6). Put
$$
       E_*(r)=\left(\frac1{2r}\int_{-r}^r |g_*(t_*+t)|^2\,dt\right)^{1/2}.
$$
Write $[\,\cdot\,]_r$ for root mean square over the corresponding physical $x$ interval. The norms are uniformly comparable. On that interval put
$$
       H_i=V_i(z,B_*(z)),\quad F=H_1,\quad
       \Delta=B_a(z)-B_*(z),\quad \rho=y(x)-\phi(x),\quad
                         h=(\Delta,H_1,H_2,\rho).
$$
Then $F(x(t))=g_*(t)$. The entries of $h$ and their first derivatives vanish at $x_*$. We give the three facts about these errors used below.

**First, uniform oscillation bounds.** As in (11)–(12) of the [previous proof](twice-continuously-differentiable-walls.md),
$$
   |H_i|\le C|\Delta|\le C'|F|,\qquad
   |\rho(x)|\le C\left(|F(x)|+\int_{[x_*,x]} |F(v)|\,|dv|\right),
                  \qquad [h]_r\le C E_*(r).                          \tag{9}
$$
Use the simple remote root in row one and the nonzero vertical derivative of the first physical field. Explicitly the transfer from the remote graph is
$$
     W_i(z,w)=V_i(z,w)-Y_i(z,w)
       =H_i(z)+\int_{z_*}^z K(z,w,u)H_i(u)\,du,\qquad
                  K(z,w,z)=p(B_*(z)-w).                              \tag{10}
$$
Here $H_i(z)$ denotes the same trace as a function of $z$. The kernel is analytic with uniform bounds by the integral formula in the [Hölder wall proof](holder-walls-and-two-derivatives.md). On the physical product patch the actual field equals $P^0$ plus the extension in (10) and its reflected conjugate, by the two axes. In particular $E_*(r)>0$ for every small $r$, since otherwise (9) gives an analytic wall near a point of $P$.

In the variable $x$, $h''$ has vanishing mean oscillation in root mean square, uniformly over these centers. This is (5) of the previous proof. To see uniformity, its calculation writes these second derivatives as continuous terms and Hölder multiples of the fixed first derivatives of the physical column $q^a$. The reference germs have uniform analytic bounds on smaller patches, and all actual first derivatives in these coefficients are fixed continuous functions on compact patches. The multipliers of the derivatives of $q^a$ use the graph velocities and the simple remote derivative division, with uniform Hölder bounds as in that calculation. In particular, if $\omega(r)$ bounds the oscillation on all subintervals of the interval in (9), then $\omega(r)\to0$. Integrating twice after subtracting the mean second derivative gives
$$
  h(x)=\tfrac12 (h'')_{\rm av}(x-x_*)^2+O(r^2\omega(r)),\qquad
            [h'']_r\le C(E_*(r)/r^2+\omega(r)).                       \tag{11}
$$
The first error is uniform in value by Cauchy–Schwarz, and the second bound follows by taking norms in the first. The average is over the full $x$ interval for $r$.

**Second, a real part estimate when $E_*(r)/r^2$ is small.** There are complex numbers $a_*$ uniformly bounded above and away from zero such that for any sequence of centers and $r\to0$,
$$
    E_*(r)/r^2\longrightarrow0\quad\Longrightarrow\quad
         [\Re(a_* F)]_r=o(E_*(r)).                                    \tag{12}
$$
We justify applying the estimates of Section 3 of the previous proof at these varying scales. Its product bound (8) gives
$$
        [\,|h|\,|h''|\,]_r+[\,|h'|^2\,]_r\le o(1)[h]_r
$$
by (11). Also $\sup |h'|=o(r)$ and $\sup|h|=o(r^2)$ by integrating from the center. No differentiation of $Z$ twice is needed. In the subtracted trace (16) of that proof the analytic residuals $L(x)$ and $c(z_0)-r_*(x)$ vanish identically by (8) above. The kernel multiplying $F(v)$ is
$$
          (c(z(v))-c(z(x)))K(z(x),\bar z(x),z(v))\dot z(v).
$$
It vanishes at $v=x$. Differentiation of the integral twice in $x$ gives an endpoint coefficient tending uniformly to
$$
          a_*=-p c'(z_*)\dot z(x_*)^2(B_*(z_*)-s_*)\ne0
$$
and an integral with bounded kernel. Indeed $c'(z_*)=c_w B_a'(z_*)$ by (2), (5). All other terms after two derivatives have norm $o(E_*(r))$ by steps 2–4 following (17) of the previous proof. More explicitly they are products of two entries of $h$, or products involving the integrals in (10) and their free-coordinate derivatives, with bounded smooth coefficients in the arguments. An integral has supremum $O(r E_*(r))$, first derivative bounded by $C(|h|+r E_*(r))$ and second derivative bounded by $C(|h|+|h'|+(1+|\Delta''|)r E_*(r))$. These bounds and the product bound just given control the two derivatives of the remainders. An extra second derivative of a coefficient depending on $\Delta$ costs at most $C(1+|\Delta''|)$ times the original quadratic product. This proves (12) even if all we know about smallness is the displayed hypothesis along the chosen sequence.

**Third, a change of center.** Suppose $x_j=x(t_j)\in P$, $t_j\ne t_*$ and $r=|t_j-t_*|$ is small. On a fixed smaller common patch we have
$$
                       \sup|g_j-g_*|\le C r E_*(r).                   \tag{13}
$$
Here $g_j$ uses the reference at $t_j$. We prove this estimate, including the endpoint terms.

At the actual endpoint put $c_a=R^a_2/R^a_1$ and $D^a=V_z(z,B_a)-q^a$. Write $e=|F(x_j)|+r E_*(r)$. Compare the two pairs at the **same** first argument $z=z(x_j)$. From (9)–(10) we get
$$
 \begin{aligned}
    D_i^a-D_i^0(z)&=-p(B_*(z_*)-s_*)H_i+o(1)e+O(r E_*(r)),\\
    c_a-c(z)&=-\frac{c_{w,*}}{R_1(z_*)}F+o(1)e+O(r E_*(r)),\\
    H_2-c(z)F&=o(1)e ,
 \end{aligned}                                                         \tag{14}
$$
where $c_{w,*}$ is $c_w$ of Section 1 at the center. For the first line, the shifts $B_a-B_*$ and $\bar z-S(z)$ multiply mixed derivatives vanishing at the central zeros. In subtracting the two first derivatives in (10), $H_i'$ cancels and the endpoint kernels give $-p(B_*(z)-\bar z)H_i$. The remaining integrals, including the reflected free-coordinate derivative, cost $O(r E_*(r))$. For the second line expand the remote derivative ratio in its second argument, using $W_w=O(r E_*(r))$ and $\Delta=-F/R_1(z_*)+o(1)e$. This last estimate and the third line follow by Taylor expansion of the actual field in the free argument at its zero. The small constants tend to zero uniformly with $r$.

In the first case in (5) both $D_1^a$ and $D_1^0$ vanish at these arguments. In the other case subtract $D_2^0-cD_1^0=0$ from $D_2^a-c_aD_1^a=0$. The endpoint terms cancel up to $o(1)e$ by the last line of (14), and the coefficient of $F$ from the second line is bounded away from zero by (2) and the choice of $P$. Absorption in either case gives
$$
                    |F(x_j)|+|\rho(x_j)|+|\Delta(x_j)|
                                             \le C r E_*(r).           \tag{15}
$$

The state at $x_j$ differs from the reference state evolved from $x_*$ by at most $C r E_*(r)$. Indeed the position and graph value satisfy this by (15), and the remote profile by (10) and uniform analytic bounds when shifting to $z_0(x_j)$. For the moments compare with $\widetilde I_m$ in Section 2. Split the actual path at $s_*$. On the part from $s_*$ to the remote disk use (10) with (15), on a path of bounded length. On the part from $s_*$ to the physical endpoint the difference uses (10) and its reflected conjugate. The latter has leading value $\overline{H_i(\bar w)}$ integrated over this wall segment, of size at most $C r E_*(r)$ by (9). The other terms have the same bound. Changes of endpoints and of the analytic reference first argument cost $O(r E_*(r))$ by (15), uniformly in $m$ since the weights are bounded by one. This verifies the state estimate. The analytic flow from $x_j$ depends uniformly Lipschitz continuously on this state. Inverting its first coordinate on a smaller common disk preserves the bound since the inverse derivatives are uniformly bounded. Thus the two reference graphs differ by $O(r E_*(r))$ there. The bounded remote derivative of the actual field gives (13).

## 4. Limits under rescaling

Here is the compactness argument we will need. Centers $t_j$ may vary in the fixed smaller patch. Let $r_j\to0$ and $b_j=E_j(r_j)$. Suppose for some noninteger $N>2$, some fixed small $r_0$ and a common constant,
$$
                 E_j(s)\le C b_j(s/r_j)^N\quad(r_j\le s\le r_0),
                    \qquad b_j\ge c_0 r_j^N,\quad c_0>0.              \tag{16}
$$
Then the functions
$$
                       u_j(v)=g_j(t_j+r_j v)/b_j
$$
have a subsequence converging in $L^2$ on every bounded real interval to a polynomial of degree at most $m=\lfloor N\rfloor$. Its root mean square on $(-1,1)$ is one.

If $b_j/r_j^2$ stays bounded below by a positive constant along a subsequence, (11) applied to $F$ gives the conclusion directly, with a multiple of $v^2$. Indeed the oscillation error divided by $b_j$ tends to zero on each fixed rescaled interval and the quadratic coefficients after rescaling are bounded there by (16). The change from $x$ to $t$ is uniformly linear to first order. Take a diagonal subsequence, using agreement of the limits on shared intervals.

Otherwise take $b_j/r_j^2\to0$. By (12) and (16), $\Re(a_j u_j)$ tends to zero in $L^2$ on every bounded interval. Take $a_j$ converging to a nonzero number. For the polynomial conclusion we give the details of the Schwarz integral argument, since compactness on bounded intervals alone would be insufficient.

Use a fixed smooth cutoff in the diameter variable relative to $t_j$, equal to one near zero and supported within distance $r_0/2$. Subtract from $a_j g_j$ the Schwarz integral of the cutoff times its real part. The remainder extends by reflection and has uniform analytic bounds on a fixed smaller disk. Indeed the boundary data are uniformly $C^1$, so the integrals are bounded there by subtracting the value at the nearest real point in the singular integral. Fix $K>1$ and $T>2K$. On $|v|\le K$ the scaled integral coming from distances $\le T r_j$ tends to zero in $L^2$ by the real part estimate and boundedness of the Hilbert transform. For larger distances expand the Cauchy kernel in $r_j v$ through degree $m$. The scaled remainder on $|v|\le K$ is bounded by
$$
          C_K \frac{r_j^{m+1}}{b_j}
           \int_{T r_j<|s|<r_0/2}
                 \frac{|g_j(t_j+s)|}{|s|^{m+2}}\,ds
               \le C_K' T^{N-m-1}.
$$
The last inequality follows by summing doubled annuli and (16). The analytic remainder from reflection has scaled Taylor error at most $C_K r_j^{m+1}/b_j\to0$. Hence the distance of $u_j$ from polynomials of degree $\le m$ on $[-K,K]$ tends to zero, by letting $T\to\infty$ after the upper limit in $j$. Boundedness in that norm and finite dimensionality give the assertion.

### A fixed center has one leading degree

Fix a center $t_*=0$ by translation, write $g=g_*$ and $E=E_*$. The function $E(r)$ cannot be $O(r^l)$ for every $l$. If it were, (12) would give on every sufficiently small symmetric interval
$$
                \int_{-r}^r |\Re(a_* g)|^2
                        \le \tfrac14\int_{-r}^r |a_*g|^2 .
$$
The value of $g$ on the diameter would vanish to every order by its bounded derivative and the mean square bounds. To see this, a maximum of size $M$ persists with size at least $M/2$ on an interval of length at least $c\min(M,r)$. Now apply the last argument of [Section 5 of the previous proof](twice-continuously-differentiable-walls.md). Integration in $r$ gives the same inequality with weights $|t|^{-2j}$ on a fixed interval for all integers $j\ge1$. The boundary power estimate in [Section 2 of matching orders](matching-orders-at-a-wall.md) allows integration of $(a_*g(\tau)/\tau^j)^2$ around the half-disk. It yields vanishing on a smaller diameter as $j\to\infty$, contradicting $E(r)>0$.

Choose a noninteger $N>2$ large enough that $E(r)/r^N$ is unbounded. We claim there are constants with
$$
        E(s)\le C(s/r)^N E(r)\quad(0<r\le s\le r_0),\qquad
                        E(r)\ge c_0 r^N.                              \tag{17}
$$
Choose a fixed large $A>1$. Every polynomial $Q$ of degree at most $m=\lfloor N\rfloor$ with root mean square one on $(-1,1)$ has root mean square at least $c_m A^{-m}$ on $(-1/A,1/A)$, by equivalence of the coefficient norm and the interval norm applied to $Q(v/A)$. Take $A$ so large that $c_m A^{-m}>A^{-N}$.

Choose arbitrarily small starting radii $R$ with $E(s)\le (s/R)^N E(R)$ for $R\le s\le r_0$, by maximizing the ratio on closed intervals. Starting with one such $R$, try extending the inequalities
$$
                         E(r/A)\ge A^{-N}E(r)
$$
down the grid $r=R,R/A,\ldots$. If there were a first failure for arbitrarily small starts, take the failing radii $r_j$. All preceding inequalities give (16) at $r_j$, including at intermediate scales, with constant depending on $A,N$. In fact between adjacent larger grid radii use monotonicity of $s E(s)^2$ and the next larger grid endpoint, costing at most $A^{N+1/2}$. The lower bound in (16) follows by using $s=r_0$. The polynomial limit contradicts the chosen strict inequality at scale $1/A$. Thus one grid continues indefinitely. The same comparison to the upper and lower endpoints of its grid intervals gives (17) for all small radii, enlarging the constants on the fixed remaining range.

We show every subsequential limit of $g(rv)/E(r)$ is a **single monomial** of one fixed degree. Use the orthogonal projection of $g(rv)$ in root mean square on $(-1,1)$ to the polynomials of degree $\le m$. Denote its coefficient vector in the monomial basis by $d(r)$. The projection error is $o(E(r))$ by (16)–(17), and $|d(r)|$ is comparable to $E(r)$. Restriction to half the interval and projection again give
$$
       d(r/2)=\operatorname{diag}(1,2^{-1},\ldots,2^{-m})d(r)
                                                      +o(|d(r)|).     \tag{18}
$$
Along the dyadic sequence split the vector between degrees $\le l$ and $>l$, for each $0\le l<m$. The norm ratio of the second block to the first tends either to zero or to infinity, taking an absent denominator as infinity. Indeed whenever the ratio is at most a fixed $M>0$, at sufficiently late steps its next value is at most half the ratio plus an error tending to zero uniformly on that range, by the factor of two between adjacent diagonal entries. It then stays in the range and tends to zero. If it has no bounded subsequence it tends to infinity. These finitely many alternatives select a single degree $k_0$. Radii between two consecutive dyadic radii have the same conclusion by restriction and scaling with factor in $[1/2,1]$. Thus (16) implies every limit on bounded intervals is of the form
$$
                          c v^{k_0},\qquad c\ne0.                     \tag{19}
$$
The coefficient need not have a fixed phase.

## 5. Two nearby centers give a contradiction

Choose points $t_j\ne0$ of the same perfect set tending to zero in the conformal parameter. Set $R_j=|t_j|$. After passage to a subsequence $t_j/R_j=\sigma\in\{-1,1\}$, and (13), (17), (19) give
$$
         \frac{g_j(t_j+R_j v)}{E(R_j)}
                     \longrightarrow c(\sigma+v)^{k_0}                \tag{20}
$$
in $L^2$ on every bounded interval. In particular the polynomial on the right is nonzero at $v=0$. Convergence in this norm does not by itself contradict $g_j(t_j)=0$.

To exclude concentration at that point choose $\lambda=1/2$. For each $j$ maximize $E_j(s)/s^\lambda$ on $0<s\le R_j$ at $s_j$. The quotient extends with value zero at zero by the $C^1$ bound and $g_j(t_j)=0$. Equation (20) implies
$$
              \frac{E_j(s_j)}{E(R_j)}
                         \left(\frac{R_j}{s_j}\right)^\lambda
                           \longrightarrow\infty,\qquad
                           s_j/R_j\longrightarrow0 .
$$
For the first assertion test at $s=\delta R_j$ and then let $\delta\downarrow0$, using the positive limiting root mean square at the center. For the second use boundedness in (20) on intervals whose relative size stays bounded below.

At the new centers and scales $s_j$, (16) still holds with the original $N$ and $b_j=E_j(s_j)$. For $s_j\le s\le R_j$ use maximality. For $R_j\le s\le r_0$ use (13) and inclusion in the interval of radius $2s$ about zero to obtain
$$
             E_j(s)\le C E(2s)+C R_j E(R_j)
                      \le C'(s/R_j)^N E(R_j).
$$
Shrink $r_0$ by a factor of two here. Since $E(R_j)\le C b_j(R_j/s_j)^\lambda$, the desired upper bound follows, and (17) also gives $b_j\ge c_0' s_j^N$. The new rescaling has a nonzero polynomial limit by Section 4. For **every** $u>0$ its root mean square on $(-u,u)$ is at most $u^\lambda$, by maximality applied at $s=u s_j$ for large $j$. This is impossible. The polynomial would vanish at zero, yet have degree at most zero by the bound at infinity. This proves the local assertion.

## 6. Removing the regularity conditions

In the projected patch of [Section 6 of the previous proof](twice-continuously-differentiable-walls.md) every point of a wall interval is reached on a common zero curve with a free second coordinate. It suffices to show that near each such point, apart from the point itself, every **nonanalytic** wall point belongs to an interval as in (2). We give the details because a discriminant with a null boundary zero set would be insufficient here.

First the two physical orders are $1,2$ at every nearby wall point except possibly the center. To see this, use a conformal chart centered there and take real rows with distinct initial physical orders $h_1<h_2$. Such rows exist by cancellation of the purely imaginary leading coefficients in [equation (2) of the simple root proof](finite-partners-at-a-simple-remote-zero.md). In the chart the complex derivatives of the physical solutions on the diameter satisfy
$$
       q_i(t)=d_i t^{h_i-1}+o(|t|^{h_i-1}),\qquad
       q_i'(t)=(h_i-1)d_i t^{h_i-2}+o(|t|^{h_i-2}),\quad d_i\ne0.
$$
For the derivative assertion, rescale the physical solution by $r^{-h_i}$ on a half-disk of radius $r$ and reflect oddly, with the potential reflected evenly. The finite-order expansion in the cited proof gives uniform convergence of the rescaled first derivatives to those of the leading harmonic polynomial and a uniform bound on the functions. The rescaled equation has right side tending to zero in a Hölder norm on compact subdisks, by the factor $r^2$, the first derivative bound and the Hölder potential $k^2|Z'|^2$. Interior estimates give convergence of the second derivatives. This proves the displayed formula by using $r$ comparable to $|t|$. Therefore $q_1$ and the derivative of $q_2/q_1$ do not vanish on the punctured diameter after shrinking. The common chart factor cancels in the ratio. At each such point a row killing the first physical coefficient has a nonzero linear term in its derivative, as claimed.

Next place the first wall point at $z=0$ and take a fixed arriving determination with joint germs accumulating at $(0,b)$. For a projected patch such a choice follows by approaching the point from the patch and taking a subsequence in the compact free disk. By the splitting argument at the start of [Section 1 of the multiple contact proof](two-branches-at-a-multiple-wall-contact.md), using [the compact partner proof](finite-partners-over-compact-sets.md), there is a joint graph on a small one-sided patch of the form
$$
                    B_a(z)=b+\lambda z^\beta+o(|z|^\beta),
                          \qquad \beta>0,\quad \lambda\ne0 .
$$
Only the initial splitting there is used, before any assumption of two distinct branches. We verify that on the punctured edge a simple remote row is available. Take a nonzero row with $V_i(0,b+v)=c v^m+O(v^{m+1})$, $c\ne0$. Its order is finite by the incident growth ray argument in the simple root proof. On the scale $|z|\le r$, $|v|\le C r^\beta$, the field is $O(r^{\beta m})$. Indeed integrate the mixed equation in the first variable from zero and the second from the graph to get
$$
 V_i(z,b+v)=V_i(0,b+v)-V_i(0,B_a(z))
              -p\int_{B_a(z)}^{b+v}\int_0^z V_i(u,w)\,du\,dw .
$$
Use subpatches given by conformal half-disks of radius comparable to $r$ and segments in those parameter disks. Choose $C$ large enough for the graph values. The last term costs at most $C' r^{1+\beta}$ times the supremum there and can be absorbed. The same formula after differentiation in $v$ now gives
$$
        V_{i,w}(z,B_a(z))\sim m c\lambda^{m-1} z^{\beta(m-1)} .
$$
For the edge values, scale $v=z^\beta u$ and divide the field by $z^{\beta m}$. It tends uniformly on bounded $u$ sets to $c(u^m-\lambda^m)$. The simple root contour about $\lambda$ gives the selected graph up to the punctured edge with continuous first derivatives locally there. Thus $R^a\ne0$ at those points.

If $B_a'=0$ at a nonanalytic point of this punctured interval, choose a nonzero row killing $R^a$. Its remote order is at least two, and its physical order is one or two as just shown. The [tangency theorem](tangency-at-the-wall.md) forces analyticity there, a contradiction. Hence $B_a'\ne0$. At each such nonanalytic point [matching orders](matching-orders-at-a-wall.md) now implies the remote orders are also one and two, so $\det(R^a,(R^a)')\ne0$ by the mixed equation. This proves (2) on an open neighborhood of the point.

A countable subcover of the regular intervals suffices to cover the nonanalytic points in each punctured patch. By the local assertion they are countable, and the center adds at most one point. Another countable subcover gives countability on the entire projected interval.

Finally apply [Sections 1–2 of the distribution theorem](distributed-nonanalytic-points.md). If the claimed length did not exist, we could take matches for which every arc with at most countably many nonanalytic points has length less than $1/n$. The finite projection in that argument would give just such an interval of uniformly positive length whenever a bounded continuation reached a wall with fixed positive clearance of the free coordinate. This is now impossible. The Green function estimate and limiting obstacle argument there give the contradiction. A contained distinct competitor would give a whole analytic component, also prohibited. This proves the theorem.

## 7. Walls analytic almost everywhere with no Hölder exponent at the exceptional points

Partition the angle circle into $n$ equal closed intervals sharing their endpoints. In each take the affine copy of the middle-thirds Cantor set, including both endpoints. Write $K_n$ for their union. Set the polar radius equal to one on $K_n$. In each complementary gap $(a,a+l)$ set
$$
          r_n(\theta)=1+\frac{l^2}{\log(10/l)}
                               f((\theta-a)/l),\qquad f(t)=t^3(1-t)^3.
$$
We may also multiply the perturbation in each gap by any separately chosen constant in $[1,2]$. The resulting walls converge in $C^2$ to the unit circle and are strictly convex for all sufficiently large $n$. Indeed the first two derivatives of the perturbation extend by zero on $K_n$. Their gap bounds are $O(l/\log(10/l))$ and $O(1/\log(10/l))$, and both vanish at the endpoints of every fixed gap. To verify differentiation at a Cantor point, integrate the extended candidate derivative over a segment. Each whole gap contributes zero, the Cantor set is null, and only the partial endpoint gaps contribute. This applies to both derivatives.

At every point of $K_n$, every neighborhood contains arbitrarily short whole gaps. Comparing the second derivative at a gap midpoint and its endpoint excludes every positive Hölder exponent there, since $f''(1/2)\ne0$. The polar angle is a regular local coordinate on the wall. Thus precisely the points above $K_n$ are nonanalytic. They have zero arclength, but each arc meeting them contains uncountably many. The maximum length of an analytic arc tends to zero by the uniform speed bound.

Apply the theorem to the compact family of these walls together with the limit circle. For all sufficiently large $n$ in this sequence **each single direction** identifies the corresponding obstacle throughout the fixed positive frequency band, against arbitrary admissible competitors. The length-zero conclusion alone would give no restriction on any of these examples.

**What worked.** On a perfect set the moment identities determine an analytic differential equation whose solutions give compatible reference fields. The error at a nearby center affects the reference by only the distance times a mean error. Comparing the two centers after rescaling rules out even a perfect set of arclength zero.

**Where this stops.** The necessary arc may contain countably many nonanalytic points, or be entirely analytic. The argument gives no explicit value of $\ell$ and leaves unrestricted analytic obstacles and higher dimensions to be addressed separately.

[Checks](check_countable_wall.py) verify the moment equations, the two velocity formulas and the scaling estimates on finite polynomial models. They do not replace the convergence arguments.

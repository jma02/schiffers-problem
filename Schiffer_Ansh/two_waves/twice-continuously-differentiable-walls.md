# A necessary arc of almost everywhere analyticity on an arbitrary planar $C^2$ wall

**Theorem.** Let $\mathcal K$ be a compact family of nonempty bounded planar sound-soft obstacles with $C^2$ boundaries and connected exteriors. Use $C^2$ convergence of regular parametrizations of the finitely many boundary components. Fix $0<k_-\le k_+<\infty$. There is a number $\ell>0$, depending only on $\mathcal K$ and this band, with the following property.

Let $D\in\mathcal K$, $k\in[k_-,k_+]$, $d\in S^1$ and let $D'$ be any other bounded $C^2$ sound-soft obstacle with connected exterior. If
$$
          u_D^\infty(\hat x,d,k)=u_{D'}^\infty(\hat x,d,k)
                                  \qquad (\hat x\in S^1),                  \tag{1}
$$
then there is an open arc $I\subset\partial D$ of length at least $\ell$ such that
$$
          |I\setminus A|=0,\qquad
          A=\{x\in\partial D:\partial D\text{ is real analytic near }x\}.   \tag{2}
$$
Here $D'\ne D$ and length is arclength. There is no assumption of compactness on the competitors. We can decrease $\ell$ below the minimum component length on the compact family.

**Consequences.** One prescribed plane wave identifies $D$ if every length-$\ell$ arc of its wall contains a positive length of nonanalytic points. In particular $|A|<\ell$ suffices, even if the analytic arcs are dense. These statements apply to any two prescribed distinct directions as well. A common threshold exists in some $C^2$ neighborhood of each fixed admissible true obstacle, by the convergent-sequence argument in the [preceding proof](holder-walls-and-two-derivatives.md). The theorem does not say that $I$ is analytic at every point.

The preceding proof assumed local Hölder continuity of the second derivative off a null set to get (2). Here we prove the required local assertion by contradiction at a density point. We retain its notation for the comparison fields, and give the estimates replacing the regularity and power improvement steps. All derivatives of order two along the edge below can be taken in the weak sense.

## 1. A set of contacts of positive length

In the notation of [Section 1 of the preceding proof](holder-walls-and-two-derivatives.md), take a $C^2$ wall interval with the regular common zero graph $w=B_a(z)$ in the fluid on a fixed determination. Thus the two real quadratures $V_i$ of the total field complexified in $z=x_1+i x_2,w=x_1-i x_2$ satisfy $V_{i,zw}=-pV_i$, $p=k^2/4$. The second coordinate is free, meaning $B_a(z)$ is in the open conjugate fluid. Use the physical determination at $(z,\bar z)$ and reach the graph by continuing the second coordinate along the chosen path. Assume
$$
 q^a=V_z(z,\bar z)\ne0,\qquad R^a=V_w(z,B_a(z))\ne0,\qquad
 B_a'\ne0,\qquad \det(R^a,(R^a)')\ne0 .                               \tag{3}
$$
These are the regularity conditions (2) there. The primes in (3) are complex derivatives from the fluid.

We claim that the nonanalytic points on this interval have length zero. Suppose otherwise. At those points the [matching-orders theorem](matching-orders-at-a-wall.md), valid on $C^2$ walls, gives
$$
                   V_z(z,B_a(z))=U_a q^a,\qquad U_a\ne0 .               \tag{4}
$$
Indeed the physical and remote smallest orders are one and $B_a'\ne0$, so the two linear functionals on rows have the same kernel. Restrict locally to an interval on which one fixed physical derivative row never vanishes, defining $U_a$ by the quotient in that row. Split the nonanalytic points into the two measurable sets $U_a=1$ and $U_a\ne1$. Fix one of positive length and denote it by $P$. We will use (4) on this entire set.

Here are the regularity facts needed to select the center. In a graph coordinate $x$ write $z(x)=x+i y(x)$ with $y\in C^2$. The following edge functions have locally square integrable second derivatives with vanishing mean oscillation in the sense
$$
   \lim_{\delta\downarrow0}\ \sup_{J,\ |J|\le\delta}
        \left(\operatorname{avg}_J |f''-(f'')_J|^2\right)^{1/2}=0,\qquad
             (h)_J=\operatorname{avg}_J h=\frac{1}{|J|}\int_J h .                   \tag{5}
$$
Use compactly contained intervals in each chart. The functions are $B_a(z(x))$ and $V_i(z(x),B(z(x)))$ for holomorphic trial graphs $B$ near the arriving value. In addition the first derivative in $x$ of $q^a$ has this property of vanishing mean oscillation. The notation $\operatorname{avg}_J$ in (5) means the integral over $J$ divided by $|J|$. We justify these assertions.

* In a regular upper half-disk conformal chart $Z(t)$, $Z'$ is Hölder continuous and nonzero up to a smaller diameter by conformal boundary regularity. The boundary imaginary part of a local $\log Z'$ is the tangent angle composed with the chart, hence $C^1$. Its derivative is continuous. The real part of the derivative of $\log Z'$ is locally, up to sign and a smooth term, the Hilbert transform of this continuous derivative with a cutoff. This follows by subtracting the Schwarz integral for the cutoff boundary data and reflecting the difference, then differentiating in distributions.
* For clarity, the Hilbert transform of compactly supported continuous data has the oscillation property in (5). On an interval $J$ centered at $t_0$, subtract the value at $t_0$ times a fixed smooth cutoff equal to one on a neighborhood of the working patch. The removed transform has uniformly bounded derivative there. The data on $2J$ contribute at most $C\omega(2|J|)$ in root mean square by the $L^2$ Hilbert transform inequality, where $\omega$ is a modulus of continuity. On doubled annuli out to a fixed small distance the oscillation from the kernel difference is bounded by $C\sum_{j\ge1}2^{-j}\omega(C2^j|J|)$ with the modulus bounded by a constant. The more distant part costs $O(|J|)$. This tends to zero. Multiplication by a Hölder function preserves (5), since local root mean squares of a function with bounded mean oscillation grow at most as $C(1+|\log |J||)$ by successive doublings. A regular bi-Lipschitz change of the interval variable also preserves (5) by change of variables and comparison to the mean on the image. Consequently $Z''$ on the diameter has (5).
* The physical field pulled back by $Z$ satisfies $\Delta u=-k^2|Z'|^2u$ with zero diameter trace. Its second derivatives are Hölder continuous on a smaller closed patch by the boundary estimates for the Poisson equation. Thus $q^a(Z(t))Z'(t)$ is $C^{1,\gamma}$ for some $\gamma>0$. Taking the derivative of the quotient and changing to $x$ gives the assertion about $q^a$.
* For a trial graph define on the edge
$$
       V_{i,z}(z,B)-q_i^a=-p\int_{\bar z}^{B} V_i(z,v)\,dv .             \tag{6}
$$
The integral has continuous first derivative, also for $B_a$, by the one-sided continuous first derivatives of the field and the simple root formula. The same applies to $V_{i,w}(z,B)$, using holomorphy in the free coordinate and $V_{i,zw}=-pV_i$. Differentiate the moving trace using (6). For $B_a$ solve its first derivative from one nonvanishing $R_i^a$ first. This proves (5) for the claimed functions. More precisely their second derivatives are continuous terms plus Hölder multiples of the first derivatives of $q^a$. These computations require no bounded second derivative of $B_a$.

Choose a density point of $P$ in $P$ which is a square mean Lebesgue point of the first derivatives of $q^a$. Such points have full measure in $P$ by differentiation of integrals. The last description shows this choice works simultaneously for the arriving graph and all analytic trial graphs at the point. Rigid motions and regular $C^2$ changes of graph coordinate preserve these properties. Center at this point with horizontal tangent and fluid above, so $z(0)=0$, $z'(0)=1$ and $B_a(0)=b\ne0$. Choose real rows so $q_1^a(0)\ne0$ and $q_2^a(0)=0$. Then $R_1^a(0)\ne0$, $R_2^a(0)=0$, and
$$
                   V_{2,ww}(0,b)\ne0                                  \tag{7}
$$
by (3), (4) and $(R_2^a)'=B_a'V_{2,ww}$ on the graph. The two physical orders are one and two by matching orders. In this basis the quotient defining $U_a$ may be taken in row one near zero, without changing it on $P$.

## 2. A product bound on shrinking intervals

For an interval $I_0$ let $[g]_{I_0}=(\operatorname{avg}_{I_0}|g|^2)^{1/2}$. We need a bound valid on each interval containing $0$ for a finite vector $h$ with $h(0)=h'(0)=0$. Write $f=h''$ and suppose
$$
              [f]_{I_0}\le\epsilon,\qquad
             [f-(f)_J]_J\le\epsilon \quad(J\subset I_0).
$$
Then, with an absolute constant independent of the interval,
$$
        [\,|h|\,|h''|\,]_{I_0}+[\,|h'|^2\,]_{I_0}
                                \le C\epsilon [h]_{I_0}.                \tag{8}
$$

For any $J\subset I_0$ of length $l$, approximate $h$ there by the quadratic with constant second derivative $(f)_J$ and the initial value and slope of $h$ at the left endpoint. Integration bounds the errors in value and slope by $\epsilon l^2$ and $\epsilon l$. The norm equivalence for quadratic polynomials rescaled to the unit interval gives
$$
 \sup_J |h| + l\sup_J |h'| + l^2 |(f)_J|
            \le C_0\left(\operatorname{avg}_J |h|+\epsilon l^2\right).               \tag{9}
$$
For the first product in (8) take the maximal dyadic subintervals of $I_0$ with $[f]_J>K\epsilon$, $K>2C_0+2$. They are disjoint, $[f]_J\le\sqrt2 K\epsilon$ by their parents and $|(f)_J|\ge(K-1)\epsilon$. Hence (9) absorbs $\epsilon l^2$ and gives $\sup_J |h|\le C\operatorname{avg}_J|h|$. Integrate the squared product on these intervals. Off them $|f|\le K\epsilon$ almost everywhere by differentiation. This proves the first bound.

For the second, set $H(x)=\sup_{x\in J\subset I_0}\operatorname{avg}_J |h|$. Integration from zero gives $\sup|h|\le\epsilon |I_0|^2$. Use an interval containing $x$ of length $(H(x)/\epsilon)^{1/2}$ in (9) to obtain $|h'(x)|^2\le C\epsilon H(x)$. The zero cases are immediate. The $L^2$ maximal inequality proves (8).

## 3. Two estimates for an analytic approximation

Use a chart $Z$ as in Section 1 normalized by $Z(0)=0,Z'(0)=1$. For real $t$ let $x(t)=\Re Z(t)$, $J_r=x((-r,r))$. Write $[g]_r=[g]_{J_r}$ in physical graph coordinates, equivalent uniformly to the root mean square in $t$ on $(-r,r)$. All differentiations of errors and kernels in this section are in **physical $x$**, so $z(x)$ has bounded second derivatives. The conformal parameter is used later for holomorphic functions.

Fix an integer $n\ge2$ and an analytic graph $B$ satisfying
$$
                [\Delta]_r=o(r^n),\qquad \Delta=B_a(z)-B(z).            \tag{10}
$$
For $n=2$ choose the quadratic polynomial in $z$ matching the second order expansion at the chosen point, possible by integrating the square mean Lebesgue estimate twice and using $z'(0)=1$. We retain this quadratic part throughout.

Use the exact identities (5), (6), (8) of [the preceding proof](holder-walls-and-two-derivatives.md), which come from integration of the mixed equation and Taylor expansion in the free coordinate. We recall the quantities to specify our estimates. The analytic remote field $Y_i$ has first-axis values $V_i(0,w)$ on the specified path and vanishes on $B$. The physical analytic field $P_i$ has axes $Y_i(z,0)$ and their reflected conjugates. Put
$$
 \begin{aligned}
 R_i&=Y_{i,w}(z,B),\qquad c=R_2/R_1,\qquad H_i=V_i(z,B),\qquad F=H_1,\\
 W_i&=V_i-Y_i=H_i(z)+\int_0^z K(z,w,u)H_i(u)\,du,\qquad
 K(z,w,z)=p(B(z)-w),\\
 H_i&=-R_i\Delta+N_i,\qquad N=N_2-cN_1,\qquad H_2=cF+N .
 \end{aligned}                                                         \tag{11}
$$
The difference formula uses the continuation from the remote end and $K$ is analytic. Each $N_i$ is a sum of a bounded analytic coefficient times $\Delta^2$ and $-\Delta\int_0^1 W_{i,w}(z,B+v\Delta)\,dv$. The first coefficient is analytic in the independent arguments $z,\Delta$. We have $R_1(0)\ne0$, $c(0)=0$ and $c'(0)\ne0$ by (7).

Let $y=\phi(x)$ be the analytic zero arc of $P_1$ and set
$$
 \rho=y(x)-\phi(x),\qquad z_0=x+i\phi(x),\qquad
 r_*(x)=P_{2,y}(x,\phi(x))/P_{1,y}(x,\phi(x)),\qquad
 L(x)=P_2(x,\phi(x)).
$$
Indeed $H_i=o(|x|^2)$ by the quadratic match and $0=P_i(x,y)+2\Re W_i(z,\bar z)$ by (5) of the preceding proof. Thus $P_1$ has the required nonzero vertical derivative and $r_*(0)=0$. We use the vector
$$
                  h=(\Delta,H_1,H_2,\rho),\qquad E(r)=[F]_r .
$$
Then
$$
      E(r)=o(r^n),\qquad [h]_r\le C E(r),\qquad
      \sup_{J_r}|h|=o(r^2),\qquad \sup_{J_r}|h'|=o(r).                  \tag{12}
$$
In fact $H_i=O(|\Delta|)$ and $|F|\ge c_0|\Delta|$ by the simple root in row one. The first physical trace bounds $|\rho|$ by $C(|F|+\int_0^x |F|\,|du|)$, with absolute path length understood. Each entry has zero value, first derivative and square mean second derivative limit at zero by Section 1 and the $o(|x|^2)$ bounds. For the last assertion, integrating a square mean limit twice identifies it with the quadratic coefficient times two. This also gives the last estimate of (12). Thus (8) applies to $h$ with $\epsilon=\epsilon(r)\to0$.

### The additional equation on $P$

Let $S$ be the holomorphic germ with $S(z_0)=\bar z_0$, obtained by inverting $x\mapsto x+i\phi(x)$. On the actual wall let $c_a=R_2^a/R_1^a$ and put
$$
 D_i^a=V_{i,z}(z,B_a)-q_i^a,\qquad
 D_i^0(z)=Y_{i,z}(z,B(z))-P_{i,z}(z,S(z)).
$$
In particular $D_i^0$ is holomorphic in $z$. Both pairs in this subtraction have the **same first argument**, even off the reference wall. In the estimates below $o(E(r))$ denotes a remainder with root mean square at most $\eta(r)E(r)$ where $\eta(r)\to0$. We have
$$
 \begin{aligned}
          D_i^a-D_i^0(z)&=-p b H_i+o(E(r)),\\
          c_a-c(z)&=-\frac{V_{2,ww}(0,b)}{R_1(0)^2}F+o(E(r)).          \tag{13}
 \end{aligned}
$$
Indeed the shifts from $B$ to $B_a$ and from $\bar z$ to $S(z)$ cost $o(E(r))$ since $|\bar z-S(z)|\le C|\rho|$ and the mixed derivatives vanish at the respective central zeros. In $W_{i,z}(z,B)-W_{i,z}(z,\bar z)$ the $H_i'$ terms cancel. The surviving endpoint term is $-p(B-\bar z)H_i$ by (11). The remaining integrals, including the reflected $W_{i,w}$ at the physical pair, cost $O(r E(r))$. For the second line expand the remote derivatives at $B$, using $W_{i,w}$ from (11) and $\Delta=-F/R_1(0)+o(E(r))$.

At **all** points of $P$, $D_2^a-c_aD_1^a=0$ by (4). Since $H_2=cF+N$, (12)–(13) yield on that set
$$
         0=D_2^0(z)-c(z)D_1^0(z)
             +\frac{V_{2,ww}(0,b)D_1^0(0)}{R_1(0)^2} F+o(E(r)).        \tag{14}
$$
Here and below an estimate on $P$ uses the norm on $J_r$ after multiplication by the indicator of $P$. Thus the analytic difference $D_2^0-cD_1^0$ vanishes to order at least $n+1$, since $P$ has density one at zero and $E(r)=o(r^n)$. In fact $z=x+O(x^2)$, so a first nonzero coefficient of degree $j$ has root mean square comparable to $r^j$ on $P\cap J_r$.

* When $U_a\ne1$ on $P$, $D_1^0(0)=(U_a(0)-1)q_1^a(0)\ne0$ and (14) has nonzero coefficient of $F$ by (7).
* When $U_a=1$ on $P$, use $D_1^a=0$ there and the first line of (13), giving $0=D_1^0(z)-pbF+o(E(r))$ on $P$. Thus $D_1^0$ also vanishes to order at least $n+1$.

In either case some complex constant $\gamma$ gives
$$
            [\,{\bf1}_P(F-\gamma z^{n+1})\,]_r
                          \le o(E(r))+O(r^{n+2}).                     \tag{15}
$$

### The equation on the whole interval

Put
$$
   \mathcal I H(x)=\int_0^x K(z(x),\overline{z(x)},z(v))z'(v)H(v)\,dv .
$$
In this formula and in the next computations write the edge values as functions of the real parameter. Subtracting $r_*$ times the first physical trace from the second gives
$$
 \begin{aligned}
 -L/2&=\Re\int_0^x M(x,v)F(v)\,dv+\mathcal E,\\
 M(x,v)&=(c(z(v))-c(z(x)))K(z(x),\overline{z(x)},z(v))z'(v),\\
 \mathcal E&=\Re\big[(c(z)-r_*)(F+\mathcal I F)+N+\mathcal I N\big]
                           +\rho^2 J(x) .                             \tag{16}
 \end{aligned}
$$
The coefficient $J(x)$ is bounded in $C^2$ by the Taylor remainder in the vertical variable. Since $c(0)=r_*(0)=0$, (12) first gives $[L]_r\le C r E(r)=o(r^{n+1})$, so $L$ has analytic order at least $n+2$. Now $Y_{i,z}(z,B)=-B'R_i$, so the order bound after (14) gives $P_{2,z}-cP_{1,z}=O(x^{n+1})$ at $(z_0,\bar z_0)$. At these same arguments $P_{2,z}-r_*P_{1,z}=L'/2$ by the chain rule. Hence
$$
                   c(z_0)-r_*=O(x^{n+1}).
$$
Using this in (16), $M(x,v)=O(|x-v|)$, $[N]_r=o(r^2)E(r)$ and (12), we get $[L]_r\le C r^2 E(r)=o(r^{n+2})$. Thus $L$ has order at least $n+3$.

Two differentiations of (16) in $x$ now give, with $a=-p b c'(0)\ne0$,
$$
               [\,\Re(aF)+L''/2\,]_r
                            \le o(E(r))+o(r^{n+1}).                   \tag{17}
$$
We detail the bounds since an estimate losing a fractional power of $E(r)$ would not suffice here.

1. The integral gives $M_x(x,x)F(x)$ plus an integral with bounded kernel $M_{xx}$, since $M(x,x)=0$. The endpoint coefficient is $-p c'(z)z'(x)^2(B(z)-\bar z)$ and tends to $a$.
2. Write $c(z)-r_*=(c(z_0)-r_*)+\rho J_1$ with $J_1$ bounded in $C^2$. The first coefficient is analytic of order at least $n+1$. Its product with $F+\mathcal I F$ after two derivatives has norm $o(r^{n+1})$ by (12) and $[F'']_r=o(1)$. In detail the coefficient and its first two derivatives cost $O(r^{n+1}),O(r^n),O(r^{n-1})$, respectively, and the corresponding factor derivatives have bounds $o(1),o(r),o(r^2)$ in reverse order.
3. For the remaining products of two entries of $h$, (8) gives $o(E(r))$ for terms with two derivatives on the factors. With fewer derivatives use (12) and the small suprema of the entries and their first derivatives. Coefficients in (11) depending analytically on $\Delta$ have bounded first derivatives and second derivatives bounded by $C(1+|\Delta''|)$. The additional product is covered by (8).
4. Each integral $\mathcal I F$ or $\int_0^1 W_{i,w}(z,B+v\Delta)\,dv$ has supremum at most $Cr E(r)$ and first derivative bounded by $C(|h|+r E(r))$. Its second derivative is bounded almost everywhere by $C(|h|+|h'|+(1+|\Delta''|)r E(r))$, by differentiating the endpoint and the analytic kernel. These bounds and $[h'']_r=o(1)$ suffice for its product with an entry of $h$. The first derivative of the product in the crossed term costs $o(1)$ in supremum for the differentiated entry and $O(E(r))$ in root mean square for the differentiated integral. Finally $[N]_r+[N']_r=o(E(r))$ by these same bounds, sufficient for $(\mathcal I N)''$. All these identities hold for weak second derivatives by the ordinary product and chain rules in one dimension.

This proves (17). If $B$ already gives exact analytic reference identities $L=0$ and $c(z_0)=r_*$, the term $o(r^{n+1})$ in (17) is absent, since only step 2 used it.

## 4. Improving the order at a density point

We use a local compactness observation for holomorphic functions. Suppose $g$ is holomorphic in an upper half-disk, $C^1$ up to its diameter. Take $r_j\downarrow0$, $b_j>0$ and a positive integer $N$ with $b_j\ge c r_j^N$. Suppose
$$
     \left(\frac1{2s}\int_{-s}^s |g(t)|^2\,dt\right)^{1/2}
                   \le C b_j (s/r_j)^N\quad (r_j\le s\le s_0).         \tag{18}
$$
If the real parts of $g(r_j t)/b_j$ are precompact in $L^2(-2,2)$ then the full functions are precompact in $L^2(-1,1)$.

Indeed subtract the Schwarz integral of a smooth cutoff of $\Re g$ on the diameter, supported in $(-s_0/2,s_0/2)$ and equal to the data near zero. The remainder extends holomorphically by reflection. For the integral over $|v|\le 2r_j$, scaling and $L^2$ boundedness of the Hilbert transform give the required precompactness of those boundary values. For $|v|>2r_j$, expand the kernel $1/(v-r_j t)$ through degree $N$ in $t$. After division by $b_j$, both the remainder and its $t$ derivative for $|t|\le1$ are bounded in absolute value by a constant times
$$
          \frac{r_j^{N+1}}{b_j}\int_{|v|>2r_j}
                  \frac{|\Re g(v)|\,|\text{cutoff}(v)|}{|v|^{N+2}}\,dv .
$$
The contribution of a doubled annulus at scale $2^l r_j$ is $O(2^{-l})$ by (18). The analytic remainder from reflection has a bounded scaled Taylor remainder with its first derivative by $b_j\ge c r_j^N$. We are left with polynomials of degree at most $N$ whose $L^2$ norms are bounded by (18) and the bounds on the other terms. Compactness of bounded sets in this finite dimensional space and uniform compactness of the remainders prove the observation.

Apply this with $g(t)=aF(Z(t))$, $N=n+1$. If $E(r)/r^N$ were unbounded, we could take $r_j\to0$ with $b_j=E(r_j)$, $b_j/r_j^N\to\infty$ and $E(s)/s^N\le b_j/r_j^N$ for $r_j\le s\le s_0$. For instance maximize on closed intervals with left endpoints decreasing to zero. This gives (18). By (17) the scaled real parts tend to zero in $L^2(-2,2)$ since $L''=O(x^N)$. But (15) forces the full functions to tend to zero in measure on $(-1,1)$ because the scaled sets $P$ occupy asymptotically full measure there. Precompactness forces their $L^2$ norms to tend to zero, contradicting the normalization and $a\ne0$. Thus $E(r)=O(r^N)$.

Next use **any** sequence $r_j\downarrow0$ with $b_j=r_j^N$. Again (18) holds. The scaled real parts converge in $L^2(-2,2)$ by (17), since $L''$ is analytic of order at least $N$ and $x(r_j t)/r_j\to t$ uniformly. By (15) the full functions converge in measure to $a\gamma t^N$, hence in $L^2(-1,1)$. We have proved
$$
                         [F-\gamma z^N]_r=o(r^N).
$$
Equation (11) and (12) now give $[\Delta+\gamma z^N/R_1(0)]_r=o(r^N)$. Replacing the graph $B$ by $B-\gamma z^N/R_1(0)$ proves (10) with $n$ increased by one. This is a full induction. The compactness argument transfers information from the density set to the entire interval.

## 5. The analytic reference and the last estimate

The successive approximants give expansions at the center to every finite order. For clarity, the estimates in (10), (12) suffice even when pointwise first derivatives are needed. On a fixed small interval each error has bounded first derivative for each fixed approximation. Its supremum on $J_r$ is at most
$$
                       C\big([h]_r+(r[h]_r^2)^{1/3}\big),
$$
by integrating on an interval about a maximum where it retains at least half its size, using a one-sided interval if necessary. A bound on the second derivative in $L^2$ gives a $1/2$ Hölder bound on the first derivative. Difference quotients on a length $r^M$ inside $J_{2r}$ thus control it by $2r^{-M}\sup_{J_{2r}}|h|+Cr^{M/2}$ for $M>1$. Taking the approximation order sufficiently high gives arbitrarily high order pointwise errors in value and first derivative. Constants may depend on each chosen polynomial. The same applies to $W_i$ and its free-coordinate derivatives by (11).

As a result the formal equations in [Section 4 of the preceding proof](holder-walls-and-two-derivatives.md) hold at this point. In detail the physical wall series is supplied by $\rho$, the physical and remote axis series by (11), and the mixed equation by integrated substitution to each finite order. The graph and its reflected graph determine the two physical axes as in [the convergence proof](convergence-when-all-derivative-ratios-agree.md). Agreement of the approximations to any fixed degree follows by uniqueness of expansions in $x$ or $z$ with invertible linear part. Identity (4) holds as a formal identity, since it holds along a sequence in $P$ tending to zero and the quantities have expansions to every order. The series $U$ of the quotient is a unit. If $P$ was chosen with $U_a\ne1$ then $U(0)\ne1$. In the other case $U\equiv1$ as a series, since $U_a=1$ on $P$.

We can therefore use the two-row **formal convergence** step in [Section 1 of the one-wave proof](one-wave-with-short-dense-analytic-arcs.md) just as in Section 4 of the preceding proof. It applies to precisely these two alternatives with physical orders one and two. This gives a convergent reference graph $B$ and physical wall germ with all the constructed coefficients. With that $B$, (10) holds for every $n$, by truncation. The analytic functions $L$ and $c(z_0)-r_*$ vanish identically by the order bounds in Section 3 for all $n$.

In particular the last assertion following (17) gives
$$
               [\,\Re(aF)\,]_r\le\eta(r)[F]_r,\qquad \eta(r)\to0.
$$
There is one fixed reference in this estimate. Return to the conformal parameter $t$ and $g(t)=aF(Z(t))$. By regularity of the change of variables and $a\ne0$ we may fix $R>0$ so that for **every** $0<r\le R$,
$$
             \int_{-r}^r|\Re g|^2\,dt\le\tfrac14\int_{-r}^r |g|^2\,dt .
$$
Integrate these inequalities against $2j r^{-2j-1}\,dr$ and add $R^{-2j}$ times the inequality at $R$. This gives the same estimate on $(-R,R)$ with weight $|t|^{-2j}$ for every integer $j\ge1$. The weighted integrals are finite by the pointwise value estimates to every order.

Finally $g(\tau)/\tau^j$ extends continuously with value zero at the origin from the upper half-disk by the [one-sided power estimate](matching-orders-at-a-wall.md), Section 2. Integrate its square on the half-circle and diameter, taking real parts. The weighted estimate gives
$$
             \frac12\int_{-R}^R |g(t)|^2 |t|^{-2j}\,dt
               \le \pi R^{1-2j}\sup_{|\tau|=R,\ \Im\tau\ge0}|g(\tau)|^2 .
$$
Multiplying by $r^{2j}$ for each $0<r<R$ and letting $j\to\infty$ gives $g=0$ on the diameter. By (12), $\rho=0$ there, contrary to the center belonging to the nonanalytic set. This proves the local claim.

## 6. Global conclusion

Use the projection argument in [Section 6 of the preceding proof](holder-walls-and-two-derivatives.md). We specify why its reduction to regular intervals needs only $C^2$. In the projected patch a scalar complex field has no zero on the boundary of a fixed free-coordinate disk, and a joint component projects onto the whole patch. The polynomial of the zeros has continuous coefficients to the wall by the contour formulas. Its discriminant is nontrivial since a persistent multiple graph gives vanishing analytic Cauchy data on a noncharacteristic arc and a constant graph is excluded by the incident growth ray. Its boundary zeros are null. Off them there are local simple graphs, at least one carrying the two quadratures. The graph derivatives and $\det(R^a,(R^a)')$ are continuous up to smaller wall intervals by the one-sided first derivatives, the simple root formula and $(R^a)'=B_a' V_{ww}$. Neither holomorphic function is identically zero by the same noncharacteristic argument and independence of the two quadratures. Their boundary zeros are null. Zeros of $q^a$ are isolated by the [physical finite-order estimate](matching-orders-at-a-wall.md). Hence a countable collection of intervals satisfying (3) covers the projected base up to a null set. Our local claim gives (2) there.

If no uniform length existed, use the sequence and cutoff in [Sections 1–2 of the distribution theorem](distributed-nonanalytic-points.md), with every arc satisfying (2) shorter than $1/n$ on the $n$th true obstacle. A projected patch as above would have base length bounded below independent of $n$, now impossible. The resulting exclusion of a wall endpoint paired with a free endpoint of fixed clearance gives the Green function gradient estimate and limiting obstacle contradiction of that proof. A contained distinct competitor gives an entire analytic component, also prohibited. All compactness steps there use just $C^2$ convergence of the true obstacles. This proves the theorem.

**What worked.** The derivative comparison (13) keeps the first argument fixed. On the density set, either (14) or the first row of (13) then controls the full complex error. On the entire interval, a quadratic estimate using the oscillation of the second derivatives controls its real part after multiplication by a fixed nonzero number. The rescaling in Section 4 prevents the error from concentrating in the omitted gaps.

**Where this stops.** The length is existential and depends on the compact family and frequency band. The conclusion permits an arc covered up to length zero by analytic pieces, including a wholly analytic component. The planar argument uses one complex variable for the boundary parameter and gives no conclusion in higher dimensions.

[Checks](check_twice_differentiable.py) verify the signs in the two density equations and test the product, weight and rescaling calculations. They do not certify the analytic argument.

# Two branches at a multiple zero over a wall

Let $D$ be a bounded nonempty planar sound-soft obstacle with $C^2$ boundary and connected exterior $E$. Fix $k>0$ and two different incident directions in advance. They may be opposite. Write $V$ for the column of the real and imaginary parts of the two total fields, continued in the independent variables $z=x_1+i x_2$, $w=x_1-i x_2$. Thus $V_{zw}=-pV$ with $p=k^2/4$. The proof also works with just the two real entries from one plane wave.

Suppose joint zero curves approach $(0,b)$, where $0\in\partial E$ has horizontal tangent with fluid above and $b\in E^*=\{\bar z:z\in E\}$. Work on one determination, using a path in the second variable from the physical zero to $b$ as in the [matching-orders proof](matching-orders-at-a-wall.md). Count distinct values of $w$ on joint curves over the same nearby fluid point $z$. Do not count multiplicities or isolated zeros. **Assume there are at least two such values tending to $b$ for arbitrarily small $z$.**

**Theorem.** There is a positive integer $n$ with the following properties.

1. Near the contact, the joint curves on the fluid side are graphs $w=b+t_j(z)$ with
$$
             t_j(z)=\lambda_j z^{1/n}+O(|z|^{2/n}).               \tag{1}
$$
   Here the $\lambda_j$ are distinct and nonzero. Each graph has a convergent series in $z^{1/n}$. In the reverse direction it lies on a holomorphic graph $z=Z_j(w-b)$ through the contact, with $Z_j(t)=\lambda_j^{-n}t^n+O(t^{n+1})$.
2. For **every** nonzero constant complex row combination $V_i$, let $m_i$ be the vanishing order of $f_i(v)=V_i(0,b+v)$ at $v=0$. Every ratio $\zeta=\lambda_l/\lambda_j$ satisfies $\zeta^{m_i}=1$. In particular the number of graphs is bounded by the greatest common divisor of the remote orders. If $n>1$ and $l\ne j$, then $\zeta^{n+1}\ne1$. If $n>1$ and there are at least three graphs, all their $\lambda_j^n$ are equal.
3. The physical wall $x_2=\phi(x_1)$ has convergent series for $\phi(x)$ and $\phi(-x)$ in $x^{1/n}$ for small $x\ge0$. At $n=1$ the wall is real analytic through zero. For every $n$, a $C^\infty$ wall is necessarily real analytic at this contact.

The multiplicity assumption here is on the **number of branches**. A high order zero with only one joint branch does not satisfy it. In particular the theorem does not require any first derivative of $V$ to be nonzero at $(0,b)$. For two obstacles giving the same patterns, a real analytic arc of the second boundary in $E$ exposed to the common unbounded exterior gives joint zeros by Rellich uniqueness and the Dirichlet condition. The theorem applies wherever continuation gives the stated configuration.

## 1. A sector on which to compare two roots

We recall the input from [finite partner counts over compact sets](finite-partners-over-compact-sets.md), Sections 1–3 and 5. For one wave on a sufficiently small fluid patch, its joint curves approaching this point split into finitely many holomorphic graphs
$$
                    t_j(z)=\lambda_j z^\beta+o(|z|^\beta),        \tag{2}
$$
for a common $\beta>0$ and distinct nonzero coefficients. Fix a branch of the power through the upper fluid. To make the use of the earlier estimates precise, the contour polynomial in Section 1 gives a finite continuous family of offsets over an open half-disk in a conformal parameter $\tau$ with $z/\tau\to1$. If the leading term before (4) there survives, use (7) of the [simple-zero proof](finite-partners-at-a-simple-remote-zero.md) and the estimates preceding it. For that row the equation is
$$
        c t^m+C\tau^j+o(|t|^m+|\tau|^j)=0,\qquad cC\ne0,
$$
where $j$ is the smaller of the physical order and the order of $B(\cdot,b)$ in that proof. The estimate is uniform also for trial $t$ on the indicated scale. Thus $t/\tau^{j/m}$ approaches the finite set of simple nonzero roots of $c v^m+C$. Each occupied disk about such a root has exactly one root there by Rouché's theorem, and occupancy is constant by connectedness. In the cancellation case, (10)–(13) and the last paragraph of Section 3 of the compact-set proof give (2) directly. Section 5 excludes the case of offsets flat to all orders. For two waves, keep the graphs of the first on which the other two entries vanish identically. The identity theorem justifies this selection.

Take any two of the graphs. On a smaller open sector strictly inside the fluid, invert $t=t_1(z)$ about an interior ray. Write
$$
   z=Z(t)\sim A t^\alpha,\qquad Z'(t)\sim\alpha A t^{\alpha-1},
   \qquad \alpha=1/\beta,\qquad t_2(Z(t))=t h(t),\quad
   h(t)\to\zeta=\lambda_2/\lambda_1\ne1.                         \tag{3}
$$
Here $A\ne0$. Indeed on a disk of small fixed relative radius centered at a chosen $(t/\lambda_1)^{1/\beta}$ the rescaled equation converges to the equation for its leading power, with a simple root at the center in rescaled coordinates. Rouché's theorem gives the inverse on a narrow sector in $t$, and Cauchy estimates give the derivative on a slightly smaller one.

By [Section 2 of the matching-orders proof](matching-orders-at-a-wall.md), every nonzero row has
$$
                 f_i(v)=c_i v^{m_i}+O(v^{m_i+1}),\qquad c_i\ne0.
$$
The orders are finite. The real entries are independent even for opposite incidences. Choose two rows with $m_1<m_2$ by cancelling a lowest coefficient. The rows need not be real. Below the subscript on $f_i$ or $V_i$ refers to a row, independently of the labeling of graphs.

## 2. Comparing the two branches

Put $U_i(t,v)=V_i(Z(t),b+v)$ and $W_i=\partial_v U_i$. The first root and the mixed equation give
$$
 \begin{aligned}
 U_i(t,v)&=\int_t^v W_i(t,y)\,dy,\\
 W_i(t,v)&=f_i'(v)-p\int_0^t Z'(u)\int_u^v W_i(u,y)\,dy\,du .
 \end{aligned}                                                     \tag{4}
$$
The integral from zero can be taken along a ray by continuity at zero and (3). We use (4) also to define $W_i$ for trial $Z$, with $Z(0)=0$ and
$$
                       |Z'(t)|\le B |t|^{a-1},\qquad a>0.         \tag{5}
$$
Work either on a ray, with continuously differentiable trials away from zero and derivative with respect to the complex coordinate on the ray, or on a disk with holomorphic trials. In both cases (4) has a unique bounded solution for small $t$ and $v$ in a fixed disk, holomorphic in $v$. Indeed the norm of its integral operator is bounded by a constant times $B |t|^a$ on initial ray segments, uniformly in direction. Successive substitution also gives joint holomorphy on a bidisk in the holomorphic case.

We give error estimates including one derivative so that the convergence argument below applies to the actual solution on a ray. In this section write $m=m_i$, $c=c_i$, $r=|t|$ and $D_t=t\partial_t$. On $|v|\le C_0 r$ for any fixed $C_0>2$,
$$
 W_i(t,v)= f_i'(v)-p c\int_0^t Z'(u)(v^m-u^m)\,du
                          +O(r^{m+a+1}).                          \tag{6}
$$
The same error bound holds after $D_t$ at fixed $v$ or $r\partial_v$. For two trials satisfying (5) with $|Z_1'-Z_2'|\le K|t|^{q-1}$, $q\ge a$, the **difference of the errors** has bound $O(K r^{m+q+1})$ including these derivatives.

Indeed on the segment up to $t$ with the indicated $v$ disk the operator in (4) has norm $O(r^{a+1})$ and the difference of operators has norm $O(Kr^{q+1})$. The initial function is $O(r^{m-1})$. One iteration on the higher terms of $f_i'$ costs $O(r^{m+a+1})$, and two or more iterations on $f_i'$ cost $O(r^{m+2a+1})$. In differences one operator is replaced by its difference, with the resulting geometric sums still bounded. Differentiating the outer integral evaluates its integrand at the endpoint, with the factor $t$ restoring the length. For the $v$ derivative use Cauchy estimates on a larger disk.

For a scalar variable $H$ near $\zeta$ set
$$
 F_i(t,H;Z)=\frac{\int_t^{tH}W_i(t,v)\,dv}{m_i c_i t^{m_i}},
 \qquad
 F_i^0(t,H)=\frac{f_i(tH)-f_i(t)}{m_i c_i t^{m_i}} .
$$
On the actual solution $F_i(t,h(t);Z)=0$. By (6) its limit gives $\zeta^{m_i}=1$ for every row. This proves the greatest common divisor bound, since distinct graphs give different ratios to a fixed one.

The limiting equation $(H^{m_i}-1)/m_i=0$ has derivative $1/\zeta$ at this root. Write $h_i(t;Z)$ and $h_i^0(t)$ for the unique nearby roots of $F_i$ and $F_i^0$, respectively. The latter is holomorphic through zero. To compute their difference, integrate (6) at $H=\zeta$, using $\zeta^{m+1}=\zeta$. This gives
$$
 F_i(t,\zeta;Z)-F_i^0(t,\zeta)
  =-\frac{p(\zeta-1)t}{m}
       \left(\frac{Z(t)}{m+1}-\int_0^t Z'(u)(u/t)^m\,du\right)
      +O(r^{a+2}).
$$
For $m>0$ write $(D_t+m)^{-1}Z=\int_0^1 x^{m-1}Z(xt)\,dx$. Integration by parts now gives
$$
 \begin{aligned}
 h_i(t;Z)&=h_i^0(t)+p\zeta(\zeta-1)t L_i Z+E_i(Z),\\
 L_i&=\frac{1-D_t}{(m_i+1)(D_t+m_i)},\\
 |E_i(Z)|+|D_t E_i(Z)|&\le C r^{a+2},\\
 |E_i(Z_1)-E_i(Z_2)|+|D_t(E_i(Z_1)-E_i(Z_2))|
                           &\le C K r^{q+2}.                     \tag{7}
 \end{aligned}
$$
For detail on these estimates, on a fixed small circle around $\zeta$ the perturbation $F_i-F_i^0$ is $O(r^{a+1})$, its difference is $O(Kr^{q+1})$, and $F_i^0$ differs from the limiting polynomial by $O(r)$. These bounds hold after $D_t$ at fixed $H$ and after differentiation in $H$, by (6). The simple root is the contour integral of $H\partial_H F_i/F_i$ divided by $2\pi i$. The denominator stays bounded away from zero there. The linear change about the limiting polynomial is evaluation of the perturbation at $\zeta$ times $-\zeta$. In subtracting the two root integrals, all remaining terms contain the perturbation times either the $O(r)$ change in the base or another perturbation. Differentiating the integrals or taking differences therefore gives exactly the bounds in (7).

The two roots agree for the actual $Z$. Therefore
$$
 \begin{aligned}
 LZ&=g+N(Z),\\
 g(t)&=\frac{h_2^0(t)-h_1^0(t)}{p\zeta(\zeta-1)t},\qquad
 N(Z)=\frac{E_2(Z)-E_1(Z)}{p\zeta(\zeta-1)t},\\
 L=L_1-L_2&=\frac{m_2-m_1}{(m_1+1)(m_2+1)}
       \frac{(1-D_t)(D_t+m_1+m_2+1)}{(D_t+m_1)(D_t+m_2)} .
 \end{aligned}                                                     \tag{8}
$$
The fractions in $D_t$ can equivalently be read by partial fractions. The function $g$ is holomorphic at zero and $N$ gains one power in the estimates (5), (7), including in differences.

## 3. The exponent and convergence

Denote by $L(\sigma)$ the scalar in the last line of (8) with $D_t$ replaced by $\sigma$. For the solution (3), the integral formulas with $a=\alpha$ give
$$
                g(t)=A L(\alpha)t^\alpha+o(|t|^\alpha).
$$
For $\alpha>0$ the only zero of $L(\alpha)$ is $1$. Hence $\alpha$ is a positive integer $n$, since otherwise the displayed leading order contradicts analyticity of $g$. When $n=1$ we get $g=o(t)$, and for $n>1$ the order of $g$ is exactly $n$. In particular $g=O(t^2)$ in all cases.

Put $A_1=A$ if $n=1$ and $A_1=0$ otherwise. We have $Z=A_1t+o(t)$ and $Z'=A_1+o(1)$. We next prove convergence at zero, including the case $n=1$ where the linear term is invisible to $L$.

Use the norm
$$
              \|Y\|_2=\sup_{0<|t|<R}
                 \frac{|Y(t)|+|D_tY(t)|}{|t|^2}
$$
on a ray or a holomorphic disk, extending by zero at the center. On these Banach spaces $L$ has a bounded inverse $T$ independent of $R$. In fact the reciprocal of $L(\sigma)$ is a constant plus simple fractions at $1$ and $-M$, where $M=m_1+m_2+1$. Use
$$
 (D_t-1)^{-1}F=\int_0^1 x^{-2}F(xt)\,dx,\qquad
 (D_t+M)^{-1}F=\int_0^1 x^{M-1}F(xt)\,dx .
$$
These are bounded in the indicated norm and commute with $D_t$. The partial fraction identities hold for the operators by integration, since for distinct $a,b$ among $-1,m_1,m_2,M$ the difference of the two inverses of $D_t+a,D_t+b$ equals $b-a$ times their product, by Fubini.

Also, $LY=0$ and $Y=o(t)$ on a ray imply $Y=0$. To see this, put $P=(D_t+m_1)^{-1}(D_t+m_2)^{-1}Y=o(t)$. Then $(1-D_t)(D_t+M)P=0$, so $P$ is a linear combination of $t$ and $t^{-M}$. Both coefficients vanish, and applying the two first order operators recovers $Y=0$.

For the actual solution use (7) with $a=1$. The right side of (8) has finite norm. Since $L(A_1t)=0$, the ray kernel calculation gives
$$
              Z=A_1t+Y,\qquad Y=T\big(g+N(A_1t+Y)\big).           \tag{9}
$$
In particular the actual $Y$ has finite norm, without assuming a second derivative at zero. Fix $B=|A_1|+2$ in (5). With this bound the norm of the right side of (9) is bounded by a constant independent of $R$ for small $R$. Take a closed ball of larger radius in the norm above and then reduce $R$ so that every trial in the ball satisfies (5) for $Z=A_1t+Y$. For two such trials take $q=2$, $K=\|Y_1-Y_2\|_2$ in (7). The right side of (9) has Lipschitz constant $O(R)$. The disk problem thus has a holomorphic solution by contraction. Its restriction to the ray and the actual solution coincide by the same contraction estimate. They agree throughout the sector by the identity theorem.

We have proved holomorphic continuation of $Z$ through zero. Factoring out $t^n$ and taking a holomorphic $n$-th root of the remaining unit gives an invertible analytic parameter. Consequently the chosen $t_1(z)$ has a convergent expansion in $z^{1/n}$, first on the sector and then on the small connected fluid patch by the identity theorem. This proves (1) for every graph by repeating the argument with that graph first.

## 4. Restrictions on the leading coefficients

Suppose $n>1$. Fix the first branch and the two rows as before. For each row choose the holomorphic coordinate $\psi_i$ satisfying $f_i(v)=c_i\psi_i(v)^{m_i}$, $\psi_i'(0)=1$, $\psi_i(0)=0$. Set
$$
                P(y)=\psi_2(\psi_1^{-1}(y))=y+\sum_{j\ge2}P_j y^j.
$$
The reference roots are $t h_i^0(t)=\psi_i^{-1}(\zeta\psi_i(t))$. At $y=\psi_1(t)$ we have
$$
       \psi_2(t h_2^0(t))-\psi_2(t h_1^0(t))
                 =\zeta P(y)-P(\zeta y).
$$
The left side has leading term $p\zeta(\zeta-1) A L(n)t^{n+2}$, by (8) and $\psi_2'(0)=1$. Comparison at degree $n+2$ gives
$$
         -P_{n+2}(1+\zeta+\cdots+\zeta^n)=p A L(n)\ne0.           \tag{10}
$$
In particular $\zeta^{n+1}\ne1$. If the first branch has at least two others to compare with, the same nonzero sum in (10) occurs at two different roots of unity. Its ratio to its complex conjugate is $\zeta^n$, so both roots have the same $n$-th power $u$. Their sums are $(u\zeta-1)/(\zeta-1)$. Equality at different $\zeta$ forces $u=1$. This proves the assertion about three or more graphs.

## 5. Returning to the physical wall

For a real row write $G_i(z)=V_i(z,0)$ on the physical determination. First $V_i(Z(t),b)$ extends holomorphically in $t$ by (4) with the now holomorphic $Z$. To see why this passes to $G_i$, integrate the mixed equation from $(0,b)$ along the chosen reverse path to $w=0$. With $J_b$ denoting a primitive in $w$ starting at $b$ along that path, one has
$$
 V_i(Z(t),w)=V_i(0,w)+V_i(Z(t),b)
           -p\int_0^t Z'(u)\,J_b V_i(Z(u),\cdot)(w)\,du .          \tag{11}
$$
Indeed $V_i(0,b)=0$. Use a finite length path in the lifted conjugate fluid with the physical endpoint included. On continuous functions along the parametrized path $J_b$ has norm bounded by the path length, also if the projection crosses itself. Equation (11) therefore defines a holomorphic function of $t$ by uniformly convergent iteration for small $t$, agreeing with the original solution on the sector. At the endpoint it gives a convergent series for $G_i(z)$ in $z^{1/n}$. The identity extends over the small physical fluid patch. By the physical order calculation in [Section 2 of the matching-orders proof](matching-orders-at-a-wall.md) and real symmetry,
$$
                    G_i(z)=a_i z^{h_i}+o(|z|^{h_i}),
                 \qquad h_i\ge1,\quad a_i\in i\mathbb R\setminus\{0\}.
$$

Let $I$ denote integration in $z$ from zero. On the physical slice the mixed equation with data on both axes gives
$$
            V_i(z,\bar z)=2\Re\sum_{\ell\ge0}
                 \frac{(-p\bar z)^\ell}{\ell!}\,I^\ell G_i(z).    \tag{12}
$$
This follows by differentiating the series with the two coordinates independent and matching the axis values, which are conjugate for a real row and vanish at zero. Uniqueness follows by double integration. Integrating each nonnegative power $z^{j/n}$ raises the exponent by one and divides by $1+j/n$. Thus the series converges also on slightly enlarged sectors around each tangent direction on the chosen root determination, and gives the boundary values by continuity.

Substitute $z=x(\pm1+i v)$, $x>0$, into (12) and divide by $x^{h_i}$. The result is real analytic in $x^{1/n},v$ near $(0,0)$, with constant-in-$x$ term $2\Re(a_i(\pm1+i v)^{h_i})$. Its zero at $v=0$ is simple. The implicit function theorem gives the claimed convergent series since $\phi(\pm x)/x\to0$ and the trace is zero. At $n=1$ use signed $x$ and $z=x(1+i v)$ on both sides to get one analytic function. In general, if the wall is $C^\infty$, comparison with Taylor expansions of every finite order excludes any noninteger powers, and the integer powers on the two sides match with the required signs. Hence the series give one analytic wall.

## What the argument resolves

The second root made it possible to eliminate the unknown value of the field along the wall coordinate in (4). Two different row orders then left only the positive resonance $1$ in (8). The [symbolic checks](check_multiple_wall_branches.py) verify the leading integral, the inverse and the coefficient test. They do not supply convergence, which is proved in Section 3. If only one root is present, (4) still holds but there is no second equation for the coordinate $Z$. A counterexample could also avoid this contact altogether. The result does not decide uniqueness for two prescribed directions.

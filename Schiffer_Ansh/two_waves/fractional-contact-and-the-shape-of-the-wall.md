# Fractional contact determines a term in the shape of the wall

Let $D$ be a bounded nonempty planar sound-soft obstacle with $C^2$ boundary and connected exterior $E$. Fix $k>0$ and two distinct plane wave directions, including the possibility of opposite incidences. In independent coordinates $z=x_1+i x_2$ and $w=x_1-i x_2$, let $V$ be the column of the two real and two imaginary parts of the total fields, complexified together. The same conclusions using two real entries apply to one prescribed wave.

Suppose common zero curve germs on a fixed determination approach $(0,b)$ with $0\in\partial E$ and $b\in E^*=\{\bar z:z\in E\}$. Use coordinates with real tangent and fluid locally above the wall. Write the wall as $z=x+i\phi(x)$, $\phi(0)=\phi'(0)=0$. The original physical value in the second variable is $s=\bar z$ on this wall. As in [the matching-orders proof](matching-orders-at-a-wall.md), use a second-coordinate path from the physical lift of zero to the selected lift at $b$. Put $p=k^2/4$.

We treat a simple zero in the second variable,
$$
                             V_w(0,b)\ne0.                        \tag{1}
$$
The germs therefore lie on one holomorphic graph $w=b+t(z)$, continuous with one derivative up to the edge, and all entries vanish on that graph. This follows by the scalar contour and identity theorem argument in [Section 3 of the specified-point proof](continuation-at-a-specified-wall-point.md).

Every nonzero constant complex row combination $V_i$ has orders and leading coefficients
$$
 \begin{aligned}
       V_{i,z}(\bar s,s)&=h_i a_i s^{h_i-1}+o(|s|^{h_i-1})
                                   &&\text{on the physical wall},\\
       V_i(0,b+v)&=c_i v^{m_i}+O(|v|^{m_i+1}).
 \end{aligned}                                                     \tag{2}
$$
The $h_i,m_i$ are positive integers and $a_i c_i\ne0$. See Section 2 of the matching-orders proof. List the distinct attainable physical orders as $H_1<H_2<\cdots$, and the distinct remote orders as $1=M_1<M_2<\cdots$. Each list has four members for two waves and two for one wave. Indeed successive cancellation of a scalar leading coefficient drops the dimension by one. The real independence argument also covers opposite waves.

## 1. The tests

**Theorem.** The graph has a leading term $t(z)=\lambda z^\beta+o(|z|^\beta)$ on the closed fluid patch, with $\lambda\ne0$ and rational $\beta\ge1$. Use the argument near zero on the positive real side and near $\pi$ on the negative real side, continued through the upper fluid.

If the wall is nonanalytic at zero, the following alternatives are exhaustive.

* If $\beta$ is an integer, both $h_i-\beta m_i$ and $h_i a_i/(m_i c_i\lambda^{m_i})$ are constant over all rows, by the [matching-orders theorem](matching-orders-at-a-wall.md).
* If $\beta$ is nonintegral, then
$$
          H_1+1<\beta\le \frac{H_2-H_1}{M_2-1},\qquad
          H_2\ge (H_1+1)M_2.                                    \tag{3}
$$
For every row,
$$
               h_i\ \ge\ H_1+\beta(m_i-1),                       \tag{4}
$$
with equality exactly when $\beta m_i$ is nonintegral. On those equality rows $h_i a_i/(c_i\lambda^{m_i})$ is constant. If $\beta=P/Q$ in lowest terms, $Q>1$, every $m_i$ is congruent to $0$ or $1$ modulo $Q$. In particular $Q$ divides $M_2$ or $M_2-1$.

The second alternative forces an explicit geometric property. Take any **real** row with $m_i=1$, write $h=H_1=h_i$ and $B=2\Re(i h a_i)\ne0$. There is a real analytic function $\phi_0$ near zero with the same value and tangent as $\phi$ there, such that
$$
 \begin{aligned}
 \phi(x)-\phi_0(x)&=K_\pm |x|^{1+\beta-h}
                                 +o(|x|^{1+\beta-h})\quad(x\to0^\pm),\\
 K_+&=\frac{2\Re(c_i\lambda)}{B},\qquad
 K_-=\frac{2\Re(c_i\lambda e^{i\pi\beta})}{(-1)^{h-1}B}.
 \end{aligned}                                                     \tag{5}
$$
At least one coefficient is nonzero. In particular, at a $C^l$ wall, $l\ge2$ an integer, a fractional contact requires $\beta>H_1+l-1$. At a smooth wall only the integer alternative can occur.

**Corollary (no rank-two exception for a simple remote zero).** Let $a$ be the column of coefficients of order $H_1$ in the physical expansion (2), putting zero in entries of higher order. At a nonanalytic contact satisfying (1) we must have
$$
            V_w(0,b)\in\mathbb C a,\qquad
            \operatorname{rank}_{\mathbb R}
            \begin{pmatrix}\Re C&-\Im C&\Re R&-\Im R\end{pmatrix}=1,
$$
where $C=V_z(0,b)-V_z(0,0)$ and $R=V_w(0,b)$. Hence rank two already forces analytic continuation of the wall and graph, with no test of second derivatives.

Indeed in either alternative $h_i=H_1$ holds exactly when $m_i=1$, using a row minimizing both orders as in Section 3 below. Thus the complex linear functionals on row coefficients defined by $a$ and $R$ have the same kernel and are proportional. The column $a$ is purely imaginary. The physical derivative $V_z(0,0)$ is $a$ if $H_1=1$ and zero otherwise. Differentiating the graph identity gives $V_z(0,b)=-Rt'(0)$. All four real columns therefore lie on one real line, and $R\ne0$ gives rank one. When rank is at least two the wall must be analytic, and the simple graph extends by analytic Dirichlet regularity and the implicit function theorem. For the extension to the free second coordinate one can move the layer surface slightly inside the analytic wall patch by Green's formula, as in [the continuation argument at paired patches](finitely-many-continuations-from-physical-arcs.md), Section 2. This strengthens [the specified-point test](continuation-at-a-specified-wall-point.md), Theorem 1.

**Consequences for a fixed pair.** If $H_1=1$ and $H_2\le3$, the fractional alternative is impossible. If $H_1=1,H_2=2$, the only possible nonanalytic contact under (1) has $\beta=1$, $M_2=2$, and $h_i=m_i$ on every row. Even there all the coefficient ratios in the integer test must agree. More generally, (3) and the denominator restriction leave only finitely many candidate fractional exponents, determined by the orders alone. The test concerns the continued zeros from a proposed rival for the two given waves, without making a second choice of incidence.

## 2. Existence of the power

Here we detail the input from the [simple remote zero proof](finite-partners-at-a-simple-remote-zero.md). Use just one of the waves for which the remote derivative has a nonzero entry. Its graph agrees with ours by uniqueness of the scalar simple root. If $t'(0)\ne0$, the expansion has $\beta=1$. Otherwise apply Sections 1–3 of that proof in a conformal chart $z=Z(\tau)$ with $Z'(0)=1$. There are three possibilities in that argument.

1. If the leading term preceding its equation (8) survives in some row of remote order $m$, the expansion there gives $t^{m}=C\tau^j+o(|\tau|^j)$ with $C\ne0$ and integer $j>0$. Indeed substitute the bound $|t|^m\asymp|\tau|^j$ there into the leading scaled equation. On the connected open half-disk $t/\tau^{j/m}$ stays close to one fixed root of $C$, hence converges to that root.
2. In the finite-supremum case its equation (13) gives a nonzero limiting coefficient at exponent $\beta=A(D_*)$. For rationality, its equations (10)–(12) require at least two different powers in the polynomial having the nonzero limiting root. If both nonconstant terms occur, then $\beta=h_1+D_*$ and $m\beta=h_2+D_*$ with $m>1$, so $(m-1)\beta=h_2-h_1$ in the notation there. If a constant term occurs, $1+D_*$ is an integer, and $\beta$ is an integer divided by one of the remote orders.
3. Infinite supremum would give a graph flat to all orders. [Section 5 of the compact-partner proof](finite-partners-over-compact-sets.md) rules this out by a weighted boundary integral. The argument there requires only flatness of the offsets and includes the simple-root case.

The estimates used in these alternatives are uniform up to the edge, and $Z(\tau)/\tau\to1$. This proves the asserted expansion. The lower bound $\beta\ge1$ also follows from the bounded first derivative of the graph.

## 3. Comparing noninteger powers from opposite sides

Assume $\beta$ is nonintegral. Put $\mu_i=\beta m_i$ and $r_i=\mu_i-h_i$. We first prove that all rows with nonintegral $\mu_i$ have the same $r_i>0$ and the same value of $c_i\lambda^{m_i}/(h_i a_i)$. Rows with integral $\mu_i$ must have strictly smaller $r_i$.

Use the decomposition of [Section 4 of the matching-orders proof](matching-orders-at-a-wall.md),
$$
 \begin{aligned}
 V_i(z,w)&=Y_i(z,w)+A_i(z)+R_i(z,w),\qquad A_i(z)=V_i(z,b),\\
 Y_i(z,w)&=(\exp(-p z I_b)V_i(0,\cdot))(w),\\
 \partial_z R_i&=-p(I_b R_i+A_i(z)I_b1),\qquad R_i(0,\cdot)=0 ,
 \end{aligned}                                                     \tag{6}
$$
where $I_b$ integrates from $b$ along the fixed path in reverse. The norm of $R_i$ is taken on a full second-variable disk containing the path. The same equations (11)–(12) there give on the physical edge
$$
 \begin{aligned}
    \|R_i(z,\cdot)\|&=O(|z|^{\mu_i+1}),\\
    A_i(z)&=-c_i\lambda^{m_i}z^{\mu_i}+o(|z|^{\mu_i}),\\
    Y_i(z,s)&=c_i\lambda^{m_i}z^{\mu_i}+o(|z|^{\mu_i}).
 \end{aligned}                                                     \tag{7}
$$
Indeed $Y_i(z,b+t)=c_i t^{m_i}+O(|t|^{m_i+1})$ and the graph identity bounds $|A_i(z)|$ by $O(|z|^{\mu_i})+\|R_i(z,\cdot)\|$. Integrate the last equation of (6) along the physical edge and absorb the small length factor. This argument uses only the size of $t$ on the edge.

If $\mu_i$ is nonintegral then $r_i>0$. Otherwise $\mu_i<h_i$, and in $Y_i(z,s)$ the two axis terms are $Y_i(z,0)$, holomorphic through zero, and $V_i(0,s)=-a_i s^{h_i}+o(|s|^{h_i})$. The mixed integral is of two orders higher than the smaller axis order, as in the matching-orders proof. No axis of smaller order than $\mu_i$ can occur, since it would survive alone. Neither axis can then give the leading noninteger term in (7).

For **every** $r_i>0$, $Y_i(z,s)$ has the auxiliary zero $z=z_i^0(s)$ of Section 4 there, holomorphic in the lower conjugate patch and continuous to its edge, with $z_i^0(s)/s\to1$. Indeed (7) is $o(|s|^{h_i})$, so the same limiting polynomial $a_i(u^{h_i}-1)$ holds for $Y_i(su,s)/s^{h_i}$. Dividing by the first-coordinate divided difference at this zero gives on the physical edge
$$
               z-z_i^0(s)=D_i z^{1+r_i}+o(|z|^{1+r_i}),\qquad
               D_i=\frac{c_i\lambda^{m_i}}{h_i a_i}\ne0.          \tag{8}
$$
The power of $z$ is taken with the upper fluid argument. In particular at negative real parts the coefficient relative to $|z|^{1+r_i}$ is $D_i e^{i\pi(1+r_i)}$.

We use a simple observation about the sign of this phase. Suppose a bounded holomorphic function of $s$ in the **lower** patch has continuous traces away from the vertex and, along $s=x-i\phi(x)$,
$$
        g(s)=C|x|^\nu+o(|x|^\nu)\ (x>0),\qquad
        g(s)=C e^{i\pi\nu}|x|^\nu+o(|x|^\nu)\ (x<0)
$$
for $\nu>0$ nonintegral. Then $C=0$. Indeed $g(s)/s^\nu$ with the lower argument is bounded by the one-sided power estimate of Section 2 of the matching-orders proof. The same proof works for real powers by taking a branch on the containing sector. The quotient has respective limits $C$ and $C e^{2\pi i\nu}$ on the two sides. A bounded holomorphic function cannot have different finite limits along these two sides. To see this, flatten by a conformal half-disk with positive real derivative at the vertex. Integrate the pulled-back quotient times $d\tau/\tau$ on lower half-annuli. The two semicircles contribute bounded terms. The two diameter integrals divided by the logarithm of the ratio of radii give the difference of the limits up to sign as the inner radius tends to zero with outer radius fixed. This follows by splitting at a small fixed radius and bounding the error nearer zero by an arbitrary constant times the logarithm. Interior approximation justifies integration on the diameter. Thus the limits must agree.

Fix $i$ with nonintegral $\mu_i$. If $r_j>r_i$, subtract the two relations (8). The difference $z_j^0(s)-z_i^0(s)$ has exactly the forbidden traces with $\nu=1+r_i$ and $C=D_i$, a contradiction. Therefore $r_j\le r_i$ for every row. Interchanging two nonintegral rows gives equality, and the same subtraction gives $D_i=D_j$. An integral $\mu_j$ cannot have equality since $r_j$ is then an integer.

By (1) there is a row with $m_i=1$, so a nonintegral $\mu_i$ does occur. Take such a row with the smallest physical order $H_1$, possible even with real coefficients by avoiding the two proper subspaces killing these two leading coefficients. We have proved that the largest $r_i$ is $\beta-H_1$, which proves (4), its equality statement and the common coefficient test. For a nonintegral $\mu_i$, equality implies $\beta(m_i-1)\in\mathbb Z$. For integral $\mu_i$, $Q$ divides $m_i$. This proves the congruence assertion.

In particular every row with $m_i=1$ has $h_i=H_1$, and every row with $m_i>1$ has $h_i>H_1$. Hence a row realizing $H_2$ has $m_i\ge M_2$. Applying (4) gives the upper bound in (3).

## 4. The wall itself

Take a real row with $m_i=1$, and write $h=h_i=H_1$. We know $\beta>h$. Suppress the row subscript on the fields and put
$$
        P(z,w)=A(z)+R(z,w),\qquad
        U(z,w)=V(z,w)-P(z,w)-\overline{P(\bar w,\bar z)}
$$
near the original physical pair, returning to the physical lift in (6). As in [equation (14) of the compact-partner proof](finite-partners-over-compact-sets.md), $U$ is a real solution on the physical slice and extends holomorphically across $(0,0)$. Indeed $P$ satisfies the mixed equation with $P(0,w)=0$ and is holomorphic through the second-coordinate edge. The values of $U$ on $w=0$ are $Y(z,0)$, analytic in $z$ through zero, and the values on $z=0$ are the reflected conjugates. The two axes agree at zero. Solving the mixed integral equation gives a holomorphic solution with these data on a small bidisk. Uniqueness on the original two one-sided patches follows by the same integration, since the product of the two short path lengths times $p$ is small.

The leading term of $Y(z,0)$ is $a_i z^h$ by the axis comparison for (8). Thus on the physical plane the real analytic function $U(z,\bar z)$ has leading polynomial $2\Re(a_i z^h)$ by the mixed equation. Here $a_i$ is purely imaginary and nonzero. For real $x,u$ divide $U(x+i x u,x-i x u)$ by $x^h$. The quotient is real analytic at $(0,0)$ with a simple zero in $u$ and derivative $B=2\Re(i h a_i)$. Hence it gives an analytic zero arc $y=\phi_0(x)$ with horizontal tangent. Between this arc and the true wall the derivative in $y$ is $x^{h-1}(B+o(1))$ uniformly, since both heights are $o(|x|)$.

On the true wall the zero trace of $V$ and (7) give
$$
             U(z,\bar z)=2\Re(c_i\lambda z^\beta)+o(|z|^\beta).
$$
Subtract the value on the analytic arc, divide by the derivative in $y$ and use the two limiting arguments of $z$ to obtain (5). If both real coefficients were zero, $c_i\lambda$ and $c_i\lambda e^{i\pi\beta}$ would both be purely imaginary. Since $c_i\lambda\ne0$ and $\beta$ is nonintegral this is impossible.

At a $C^l$ wall, the noninteger exponent $1+\beta-h$ must exceed $l$. Otherwise the Taylor polynomial through order $l$ of $\phi-\phi_0$ would have all terms below that exponent zero and could not give its nonzero coefficient on at least one side. Taking $l=2$ proves the strict lower bound in (3). Combining it with the upper bound yields $H_2>(H_1+1)M_2-1$, proving the integer inequality there.

**Scope.** This argument removes an assumed leading expansion from the test at simple remote zeros. It does not exclude integer contacts satisfying both equalities, or fractional contacts at walls with the stated shape and orders. For multiple remote zeros the use of $m_i=1$ in Sections 3–4 would require a replacement. The [exact checks](check_fractional_wall_shape.py) test the phase, signs, orders and denominator restrictions.

# Matching orders at a nonanalytic wall point

Let $D$ be a nonempty bounded planar sound-soft obstacle with $C^2$ boundary and connected exterior $E$. Fix $k>0$ and two distinct incident directions, possibly opposite. Use independent coordinates $z=x_1+i x_2$, $w=x_1-i x_2$ and $E^*=\{\bar z:z\in E\}$. Complexify the real and imaginary parts of the two total fields to a column $V$, continuing them on the same determination. Write $p=k^2/4$, so $V_{zw}=-pV$. The argument also works with the two real entries of just one wave.

Suppose a common zero curve reaches a point of the wall in its first coordinate and a free point $b\in E^*$ in its second coordinate. Translate and rotate to put the first point at zero with real tangent. Use the physical determination at $(0,0)$ and the arriving determination at $(0,b)$. As in [the wall argument](../scratchpad2/finite-wall-free-characteristic.md), choose a path in the second variable from the physical lift to the arriving lift, inside the conjugate fluid after the start. The logarithmic changes can all be realized in that variable. We use the corresponding lifts throughout.

Assume on a small one-sided patch there is a holomorphic graph $w=b+t(z)$ continuous to the edge on which $V$ vanishes. Put $s=\bar z$ along the wall. Suppose
$$
                  t(\bar s)=\lambda s^N+o(|s|^N),\qquad
                  N\in\{1,2,\ldots\},\quad \lambda\ne0.            \tag{1}
$$
The same coefficient is used on the two sides of zero along the edge. Since $\bar s=s+O(|s|^2)$ there, the expansion in $z$ is equivalent. In particular (1) holds with $N=1$ at every simple remote zero with nonzero graph derivative, by the contour construction in [Section 3 of the specified-point theorem](continuation-at-a-specified-wall-point.md). We require no expansion of the derivative of $t$ in (1).

## 1. Statement

A row $V_i$ below is any nonzero constant complex linear combination of the entries. Define its two orders and leading coefficients by
$$
 \begin{aligned}
       V_{i,z}(\bar s,s)&=h_i a_i s^{h_i-1}+o(|s|^{h_i-1})
                                   &&\text{on the physical wall},\\
       V_i(0,b+v)&=c_i v^{m_i}+O(|v|^{m_i+1}).
 \end{aligned}                                                     \tag{2}
$$
Here $a_i c_i\ne0$ and $h_i,m_i$ are positive integers. The justification is given below.

**Theorem.** Under (1), either the physical wall is real analytic at zero and the graph extends holomorphically through zero, or both quantities
$$
                  h_i-N m_i,\qquad
                  \frac{h_i a_i}{m_i c_i\lambda^{m_i}}            \tag{3}
$$
are independent of the row $i$. Thus a difference in either quantity for **any two rows** forces continuation at the specified point. This includes cases in which first and second derivative tests are singular.

In particular, at a nonanalytic wall point with a free second coordinate, cancel successive leading Taylor coefficients at $b$ to obtain a basis with $m_1<m_2<m_3<m_4$. The physical orders of this same basis must increase strictly, with
$$
               h_j-h_i=N(m_j-m_i) \qquad (j>i).                  \tag{4}
$$
For instance the physical orders $1,2,3,4$ force consecutive remote orders and $N=1$. Even for these orders the four coefficients must pass the second test in (3). There can be at most one positive integer $N$ consistent with (4). With one wave use a two-row basis. This gives a test for a fixed comparison. If the far fields agree, a real analytic arc of a proposed second boundary in $E$ exposed to the unbounded common exterior gives precisely a common zero germ by Rellich uniqueness and the Dirichlet condition. One may continue that germ and apply the test wherever the stated hypotheses hold.

We prove the theorem by solving for $z$ and the graph displacement as functions of $s$ on the **conjugate fluid** side. On the actual edge $z=\bar s$. The implicit equations can lose all information about one unknown at first order. We use two different integration bases for the mixed equation, depending on which orders in (2) are larger after the substitution (1).

## 2. Physical data and one-sided estimates

The real fields are linearly independent also for opposite waves, by [the independence proof](two-prescribed-eigenspaces.md), Experiment 1. Thus every row under consideration is nontrivial. The [physical finite-order estimate](finite-partners-at-a-simple-remote-zero.md), equation (2), gives the first expansion in (2). Indeed use a conformal coordinate with derivative one at zero and then the chain rule. For a real row $a_i$ is purely imaginary. For a complex row take its real and imaginary parts. At equal orders the leading coefficients cannot cancel, since their two contributions are purely imaginary and real, respectively.

Write $f_i(w)=V_i(0,w)$. We will use the expansions
$$
             f_i(s)=-a_i s^{h_i}+o(|s|^{h_i}),\qquad
             f_i'(s)=-h_i a_i s^{h_i-1}+o(|s|^{h_i-1})             \tag{5}
$$
uniformly up to the edge of the conjugate fluid. Here are details of the passage to the characteristic. The one-sided field and its first derivatives are continuous up to both walls by the layer argument in [Section 1 of the wall theorem](../scratchpad2/finite-wall-free-characteristic.md). Along the physical wall differentiate the zero trace to get $V_{i,w}(\bar s,s)=-h_i a_i s^{h_i-1}+o(|s|^{h_i-1})$, since the ratio of the two wall velocities tends to one.

If $V_i=O(r^l)$ on the product of the two physical patches of radius $r$, integration of the mixed equation shows that the first derivatives on either axis differ from the corresponding derivatives on the physical wall by $O(r^{l+1})$ at matched wall arguments. Paths of length $O(r)$ in patches of radius $O(r)$ suffice, by local boundary graph coordinates. Hence on the edge the axis derivatives are $O(r^{\min(h_i-1,l+1)})$, and this bound holds inside as well. Here we use the one-sided estimate in [Section 2 of the tangency proof](tangency-at-the-wall.md). A bounded holomorphic function continuous to the edge with a power bound there has the same bound inside, also for a little-oh error after subtracting a holomorphic leading term. This follows by dividing out the power and using the maximum principle with a positive harmonic barrier at the vertex of a containing sector of angle below $2\pi$.

Integrating on both axes and using the double integral of $-pV_i$ improves the field bound to $O(r^{\min(h_i,l+2)})$. Start at $l=0$ and iterate. At $l=h_i$ the mixed error in the first derivatives is higher order, giving (5) by the same one-sided estimate. In particular $f_i$ is nontrivial and its continuation to $b$ has finite order. Its value at $b$ is zero by continuity of the graph. This proves (2), and also justifies the successive cancellations used to make the basis in (4).

For use in the proof, a small conjugate fluid patch at zero can be taken simply connected, with every point $s$ reachable from zero by a path of length $\le C|s|$ within radius $C|s|$. Integrands continuous on its closure and holomorphic in the interior have path independent integrals up to the edge by interior approximation. We use the supremum norm for holomorphic functions on fixed closed disks or bidisks, with continuity on the closure and all evaluations strictly inside. All scalar and function-valued arguments below are complex. In particular an implicit solution with invertible limiting matrix and holomorphic dependence on the unknowns can be taken uniformly on a small patch and a small ball in the auxiliary functions whenever the equations converge there with their first derivatives in the unknowns. This follows by contraction using the inverse limiting matrix. The solutions are continuous to the edge and holomorphic in the interior. Derivatives of the solutions in the auxiliary functions are bounded on smaller balls by the same inversion or by Cauchy estimates.

Fix two rows, and put
$$
                         n_i=N m_i,\qquad e_i=h_i-n_i .
$$
We prove continuation if $e_1\ne e_2$ or if $e_1=e_2$ and the ratios in (3) differ.

## 3. At least one $h_i\ge n_i$

Order the rows so $e_1\le e_2$ and suppose $e_2\ge0$. Let $I$ integrate from the physical zero in the second variable along the chosen path, and put
$$
 B_i(x,y)=(\exp(-p x I) f_i)(y),\qquad
 J(X,Y)=\sum_{j\ge0}\frac{(-pXY)^j}{(j!)^2}.
$$
The function $B_i$ is analytic in both variables near $(0,b)$, with $B_i(0,y)=f_i(y)$, and solves the mixed equation. It can also be evaluated at $y=s$ in the original conjugate patch using the short path there. The exponential means its convergent series of iterated integrals. For bounded $u$ we have
$$
       s^{1-h_i} B_{i,y}(su,s)\ \longrightarrow\ -h_i a_i         \tag{6}
$$
uniformly, with $u$ derivative tending to zero. Indeed $B_{i,y}(x,s)=f_i'(s)-p\int_0^x B_i(\xi,s)d\xi$, and $B_i(\xi,s)=O(|s|^{h_i})$ by (5) and the short paths.

Use the moving base of [equation (6) in the specified-point proof](continuation-at-a-specified-wall-point.md). For a wall point $z=\bar s$ it gives a state $B_i(x,y)+L_i(x,y)$, initially $L_i=0$, equal to $V_i(z,y)$ at $x=z$. The exact equations on the edge are
$$
 \begin{aligned}
       0&=(B_i+L_i)(z,b+t),\\
       L_i'(x,y)&=-J(x-z,y-s)
                          (B_{i,y}(z,s)+L_{i,y}(z,s)).             \tag{7}
 \end{aligned}
$$
Here $t=t(\bar s)$, and the prime denotes differentiation along the edge divided by the velocity of $s$. Indeed the physical contribution $V_{i,z}(z,s)\,dz$ is $-V_{i,w}(z,s)\,ds$. The increments $L_i$ are entire in the trial variables by the integral of the second equation, even though $B_i$ uses different lifts at zero and $b$. Use a fixed bidisk containing both evaluations in its interior. Along the edge, (2) and (7) yield
$$
                 L_i=s^{h_i} l_i,\qquad l_i\to a_i J(x,y).
                                                                    \tag{8}
$$
The convergence holds in norm since the kernel converges uniformly and the edge lengths are $O(|s|)$.

We first solve the algebraic equations in (7) for $u=z/s$ and an offset variable, with $l_i$ treated as independent functions near (8). The following leading terms of $B_i$ will be useful. Its pure $x$ term $B_i(x,b)$ has order at least $\min(h_i,n_i)$. Indeed if its order is $j$ (possibly infinite), the mixed equation gives
$$
 B_i(x,b+t)=B_i(x,b)+f_i(b+t)
                  +O\big(|xt|(|x|^j+|t|^{m_i})\big).
$$
This follows by integrating on the rectangle and absorbing a small multiple of the supremum. An order $j<\min(h_i,n_i)$ would survive alone in (7) by (1), (8). The same estimates for analytic scaled expressions can also be read directly from the convergent Taylor series.

**Opposite signs.** Suppose $e_1<0\le e_2$. Set $t=s^N v$. Divide the two equations by $s^{h_1}$ and $s^{n_2}$, respectively. Their limits at the initial $l_i$ are
$$
           -a_1 u^{h_1}+a_1,\qquad
           b_2 u^{n_2}+c_2 v^{m_2}+\mathbf 1_{e_2=0}a_2 ,
$$
where $b_2$ is the coefficient of $x^{n_2}$ in $B_2(x,b)$. The first coefficient follows by evaluation at the known limit $(u,v)=(1,\lambda)$. The Jacobian is invertible there since $h_1 a_1$ and $m_2 c_2\lambda^{m_2-1}$ are nonzero. In the limiting equations for variable $l_i$, replace the added $a_i$ by $l_i(0,b)$, since $J(0,b)=1$.

**Both nonnegative.** Suppose $0\le e_1\le e_2$. Define the holomorphic functions
$$
          F_i(x,d)=x^{-n_i}B_i(x,b+x^N d),\qquad
          F_i(0,d)=b_i+c_i d^{m_i},
$$
with $b_i$ the corresponding axis coefficients. Holomorphy through $x=0$ follows from the pure and mixed orders just proved. Write $d_i=m_i c_i\lambda^{m_i-1}$. If $e_1=0$, set $\rho(x)=\lambda$. If $e_1>0$, then $F_1(0,\lambda)=0$ and $F_{1,d}(0,\lambda)=d_1\ne0$, so choose $\rho(0)=\lambda$ holomorphic with $F_1(x,\rho(x))=0$. Now put
$$
             z=su,\qquad t=z^N\big(\rho(z)+s^{e_1}v\big).
$$
On the actual edge $v\to v_0$, where $v_0=0$ if $e_1=0$ and $v_0=-a_1/d_1$ otherwise. For the latter assertion, subtract $F_1(z,\rho(z))$ from $F_1(z,t/z^N)$ in (7) and divide by the nonzero limiting divided difference $d_1$. It follows also that $F_i(x,\rho(x))=O(x^{e_1})$ for both rows. Indeed (7) bounds $F_i(z,t/z^N)$ by $O(|s|^{e_i})$, and the change of second argument costs $O(|s|^{e_1})$. This gives the asserted order for a holomorphic function of $x$.

Divide (7) by $s^{n_i+e_1}$. The equations extend holomorphically in $s,u,v,l_i$ near the limiting values. Writing $\beta_i$ for the coefficient of $x^{e_1}$ in $F_i(x,\rho(x))$, the limits are
$$
     u^{n_i}\big(\beta_i u^{e_1}+g_i(v)\big)
                        +\mathbf 1_{e_i=e_1}l_i(0,b)=0,           \tag{9}
$$
where $g_i(v)=d_i v$ if $e_1>0$ and $g_i(v)=c_i((\lambda+v)^{m_i}-\lambda^{m_i})$ otherwise. At $(1,v_0)$ we have $g_i(v_0)=d_i v_0$, $g_i'(v_0)=d_i$. Using (9) to eliminate $\beta_i$ gives the Jacobian rows
$$
            \big(-\mathbf 1_{e_i=e_1} h_i a_i-e_1d_i v_0,\ d_i\big).
$$
For $e_1<e_2$ its determinant is $-h_1a_1 d_2\ne0$. For equal exponents it is $h_2 a_2 d_1-h_1 a_1 d_2$, nonzero exactly when the second quantities in (3) differ.

**Solving for the functions.** In the invertible cases we have solved for $u,v$ with continuous limits and uniformly bounded derivatives in $l=(l_1,l_2)$. The actual edge values lie in the uniqueness neighborhoods by (1), (8) and the offset calculation. Substitute $z=su(s,l)$ in the normalized second equation of (7),
$$
 \begin{aligned}
 s l_i'&=-h_i l_i+G_i(s,l),\\
 G_i(s,l)&=-J(x-su,y-s)
       \big(s^{1-h_i} B_{i,y}(su,s)+s\,l_{i,y}(su,s)\big).
 \end{aligned}
$$
By (6), $G_i\to h_i a_i J$ uniformly on a small ball and its Lipschitz constant in $l$ tends to zero. The integral map
$$
               l_i(s)=s^{-h_i}\int_0^s \xi^{h_i-1}G_i(\xi,l(\xi))\,d\xi
                                                                    \tag{10}
$$
is therefore a contraction on a small closed ball about the constant limiting functions in (8), on a sufficiently small conjugate patch. Indeed the short paths bound the norm of the weighted integral operator by a fixed constant, and the limiting constant integrand gives precisely (8). Use continuous functions holomorphic in the interior and prescribed at zero. The contraction on the edge alone has the same uniqueness, so the solution agrees with the original edge data. This proves the desired continuation of $z,t$ to the conjugate fluid side in these cases.

## 4. Both $h_i<n_i$

Here keeping only the lowest order in (7) gives two equations in $u$ and loses the graph displacement. Instead integrate from $b$. Put $r_i=n_i-h_i>0$, ordering the rows so $r_1\ge r_2$. Write $I_b$ for integration from $b$ along the reverse of the selected path, and let
$$
 \begin{aligned}
 Y_i(z,w)&=(\exp(-p z I_b) f_i)(w),\qquad A_i(z)=V_i(z,b),\\
 V_i(z,w)&=Y_i(z,w)+A_i(z)+R_i(z,w),\\
 \partial_z R_i&=-p\big(I_b R_i+A_i(z) I_b1\big),\qquad R_i(0,\cdot)=0 .
 \end{aligned}                                                     \tag{11}
$$
These are the [identities of the tangency proof](tangency-at-the-wall.md), equations (4)–(5). Indeed integrate the mixed equation from $b$, using $Y_i(z,b)=0$. The remainder is entire in $w$ by the last linear equation with polynomial forcing, solved in disk norms with ordinary primitives. In the sequel use a fixed disk containing both evaluations in its interior. The function $Y_i$ is entire in $z$ on each fixed lift of $w$, and
$$
              Y_i(z,b+t)=c_i t^{m_i}+O(|t|^{m_i+1})
$$
uniformly for bounded $z$, since each primitive at $b$ raises the order.

The two zeros along the wall now say
$$
 \begin{aligned}
       A_i(z)&=-Y_i(z,b+t)-R_i(z,b+t),\\
       0&=Y_i(z,s)-Y_i(z,b+t)+R_i(z,s)-R_i(z,b+t).
 \end{aligned}                                                     \tag{12}
$$
By the first identity and (1), the last equation of (11) along the wall gives $\|R_i\|=O(|s|^{n_i+1})$. To see this take suprema over the segment from zero. The derivative is bounded by a constant times $|s|^{n_i}$ plus a constant times the supremum of $\|R_i\|$, and the segment has length $O(|s|)$. Absorb the term containing that length times the supremum.

**Two auxiliary zeros.** The function $Y_i(su,s)/s^{h_i}$ tends to $a_i(u^{h_i}-1)$ for bounded $u$, and the partial derivative $s\partial_s$ at fixed $u$ tends to zero. For details, $Y_i(0,s)=f_i(s)$ satisfies (5), and $Y_i(z,0)$ is holomorphic in $z$. By (12) we have $Y_i(\bar s,s)=O(|s|^{n_i})$. In
$$
 Y_i(z,s)=Y_i(z,0)+f_i(s)-p\int_0^z\int_0^s Y_i(x,y)\,dy\,dx
$$
the mixed integral gains two powers over the smaller of the two axis orders, by absorption on the short product. Hence the first axis must have order $h_i$ and leading coefficient $a_i$ to cancel $f_i(s)$, since $n_i>h_i$. The mixed term is now $O(|s|^{h_i+2})$ at $z=su$, with one power lost for a first partial derivative. This proves the two limits by (5), also after $u$ derivatives on smaller disks by Cauchy estimates.

By the simple limiting root $u=1$, there is a unique nearby solution
$$
       Y_i(z_i^0(s),s)=0,\qquad z_i^0(s)/s\to1,\qquad
                            (z_i^0)'(s)\to1 .
$$
These functions are holomorphic on the conjugate side, continuous to the edge. The derivative limit follows by implicit differentiation of the scaled equation and the limit of $s\partial_s$ just proved. The same formulas apply along the edge away from zero by differentiation of the traces.

At the actual edge points (12) and division by the first-coordinate divided difference give
$$
 \frac{\bar s-z_i^0(s)}{s^{1+r_i}}\longrightarrow
          D_i=\frac{c_i\lambda^{m_i}}{h_i a_i}.
$$
Indeed $Y_i(\bar s,s)=c_i\lambda^{m_i}s^{n_i}+o(|s|^{n_i})$ and the divided difference is asymptotic to $h_i a_i s^{h_i-1}$. Put
$$
       P(s)=\frac{z_2^0(s)-z_1^0(s)}{s^{1+r_2}},\qquad
       P_0=\mathbf 1_{r_1=r_2}D_1-D_2 .
$$
Then $P\to P_0$ on the whole conjugate patch. Apply the one-sided estimate of Section 2 to the numerator minus $P_0s^{1+r_2}$. Also
$$
                           s^{1+r_2}P'(s)\longrightarrow0         \tag{13}
$$
by the derivative limits for the two auxiliary zeros. No bound for $P'$ itself is required.

**Solving the difference of the two zero equations.** Set
$$
 \begin{aligned}
       z&=z_1^0+s^{1+r_1}d_1^*=z_2^0+s^{1+r_2}d_2^*,\qquad
                         d_2^*=s^{r_1-r_2}d_1^*-P(s),\\
       t&=s^N v,\qquad R_i=s^{n_i}l_i .
 \end{aligned}
$$
The two offsets have limits $D_i$, and the $l_i$ tend to zero. Divide the second identity of (12) by $s^{n_i}$. The first term can be written exactly as
$$
 d_i^*\int_0^1 s^{1-h_i}Y_{i,z}
                (z_i^0+\theta s^{1+r_i} d_i^*,s)\,d\theta .
$$
The integral tends to $h_i a_i$ uniformly for bounded offsets and its offset derivatives tend to zero. The second term after division tends to $-c_i v^{m_i}$. The remaining terms are $l_i(s)-l_i(b+s^N v)$. At the initial values $d_1^*=D_1$, $v=\lambda$, $l=0$ the limiting Jacobian in $(d_1^*,v)$ has rows
$$
         (h_1 a_1,-m_1 c_1\lambda^{m_1-1}),\qquad
         (\mathbf 1_{r_1=r_2}h_2 a_2,-m_2 c_2\lambda^{m_2-1}).
$$
It is invertible for unequal $r_i$, or for equal $r_i$ and unequal ratios in (3). This gives $d_1^*,v$ and hence $z=z(s,l)$ on the conjugate patch with the uniform dependence described in Section 2.

We spell out the derivative bound needed for the last integration. With $l$ held fixed we have $z_s\to1$ uniformly on a small ball and $\|\partial_l z\|=O(|s|^{1+r_1})$. For the first assertion differentiate the normalized equations at fixed $d_1^*,v,l$. In the integral display the normalized derivative $s^{1-h_i}Y_{i,z}(su,s)$ has bounded $u$ derivative and bounded $s\partial_s$ at fixed $u$, by the auxiliary zero estimates. Its trial $u=z_i^0/s+\theta s^{r_i}d_i^*$ has $s$ derivative bounded by $C/|s|+C|P'|$. Differentiating the prefactor $d_i^*$ has the same bound. The remote terms have bounded derivatives by their convergent series after division, and evaluations of $l_i$ use interior Cauchy estimates. Thus
$$
            |\partial_s d_1^*|\le C(|s|^{-1}+|P'(s)|)
$$
by the uniform inverse. Multiplication by $s^{1+r_1}$ and (13) give the claimed result. All bounds hold on a fixed small function ball and give uniform Lipschitz estimates on a smaller ball by holomorphy in $l$.

**Integration.** On the actual edge (11)–(12) become
$$
 \begin{aligned}
     s l_i'&=-n_i l_i+s z' G_i(s,l),\\
     G_i&=-p\left(I_b l_i-
       \left(s^{-n_i}Y_i(z,b+s^N v)+l_i(b+s^N v)\right) I_b1\right).
 \end{aligned}
$$
The $G_i$ are uniformly bounded and Lipschitz in $l$. Denote by $A l$ the column $(n_i l_i)_i$. Since $z'=z_s+(\partial_l z)l'$, solve for the total derivative as
$$
             z'=\frac{z_s-s^{-1}(\partial_l z)A l}
                             {1-(\partial_l z)G}.
$$
The denominator tends to one, and the quotient is bounded and uniformly Lipschitz by the estimates just proved. Therefore
$$
          l_i(s)=s^{-n_i}\int_0^s \xi^{n_i} z'(\xi,l(\xi))
                                             G_i(\xi,l(\xi))\,d\xi
$$
is a contraction on a small ball about zero after shrinking the patch. Here one gains a factor of the patch radius. As in (10), uniqueness also holds on the edge, so we have extended $z,t$ from their actual edge values.

## 5. Returning to the physical plane

In every invertible case we obtained holomorphic functions $z(s),t_*(s)$ on the conjugate side, continuous to the edge, with traces $\bar s$ and $t(\bar s)$ respectively, using the original graph in the last expression. Take a regular conformal chart $s=\psi(\tau)$ from an upper half-disk to the conjugate side, with nonzero derivative up to the diameter by $C^2$ boundary regularity. The function $\overline{z(\psi(\bar\tau))}$ on the lower half-disk agrees with $\psi$ along the diameter. Gluing the two holomorphic functions gives an analytic continuation with nonzero derivative. Hence the physical wall is analytic at the prescribed point.

On the upper half-disk use the continued offset $t_*(\psi(\tau))$ from the construction. On the lower half-disk evaluate the original fluid graph offset at $\overline{\psi(\bar\tau)}$. These functions have the same boundary values. The latter argument is now a regular holomorphic coordinate through the diameter, so gluing gives the asserted holomorphic continuation of the graph. This finishes the two-row argument and proves (3) by using every pair of rows.

**What the test leaves.** When both quantities in (3) agree for every row, the limiting matrices used to separate the two unknowns are singular. The proof also makes no claim when the offset has no two-sided expansion (1) of integer order or when both coordinates reach walls. Even a continued analytic graph can satisfy these conditions. Further work is needed to exclude a rival at two fixed waves.

The [symbolic checks](check_matching_orders.py) cover the limiting Jacobians, a case in which the two unscaled equations lose a variable, and the coefficient comparisons.

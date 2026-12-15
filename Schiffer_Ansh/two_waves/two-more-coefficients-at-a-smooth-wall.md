# Two more coefficients at a smooth wall

Consider the planar sound-soft problem for $k>0$ and two distinct prescribed incident directions, possibly opposite. Use the hypotheses of [one branch at a smooth wall](one-branch-at-a-smooth-wall.md). In particular $V$ is the complexification of the four real entries of the total fields, in $z=x_1+i x_2,w=x_1-i x_2$. The wall near zero is $C^\infty$ with horizontal tangent and fluid above. There is an arriving joint zero curve at $(0,b)$ with $b$ in the conjugate fluid. We work on its fixed determination and write $V_{zw}=-pV$, $p=k^2/4$.

Suppose the wall is not real analytic at zero. By the linked theorem there is just one graph $w=b+t(z)$ there, with $t(z)=\lambda z^N+O(z^{N+1})$ and integer $N\ge1$. For each nonzero constant complex row combination $V_i$ write
$$
        V_i(z,0)\sim a_i z^{h_i},\qquad V_i(0,b+v)\sim c_i v^{m_i}
$$
on the physical and arriving lifts respectively. Both $e=Nm_i-h_i$ and $k_0=-N m_i c_i\lambda^{m_i}/(h_i a_i)$ are independent of $i$, and $k_0\ne0$.

**Theorem.** Along the physical wall the ratios
$$
            K_i(z)=z^{-e}
                \frac{V_{i,z}(z,b+t(z))}{V_{i,z}(z,\bar z)}
                                                                    \tag{1}
$$
satisfy
$$
             K_i(z)=k_0+k_1z+(k_2+k_3 h_i)z^2+O(|z|^3)            \tag{2}
$$
with the **same** complex constants $k_1,k_2,k_3$ for every row. In particular, any two distinct slopes, or any three noncollinear pairs consisting of the physical order and the quadratic coefficient, force analyticity at the specified point. The test is conditional on the arrival of a joint graph. Neither the wall nor the graph has to be given by an explicit formula.

For example, if the physical orders are $1,2,3,4$, the four quadratic coefficients must form an arithmetic progression. With arbitrary orders one uses the corresponding divided differences. This strengthens the leading-coefficient test even at a multiple remote zero. The argument for the linear coefficient uses only two rows once the common integer order and leading ratio are known.

## 1. Setting up the two equations

In the following argument the integer leading power and the two leading equalities are assumed. We will prove analytic continuation of the wall whenever (2) fails. All expansions used before proving continuation are finite Taylor expansions. By Section 1 of the linked proof, $A_i(z)=V_i(z,b)$ and the physical axis values have such expansions to all orders. So does the graph, including differentiated expansions. Indeed the scaled simple equation for $t(z)/z^N$ has smooth coefficients up to the wall after division by $z^{Nm_i}$. One can differentiate the Taylor expansions before division with remainders of arbitrarily high order by (4) of that proof and the mixed equation. The derivative in the scaled unknown is nonzero. Implicit differentiation gives the assertion to each finite order. In particular
$$
 V_{i,z}(z,b+t(z))\sim -N m_i c_i\lambda^{m_i}z^{Nm_i-1},
 \qquad V_{i,z}(z,\bar z)\sim h_i a_i z^{h_i-1}.
$$
For the first formula differentiate the remote zero and use the mixed equation, or integrate $V_{i,zw}$ from $b$ to $b+t(z)$ and use $A_i(z)\sim-c_i\lambda^{m_i}z^{Nm_i}$. Since the wall has nonzero tangent, every smooth trace has a unique expansion to any finite order in powers of $z$ along it. Thus write $K_i=k_0+\gamma_i z+\sigma_i z^2+O(|z|^3)$.

Let $s=\psi(\xi)$ be a smooth conformal chart of the conjugate fluid on a lower half-disk, $\psi(0)=0$, $\psi'(0)=1$. The first coordinate on the diameter is $z_*(x)=\overline{\psi(x)}$. We aim to solve for $z$ on the lower half-disk with this boundary value. A solution gives real analyticity of the wall by gluing $z(\xi)$ to $\overline{\psi(\bar\xi)}$ on the upper side.

Fix finitely many rows for the proposed violation. Take a large integer $L$, and polynomials $z_0(\xi),T_0(z),A_i^0(z)$ from the Taylor expansions of $z_*,t,A_i$, respectively. Take the degrees sufficiently high that the approximation errors and their first Euler derivatives have order at least
$$
                J=4L+10(1+|e|+N+\max_i(h_i+Nm_i)).
$$
An Euler derivative in a variable $\xi$ means $\xi\,d/d\xi$. Define $V_i^r$ first near $(0,b)$ by the mixed equation with $V_i^r(z,b)=A_i^0(z)$ and $V_i^r(0,w)=V_i(0,w)$ on the chosen path. Continue to $w=s$ on the physical lift by double integration from $(0,b)$. This is holomorphic in the trial variable $z$ on a full disk, and in $s$ on its fluid side, smooth up to the edge. Indeed integration along the lifted path to the physical patch is bounded in supremum norm, and integration in $z$ gives the convergent iterates. Smoothness in $s$ follows by the equation and the smooth physical axis data. On the original fluid side
$$
        V_i(z,w)-V_i^r(z,w)=
          \sum_{l\ge0}\frac{(-p(w-b))^l}{l!}\, I^l(A_i-A_i^0)(z),  \tag{3}
$$
where $I$ integrates from zero in $z$. This identity follows by checking the mixed equation and both axis values. It holds at both evaluations of $w$.

Use two unknown functions $\delta,\eta$ with order at least $L$ and put
$$
      Z=z_0+\delta,\qquad
      T=T_0(Z)+T_0'(Z) Z^{-e}\eta,\qquad
      I_Z B(\xi)=\int_0^\xi B(u) Z'(u)\,du .                      \tag{4}
$$
Here $T$ denotes the displacement from $b$. The actual diameter data are obtained with $\delta=z_*-z_0$ and $\eta=z_*^e(t(z_*)-T_0(z_*))/T_0'(z_*)$. They have order greater than $L$. We use the singular power in (4) so that both unknowns make comparable contributions to the physical trace.

With $B_i$ an unknown function of $\xi$, set
$$
 \begin{aligned}
 P_i(\xi,w)&=B_i(\xi)+\sum_{l\ge1}
                 \frac{(-p(w-b))^l}{l!} I_Z^l B_i(\xi),\\
 0&=V_i^r(Z,b+T)+P_i(\xi,b+T),\\
 M_i&=\frac{V_i^r(Z,s)+P_i(\xi,s)}{Q_i},\qquad
 Q_i=V_{i,z}^r(z_0,s).
 \end{aligned}                                                     \tag{5}
$$
The second line solves for $B_i$ by an integral equation, as justified below. On the diameter the actual data have $B_i=(A_i-A_i^0)(z_*)$ and $M_i=0$ by (3). The normalizing function $Q_i$ has leading term $h_i a_i\xi^{h_i-1}$ by (3) and smoothness, so it is nonzero off zero on a sufficiently small closed half-disk.

For reference put
$$
           K_i^0=z_0^{-e} V_{i,z}^r(z_0,b+T_0(z_0))/Q_i .
$$
It has the expansion
$$
          K_i^0=k_0+\gamma_i\xi+\widetilde\sigma_i\xi^2+O(|\xi|^3),
       \qquad \widetilde\sigma_i=\sigma_i+\gamma_i [\xi^2]z_0 .    \tag{6}
$$
Here $[\xi^2]z_0$ denotes the quadratic coefficient. To see this it suffices to evaluate on the diameter using (3) and the high degrees of approximation. Smooth holomorphic functions on the closed half-disk have the same Taylor coefficients there and in the interior. In particular if the linear coefficients agree, differences of quadratic coefficients are unchanged by the chart.

## 2. Controlling the integrated terms

We give the estimates for (5) because dividing by the second power of the coordinate without first eliminating a particular integral would lose one power. Use either the closed lower half-disk of radius $R$ or its real diameter alone. Write $D=\xi\,d/d\xi$ in this section and set
$$
    \|F\|_d=\sup_{0<|\xi|\le R}|\xi|^{-d}
                  (|F|+L^{-1}|DF|),\qquad
    \mathcal T_h F=\int_0^1 v^{h-1} F(v\xi)\,dv .
$$
Use continuous differentiability off zero up to the edge, with interior holomorphy in the half-disk problem. Finite norm at positive $d$ gives the extension by zero. The spaces are complete by uniform convergence of the functions and their first derivatives on sets away from zero and the weighted bounds. Use the sum of the two norms of order $L$ for pairs and work on its closed unit ball. Write $\operatorname{Lip}_d$ for the Lipschitz constant of a function of the pair in output norm $d$.

**Estimate.** For large $L$ and then sufficiently small $R$ the equations define $M_i$ in (5) and give
$$
 \begin{aligned}
 M_i&=\delta+K_i^0\eta+p b k_0\,\xi\mathcal T_{h_i}\eta+E_i,\\
 \operatorname{Lip}_{L+2} E_i &\le C/L+\epsilon_L(R),\qquad
                  \|E_i(0,0)\|_{L+2}\longrightarrow0              \tag{7}
 \end{aligned}
$$
as $R\downarrow0$. Here $C$ is independent of $L$ and $\epsilon_L(R)\to0$ for fixed $L$. We allow the radius to depend on the polynomial degrees.

**Proof of (7).** Multiplication adds the weights with norm bound given by the product rule. For $d=L+O(1)$,
$$
 \|\mathcal T_h F\|_d\le(d+h)^{-1}\|F\|_d,\qquad
                 \|I_Z B\|_{d+1}\le C L^{-1}\|B\|_d.              \tag{8}
$$
The second estimate follows by integration on rays using bounded $Z'$, then $D I_Z B=\xi Z' B$. Replacing $Z$ in this operator by $z_0$ costs at most $C R^{L-1}\|B\|_d$ in the same norm, also for the difference due to two choices of $\delta$ with the factor $\|\delta_1-\delta_2\|_L$, since $|\delta'|\le L|\xi|^{L-1}$. The integral estimates continue to hold for all larger weights. Multiplication by a fixed power of $\xi$ or its inverse shifts weights with bounded constants. In particular $Q_i$ and $1/Q_i$ shift them by $h_i-1$ and $1-h_i$ with bounded constants for small $R$.

First, in weights shifted by the normalization,
$$
 \begin{aligned}
       V_i^r(Z,s)/Q_i &=\delta+E_i^a,\\
       -V_i^r(Z,b+T)/Q_i &=K_i^0\eta+E_i^b ,
 \end{aligned}                                                     \tag{9}
$$
where the errors at the origin of the ball and their Lipschitz constants in weight $L+2$ tend to zero for fixed $L$. The base traces are of high order by (3) and the polynomial approximations. In the remote expression the one-variable function $V_i^r(z,b+T_0(z))$ vanishes to order at least $J$ by the true root on the edge. Its derivative is $V_{i,z}^r+T_0' V_{i,w}^r$ there, of order at least $J-1$. Thus there is no low-order term in $\delta$ from that expression, and the coefficient of $\eta$ in the negative remote trace equals $K_i^0$ up to the high-order error. All terms of degree at least two in the increments have order at least $2L-2|e|-h_i-2$ after normalization, also in differences with one factor replaced by its difference. Indeed $Z$ stays comparable to $\xi$, $T_0'(Z)Z^{-e}$ costs at most $|e|$ powers, a change in this multiplier costs at most one further power times the change in $Z$, and differentiation by $D$ preserves the indicated orders. Taylor's formula with bounded derivatives gives the norm estimates since $2L-2|e|-h_i-2>L+2$ for large $L$.

For the remote equation in (5) write $B_i=Q_i B_i^*$. The sum over $l\ge1$, divided by $Q_i$, defines a linear operator on $B_i^*$ of norm at most $C/L$ from weight $L$ to weight $L+2$. Indeed $T=O(\xi^N)$ with the corresponding derivative estimate, and each $I_Z$ gains one power by (8). The series is bounded by summing the resulting exponential series. Its dependence on the pair has Lipschitz constant tending to zero in this operator norm for fixed $L$, by the replacement estimate in (8) and the fact that differences of $T$ cost at most $C_L|\xi|^{L-|e|}$ times the pair distance, including $D$ derivatives. In weight $L$ the operator thus has norm at most $C R^2/L$. Solving the equation by a geometric series and using (9) gives
$$
          B_i^*=K_i^0\eta+E_i^c,\qquad
                    \operatorname{Lip}_{L+2} E_i^c\le C/L+\epsilon_L(R),
$$
with vanishing base norm as in (7). In detail, $B_i^*$ is uniformly bounded and Lipschitz in weight $L$ by the inverse bound and the equation for differences. Substituting this back into the integral sum gives the asserted estimate in the stronger weight.

In the physical expression $P_i(\xi,s)/Q_i$, all terms $l\ge2$ satisfy the error bounds of (7) by (8). In the term $l=1$ we can replace $s-b$ by $-b$, $B_i^*$ by $k_0\eta$, $Z'$ by $1$ and $Q_i$ by its leading monomial in both numerator and denominator, with the same error bounds. Each discarded multiplier error gains at least one power and the integral gains another with factor $C/L$. For $Z'-z_0'$ use (8) directly, which does not differentiate $Z'$ again. The surviving expression is
$$
          p b k_0\,\xi^{1-h_i}\int_0^\xi u^{h_i-1}\eta(u)\,du
                    =p b k_0\,\xi\mathcal T_{h_i}\eta .
$$
All constants multiplying $1/L$ here use only the fixed leading coefficients and first derivatives of the normalized multipliers, uniformly bounded after reducing $R$ for each $L$. Together with (9) and the $l=0$ term this proves (7).

## 3. Continuation if the coefficient test fails

Suppose first that $\gamma_i\ne\gamma_1$. Take the pair of equations
$$
           M_1=0,\qquad (M_i-M_1)/\xi=0 .
$$
By (6)–(8), on the two spaces of weight $L$ the left sides equal the invertible constant map
$$
       (\delta,\eta)\longmapsto
            (\delta+k_0\eta,\,(\gamma_i-\gamma_1)\eta)
$$
plus a remainder of Lipschitz constant at most $C/L+\epsilon_L(R)$, with norm at the origin tending to zero as $R\downarrow0$. Division by $\xi$ is permitted since $\delta$ and $k_0\eta$ cancel in the difference. For the integral contribution use (8) after dividing.

Suppose next all $\gamma_i$ agree. It suffices to check the affine dependence of $\sigma_i$ on a basis of four rows with distinct orders. Indeed a linear combination has lowest order equal to the smallest order present in it. Its $K_i$ is a weighted average of the individual quotients with weights given by the combination coefficients times the physical denominators in (1), divided by the combined denominator. The weights sum to one, and those above the smallest order are $O(|z|)$. When the constant and linear terms agree this preserves the quadratic coefficient of the smallest order. Such a basis exists by successively cancelling the lowest physical coefficient.

If the quadratic test fails, select three rows of different orders with
$$
        b_i=\frac{\widetilde\sigma_i-\widetilde\sigma_1}{h_1-h_i}
              \quad (i=2,3),\qquad b_2\ne b_3 .
$$
Define
$$
       U_i=\frac{M_i-M_1}{\xi(h_1-h_i)},\qquad
                 P=1+(h_2-h_3)\mathcal T_{h_3}.
$$
By (6)–(8) and Fubini,
$$
 \begin{aligned}
   \mathcal T_{h_i}-\mathcal T_{h_1}
        &=(h_1-h_i)\mathcal T_{h_i}\mathcal T_{h_1},\\
   U_i&=b_i\xi\eta+p b k_0\,\mathcal T_{h_i}\mathcal T_{h_1}\eta
                   +\widetilde E_i .
 \end{aligned}
$$
The errors now have Lipschitz constant at most $C/L+\epsilon_L(R)$ in weight $L+1$ and their base norms in that weight tend to zero. The crucial identity is $P\mathcal T_{h_2}=\mathcal T_{h_3}$. Thus the pair
$$
                M_1=0,\qquad (P U_2-U_3)/\xi=0                    \tag{10}
$$
has left sides equal in weight $L$ to
$$
         (\delta+k_0\eta,\,(b_2-b_3)\eta)
$$
plus a remainder with the same small bounds. Indeed the two integral terms of weight $L$ cancel exactly **before** division by the last $\xi$. The extra $\mathcal T_{h_3}(\xi\eta)$ costs at most $C/L$ in weight $L+1$. This proves the required invertibility estimate also in this case.

In each case multiply the negative remainder by the inverse constant matrix to define a fixed point map. Choose $L$ large and then $R$ small so that it maps the closed unit ball into itself with Lipschitz constant below $1/2$. The solution on the lower half-disk restricts to the unique solution on the diameter, because all integrals there use only diameter values. The actual data from (4) are in that ball after shrinking $R$, and satisfy every equation used, including (10) in the second case. Hence $Z$ agrees there with $z_*$. Gluing as in Section 1 gives an analytic wall with nonzero tangent. This contradiction proves (2).

**What the test leaves.** Normalizing by the physical derivatives makes the first correction from integration depend only on $h_i$ and a common scalar. It can be eliminated with three distinct orders. The [symbolic checks](check_smooth_wall_coefficients.py) verify this cancellation and the coefficient changes. If the linear coefficients are equal and the quadratic coefficients are affine in $h_i$, the second constant matrix in the proof is singular. The argument gives no continuation in that case, nor does it force a second obstacle to have this type of contact.

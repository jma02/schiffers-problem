# Convergence when all the derivative ratios agree to every order

Fix $k>0$ and two distinct plane wave directions in the planar sound-soft problem. They may be opposite. Use the [smooth wall setting](one-branch-at-a-smooth-wall.md). The wall is smooth near $0$ with horizontal tangent, $b$ is in the conjugate fluid and $V$ is the complexification of the real and imaginary parts of the total fields on a fixed determination. Write $z=x_1+i x_2$, $w=x_1-i x_2$, $p=k^2/4$, so $V_{zw}=-pV$. Use the physical lift near $(0,0)$ and a fixed second-coordinate path specifying the determination at $(0,b)$.

Consider the case left by [the first-difference theorem](first-difference-at-a-smooth-wall.md) in which the Taylor series being compared are identical. All series at the wall initially mean formal Taylor series, obtained to every finite order as in [Section 1 of the coefficient proof](two-more-coefficients-at-a-smooth-wall.md). Write $w=S(z)$ for the series of $\bar z$ along the physical wall, so $S(0)=0$, $S'(0)=1$. Write $B(z)=b+t(z)$ for the series of the arriving graph, where $t(z)\sim\lambda z^N$ with $\lambda\ne0$ and positive integer $N$. A star on a series conjugates its coefficients. Thus $S^*(S(z))=z$.

Take three real row combinations with distinct physical orders $h_1,h_2,h_3$, available by real independence and cancellation of the purely imaginary leading coefficients. Define
$$
     q_i=V_{i,z}(z,S(z))\sim d_i z^{h_i-1},\quad d_i\ne0,
     \qquad R_i=V_{i,w}(z,B(z)).
$$
Assume the following identity of series with a common scalar $U$, where $e$ is an integer of either sign or zero,
$$
              V_{i,z}(z,B(z))=U q_i,\qquad
              U=z^e(k_0+O(z)),\qquad k_0\ne0.                     \tag{1}
$$
This is exactly agreement of the normalized derivative ratios to all orders. If (1) holds for a basis it holds for all combinations by linearity. The two zero traces give
$$
             V_{i,w}(z,S(z))=-q_i/S',\qquad R_i=-U q_i/B'.        \tag{2}
$$

**Theorem.** Under (1) the series $S,B$ converge. The Taylor series of the complexified field at the physical and remote pairs converge in both variables. In particular the physical wall and the arriving graph have convergent Taylor series. This conclusion concerns their series. A separate argument is needed to rule out an actual difference flat to every order.

The main issue is the case $e=0$, $k_0=1$. The algebraic part of a derivative comparison can then vanish to high order. We use a third row to cancel it exactly. The resulting integral equation loses only three derivatives on polynomials of any degree. Estimating finite groups of Taylor coefficients makes this loss compatible with convergence.

## 1. Equations for three series

Treat $B(z)$, $C(z)=B^*(S(z))$ and $S(z)$ as independent unknown series, of constant terms $b,\bar b,0$. The letters $C,S$ specify the second graph in its own coordinate by the parametrization $(S(z),C(z))$. At the desired solution the displayed conjugacy holds, but no conjugation of unknowns is used in the equations.

For each row, let $f_i(w)=V_i(0,w)$ along the path from $0$ to $b$. This is continuous there and holomorphic in a disk about $b$. For a trial $B$ construct the remote field $Y_i$ by
$$
       Y_i(z,w)=f_i(w)-f_i(B(z))
           -p\int_{B(z)}^w\int_0^z Y_i(u,v)\,du\,dv .             \tag{3}
$$
Thus it vanishes on the trial graph with the specified first-axis data. Iteration determines all coefficients including $G_i(z)=Y_i(z,0)$ at the physical end of the path. Use the reflected data $f_i^*$ on the conjugated path and the graph $(S,C)$ to construct the opposite axis value $F_i(S(z))$ in the same way. In the latter equation the integral in the first coordinate is $\int_0^z(\cdot) S'(u)\,du$, and the graph endpoint is $C(z)$. This uses no inverse series for $S$.

Construct the field $P_i$ at the physical corner by
$$
 P_i(z,w)=G_i(z)+F_i(w)-p\int_0^z\int_0^w P_i(u,v)\,dv\,du .       \tag{4}
$$
Compute with $w=S(x)$, again using integration against $S'(x)\,dx$. At the desired formal solution these are precisely the Taylor series on the respective lifts. For (3) integrate the mixed equation at the actual remote root and take expansions. For (4) use the two physical axes, which are reflected conjugates because the rows are real on the physical plane.

For arbitrary trials put $q_i=P_{i,z}(z,S(z))$, $R_i=Y_{i,w}(z,B(z))$. Use the equations
$$
         M_i=P_i(z,S(z))=0\quad(i=1,2,3),\qquad
         J_i=q_iR_1-q_1R_i=0\quad (i=2,3).                       \tag{5}
$$
They hold at the formal solution by (2). We will not assume that arbitrary solutions to (5) come from obstacles.

## 2. Change in the fields when a graph moves

For a graph $B$, let $\mathcal D_B g$ solve the mixed equation with zero data on $z=0$ and value $g(z)$ on $w=B(z)$, where $g(0)=0$. It has the form
$$
 \begin{aligned}
      \mathcal D_B g(z,w)&=g(z)+\int_0^z K_B(z,w,u)g(u)\,du,\\
   K_B(z,w,u)&=-p(w-B(z))
             -p\int_{B(z)}^w\int_u^z K_B(v,y,u)\,dv\,dy .
 \end{aligned}                                                     \tag{6}
$$
This follows by integrating first in $z$ for the $w$ derivative, then in $w$ from $B(z)$, and interchanging the integrals. In particular $K_B$ is entire in $w$ coefficient by coefficient. At $u=z$, with derivatives taken **before** setting $u=z$,
$$
 \begin{aligned}
  K_B(z,w,z)&=p(B(z)-w),\qquad K_{B,w}(z,w,z)=-p,\\
  K_{B,z}(z,w,z)&=p B'(z)+p^2(w-B(z))^2/2 .
 \end{aligned}                                                     \tag{7}
$$
The last identity follows by differentiating the inner upper limit of (6). For $B^*$ use the same construction in the reflected coordinate. All uses of this kernel at the formal solution can be evaluated with $S,C$ and integration against $dS$.

Linearize (5) at the desired formal solution. Use a dot for variation and set $U_c=U^*(S(z))$. Normalize the variations by
$$
        \delta=\dot S/S',\qquad
        \alpha=U\dot B/B',\qquad
        \chi=U_c(\dot C-C'\delta)/C'.                              \tag{8}
$$
The divisions are by series with fixed nonzero first terms. We use only variations of sufficiently high order. The variation of the opposite graph at fixed first argument $S(z)$ is $\dot C-C'\delta$.

The first contribution to $\dot P_i$ at fixed arguments is $\mathcal D_B(q_i\alpha)$, since $-R_i\dot B=q_i\alpha$. Indeed its first axis agrees with the variation of $G_i$ by (3), and the other axis vanishes. The second contribution is $\mathcal D_{B^*}$ in the interchanged coordinates with input $-q_i\chi$ at the argument $S(z)$, since the physical derivative there is $-q_i/S'$ and $(B^*)'(S)=C'/S'$. These two contributions give exactly the variation of (4) at fixed arguments.

Set $k_i(z,u)=q_i(u)/q_i(z)$ and write $\ell_i=q_i'/q_i-q_1'/q_1$ for $i=2,3$. Then
$$
 \begin{aligned}
 \frac{\dot M_i}{q_i}
   &=-\delta+\alpha-\chi+
       \int_0^z k_i(z,u)\big(A(z,u)\alpha(u)+E(z,u)\chi(u)\big)\,du,\\
 \frac{\dot J_i}{q_i R_1}
   &=\ell_i(1-1/U)\alpha+
       \int_0^z (k_i-k_1)(z,u)
           \big(L(z,u)\alpha(u)+H(z,u)\chi(u)\big)\,du ,           \tag{9}\\
 A(z,u)&=K_B(z,S(z),u),\\
 E(z,u)&=-S'(u)K_{B^*}(S(z),z,S(u)),\\
 L(z,u)&=K_{B,z}(z,S(z),u)+(B'/U)K_{B,w}(z,B(z),u),\\
 H(z,u)&=-S'(u)K_{B^*,w}(S(z),z,S(u)).
 \end{aligned}
$$
The subscript $w$ on either kernel means the derivative in its second argument. To verify the second equation, $\dot q_i$ receives no term from $\dot S$ at the evaluation point since $P_{i,zw}=-pP_i=0$ there. Differentiating the first variation in (6) with respect to the first variable, the row-dependent local term after division by $q_i$ is $(q_i'/q_i)\alpha$. The terms $\alpha'$ and $A(z,z)\alpha$ cancel in the row difference. In $\dot R_i/R_i$ the evaluation contributes $(R_i'/R_i)\alpha/U$, since $Y_{i,zw}$ vanishes on the remote graph. The integral contributes $-B'/U$ times the integral with $k_i K_{B,w}$. By (2) the differences of logarithmic derivatives of $R_i$ and of $q_i$ are the same. This proves (9).

## 3. Inverting the linearized equations on polynomials

We use the difference of the first line of (9) for rows 2 and 1 divided by $z$, writing $u=zv$, $0\le v\le1$. Its integral weight is $k_2(z,zv)-k_1(z,zv)$, which vanishes at $v=1$. The constant-in-$z$ weight is $v^{h_2-1}-v^{h_1-1}$. With $D=z\,d/dz$ apply
$$
                 \frac{(D+h_2)(D+h_1)}{h_1-h_2}                  \tag{10}
$$
to the result. At coefficient degree $j$ the term acting on $(\alpha_j,\chi_j)$ is now
$$
                            p b\,\alpha_j-p\bar b\,\chi_j .        \tag{11}
$$
Indeed integration of $v^j$ against the constant weight gives $(h_1-h_2)/((j+h_2)(j+h_1))$. The constants $A(0,0),E(0,0)$ follow from (7).

If $e\ne0$ or $k_0\ne1$, multiply the second equation of (9) for row 2 by $1/(\ell_2(1-1/U))$. This gives $\alpha$ plus terms raising the degree. In detail $1/\ell_2$ has order one and $(1-1/U)^{-1}$ has order $\max(e,0)$ in this case. The possible pole from $B'/U$ costs at most $\max(e,0)$ powers. Along with (11) and the row 1 equation for $\dot M_1/q_1$, this gives an invertible constant matrix.

Now suppose $e=0$, $k_0=1$. Divide the second line of (9) by $\ell_i$, subtract the result for row 3 from that for row 2, and divide by $z^2$. The local term cancels identically. The integral now has weight
$$
 \mathcal W(z,v)=
       \frac{k_2(z,zv)-k_1(z,zv)}{z\ell_2}
       -\frac{k_3(z,zv)-k_1(z,zv)}{z\ell_3}.
$$
It and its first $v$ derivative vanish at $v=1$ to **every** order in $z$, since the two fractions each have derivative one there. Direct integration yields
$$
       \int_0^1 \mathcal W(0,v)v^j\,dv
                  =\frac{h_2-h_3}{(j+h_1)(j+h_2)(j+h_3)} .
$$
Apply $(D+h_1)(D+h_2)(D+h_3)/(h_2-h_3)$ to this equation. By (7) the terms in $B'(0)$ in $L(0,0)$ cancel because $U(0)=1$. The constant matrix for the two integral equations on $\alpha,\chi$ is therefore
$$
          \begin{pmatrix}
                p b & -p\bar b\\
                p^2 b^2/2 & p
          \end{pmatrix},
 \qquad \det=p^2 b\left(1+p|b|^2/2\right)\ne0.                   \tag{12}
$$
Here $b\ne0$ because the other coordinate is free. The first line of (9) for row 1 again supplies the equation for $\delta$.

We record the bounds needed to justify use of these operations at increasing Taylor degrees. On polynomials truncated at degree $m$ use
$$
            |g|_{\rho,m}=\sum_{j=0}^m |g_j|\rho^j .
$$
Multiplication with truncation is bounded by the product of the norms. Suppose that after changing $u=zv$ an integral has coefficient functions $W_l(v)$ in its weight, including the kernel multiplying an input. In (10) and (12) these functions have zeros at $v=1$ of order at least $a-1$ where $a=2,3$ respectively. Let $c_l$ bound their derivatives through order $a-1$ on $[0,1]$. The term taking degree $j$ to $j+l$ after the Euler polynomial is bounded by
$$
      C(1+j+l)^a c_l\int_0^1 (1-v)^{a-1}v^j\,dv
                      \le C'(1+l)^a c_l .                        \tag{13}
$$
This includes the full kernels because multiplication preserves the stated vanishing. Thus if $\sum_{l=1}^m (1+l)^3 c_l\rho^l$ is sufficiently small, the positive-degree terms are small operators in the truncated norm, with no dependence on the input degree. For the remaining undifferentiated equations ordinary multiplication and integration estimates suffice. The systems just derived have a bounded inverse on the truncated spaces by the geometric series about their constant matrices. The cost of applying the Euler polynomials to given residuals is at most $C(1+m)^3$. Fixed shifts of powers, such as divisions in (8)–(10), cost at most a fixed power of $\rho^{-1}$.

## 4. Why the formal series converge

We supply the degree and norm details because using an inverse that loses three derivatives one coefficient at a time would not by itself prove convergence. Write $X=(B,C,S)$ for the formal triple, $X_{<m}$ for its truncation below degree $m$, and $\mathcal F$ for all five equations (5). We will use (9) at the **formal solution**, where its cancellations are exact.

First we explain uniform bounds for the coefficient functions appearing in Section 3. Fix a sufficiently large integer $J$ and suppose at some small radius $0<\rho<1$ that
$$
       \sum_{J<j<m} (1+j)^K |X_j|\rho^{j-J}\le1,                 \tag{14}
$$
where the vector norm is the sum and $K$ is a sufficiently large fixed integer. Only finitely many derivatives and order shifts occur below. We can take $K$ larger than the sum of all differentiations in the formulas (including the two $v$ derivatives in (13)) plus ten, and $J$ larger than the sum of all divisions by powers of $z$ and differentiations plus ten. Their values do not depend on $m$.

Here are explicit rules for using (14).

* In the coefficient norm with weights $(1+j)^k\rho^j$, multiplication is bounded by the product because $1+i+j\le(1+i)(1+j)$. For multiple variables use total degree. Differentiation costs one weight and one shift, division by a fixed monomial costs its degree in shifts. For a tail supported above $J$ with bound (14), after $l$ such shifts and at most $K-k$ differentiations its norm with $k$ weights is at most $C\rho^{J-l}$. The fixed polynomial through $J$ has bounded norm, and after removing the constant term its norm is $O(\rho)$. Unit inverses are bounded by a geometric series once their nonconstant terms are small. For division by a series of positive order, remove its leading power first. Negative shifts in scalar factors can equivalently be kept outside products until the complete expression has no pole.
* The integrations in (3), (4), (6) preserve these bounds. In (3) take coefficient suprema on the fixed finite-length path and a small closed disk about $b$. Primitives in $w$ from $b$ have norm bounded by a fixed path length. Evaluation of such primitives or of $f_i$ at $B(z)$ uses the convergent Taylor series on that disk, with the norm of $B-b$ smaller than half its radius. Integration in $z$ gains a factor $O(\rho)$. Thus the successive integrations in (3) sum by a geometric bound. The reflected formula uses the same argument with a bounded multiplier $S'$. In (4) substitute $w=S(x)$ and use the product norm in $z,x$. Restricting to $x=z$ does not increase the total degree norm. In (6) use a fixed disk in the second argument containing both evaluations in its interior, and the total degree norm in $z,u$. Integration from $u$ to $z$ is the difference of two primitives and gains $O(\rho)$. The reflected version uses the coordinates $S(z),S(u)$ and the multiplier $S'$. Derivatives in the free variable use a smaller disk. The coefficients of $U$ can be computed from $-B'R_1/q_1$ and those of $U_c$ from the reflected formula, with the same finite shifts by (2).
* In $k_i(z,zv)$ remove the powers of $q_i$ first, leaving $v^{h_i-1}$ times a quotient of units. Substituting $u=zv$ in any kernel and taking up to two $v$ derivatives costs at most two degree weights. Thus the sum in (13) over strictly positive $l$ is $O(\rho)$ uniformly whenever the coefficients used are determined by $X_{<m}$. The first two rules also show that $\mathcal F(X_{<m})$ has bounded norm at $\rho$, using only the finite derivatives in its definition.

All these rules use a fixed number of shifts in total. In particular the series of integral iterates introduce no accumulating losses, since they gain powers and use fixed multipliers. We compute $q_i,R_i$ from (3)–(4), without any division by an unknown variation. When $U_c$ is needed, one can use $C'$ and the reflected remote derivative from (3) divided by the corresponding physical derivative times $S'$, by (2) with coordinates interchanged.

Now put $m'=\lfloor3m/2\rfloor$ and $\dot X=X-X_{<m}$. In formal series we have
$$
       D\mathcal F(X)\dot X
                  =-\mathcal F(X_{<m})+O(z^{2m-c_0}).             \tag{15}
$$
Here $D\mathcal F$ denotes the linearization, not the Euler operator. The fixed integer $c_0$ accounts for differentiations. Indeed after expanding at $X$, every nonlinear remainder contains at least two increments of order $m$ apart from the fixed derivative losses. This follows directly for multiplication, primitive evaluation and analytic substitution. In the integral equations their differences are solved by the same geometric iterations, which do not lower order. In particular it holds for $\mathcal F$ before any of the divisions used for its linearization.

All normalized inputs (8) start in order at least $m-c_1$ with fixed $c_1$. To recover $\dot X$ through degree $m'-1$ we need the normalized equations only through degree $m'+c_2$ for a fixed number of shifts $c_2$. In multiplying by coefficients of the inverse or of the normalization, only their degrees through $m'-m+c_3$ enter, for another fixed $c_3$, because every term being multiplied starts at order $m-O(1)$. These coefficients are determined by the already known $X_{<m}$ for large $m$, even accounting for the fixed shifts in their construction. This applies also to (13) and to the factors normalizing the right side of (15), which starts at order $m-O(1)$ by that identity. Thus the use of (14) for the formal linearization does not presume any estimates for the unknown new coefficients.

Choose the initial degree large enough that $2m-c_0$ exceeds all needed degrees including shifts. Apply the bounded inverse from Section 3 to (15), using (14) and the rules above, then undo (8). We obtain for fixed constants $C_0,A_0>0$ independent of $m,\rho$,
$$
                 \sum_{m\le j<m'} |X_j|\rho^j
                           \le C_0(1+m)^{A_0}\rho^{-A_0}.          \tag{16}
$$
Indeed there are only the three Euler differentiations on the right, bounded multipliers and fixed monomial shifts. The norm of the known right side is bounded before normalization. The input cannot have further degrees contributing downwards except through these fixed shifts.

For completeness, the radius reductions can be made with positive limiting radius. Start at a sufficiently large $m_0>2J$ and a sufficiently small $\rho_0$ so that (14) holds with bound $1/2$ for the initial polynomial and all preceding smallness requirements hold. For successive $m=m_j$, $m_{j+1}=\lfloor3m_j/2\rfloor$ take
$$
 \rho_{j+1}=\rho_j
 \left(\frac{2^{-j-2}\rho_j^{A_0+J}}
                {C_1(1+m_j)^{A_0+K}}\right)^{1/(m_j-J)}
$$
with $C_1\ge1$ large enough. Equation (16) shows that the new group contributes at most $2^{-j-2}$ to (14) at $\rho_{j+1}$. Previous contributions cannot increase. The numbers $-\log\rho_j$ remain bounded since their recursion has multiplicative factors $1+(A_0+J)/(m_j-J)$ and additive terms $O((1+j+\log m_j)/(m_j-J))$, with both the excesses of the factors and the additive terms summable. This proves convergence of $X$.

Equations (3) and (4) now converge on small disks, and $S$ is locally invertible. For the physical wall, the inverse of $z\mapsto(z+S(z))/2$ gives its convergent parametrization by the real coordinate to every Taylor order. This proves the theorem.

**What worked and what remains.** The division by logarithmic derivatives before subtraction makes the integral weight vanish twice at the moving endpoint. This gives the three-derivative estimate (13). Losing a fixed polynomial factor per group of coefficients is affordable in (16). The [exact checks](check_agreeing_derivatives.py) verify the operator constants and the determinant, and test the cancellations for nonconstant conormal series. Convergence of Taylor series still allows a smooth function that differs from its series by a flat function. Neither a nonzero finite first difference nor a contact where both coordinates reach walls is addressed here.

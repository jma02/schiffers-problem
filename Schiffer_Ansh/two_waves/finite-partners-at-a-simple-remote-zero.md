# Finite partner counts at a simple remote zero

Let $D$ be a nonempty bounded planar sound-soft obstacle with $C^2$ boundary and connected exterior $E$. Fix $k>0$ and one prescribed plane wave. Use its two real total fields, meaning the real and imaginary parts, complexified separately to a column $V$ in the independent coordinates $z=x_1+i x_2$, $w=x_1-i x_2$. Write $E^*=\{\bar z:z\in E\}$ and $p=k^2/4$. Thus $V_{zw}=-pV$. A partner of $w$ is a value of $z$ on a joint zero curve in $E\times E^*$, allowing continuation of the column on all determinations from the physical exterior. Omit isolated joint zeros.

**Theorem.** Fix a wall point $z_0$, a point $b\in E^*$, and a determination arriving at $(z_0,b)$ from the fluid side. Suppose
$$
                 V(z_0,b)=0,\qquad V_w(z_0,b)\ne0.                \tag{1}
$$
Then in a neighborhood of this pair the number of partners on this determination is bounded uniformly in $w$. This includes a contact at which the first derivative of the zero graph vanishes, with no condition on the physical normal derivatives.

Consequently, for either one or two prescribed incident directions, an unbounded partner count over a compact set of fixed second coordinates requires a wall contact with **every entry** of the remote derivative zero. In the case of two waves the same determination has to satisfy this for both. Opposite directions are included. Interchanging the coordinates gives the analogous result. We give the passage to varying determinations in Section 7.

The [previous tangency test](tangency-at-the-wall.md) imposed a comparison between the orders of two zeros. We remove that condition. There are two issues. A zero graph could have no first nonzero Taylor term at the wall. Also two leading equations can give a double root, where differentiating a chosen root is unreliable. The proof uses an independent trial coordinate in the Helmholtz integral formula, then estimates variation on a segment whose two endpoints have the same partner value.

## 1. Coordinates and the integral formula

Translate and rotate so that $z_0=0$ and the tangent is real. Fix a local conformal coordinate $z=Z(\tau)$ taking a half-disk to the fluid near zero, with $Z(0)=0$ and $Z'(0)=1$. Use the upper or lower half-disk as appropriate. By boundary regularity $Z$ is $C^{1,\alpha}$ up to the diameter for any fixed $0<\alpha<1$, reducing the patch if necessary. We only need some $\alpha>0$. Write $r=|\tau|$ and $y=|\Im\tau|$.

By (1), on a small fluid patch all joint germs are on a single graph $w=b+t(\tau)$ with $t(0)=0$. It is holomorphic inside and $C^{1,\alpha}$ up to the diameter, by the contour formula for a simple root and the one-sided layer regularity in [Section 1 of the tangency test](tangency-at-the-wall.md). For the Hölder assertion one can decrease $\alpha$ in the Cauchy transform estimate for the Hölder conormal. If no joint germs occur there is nothing to prove. Otherwise both entries vanish on the whole graph by continuation. It is nonconstant. At fixed free $w$ the incident term grows exponentially on a suitable ray in $z$, while the scattered term on that determination grows at most like $\exp(C\sqrt{|z|})$. We may assume $t'(0)=0$, since otherwise the graph is locally one-to-one by integration on segments in the half-disk.

For any nonzero constant complex row combination write $u(\tau)$ for its physical field and $q=\partial_\tau u$. We have
$$
   \Delta u=-k^2 |Z'|^2 u,\qquad u=0\ \text{on the diameter},\qquad
   q(\tau)=h a\,\tau^{h-1}+o(r^{h-1}),\qquad |u|\le C y r^{h-1}, \tag{2}
$$
for an integer $h\ge1$ and $a\ne0$. Here and below all edge asymptotics are uniform in the half-disk. This is the finite-order argument of [Section 4 of the rough limit chart](../scratchpad2/rough-angular-limit-chart.md), which applies to the regular conformal chart here. In that argument one reflects $u$ oddly and the potential evenly. The equation for $\bar\partial q$ has right side $-p|Z'|^2u$, and $u$ is recovered by normal integration from the diameter. The same argument applies to complex combinations by applying it to their real and imaginary parts. For a real solution the leading coefficient of $q$ is purely imaginary, so the two real leading terms cannot cancel upon multiplication of the second by $i$. No nonzero combination vanishes identically by the incident asymptotics. Along the full diameter the boundary gradient of $u$ is Hölder continuous. We will improve (2) quantitatively in Section 2.

For each row also let $m$ be the order in $v$ of $V(0,b+v)$, using row notation for $V$ when convenient. This is finite. A nonzero combination has incident part a nontrivial combination of the two opposite exponentials, so a ray of exponential growth in $w$ excludes an identically zero fiber even at the wall, by the integrable layer logarithm. Choose a basis of two rows as follows.

* Row 1 has the smallest physical order $h_1$ and $m_1=1$. This is possible since each failure is a proper complex linear subspace.
* Row 2 annihilates $V_w(0,b)$. Write $m_2=m\ge2$ and $h_2\ge h_1$ for its orders.

Write $a_i$ for the coefficients in (2) and $c_i$ for the leading coefficients at the remote zero, so $V_i(0,b+v)=c_i v^{m_i}+O(v^{m_i+1})$.

Introduce an independent trial coordinate $\xi$ and set
$$
 J(X,Y)=\sum_{n\ge0}\frac{(-pXY)^n}{(n!)^2}.
$$
Use the fixed second-coordinate path from the physical lift of 0 to the prescribed lift of $b$, as in the tangency test. Put
$$
 \begin{aligned}
   B_i(\xi,w)&=V_i(0,w)+\int_0^w J_Y(\xi,w-v)V_i(0,v)\,dv,\\
   d_\tau L_i(\tau;\xi,w)
     &=J(\xi-Z,w-\bar Z)q_i\,d\tau
                 -J_Y(\xi-Z,w-\bar Z)u_i\,d\bar Z,\qquad L_i(0;\xi,w)=0,\\
   \mathcal V_i(\tau;\xi,w)&=B_i(\xi,w)+L_i(\tau;\xi,w).
 \end{aligned}                                                     \tag{3}
$$
In this formula $\bar Z=\overline{Z(\tau)}$. The last integral is path independent. The identities needed below are
$$
 \mathcal V_i(\tau;Z(\tau),w)=V_i(Z(\tau),w),\qquad
 B_{i,\xi w}=-pB_i,\qquad
 \partial_{\bar\tau}L_i(\tau;Z(\tau),w)=0,                         \tag{4}
$$
the last partial derivative taken with the trial coordinate held fixed and then evaluated at $Z(\tau)$. These are the [characteristic identities of Section 2](../scratchpad2/rough-angular-limit-chart.md), also valid with initial point on the edge by one-sided continuity. Directly, the two cross derivatives in the physical integral agree by the mixed equation, and deformation to a horizontal leg followed by a vertical one gives the first identity since $J_Y(0,Y)=0$. The value of $B_i$ at $\xi=0$ is $V_i(0,w)$. The functions in (3) are holomorphic in the trial variables near $(0,b)$.

## 2. Approximation by a regular physical chart

We record the estimates needed to use (3) close to the diameter, including points much closer to the diameter than to the origin. Suppose for some noninteger $d>0$ we have a holomorphic function $P$ near zero with
$$
                          Z(\tau)=P(\tau)+O(r^{1+d}).              \tag{5}
$$
Initially we may take $P(\tau)=\tau$ and $d$ small. We do not assume a corresponding estimate on the boundary derivative of the error.

For each row of physical order $h$ there is a real analytic solution $u^P$ of the pulled back equation for $P$, zero on the diameter, for which
$$
 |\nabla^j(u-u^P)|\le C r^{h+d+3/2-j},\qquad j=0,1,2.             \tag{6}
$$
Gradients here are real coordinate derivatives. We detail the estimate.

By interior Cauchy estimates $|Z'-P'|\le C r^{1+d}/y$. The right side in the equation with the potential $k^2|P'|^2$ transferred to the left is therefore $O(r^{h+d})$ by (2) and boundedness of $Z'$. Begin with $u^P=0$. If a remainder $v=u-u^P$ is $O(r^l)$ for $l\ge h$, its Laplacian is $O(r^{\min(l,h+d)})$ and is locally Lipschitz up to the diameter with bounded gradient. Indeed $Z''=O(1/y)$, $u=O(y)$ and $\nabla u$ is bounded. The odd extension has no jump of the first derivatives and its Laplacian has a Lipschitz odd extension, since both solutions vanish on the edge.

Here is the elementary potential estimate we use. For an odd remainder with $\Delta v=O(r^b)$ and this Lipschitz bound one can subtract a sum of odd homogeneous harmonic polynomials of degrees $<b+2$ leaving an error $O(r^{b+2}(1+|\log r|))$, with the same bound divided by $r^j$ for derivatives $j=1,2$. Use the logarithmic potential of the right side in a fixed disk plus a harmonic function. For the kernel outside $2r$ use its expansion in the target about zero, keeping degrees $<b+2$. The coefficients converge down to zero since the degree $n$ kernel costs $C_n|x|^{-n}$ for $n>0$. The first omitted degree $N=\lceil b+2\rceil$ costs at most
$$
                     C r^{N-j}\int_{2r}^{r_0}s^{b+1-N}\,ds
$$
for the differentiated remainder. The subtracted polynomial terms from the inner disk satisfy the stated bounds as well. On the inner disk use direct integration for orders zero and one. For the second derivatives take the principal value, subtract the source at the target on a centered disk of radius $r/2$ and include the bounded multiple of its value from the distributional derivative. The integral there is bounded by $C\int_0^{r/2}\min(r^b,s)\,ds/s$. The rest costs $O(r^b)$. This proves the estimate. Oddness follows by the symmetry of the disk.

When the first nonzero harmonic term has degree $n<b+2$, subtract an analytic solution of the equation with potential $k^2|P'|^2$ starting with that polynomial. Prescribe zero trace and the normal derivative of the polynomial on the diameter in the analytic Cauchy problem. The power series recursion starts with the given polynomial and the next correction has degree at least $n+2$. Repeat in increasing degree, adding the solutions to $u^P$. More explicitly, with a remainder $O(r^l)$ the potential estimate gives the expansion up to any power strictly below $\min(l,h+d)+2$. If needed first improve the bound to that power when all the intervening coefficients vanish. Subtracting a leading term improves the order at least to the next integer or any smaller target below the cutoff. Finitely many steps reach $h+d+3/2$, subtracting terms of degree strictly below this target. In the last estimate use $b=h+d$ once $l\ge h+d$ or stop earlier if the cutoff already exceeds the target. This proves (6), including derivative estimates. The same argument with the original potential and $u=O(r^h)$ gives the initial quantitative leading expansion in (2).

Define $L_i^P$ by (3) with $Z,u_i$ replaced by $P,u_i^P$. Then
$$
                      C_i(\tau)=L_i^P(\tau;P(\tau),b)
$$
is holomorphic through zero by (4) and real analyticity, with leading term $a_i\tau^{h_i}$. In all estimates below a fixed annulus in the rescaled variable $x=\tau/\rho$ means $1/2\le |x|\le 2$ in the chosen half-plane, or any slightly larger fixed annulus. The number $\rho>0$ tends to zero. The following estimates hold for $|\xi|=O(\rho)$, $|w-b|$ small.

* At fixed trial variables $L_i-L_i^P=O(\rho^{h_i+d+1})$, also after a first derivative in the real coordinates of $x$. Indeed in (3) the error in $J$ is $O(\rho^{1+d})$, the error in $q_i$ is bounded by (6), and the term with $Z'-P'$ uses $|u_i|\le C y \rho^{h_i-1}$. The same estimates hold after trial derivatives on a smaller fixed trial neighborhood, by the same calculation and Cauchy estimates. Integrate along radial segments for the values.
* Trial derivatives in $\xi$ of $L_i$ and their first scaled $x$ derivatives are $O(\rho^{h_i})$. A change from $b$ to $b+v$ at $|\xi|=O(\rho)$ costs $O(\rho^{h_i+1}|v|)$ also for those first $x$ derivatives at fixed $\xi$, by the factor $\xi-Z$ in $J_Y$.

These bounds gain a power of $\rho$ over the coordinate error when applying the mixed equation. Keeping the trial variable independent is essential in the derivative estimates.

## 3. Finding the scale of the graph

Write $B_i(\xi)=B_i(\xi,b)$ in single-argument expressions. If its order is $n_i$ (allow $+\infty$ for an identically zero function), the mixed equation gives
$$
 B_i(\xi,b+v)=B_i(\xi)+c_i v^{m_i}
        +O\left(|v|^{m_i+1}+|\xi v|(|\xi|^{n_i}+|v|^{m_i})\right).
                                                                    \tag{7}
$$
Omit the term with infinite order. This follows by integration on a rectangle from the two axes and absorption for small $|\xi v|$. The same bounds for analytic remainders hold with scaled derivatives on smaller disks.

If $B_i(\tau)+a_i\tau^{h_i}$ has a nonzero term at order $l=\min(n_i,h_i)$, we already have finite local valence. In fact the joint identity, (3), (7) and Section 2 with small $d$ give $|t|^{m_i}\asymp r^l$ at all small nonzero points. For fixed $t$ use $\rho=|t|^{m_i/l}$ and pass to subsequences of its normalized phase. On fixed half-annuli, the row divided by $\rho^l$ tends with one derivative in $x$ to a polynomial $A x^l+C$ with $A,C\ne0$, using $Z'(\rho x)\to1$. All limiting roots there are simple. Near each such root integrate the derivative error along segments in a disk intersected with the half-plane to obtain injectivity for large indices. This bounds the number of roots, even for sequences approaching the diameter. There are no other roots at $t=0$ near zero. Thus we can assume
$$
              B_i(\xi)=-a_i\xi^{h_i}+O(\xi^{h_i+1})
                                    \qquad(i=1,2).               \tag{8}
$$
The same substitution gives $|t|^{m_i}=O(r^{h_i+\alpha_0})$ for some $\alpha_0>0$, by the initial $C^{1,\alpha}$ bound and (6)–(7).

For $d>0$ define
$$
          A(d)=\max_{i=1,2}\frac{h_i+d}{m_i}.
$$
Call $d$ admissible if there is a holomorphic $P$ as in (5) and $t=O(r^{A(d)})$. All sufficiently small positive $d$ are admissible. Let $D_*$ be their supremum. Admissibility is downward closed. We treat the case $D_*<\infty$ first. Put
$$
             a=A(D_*),\qquad e_i=m_i a-h_i-D_*\ge0.
$$
At least one $e_i$ is zero. Choose a noninteger admissible $d<D_*$ with $D_*-d<1/8$. Fix the approximation and the $C_i$ of Section 2 for this $d$.

Let $P_i$ be the holomorphic solution near zero of $B_i(P_i)+C_i=0$ with $P_i(\tau)=\tau+O(\tau^2)$. Existence and uniqueness follow by dividing by $\tau^{h_i}$ and solving for $P_i/\tau$ near 1 using (8). In (3) evaluated at $Z,b+t$, replacing $L_i$ by $C_i$ costs $O(r^{h_i+d+1})$. Indeed use (5), Section 2 and $t=O(r^{1+d})$ from row 1. Hence
$$
 B_i(Z)-B_i(P_i)+c_i t^{m_i}=O(r^{h_i+d+1}).                     \tag{9}
$$
This uses (7) and $m_i A(d)\ge h_i+d$. It follows that $Z-P_i=O(r^{1+d})$ since the divided difference of $B_i$ on these arguments is asymptotic to $-h_i a_i\tau^{h_i-1}$. We may also use **every** admissible $d'$ between $d$ and $D_*$ to bound $t$ in (9), keeping the same $P_i$ and error. Thus $Z-P_i=O(r^{1+d'})$ for each such $d'$. We conclude that the analytic difference $P_1-P_2$ has order at least $1+D_*$.

For $x=\tau/\rho$ in a fixed half-annulus set
$$
          v=\frac{t}{\rho^a},\qquad
          u=\frac{Z-P_1}{\rho^{1+D_*}},\qquad
          b_i=h_i a_i .
$$
Both $v,u$ are $O_\epsilon(\rho^{-\epsilon})$ for every $\epsilon>0$. Divide (9) by $\rho^{h_i+D_*}$ and expand. For some $\epsilon_0>0$ this gives
$$
 \begin{aligned}
    -b_1 x^{h_1-1}u+\mathbf1_{e_1=0}c_1 v&=O(\rho^{\epsilon_0}),\\
    -b_2 x^{h_2-1}(u+P_0(x))+\mathbf1_{e_2=0}c_2 v^m
                                                   &=O(\rho^{\epsilon_0}), \tag{10}
 \end{aligned}
$$
where $P_0(x)$ is the term of degree $1+D_*$ in $P_1-P_2$, evaluated at $x$, or zero if absent or the degree is nonintegral. To verify the power saving, (9) gives exponent $1+d-D_*>0$, the quadratic remainder in expanding $B_i$ gives $O(\rho^{D_*}|u|^2)$ up to bounded terms, and any suppressed remote power has its strictly positive factor $\rho^{e_i}$. Choose $\epsilon$ in the subpower bounds smaller than the finitely many losses allow.

Eliminate $u$. The limiting equation is
$$
    G(x,v)=\mathbf1_{e_2=0}c_2v^m
          -\mathbf1_{e_1=0}\frac{b_2 c_1}{b_1}x^{h_2-h_1}v
          -b_2 x^{h_2-1}P_0(x)=0 .                               \tag{11}
$$
At least one power of $v$ occurs and the leading coefficient is bounded away from zero on fixed half-annuli. Thus $v$ and then $u$ are bounded by (10). On the half-plane use one determination of $x^a$. Each term of $G(x,x^a s)$ has factor $x^{h_2+D_*}$, so
$$
                         G(x,v)=x^{h_2+D_*}g(v/x^a)              \tag{12}
$$
for a fixed nonconstant polynomial $g$ with powers among $0,1,m$.

By (10)–(12) the distance of $t(\tau)/\tau^a$ to the finite root set of $g$ tends uniformly to zero, at a positive power rate by polynomial factorization. Connectedness of each small open half-disk gives a single limiting root $s_0$. It cannot be zero. Otherwise $v=O(\rho^\epsilon)$ for some $\epsilon>0$, and (10) gives the same type of gain for $u$. Then $P_1$ and the improved bound on $t$ make some $d'>D_*$ admissible. We have proved
$$
          t(\tau)=\tau^a(s_0+o(1)),\qquad s_0\ne0.                \tag{13}
$$
Every nonzero root of $g$ is simple or double, since a nonzero repeated root requires both nonconstant terms and the second derivative there cannot vanish. We next prove that even the double case gives a finite partner count.

## 4. An estimate before choosing a root

For $x$ in a fixed half-annulus and bounded independent trial variables $U,V$ form
$$
 F_{i,\rho}(x,U,V)=\rho^{-h_i-D_*}
       \mathcal V_i\big(\rho x; P_1(\rho x)+\rho^{1+D_*}U,\ b+\rho^a V\big).
                                                                    \tag{14}
$$
Capital $U,V$ in this section denote trial scalars. The actual normalized values are $u_\rho(x),v_\rho(x)$ from Section 3. Both equations vanish there. Regard $x$ as two real variables. The functions (14) converge with one $x$ derivative and all fixed orders of trial derivatives on smaller bounded sets to the respective left sides of (10). This follows from the same expansions as (9)–(10) at the trial values, using the scaled first derivative bounds of Section 2. In using (5) for the trial first coordinate note that $P_1-P=O(r^{1+d})$ is analytic, so its first and second scaled derivatives are of the same size.

The first limiting equation has a simple root in $U$ throughout the half-annulus. Solve the first exact equation for $U=U_\rho(x,V)$ near that root and substitute into the second to obtain $G_\rho(x,V)$. On a small disk about any limiting pair $(x_*,s_0 x_*^a)$ with $x_*\ne0$, intersected in $x$ with the half-plane, this construction is uniform by the nonzero derivative in $U$. It includes the actual graph by (10) and (13). The convergence just described gives
$$
            G_\rho\to G,\qquad G_\rho(x,v_\rho(x))=0,\qquad
            \partial_{\bar x}G_\rho(x,v_\rho(x))=0 .              \tag{15}
$$
The last identity follows from (4) by implicit differentiation at the actual trial value, holding $V$ fixed. In particular the real differential in $x$ at such a point is complex linear.

We need a variation estimate on a small straight segment in the open half-plane. Write $D_x$ for the real differential. Let $x_0$ be its initial point, $V_0=v_\rho(x_0)$, and for a point $x$ on it put
$$
               \omega=\sup_{\xi\in[x_0,x]}|v_\rho(\xi)-V_0|.
$$
For $E_\rho=G_\rho-G$ we claim
$$
     |D_x E_\rho(x,V_0)-D_x E_\rho(x_0,V_0)|
                       \le o(1)\big(|x-x_0|+\omega\big).          \tag{16}
$$
The small factor tends to zero with $\rho$ uniformly on the indicated local sets. We give details because an unrestricted second derivative bound for $Z$ at a rough wall would not follow from (5).

First the actual coordinate error satisfies, with $\tau=\rho x$ and $\tau_0=\rho x_0$,
$$
 |(Z-P)(\tau)-(Z-P)(\tau_0)|
       \le C\rho^{1+d}|x-x_0|+C\rho^{1+D_*}\omega .                \tag{17}
$$
Indeed the actual $Z$ equals $P_1+\rho^{1+D_*}U_\rho(x,v_\rho(x))$, and the implicit function is uniformly Lipschitz in $x,V$ by the first derivative bounds. The analytic difference $P_1-P$ gives the first term.

Consider (14) at fixed $U,V$ in the small trial sets. The terms involving $B_i$ converge after combination with $C_i$ with two scaled derivatives in $x$, by analytic expansions. The terms from
$$
       L_i^P(\rho x;\xi,w)-L_i^P(\rho x;P(\rho x),b)
$$
also tend to zero after division by $\rho^{h_i+D_*}$ with two scaled derivatives. Indeed the approximating solution and coordinate are analytic. In the trial variables of (14) the first-coordinate difference from $P$ is $O(\rho^{1+d})$ and the second-coordinate displacement is $O(\rho^a)$. The estimates of Section 2 for the analytic model apply with two scaled derivatives by its convergent expansions. Here $a\ge1+D_*$.

It remains to compare $L_i$ and $L_i^P$. Terms from differentiating the trial coordinate $\xi$ are harmless. Their differences of first scaled derivatives between $x_0$ and $x$ are $O(\rho^{h_i+d+1}|x-x_0|)$ before normalization, by Section 2 with trial derivatives, since the trial first coordinate has bounded scaled derivatives through order two. For the derivative at fixed trial coordinates use (3) directly. In the following bounds put $h=h_i$. All sizes and differences refer to scaled differentiation.

* In $\rho J q_i$ the error in $q_i$ has size and Lipschitz constant $O(\rho^{h+d+1/2})$ by (6). The actual kernel is uniformly Lipschitz in $x$ since $Z'$ is bounded. The kernel difference when replacing $Z$ by $P$ is $O(\rho^{1+d})$, and its change is bounded by the right side of (17) up to a constant. This follows from Taylor's formula for the kernel with bounded derivatives, including the variation of the trial arguments. Multiplication by $\rho q_i^P$ and its scaled Lipschitz bound costs $O(\rho^h)$.
* In the other differential write the difference of $J_Y u_i\overline{Z'}$ and its model as
$$
 J_Y u_i(\overline{Z'}-\overline{P'})
       + J_Y (u_i-u_i^P)\overline{P'}
       +(J_Y-J_Y^P)u_i^P\overline{P'} .
$$
  Here $J_Y$ uses the actual coordinate and $J_Y^P$ uses the model. The last two terms, multiplied by $\rho$, satisfy the preceding bounds by (6) and (17). For the first term the restricted estimate (16) is needed only along the implicit substitution at $V_0$. At $x_0$ the actual kernel derivative $J_Y$ vanishes because the trial coordinate equals $Z(\tau_0)$. Along the substituted path its size is at most $C\rho|x-x_0|$ by boundedness of $Z'$ and the first derivative bound for $U_\rho$. Also $|u_i(\overline{Z'}-\overline{P'})|\le C\rho^{h+d}$ by the factor $y$ in (2) and the interior Cauchy bound following (5). Thus after multiplication by $\rho$ the variation of this term is at most $C\rho^{h+d+2}|x-x_0|$.

To clarify the substitution, all estimates for the partial $x$ derivatives just made are evaluated at $U=U_\rho(x,V_0)$ at the two points. All analytic coefficients have uniformly bounded changes per unit length there. For the partial $U$ derivatives the errors have Lipschitz constants tending to zero by the already proved first derivative convergence with trial derivatives. The derivative of the substituted equation is
$$
     D_xF_{2,\rho}
       -(\partial_U F_{2,\rho})(\partial_U F_{1,\rho})^{-1}D_xF_{1,\rho}.
$$
Subtract the corresponding expression for the limiting functions at their own implicit root. The implicit solutions differ by $o(1)$ in the first derivative norm, the limiting functions are smooth, and the inverse denominators stay bounded. The estimates above divided by $\rho^{h+D_*}$ therefore prove (16), since $d+1>D_*$. The cancellation of $J_Y$ at the initial point avoids any estimate of $Z''$ on the edge.

## 5. Counting through a double root

For any fixed nonzero small graph value $t_0$ take $\rho=|t_0|^{1/a}$. By (13) all its nearby preimages are on a fixed rescaled half-annulus. If the number is unbounded, pass to a sequence with $t_0/\rho^a\to V_*$ of modulus one. Every limiting position $x_*$ satisfies $V_*=s_0 x_*^a$, with the continuous boundary determination of the power. There are only finitely many such positions on this compact half-annulus. We may therefore take three distinct preimages converging to one $x_*$. Write $V_0=t_0/\rho^a$ for their common normalized value. At a simple root of $g$, (12) gives $G_x(x_*,V_*)\ne0$ and first derivative convergence rules this out by the segment estimate. At a double root,
$$
             G_{VV}(x_*,V_*)\ne0,\qquad G_{xx}(x_*,V_*)\ne0,       \tag{18}
$$
by (12), since $a>0$ and $s_0 x_*\ne0$.

For any two of the three preimages $x_0,x_1$, put $l=|x_1-x_0|$ and let $\omega$ refer to their entire segment. It tends to zero by (13). Taylor expansion in $x$ with (16) and the equality of the endpoint values gives
$$
 |\partial_xG_\rho(x_0,V_0)|\le C l+o(1)\omega,\qquad
 \sup_{[x_0,x_1]}|G_\rho(x,V_0)|\le C l^2+o(1)l\omega .            \tag{19}
$$
Here (15) gives complex linearity at $x_0$, so a bound on the differential along one direction controls its norm. We claim $\omega=O(l)$. Otherwise pass to $\omega/l\to\infty$. Put $s=v_\rho(x)-V_0$. By holomorphy in the trial variable, (15), (18)–(19) imply on that segment
$$
  0=O(l^2)+o(1)l\omega+
           s\left(\partial_V G_\rho(x_0,V_0)+O(l)
                  +\left(\tfrac12 G_{VV}(x_*,V_*)+o(1)\right)s\right).
$$
The linear coefficient varies by $O(l)$ by convergence with mixed trial derivatives. Use continuity to choose points where $|s|=\omega$ and $|s|=\omega/2$. After division by $s$ the two equalities require the same linear coefficient to differ by $o(\omega)$ from two numbers whose moduli differ by a fixed positive multiple of $\omega$. This is impossible, proving the claim for each pair.

Choose $x_1,x_2$ at the largest pairwise distance and $x_0$ the remaining preimage. Apply (16) to the two segments starting at $x_0$. The bound just proved and Taylor expansion of the limiting function yield for $j=1,2$
$$
      0=\partial_xG_\rho(x_0,V_0)
           +\tfrac12 G_{xx}(x_*,V_*)(x_j-x_0)+o(|x_j-x_0|).
$$
Indeed the error from integrating (16) is $o(|x_j-x_0|^2)$ before division. Subtracting contradicts the second inequality in (18). This proves finite valence in the finite-supremum case. Only the actual chosen graph needs to be continuous along the segment. No derivative bound on the rescaled graph itself was used.

## 6. Excluding vanishing faster than every power

Suppose $D_*=\infty$. Then $t=O(r^N)$ for every $N$, and $Z$ agrees to arbitrarily high finite order with a regular holomorphic coordinate, which may depend on the order chosen. These estimates on the diameter can also be differentiated to any prescribed **finite accuracy in the first derivative** by starting with a sufficiently high order. Indeed for a $C^{1,\alpha}$ function approximated to order $N$, a difference quotient of step $r^j$ bounds the derivative error by $C(r^{N-j}+r^{j\alpha})$ at distance $r$ from zero. First choose $j>1$ large, then $N$. The constants may depend on the chosen approximant.

We use the remainder equation of [Sections 1–3 of the tangency test](tangency-at-the-wall.md), recording the changed weights since $m$ need not be at least $h_2$. Write $s=\bar z$ along the physical wall. In this section $t$ on the edge is evaluated at the parameter of the corresponding physical point. For any prescribed large integer $N$ there is a holomorphic $P_0$ near zero with $P_0(s)=s+O(s^2)$ and
$$
                        \bar s=P_0(s)+o(|s|^N)
$$
on the conjugate wall, with derivative error $o(|s|^{N-1})$. For this take a sufficiently accurate approximant $P$ for $Z$ and compose it with the local inverse of $\overline{P(\bar\tau)}$. The same estimates hold for $t$ with zero approximant.

Put $J_b f(w)=\int_b^w f$ on the fixed second-coordinate chain, and use
$$
 \begin{aligned}
     Y_i(z,w)&=(e^{-p z J_b}V_i(0,\cdot))(w),\\
     V_i(z,w)&=Y_i(z,w)+A_i(z)+R_i(z,w),\qquad A_i(z)=V_i(z,b),\\
     \partial_zR_i&=-p(J_bR_i+A_i J_b1),\qquad R_i(0,\cdot)=0.
 \end{aligned}                                                     \tag{20}
$$
Here $R_i$ takes values in the supremum norm space of holomorphic functions continuous on a fixed closed disk containing $b,0$ and the path in its interior. Indeed its differential equation with zero initial value uses ordinary primitives on that disk. As in the tangency test, $Y_i$ is entire in $z$, $C^1$ up to the physical edge in $w$, and vanishes to order $m_i$ in $w-b$ with leading coefficient $c_i$ for every small $z$. On the edge we have
$$
 \begin{aligned}
 A_i(\bar s)&=-Y_i(\bar s,b+t)-R_i(\bar s,b+t),\\
 0&=Y_i(\bar s,s)+R_i(\bar s,s)-Y_i(\bar s,b+t)-R_i(\bar s,b+t).
 \end{aligned}                                                     \tag{21}
$$
By the first equation, (20) and integration along the edge, $R_i,A_i$ there vanish faster than every power, with the same property for their first derivatives. For detail, on a segment from zero of length $O(|s|)$ bound $|A_i|$ by $C_N|s|^N+C\|R_i\|$ for arbitrary $N$, then absorb the segment length times $C\sup\|R_i\|$ in (20). Differentiate the first line of (21) using the derivative bound for $t$.

Along this physical edge $V_{i,z}(\bar s,s)=b_i s^{h_i-1}+o(|s|^{h_i-1})$ by (2), as $Z'(0)=1$. Hence the leading expansions (8) of the tangency test hold for $Y_i$ with orders $h_i$ and coefficients $b_i$. That step uses only the edge asymptotics of $Y_i$ and its derivatives, now supplied by (20)–(21). In particular $Y_{i,z}(P_0(s),s)=b_i s^{h_i-1}+o(|s|^{h_i-1})$ on the conjugated fluid side. Also $Y_i(P_0(s),s)$ and its derivative are $o(|s|^N)$ and $o(|s|^{N-1})$ there. On the edge this follows by (21) and the approximation of $\bar s$, using bounded first and second $z$ derivatives and the bounded mixed derivative. In the interior use the one-sided estimate from Section 2 of the tangency test for each function. The same estimate applies to bounded holomorphic functions on a patch reaching a $C^2$ wall, since the patch fits in a sector of angle less than $2\pi$.

Choose a positive integer $d$ large enough that $m(h_1+d)>h_2+d$. Put $\lambda_i=h_i+d$, and use $N>\max\lambda_i+2$ above. Seek holomorphic continuations into the fluid side of $s$ in the form
$$
              z=P_0(s)+s^{1+d}u,\qquad t=s^{\lambda_1}v,\qquad
              R_i=s^{\lambda_i}L_i .
$$
All normalized quantities tend to zero on the edge. Substitute these expressions in the second line of (21), now with $z$ in place of $\bar s$, and divide row $i$ by $s^{\lambda_i}$. At $s=0$ the two equations tend to
$$
        b_i u-\mathbf1_{i=1}c_1v+L_i(0)-L_i(b)=0.                \tag{22}
$$
For the first $Y_i$ term use integration in $z$ of its derivative at $z=P_0(s)+O(s^{1+d})$. For the second use its order at $b$ and the strict inequality in the choice of $d$. These limits hold uniformly on small fixed balls of the unknowns, also for their derivatives in those unknowns. Applying $s\partial_s$ at fixed unknowns gives limit zero. For the last assertion on the physical derivative term one may use $Y_{i,zw}=-pY_i$ and differentiate $Y_{i,z}(z,0)=b_i z^{h_i-1}+O(|z|^{h_i})$ in the analytic variable. The difference of $Y_{i,zz}(z,s)$ and $Y_{i,zz}(z,0)$ is the integral of $-pY_{i,z}$ from 0 to $s$, hence $O(|s|^{h_i})$ for $z=O(s)$.

The Jacobian in $u,v$ in (22) has determinant $c_1 b_2\ne0$. Thus $u,v$ are functions of $s,L$, continuous up to the edge, holomorphic inside and uniformly Lipschitz on smaller state balls, with the same estimates for $s u_s$ by implicit differentiation and Cauchy estimates in the state. Write
$$
  G_i=-p\left(J_bL_i-
          (s^{-\lambda_i}Y_i(z,b+t)+L_i(b+t))J_b1\right),
                   \qquad ML=(\lambda_i L_i)_i .
$$
These functions obey the same bounds. The remaining system is
$$
  sL'=-ML+s z'G,\qquad
  z'=\frac{P_0'(s)+s^d((1+d)u+s u_s-(D_Lu)(ML))}
                      {1-s^{1+d}(D_Lu)G}.
$$
Its denominator stays close to one. Integrate the first equation as
$$
      L_i(s)=s^{-\lambda_i}\int_0^s \xi^{\lambda_i} z'(\xi)G_i(\xi)\,d\xi
$$
with the displayed expression for $z'$ substituted. On a small flattened half-disk this is a contraction in the supremum norm on continuous states holomorphic inside and vanishing at zero. Indeed paths have length $O(|s|)$ within distance $O(|s|)$ of zero, giving Lipschitz constant at most a fixed multiple of the patch radius. The same contraction along the edge identifies the solution there with the actual remainders. This is the argument of [Section 3 of the tangency test](tangency-at-the-wall.md) with the new powers.

Thus both $z$ and $t$ on the edge extend to the opposite side via $s$. Compose with $\overline{Z(\bar\tau)}$ there and glue across the diameter to get a holomorphic extension of the actual graph value $t(\tau)$ through zero. Its infinite order forces it to be identically zero, contrary to Section 1. This excludes $D_*=\infty$.

## 7. All determinations and the remaining obstruction

The theorem is now proved for a fixed determination. As in [Section 4 of the tangency test](tangency-at-the-wall.md), over any compact set of second coordinates the [one-wave bound](one-wave-up-to-rough-walls.md) confines the first coordinates to a bounded set and counts uniformly those at positive clearance. Near a limiting wall pair a finite list of actual determinations suffices for all the joint germs. The reason is that the compact free coordinate provides an isolating circle in that coordinate for each limiting projected shift, and proper projection moves the covered branches to a common interior sample in the wall-side coordinate. Only finitely many normalized germs occur at the samples. One determination for each of those germs carries all joint identities along its local continuation. The cited section gives the finite cover argument, including simultaneous determinations for two waves.

An unbounded count thus requires failure of local uniformity on one fixed determination. At a contact where the vector of remote derivatives over both waves is nonzero, take the single wave with a nonzero entry. The theorem applied to that wave already prevents such failure. Consequently the only remaining possibility for an unbounded count over compact free sets is simultaneous vanishing of the entire remote derivative vector. No restriction to nonparallel incidence has been made.

The [finite algebra checks](check_simple_remote_zero.py) test the leading polynomial, double-root derivatives, characteristic kernel and weights in the final implicit system. The asymptotic bounds and compactness arguments are analytic. The conclusion counts partners on curves. It does not exclude a single additional wall carrying both full patterns, and it does not control simultaneous approach of both coordinates to material walls.

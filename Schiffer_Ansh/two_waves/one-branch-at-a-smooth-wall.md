# One branch at a smooth wall, for two prescribed incident waves

Let $E$ be the connected exterior of a bounded nonempty planar sound-soft obstacle with $C^2$ boundary. Fix $k>0$ and two distinct incident plane wave directions. They may be opposite. Let $V$ be the column obtained by complexifying the real and imaginary parts of both total fields. In independent coordinates $z=x_1+i x_2$, $w=x_1-i x_2$ we have $V_{zw}=-pV$ with $p=k^2/4$.

Suppose the wall is $C^\infty$ on a neighborhood of the point $0$, with horizontal tangent and fluid above. Suppose a joint zero curve approaches $(0,b)$, $b\in E^*=\{\bar z:z\in E\}$. Use one determination, specified as in the [matching-orders proof](matching-orders-at-a-wall.md) by a path in the second coordinate from the physical zero to $b$. No multiplicity or rank condition is imposed at $(0,b)$.

**Theorem.** If the wall is **not real analytic at zero**, there is exactly one joint graph approaching $b$ on this determination, and it has the form
$$
         w=b+t(z),\qquad t(z)=\lambda z^N+O(|z|^{N+1}),
                \qquad N\in\{1,2,\ldots\},\quad\lambda\ne0.       \tag{1}
$$
For every nonzero constant complex row combination $V_i$ define
$$
 \begin{aligned}
   V_i(z,0)&=a_i z^{h_i}+o(|z|^{h_i})
                                     &&\text{on the physical lift},\\
   f_i(v)=V_i(0,b+v)&=c_i v^{m_i}+O(v^{m_i+1})
                                     &&\text{on the chosen lift}.
 \end{aligned}                                                     \tag{2}
$$
Then both
$$
            h_i-Nm_i,\qquad \frac{h_i a_i}{m_i c_i\lambda^{m_i}}
                                                                    \tag{3}
$$
are independent of the row. In particular the gaps between the four increasing physical orders must be $N$ times the corresponding gaps between the four increasing remote orders. If instead **any** arriving graph has noninteger leading power, the wall is analytic at zero and that power is $1/n$ for an integer $n\ge2$. There are then exactly $n$ graphs near this pair.

The new point is the exclusion of a single fractional branch over a smooth nonanalytic wall. Formal series can produce additional branches without proving that they occur for the actual solution. We show that the difference between the actual solution and a convergent series is zero. This last step uses three independent real solutions. The four available for two prescribed waves suffice by [real independence](two-prescribed-eigenspaces.md). For a pair of obstacles with the same patterns, an analytic arc of the second boundary in $E$ exposed to the unbounded common exterior gives the required joint zero germ by Rellich uniqueness. The theorem tests contacts of its continuation.

## 1. The Taylor series at the free point

By [Section 1 of the two-branch proof](two-branches-at-a-multiple-wall-contact.md), which obtains the initial splitting before comparing two graphs, the joint germs here are a finite family of holomorphic graphs with a common leading power $\beta>0$ and distinct nonzero leading coefficients. Select one, $t(z)\sim\lambda z^\beta$. Use powers continued from the right through the upper fluid. The expansions (2) with positive integer orders and nonzero coefficients follow from [Section 2 of the matching-orders proof](matching-orders-at-a-wall.md). For real rows $a_i$ is purely imaginary.

Write $A_i(z)=V_i(z,b)$. Both $A_i$ and $V_i(z,0)$ have ordinary complex Taylor expansions to every finite order from within the fluid, without any initial convergence claim for the infinite series. Here are details. The physical field is smooth up to the smooth Dirichlet patch by local elliptic boundary regularity. The first derivatives of the complexification are continuous up to the patches by the layer estimate in [Section 1 of the finite wall argument](../scratchpad2/finite-wall-free-characteristic.md). For pure $z$ derivatives of order $l\ge1$,
$$
   \partial_z^l V_i(z,w)
     =\partial_z^l V_i(z,\bar z)
          -p\int_{\bar z}^w \partial_z^{l-1}V_i(z,s)\,ds .        \tag{4}
$$
At the physical slice the first term is the ordinary Wirtinger derivative of order $l$ of the physical field. The lower order integral extends continuously by induction, first on the short conjugate patch and then on the fixed lifted path. This proves continuity up to the edge at every order. Integration along paths from zero of length $O(|z|)$ proves the Taylor expansions with uniform remainders. The mixed equation gives expansions to every order in $z$ with coefficients holomorphic on a fixed small $v$ disk at $w=b+v$.

At this remote point the two axis values are $A_i$ and $f_i$, both zero at the origin of their respective variables. Double integration shows
$$
            A_i(z)\sim -c_i\lambda^{m_i} z^{\beta m_i}.             \tag{5}
$$
Indeed use a regular conformal chart $z=Z(\tau)$ from an upper half-disk with $Z(0)=0$, $Z'(0)=1$, smooth at the diameter by local smooth boundary regularity. For instance one can use a positive harmonic function vanishing on the patch and its conjugate, using the nonzero normal derivative. On $|\tau|\le r$, $|v|\le C r^\beta$ containing the graph, the integrated mixed term is bounded by $C' r^{1+\beta}$ times the supremum of the field. The graph identity bounds $A_i$ by $O(r^{\beta m_i})$ plus this error. Absorption first gives the same power bound on the field and then (5). In particular $j_i=\beta m_i$ is an integer for every row.

Write $\beta=P/q$ in lowest terms. With $z=x^q$, $v=x^P u$, the formal Taylor series of $V_i(z,b+v)$ divided by $x^{P m_i}$ has leading polynomial $c_i(u^{m_i}-\lambda^{m_i})$. This follows from (5) and the mixed equation. Its root at $\lambda$ is simple. The formal implicit function theorem gives one series $v=\widehat t(x)$ starting with $\lambda x^P$. The actual $t(z)$ has this expansion to every order, uniformly up to the edge. Indeed each truncation of the root for $u$ solves the scaled equation to the next order, and the divided difference in $u$ stays bounded away from zero by uniform convergence of the derivative near $\lambda$. The latter follows by Cauchy estimates in $u$. The simple root is also continuous to the edge away from zero by the contour formula. Since the actual graph is joint, substitution makes every other formal row zero as well.

If $q=1$, we have (1), and (3) follows at a nonanalytic wall from the matching-orders theorem. Uniqueness of the graph there follows from the [two-branch theorem](two-branches-at-a-multiple-wall-contact.md). For the rest of the proof assume $q>1$.

## 2. Convergence of the formal solution

There are now at least two **formal** joint roots, $\widehat t(x)$ and $\widehat t(\omega x)$ where $\omega=e^{2\pi i/q}$. Put $t=\widehat t(x)$ and invert formally in $t^{1/P}$. Write $\mathcal Z(t)=x^q\sim A t^{q/P}$ with $A\ne0$. The ratio of the second root to the first tends formally to $\zeta=\omega^P\ne1$. We spell out why the argument from [Sections 2–3 of the two-branch proof](two-branches-at-a-multiple-wall-contact.md) applies to these series.

Choose two rows with distinct $m_1<m_2$ by cancelling the leading coefficient of the first, if necessary. For the time being complex combinations are allowed. Substitute $z=\mathcal Z(t)$ into the formal field, and denote its $v$ derivative by $W_i$. With $v$ still independent the equations are
$$
 W_i(t,v)= f_i'(v)-p\int_0^t \mathcal Z'(u)\int_u^v W_i(u,y)\,dy\,du,
 \qquad \int_t^{\widehat t(\omega x)} W_i(t,v)\,dv=0.              \tag{6}
$$
All integrations here are termwise, with powers of $t$ in steps of $1/P$. The first root gives the inner lower endpoint in (6). The integral operator raises total order in $t,v$ by at least $1+q/P$. The second equation, with endpoint $tH$ and divided by $m_i c_i t^{m_i}$, has simple leading root $H=\zeta$. In particular the same formal expansion through the first correction as in (6)–(8) of that proof gives
$$
        L(D_t)\mathcal Z=g+\mathcal N(\mathcal Z),\qquad
        D_t=t\,d/dt,\qquad
        L(s)=\frac{(m_2-m_1)(1-s)(s+m_1+m_2+1)}
                     {(m_1+1)(m_2+1)(s+m_1)(s+m_2)} .            \tag{7}
$$
Here $g=(H_2^0-H_1^0)/(p\zeta(\zeta-1)t)$ is analytic, where $f_i(tH_i^0)=f_i(t)$ and $H_i^0(0)=\zeta$. The remainder has order at least $q/P+1$. Indeed only one integration on the leading monomial and linearization at $H=\zeta$ enter $L$. Every higher term of $f_i$, replacement of the limiting root by $H_i^0$, or further integration costs at least one extra power. The same calculation for differences shows that a change of order $s>0$ in $\mathcal Z$ first changes $\mathcal N$ at order at least $s+1$.

Since $q>1$ and $P,q$ are coprime, $L(q/P)\ne0$. The leading term of $g$ has order $q/P$, an integer, so $P=1$. Put $n=q$, $\beta=1/n$. Now $g=O(t^2)$ and $\mathcal Z$ is an ordinary series with no linear term. The disk contraction (9) in Section 3 of the two-branch proof gives a holomorphic solution to (7) with zero linear term. Its Taylor series equals $\mathcal Z$ because $L(s)\ne0$ at every integer $s\ge2$ and the remainder gains a power in differences. This use of the disk contraction needs no actual second graph.

Equation (6) with this holomorphic $\mathcal Z$ gives a holomorphic solution in $t,v$ by iteration, for every row. Integrating from $t$ to $v$ recovers the substituted formal field, by uniqueness at each order. After analytic inversion of an $n$-th root of $\mathcal Z$, we have a convergent series in $x=z^{1/n},v$. Its formal expansion contains only powers of $x^n$ in the first variable by construction. Thus the original formal field converges in $z,v$. Denote this analytic solution by $V_i^r(z,b+v)$, its value at $v=0$ by $A_i^r(z)$ and its chosen convergent root by $T(z)=\widehat t(z^{1/n})$. In particular
$$
       A_i-A_i^r\quad\text{and}\quad t-T
                    \quad\text{are flat at zero}.                 \tag{8}
$$
Flat means bounded by $C_l |z|^l$ for every positive integer $l$ on the closed fluid patch. The next steps prove actual equality.

## 3. Two expressions for the flat error

Use real rows from now on. Write $I$ for integration in $z$ from zero, and set
$$
       B_i=A_i-A_i^r,\qquad
       P_i(z,w)=\sum_{l\ge0}\frac{(-p(w-b))^l}{l!} I^l B_i(z).
                                                                    \tag{9}
$$
Then $P_i=V_i-V_i^r$ on the remote patch, since both have zero data on $z=0$, value $B_i$ at $w=b$ and satisfy the mixed equation. The series extends $P_i$ to the full second coordinate plane. Return along the path from $b$ to the physical lift. The function $V_i(z,0)-P_i(z,0)$ is analytic through zero. Indeed $V_i-P_i$ has the analytic initial value $A_i^r$ at $w=b$ and continuous data $V_i(0,w)$ along the path. Double integration as in (11) of the two-branch proof gives a convergent series in $z$ by boundedness of integration along the path.

Consequently
$$
             V_i^0(z,w)=V_i(z,w)-P_i(z,w)-\overline{P_i(\bar w,\bar z)}
                                                                    \tag{10}
$$
on the physical patch extends analytically through $(0,0)$. Its two axis values are analytic by the preceding argument, $P_i(0,w)=0$ and real symmetry. The mixed equation with these data gives the extension by iteration. Its physical slice is real, with the same leading harmonic term $2\Re(a_i z^{h_i})$ as the actual field. Its trace on the actual wall is flat by (8)–(10).

For each real nonzero row there is a unique analytic zero arc of $V_i^0$ tangent to the horizontal line. Indeed set $z=X(1+i v)$ on the physical slice and divide by $X^{h_i}$. The simple root $v=0$ at $X=0$ follows from $a_i$ being purely imaginary and nonzero. Flatness of the trace puts the actual wall at flat distance from this analytic arc by the same simple root estimate. The arcs for every row therefore coincide by analyticity. Write the common arc as $X+i\phi_0(X)$, the actual wall as $X+i(\phi_0(X)+\rho)$, and set
$$
       Q_i(X+i\phi_0(X))=-\tfrac12
             \partial_{x_2} V_i^0\big|_{\text{physical slice at }X+i\phi_0(X)} .
$$
Take the holomorphic extension of this function of the arc coordinate to $z$ near zero. It has leading term $d_i z^{h_i-1}$ with $d_i=-i h_i a_i\ne0$ real. Define
$$
   F_i=B_i/Q_i,\qquad \Delta=(t-T)/T',\qquad
   K_i(z)=V_{i,z}^r(z,b+T(z))/Q_i(z).                              \tag{11}
$$
The first two functions are holomorphic on the fluid side and flat up to its edge.

The important term in $K_i$ is the first fractional one. Put $C_i=c_i\lambda^{m_i}$, $e_i=j_i-h_i$, $k_i=-j_i C_i/d_i$. There is a complex constant $D_i$ such that
$$
 K_i(z)=k_i z^{e_i}
       \left(1+D_i z-\frac{p n\lambda}{m_i+1} z^{1+\beta}
                                    +O(|z|^{1+2\beta})\right).     \tag{12}
$$
Indeed
$$
 V_{i,z}^r(z,b+T)=(A_i^r)'(z)-p\int_0^T V_i^r(z,b+v)\,dv .
$$
At $v=T s$, $0\le s\le1$, the integrand is $C_i z^{j_i}(s^{m_i}-1)+O(|z|^{j_i+\beta})$ by (5) and the mixed equation. This gives (12) since $m_i=n j_i$ and $1+2\beta\le2$.

## 4. Estimates on the real diameter

Parametrize the actual wall by $z=Z(x)$, $x$ real, using the chart of Section 1. In what follows functions of $z$ in edge formulas are evaluated at $Z(x)$, and $\rho=\rho(x)$ is the vertical difference in Section 3. We have $Z(x)=x+O(x^2)$, $Z'(x)=1+O(|x|)$. On $-R<x<R$ use the weighted norms and operators
$$
   \|f\|_s=\left(\int_{-R}^R |x|^{-2s}|f(x)|^2 dx\right)^{1/2},
   \qquad \mathcal T_h f(x)=\int_0^1 u^{h-1} f(ux)\,du .
$$
All functions in these norms are flat. For large real $s$, scaling the interval in the norm gives
$$
 \|\mathcal T_h f\|_s\le (s+h-1/2)^{-1}\|f\|_s,\qquad
       \||x|^a f\|_s=\|f\|_{s-a}.                               \tag{13}
$$
Only finitely many fixed shifts of $s$ are used. Constants below are uniform for small $R$ and large $s$, for each fixed finite choice of rows.

The two estimates needed from (9)–(11) are
$$
 \begin{aligned}
 \|F_i-K_i\Delta\|_s
   &\le C s^{-1}\|F_i\|_{s-1-\beta}+C\|K_i\Delta\|_{s-2},\\
 \left\|\rho-\Re\left(F_i+p b x\,\mathcal T_{h_i}F_i\right)\right\|_s
   &\le C\big(\|F_i\|_{s-2}+\|\rho\|_{s-2}\big).                 \tag{14}
 \end{aligned}
$$

For the first inequality, evaluate $V_i^r+P_i=0$ at $w=b+t$. The linear term of $V_i^r$ about $b+T$ is $-V_{i,z}^r(z,b+T)\Delta$ by differentiating the reference root. The quadratic error divided by $Q_i$ is bounded by $C |x|^2 |K_i\Delta|$, since $t-T$ is flat and the factors in (11)–(12) have finite leading powers. For the integral terms in $P_i$, integration on the wall gives
$$
  \left|\frac{I^l B_i(z)}{Q_i(z)}\right|
       \le \frac{C^l |x|^l}{(l-1)!}\,\mathcal T_{h_i}|F_i|(x)
                                                    \qquad(l\ge1).
                                                                    \tag{15}
$$
Indeed use the kernel $(z-Z(ux))^{l-1}/(l-1)!$, the bound $|Q_i(Z(ux))/Q_i(Z(x))|\le C u^{h_i-1}$, and bounded $Z'$. At $w=b+t$ each term also has a factor $O(|x|^{l\beta})$ with a geometric constant. Apply (13) after summation.

For the second inequality, (10) on the wall gives $0=V_i^0+2\Re P_i$. Taylor expansion in the vertical displacement gives $V_i^0=-2 Q_i(X+i\phi_0(X))\rho+O(\rho^2)$. Divide by the real value $2Q_i(X+i\phi_0(X))$. Its ratio to $2Q_i(z)$ differs from one by a flat function, and $\rho$ is flat, so these errors are bounded by the right side of (14), using (15). In (9) only the first two terms are needed. At $w=\bar z$, $-p(w-b)=pb+O(|x|)$ and
$$
       \frac{I B_i(z)}{Q_i(z)}
                =x\mathcal T_{h_i}F_i+O\left(|x|^2
                                  \mathcal T_{h_i}|F_i|\right)
$$
by the first order expansions of $Q_i$ and $Z'$. This proves (14).

By absorption, (14) implies $\|F_i\|_s+\|\rho\|_s\le C\|K_i\Delta\|_s$. Substituting the first equation into the second with (12) gives
$$
 \begin{aligned}
 G_i&=k_i z^{e_i}\Delta,\\
 \rho&=\Re\left(\left(1+D_i z-\frac{p n\lambda}{m_i+1}
                   z^{1+\beta}\right)G_i
                   +p b x\mathcal T_{h_i} G_i\right)+E_i,\\
            \|E_i\|_s&\le C(R^\beta+s^{-1})\|G_i\|_{s-1-\beta}.
 \end{aligned}                                                     \tag{16}
$$
For clarity, $F_i-K_i\Delta$ costs $C s^{-1}\|G_i\|_{s-1-\beta}+C\|G_i\|_{s-2}$. In the integral term $F_i-G_i$ already gains one power, so the factor $x$ makes the total cost $O(\|G_i\|_{s-2})$. The remainder in (12) costs $C\|G_i\|_{s-1-2\beta}$. These imply the last line of (16).

## 5. How three rows remove the integral term

We will repeatedly use the following consequence of the [weighted identity in Section 5 of the compact-set proof](finite-partners-over-compact-sets.md). If $H$ is holomorphic on the upper half-disk, continuous up to the edge and flat there at zero, then
$$
           \|\Re H\|_s\le\tfrac12\|H\|_s
               \quad\text{for every sufficiently large integer }s
             \quad\Longrightarrow\quad H=0.                     \tag{17}
$$
Indeed integrate $(H(\tau)/\tau^s)^2$ around the half-disk of radius $R$, using a slightly larger domain for the semicircle. On the diameter the weight before squaring is real. Taking real parts yields
$$
     \|H\|_s^2\le 2\|\Re H\|_s^2+
                   \pi R^{1-2s}\sup_{|\tau|=R,\,\Im\tau\ge0}|H|^2 .
$$
On every shorter diameter the unweighted integral of $|H|^2$ then vanishes by sending $s$ to infinity. Reflection gives (17). In applying this observation we compose holomorphic functions of $z$ with $Z(\tau)$, including the fixed branch of $z^\beta$.

Suppose $\Delta$ is not identically zero. For any pair of real rows we must have $e_i=e_j$ and $k_i=k_j$. Otherwise $H=G_i-G_j$ has modulus comparable to $|G_i|+|G_j|$ on the small diameter. Subtracting (16) gives $\|\Re H\|_s\le C R\|H\|_s$, contradicting (17) for small $R$. Thus write $G_i=G$ and $e_i=e$ on all real rows. Choose three real rows with distinct increasing $h_1,h_2,h_3$ by cancelling the successive purely imaginary coefficients $a_i$. Each nonzero combination has finite order by (2). Now $m_i=n(h_i+e)$ are distinct as well.

The coefficients $D_i$ in (16) must agree on these rows. Otherwise, after subtracting two rows, use $H=(D_i-D_j)zG$ in (17). The fractional term is bounded in norm by $C R^\beta\|H\|_s$, and the integral terms by $C s^{-1}\|H\|_s$ by (13) with the shifted weight. The errors satisfy the same combined bound. Again first choose $R$ small and then $s$ large.

We can therefore subtract row 1 from row $i=2,3$ in (16) and divide by the real number $x(h_1-h_i)$ off zero. Define
$$
  W=\Re(\lambda z^\beta G),\qquad Y=\Re(p b G),\qquad
  l_i=\frac{-p n}{h_1-h_i}
           \left(\frac{1}{m_i+1}-\frac{1}{m_1+1}\right)
       =\frac{-p n^2}{(m_i+1)(m_1+1)} .
$$
In particular $l_2\ne l_3$. Since $z/x=1+O(|x|)$ and
$\mathcal T_{h_i}-\mathcal T_{h_1}=(h_1-h_i)\mathcal T_{h_i}\mathcal T_{h_1}$ by Fubini, the equations are
$$
   l_i W+\mathcal T_{h_i}\mathcal T_{h_1}Y=R_i,\qquad
   \|R_i\|_s\le C(R^\beta+s^{-1})\|z^\beta G\|_s.                 \tag{18}
$$
Here the bound on the errors divided by $x$ uses (16) at $s+1$.

The norm of $Y$ need not be controlled by that of $z^\beta G$. Instead apply $1+(h_2-h_3)\mathcal T_{h_3}$ to the equation for row 2. Its product with $\mathcal T_{h_2}$ is exactly $\mathcal T_{h_3}$ by the same identity. Subtract the equation for row 3 to cancel $Y$ completely. By (13),
$$
       |l_2-l_3|\|W\|_s
             \le C s^{-1}\|W\|_s+C(R^\beta+s^{-1})\|z^\beta G\|_s .
$$
For small fixed $R$ and all large integer $s$, (17) applies to $H=\lambda z^\beta G$. This contradicts $\Delta\ne0$.

We have proved $\Delta=0$. By (14) and absorption $F_i=0$ and $\rho=0$ on a diameter. The wall agrees with the analytic reference arc, and the actual remote field agrees with $V_i^r$ by (9) and boundary uniqueness. All $n$ rotations of the root parameter now give actual distinct graphs. There are at most $n$, since their distinct leading coefficients divided by $\lambda$ are $n$-th roots of unity by the three-graph assertion of the two-branch theorem whenever there are at least three. For $n=2$ the same assertion excludes a third. This completes the proof.

**What worked and what remains.** The formal branches gave convergence, but convergence alone did not remove the flat error. The integral in (16) is of lower order than the fractional correction, and bounding it by its absolute value at that step would lose the proof. The third real row cancels it in (18). The [exact checks](check_smooth_wall_branch.py) test the algebra of this comparison. Smooth nonanalytic contacts with integral leading power satisfying (3), contacts on analytic walls and continuations reaching two walls at once are still possible under the test. The argument does not settle the two-wave uniqueness question.

# Two prescribed waves and accumulation on general planar $C^2$ walls

Let $\mathcal K$ be a compact family of nonempty bounded planar $C^2$ sound-soft obstacles with connected exteriors, in the topology of regular $C^2$ boundary parametrizations. Fix $0<k_-\le k_+<\infty$. For a true obstacle $D$ let $\Sigma$ be the set of its nonanalytic wall points. A prime on a wall set denotes its set of accumulation points relative to the wall.

**Theorem.** There exists $\ell>0$ depending only on the family and frequency band with the following property. Suppose $D\in\mathcal K$, $k_-\le k\le k_+$ and $d_1,d_2\in S^1$ are any two distinct prescribed directions. If a different bounded $C^2$ sound-soft obstacle $D'$ with connected exterior satisfies
$$
      u_D^\infty(\hat x,d_i,k)=u_{D'}^\infty(\hat x,d_i,k)
                         \qquad(\hat x\in S^1,\ i=1,2),                  \tag{1}
$$
some open arc $I$ of $\partial D$ of length at least $\ell$ satisfies
$$
                            I\cap\Sigma''=\varnothing.                  \tag{2}
$$
Equivalently, each compact subarc of $I$ contains only finitely many accumulation points of nonanalytic points. Thus if every length-$\ell$ arc meets $\Sigma''$, the two waves identify the obstacle. Opposite directions and arbitrarily close distinct directions are allowed. No bound on the size or number of components of $D'$ is required.

The [one-wave argument](successive-accumulations-on-c2-walls.md) gave an arc missing $\Sigma'''$. With two waves we use a third real solution to remove one more accumulation. We need no boundary smoothness above $C^2$ on either obstacle. The [earlier smooth two-wave result](distributed-nonanalytic-points.md) remains stronger for $C^\infty$ walls, where it gives an arc missing $\Sigma'$.

## 1. Reduction to three rows at one point

We use the [countability proof](countable-nonanalytic-points.md) and [one-wave accumulation proof](successive-accumulations-on-c2-walls.md), abbreviated below as the countability and sequence proofs. Use coordinates $z=x_1+i x_2,w=x_1-i x_2$, the true exterior $E$ and $E^*=\{\bar z:z\in E\}$. Continue the four real quadratures of the two fields together as a column $V$ with $V_{zw}=-p V$, $p=k^2/4$. On a wall interval suppose we have a common graph $w=B_a(z)$ from the fluid with second coordinate free in $E^*$, on a fixed determination. The physical pair on the interval is $(z,s)$, $s=\bar z$. Assume regularity there for the first wave as in (2) of the countability proof. Thus for its two rows $q^a=V_z(z,s)$ and $R^a=V_w(z,B_a)$ are nonzero columns, $B_a'\ne0$ and $\det(R^a,(R^a)')\ne0$. The prime in this last condition denotes complex differentiation from the fluid side.

**Local claim.** Such an interval contains no point of $\Sigma'$.

Suppose instead that distinct nonanalytic points tend to a point on the interval, necessarily also nonanalytic. Translate and rotate to put the limit at zero, with tangent horizontal and fluid above. Set $b=B_a(0)$, $\lambda=B_a'(0)$, both nonzero. Write $z=x+i y(x)$ on the actual edge. Use a conformal chart $Z$ of the upper half-disk into the fluid with $Z(0)=0,Z'(0)=1$. Take a subsequence along one side, reversing the edge parameter in integrals if needed. Denote the parameters by
$$
        t_j=\sigma r_j,\quad \sigma=\pm1,\quad r_j\downarrow0,\qquad
        z_j=Z(t_j),\qquad x_j=\Re z_j .
$$
At all these points and their limit,
$$
            -B_a' R^a=U_a q^a                                           \tag{3}
$$
for the **full** column by [matching orders](matching-orders-at-a-wall.md). The one-wave sequence proof, Section 1 and the proved second alternative, gives $U_a(0)=1$.

Choose two real rows from the first wave of physical orders one and two. Choose a third real row from the four of order $h\ge3$ by cancelling the first two leading physical coefficients successively. These coefficients at each step are purely imaginary on real rows. Independence for all four real solutions, even at opposite incidences, is proved in [the eigenspace argument](two-prescribed-eigenspaces.md). The finite-order and matching-orders results give
$$
 \begin{aligned}
     h_1=1,\quad h_2=2,\quad h_3=h,\qquad
     q_i^a(z)&\sim d_i z^{h_i-1},\qquad d_i\in i\mathbb R\setminus\{0\},\\
     V_i(0,b+v)&\sim e_i v^{h_i},\qquad
                       -h_i e_i\lambda^{h_i}=d_i .                     \tag{4}
 \end{aligned}
$$
For the last identity the common leading ratio is fixed by row one and $U_a(0)=1$. Unless otherwise indicated we use just these three rows from now on. The first two rows give compactness of rescaled errors. The third rules out a particular limit of those errors.

## 2. Analytic trial graphs and rescaling

Use any holomorphic germ $B$ with $B(0)=b$, $B'(0)=\lambda$. We will choose successive coefficients. As in Section 2 of the countability proof, $Y$ is the comparison field vanishing on $B$ with first-axis data $V(0,w)$ on the fixed path from $0$ to $b$. The physical analytic field $P$ has axes $Y(z,0)$ and its reflected conjugate. Put
$$
 \begin{aligned}
     \Delta&=B_a-B,\qquad H_i(z)=V_i(z,B(z)),\qquad F=H_1,\qquad
     g(t)=F(Z(t)),\\
     R_i(z)&=Y_{i,w}(z,B(z)),\qquad c_i(z)=R_i(z)/R_1(z),\\
     E(r)&=\left(\frac1{2r}\int_{-r}^r|g(t)|^2\,dt\right)^{1/2}.
 \end{aligned}                                                         \tag{5}
$$
The notation $E(r)$ for a scalar norm is distinct from the exterior $E$. The exact transfer is
$$
       W_i(z,w)=H_i(z)+\int_0^z K(z,w,u)H_i(u)\,du,\qquad
                        K(z,w,z)=p(B(z)-w).                            \tag{6}
$$
At the remote pair $V=Y+W$. At the physical pair $V=P+W+W^*$ where $W^*(z,w)=\overline{W(\bar w,\bar z)}$. Use the kernel on the fixed path as in [the convergence proof](convergence-when-all-derivative-ratios-agree.md), equations (6)–(7) there. In particular
$$
           K_w(0,w,0)=-p,\qquad K_z(0,w,0)=p\lambda+p^2(w-b)^2/2.        \tag{7}
$$

Write $z_0=x+i\phi(x)$ for the analytic wall of $P_1$, $S(z_0)=\bar z_0$, $\rho=y-\phi$. The first physical trace and simple remote derivative give
$$
 |\Delta|\le C|F|,\qquad |H_i|\le C|F|,\qquad
           |\rho(x)|\le C\left(|F(z(x))|+\int_{[0,x]}|F(z(v))|\,|dv|\right).
                                                                        \tag{8}
$$
Indeed at zero the first derivatives agree with those of the true field by the choice of slope. For $i=2,3$ set
$$
 \begin{aligned}
   T_i(x)&=P_i(z_0,\bar z_0),\qquad
   D_i(z)=Y_{i,z}(z,B(z))-P_{i,z}(z,S(z)),\\
   M_i(z)&=D_i(z)-c_i(z)D_1(z),\qquad
   a_i(x)=P_{i,y}(x,\phi(x))/P_{1,y}(x,\phi(x)).
 \end{aligned}
$$
Define $D_1$ by the same derivative difference. We have $D_1(0)=0$ by (3). As in (5) of the sequence proof,
$$
                   (c_i(z_0)-a_i)P_{1,z}(z_0,\bar z_0)
                                      =M_i(z_0)+T_i'(x)/2 .           \tag{9}
$$
For $T_i'$ use the real variable $x$.

The errors $\Delta,H_i,\rho$ have zero first derivatives in $x$ at zero and second derivatives with vanishing mean oscillation in root mean square by Section 1 of the [mean square proof](twice-continuously-differentiable-walls.md). Thus on the edge interval $|t|\le r$ they are $O(r^2(1+|\log r|))$ in supremum, by (6) of the sequence proof. We choose the quadratic coefficient of $B$ once so that
$$
                           \rho=o(x^2).                               \tag{10}
$$
Indeed changing $B$ by $\delta z^2$ changes $Y_1(z,0)$ by $-R_1(0)\delta z^2+O(z^3)$ by the transfer formula for the two analytic trials. It changes the physical trace to second order by $-2\Re(R_1(0)\delta)x^2$. The first vertical derivative is nonzero. Thus a choice of one real component matches the curvature and (10) follows by $C^2$ regularity. The first trace and (6) now give $\Re F=o(r^2)$ uniformly on $|t|\le r$.

### The induction hypothesis

For an integer $n\ge1$ suppose along the chosen sequence
$$
                      E(r_j)+|F(z_j)|=o(r_j^n).                       \tag{11}
$$
This holds for $n=1$. We prove
$$
                 E(r_j)+|F(z_j)|=O(r_j^{n+1})                        \tag{12}
$$
and improve (11) by adjusting the coefficient of degree $n+1$ and passing to a subsequence. First we record the analytic orders
$$
                   M_2=O(z^{n+2}),\qquad T_2=O(x^{n+3}).              \tag{13}
$$
At $z_j$ compare $D^a=V_z(z,B_a)-q^a$ with $D$ as in (14) of the countability proof. The two $H_i'$ terms cancel. In row two minus $c_2$ times row one the endpoint terms are $O(|F(z_j)|^2)$ up to the integrals, since $H_2-c_2 F$ is quadratic in $\Delta$ and the integral errors by (6). The integrals cost $O(r_j E(r_j))$. Shifting the second arguments costs $O((|F(z_j)|+r_j E(r_j))^2+|T_2(x_j)|(|F(z_j)|+r_j E(r_j)))$ by the mixed equation. Here $T_2=O(x^2)$ already. Also $D_1^a=O(r_j)$ and $R_2^a/R_1^a-c_2=O(|F(z_j)|+r_j E(r_j))$. Using (3) gives $M_2(z_j)=o(r_j^{n+1})$, proving its order.

For the estimate on $T_2$ in (13) use the subtracted trace (16) of the mean square proof. With $[\,\cdot\,]_r$ denoting root mean square in $x$ on the interval corresponding to $|t|<r$ and $A_0=|\Delta|+\sum_i|H_i|+|\rho|$, it gives
$$
          [T_2]_r\le C(r^2+\sup|M_2|+\sup|T_2'|+\sup A_0)E(r) .          \tag{14}
$$
This uses (9) and the endpoint zero of the integral kernel. For $n=1$ the logarithmic supremum bound first excludes orders two and three by substitution in (14). For $n\ge2$, (11) and the mean oscillation estimate (11) of the countability proof give $\sup A_0=o(r_j^2)$ on the selected intervals. Indeed the quadratic coefficient on each such interval is controlled by the mean square and the oscillation. Applying (14) there gives the stated order since the $T_2'$ contribution can be absorbed for any finite proposed leading order.

### Limits at the selected points

Let
$$
      b_0(r)=\left(E(r)^2+r^{2n+2}/(2n+3)\right)^{1/2}.
$$
It is the root mean square of the vector $(g(t),t^{n+1})$. By Section 3 of the sequence proof the normalized vectors have subsequential limits on all bounded real intervals which are single vector monomials. We justify exactly which bounds are used. Both residuals (13) satisfy its power estimates with $b_0(r)$ since $r^{n+1}\le C_n b_0(r)$. All explicit occurrences of their orders in that compactness argument are upper bounds on derivatives of orders $0,1,2$ of $M_2,T_2'$ and on $T_2''$. Equation (9) and (13) give those bounds. In particular on any sequence with $b_0(r)/r^2\to0$ and the growth hypothesis (13) there, $[\Re(aF)+T_2''/2]_{Kr}=o(b_0(r))$ for fixed $K\ge1$, with $a=-p b c_2'(0)\ne0$. The possible monomial from $T_2''$ is of degree at least $n+1$ and can be subtracted in degree $n+1$ as there. For $b_0(r)/r^2$ bounded below use the mean oscillation estimate directly. Choose any noninteger $N>\max(2,n+1)$. The ratio $b_0(r)/r^N$ is unbounded. Thus the grid estimate and coefficient restriction of that proof give
$$
  b_0(s)\le C(s/r)^N b_0(r)\quad (0<r\le s\le r_0),\qquad
                          b_0(r)\ge c_* r^N.                          \tag{15}
$$
After passing to a subsequence,
$$
                    g(r_j v)/b_0(r_j)\longrightarrow C_0 v^k           \tag{16}
$$
in $L^2$ on every bounded interval, possibly with $C_0=0$.

We need this convergence **at $v=\sigma$**. Unlike (7) of the sequence proof, the size of $F(z_j)$ is not known relative to $b_0(r_j)$. Use the shifted trial
$$
           B_j(z)=B(z)+\Delta(z_j),\qquad
           g_j(t)=V_1(Z(t),B_j(Z(t))),\qquad
           u_j=b_0(r_j)+|F(z_j)|.
$$
Construct the reference fields at the new center with that trial. Then $g_j(t_j)=0$ and on fixed bounded rescaled intervals
$$
                 g_j(t_j+r_j v)=g(t_j+r_j v)-g(t_j)+o(u_j)             \tag{17}
$$
uniformly for the difference, by Taylor expansion in the free coordinate and $R_1(0)\ne0$. On the common upper patch $|g_j-g|\le C u_j$.

In the $x$ variable the new residuals $T_{2,j},M_{2,j}(z_{0,j}(x))$ differ from the original ones by $O(u_j)$ on a common smaller complex disk, hence also in each fixed derivative on smaller disks. Here are details. Use the analytic state evolution (3) of the sequence proof for the first two rows, prescribing $\beta=B'(z)$ for both references instead of solving its equation (4). The resulting graph has fixed difference from $B$ since $\dot B_j=B'(z)\dot z$. The field realization there still holds since it uses only (3) and the first physical trace. The initial state difference at $x_j$ is $O(u_j)$ by (8), (13), and the profile and moment comparison following (15) of the countability proof. Specifically (6) on the fixed path costs $C(|F(z_j)|+r_j E(r_j))$. The reflected term on the short physical path has integral at most $C r_j E(r_j)$. The analytic shifts cost $C|\rho(x_j)|$, and the trace state costs $O(r_j^{n+3})$. This proves the assertion by the Lipschitz bound for the analytic flow. At the new center $M_{2,j}=T_{2,j}=T_{2,j}'=0$ by (3), (9) and the reality of the remote derivative ratio. In particular on intervals of radius $O(r_j)$ about that center we have
$$
   |T_{2,j}'''|\le C u_j/r_j,\qquad
         |(M_{2,j})'|\le C u_j,\qquad |(M_{2,j})''|\le C u_j/r_j,        \tag{18}
$$
where $M_{2,j}$ is composed with its reference wall. These follow from (13) and the derivative comparison just proved.

If (16) failed at $\sigma$, take a subsequence on which $b_0(r_j)/u_j$ and $F(z_j)/u_j$ have limits such that $g_j(t_j+r_j v)/u_j$ tends in $L^2$ to a polynomial nonzero at $v=0$. This is possible by (17), including the case $|F(z_j)|/b_0(r_j)\to\infty$. Apply the smaller scale argument in Section 4 of the sequence proof with $u_j$ in place of $b(R_j)$ there. To check its hypotheses, $E_j(s)$, the root mean square for $g_j$ at $t_j$, satisfies $E_j(s)\le C(s/r_j)^N u_j$ for $r_j\le s\le r_0/2$ by (15), interval inclusion and the uniform bound on $g_j-g$. Also $u_j\ge c_* r_j^N$. The derivative assumptions (20) of that proof are (18) here, and its mean oscillation estimates hold uniformly for the shifted trials. The nonzero endpoint coefficient of the twice differentiated integral persists by $B_j'=B'$ and convergence at the centers. At a maximum of $E_j(s)/s^{1/2}$ on $0<s\le r_j$, that proof therefore gives a nonzero polynomial whose root mean square on every $(-v,v)$ is at most $\sqrt v$, which is impossible. This proves
$$
                       F(z_j)/b_0(r_j)\longrightarrow C_0\sigma^k.     \tag{19}
$$

## 3. The third row excludes unbounded normalized errors

Suppose (12) fails. Equations (16), (19) allow us to take a subsequence with
$$
              r^{n+1}=o(e),\qquad e=E(r)=o(r^n),\qquad r=r_j .
$$
In fact if $E(r)/r^{n+1}$ stayed bounded, (19) would bound the endpoint value as well. Now $b_0(r)/e\to1$, $C_0\ne0$. We suppress the selected index and denote the endpoint by $\zeta=z_j=\sigma r+o(r)$, with $\zeta/r\to\sigma$. All norms and estimates in this section are on the selected intervals.

First,
$$
                              \Re(b C_0)=0 .                          \tag{20}
$$
If $e/r^2\to0$, use the differentiated equation following (14) above and $T_2''=O(r^{n+1})$. The coefficient $c_2'(0)=d_2/d_1$ is real and nonzero by (4). Otherwise take $e/r^2$ bounded below. This can occur only at $n=1$. The mean oscillation estimate gives $\sup A_0=O(e)$, and by (10) and the first trace, $\rho,\Re F=o(r^2)$ uniformly. To check the undifferentiated equation in this case, the only potentially large quadratic term in $H_2-c_2 F$ is
$$
                -\frac{Y_{2,ww}(0,b)}{2R_1(0)^2}F^2
                             =\frac{c_2'(0)}{2d_1}F^2 .
$$
Its coefficient is purely imaginary. The real part is $o(r^2 e)$ because $\Re F=o(r^2)$. The other errors here cost $O(r e^2+e^3)=o(r^2 e)$ by (6) and the logarithmic bound on $e/r^2$. Indeed the coefficients change by $O(r)$, the linear integral correction to a free derivative is $O(r e)$, and $\Delta=-F/R_1(0)+O(r e+e^2)$. The integral of the quadratic term also costs $O(r e^2)$. In the subtracted trace, the other local terms are controlled by (9)–(10), (13), and $T_2=O(r^4)=o(r^2 e)$. After dividing by $r^2 e$ only the real part of the integral with leading kernel $p b c_2'(0)(v-x)$ remains in physical coordinates. Its limit is a nonzero real multiple of $\Re(b C_0)$ times the monomial of degree $k+2$, using (16) and $Z'(0)=1$. This proves (20).

We give details of the higher row estimates. Uniformly on the edge for the first coordinate of size $O(r)$, and in the remote disk $|w-b|\le C r$, both the actual and trial fields in row $i$ are $O(r^{h_i})$. This follows by integrating the mixed equation from the axis and from the respective zero graph as in Section 6 of the countability proof, since both graphs move by $O(r)$. Use a larger disk for Cauchy estimates of any fixed number of free derivatives. Thus
$$
 \begin{aligned}
       R_i(z)&=h_i e_i\lambda^{h_i-1} z^{h_i-1}+O(z^{h_i}),\\
       c_i(z)&=(d_i/d_1)z^{h_i-1}+O(z^{h_i})\quad(i=2,3),\\
       |H_i(z)|&\le C r^{h_i-1}|F(z)| .                               \tag{21}
 \end{aligned}
$$
The first line follows also by integrating $Y_{i,zw}=-pY_i$ to the graph. On the physical side $P_i$ has order $h_i$ with the physical leading harmonic polynomial, so $P_i(z,S(z))=O(z^{h_i+1})$. Indeed by (6), (21), and the $O(r^2(1+|\log r|))$ bound for $F$, the physical axis $Y_i(z,0)$ differs from the true one by $o(r^{h_i})$. The physical axis leading term is given in [Section 2 of matching orders](matching-orders-at-a-wall.md). Use the reflected axis for the other term. The leading polynomial vanishes on the horizontal tangent.

We need also
$$
 |F(\zeta)|=O(e),\qquad |\rho(x_j)|+|\Delta(\zeta)|=O(e),\qquad
                   \int_{[0,\zeta]} |F(u)|\,|du|\le C r e .           \tag{22}
$$
These follow from (8), (19) and Cauchy–Schwarz on the wall. Intermediate integration paths in the first coordinate below are along that wall.

### Removing a possible linear term

If $D_1'(0)\ne0$ take the functional $L_2=(-c_2(\zeta),1,0)$ on the three rows. From (3),
$$
           L_2 D^a=\frac{D_1^a}{R_1^a} L_2 R^a
                         \quad\text{at }\zeta.                        \tag{23}
$$
Here and below $D^a=V_z(z,B_a)-q^a$. At the endpoint
$$
 \begin{aligned}
     D_1^a&=D_1(\zeta)+O(e),\\
     L_2 R^a&=Y_{2,ww}(0,b)\Delta(\zeta)+o(e),\\
     L_2(D^a-D)&=O(r^2 e+e^2).
 \end{aligned}                                                         \tag{24}
$$
For the second line, the free derivative of (6) costs $O(r e)$ and $c_2(\zeta)=O(r)$. For the last line the endpoint term involves $L_2 H(\zeta)=O(e^2)$ by Taylor expansion and (6). Integrals of $L_2 H$ and $L_2\bar H$ cost $O(r^2 e)$ by (21). The remote shift in $Y_z$ starts quadratically in $\Delta$ since $Y$ is zero there. The physical shift costs $O(r^3 e+e^2)$ by the physical order estimate and $V_{zw}=-pV$ for the corresponding fields. This proves (24). Since $L_2 D=M_2(\zeta)=O(r^{n+2})=o(r e)$, (23) is impossible. Indeed $\Delta(\zeta)/e$ tends to $-C_0\sigma^k/R_1(0)\ne0$ and $Y_{2,ww}(0,b)\ne0$. We may therefore assume $D_1=O(z^2)$.

### A second cancellation

Use the functional
$$
    L_3=(-c_3+\eta c_2,-\eta,1),\qquad
                    \eta=c_3'/c_2',
$$
with all entries evaluated at $\zeta$. Its first two entries have sizes $O(r^{h-1}),O(r^{h-2})$. It annihilates $R$ and $R'$ at $\zeta$, hence also $Y_{ww}(\zeta,B(\zeta))$ since $R'=B'Y_{ww}$ there. Put $d=d_3/d_1$, real and nonzero, and define
$$
                   P_h(u,z)=u^{h-1}-z^{h-1}-(h-1)z^{h-2}(u-z).
$$
Using (21), we have on the path
$$
      L_3 H(u)=d P_h(u,\zeta)F(u)+o(r^{h-1})|F(u)|.                   \tag{25}
$$
To verify the error, write $H_i=-R_i\Delta+N_i$ as in (6) of the Hölder wall proof. The Taylor remainder for row $i$ is bounded by $C r^{h_i-2}|\Delta|^2$, allowing a loose $r^{-1}$ for row one. The other term is at most $C r^{h_i-1}|\Delta|\int |F|$ by (6). Multiply by the functional, use $\sup|\Delta|=o(r)$, and expand $c_i(u)$ and $c_i'(\zeta)$ by (21). For $L_3\overline{H(u)}$ the same leading expression uses $\overline{F(u)}$, since $u,\zeta$ differ from real values by $O(r^2)$ and all leading ratios are real.

At the endpoint we have the sharper bounds
$$
 \begin{aligned}
       L_3 H(\zeta)&=O(r^{h-3}e^3+r^h e^2),\\
       L_3 R^a&=O(r^{h-3}e^2+r^h e).
 \end{aligned}                                                         \tag{26}
$$
Indeed the free derivatives of the integral in (6) after applying $L_3$ cost $O(r^h e)$ by (21)–(22). Expand $Y$ and $Y_w$ at the reference zero up to their first surviving terms, using the two annihilations and the bound $O(r^{h-3})$ for the projected third derivative throughout the displacement. This proves both estimates. Since $D_1^a=O(r^2+e)$, (23) with $L_3$ in place of $L_2$ yields
$$
                          L_3 D^a=o(r^h e),                           \tag{27}
$$
by $e=O(r^2(1+|\log r|))$.

We compute the difference with the analytic reference. The endpoint term in $W_z(\zeta,B_a)-W_z(\zeta,\bar\zeta)$ is negligible by (26). The shift of the analytic remote derivative $Y_z$ costs $O(r^{h-1}e^2)$ after projection, since its first free derivative is zero on the graph. The physical shift from $S(\zeta)$ to $\bar\zeta$ costs $O(r^{h+1}e+r^{h-1} e^2)$ by the orders of $P_i$ and their traces. Thus by (6)–(7)
$$
 \begin{aligned}
   L_3(D^a-D)
       &=\int_0^\zeta \left(-p^2 b^2/2+o(1)\right)L_3 H(u)\,du\\
       &\quad +\int_0^\zeta \left(p+o(1)\right)L_3\overline{H(u)}\,d\bar u
                     +o(r^h e).                                      \tag{28}
 \end{aligned}
$$
In the first integral $p\lambda$ cancels in the difference of the two $K_z$ values. The second integral is the negative of the reflected free derivative, giving the plus sign.

Divide by $r^h e$, parametrize by $u=Z(r v)$ and use (16), (25). The limit is
$$
     d\big(-p^2 b^2 C_0/2+p\bar C_0\big)
                       \int_0^\sigma P_h(v,\sigma)v^k\,dv .             \tag{29}
$$
The limit is nonzero. Integrating the three monomials gives
$$
  \int_0^\sigma P_h(v,\sigma)v^k\,dv
    =\sigma^{h+k}\left(\frac1{h+k}-\frac{h-1}{k+2}+\frac{h-2}{k+1}\right)
    =\frac{\sigma^{h+k}(h-1)(h-2)}{(k+1)(k+2)(k+h)} .
$$
Equation (20) makes the complex factor $-p(b/\bar b)(1+p|b|^2/2)C_0$.

On the other hand $L_3 D$ is an analytic function of $\zeta$. By (27)–(29) its absolute value is comparable to $r^h e$. This is $o(r^{h+n})$ and larger than every fixed multiple of $r^{h+n+1}$ along the sequence. No analytic function has this behavior. This contradiction proves (12).

## 4. Iteration and convergence

By (12) the last component of the normalized vector $(g(r_j v),(r_j v)^{n+1})/b_0(r_j)$ has a nonzero limit after passing to a subsequence. The single degree property therefore gives $k=n+1$ in (16) if its first component is nonzero. Taking also the limit of $b_0(r_j)/r_j^{n+1}$, there is a constant $\gamma$ such that
$$
   g(r_j v)/r_j^{n+1}\longrightarrow \gamma v^{n+1}\quad\text{in }L^2(-1,1),
           \qquad F(z_j)/r_j^{n+1}\longrightarrow\gamma\sigma^{n+1}.
$$
Replace $B(z)$ by $B(z)-\gamma z^{n+1}/R_1(0)$. The change in $F$ is $-\gamma z^{n+1}+o(r^{n+1})$ uniformly on the edge interval, by the continuous remote derivative. Thus (11) holds at the next order. For $n=1$, $\Re\gamma=0$ by (10) and the first trace estimate, so this modification preserves the curvature match. Higher modifications also preserve it.

Iteration defines one formal series for $B$. The subsequences used at different steps can be nested. We verify the hypotheses of the [three-row convergence theorem](convergence-when-all-derivative-ratios-agree.md) carefully, since the actual wall has only two continuous derivatives.

* For each fixed approximation, the analytic fields and reference wall constructed in Section 2 are given by the integrated systems (3)–(4) of that theorem, using the fixed axis data $V_i(0,w)$ on the specified path. The physical wall used to define $S$ is the analytic zero of the first row, with nonzero vertical derivative. The formal coefficients of these objects stabilize at every degree. Indeed modifying $B$ by $O(z^N)$ modifies $Y$ on the path by $O(z^N)$ by the integrated equation, its physical axis and the reflected axis by the same order, and thus the physical field and implicit wall to that order. Each first derivative costs at most one degree.
* At approximation order $n$, along its selected sequence the physical traces $T_i$ have norms $o(r_j^n)$ by (6), (8), (11) and the physical zero traces on the actual wall. In this statement apply the first axis comparison to each row, then shift vertically by $\rho$. Also $M_i(z_j)=o(r_j^n)$ for $i=2,3$. Indeed the shift and kernel comparison for (13) applies to either row, already with the weaker bound $C(|F(z_j)|+r_j E(r_j))$ after cancellation of $H_i'$. Use (3) at the endpoint. Analyticity gives vanishing of these reference coefficients through degree $n$ regardless of the subsequence. Therefore the formal traces and both formal $M_i$ vanish.
* Consequently on the formal physical wall, writing $q_i=P_{i,z}(z,S(z))$, one has $q_i=c_i q_1$ and $Y_{i,z}(z,B(z))=U q_i$ with $U=-B' R_1/q_1$ a unit with constant term one. The orders $1,2,h$ and leading coefficients are those in (4) by (21) and the physical axis calculation. The formal reflected graph is obtained by conjugating the coefficients and composing with $S$. All that is required here is the formal solution of the analytic equations constructed from the fixed path data. We make no assertion that the actual wall has ordinary derivatives of every order.

The convergence theorem, Sections 2–4, uses these three rows and their distinct orders. Its case $U(0)=1$ uses the invertible matrix in (12) there, independently of the later coefficients of $U$. Hence the formal graph converges. Use this convergent graph as the fixed reference in Section 2. Its physical traces and both $M_i$ vanish identically. For every $n$ it differs from the approximation giving (11) by $O(z^{n+1})$. Thus for each $n$, $E(r_j)=o(r_j^n)$ along the corresponding subsequence.

This last conclusion is impossible. With the exact reference identities, the fixed-center argument in Section 4 of the countability proof applies to $g$ alone. Specifically, if $E(r)=O(r^l)$ for every $l$ then the weighted estimate there implies $E=0$ on a neighborhood and the wall is analytic at the center. Otherwise (17) there gives $E(r)\ge c_* r^N$ at every small radius for some finite $N$. This contradicts the selected subsequence for any $n>N$. The local claim follows.

## 5. Passage to the full wall

Apply the projected patch construction of [the distribution theorem](distributed-nonanalytic-points.md) to the four measured rows. As in Section 6 of the countability proof, near any point of its base arc, except possibly the point itself, every nonanalytic point belongs to a regular interval for the first wave. To specify the branch selection, use the first-wave splitting on a determination carrying approaching joint germs of all four rows. Of the finitely many first-wave graphs on the one-sided patch, one carries the extra identities by continuation from a joint germ. Use that graph in the punctured interval argument. The physical orders, remote simple derivative and tangency exclusions there concern just the first two rows. The other rows remain zero on the chosen graph. At each such regular point two independent first-wave rows have physical orders one and two by matching orders and the nonvanishing remote determinant. Our local claim shows that this punctured interval misses $\Sigma'$. The center therefore lies outside $\Sigma''$.

If the theorem failed, take the sequence of matches for which every arc satisfying (2) is shorter than $1/n$. A projected patch as above would yield such an arc of uniformly positive length. Its exclusion gives the same Green function estimate and limiting obstacle contradiction as in Sections 1–2 of the distribution theorem. An entire shared analytic zero component in the contained-competitor case also gives the prohibited arc. This proves (2).

**Example.** Use the gap construction in Section 5 of the [one-wave accumulation proof](successive-accumulations-on-c2-walls.md) with $K_2$ in place of $K_3$. The nonanalytic set consists of $n$ scaled copies of $K_2$, with $\Sigma''$ the division points and $\Sigma'''$ empty. The same gap estimates give $C^2$ convergence to a circle. Thus for sufficiently large $n$, any two distinct prescribed waves identify these obstacles throughout the band. The one-wave criterion using $\Sigma'''$ alone gives no conclusion on them.

**What worked.** Shifting a trial graph by a constant gives convergence at the selected individual points. The third row cancels two remote derivatives at each of these points, producing the moment in (29) even when the third physical order exceeds three. Together they allow a full sequence of analytic approximations.

**Where this stops.** This is a necessary condition for a two-wave match. It still allows arcs with isolated accumulations and entirely analytic walls. It is planar, and $\ell$ is existential and depends on the compact family and frequency band.

[Checks](check_two_wave_accumulation.py) test the derivative projections, signs, moment and power comparisons in the proof.

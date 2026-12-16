# Simultaneous singular points without any restriction on the boundary orders

**Theorem.** Let $C$ be a bounded connected planar region with $h$ holes bounded by disjoint regular real analytic Jordan curves. Let $f$ be four linearly independent real solutions of $\Delta f+k^2 f=0$ analytic through these curves, with $f=0$ on all of them. Put
$$
            r_f=\operatorname{rank}(f,f_x,f_y),\qquad
            Q=\det(f,f_x,f_y,f_{xx}-i f_{xy}).
$$
At each boundary point let $m_1<m_2<m_3<m_4$ be the four possible vanishing orders of nonzero real linear combinations there. Either an analytic arc of points with $r_f\le2$ enters $C$ from the boundary, or $Q$ has a zero-free open inner collar and its winding on the inner approximations to the boundary, with $C$ on the left, equals
$$
        -2(1-h)-\tfrac12\sum_{\partial C}(m_2-m_1-1+m_4-m_3-1).     \tag{1}
$$
Only finitely many points contribute. There is no assumption on the four integers.

In particular **if $C$ is simply connected, there is a point in $C$ where two independent real linear combinations vanish together with their gradients**. This also holds if $C$ is an annulus and at a boundary point either $m_2-m_1$ or $m_4-m_3$ exceeds one. Indeed negative winding forces a point of rank at most two by [the interior sign calculation](winding-of-the-four-field-determinant.md#1-interior-signs). If the rank losses consist just of the two simple models in that note, the count there holds with (1).

For two sound-soft obstacles matching any two distinct prescribed plane waves, including opposite waves, apply this to the four real and imaginary parts of the two total fields on a region of disagreement with the indicated regularity. Independence holds by [the same argument](winding-of-the-four-field-determinant.md). In particular it applies inside any added analytic Jordan component with its whole closure in the original fluid, whenever its boundary is exposed to the unbounded common exterior. The scatterer producing the fields need have no special shape. An arbitrary region of disagreement need not have analytic rims.

## 1. The remaining local case

Use the [boundary orders proof](boundary-orders-in-the-four-field-count.md), referred to below as the earlier proof. Its formula (2) gives (1) when the four orders have no common divisor greater than one. The calculation is local. In the conformal coordinate flattened at one wall point, take $z=\exp(\sigma+i\theta)$, $\rho=e^\sigma$, $0<\theta<\pi$. Write $F$ for the solutions in a basis with leading terms $\rho^{m_j}\sin m_j\theta$, $M=\operatorname{diag}(m_1,\ldots,m_4)$. Then
$$
     F_{\sigma\sigma}+F_{\theta\theta}=-P F,\quad
     D_\rho(\theta)=\rho^{-\sum m_j}
                \det(F,F_\sigma,F_\theta,F_{\sigma\sigma}-iF_{\sigma\theta}).
                                                                    \tag{2}
$$
Both $P$ and the columns after multiplication by $\rho^{-M}$ are real analytic down to $\rho=0$.

If $d=\gcd(m_1,\ldots,m_4)>1$, the leading determinant $D_0$ on each subinterval $j\pi/d<\theta<(j+1)\pi/d$ is the one for the exponents $m_i/d$ with angular variable $d\theta-j\pi$, up to a nonzero real factor. This follows directly from (5) of the earlier proof. At exceptional angles inside these subintervals the local calculation in Section 2 there applies unchanged. Thus unless we already have a rank-loss arc, each subinterval contributes $\pi(m_2-m_1+m_4-m_3)/d$ to the limiting argument change of (2), taking the limit on truncated intervals before sending the truncation to zero. This uses the count for the polar determinant, before subtracting the turn from the exponential chart. It remains to show that passage through each intermediate ray $\theta_* = j\pi/d$, $0<j<d$, contributes no extra turn, or gives a rank-loss arc. Here **all four** leading terms vanish. We can change row signs so that their angular derivatives on that ray have positive leading coefficients.

## 2. Rescaling near the ray

Use the four columns $W_j=\partial_\sigma^j F_\theta$, $0\le j\le3$, as a frame. After row reduction by $\rho^{-M}$ they have independent limits at the ray, the columns with entries $m_i^{j+1}$. Express $F$ in that frame. At $\rho=0,\theta=\theta_*$ its first coefficient is zero with angular derivative one. Thus there is an analytic $\theta_c(\rho)$ through $\theta_*$ on which
$$
                 F=b W_1+c W_2+e W_3 .                            \tag{3}
$$
The functions $b,c,e$ are analytic in $\rho$ and vanish at zero. If all three vanish identically then $F=0$ along that arc, giving rank loss. Otherwise set
$$
    \lambda=\min(\operatorname{ord} b/2,\operatorname{ord} c/3,
                             \operatorname{ord} e/4),\qquad
    \epsilon=\rho^\lambda .
$$
The order of a zero function is taken to be infinite. Let $B,C_0,E$ be the limits of $b/\epsilon^2,c/\epsilon^3,e/\epsilon^4$ respectively. At least one is nonzero.

At the center $(\sigma,\theta_c(\rho))$ take the matrix $W$ with columns $W_0,\ldots,W_3$. Define
$$
 g(u,t)=\operatorname{diag}(\epsilon^{-1},\epsilon^{-2},
                 \epsilon^{-3},\epsilon^{-4}) W^{-1}
                  F(\sigma+\epsilon u,\theta_c(\rho)+\epsilon t).  \tag{4}
$$
All row transformations in (4) are constant in $u,t$. We claim convergence with all derivatives on compact sets, analytically in a positive root of $\rho$, to the polynomial
$$
 g_0(u,t)=
 \begin{pmatrix}
  t\\
  ut+B\\
  u^2t/2-t^3/6+Bu+C_0\\
  u^3t/6-ut^3/6+B(u^2-t^2)/2+C_0 u+E
 \end{pmatrix}.                                                    \tag{5}
$$

To verify it, $W^{-1}\rho^M$ stays analytic at zero, and $\rho^{-M}F(\sigma+\epsilon u,\theta_c+\epsilon t)$ is analytic in a common root of $\rho$ since $\lambda$ is rational. Before the diagonal scaling in (4), Taylor terms of degree $j$ in $(u,t)$ have the factor $\epsilon^j$ with uniformly analytic remainders on fixed compact sets. Hence any pole in that root parameter has a polynomial leading coefficient of degree at most three. The equation in (2) shows that this polynomial is harmonic since the new potential is $\epsilon^2 P$. Also
$$
                 \partial_u^j g_t(0,0)=\mathbf e_{j+1},
                     \qquad j=0,1,2,3,                            \tag{6}
$$
where $\mathbf e_i$ is the $i$th coordinate vector. So the putative pole coefficient has zero $t$ derivative on $t=0$. For fixed $u$, the curve (3) in the new variables has
$$
       t=\big(\theta_c(\rho e^{\epsilon u})-\theta_c(\rho)\big)/\epsilon
                                                               \longrightarrow 0 .
$$
On it $g$ is the sum of $\partial_u^j g_t$, $1\le j\le3$, times $b,c,e$ evaluated at $\rho e^{\epsilon u}$ and divided by $\epsilon^{j+1}$ respectively. These quotients tend to $B,C_0,E$. Thus the pole coefficient has zero value on $t=0$ as well. This contradicts harmonic uniqueness, proving removability. The actual limit has degree at most four. Its derivative on $t=0$ is determined by (6), its value by the limit of (3). These two harmonic Cauchy data give exactly (5).

## 3. The polynomial and its real zeros

Let $q_\rho(t)=\det(g,g_u,g_t,g_{uu}-i g_{ut})$ at $u=0$. Write $q_0=A+iI$ for its limit. Expansion of (5) gives
$$
 \begin{aligned}
     A&=B^3-2BC_0t+Et^2+Bt^4/3,\\
     I&=BE+B^2t^2-(C_0+t^3/3)^2,\\
     BA-t^2 I&=\big(t(C_0+t^3/3)-B^2\big)^2.                     \tag{7}
 \end{aligned}
$$
Thus if $B\ne0$, the product $(B+i t^2)q_0$ stays in the closed right half-plane. The factor $B+i t^2$ has zero net change of argument on symmetric intervals. If $B=0$, $q_0$ itself stays in the closed lower half-plane. Both tails of $q_0$ point towards the negative imaginary direction. We next justify that the real zeros in (7) can be passed without extra turns.

All limiting derivatives below are evaluated at $u=0$. Denote by $N$ the matrix shifting a vector one place down with first entry zero. Then $(g_0)_u=N g_0$ identically. In particular changing $u$ applies the same invertible matrix $\exp(uN)$ to every column of derivatives. The coefficients of any of these columns in a frame of others are independent of $u$ in the limit.

There are two kinds of real zero $t_*$.

* If $B\ne0$, set $w=C_0+t_*^3/3$. Then $t_* w=B^2$, $t_*\ne0$ and $E=B^3/t_*^2-Bt_*^2$. Use the frame
$$
          (g,g_t,X,L),\qquad X=g_{ut},\quad L=X_u,\qquad
            g_u=a g+\beta g_t+c_1 X+d_1 L .                      \tag{8}
$$
At the limiting zero $g_u=(t_*/B)g-(t_*^2/B)g_t$ by (5). The frame is independent since $X=(0,1,0,-t_*^2/2)^t$, $L=(0,0,1,0)^t$ and the last entry of $g-t_*g_t-BX$ is $B^3/t_*^2\ne0$. If $B=0$, $E\ne0$, a zero requires $C_0=t_*=0$. Use the same frame, which is then independent with $g=E\mathbf e_4$ and $g_u=0$.
* If $B=E=0$, then $C_0\ne0$ and $t_*^3=-3C_0$. Use
$$
          (g,g_u,X,L),\qquad X=g_{uu},\quad L=X_u,\qquad
            g_t=a g+\beta g_u+c_1 X+d_1 L .                      \tag{9}
$$
At the limiting zero $g_t=g/t_*$, and the frame has nonzero diagonal entries $t_*$ in triangular form.

In either frame $c_1=d_1=0$ at the limiting zero. Write $H=g_{uu}$ in (8) and $H=g_{ut}$ in (9). With subscripts in brackets for frame coefficients we have
$$
       [H]_4=(d_1)_u+\gamma d_1+c_1,\qquad
                   [H]_3\to\beta_*                                \tag{10}
$$
as $(\rho,t)\to(0,t_*)$ at $u=0$, where $\gamma$ is bounded analytic and $\beta_*$ is the limiting $\beta$. Indeed differentiate the column expansion in $u$, using $X_u=L$ and the independence of limiting coefficients from $u$. At $c_1=0$ differentiation in $t$ gives
$$
             (d_1)_t=\pm\beta[H]_4+O(|d_1|),                      \tag{11}
$$
with plus in (8) and minus in (9), since $g_{tt}=-g_{uu}-\epsilon^2 P g$. At the limiting zero the third coefficient of that same derivative equation gives $(c_1)_t=1+\beta_*^2$ in (8) and $-(1+\beta_*^2)$ in (9).

## 4. Controlling a moving double root

There is thus an analytic $t_c$ in the root parameter of $\rho$ near $t_*$ for which $c_1(0,t_c)=0$. Let $d_0=d_1(0,t_c)$, depending on $\rho$. If $d_0$ vanishes identically then $r_f\le2$ on the resulting interior arc, and we are done. Otherwise $d_0$ is nonzero for every sufficiently small positive $\rho$. We show at this center
$$
                    |(d_1)_u|+|(d_1)_t|\le C|d_0| .               \tag{12}
$$
The $u$ derivative must be checked because the origin and scale in (4) are moving.

In either (8) or (9), $d_1$ is the coefficient of a third derivative in an expression for a first derivative. Denote the same coefficient in the unscaled frame of $F$ in variables $(\sigma,\theta)$ by $\widetilde d$. The constant left matrix in (4) cancels, so
$$
      d_1(u,t)=\epsilon^{-2}
       \widetilde d(\sigma+\epsilon u,\theta_c+\epsilon t).
$$
For $\Theta(\rho)=\theta_c(\rho)+\epsilon t_c(\rho)$ we obtain at the center
$$
        (d_1)_u=\epsilon\rho\,d_0'(\rho)
                     +2\lambda\epsilon d_0-\rho\Theta'(\rho)(d_1)_t .
$$
Analyticity in the root parameter gives $|\rho d_0'|\le C |d_0|$ and $\rho\Theta'\to0$. Combining with (10)–(11) gives (12) by absorption.

Use $c_1$ as local coordinate at $u=0$. Uniformly near the limiting zero,
$$
   d_1=d_0+\gamma_0 c_1^2+o(|d_0|+c_1^2),\qquad
       c_1[H]_4=c_1^2+o(|d_0|+c_1^2).                             \tag{13}
$$
For the first expansion use (12) and Taylor's theorem with $\gamma_0$ half the limiting second derivative in $c_1$. For the second, the variation of $(d_1)_u$ from its value at the center is $o(1)|c_1|$ since the limiting coefficients are independent of $u$, and (10) applies.

Up to a real nonvanishing factor $q_\rho$ is
$$
  c_1[H]_4-d_1[H]_3+i d_1\quad\text{in (8)},\qquad
             -d_1-i(c_1[H]_4-d_1[H]_3)\quad\text{in (9)} .
$$
By (13) this is an invertible real linear function of $(d_0,c_1^2)$ plus $o(|d_0|+c_1^2)$. Thus $q_\rho$ is nonzero there. The local variation in argument from one side to the other has limit zero as the interval shrinks after taking $\rho\to0$. Indeed the leading line segment is retraced, and the relative error tends uniformly to zero. This also proves that $q_0$ has a double zero there with the same limiting direction from both sides.

Consequently, in (7) we can take the continuous arguments of the products in the respective closed half-planes through their real zeros by the matching directions. As $T\to\infty$ the change in argument along $-T\le t\le T$ of $q_\rho$ tends to zero after first taking $\rho\to0$. For $B\ne0$ the endpoint directions of the half-plane product both tend to the positive real direction, and the other case follows from the matching directions of $q_0$ at infinity.

## 5. Matching the two scales

Write $h=\theta-\theta_c(\rho)$. From (2)–(4) we have the exact relation
$$
      D_\rho(\theta_c+\epsilon t)
           =\epsilon^6\det(\rho^{-M}W)\,q_\rho(t).                \tag{14}
$$
Indeed the row scaling in (4) costs $\epsilon^{-10}$ while the derivative columns give $\epsilon^4$. The remaining determinant is analytic and bounded away from zero. The Taylor coefficients in $h$ of degrees $j<6$ on the left, as a function of $h$, are $O(\epsilon^{6-j})$ by differentiating (14) in $t$ at zero. The coefficient of degree six tends to a nonzero constant, since (7) has leading term $-it^6/9$. The Taylor remainder is uniformly $O(|h|^7)$ by analyticity in (2). Thus for $T\epsilon\le |h|\le\eta$ the ratio of $D_\rho(\theta_c+h)$ to the limiting sixth degree coefficient times $h^6$ differs from one by $O(1/T+\eta)+o(1)$ for large $T$, small $\eta$ and then small $\rho$. These two intervals have no zeros and contribute arbitrarily little argument change. The middle interval was handled in Sections 3–4. This proves the assertion about the intermediate ray.

Adding the $d$ subintervals in Section 1 and restoring the exponential chart gives $\pi(m_2-m_1+m_4-m_3-2)$ on the full counterclockwise semicircle. The interior approximations to the boundary use the negative of this change. The inverse tangent square contributes $-2(1-h)$ turns on smooth rims as in the earlier proof. The local estimates also show absence of further zeros on sufficiently small interior neighborhoods, unless a rank-loss arc occurred. This proves (1). $\square$

## 6. Analytic walls meeting at corners

The theorem extends to a region bounded by finitely many disjoint piecewise analytic Jordan curves with regular analytic sides and positive interior angles $\alpha_p<2\pi$. Assume the sides extend analytically beyond their endpoints and the solutions extend analytically through the corners as well. At a corner define the orders using either incident side. In (1) replace the summand there by
$$
               \frac{\alpha_p}{\pi}(m_2-m_1+m_4-m_3)-2.           \tag{15}
$$
All summands remain nonnegative. In particular **every simply connected such region contains a simultaneous singular point of two independent combinations**, including when two prescribed plane waves are opposite.

Indeed flatten the first side and choose angular orientation so the region begins at zero and ends at $\alpha_p+O(\rho)$. Each of the four leading terms $\Im z^{m_i}$ vanishes also on the second tangent ray. Hence $\alpha_p=l\pi/d$ for an integer $l\ge1$ with $d=\gcd(m_1,\ldots,m_4)$. This makes (15) nonnegative since each difference of distinct orders is at least $d$. At each endpoint of the angular interval, divide the determinant by the sixth power of a defining function of the corresponding analytic side. This is justified by (7)–(9) of [the winding proof](winding-of-the-four-field-determinant.md#2-at-a-wall-including-zeros-of-3-of-any-order) on the analytic extension of the side, since zero data continue along it. The remaining leading homogeneous term is nonzero on that tangent ray by the same boundary Wronskian argument. Thus the $O(\rho)$ angular movement of the second endpoint affects no limiting phase. This argument works also for a reentrant angle.

There are now $l$ subintervals in Section 1. The counterclockwise change in the flattened chart is $\alpha_p(m_2-m_1+m_4-m_3-2)$, subtracting $2\alpha_p$ for the angular chart. In the boundary orientation this has the opposite sign. The tangent turn $\pi-\alpha_p$ at the corner already contributes $-2(\pi-\alpha_p)$ to the inverse tangent square. The difference is $-\pi$ times (15), proving the formula.

**What worked.** Centering on (3) and scaling the four rows by different powers gives the same harmonic polynomial model for every list of orders with a common divisor. The square in (7) and the derivative identity for the moving center prevent extra winding.

**What did not suffice.** Vanishing of all four leading terms does not imply a common zero arc of the actual equations. A simultaneous singular point supplies only a necessary condition. A general $C^2$ obstacle need not supply the analytic extensions used here. The [checks](check_common_boundary_orders.py) test the harmonic model, the two derivative frames, the square identity, the scaling limit and the winding near shared rays.

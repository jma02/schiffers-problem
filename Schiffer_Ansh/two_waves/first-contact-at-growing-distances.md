# First contact when the added obstacles move out to infinity

The [fixed-region argument](first-contact-with-weak-obstacles.md) follows two complex zero curves towards the nearest added obstacle. If that obstacle moves away, some components of the continued reference field grow like the twentieth power of distance, and the initial errors may grow along the continuation. We give uniform estimates and combine them with the [growing disk test](perturbations-on-a-growing-disk.md).

## 1. Two prescribed plane waves

In the plane take $k=1$, two fixed distinct incident directions (including opposite directions) and the distant disks $A_R$ of the [calibrated examples](sharp-error-after-calibrating-two-waves.md), with $M\asymp\sqrt R$. The central walls $\partial K,\partial W$ can be any $C^2$ radial graphs converging in $C^2$ to the reference circles $a<b$ of orders $1,20$. Write $\lambda=a/b$.

Add a nonempty collection $C_R$ of common sound-soft components to form
$$
                  A_R\cup C_R\cup K,\qquad A_R\cup C_R\cup W .
$$
All configurations are admissible with separated components and connected exteriors. Let
$$
 r=\min_{\overline C_R}|x|\longrightarrow\infty,\qquad
 r_+=\max_{\overline C_R}|x|\le R/4,\qquad
 t=\min_{h=1\ {\rm a.e.\ on}\ C_R}\|h\|_{H^1(\mathbb R^2)}^2 .
$$

**Theorem.** For a sufficiently large fixed $D$, if
$$
           \sqrt{1+\min(r_+,M)}\,t\le \exp(-D\min(r,M)),           \tag{1}
$$
then, for each sufficiently late configuration, at least one of the two complete complex far fields differs. There is no relation required between $r$ and $M$ besides the displayed assumptions. There are no restrictions on angular positions or numbers of added components. The same conclusion holds for the more general distant arrays in the physical application of the growing disk test.

For example, if the added components lie between $r$ and $2r$, it suffices that $t\le \exp(-D_1\min(r,M))$ for a sufficiently large $D_1$. If $r=o(M)$, the proof below uses only the accuracy of calibration. It does not require that a particular first uncontrolled angular coefficient was missed.

We first prove a local statement allowing general regular inputs. Use the circular regular inputs $p_j^0$ and outgoing corrections $w_j^0$ of [the reference pair](two-prescribed-annulus.md). Their sum is
$$
          U_j^*(s,\theta)=Z_j(s)e^{ij\theta},\quad
          Z_j=c_jJ_j+s_jY_j,\quad j=1,20,\qquad c_j^2+s_j^2=1.
$$
Write $q_{j,d}=Z_j'(d)$ for $d=a,b$. The simple radial zeros satisfy
$$
                         q_{1,a}/q_{1,b}>0,\qquad
                         q_{20,a}/q_{20,b}<0.                    \tag{2}
$$

**Local statement.** Drop $A_R$, allow $r_+$ arbitrary, and prescribe two regular inputs $I_j$ on a disk containing $\overline B_{2r}$ and a fixed-width neighborhood of $\overline C_R$. They may be local Helmholtz solutions, with the outgoing correction determined by their boundary values. Suppose
$$
 \begin{aligned}
  \max_j\|I_j-p_j^0\|_{C(\overline B_{2r})}+Bt&\le e^{-D_0 r},\\
  B&=1+\max_j\|I_j\|_{C(\{\operatorname{dist}(x,C_R)<20\})}.
 \end{aligned}                                                     \tag{3}
$$
For sufficiently large fixed $D_0$ there is no sequence of exact matches for both inputs on $K\cup C_R,W\cup C_R$.

It suffices to rule out a sequence of exact matches in which the left side of (3) is $o(e^{-A r})$ for **every** fixed $A>0$. Otherwise take violations with $D_0$ tending to infinity, $r$ tending to infinity and the wall distances tending to zero. In this proof call such an error negligible. Fixed exponential and polynomial factors preserve this property.

## 2. The incoming change along a radius

Suppose there is such a sequence. Let $h$ attain the minimum in $t$ and $\mu=(-\Delta+1)h$, a positive measure of mass $t$ on $\overline C_R$. Write $G=(2\pi)^{-1}K_0$ for the radial kernel of $(-\Delta+1)^{-1}$, so $h=G*\mu$. Rotate a nearest point to the positive real point $r$ and absorb the compensating constant phase in each input. As in [the first-contact proof](first-contact-with-weak-obstacles.md), the circular reference fields in these coordinates are unchanged.

Write the smaller total as $I_j+w_j+R^+\sigma_j$, with $w_j$ the central outgoing wave and $R^+$ convolution by $(i/4)H_0^{(1)}$. The latter term is the radiation from $C_R$ at input $g_j=I_j+w_j$ there. The estimates (12) of [the growing disk proof](perturbations-on-a-growing-disk.md) give
$$
       \|\sigma_j\|_{\rm TV}\le C Bt,\qquad
       \int G(x-y)\,d|\sigma_j+g_j\mu|(y)\le C Bt
                            \quad(x\notin\overline C_R).          \tag{4}
$$
Indeed, on a fixed disk of sufficiently large radius $L>b^2/a$ the central input is $I_j+R^+\sigma_j$. The central correction has bounded operator norm there into Cauchy data on a fixed circle beyond $b$. Those data control the $C^2$ norm near $C_R$ by Green representation, while the source bound back to the center is $O(t)$ times the incident norm near $C_R$. The resulting map is a contraction for small $t$. Thus $w_j$ has bounded Cauchy data, and (4) follows using the interior estimates for $I_j$ on the indicated neighborhood.

By the match the central total fields vanish on both walls. Both central inputs differ negligibly from $p_j^0$ in $C(\overline B_L)$, so the local analytic parametrization gives negligible differences of the two graphs and of the outgoing data from their reference values. Here one first uses the first match with its single scalar and then the second order-20 radial coefficient to fix the scalar, as in [Section 3 of the growing disk proof](perturbations-on-a-growing-disk.md). The [inner-wall argument](continuation-through-the-inner-wall.md) gives continuation of the two outgoing waves to a fixed circle of radius $h_*<a$ with bounded traces there. Its proof applies separately to either order by the independence of the two columns $((z/d)^j,(d/z)^j)^t$, $d=a,b$, up to nonzero factors.

We will need negligible errors a little below $a$. Increase $h_*$ slightly, still below $a$. The outgoing coefficient at angular order $n$ of the difference $w_j-w_j^0$, evaluated at this new radius, has two bounds
$$
                  C e^{-c|n|},\qquad \epsilon_R C_0^{1+|n|},
$$
where $\epsilon_R$ is negligible. These follow by Hankel ratios from the original inner circle and the fixed exterior data circle respectively. A geometric mean with sufficiently small positive exponent on the second bound gives summable negligible errors even with fixed powers of $|n|$. On real radii further out the errors and first derivatives remain negligible. For instance on a compact annulus use the same ratios, then Green representation outside a fixed larger circle.

Use independent variables $z=x_1+ix_2$, $v=x_1-ix_2$ and take as column $\Phi$ the two total fields and their physical conjugates in row order $m=1,-1,20,-20$. Thus
$$
 \Phi_{zv}=-p\Phi,\quad p=1/4,\qquad
 \Phi_m^0(z,v)=\left(\frac z{\sqrt{zv}}\right)^m
                         Z_{|m|}(\sqrt{zv}).
$$
Use the branches near positive radii. Define
$$
   H(U)=\Phi(U,a)-\Phi^0(U,a),\qquad
   \epsilon=r^{-100},\qquad V_m=Z_{|m|}(r).
$$
Let $s_\epsilon$ be the first positive point with $h(s_\epsilon)=\epsilon$. It exists since $h$ tends to one at the nearest wall. Furthermore $r-s_\epsilon$ is negligible: $h(s)\le t G(r-s)$ for $0<s<r$, and the growth of $G$ at zero is logarithmic.

Fix $z_*=b^2/a$ and $s_0=r-e^{-r}$. We claim
$$
 \begin{aligned}
  &H,H'\text{ are negligible from }a\text{ to }s_0,\\
  &\sup_{s_0\le s\le s_\epsilon}|H(s)|
                  +\int_{s_0}^{s_\epsilon}|H'(s)|\,ds=O(\epsilon),\\
  &H(s_\epsilon)=-\tfrac12\epsilon V+\text{negligible error}.
 \end{aligned}                                                     \tag{5}
$$
On the first segment the same bounds hold on a complex neighborhood of width $c e^{-r}$ for a sufficiently small constant $c>0$, and on a fixed-width neighborhood up to any fixed fraction $\tau r$ with $\tau<1$, also starting slightly below $a$.

For $I_j-p_j^0$ and $w_j-w_j^0$ use the characteristic triangle estimate [equation (6) here](finite-data-for-nested-matches.md) on a thin physical sector. Paths between the two physical coordinates have length $O(r)$, so the cost is at most $C e^{C r}$ by the series with denominators $(2j)!$. Both contributions and their first derivatives are negligible, by (3) in its strengthened sequential form and the inner estimate above.

For a source at $y$, $r\le |y|\le 4r$, put $D_y=(U-y)(a-\bar y)$. The kernel in the horizontal variable is
$$
       -\frac{1}{4\pi}J_0(\sqrt{D_y})
                 \big(\log(U-y)+\log(a-\bar y)\big)+B_0(D_y),    \tag{6}
$$
where $B_0$ is entire and is conjugated in the other rows. The logarithms have real sum at $U=a$. Their imaginary sum stays bounded along the ray and its indicated thin neighborhoods. For $|D_y|\le C r^2$ the power series of $J_0(\sqrt{D_y}), B_0(D_y)$ and their derivatives in $D_y$ are bounded by $e^{Cr}$, by the [order-zero series](https://dlmf.nist.gov/10.8#E2) with squared factorial denominators. Thus up to $s_0$ the kernel and its derivative cost at most $e^{Cr}$ using $|U-y|\ge c e^{-r}$. On the terminal real segment the kernel differs from $G(s-y)/2$ by at most $e^{Cr}$ and its derivative is bounded by
$$
                         C/|s-y|+e^{Cr}(1+|\log|s-y||).
$$
This uses $J_0(\sqrt{D_y})-1=O(e^{Cr}|s-y|)$ near $y$ to isolate the coefficient of the pole. For $|y|>4r$ the kernel and its derivative are bounded by $e^{Cr}$ uniformly in $y$. Indeed $\sqrt{D_y}$ stays within $Cr$ of $|y|$ in the right half-plane with real part bounded below by a fixed fraction of $|y|$. Integrate the order-zero Bessel equation along a straight segment from $|y|$ using the bounded real-axis data and bounded matrix coefficients. The derivative of the argument in $U$ is bounded as well.

The logarithmic term in the derivative has integral at most $e^{Cr}$ over the terminal segment for $|y|\le4r$. For the pole use $|s-y|\ge c(s_\epsilon-s+|s_\epsilon-y|)$ as in [Section 3 of the fixed-region proof](first-contact-with-weak-obstacles.md). Its integral costs $C(1+G(s_\epsilon-y))$. By (4) this contributes $O(\epsilon)$, because $g_j$ is bounded within distance one of $s_\epsilon$ and away from there the weight is bounded and $B t$ negligible. For values of the kernel, the same estimates give
$$
                 H_m(s)=-\tfrac12\int G(s-y)\,g_m(y)\,d\mu(y)
                               +\text{negligible error}
$$
on the terminal segment, with physical conjugation at negative labels. At $s_\epsilon$ the positive weights have total mass $\epsilon$. Outside distance one their weighted contribution is negligible. Inside that distance $g_m$ differs negligibly from the corresponding reference field and the reference has uniformly bounded gradient. Replacing it by $V_m$ therefore costs at most a negligible error plus $C(t+\epsilon(r-s_\epsilon))$, since $|x|G(x)$ is bounded near zero. This proves (5).

## 3. A continuation estimate uniform in the distance

Use the two zero germs at $v=a$ as in [Section 4 of the fixed-region proof](first-contact-with-weak-obstacles.md). The horizontal coordinates are $z_o$ near $z_*$ and $z_i$ near $a$, with negligible errors by the simple-root equations. Indeed for the outer graph follow the reference root $b^2/v$ from $v=b$ to $a$, using the physical zero arc and then the identity theorem. The inner graph starts near $a^2/v$. All the needed products near these fixed compact paths have negligible errors by the preceding estimates.

For clarity we write the system again. Use $z$ as the outer coordinate, $I$ as the inner coordinate and $v$ as their common second coordinate. Write
$$
 P(U,z_o)=\Phi(U,a)-\Phi(a,a),\quad I(z_o)=z_i,\quad v(z_o)=a,\qquad
    (\mathcal J_I P)(U)=\int_a^U (P(w)-P(I))\,dw .
$$
Continue by
$$
 \begin{aligned}
 P_z&=-p v'\mathcal J_I P,\\
 P_U(I,z) I'+p\big((\mathcal J_I P)(z)-(\mathcal J_I P)(I)\big)v'
                     &=P_U(z,z),\\
 P(z,z)-P(I,z)&=0 .
 \end{aligned}                                                     \tag{7}
$$
The first two lines are the differential equations. Indeed near the starting point $P(U,z)=\Phi(U,v(z))-\Phi(a,v(z))$. The mixed equation and $\Phi(I,v)=0$ then give the first line, and differentiation of the last gives the second. The outer root has nonzero derivative in $v$ near the starting point, so $z$ is a valid parameter there. This time use the **positive rows $1,20$** of the middle line for the derivatives. The last identity holds initially as germs on all four rows and so persists while the system continues. It is important to subtract both endpoints in the middle line.

Take the short path from $z_o$ to $z_*$, then the real segment to $s_\epsilon$. For the horizontal variable $U$ use a fixed-width narrow rectangle from just below $a$ to $\tau r$ with $\lambda^2<\tau<1$, joined to a thin rectangle continuing to just beyond $s_\epsilon$. Up to $s_0$ the second rectangle may have width $c e^{-r}$, then narrow it further so the norm of $H$ on the last part is $O(\epsilon)$ by (5). In doing this use overlapping rectangles with an overlap still before $s_0$ and a sufficiently small width on the final rectangle. Along the first part the bounds of (5) remain valid. The primitives from $a$ of $H$ are uniformly
$$
           O(e^{-r}\epsilon)+\text{negligible error}.              \tag{8}
$$
Indeed after the initial part the remaining path length is $O(e^{-r})$. It will be more useful below to bound these primitives **before** reaching the narrow tip, where they are negligible. Use the uniform norm of functions holomorphic inside these domains and continuous on the closure. As in the earlier proof, local existence follows by contraction on short parameter disks whenever $z,I$ are interior and the two-row matrix is invertible. The same evolution restricted to the shorter domain is closed as long as both coordinates lie there.

The reference coordinates and the error we will estimate are
$$
 \begin{aligned}
    v_0(z)&=b^2/z,\qquad I_0(z)=\lambda^2 z,\qquad
    P^0(U,v)=\Phi^0(U,v)-\Phi^0(a,v),\\
    F(U,z)&=P(U,z)-P^0(U,v(z))-H(U)+H(a).
 \end{aligned}
$$
Write $I_*=a^2/v$ for the reference inner zero at the current $v$. The equation for $F$ is
$$
 F_z=-p v'\left(
        \mathcal J_I F+\mathcal J_I H
          +(U-a)\big(\Phi^0(I_*,v)-\Phi^0(I,v)\big)\right).       \tag{9}
$$
In particular $F(\cdot,z_o)=0$. We use below
$$
       \Delta=|I-I_0(z)|/|z|+|z||v-v_0(z)|,\qquad
       A(z)=\max_{m=1,20}|z|^{-m}\sup_U|F_m(U,z)|
$$
and later the ordinary uniform norm on all four rows. At the reference positions the two columns in the derivative matrix are $\Phi_z^0(I_0,v_0)$ and $\Phi_v^0(I_0,v_0)-\Phi_v^0(z,v_0)$. Multiply row $m$ by $z^{-m}$ and columns by $z,1/z$ respectively. The resulting positive-row matrix is constant and invertible. Indeed, putting
$$
         a_m=q_{m,a}(\lambda/b)^m,\qquad b_m=q_{m,b}b^{-m},
$$
its row is
$$
                      \left(\frac{a}{2\lambda^2}a_m,\
                             \frac{a\,a_m-b\,b_m}{2b^2}\right).
                                                                    \tag{10}
$$
The ratios $a_m/b_m$ have opposite signs by (2). The same scaling applies to the two-variable equation $\Phi^0(z,v)-\Phi^0(I,v)=0$ with the opposite matrix sign. Its scaled expression depends only on $I/z,zv$, with uniformly bounded derivatives in a fixed neighborhood of the reference. Consequently the last line of (7) gives, as long as $\Delta$ stays sufficiently small,
$$
             \Delta\le C\left(A(z)+
                 \max_{m=1,20}|z|^{-m}|H_m(z)-H_m(I)|\right).     \tag{11}
$$

### Before the last segment

On the horizontal domain ending just past $s_0$, keep a margin $c e^{-r}$ at the parameter path and a fixed margin at the $I$ values. On this domain $\mathcal J_I H$ is negligible since its path lengths are $O(r)$ and $H$ is negligible there. The following estimates hold uniformly up to $s_0$:
$$
              \Delta,\quad \|F\|,\quad
           |I'-I_0'|+|z|^2 |v'-v_0'|\quad\text{are negligible}.   \tag{12}
$$

Here are the details. Initially keep $\Delta$ and $\|F\|$ below $e^{-3r}$ and the total variation of $v$ below $2a+1$. The initial values satisfy the strict bounds. Since $|z|$ increases along the real part of the path, weighting row $m>0$ by $|z|^{-m}$ after integrating (9) does not increase its earlier weighted norms. On the initial short segment the corresponding ratios are bounded by a constant. Also
$$
    |z|^{-m}|\Phi_m^0(I_*,v)-\Phi_m^0(I,v)|\le C\Delta
$$
by the same scaled variables. By (9), (11) and the $O(r)$ primitive lengths,
$$
       A(z)\le \text{negligible error}
                   +C r\int_{z_o}^z A(\zeta)|dv(\zeta)|.
$$
The integrals with absolute differentials are along the chosen path. Gronwall costs at most $\exp(Cr)$, proving negligible $A$ and $\Delta$. For the negative rows the same scaled radial formula gives a bound $C|z|^m\Delta$ on the reference difference. Apply (9) to these rows without scaling, again at cost $\exp(Cr)$. This proves negligible $\|F\|$.

To check the derivative equation, Cauchy's bound on the shorter domain costs at most $C e^r$ on $F_U,H'$. All reference factors and their first two derivatives at $I,z$ are bounded by fixed powers of $r$ in the scaled neighborhood. Thus the scaled matrix differs negligibly from (10). For its second column use the exact reference identity
$$
 p\!\int_I^z\big(P^0(w,v)-P^0(I,v)\big)\,dw
      =\Phi_v^0(I,v)-\Phi_v^0(z,v)-p(z-I)\Phi^0(I,v).
$$
The final term vanishes at the reference and is negligible under the present bounds. Applying the scaled inverse gives the derivative estimates in (12), since the reference derivatives are $I_0'=\lambda^2$, $v_0'=-b^2/z^2$. This improves the initial bounds, including variation, so the evolution continues to $s_0$. This is a continuity argument for each fixed configuration. The domains have positive widths and the estimates prevent loss of invertibility or approach to a domain edge.

We need the value of $F$ at $s_0$ also on the longer domain, including the narrow tip. With $I,v$ already found, solve (9) there. On restriction to the shorter domain it gives the same solution. A direct Gronwall estimate on (8) could lose the factor $e^{-r}$. Instead, on the additional tip subtract the integral through $s_0$ from each primitive in (9). The remaining integration is over length $O(e^{-r})$, and all terms at $I$ and on the initial segment are already controlled by (12). Thus on the tip the sup norm $A_{\rm tip}$ of all rows satisfies
$$
 A_{\rm tip}(z)\le \text{negligible error}+C e^{-r}\epsilon+
            C e^{-r}\int_{z_o}^z A_{\rm tip}(\zeta)|dv(\zeta)|.
$$
Here the term with $\Phi^0(I_*,v)-\Phi^0(I,v)$ is negligible on the whole domain. The bound uses horizontal paths through $s_0$ to the tip, with any required vertical displacement also $O(e^{-r})$. Consequently $\|F(\cdot,s_0)\|=O(e^{-r}\epsilon)$ on the full domain.


### The last segment

We show that throughout $s_0\le z\le s_\epsilon$,
$$
       |I-I_0|\le C\epsilon,\qquad |v-v_0|\le C\epsilon/r^2,
                     \qquad \|F\|\le C r^{-139}.                  \tag{13}
$$
Initially keep each of $\Delta,\|F\|$ and the variation of $v$ since $s_0$ below $r^{-80}$. The argument above gives strict inequalities at $s_0$. In this range $I$ is in the wide part of the horizontal domain with fixed margin.

The scaled matrix in (7) is (10) plus $o(1)$. For the first column apply Cauchy's estimate at $I$ to $F$ and $H$. For the second, use the integral identity following (12). In row $m>0$, the extra term involving $\Phi_m^0(I,v)$ costs $O(\Delta)$ after scaling. The primitives of $F,H$ cost at most $Cr(r^{-80}+\epsilon)$ before scaling. We need a different estimate for the derivative on the right of (7), since the margin near $s_\epsilon$ can be arbitrarily small.

Differentiate (9) at a **fixed** horizontal point $U$ of the last segment. This gives
$$
 \partial_z F_U(U,z)=-p v'\big(F(U,z)-F(I,z)+H(U)-H(I)
                             +\Phi^0(I_*,v)-\Phi^0(I,v)\big).
$$
Integrate from $z_o$ before setting $U=z$. On the path to $s_0$ the integrand in parentheses is $O(\epsilon)$ by (5), (12) and the tip estimate, and the variation of $v$ is bounded. Afterwards it is $O(r^{-80}+\epsilon+r^{20}r^{-80})$ with variation at most $r^{-80}$. Thus $F_U(z,z)=O(\epsilon)$. In positive row $m$ the reference derivative at $(z,v)$ is $O(r^{m-1})$. Applying the scaled inverse in (7) now gives
$$
                     |I'|+r^2|v'|\le C(1+|H'(z)|).
$$
Its integral is $O(\epsilon)$ by (5). This improves the variation bound, gives the first two bounds of (13) by (12) and the segment length, and implies $\Delta=O(\epsilon/r)$. Finally (9) gives
$$
 \|F\|\le C e^{-r}\epsilon+
            C r\big(r^{-80}+\epsilon+r^{20}r^{-80}\big) r^{-80}
                   =O(r^{-139}).
$$
All estimates improve the initial bounds. For each configuration the endpoint is still interior to the horizontal domain. This proves continuation through $s_\epsilon$ and (13).

## 4. The two conjugate rows and the plane-wave conclusion

At $z=s_\epsilon$, (5), (7) and (13) give
$$
          \Phi^0(z,v)-\Phi^0(I,v)
                    =\tfrac12\epsilon V+O(r^{-139}).             \tag{14}
$$
Indeed $H(I)$ is negligible. At the reference coordinates the left side vanishes. In row $m=-j$, $j=1,20$, its magnitude is at most $C r^{-j}\Delta$ by the scaled formula for the reference. Dividing by $\epsilon=r^{-100}$ yields
$$
                  |Z_1(r)|=O(r^{-2}),\qquad
                  |Z_{20}(r)|=O(r^{-21}).                        \tag{15}
$$
These estimates cannot hold together as $r\to\infty$. To see this, use the fixed-order [Bessel expansions](https://dlmf.nist.gov/10.17) with constant real phases $\varphi_j$,
$$
 \sqrt{\pi r/2}\, Z_j(r)
        =\cos(r-\varphi_j)-\frac{4j^2-1}{8r}\sin(r-\varphi_j)
                            +O(r^{-2}).
$$
Both left sides would be $o(1/r)$. Both cosines would tend to zero, forcing $\varphi_1-\varphi_{20}$ to be an integer multiple of $\pi$. Adjust the sign in the second expansion accordingly and subtract. Since the two coefficients of $1/r$ differ, the common sine would also tend to zero. This contradiction proves the local statement.

To prove the plane-wave theorem, suppose there are exact matches violating the conclusion with $D\to\infty$, $r,M\to\infty$ and both graphs tending to the reference. For each fixed $d>0$, a subsequence with $r\ge dM$ is excluded by the [growing disk theorem](perturbations-on-a-growing-disk.md), since then (1) implies its capacity bound for all sufficiently late terms. Thus $r=o(M)$.

Write $B_{\rm wt}=\sqrt{1+\min(r_+,M)}$ temporarily for the weight in (1). Use the notation of equations (14)–(17) of that proof. The plane wave plus the radiation from $A_R$ alone is $V_j$, the return operator through $A_R$ is $T$, and $E_j=V_j+T w_j^0-p_j^0$. For an exact match the total normal traces on $A_R$ agree by exterior uniqueness, so its outgoing contribution is the same for both choices of wall. Removing $A_R$ leaves the two local problems with common regular input
$$
          I_j=V_j+T(w_j+R^+\sigma_j)
                  =p_j^0+E_j+T(w_j-w_j^0+R^+\sigma_j).
$$
Their outgoing corrections agree in the common exterior by subtraction and continuation. These inputs are regular on the disk of radius $R/3$, which contains the sets required in (3) for large $R$.

The estimates just cited give
$$
 \begin{aligned}
  \|I_j-p_j^0\|_{C(\overline B_{2r})}
      &\le \|E_j\|_{C(\overline B_{2r})}+C\big((A/M)^M+B_{\rm wt} t\big),\\
  1+\max_j\|I_j\|_{C(\{\operatorname{dist}(x,C_R)<20\})}
      &\le C B_{\rm wt} .
 \end{aligned}
$$
For the second line use the bound there for $V_j$ on the support neighborhood and the uniform return estimates. Since $r=o(M)$, the estimate on $E_j$ on a disk of radius $\theta M$ for sufficiently small fixed $\theta>0$ makes the first term negligible. Condition (1) with $D\to\infty$ does the same for $B_{\rm wt} t$. This contradicts the local statement and proves the theorem.

**What worked.** The two positive orders control the motion of the zeros after rescaling. The two negative orders then force incompatible radial estimates. Separating the very short interval where the derivative can be large keeps the error in (14) small even after division by $\epsilon$. The [checks](check_moving_contact.py) verify the change of scale, the reference matrix and the powers used at the endpoint.

**Limit.** The smallness condition (1) is essential to the estimates given here. The proof still requires a specific pair of limiting circular fields and, in the far range, a hypothesis on the first unprepared angular orders. It gives no general exclusion of equal patterns for arbitrary obstacles.

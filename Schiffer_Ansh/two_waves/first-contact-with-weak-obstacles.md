# The nearest weak obstacle prevents an exact two-wave match

The [component count](component-count-on-a-complete-ring.md) left the possibility of very many tiny components around a complete circle. Here we exclude the whole collection, with **no bound on the number, no condition on angles and no requirement to lie near a curve**. The added material must remain in a fixed bounded region away from the center and have capacity tending to zero. The proof will only use convergence of the background fields, with no required rate.

## 1. Setting and result

Work in the plane at $k=1$. Use the [circular crossing](two-prescribed-annulus.md) with inner and outer radii $a,b$ and orders $1,20$. Write
$$
 p_j^0=(c_j+i s_j)J_j(\rho)e^{ij\theta},\quad
 w_j^0=-i s_j H_j^{(1)}(\rho)e^{ij\theta},\quad
 U_j^*=p_j^0+w_j^0=Z_j(\rho)e^{ij\theta}\quad(j=1,20).
$$
Here $Z_j=c_jJ_j+s_jY_j$ vanishes at $a,b$, with simple zeros. Write $q_{j,d}=Z_j'(d)$. The crossing gives
$$
            q_{1,a}/q_{1,b}>0,\qquad q_{20,a}/q_{20,b}<0.          \tag{1}
$$

Consider a sequence of sound-soft pairs $K\cup C,W\cup C$ with central walls converging to the circles in $C^2$ radial graphs. At every step $C$ is a **nonempty** collection of common obstacle components, with the usual $C^2$ boundaries, positive separation, and connected exteriors. Assume
$$
  \overline C\subset\{L\le |x|\le L_1\},\qquad
  b^2/a<L<L_1<\infty,\qquad
  t=\min_{h=1\ {\rm a.e.\ on}\ C}\|h\|_{H^1(\mathbb R^2)}^2\longrightarrow0.
$$
Suppose, after a subsequence, that
$$
           r_C=\min_{\overline C}|x|\longrightarrow r,\qquad
                       |Z_1(r)|+|Z_{20}(r)|>0.                   \tag{2}
$$
Let two regular Helmholtz inputs on a fixed disk larger than $\overline B_{L_1}$ converge on that disk to $p_j^0$ for $j=1,20$.

**Theorem.** The outgoing corrections for the two obstacles cannot agree outside both for both inputs along this sequence.

**Consequence for plane waves.** Keep the distant array of the [calibrated two-plane-wave construction](adding-weak-obstacles-to-two-calibrated-waves.md). Add the above collection between the central walls and the distant array, outside $\overline B_L$. The two prescribed plane waves distinguish the resulting obstacles for all sufficiently late configurations. This holds also along sequences allowing $C$ to be empty, by the original bound in the empty case. In fact one can choose $L$ sufficiently large that (2) holds automatically for every subsequential limiting radius in $[L,L_1]$. Section 5 verifies these statements.

The proof works at the point nearest the center. A small amount of the potential of $C$ gives a fixed change in one complex coordinate of the field there. The two zero walls would have to absorb that change by variations of just two scalar coordinates. Equation (1) makes the required vector identity impossible.

## 2. Following the potential to the first component

Let $h$ be the minimizer defining $t$, and $\mu=(-\Delta+1)h$. It is a positive measure of mass $t$ supported on $\overline C$, as in [the complete ring proof, Section 2](weak-obstacles-around-a-complete-ring.md). Write
$$
       G(x)=\frac{1}{2\pi}K_0(|x|),\qquad h=G*\mu ,
$$
where $K_0$ is the modified Bessel function. The kernel is positive and decreasing in radius, with [expansion](https://dlmf.nist.gov/10.31#E2) $G(x)=-(2\pi)^{-1}\log|x|+O(1)$ near zero. Positivity and decrease also follow by integration of the positive heat kernel against $e^{-s}\,ds$. The minimizer equals one on $C$ and is continuous up to each boundary from the exterior by the Dirichlet equation there.

We need the source estimate with an extra logarithmic weight. If $Qf$ denotes the outgoing wave due to $C$ alone at input $f$ on a fixed neighborhood, write $Qf=R^+\rho_f$ with $R^+$ convolution by $(i/4)H_0^{(1)}$. For any $x$ outside $\overline C$ in a fixed bounded disk,
$$
      \int G(x-y)\,d|\rho_f+f\mu|(y)\le C_0t\|f\|_{C^2}.          \tag{3}
$$
The constant is independent of the distance to the components. The $C^2$ norm is on a fixed larger neighborhood of their possible locations, away from the central obstacles.

Here are the details of this refinement of [the total variation estimate](component-count-on-a-complete-ring.md). In that proof $P$ is the $H^1$ projection giving the minimum-norm extension of values on $C$, and
$$
 u+P T_0 u=-Pf,\quad \rho_f=(-\Delta+1)u,\qquad
               \|(-\Delta+1)T_0u\|_2\le C_0 t\|f\|_{C^2}.
$$
Here $T_0$ is the cutoff difference of the outgoing and modified resolvents applied to $(-\Delta+1)u$. The proof uses compact support in a fixed region and the capacity, independently of ring geometry. For tests bounded by $G(x-\cdot)$ on $\overline C$, the same bound holds for $Pg$ throughout the plane up to a fixed factor for complex tests. Indeed regularize the point source at $x$ by nonnegative smooth unit masses in ever smaller balls missing $\overline C$. The resulting positive potentials converge uniformly on $\overline C$. Multiply by $1+\epsilon$ to dominate the test there. The positive-part comparison for the projection with this supersolution gives the desired bound by taking limits. Apply it to both signs of both real components.

Now pair against $Pg$ as in the proof of (4) in the count argument. The terms in the error are the pairings of $Pg$ against $2\nabla f\cdot\nabla h+h\Delta f$ and $(-\Delta+1)T_0u$. On the fixed cutoff region the norms of $G(x-\cdot)$ in $L^4$ and $L^2$ are uniformly bounded, and $\|\nabla h\|_{4/3}+\|h\|_2\le C_0 t$. This proves (3) by duality, since for each such $x$ the weight is smooth near the compact support. We also use $\|\rho_f\|_{\rm TV}=O(t)$ for bounded inputs.

Suppose there is a match for both inputs. Write the total field of the smaller obstacle as the regular input plus the central correction $w_j$ and the added correction $R^+\rho_j$. The input to the center includes $R^+\rho_j$ and the input $f_j$ to $C$ includes $w_j$. On a fixed disk of radius $L'$ with $b^2/a<L'<L$, the central inputs converge to $p_j^0$ and $f_j\to U_j^*$ in $C^2$ in a fixed neighborhood of the possible locations of $C$. Indeed (7) and (9) in [the calibrated array proof](adding-weak-obstacles-to-two-calibrated-waves.md), with no distant operator and with the prescribed regular inputs in place of $V_j$, give this by a contraction of norm $O(t)$ on the returned input. The outgoing waves $w_j$ converge to $w_j^0$ away from the inner circle. The full fields vanish also on $\partial W$ by exterior uniqueness. As explained in [Section 2 of the count proof](component-count-on-a-complete-ring.md), both $w_j$ continue through the inner wall to a fixed radius $h_*<a$ and converge there in the sum of absolute angular coefficients. This uses the separate continuation argument for each order.

Rotate so a nearest point of $\overline C$ is the positive real number $r_C$. Multiply row $j$ by the compensating unit phase so its limit is still $Z_j(\rho)e^{ij\theta}$. Fix a small number $0<\epsilon<1$, independent of the sequence, and let $s_\epsilon$ be the first point on the positive ray with $h(s_\epsilon)=\epsilon$. It exists before $r_C$, since $h=o(1)$ on compact subintervals of $[0,r)$ and $h(r_C)=1$. We have $s_\epsilon\to r$. The following estimates use constants independent of small $\epsilon$, with sequence limits always taken first.

## 3. The horizontal trace

Use independent complex variables $z=x_1+ix_2$, $v=x_1-ix_2$ and the column $\Phi$ of the two total fields and their physical conjugates, in row order $m=1,-1,20,-20$. Then
$$
 \Phi_{zv}=-p\Phi,\quad p=1/4,\qquad
 \Phi_m^0(z,v)=\left(\frac{z}{\sqrt{zv}}\right)^m Z_{|m|}(\sqrt{zv}).
$$
Use branches near the positive axes. Choose the horizontal trace $v=a$ and put
$$
         H(z)=\Phi(z,a)-\Phi^0(z,a),\qquad
                 V_m=Z_{|m|}(r).
$$
On every compact interval of the positive axis strictly between $h_*$ and $r$, $H$ converges to zero on a complex neighborhood, after slightly increasing $h_*$ if necessary. Also for any fixed $d$ with $a<d<r$,
$$
 \begin{aligned}
     H(s_\epsilon)&=-\tfrac12\epsilon V+o(1),\\
     \sup_{d\le s\le s_\epsilon}|H(s)|
                  +\int_d^{s_\epsilon}|H'(s)|\,ds&\le C_0\epsilon+o(1).
 \end{aligned}                                                     \tag{4}
$$
We justify both the coefficient $1/2$ and the derivative estimate.

The regular input and $w_j$ alone give an $o(1)$ error with first derivatives on a neighborhood of this whole segment. To see the product continuation use [formula (6) of the comparison proof](finite-data-for-nested-matches.md) on a thin physical sector from just below $a$ to just above $r$. For these two parts there are no sources in the sector. Interior convergence for the regular input and the continued outgoing series gives the required uniform convergence. In the added part the horizontal kernel from a source at $y$ is, with $D=(z-y)(a-\bar y)$,
$$
       -\frac{1}{4\pi}J_0(\sqrt D)
                \big(\log(z-y)+\log(a-\bar y)\big)+B(D),          \tag{5}
$$
where $B$ is entire by the [order-zero series](https://dlmf.nist.gov/10.8#E2). In the conjugate rows only the entire part changes. The logarithms start with real sum at $z=a$ and continue along the segment. Their imaginary sum stays bounded, since the argument change on a straight segment avoiding a point is bounded by $\pi$. The corresponding germs agree with the physical determination near $a$.

For real $z$ on the segment the difference of (5) and $G(z-y)/2$ is bounded uniformly over all possible sources. Indeed $J_0(\sqrt D)=1+O(|z-y|)$ near $z=y$ and $|a-\bar y|$ stays away from zero. Integrating the bounded difference costs $O(t)$. Apply (3) to replace $\rho_j$ by $-f_j\mu$ in the remaining integral, then use $f_j\to U_j^*$. At $s_\epsilon$ the positive weights $G(s_\epsilon-y)d\mu(y)$ have mass $\epsilon$ and their mass away from any neighborhood of $r$ tends to zero. This gives the first line of (4) and the supremum bound follows similarly.

Differentiating (5) costs at most $C_0(1+1/|s-y|)$ for real $s$. Uniformly for $d\le s\le s_\epsilon$ and $|y|\ge r_C$,
$$
                |s-y|\ge c_0\big(s_\epsilon-s+|s_\epsilon-y|\big).
$$
Indeed $|s-y|\ge |y|-s\ge s_\epsilon-s$ and the triangle inequality supplies the other term. Thus the integrated cost is at most $C_0(1+G(s_\epsilon-y))$. Use (3), the bound for $\|\rho_j\|_{\rm TV}$ and $h(s_\epsilon)=\epsilon$ to prove the second line of (4). On compact pieces before $r$, the source kernels extend with uniform bounds on fixed small disks in $z$, since the sources stay a fixed distance away. This proves the compact convergence as well.

## 4. Continuing the two zeros with one common coordinate

Set $z_*=b^2/a$ and $\lambda=a/b$. At $v=a$ the reference outer and inner zeros in the horizontal variable are $z_*$ and $a$. For the actual fields there are two common zero germs through points $z_o\to z_*$ and $z_i\to a$, at the same $v=a$. For clarity, follow the outer zero from $v=b$ to $v=a$ near $z=b^2/v$ and the inner zero near $z=a^2/v$ for $v$ close to $a$. The products are available in a narrow sector by the continued central corrections and the regular inputs on $B_{L'}$. The first row has a simple horizontal zero all along the respective reference graphs. The nearby simple root is common to every row since on each physical wall arc it agrees with the zero there, and holomorphic uniqueness propagates this identity. The outer root has nonzero derivative in $v$ at the starting point in our argument, so one may take its horizontal coordinate $z$ as parameter.

The reference zeros with the same vertical coordinate are
$$
                      v_0(z)=b^2/z,\qquad I_0(z)=\lambda^2 z .
$$
We will continue from $z_o$ to $s_\epsilon$ via the short segment to $z_*$ and then along the real axis. We do **not** require the vertical trace to be known inside the inner obstacle. To construct its needed differences, take the fixed horizontal anchor $a$ and start with
$$
         I(z_o)=z_i,\quad v(z_o)=a,\quad
         P(U,z_o)=\Phi(U,a)-\Phi(a,a).
$$
The horizontal variable $U$ ranges over a neighborhood of the real segment from just below $a$ to $s_\epsilon$. Near the initial value, $P(U,z)=\Phi(U,v(z))-\Phi(a,v(z))$. For a vector function $P$ define
$$
              (\mathcal J_I P)(U)=\int_a^U (P(w)-P(I))\,dw .
$$
The mixed equation and the two zeros give
$$
 \begin{aligned}
     P_z&=-p v'\mathcal J_I P,\\
     P_U(I,z) I'+p\big((\mathcal J_I P)(z)-(\mathcal J_I P)(I)\big)v'&=P_U(z,z),\\
     P(z,z)-P(I,z)&=0 .
 \end{aligned}                                                     \tag{6}
$$
In the middle line $P_U$ is the derivative in the first variable only. Differentiating the last line along the path gives this middle equation. In particular the difference of primitives is the integral from $I$ to $z$, since $P$ varies at **both** endpoints. Use just the first two rows of the middle line to solve for $I',v'$.

For the reference,
$$
               P^0(U,v)=\Phi^0(U,v)-\Phi^0(a,v).
$$
At $I=I_0(z)$ and $v=v_0(z)$ the two matrix columns in (6) are
$$
         \Phi_z^0(I,v),\qquad
               \Phi_v^0(I,v)-\Phi_v^0(z,v).
$$
The first is a nonzero scalar multiple of $(q_{|m|,a}(I/a)^m)_m$. The second is a linear combination of this vector and $(q_{|m|,b}(z/b)^m)_m$ with nonzero second coefficient. The restrictions to rows $1,-1$ are independent since $(I/a)/(z/b)=\lambda\ne1$. Thus the inverse is bounded on the whole reference segment, including its endpoint $r$.

Here are details of continuation and of the error near the endpoint. They are needed because $H'$ can be very large. Take a fixed thin neighborhood of the real interval from just below $a$ to just above $\max(z_*,\lambda^2 r)$, strictly short of $r$. Include the initial short segment and leave a fixed interior margin about all the reference $I_0$ values. Extend this horizontal neighborhood by a thin tube along the real axis through $s_\epsilon$, shrinking its width as needed for each configuration. One may use the union of two overlapping thin rectangles, both meeting the real axis. On it $H$ is holomorphic and continuous up to the boundary, with norm $O(\epsilon)+o(1)$ by (4) and a sufficiently small choice of tube width. Use the uniform norm for $P$ on its closure. All integration paths for $\mathcal J_I$ have bounded length. Evaluation and first derivatives at $I$ have uniform bounds by the fixed interior margin. Evaluation of $P_U$ at a moving point of the narrow tube may have a bound depending on the configuration.

For each configuration (6), using two rows for the derivatives, is a holomorphic ordinary differential equation on this function space as long as the matrix stays invertible and the points are interior. This follows by integration on short parameter disks and contraction since the evaluations and primitives are bounded there and locally Lipschitz. The true germs supply the starting solution. In particular the last line of (6) persists in **all four rows** by the identity theorem, even after the original vertical variables leave their known domain.

On a fixed initial segment ending at $r-\eta$, for any sufficiently small fixed $\eta>0$, the solution converges to the reference there, with $P$ differing from $P^0(\cdot,v)$ by $O_\eta(\epsilon)+o(1)$ on the whole tube and by $o(1)$ on fixed compact horizontal subintervals strictly before $r$. Indeed on a fixed shorter rectangle containing the parameter path up to $r-\eta$ and all corresponding $I$ values with margin, (6) is closed under restriction and ordinary continuous dependence applies, by (4). If the moving tube is narrower than this rectangle, first solve on the rectangle, where the initial data are available independently. The solutions agree on restriction to a common smaller patch containing the path and the $I$ values, by uniqueness. On the rest of the tube the first line of (6) is a bounded linear evolution with known scalar $v'$ and point $I$. In particular, throughout this initial segment one has the more precise formula
$$
 P(U,z)=P^0(U,v(z))+H(U)-H(a)+o(1)
                     \qquad\text{uniformly in }U.                 \tag{7}
$$
To verify uniformity, the primitive of $H$ from $a$ to $U$ is uniformly $o(1)$. To see this split at any fixed distance before $r$, then let that distance go to zero using the bounded norm and short remaining paths. Take the shrinking tube widths tending to zero. Also $H(I)=o(1)$ uniformly. Subtract the reference evolution with point $a^2/v(z)$ from the first line of (6). On the shorter rectangle $I-a^2/v(z)=o(1)$. After subtracting $H-H(a)$ the remaining forcing is $o(1)$ by the primitive estimate. Integration with the bounded $v'$ on this initial path proves (7) by Gronwall's inequality. The same reasoning applies to any fixed compact initial segment.

Take $\eta=\epsilon$ and let the sequence index tend to infinity with this number fixed. We may assume $s_\epsilon\in(r-\epsilon,r+\epsilon)$. In the following estimates the constants are independent of small $\epsilon$ for all sufficiently late configurations, where the threshold can depend on $\epsilon$. At the start $r-\epsilon$ of the last segment the full state differs from the corresponding reference by $O(\epsilon)$ by (4) and (7). Along the initial segment the total variation of $v$ stays bounded by a fixed constant, since for each fixed $\epsilon$ the derivatives converge there to those of $v_0$ and the reference has bounded length even up to $r$. The full norm of $P$ there is bounded independently of small $\epsilon$, by the first line of (6) or (7).

On the last segment, as long as the state stays in a small fixed neighborhood of the reference at $r$, the inverse stays bounded. To see this use the uniform margin for $I$, bounded path lengths and the closeness of $z$ to $r$ in evaluating the primitive. Differentiation of the first line of (6) at fixed $U$ gives
$$
          \partial_z P_U(U,z)=-p v'(z)\big(P(U,z)-P(I,z)\big).
$$
Thus, until the variation of $v$ on the last segment reaches one,
$$
              |P_U(z,z)|\le C_0+|H'(z)| .
$$
This follows by integrating from $z_o$ with the first argument fixed at the desired terminal point $z$, using the bounded initial variation just established. Consequently the middle line of (6) gives
$$
          |I'|+|v'|\le C_0(1+|H'(z)|).
$$
By (4) the total change, measured by integrating absolute derivatives, of $I,v,P$ on the last segment is $O(\epsilon)+o(1)$. This closes the neighborhood and variation bounds for small $\epsilon$. For each fixed configuration the path lies a positive distance inside the tube, so the usual local existence argument continues the solution to the endpoint. In particular
$$
                 I-I_0(z)=O(\epsilon),\qquad
                 v-v_0(z)=O(\epsilon)
$$
there and on the last segment. Subtracting the reference evolution at the current $v$ as in (7), the derivative of $P-P^0(\cdot,v)$ on this segment is bounded in norm by
$$
        C_0 |v'|\big(\|P-P^0(\cdot,v)\|+|I-a^2/v|\big)
                    \le C_0\epsilon |v'|.
$$
Here $P^0$ has bounded first derivatives on the fixed compact coordinate ranges. The integral is $O(\epsilon^2)$. We conclude that (7) at $s_\epsilon$ has error $O(\epsilon^2)+o(1)$, with the constant in the quadratic term independent of $\epsilon$.

## 5. Contradiction and application

At $z=s_\epsilon$, subtract the two values of (7) using the last identity of (6). Since $I$ stays in a compact horizontal neighborhood strictly before $r$, $H(I)=o(1)$. By (4) we obtain
$$
       \Phi^0(z,v)-\Phi^0(I,v)
                       =\tfrac12\epsilon V+O(\epsilon^2)+o(1).
$$
Taylor expansion at $v=v_0(z)$ and $I=I_0(z)$ has zero constant term. Its linear part belongs to the span of the two reference columns in (6). Let the sequence index tend to infinity first, then divide the distance to this span by $\epsilon$ and let $\epsilon\downarrow0$. Since the columns stay independent, the resulting condition is
$$
       V\in\operatorname{span}_{\mathbb C}
         \left\{\big(q_{|m|,b}(r/b)^m\big)_m,\
                       \big(q_{|m|,a}(\lambda r/b)^m\big)_m\right\}.
                                                                    \tag{8}
$$
In particular with $z_1=b/r<\lambda$ there must exist constants $X,Y$ satisfying
$$
       q_{j,b}X-q_{j,a}\lambda^{\pm j}Y=z_1^{\pm j} Z_j(r),
                         \qquad j=1,20 .
$$
Eliminating $Z_j(r)$ gives
$$
          X=\frac{q_{j,a}}{q_{j,b}}
                \frac{\lambda^j-z_1^{2j}\lambda^{-j}}{1-z_1^{2j}}Y .
$$
The fraction is positive for both $j$. Equation (1) forces $X=Y=0$, contradicting (2). This proves the theorem.

For the physical application, take the distant disks and the prescribed traveling waves of [the calibrated array proof](adding-weak-obstacles-to-two-calibrated-waves.md), allowing also (3)–(4) of that proof when $C$ is nonempty. If both complete patterns agree, the outgoing contributions from the distant disks are identical for either central configuration by Green representation and equality of the total normal traces on those disks. Include this common radiation with each plane wave as the regular input for the local pair $K\cup C,W\cup C$. These inputs tend to $p_j^0$ on each fixed disk containing the added region with a margin. Indeed $V_j\to p_j^0$ on fixed disks by the enlargement estimate, and (6), (7), (9) of that proof give bounded central and added Cauchy data and a return from them through the distant disks tending to zero. These bounds only use compact support separated from the center and small capacity for the added obstacles. The local theorem now gives the contradiction. The argument applies to every subsequence with a limiting nearest radius satisfying (2). The assertion with empty collections uses the omitted-order condition as in the original calibration.

Finally there are at most finitely many simultaneous zeros of $Z_1,Z_{20}$ above $b$. Indeed write their large-radius expansions with fixed real phases $\varphi_j$ as
$$
  \sqrt{\pi x/2}\,Z_j(x)=
       \cos(x-\varphi_j)-\frac{4j^2-1}{8x}\sin(x-\varphi_j)+O(x^{-2}).
$$
These are the fixed-order [Bessel expansions](https://dlmf.nist.gov/10.17). An unbounded sequence of common zeros would force the phases to agree modulo $\pi$ by the leading cosines. Adjusting the sign and subtracting the two expansions would then force the common sine to tend to zero as well, since the two coefficients of $1/x$ differ. This is impossible. The remaining zeros on compact intervals are isolated.

**What worked.** The horizontal trace acquires half the physical logarithmic change as the path approaches the nearest component. Using differences at a common vertical coordinate removes the unknown continuation on the other side of the inner wall. The high derivative near the added obstacles has a bounded integral up to the stopping point. This avoids estimating the number of angular modes or the number of obstacles.

**Limit.** The added collection stays in a fixed compact region while its capacity tends to zero. The argument does not yet handle a first contact moving to infinity, and the reference fields must have the two stated circular limits. The proof yields separation without the earlier quantitative error bound. The [checks](check_first_contact.py) test the two differentiated identities and the half-logarithm limit.

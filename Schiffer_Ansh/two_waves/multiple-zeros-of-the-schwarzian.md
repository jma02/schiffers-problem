# Multiple zeros of the Schwarzian for a disk array

The [first-order calculation](two-directions-at-a-disk-center.md) uses two nonparallel directions to show that the Schwarzian derivative of a continued zero arc vanishes at an isolated mark. We compute two more terms. The result now holds for one prescribed traveling plane wave, and two nonparallel waves give an additional order of vanishing.

## 1. Result

Let the true sound-soft obstacle in the plane be any finite nonempty array of disks with disjoint closures. Take a regular analytic arc in the fluid on which the total field for the prescribed wave vanishes. The complex coordinates are $z=x_1+ix_2$ and $w=x_1-ix_2$. Continue the graph $w=f(z)$ of the arc, initially $f(z)=\bar z$ on the arc, through finite locally invertible holomorphic charts. Write
$$
          \mathcal S f=f'''/f'-\tfrac32(f''/f')^2.
$$
Marks are the images of infinity by finite nonempty reduced words of disk reflections, including each disk center, in the coordinate under consideration.

**Theorem.** At any such mark $p_1$ reached by the first coordinate of the graph,
$$
          \mathcal S f(p_1)=(\mathcal S f)'(p_1)=0 .               \tag{1}
$$
If two nonparallel prescribed waves vanish on the arc, also
$$
                             (\mathcal S f)''(p_1)=0.            \tag{2}
$$
The hypotheses on the coordinate charts, and no global parametrization assumption, are as in [Section 1 of the first-order proof](two-directions-at-a-disk-center.md). For a single wave we also prove equality of the radii of the first disks in the two reflection words that lead to the paired marks. Opposite incident directions have at least the conclusion (1).

Thus on a noncircular, nonstraight arc the strip free of centers and other marks proved earlier is available for one wave. On the **full** continued chart, even simple zeros of $\mathcal S f$ are excluded locations for every mark. Two nonparallel waves also exclude zeros of order two. For example, in a fixed comparison $A\cup K,A\cup W$ with $A\cup K$ a disk array, $\overline K\subset W$, $\overline A$ outside $\overline W$ and $W$ a noncircular analytic Jordan domain, the strip depends on $W$ alone. Every inner or exterior center there precludes matching, since matching gives zeros on $\partial W$. No bound on $k$ is needed.

## 2. Keeping track of the sign of the incident wave

Along with a field use its **physical complex conjugate**, continued from the same real arc. The latter has a conjugate scattered part and its incident exponential has the opposite sign. These two zero identities use only one illumination. In particular we do not identify the conjugate scattered field with the outgoing response for the opposite direction. The native trace bounds and the bounds on loop differences in [the disk-array continuation argument](../scratchpad/disk-array-schottky.md) apply to this conjugate by conjugating the determinations and interchanging the two coordinates. The mixed equation and the integral kernels have real coefficients.

Use the [characteristic formula (2) and the pairing of isolated marks](two-directions-at-a-disk-center.md). The two finite word maps $X,Y$ are fractional linear, take infinity to $p_1,p_2=f(p_1)$ in the $z,w$ coordinates respectively, and have nonzero first derivatives in the variable $1/T$ at infinity. If the incident exponential starts with coefficients $(\alpha,\beta)$ in the initial and opposite coordinates of the $X$ word, they are $(ik\bar d/2,ikd/2)$ or the reversed pair. Use $(\alpha',\beta')$ for $Y$. Write
$$
              p=k^2/4,\qquad \alpha\beta=\alpha'\beta'=-p .
$$
For the physical conjugate negate all four coefficients. From [equation (8) there](two-directions-at-a-disk-center.md) for one direction,
$$
             T'=Y^{-1}(f(X(T)))=B T+O(1),\qquad B=\alpha/\alpha'.
                                                                    \tag{3}
$$
In particular $B$ is unchanged by conjugation. When there are two nonparallel directions, $B=1$ and the two words start in the same coordinate. This last assertion follows by comparing the two ratios in (3).

Translate the large variable of each word by its first center. Write the first reflection for $X$ as $c_*+A/(T-c^*)$, and for $Y$ as $d_*+A'/(T'-d^*)$, with $A,A'$ the **squared** radii. Set
$$
             s=T-c^*,\qquad \sigma=(T'-d^*)/B.
$$
On the graph the expansion is
$$
          \sigma=s+L+\frac{D}{s}+\frac{E}{s^2}+\frac{G}{s^3}
                                  +O(s^{-4}).                     \tag{4}
$$
The coefficients are the same for the field and its conjugate, since the graph is the same. In the two-direction case they are the same for both illuminations as well.

## 3. Three terms in the logarithm of the amplitude

We record the computation for the $X$ word. Use its own starting coordinate as the first coordinate, and let $b$ be the starting-coordinate anchor in the characteristic formula minus $c^*$. Set $u=1/\alpha$, so $\beta=-pu$. Work on a closed growing sector $\Re(\alpha s)\ge\delta |s|$ for some fixed $\delta>0$. When the signs of the incident coefficients change, use the corresponding opposite growing sector. The estimates hold on every fixed lift, because the changes of the traces on passing between lifts are smaller than $e^{\epsilon |s|}$ up to constants for each $\epsilon>0$. We take logarithms only of amplitudes that tend to 1, using the branch near 1.

### The first reflection

At $c_*+A/s$ write the first reflected scattered trace as
$$
                    -e^{\alpha T+\beta c_*}h(s).
$$
The calculation below gives
$$
 \begin{aligned}
 \log h(s)={}&\frac{2\beta A}{s}
        +\frac{-\beta A b+2\beta u A}{s^2}\\
    &+\frac{-2\beta u A b+\beta u^2 A(6-pA)}{s^3}
         +O(|s|^{-4}).                                             \tag{5}
 \end{aligned}
$$
To verify it, use [the ray equation (5)](two-directions-at-a-disk-center.md) starting in the translated variable. In the integral set $y=s-s_{\rm old}$ and $x=1/s$. The kernel, including the derivative of the inverted coordinate, becomes
$$
   \sum_{q\ge0}
      \frac{pA x(1-bx)^{q+1}(pA yx)^q}
                 {q!(q+1)!(1-yx)^{q+2}} .                        \tag{6}
$$
Indeed the first argument of $R_v$ is $s-b$, the second is $A/s-A/(s-y)$ and the derivative is $-A/(s-y)^2$. After division by the leading exponential the equation for $h$ is $h$ plus the integral of (6) times $e^{-\alpha y}h(s-y)$, equal to $e^{\beta A/s}$ up to exponentially small error.

Retain terms through degree 3 in $x$ and replace each integrated $y^j$ by $j!u^{j+1}$. This is integration along the forward ray with weight $e^{-\alpha y}$. For example (6) starts with
$$
        pA x+pA\big(2y-b+pAy/2\big)x^2 .
$$
The coefficient of $x^i$ on the integral side uses only the coefficients of $h$ through degree $i-1$. The first two coefficients of $h$ after the constant 1 are
$$
        2\beta A,\qquad
            2\beta^2 A^2-\beta A b+2\beta u A .
$$
Carrying out the third step and taking the logarithm gives (5). The [exact calculation](check_schwarzian_orders.py) implements these three substitutions.

For the error estimate one can take the terminal path radial in $s$. The earlier half gives an exponentially small error by the weighted estimate from the first-order proof. On the last half $|yx|\le1/2$. In (6) the tail $q\ge3$ is bounded by $C|x|^4(1+|y|)^3$ there, since $|yx|$ is bounded and the series has factorial denominators. Expanding the remaining rational factors to the indicated order costs $O(|x|^4)$ times a fixed polynomial in $|y|$. The exponential weight makes these bounds integrable with constants uniform on the sector. Starting from $h=O(1)$, substitution therefore proves successive remainders through $O(|s|^{-4})$, since the integral gains one order. This justifies the polynomial calculation without assuming an asymptotic expansion in advance.

### Each finite step

The two terminal contributions in the characteristic formula are each a trace plus its associated integral. Consider a trace $H$ evaluated at a finite word point
$$
        Z(s)=Z_0+a_1/s+a_2/s^2+O(s^{-3}),
$$
whose leading form is a constant times $e^{\alpha s}(1+h_1/s+O(s^{-2}))$. Call the other coordinate $V(s)$, also analytic at infinity with finite value, and denote its anchor by $V_0$. Dividing the sum of this trace and its integral by the trace gives
$$
        1+\beta (V(s)-V_0)\big(Z'(s)-u Z''(s)\big)
                                      +O(|s|^{-4}).               \tag{7}
$$
For example for a first-coordinate trace the integral is that of
$$
     R_u\big(Z(s)-Z(s-y),V(s)-V_0\big)H(Z(s-y))Z'(s-y)
$$
in $y$ from zero along the terminal ray in reverse distance. In $R_u$ the subscript denotes differentiation in the first argument. On the last half the kernel is $-p(V(s)-V_0)+O(|y|/|s|^2)$, and
$$
 \begin{aligned}
  Z'(s-y)&=Z'(s)-yZ''(s)+O(|y|^2/|s|^4),\\
  H(Z(s-y))/H(Z(s))&=e^{-\alpha y}
                      (1+O((1+|y|)/|s|^2)).
 \end{aligned}
$$
The estimate on the ratio uses cancellation of $h_1/s$. Integrating gives (7) by $-p/\alpha=\beta$. The earlier half and fixed paths again cost exponentially little. This proof also works for a final pair where the other coordinate is given by the graph (4), since only its endpoint enters $R_u$. For a trace given in the $\sigma$ variable one can choose the terminal ray in $\sigma$ separately. On fixed sectors the integral is independent of deformations of its terminal path with fixed endpoints, by holomorphy there. The compact initial part can be chosen uniformly on each closed subsector.

Put $P,Q$ for the coefficients of $s^{-2},s^{-3}$ in $(V(s)-V_0)Z'(s)$. The logarithm of (7) is
$$
                  \frac{\beta P}{s^2}+
                     \frac{\beta Q+2\beta u P}{s^3}
                            +O(|s|^{-4}),                        \tag{8}
$$
because the leading coefficient of $(V(s)-V_0)Z''(s)$ is $-2P/s^3$. In particular $P,Q$ depend only on geometry, including the anchors. For each subsequent disk reflection the two trace-plus-integral contributions sum to a bounded quantity, by the zero identity on that circle and the finiteness of both endpoints. In a growing sector the next trace is consequently the negative of the previous trace times the ratio of the two factors (7), to relative error $O(|s|^{-4})$. Its logarithmic correction is the **difference** of the corresponding (8). This induction uses the already established first-order expansion of both traces. Branch changes are negligible at this accuracy as in Section 2.

Include finally the integral accompanying the last trace on the given graph using (8) once more. It follows that after extracting the sign $(-1)^j$ of the word of length $j$ and the factor $e^{\alpha T+\beta c_*}$, the logarithm of the **whole first contribution** is
$$
    \frac{2\beta A}{s}
      +\frac{\beta P_1+2\beta u A}{s^2}
      +\frac{\beta Q_1+2\beta u P_1+\beta u^2 A(6-pA)}{s^3}
                +O(|s|^{-4}),                                     \tag{9}
$$
where $P_1,Q_1$ are geometric constants. In (5) the starting values of these constants are $-A b,0$. Formula (8) preserves their indicated form.

For the second contribution use (9) with $A',P_2,Q_2$ and variable $\sigma$. Indeed its native variable is $B\sigma$, its coefficients are $\alpha'=\alpha/B,\ \beta'=B\beta,\ u'=Bu$. Replacing the native geometric constants by $P_2=P_{\rm native}/B$ and $Q_2=Q_{\rm native}/B^2$ gives exactly this form. In particular all four constants are unchanged by conjugating the physical solution. For two nonparallel directions we choose the same anchors for both waves. The four constants are then unchanged between them as well, because $B=1$ and all graph data are the same.

## 4. Coefficient comparison

On the given zero graph the two contributions cancel to relative error smaller than any inverse power along the growing sector. This follows from boundedness of the remaining incident and fixed-history terms at a finite pair. In (3) we already matched the linear parts of the exponents. Divide out the resulting nonzero constant leading coefficients, which are opposite by the zero identity. Equate the two logarithms (9), adding on the second side the residual exponent
$$
              \alpha(\sigma-s-L)=\alpha(D/s+E/s^2+G/s^3)
                                          +O(|s|^{-4}).
$$
This step uses logarithms of quantities tending to one and has no choice of integer phase.

The first two orders give
$$
 \begin{aligned}
        \alpha D&=2\beta(A-A'),\\
        \alpha E&=\beta(P_1-P_2+2A'L)+2\beta u(A-A').
 \end{aligned}                                                     \tag{10}
$$
For the physical conjugate the same equations hold with $\alpha,\beta,u$ replaced by $-\alpha,-\beta,-u$. Adding the second equations isolates $4\beta u(A-A')=0$. Hence $A=A'$ and $D=0$.

At order three, now using those equalities, the common last term of (9) cancels. The remaining identity is
$$
    \alpha G=\beta(Q_1-Q_2+2L P_2-2A L^2)
                    +2\beta u(P_1-P_2+2A L).                      \tag{11}
$$
Indeed the substitutions use $1/\sigma=1/s-L/s^2+L^2/s^3+O(s^{-4})$ and $1/\sigma^2=1/s^2-2L/s^3+O(s^{-4})$. Adding the conjugate version of (11) forces $P_1-P_2+2A L=0$. Thus (10) gives $E=0$. For two nonparallel waves the remaining equality $G=(\beta/\alpha)(Q_1-Q_2+2L P_2-2A L^2)$ has the same geometric constants but different ratios, so $G=0$ too.

In the single-wave case $\sigma=s+L+O(s^{-3})$. Returning through the finite word map $Y$, which has derivative $O(|s|^{-2})$, gives
$$
      f(z)=M(z)+O((z-p_1)^5)
$$
where $M$ is the fractional linear map obtained by putting $\sigma=s+L$ exactly in (4). In the two-wave case the exponent improves to 6. Since $M'(p_1)\ne0$ and $\mathcal S M=0$, the definition of the Schwarzian gives (1) and (2).

**What worked.** The sign change leaves $\beta u$ fixed. At the second order this isolates the squared radius and at the third it isolates the preceding geometric coefficient. Two nonparallel measurements then remove another term. The [symbolic checks](check_schwarzian_orders.py) reproduce the integral expansion, substitutions and orders of vanishing. The same file also compares the third coefficient with the exact disk series. After subtracting the first two terms the scaled errors for radius $0.7$ decrease from $0.2042$ to $0.0999$ to $0.0494$ as $|s|$ doubles from 240 to 960, consistent with a fourth-order remainder.

**Limit.** The argument needs both coordinate projections of the continued analytic curve to be finite and locally invertible at the paired marks. The one-wave conclusion gives a necessary condition at reached marks. It does not make a continuation through an arbitrary prescribed center available.

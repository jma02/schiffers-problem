# A quadratic sign obstruction in three dimensions

Let $D,H$ be bounded sound-soft obstacles with $C^2$ boundaries and connected exteriors. Suppose $\overline D\subset H\subset B$, where $B$ is the unit ball in $\mathbb R^3$ and $C=H\setminus\overline D$ is connected. Use units of the enclosing radius, so the frequency is $\kappa=kR$. Put
$$
       \alpha=\sqrt{\lambda_5(B)}=5.76345919689\ldots,\qquad
       L=\alpha^2,\qquad s=\kappa^2-L .
$$
For two distinct incident directions write $U_1,U_2$ for the total fields of $D$ and let $\sigma_1\ge\cdots\ge\sigma_4$ be the singular values of the real map
$$
 T:\mathbb C^2\longrightarrow L^2(C;\mathbb R),\qquad
 T(a,b)=\Re\left(a\frac{U_1+U_2}{2}
                       +b\frac{U_2-U_1}{i|d_2-d_1|}\right).
$$

**Theorem.** Suppose the two full complex far-field patterns agree for $D,H$. For all sufficiently small $s>0$,
$$
                  \sigma_1\ge \exp(c/\sqrt{s}) .                    \tag{1}
$$
More generally, for $1\le p\le4$, if $\lambda_p(C)\le L-\epsilon$ with $\epsilon>0$, then
$$
                  \sigma_p\ge \exp(c_\epsilon/\sqrt{s}) .           \tag{2}
$$
In (1) the constants are absolute. In (2) they can depend on $\epsilon$. Both estimates are uniform in the directions, including opposition.

This gains one singular value over the [previous estimate](independent-large-fields-near-the-ball-threshold.md). In particular for directions a fixed distance apart at least one of the two original waves must have exponentially large interior norm, without a spectral assumption on $C$. Indeed $\sigma_1$ is bounded above by $(1/2+1/|d_2-d_1|)(\|U_1\|_2+\|U_2\|_2)$. For $p=4$ every unit real combination in the displayed coordinates has the lower bound.

## 1. Four signs for a single ball

Let $G(t)$ be the normal derivative of the total field for the unit sound-soft ball at $\alpha$, with $t=d\cdot\theta$ on $S^2$. We may multiply $G$ by a fixed nonzero complex constant since all phases will be tested. Put $E(t)=(G(t)+G(-t))/2$, $u=1/\sqrt3$ and $[v,w]=\Im(\overline v w)$ for complex numbers. In the normalization below,
$$
\begin{array}{c|r}
 \text{quantity}&\text{enclosure}\\ \hline
 [E(u),E(0)]&(-7,-6)\\
 [E(u),E(1/2)]&(6,7)\\
 [G'(0),G'(1/10)]&(372,373)\\
 [G'(0),G'(1/2)]&(-201,-200)
\end{array}                                                       \tag{3}
$$

Here are two consequences.

* No nonzero real projection $\Re(aE(t))$ can have product of constant weak sign with $t^2-1/3$ throughout $[-1,1]$. It would have to vanish at $u$, hence be a nonzero real multiple of $[E(u),E(t)]$. The first two tests give opposite signs on the same side of $u$.
* No projection $\Re(bG'(t))$ with $b\ne0$ can have product of constant weak sign with $t$. It must vanish at $0$, and the last two tests apply.

For verification, the [ball series, equation (4)](independent-large-fields-near-the-ball-threshold.md) in dimension three gives, up to the constant just allowed,
$$
 \begin{aligned}
 G(t)&=\sum_{m\ge0}\frac{(2m+1)i^m}{z_m}P_m(t),\\
 z_0&=-i,\quad z_1=-1-i/\alpha,\quad
 z_{m+1}=\frac{2m+1}{\alpha}z_m-z_{m-1}.
 \end{aligned}                                                    \tag{4}
$$
Here $P_m$ are Legendre polynomials and $z_m=\alpha e^{-i\alpha}h_m^{(1)}(\alpha)$ in terms of the outgoing spherical Hankel function. The [interval calculation](check_quadratic_sign_ball.py) uses these recurrences through degree 40 and encloses $\alpha$ between $5.76345919689454979140646665395273507$ and that number plus $10^{-35}$. At the two endpoints $(3-x^2)\sin x-3x\cos x$ has signs $+,-$. This is its first positive root since the derivative is $x(\sin x-x\cos x)$, with the parenthesis increasing on $(0,\pi)$ and decreasing from $\pi$ to $-2\pi$ on $(\pi,2\pi)$.

The same calculation gives $|z_{40}|>10^{28}$ and $|z_{40}/z_{39}|>10$. Each subsequent ratio exceeds 10 in modulus by (4). On $[-1,1]$ use $|P_m|\le1$ and $|P'_m|\le m^2$ for $m\ge1$ (sum the identities $P'_{j+1}-P'_{j-1}=(2j+1)P_j$ with $P'_0=0$, $P'_1=1$). Thus both omitted tails are at most $2\cdot83\cdot41^2/10^{29}<10^{-20}$ by geometric summation. This error is included before forming the determinants.

## 2. Why a single signed combination is impossible

Let $g$ be any nonzero real exterior normal derivative of the ball for the incident combinations in $T$ at frequency $\alpha$. Allow also limits of the incident frames as the directions tend to one another, with the unit chord tending to a perpendicular unit vector. We prove that for every nonzero real homogeneous harmonic quadratic $Q$,
$$
                       g(\theta)Q(\theta)<0
                \quad\text{somewhere on }S^2.                    \tag{5}
$$

Assume the product is nonnegative. It is positive somewhere by analyticity. We can average $Q$ over any closed group of rotations or reflections leaving $g$ invariant. The averaged product remains nonnegative and its integral is positive. In particular the averaged quadratic is nonzero.

**One axis, including opposite incidences.** If $g$ depends only on $t=d\cdot\theta$, rotation averaging gives $Q$ proportional on the sphere to $t^2-1/3$. Averaging the product at antipodes now gives a nonzero even part of $g$ of the required sign type. For either one direction or two opposite directions this even part has the form $\Re(a E(t))$. This contradicts (3).

For the remaining cases take coordinates $t,y$ given by two independent unit vectors in a plane. They range over the interior of an ellipse and its boundary. The functions $g$ below depend only on $t,y$, so average $Q$ by reflection in the plane. On the sphere it now takes the form
$$
                    q(t,y)=At^2+Bty+Cy^2+D_0 .                    \tag{6}
$$
Here $A,B,C,D_0$ are real coefficients local to this section. If $\rho$ is the dot product of the two coordinate vectors, then
$A+B\rho+C+3D_0=0$ by the trace condition. The polynomial takes both signs in the open ellipse since it has zero spherical mean and is nonzero. Thus it has a regular zero arc there. In fact if $D_0=0$ it factors into two distinct real lines through the origin. If $D_0\ne0$ it is either a pair of parallel lines meeting the open ellipse, or a nonsingular conic. In the line cases both lines meet the interior by central symmetry. The function $g$ vanishes on all regular zero arcs by the sign change.

**Coincident limit.** Take $t$ along the limiting direction and $y$ along the limiting chord, so $\rho=0$. We have
$$
      g=f(t)+y h'(t),\qquad f=\Re(aG),\quad h=\Re(bG).
$$
All functions of one variable here have entire continuations by the [coefficient calculation, equations (4)–(6)](independent-large-fields-near-the-ball-threshold.md). If $h=0$ the one-axis argument applies. Otherwise $h'$ is not identically zero.

If $C\ne0$ and (6) factors into lines, neither line is vertical. Substitution of their distinct affine equations in $g=0$ gives two identities for all $t$, forcing $h'=0$. If $C\ne0$ and (6) is a nonsingular conic, substitution of $y=-f/h'$ on a regular arc gives the meromorphic identity
$$
           (Bt-2Cf/h')^2=(B^2-4AC)t^2-4CD_0 .
$$
The right side has simple zeros, impossible for a meromorphic square.

If $C=0$ and $B=0$, then $Q$ depends only on $t$. Averaging the product over circles at fixed $t$ gives $f(t)Q(t)$ with positive integral. This is excluded by the one-axis test. If $C=0$ and $B\ne0$, then substitution on the arc at $t\ne0$ gives
$$
                    Bt f=A(t^2-1/3)h' .
$$
For $A\ne0$ this contradicts equation (6) of the cited coefficient calculation, after rescaling $f$. For $A=0$, the identity forces $f=0$, and the product is $Bty^2 h'(t)$. The second consequence of (3) excludes this last case.

**Distinct nonopposite directions.** Take $t=d_1\cdot\theta$ and $y=d_2\cdot\theta$. Now
$$
               g=f(t)+h(y),\quad f=\Re(aG),\quad h=\Re(bG).
$$
We may assume both terms are nonzero by the one-axis argument. Neither is constant or even, by the polynomial independence of $\Re G(t),\Im G(t),\Re G(-t),\Im G(-t)$ modulo polynomials proved in the cited calculation.

We record a growth fact to control the slopes of the complex conic. For either $F=f$ or $F=h$, some nonzero complex $c_F$ satisfies
$$
 F(z)=c_F i\alpha z e^{i\alpha z}
       -\overline{c_F}i\alpha z e^{-i\alpha z}
                   +o(|z|e^{\alpha |z|}),\qquad |z|\to\infty.        \tag{7}
$$
Indeed the leading Taylor coefficients of $G$ in equation (5) of the cited calculation are a nonzero constant times $m(i\alpha)^m/m!$, with error $o(m\alpha^m/m!)$. For the real projection use $(aG(z)+\overline{aG(\bar z)})/2$. Summing the absolute errors after any sufficiently large fixed order proves the uniform little-oh estimate. In particular $|F(ir)|\sim |c_F|\alpha r e^{\alpha r}$ as $r\to+\infty$.

No such $F$ has a nonzero real period. If $T_0>0$ were a period, shift the integral for its $j$th Fourier coefficient from $[0,T_0]$ to the line of imaginary part $-\operatorname{sign}(j)r$. By (7) the coefficient is zero for $2\pi|j|/T_0>\alpha$. Hence $F$ is a finite trigonometric polynomial with frequencies of modulus at most $\alpha$, contradicting the growth at $ir$.

On any complex branch
$$
                     y=m t+O(1/t),\qquad t\to\infty,
$$
of (6) on which $f(t)+h(y)=0$ identically, one must have $m=\pm1$. In fact $m=0$ or $|m|<1$ contradicts (7) at $t=ir$. For $|m|>1$ use the inverse branch at $y=ir$. If $|m|=1$ and $|\Re m|<1$, then $|y(ir)|=r+O(1/r)$ and $|\Im y(ir)|\le|\Re m|r+O(1/r)$. Both explicit terms for $h$ in (7) are then $o(r e^{\alpha r})$, as is its remainder, again a contradiction.

We can now eliminate (6).

* Parallel lines are impossible. A vertical or horizontal line would force a constant summand. Otherwise substituting $y=mt\pm b_0$ gives a real period $2|b_0|>0$ for $h$, since each line identity holds by analytic continuation.
* For two lines through the origin, neither vertical nor horizontal is possible and the slopes must therefore be $1,-1$. Substitution gives $h(t)=h(-t)$, which was excluded above.
* On a nonsingular conic the identity continues to both branches at infinity. For $C\ne0$, this follows directly by solving the quadratic in $y$ and continuing around a simple zero of its discriminant. When $C=0$, one has $B\ne0$ and the solution for $y$ is rational. If just one of $A,C$ vanishes, interchange variables to put the zero in $A$. If $A=0$, the equation gives a branch $y=O(1/t)$ since $B\ne0$, which is impossible. For $AC\ne0$ the two distinct slopes solve $Cm^2+Bm+A=0$, and the errors are $O(1/t)$ by the quadratic formula. Thus these slopes are $1,-1$, forcing $B=0$ and $A+C=0$. The trace condition gives $D_0=0$, contradicting nonsingularity.

This proves (5) in every case.

## 3. Interior amplification

We give the reduction to the [interior and exterior estimates, Sections 2–3](independent-large-fields-near-the-ball-threshold.md). If (2) fails there are matching pairs with $s\downarrow0$ and $\sqrt{s}\log_+\sigma_p\to0$. The spectral argument there, using the first $p$ eigenvalues below $L-\epsilon$ or equal to it, gives a subspace of dimension at least $p$ in the image of $T$ on which every unit function differs from its projection on the ball level $L$ by $O(\sqrt{s})$ in $H^1_0(B)$. This dimension count works for $p=1$ as well. Indeed add the $p$ lower eigenfunctions to the four physical functions, impose orthogonality to the four lower ball modes, and drop the added components, whose norms cost $O(\sqrt{s/\epsilon})$ by the energy inequality.

Intersect the preimage with the right singular space for indices $p,\ldots,4$. Its dimension is at least one. Choose one unit coefficient vector $a_s$ in this intersection and put $F_s=T a_s$, $M_s=\|F_s\|_2\le\sigma_p$. The [independence of the four real fields](two-prescribed-eigenspaces.md) gives $M_s>0$. After passage to a subsequence the projections of $F_s/M_s$ converge smoothly to a nonzero ball mode at $L$, with outward derivative $Q$ a nonzero harmonic quadratic on the sphere. The exterior pressures for $a_s$ converge in the sense of equation (9) of the interior and exterior estimates to a nonzero $g$ as in Section 2, including in both limiting frames.

By (5) and a simultaneous sign choice, $g>0$ and $Q<0$ on a fixed patch. The negative part of $F_s$ has norm bounded below near this patch by equation (11) of the same estimates. Its support in a slightly larger collar has volume $O(s)$ by the radial Hardy inequality, since the projected mode is positive there and bounded below by a constant times distance to the sphere. The ring estimate following equation (13) bounds the same local norm above by $C_1 M_s \exp(-c_1/\sqrt{s})$, a contradiction. This proves (2). For (1), the [ground-state separation argument, Section 2](one-opening-at-the-fifth-ball-eigenvalue.md) rules out $\lambda_1(C)\to L$ along any such matching sequence, so a fixed positive gap is available for $p=1$. $\square$

**What worked.** A signed exterior pressure would have to vanish on an entire quadratic zero curve. The two one-variable summands eliminate all oblique conics. Four interval inequalities settle the cases with one axis and the derivative at coinciding directions.

**Limit.** This is a necessary interior growth estimate for a hypothetical strictly nested match. A general upper bound of smaller order would still be needed to exclude such pairs by this argument. Formula (1) concerns the divided-difference coordinates. Without a separation of the directions it need not give the same bound for an original unit plane wave.

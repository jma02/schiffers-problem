# Two continued zeros cannot end at distinct exterior points at an isolated singularity

The two walls need not be nested. Only two real analytic arcs, the specified continuations of their equations, and one incident plane wave are used. The new feature is that the path joining the limiting points can wind around arbitrarily many obstacles or intersect itself. The singularity may be a pole of **any** order or an isolated essential singularity.

## 1. Statement and a nested example

Let $D,D'$ be bounded planar sound-soft obstacles with $C^2$ boundaries and connected exteriors. Write $E$ for the exterior of $D$. Take a real analytic arc of $\partial D'$ lying in $E$ on the frontier of the unbounded common exterior, and a real analytic arc of $\partial D$. Call their marked points $P_o,P_i$ respectively. In independent complex coordinates $X=x_1+ix_2$, $Y=x_1-ix_2$ the two local arc equations are $X=S_o(Y)$ and $X=S_i(Y)$. Thus if $\gamma$ parametrizes the arc analytically, $S(\overline{\gamma(\bar t)})=\gamma(t)$.

Here are the access assumptions. All continued functions can be specified by germs along a piecewise smooth parameter path from $v_o$ through $v_i$ towards a finite point $v_*$. We use the chosen path even when its projection crosses itself.

* $Y(v)$ continues holomorphically up to the punctured end. Its conjugate values along the portion from $v_o$ to $v_i$ trace a physical path from $P_o$ through $E$ to $P_i$. At both marked parameters $Y$ is regular with nonzero derivative.
* Continue $q_o(v)=S_o(Y(v))$ from $v_o$ and $q_i(v)=S_i(Y(v))$ from $v_i$ along their remaining paths. Require $q_o$ to stay in $E$ and $q_i$ to stay in $E$ after departure from $P_i$. No condition is made on the physical location of $\overline{Y(v)}$ after $v_i$.
* At the end, in a common coordinate $v=v_*+s^m$, $m\ge1$ an integer, the functions $q_o,q_i$ extend holomorphically to $s=0$, with two **distinct** limits $Q_o,Q_i$ in $E$. The function $Y$ is holomorphic on a full punctured disk in $s$ with a nonremovable isolated singularity at zero.

**Theorem.** At any positive wavenumber and every single prescribed incident direction, the complete complex far fields of $D,D'$ differ.

The [earlier test on two local arcs](two-local-arcs-and-two-waves.md) treats a different case where the two limits are equal. The [result on two exterior levels](two-levels-at-finite-singularities.md) uses a specific exterior conformal map to supply a simple connecting arc. Here even the homotopy of a physical connecting path need not allow a simple representative.

**Application to a nested gap.** Let $\overline K\subset W$ be bounded planar Jordan domains, $D=A\cup K$, $D'=A\cup W$ with common components $A$ separated outside $\overline W$. Suppose $F$ maps $a<|t|<1$ conformally onto the gap, takes the inner rim to $\partial K$, and is holomorphic, regular and injective on a neighborhood of the closed annulus. Set

$$
 Y(v)=\overline{F(\bar v)},\qquad q_o(v)=F(1/v),\qquad q_i(v)=F(a^2/v).
\tag{1}
$$

Start at $v_o=e^{i\theta}$ and go radially to $v_i=a e^{i\theta}$, then along any continuation to $v_*\ne0$. The theorem applies if the two $q$ paths lie in the physical exterior as above and the three functions have the stated end behavior. Indeed the formulas for $q$ agree with the local wall equations on their respective circles. No extension to a full larger annulus is assumed.

For example, take $A=\varnothing$, $a=1/2$, $\rho=1/3$ and either of

$$
       F(t)=t+\epsilon(t-\rho)^{-j}\quad (j\ge1),
       \qquad F(t)=t+\epsilon\exp(1/(t-\rho)).
\tag{2}
$$

For each fixed choice take $\epsilon>0$ sufficiently small. On $|t|\ge0.49$ the reciprocal $(t-\rho)^{-1}$ is bounded and has bounded divided differences. The same is true after taking the indicated power or exponential. Consequently $F$ is injective and regular there. It takes infinity to infinity, so the part $|t|>a$ maps into the physical exterior of $K$. Use $\theta=0$ and continue along the positive real line down to $v_*=\rho$. Then $1/v> a$ and $a^2/v>a$ on the required open paths, and the limits $F(3),F(3/4)$ are distinct exterior points. Meanwhile $Y$ has a pole of order $j$ or an essential singularity. This verifies the hypotheses. The same argument permits any common exterior components missing both tracks and their limits, with the standing separation assumptions.

## 2. Keeping the two zeros on the required branches

Suppose the far fields agree. Write $U$ for the total field of $D$ and $p=k^2/4$. The field vanishes on both marked arcs, on the first by equality on the unbounded common exterior. At the second arc the analytic Dirichlet condition gives a local analytic extension. The complexified field satisfies $U_{XY}=-pU$.

With $Y$ fixed at the conjugate of any physical exterior point, the horizontal trace continues along all paths in $E$ by the physical Green representation. A positive loop winding once about every material component adds an entire function $P(X,Y)$. We can choose a vertical base $Y_b$ on the first physical path before it reaches $P_i$, arbitrarily close to its start, such that

$$
                 P_X(\cdot,Y_b)\not\equiv0 .
\tag{3}
$$

Indeed the [Green formula argument](inner-boundary-without-growth-bounds.md), Section 4, applies to $D$ itself. The logarithmic change is a nonzero constant times the plane wave integral of the scattered far field. This density cannot vanish for a sound-soft plane wave. Fourier injectivity and the mixed equation give $P_X\not\equiv0$, and choice of the slice follows by the identity theorem. Use the corresponding $v_b$ shortly after $v_o$. The horizontal derivative $f(X)=U_X(X,Y_b)$ below is on the physical continuation along each specified path.

Let $V(X,v)=U(X,Y(v))$ on the continued sheets, starting at the first marked point. While the vertical projection still lies in the conjugate exterior, both coordinates may be continued independently by the Green formula, following the physical path to mark the horizontal sheet at $P_i$. The first zero persists by analyticity from $P_o$. For the remaining continuation use

$$
 \partial_v V_X=-pY'(v)\int_{q_o(v)}^X V_X(T,v)\,dT,
 \qquad V(X,v)=\int_{q_o(v)}^X V_X(T,v)\,dT .
\tag{4}
$$

The changing lower point follows its specified horizontal lift. Near $v_i$ the local analytic field at $P_i$ is compatible with this continuation. In detail, along the first physical path the germ in the pair of coordinates agrees with the local field by uniqueness, right up to an overlap with its analytic neighborhood at $P_i$. The zero at $q_o$ and the mixed equation give (4) on that overlap along the connecting chain. The local continuation at $P_i$ can be included as the last disk of the chain across $v_i$, by uniqueness for (4). Thus $V(q_i(v),v)=0$ holds on departure on the lift from $P_i$. It persists by continuation. Once both zeros are present, either can furnish the primitive in (4).

For precision about paths, the horizontal coordinates can be taken in the simply connected covering of $E$ with the physical initial access fixed. Primitive integrals there are independent of path between specified lifts. On compact parameter paths use finite chains of closed coordinate disks with successive joints in their interiors. On each such chain take suprema over the disks and integrate by straight segments via the joints. The resulting primitive is a bounded operator. Picard iteration of (4) on short parameter intervals converges by the exponential series, preserves agreement of the germs at overlaps, and is unique. Equivalently iterate on any finite tree of disks containing the lifted path of the lower point and the desired evaluations. On overlaps the iterates use the same primitives of holomorphic functions on the cover, so the compact constructions agree. The small neighborhood of the marked inner point just used is needed only during the initial passage. All later estimates take place inside $E$.

In particular both limiting points have specified lifts. Fix a finite polygonal horizontal path $\Gamma$ in $E$ between them on these lifts. It can be perturbed within its homotopy class to have finitely many transverse double points, with neither endpoint revisited. Include terminal disks about the endpoints. The preceding construction gives (4) along this chain and on the moving ends. Even if the terminal parameter winds around zero, each $q$ stays on its fixed terminal disk once $|s|$ is sufficiently small.

## 3. Reaching large values of the second coordinate

Write

$$
 d=Q_i-Q_o,\qquad x=(X-Q_o)/d,\quad
 y=\frac{d}{|d|}\frac{Y-Y_b}{M},\qquad N=\sqrt{p|d|M}.
$$

Here $d$ denotes only the complex difference of the endpoints. We use a sequence $M\to\infty$. For any fixed $T>0$ and any bounded range of lifted arguments of $\zeta$, $0<|\zeta|<2$, we need a terminal inverse to

$$
                                y=-T\zeta .
\tag{5}
$$

The estimates below are uniform on compact portions of this region. There is a fixed initial access followed by an approach of bounded variation in $s$ with $\operatorname{var}(y)=o(1)$, and a final inverse path of length $o(1)$ in $s$ with $\operatorname{var}(y)\le 2T+o(1)$. On the final part the two horizontal zeros stay within $o(1)$ of their respective limits and have length $o(1)$. Throughout the access $\Re(y/\zeta)\le o(1)$. The final inverse is holomorphic in the lifted variable on each such compact region for sufficiently large $M$.

Here are separate justifications at the two types of end.

* For a pole of order $j$, take a local coordinate $h$ vanishing simply at zero in which $Y-Y_b=h^{-j}$, by taking a holomorphic root of the nonzero factor. Go to $|h|=M^{-1/(2j)}$ along a fixed ray. At this radius $|y|=M^{-1/2}$. Rotate through the required bounded angles at this small modulus of $y$, then increase the modulus to the target along its ray. On the chosen lift (5) is just a $j$th root. All the stated length estimates follow at once.
* At an isolated essential singularity put $t=1/s$ and split $Y-Y_b=g(t)+b(1/t)$, where $g$ is transcendental entire and $b$ is regular at zero. Use the [maximum modulus selection and radial variation estimate](two-zeros-at-an-essential-end.md), Section 2, equation (3) and the proof immediately following it. It gives maximum points $t_j$ of $g$ on circles tending to infinity, $M_j=|g(t_j)|\to\infty$, $m_j\to\infty$, and
  $$
          g(t_j e^{w/m_j})/g(t_j)\longrightarrow e^w
  $$
  locally uniformly. For $L_j\to\infty$ sufficiently slowly, $L_j/m_j\to0$, the radial approach up to $t_j e^{-L_j/m_j}$ from a fixed large circle has variation $o(M_j)$ in $g$. The regular remainder adds bounded variation. On $|w|\le 3L_j$ after slowing $L_j$ further, the logarithm of $y$ minus a purely imaginary constant is $w+o(1)$ with derivative $1+o(1)$, using $M=M_j$. It is injective by segment integration and covers $|w|\le 2L_j$ in these translated logarithmic coordinates by Rouché's theorem. Rotate at the initial small modulus and continue radially in $y$ as before. The cost is $O(1+L_j)$ in $w$, hence $o(1)$ in $s=t_j^{-1}e^{-w/m_j}$. The two $q$ functions are regular in $s$. This proves the remaining estimates.

These are constructions of an inverse on increasingly large compact subsets of the logarithmic variable. The chosen paths fix a single determination across each such subset. Integrals to the target depend holomorphically on it by deformation in this inverse chart, including when the terminal route is described by a rotation and a radial segment.

## 4. Approximate continuation of a Cauchy integral

Set $W(x,v)=V(Q_o+dx,v)$, and let $\gamma$ be the normalized path $\Gamma$ from 0 to 1. Thus $W_{xv}=-N^2y'W$. The following objects use **one fixed initial trace** independent of $M$:

$$
 \begin{aligned}
 F_0(x)&=d f(Q_o+dx),\\
 I(\lambda)&=\int_\gamma e^{-\lambda x}F_0(x)\,dx,\qquad
 C(z)=\int_\gamma\frac{F_0(x)}{x-z}\,dx .
 \end{aligned}
$$

On different passages through an intersection, each value is on the sheet given by the path. As in the [integral calculation for two levels](two-levels-at-finite-singularities.md), Sections 3–4, integrate

$$
 \partial_v(e^{-N\zeta x+Ny/\zeta}W_x)
     =(Ny'/\zeta)\partial_x(e^{-N\zeta x+Ny/\zeta}W)
$$

along the path to (5) and along $\gamma$. For any prescribed $H_0>1$, choosing $T$ sufficiently large gives

$$
\begin{aligned}
 I(N\zeta)&=A_0(\zeta)-e^{-N\zeta}A_1(\zeta)+R(\zeta),\\
 A_j(\zeta)&=\frac{N}{\zeta}\int_{\rm path} e^{Ny/\zeta}W(j,v)\,dy
                      \qquad (j=0,1),\\
 |A_0|+|A_1|&\le e^{o(N)},\qquad |R|\le e^{-H_0N}.
\end{aligned}
\tag{6}
$$

For detail, on a chain of disks along $\gamma$ weight $|W_x|$ by $e^{-h\,{\rm dist}(x,q)}$ from either moving normalized zero $q$. Distances here are along the chain, allowing motion in each disk and passing between disks at their chosen joints. This treatment keeps intersecting parts separate. Along a shortest path from $q$ the weighted integral operator has norm at most $1/h$, by direct integration. Thus on each portion the weighted norm grows by at most

$$
           \exp\big(h\,{\rm length}(q)+N^2\operatorname{var}(y)/h\big).
$$

On the fixed compact part before the terminal charts the field is bounded independently of $M$. On the remaining approach use $h=N\sqrt{\operatorname{var}(y)+1/N}$ to obtain an unweighted $e^{o(N)}$ bound. On the final part take $h=N/\sqrt{\delta}$ with $\delta\downarrow0$ bounding the lengths of the two moving zeros and their distances from the limiting points. This gives $|W(j,v)|\le e^{o(N)}$ from the corresponding zero. The exponential in $A_j$ costs at most $e^{o(N)}$. For the terminal integral use $h=N\sqrt{1+T}$ instead. Then $R=e^{-NT}\int_\gamma e^{-N\zeta x}W_x(x,v_{\rm end})\,dx$ is bounded by

$$
 C\exp\{N(-T+2\max_\gamma|x|+C\sqrt{1+T}+o(1))\}.
$$

This proves (6). It applies with a finite range of angles chosen after the paths for the following continuation are fixed.

The consequence of (6) needed here is explicit. On a disk far to the left, $C(z)$ is approximated with exponentially small error by $\int_0^N e^{\lambda z}I(\lambda)\,d\lambda$. Along any finite family of fixed paths avoiding $0,1$, cover them by small disks. On each disk choose constant angles $\theta_j$ close to $\pi-\arg(z-j)$, following the arguments from the initial disk, so that $\Re((z-j)e^{i\theta_j})$ is strictly negative. Use the entire approximations

$$
 \begin{aligned}
 C_N(z)={}&\int_0^N e^{\lambda z} I(\lambda)\,d\lambda\\
 &+N\int_1^{e^{i\theta_0}}e^{N\zeta z}A_0(\zeta)\,d\zeta
 -N\int_1^{e^{i\theta_1}}e^{N\zeta(z-1)}A_1(\zeta)\,d\zeta .
 \end{aligned}
\tag{7}
$$

The two arcs use the lifted angles. Take $H_0>10+2\sup|z|$ on the chosen disks. Adjacent formulas differ by exponentially little on overlaps, using short arcs with strictly negative real exponent. Each formula is bounded by $e^{o(N)}$ on its disk. Indeed split the initial integral at $\epsilon N$, apply (6) on the upper portion, and for each coefficient move its arc to radius $\epsilon$ followed by a radial interval at the terminal angle. The latter interval has exponential decay, the error in (6) stays exponentially small, and the short initial integral and the new arcs cost at most $e^{C\epsilon N+o(N)}$. Take the upper limit in $N$ first and then let $\epsilon$ decrease. These are the estimates in the linked calculation and use no simplicity of $\gamma$.

Consequently exponential accuracy propagates along any of these paths on which the function being approximated actually continues. Indeed the log modulus of the error on a disk minus a closed subdisk of exponential accuracy is bounded by the harmonic interpolation of a negative multiple of $N$ and $o(N)$. This preserves exponential accuracy on compact sets with a possibly decreased exponent. Only finitely many steps are needed. The same applies to differences of the formulas. In particular (7) returns exactly unchanged if **both** angles return.

## 5. Recovering the physical derivative despite crossings

Use the normalized physical exterior $(E-Q_o)/d$. The path $\gamma$ and both its endpoints lie there. Choose the initial disk far to the left in this exterior. Travel in the exterior to a small disk about 0, avoiding the endpoints and crossing the path only transversely at ordinary interior points of its segments. This is possible by a polygonal perturbation, since there are finitely many vertices and double points. Near 0 only the initial segment occurs.

At a transverse crossing the two direct expressions for $C$ on opposite sides are related by analytic continuation and the addition of $\pm2\pi i$ times the density of that particular passage. This follows by deforming a short piece of the integral to either side. **Every previously added density continues along the rest of the chosen path**, since each is a physical determination of $d f(Q_o+dz)$ and we remain in the physical exterior. Thus the continuation near 0 off the initial segment is the direct integral plus a function holomorphic throughout a small disk about 0. Indeed each previously added term is regular on that whole disk, on the determination reached. This is why other crossings do not affect the next jump.

Compare this continuation with the one making one additional small turn around 0 in that disk, based off the segment. Their difference is exactly $\pm2\pi i F_0(z)$ on the initial sheet near 0. The added holomorphic terms return unchanged and the short initial segment contributes this residue. Subtract the corresponding two approximations (7), and propagate the approximation to the difference along a physical loop winding once positively around every material component and zero times about 0 and 1. Such a loop exists by taking a large circle and correcting the two windings with small opposite circles about the endpoints, using connecting paths in the exterior traversed both ways.

At the end both approximating formulas return unchanged. Exponential accuracy forces the same return for $F_0$. By (3) the change is instead $d P_X(Q_o+dz,Y_b)$, nonzero as a germ. This contradiction proves the theorem. $\square$

The [contour check](check_isolated_endpoint_jump.py) verifies the sign and sheet of the local jump for a logarithmic density along paths including a self-intersection and a turn about a hole. It uses an independent formula for the derivative of the integral obtained by integration by parts.

**What worked.** The two limiting points need not be joined by a simple path on the required sheet. Each extra contour crossing adds a regular physical determination near the first endpoint. A small loop about that endpoint isolates exactly the required derivative.

**Limit of the test.** The two points must be distinct and reachable on the indicated physical paths. A singularity at which the limits coincide, a track trapped behind an obstacle, or a wall without the specified continuation requires a different argument.

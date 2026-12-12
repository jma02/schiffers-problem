# Three strengths on the unchanged planar shell give a strict one-plane cost

Let $K\subsetneq W$ be compact regular closed planar sound-soft solids with connected exteriors. Fix $k>0$ and one traveling plane $e^{ikd\cdot x}$. In the exterior of $K$ add the positive potential $t1_{W\setminus K}$ and denote the free-identity outgoing column by $p_t$. If there is one open smooth arc of $\partial W$ away from $K$, with $W$ locally on one side, then the finite columns at $t\ge0$ have complex affine dimension at least two. In particular this holds for every strictly nested pair of smooth solids. **Every matching planar nested pair has such an arc**, including variational regular closed pairs. No size or separation bound is required.

There is $\epsilon_0>0$ such that for every $0<t_1<t_2<\epsilon_0$, $p_{t_1}-p_0$ and $p_{t_2}-p_0$ are complex-linearly independent. Two angular Fourier coordinates already witness independence. Let $D$ be the matrix of these two differences in such an orthonormal pair of coordinates. If $W$ is Lipschitz and the hard endpoints match, the positive shell area $A$ and one-column cost $E$ satisfy

\[
              A(E-2\pi)\ \ge\ \frac{\pi^2}{4}\lambda_{\min}(D^*D)>0.       \tag{1}
\]

Here $a(t)=-\Im(\dot p_t(d)+\langle p_t,\dot p_t\rangle)$, $A=\int_0^\infty a(t)\,dt$ and $E=\int_0^\infty\|\dot p_t\|^2/a(t)\,dt$. For arbitrary regular closed $W$, take smooth filled outer approximants $W_j\downarrow W$ as in the volume-barrier theorem. Then (1) holds with $\liminf_j A_j(E_j-2\pi)$ on the left and gives $\liminf_j E_j>2\pi$. In particular the direct strict test applies to a matching filled join whose frontier is Lipschitz. These are auxiliary forward calculations at the original frequency and incidence. For distinguishable concentric disks this one-plane cost can be arbitrarily large on the very same uniform filling path. [Explicit annulus estimate](329-uniform-annulus.md) [Uniform shell and rough-exhaustion inequality](327-nested-barrier.md#strict-one-column-test-from-three-finite-contrasts) · [Two-coordinate width estimate](329-shell-spectrum.md#transferring-the-ball-calculation-to-a-full-shell) · [Frontier of a matching join](../../finite-list/finite_list.tex#L3958)

## The limiting column and one exposed arc

Inside an enclosing ball the fields $U_t$ are bounded in $H^1$ for $t\to\infty$, and $t\int_{W\setminus K}|U_t|^2$ is bounded. To see this even for a rough $W$, normalize a hypothetical unbounded sequence in $H^1$. The Gårding estimate bounds the normalized penalty, and a compact $L^2$ limit is zero almost everywhere in $W$. The imaginary part of the variational identity gives zero limiting outgoing flux for the normalized fields, since their incident loads tend to zero. Compactness of the enclosing-sphere radiation map and Rellich's lemma give zero outside the enclosing ball. Interior continuation using compact tests gives zero throughout the connected exterior of $W$. The Gårding estimate now contradicts the normalization. For the original bounded fields, compactness gives a subsequential weak limit which vanishes in $W$ and solves Helmholtz in its exterior with the incident plane and an outgoing scattered wave. The columns converge along this subsequence, including uniformly in angle by free-collar estimates. Call the limit $U_*$ and its column $p_*$. For Lipschitz $W$ this is the usual hard solution. On a smooth exposed arc the limit has zero Dirichlet trace by local zero extension, is smooth up to every smaller arc, and has radial-normal derivative $q=\partial_\nu U_*$ with $\nu$ pointing out of $W$. On no open subarc can a real quadrature of $q$ vanish identically. Its corresponding field would have zero Cauchy data, and continuation to infinity would contradict the incident plane. [Uniform variational estimate and subsequence argument](327-nested-barrier.md#strict-one-column-test-from-three-finite-contrasts)

Suppose the finite columns lie in a complex affine line. Its closure contains $p_*$. In the nonconstant case choose a nonzero outgoing difference $Z$ from the limiting field and let $v$ be its column. Rellich and continuation give $U_t=U_*+c(t)Z$ throughout the exterior of $W$. On the arc set $f=Z|_{\partial W}$ and $g=\partial_\nu Z$. The finite-strength traces there are $cf$ and $q+cg$ from either side, by the weak transmission equation. Along the limiting sequence $c\to0$. We will use only this sequence as $t\to\infty$.

## Testing the screened equation on a local collar

Write $s$ for oriented arclength and $r$ for distance inward from the arc. Choose the sign of the curvature $\kappa$ such that the metric is $dr^2+h^2 ds^2$, with $h=1-\kappa(s)r$. On a collar of any compact subarc disjoint from $K$, for $\tau=\sqrt{t-k^2}$ the interior field solves $(-\Delta+\tau^2)U_t=0$. Put

\[
 c_0=h_r/h,\qquad L_r=h^{-1}\partial_s h^{-1}\partial_s,\qquad
 \mathcal D=\partial_r^2+c_0\partial_r+L_r,\qquad
 \mathcal T=2\partial_r+c_0 .
\]

For a smooth test $z$ compactly supported on the subarc build

\[
   v_z=\chi(r)e^{-\tau r}\sum_{j=0}^4\tau^{-j}b_j(r,s),\qquad
   b_0=h^{-1/2}z,\quad
   \mathcal T b_{j+1}=\mathcal D b_j,\quad b_{j+1}(0,s)=0.
\]

Take $\chi=1$ near zero and compactly supported within the collar. The transport equations preserve compact tangential support, since only derivatives in $s$ occur on their right sides. Direct substitution gives $\|(-\Delta+\tau^2)v_z\|_{L^2}=O_z(\tau^{-9/2})$. The terms where derivatives hit $\chi$ are exponentially small. The outward derivative $-\partial_r v_z|_{r=0}$ has expansion

\[
 \tau z-\frac{\kappa}{2}z+\tau^{-1}A_1z+\tau^{-2}A_2z+O_z(\tau^{-3}),
 \quad
 A_1=-\tfrac12\partial_s^2-\tfrac18\kappa^2,\quad
 A_2=-\tfrac12\partial_s(\kappa\partial_s)-\tfrac18(\kappa''+\kappa^3).
                                                               \tag{2}
\]

Indeed $b_1'(0)=z''/2+\kappa^2 z/8$, where the prime on $b_j$ denotes its radial derivative. Also $(\mathcal D b_0)'(0)=(5\kappa^3/8+\kappa''/2)z+2\kappa'z'+(5\kappa/2)z''$ in arclength derivatives of $z,\kappa$. The transport equation gives $-b_2'(0)=-(\mathcal D b_0)'(0)/4-c_0(0)b_1'(0)/4$, proving (2).

Green's identity, tested against $\overline{v_z}$ on the collar, implies

\[
 (q+cg,z)=c(f,\partial_\nu v_z)+O_z(\tau^{-9/2}),                  \tag{3}
\]

where $(u,z)=\int u\bar z\,ds$ is linear in its first entry. The remainder uses the uniform volume $L^2$ bound. The trace $f$ is locally $H^{1/2}$, so the omitted smooth terms of (2) can be paired with it. If all columns are constant, all finite exterior fields equal $U_*$, and (3) with zero trace and conormal $q$ immediately gives $q=0$, which is impossible. In the nonconstant case (3) also shows that $f$ cannot vanish on the whole arc, since $c\to0$. Testing first where $(f,z)\ne0$ shows that $\tau c$ has a finite limit along the sequence. Testing all other $z$ gives $q=(\lim \tau c)f$; the limit is nonzero. Rescale $Z$ so that $f=q$ and $\tau c\to1$. In particular $|c|\gtrsim\tau^{-1}$, permitting division of the residual in (3) to order $o(\tau^{-2})$.

The optical identity for a plane column is $2\Re p_t(d)+\|p_t\|_2^2=0$ with probability angular measure. It holds also at $p_*$ by the uniform far-field convergence. Substituting $p_t=p_*+cv$ gives $2\Re(c\ell)+|c|^2\|v\|^2=0$ with a fixed complex $\ell$. Thus $1/c$ runs on a real affine line whenever $c\ne0$. Since $1/(\tau c)\to1$, this line is horizontal. This step ensures the reality of the variable coefficients below, despite the use of only a local arc.

Divide (3) by $c$ and apply (2). Both differential operators are formally self-adjoint on compact arc tests. Testing first against any $z$ orthogonal to $f=q$ and taking successive coefficients of $\tau$ shows that $-\kappa f/2-g$ is a constant complex multiple of $f$, and

\[
                         A_1 f=\alpha f,\qquad A_2 f=\beta f.         \tag{4}
\]

To check reality, choose one test with $(f,z)\ne0$. The divided equation in this test gives $1/c=\tau+b+\alpha/\tau+\beta/\tau^2+O(\tau^{-3})$ along the sequence. Its constant imaginary part forces $\alpha,\beta$ real. Equation (4) now implies

\[
             \kappa' f'=2\bigl(\kappa\alpha-\kappa''/8-\beta\bigr)f.
                                                                    \tag{5}
\]

If $\kappa'$ is nonzero anywhere, on a smaller interval this is a first-order equation $f'=a(s)f$ with $a$ real. It forces a constant phase of $f=q$ there, contradicting the exterior Cauchy uniqueness above. Thus the exposed arc must have constant curvature.

## Constant curvature contradicts the traveling plane

On a circular subarc of radius $a$, use polar coordinates about its center. The Dirichlet value of $U_*$ is zero; its conormal $q=f$ satisfies the constant-coefficient equation (4) in arclength. With the appropriate normal sign, write its angular value as $Q(\theta)$, so $Q''+\mu Q=0$ for a real constant $\mu$. Extend $Q$ to the real angular line by this ordinary differential equation. The separated field $R(\rho)Q(\theta)$ has the same Cauchy data on the arc when

\[
 R''+\rho^{-1}R'+(k^2-\mu/\rho^2)R=0,\quad R(a)=0,\quad
 R'(a)=1
\]

with the radial derivative sign absorbed in $Q$. It continues on the universal cover of the punctured plane. For each fixed lifted angle it is $O(\rho^{-1/2})$ at infinity by the fixed-order radial Bessel asymptotics, including imaginary order. Cauchy uniqueness gives agreement with $U_*$ in the exterior collar. Choose a path in the connected exterior of $W$, avoiding the center, from the collar to a point on an infinite exterior ray from that center. Removing one point does not disconnect a planar open connected set. Continue the identity along the path and then along the ray using its lift, whose angle is constant on the ray. The model decays there, whereas $U_*$ is the unit-modulus incident plane plus an outgoing field of size $O(\rho^{-1/2})$. [Radial large-argument asymptotics](https://dlmf.nist.gov/10.17.i)

On a straight subarc use global Cartesian coordinates $(s,y)$ with $y$ increasing out of $W$. The local conormal obeys $q''+2\alpha q=0$. Its entire extension in $s$, multiplied by the entire solution of $R''+(k^2-2\alpha)R=0$, $R(0)=0$, $R'(0)=1$, gives the same Cauchy data. By continuation the product agrees with $U_*$ throughout the exterior of $W$. It vanishes everywhere on the extended straight line, including arbitrarily distant points in that exterior, where the incident modulus is one and the scattered field tends to zero. Both constant-curvature possibilities therefore contradict the affine-line assumption.

Finite-strength columns depend real analytically on $t$ by the bounded-potential resolvent identity and real outgoing uniqueness. The one-plane work at zero is strictly positive, giving $p_0^\prime\ne0$. A first higher Taylor coefficient independent of $p_0^\prime$ exists by nonaffinity. The ratio of two projected coordinates of $p_t-p_0$ then has strictly monotone rotated real part for small positive $t$. Thus every two distinct sufficiently small positive strengths work, and independence in $L^2$ gives a nonzero two-coordinate minor. [Small-strength ratio proof](329-uniform-return.md#what-a-matching-pair-can-test-at-small-positive-contrasts) The barrier inequality applied to these three contrasts yields (1).

## The exposed arc for a matching pair

For $K\subsetneq W$ as above there is a point of $\partial W$ outside $K$. Connect an interior point of $W^\circ\setminus K$ to a far exterior point by a path in the open exterior of $K$. If the hard columns match, Rellich gives $U_K=U_W$ in the exterior of $W$. At every point of $\partial W\setminus K$ one has $U_K=0$. Indeed, if it were nonzero there, divide the local $H^1$ zero extension of $U_W$ by the smooth nonvanishing $U_K$ on a smaller ball. The quotient has values only zero and one almost everywhere, so its weak gradient vanishes and it is constant on the ball. Both the open exterior and $W^\circ$ meet the ball, since $W$ is regular closed, giving a contradiction.

Take a small ball near such a point, disjoint from $K$. The real part of $U_K$ is a nontrivial analytic Helmholtz solution there. Its singular nodal points are isolated in two dimensions: the first homogeneous Taylor term at a zero of order $m$ is a nonzero harmonic of degree $m$, whose gradient has length a positive constant times $r^{m-1}$ on each circle. Higher Taylor terms preserve nonvanishing of the gradient in a sufficiently small punctured neighborhood. The frontier $\partial W$ has no isolated points, because both material interior and exterior approach each boundary point and a punctured disk is connected. Choose a frontier point away from the singular nodal points. There the real nodal set is a single analytic arc containing all the nearby frontier. Its two local sides are connected and avoid the frontier. The presence of both material interior and exterior puts them on opposite sides, so the full arc is a one-sided patch of $\partial W$. This proves the smooth-arc hypothesis for each actual nested match, independently of the rest of its frontier.

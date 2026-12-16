# Constant complex levels approaching a Jordan arc

The following local fact uses the two-dimensional equation and a
conserved current. No rectifiability of the given arc is assumed.

**Theorem.** Let $O$ be a bounded planar Jordan domain. On an
open subarc $S$ of its boundary let a nonzero complex solution $a$
of $(\Delta+k^2)a=0$ in $O$ extend continuously by zero.
Let $u$ solve the same equation through the arc and be nonvanishing
there. Assume $u$ does not have constant phase on any open disk
there. Use a conformal coordinate $\phi$ from above a real
interval onto the inside of $O$ along $S$. Suppose for distinct
nonzero complex numbers $\lambda_j\to0$ and every $s$ in the
interval there are heights $t_j(s)>0$ tending to zero such that

$$
                a(\phi(s+i t_j(s)))=\lambda_j u(\phi(s+i t_j(s))).
                                                                  \tag{1}
$$

It suffices that (1) hold eventually at each $s$, with convergence
of the heights and eventual validity uniform on compact subintervals.
Then some open subarc of $S$ is real analytic. In fact the two
functions have analytic continuations across such a subarc and
the real differential of $a/u$ has rank at most one on an open
set inside $O$.

Here the conformal coordinate is obtained by a Riemann map and
a disk to half-plane change of variables, with continuous
one-to-one boundary correspondence by the
[Carathéodory theorem](https://www.mas.ucy.ac.cy/~nickp/lectncm.pdf#page=9).
Shrink intervals and neighborhoods freely below. We first justify
the regularity of the field in this coordinate, then recover the
regularity of the coordinate itself.

## 1. Linear vanishing in conformal coordinates

Write $z=s+it$, $A=a\circ\phi$, $U=u\circ\phi$ and
$V=k^2|\phi'|^2$. Both functions satisfy $\Delta A=-VA$ or
$\Delta U=-VU$. The integral of $V$ is finite locally up to the
boundary by injectivity and the area formula. We claim

$$
                   A=O(t),\qquad A\in C^1\text{ up to }t=0.      \tag{2}
$$

Here and below regularity statements are local on a shorter
interval. We supply details since $V$ may be unbounded.

In a small upper half disk $B$ centered on the interval use the
positive Green kernel for the upper half-plane,

$$
      G(z,w)=\frac1{4\pi}\log\left(1+\frac{4t\,\Im w}{|z-w|^2}\right),
       \qquad T f(z)=\int_B G(z,w) V(w) f(w)\,dw .
$$

For any positive harmonic function $h$ on the upper half-plane,

$$
         Th\le C h \int_{2B}V,                                   \tag{3}
$$

where $2B$ is the enlarged half disk. Indeed the disk Harnack
inequality after a half-plane automorphism gives
$h(w)/h(z)\le C(1+|z-w|^2/(t\Im w))$. For $|z-w|\ge t/4$
the product with $G$ is uniformly bounded, since $\Im w\le t+|z-w|$.
For smaller distances use $V(w)\le C t^{-2}\int_{2B}V$ by
subharmonicity and integrate the logarithm. Shrink $B$ to make
the multiplier in (3) at most $1/2$, including for $h=1$.

Take $h$ to be the Poisson integral of the indicator of the
complement of the middle half of the diameter, in the whole real
line. It has a positive lower bound on the semicircle and is
$O(t)$ above the central quarter. Since $\Delta|A|\ge-V|A|$,
comparison gives $|A|\le C h+T|A|$. One can use the subharmonic
function $|A|-T|A|$ and its boundary upper limits, using the
continuous zero values on the diameter. Iteration, boundedness
of $A$ and (3) give $|A|\le 2C h$ as required.

For the derivative assertion, in a smaller half disk take a smooth
cutoff equal to one near a shorter interval and form the Green
potential of the cut-off $VA$. The gradient kernel is bounded
by $C/|z-w|$. The absolute contribution to the gradient from
$|z-w|<r$ tends to zero uniformly near the interval as $r\downarrow0$.
Indeed for $|z-w|\ge t/4$ use $|A(w)|\le C\Im w\le C'|z-w|$
and absolute continuity of the integral of $V$. For the remaining
part use the bound for $V(w)$ from a disk of radius comparable
to $t$, giving a bound by
$C\min(1,r/t)\int_{|w-z|<3t/4}V(w)\,dw$.
First consider small $t$, then $t$ bounded below. Thus the gradient
extends continuously. The potential vanishes on the diameter by
the same local estimate or by (3) with $h(z)=t$. Subtract this
potential from $A$ and reflect the resulting harmonic function
oddly across the diameter. This proves (2).

The derivative $A_t$ cannot vanish throughout the interval.
Otherwise extend $a$ by zero across a smaller arc. Testing with
smooth functions supported close to that arc and changing variables
by $\phi$, the boundary terms at height $t$ tend to zero.
Indeed $A_t\to0$ and $A\phi'\to0$, since
$t|\phi'|\to0$ uniformly on shorter intervals by the area bound
and the mean inequality. The extended field solves the equation
weakly across the arc and is zero on the open other side, contrary
to uniqueness. In this argument the Jordan correspondence lets
one keep the test away from the other edges of the coordinate
rectangle. The boundary terms involve only the image of the
horizontal segment inside the domain.

## 2. The first identity on the boundary

Take a smaller interval with $A_t(s,0)\ne0$. After extraction
and rotating $a,\lambda_j$ by one constant phase assume
$\lambda_j/|\lambda_j|\to1$. Write

$$
      A/U=p+iq,\qquad \lambda_j=r_j+i b_j,\qquad R=|U|^2 .
$$

The quotient is $C^1$ up to the interval by (2) and $t|\phi'|\to0$.
By (1),

$$
          p_t(s,0)=c(s)>0,\qquad q_t(s,0)=0,\qquad
                        t_j(s)/r_j\longrightarrow 1/c(s).        \tag{4}
$$

In fact $p_t>0$ in a fixed strip after shrinking. Thus the heights
in (1) are a single smooth graph there for each late $j$. All the
limits above are uniform on compact subintervals.

Use the real vector field $J(v)=\Im(\bar v\nabla v)$ and its
stream function $S_v$ defined by
$(S_v)_s=J(v)_t,\ (S_v)_t=-J(v)_s$, where the subscripts on $J$
denote components. The stream exists locally by zero divergence
whenever $v$ solves the equation with real potential $V$. For
$U$ take $S_U=S_u\circ\phi$ with the same convention in physical
coordinates, which is valid by conformality. The physical stream
$S_u$ is real analytic near the arc. We have

$$
 J(A-\lambda U)=|p+iq-\lambda|^2 J(U)
            +R\big[(p-\Re\lambda)\nabla q-(q-\Im\lambda)\nabla p\big].
                                                                    \tag{5}
$$

The stream of $A-\lambda_j U$ is constant along the graph (1).
Its boundary values on $t=0$, up to an additive constant, are

$$
           |\lambda_j|^2 S_U(s,0)+ b_j L(s),\qquad
                              L'(s)=R(s,0)c(s)>0 .                \tag{6}
$$

To justify (6) without boundary derivatives of $\phi$, subtract
$|\lambda_j|^2 S_U$ from the stream first. The remaining gradient
extends continuously by (5) since $|p+iq|=O(t)$ and
$t|\phi'|\to0$. Its tangential component on the diameter is
$b_j R c$. This also proves continuity of the full stream there.

The change of the stream on the vertical segment from zero to
$t_j(s)$ is $o(r_j^2)$ uniformly on smaller intervals. For the
term $|\lambda_j|^2 S_U$ use continuity. In the remaining vertical
derivative the first term from (5) is bounded by
$C(r_j t+t^2)|\phi'|=o(r_j)$, and the terms with $p_s,q_s$
are $o(r_j)$ by (2), (4) and the zero trace of $p,q$.
Comparing two different points of the graph in (6) gives a
constant $\kappa=\lim b_j/|\lambda_j|^2$ and

$$
                        S_U(s,0)+\kappa L(s)=\text{constant}.      \tag{7}
$$

In particular $b_j=O(r_j^2)$.

## 3. Obtaining a square-integrable boundary derivative

The physical current $J(u)$ is nonzero on some smaller arc.
Indeed in a disk where $u\ne0$ write $u=|u|\exp(i\psi)$ with
real analytic $\psi$. It solves
$\operatorname{div}(|u|^2\nabla\psi)=0$. At a critical point
the leading nonconstant Taylor term is homogeneous harmonic.
In two dimensions its gradient has no other zero on the unit
circle, so that critical point is isolated. The constant case
is excluded in the hypotheses.

If $\kappa=0$, (7) places the arc in a regular level of $S_u$,
so it is analytic. Suppose $\kappa\ne0$. The function
$s\mapsto S_u(\phi(s))$ is $C^1$ by (7). Rotate physical
coordinates and shrink the neighborhood so that
$|\partial_1 S_u|\le\delta |\partial_2 S_u|$, with a fixed
$\delta<1/2$, and $\partial_2 S_u$ bounded away from zero.
By the implicit function theorem the physical coordinates
$X,Y$ of $\phi(s)$ satisfy

$$
         |Y(s+h)-Y(s)|\le C|h|+\delta |X(s+h)-X(s)| .              \tag{8}
$$

This implies local $H^1$ regularity of the boundary parametrization.
Here is a direct verification. Return to the disk parameter angle
by a smooth local reparametrization, preserving (8) with a new
constant. On the full circle the bounded holomorphic map has
real and imaginary boundary functions $X,Y$ conjugate under
the periodic Hilbert transform, up to a constant and sign.
For a smooth real cutoff $\chi$ supported inside the interval
and $\Delta_h X=X(\cdot+h)-X$, we have

$$
             \|\chi\Delta_h X\|_2
                   \le\|\chi\Delta_h Y\|_2+C|h| .
$$

Indeed the transform has norm one by its Fourier multiplier,
and its commutator with $\chi$ has a smooth kernel proportional
to $(\chi(x)-\chi(y))\cot((x-y)/2)$. Moving the finite difference
on this kernel gives the error bound since $Y$ is bounded.
Together with (8) this bounds local difference quotients in
$L^2$. Weak compactness gives the asserted derivative.

The complex derivative $\phi'$ therefore has nontangential limits
almost everywhere on this interval, equal to the boundary
derivative, and its local nontangential maximal function is in
$L^2$. To see this on any shorter interval use the Poisson integral
for the disk map differentiated in angle. After localizing the
boundary derivative, its local part is in $L^2$ and its Poisson
extension in a fixed cone is bounded by a constant times the
Hardy–Littlewood maximal function, by summing dyadic rings. The
part supported away is smooth there. The angular derivative
recovers the complex derivative and the local coordinate change
is smooth. By (7) the boundary derivative of $\phi$ is nonzero
almost everywhere on this interval.

## 4. The next term and the tangent

We need two estimates along a vertical line at almost every $s$,

$$
                         q(s,t)=O(t^2),\qquad q_s(s,t)=o(t).
                                                                    \tag{9}
$$

Here is a proof at a point translated to zero where $\phi'$ has
a nontangential limit and where the square of its local maximal
function has bounded centered averages. The equation for the
quotient is

$$
       \Delta(p+iq)=-2 U^{-1}\nabla U\cdot\nabla(p+iq).
$$

Extend $q$ by zero below the interval. Its distributional
Laplacian $F$ has no boundary term by (4), and $|F|\le C|\phi'|$
above. Consequently on each fixed disk the scaled right sides
$F(\rho\,\cdot)$ are bounded in $L^2$ as $\rho\downarrow0$,
by integrating the maximal function bound vertically. They
converge pointwise off the horizontal line to a constant $F_0$
in the upper half-plane and zero below. In the open upper
half-plane the convergence is locally uniform by nontangential
convergence and the $C^1$ regularity of the quotient.

For completeness $\sup_{B_\rho}|q|=O(\rho^2)$ at this center.
Otherwise take record values of
$\sup_{B_\rho}|q|/\rho^2$ tending to infinity among dyadic
radii decreasing from a fixed small one. Rescale to $B_2$,
dividing by $\sup_{B_\rho}|q|$. These functions are bounded
by 4, their Laplacians tend to zero in $L^2$, and they vanish
below the line. Interior compactness gives a harmonic limit
with supremum one on the closed unit disk vanishing on an
open half, impossible. Here the interior $W^{2,2}$ estimate
and the two-dimensional Sobolev embedding give local uniform
compactness.

Now $q(\rho\,\cdot)/\rho^2$ has locally bounded suprema.
Every subsequential limit solves $\Delta q_*=F_0 1_{\{t>0\}}$
by the local $L^2$ bound and pointwise convergence of the sources.
It vanishes below and hence equals $F_0(t_+)^2/2$ by subtracting
this particular solution. In the open upper half-plane convergence
is locally in $C^1$ by the interior gradient estimate and uniform
source convergence. Evaluation at $(0,1)$ proves (9).

Along such a line integrate the tangential component in (5)
from zero to $t_j(s)$. The terms containing $q_s$ and $p_s$
contribute $o(r_j^3)$ by (9), $b_j=O(r_j^2)$, and $p_s=o(1)$.
For the other term use $p(s,t)=c(s)t+o(t)$, (4) and the limit
of $\phi'$. The result is

$$
 \int_0^{t_j(s)} J(A-\lambda_j U)_s\,dt
       =\frac{r_j^3}{3c(s)} J(u)(\phi(s))\cdot\phi'(s)+o(r_j^3).
                                                                    \tag{10}
$$

In the right side we view the boundary derivative as a real
tangent vector. The factor $1/(3c)$ comes from integrating
$(c t-r_j)^2$ up to $r_j/c$. By the sign convention for the
stream, subtract (10) from (6) to obtain its constant value
on the graph, up to the same additive constant throughout.
Use (7) to remove $S_U(s,0)$. Subtract the result at two fixed
good points with different $L$ values, and divide by $r_j^3$.
It follows that $(b_j-\kappa|\lambda_j|^2)/r_j^3$ has a finite
limit. Comparing with every other good point gives real constants
$\alpha,\beta$ with

$$
          J(u)(\phi(s))\cdot\phi'(s)=c(s)(\alpha+\beta L(s))
                     \qquad\text{almost everywhere}.            \tag{11}
$$

Finally use $L$ as parameter. It is $C^1$ with strictly positive
derivative $Rc$. The curve $\gamma(L)=\phi(s)$ is locally
absolutely continuous. By (7) and (11) it satisfies

$$
 \begin{aligned}
   \nabla S_u(\gamma)\cdot\gamma'&=-\kappa,\\
            J(u)(\gamma)\cdot\gamma'&=
                         (\alpha+\beta L)/|u(\gamma)|^2 .
 \end{aligned}
$$

The two coefficient vectors are perpendicular with the same
nonzero length. This determines $\gamma'$ by a real analytic
ordinary differential equation. The integral equation first
gives a classical solution and then analytic regularity, with
nonzero tangent. This proves the analytic arc assertion also
when $\kappa\ne0$.

## 5. Consequence for the two functions

On a shorter analytic arc the homogeneous Dirichlet solution
$a$ extends analytically through the arc by local analytic
boundary regularity, or by the
[analytic continuation estimate](a-simple-cavity-eigenvalue-is-insufficient.md).
The gradient bound from (2) implies finite Dirichlet energy there
by conformal invariance. The conformal map extends locally too,
by straightening the analytic arc and Schwarz reflection.
Thus the real Jacobian determinant of $A/U$ is real analytic
through the interval. It vanishes along every graph in (1),
since both real components are constant there. For each fixed
$s$ these zeros have distinct heights converging to zero.
Analyticity on the vertical line and then on a rectangle forces
identical vanishing on an open set. Conformality transfers this
rank bound to $a/u$.

[Checks](check_current_levels.py) evaluate the signs in the
stream identity and the coefficient in (10) for explicit
Helmholtz solutions.

**What worked.** The first comparison of the constants on the
graphs gives one smooth physical coordinate on the boundary.
The second determines the other component of the tangent.
This avoids assuming smoothness of the initial Jordan arc.

**Where this stops.** The argument requires whole complex levels
approaching the arc and a nonvanishing solution through it.
It does not preclude a single level in the interior.

# A fourth-order compatibility test at planar right-angle crossings

Fix one prescribed incident wave, any $k>0$, and either boundary condition. Consider a transverse crossing $p$ of two planar obstacle boundaries where each boundary is real analytic locally. Assume the local common exterior sector belongs to the unbounded common exterior. This note gives geometric tests at $p$ that must hold if the measured far fields agree. In particular, **two genuine circular arcs crossing orthogonally there distinguish the candidates for either boundary condition**, at every frequency. The result also applies when the rest of either obstacle is an arbitrary admissible $C^2$ curve.

## Experiment 1. Normalize the two curves

Suppose the arcs meet at a right angle. Use a local conformal coordinate $z=F(w)$, $w=x+iy$, taking $0$ to $p$ and the real axis to the first boundary arc, with the physical exterior of that obstacle above the real axis in the $w$-coordinate. A regular real-analytic parametrization of its arc extends holomorphically with nonzero derivative and gives this chart, after orienting its parameter. The ray of the second arc in that exterior has polar angle $\theta(r)$ tending to $\beta=\pi/2$.

Reparametrizing the chart by real-coefficient holomorphic local changes with derivative one, arrange

$$
 \theta(r)=\beta+c_2r^2+c_4r^4+O(r^5).
$$

Indeed a coordinate change $w\mapsto w+t w^j$ with $t$ real adds $t\operatorname{Im}(i^{j-1})r^{j-1}$ to the leading angular change and affects only higher orders thereafter. This coefficient equals $t$ for $j=2$ and $-t$ for $j=4$. The radial coordinate is changed by $O(r^j)$, which does not modify earlier angular coefficients when using the new radius. First cancel the linear angular coefficient and then the cubic coefficient. If both curves have already been carried to axes, use that chart directly.

In this chart the equation for the continued total field of obstacle 1 is

$$
 \Delta U + VU=0,\qquad V=k^2|F'(w)|^2.
$$

Its Dirichlet or Neumann condition on the real axis transforms to the same type. It holds on the second ray by trace equality from the common exterior, using Rellich and unique continuation. The field is smooth up to the first arc by local elliptic boundary regularity and analytic there by analytic boundary regularity for an analytic elliptic equation with analytic homogeneous boundary condition. For the latter input one may alternatively take the finite leading vanishing order from the conformal reflection expansion in the scratchpad's planar contact proof and use ordinary smooth boundary regularity for all subsequent one-sided Taylor coefficients. Orthogonality and conformality preserve homogeneous Neumann conditions.

**What worked.** The coordinate freedom removes two lower-order geometric terms while leaving the potential explicitly computable. Both boundary traces refer to the same physical field. **Where it stops.** A crossing hidden from the unbounded common exterior need not give the second trace.

## Experiment 2. Use two distinct vanishing orders from a single wave

The two real components of $U$ are independent as local real functions. A real linear dependence continues through the connected physical exterior, where the leading plane wave along the incidence axis has all phases and modulus one. For any nonzero real component let $n$ denote its vanishing order at the crossing, allowing $n=0$. Its first Taylor polynomial is harmonic, and its trace or normal derivative vanishes on both tangent rays. Hence $n$ is even. Its angular part is a multiple of $T_n(\theta)=\sin(n\theta)$ for Dirichlet, $n\ge2$, or $T_n(\theta)=\cos(n\theta)$ for Neumann, $n\ge0$. Normalize this multiple to one. Since each leading space is one dimensional, two independent linear combinations can be chosen with distinct vanishing orders: when the orders coincide, cancel the leading coefficient from one component. In particular at least one available order is positive.

Expand this real field as $\sum_{j\ge n}r^j p_j(\theta)$ in Taylor homogeneous terms with $p_n=T_n$. Only terms up to degree $n+4$ will be used. The coefficient $p_{n+1}$ is harmonic in the polynomial sense because the potential has not yet entered. The boundaries are straight to first angular order, so $p_{n+1}$ satisfies the homogeneous angular conditions on both axes. The odd degree $n+1$ forces $p_{n+1}=0$.

For an angular deformation $\theta=\beta+c_s r^s+O(r^{s+1})$, straight at all intermediate orders, the end value at degree $n+s$ is

$$
\begin{array}{ll}
p_{n+s}(\beta)=-c_s n\cos(n\beta), & \text{Dirichlet},\\
p_{n+s}'(\beta)=c_s n(n+s)\cos(n\beta), & \text{Neumann}.
\end{array}
$$

The second identity uses $\partial_\theta U-r^2\theta'(r)\partial_r U=0$ on the deformed ray. The conditions at angle zero are homogeneous at all orders. The identities apply first at $s=2$ and later, once $c_2=0$, at $s=4$.

At degree $n+2$ the angular equation is

$$
 p_{n+2}''+(n+2)^2 p_{n+2}=-V(0)T_n.
$$

Test against $T_{n+2}$ on $[0,\beta]$. The right side integrates to zero by orthogonality. Integrating the left side by parts twice leaves its endpoint term only. For either condition its magnitude is $n(n+2)|c_2|$ by the endpoint formulas. Use the component with $n>0$ to conclude $c_2=0$. Consequently $p_{n+2}$ satisfies homogeneous angular endpoint conditions and is a linear combination of $T_n,T_{n+2}$ by the displayed ODE.

At degree $n+4$ the forcing is the negative of $V(0)p_{n+2}+V_2(\theta)T_n$, where $r^2V_2(\theta)$ is the quadratic Taylor part of $V$. Here the possible linear-potential term times $p_{n+1}$ is zero. Against $T_{n+4}$, the contributions from $V(0)p_{n+2}$ and the $x^2,y^2$ terms integrate to zero by trigonometric orthogonality. The only surviving term from $V_2$ is $(V_{xy}(0)/2)\sin(2\theta)$. Integrating twice by parts, the endpoint identity now has the same sign for both conditions, since $\cos((n+4)\beta)=\cos(n\beta)$. It gives

$$
n(n+4)c_4=-\tfrac12 V_{xy}(0) J_n,\qquad
J_n=\int_0^{\pi/2}T_{n+4}(\theta)T_n(\theta)\sin(2\theta)\,d\theta .
$$

For $m$ divisible by four, $\int_0^{\pi/2}\cos(m\theta)\sin(2\theta)\,d\theta=4/(4-m^2)$. Applying the product identities with $m=4,2n+4$ yields

$$
J_n=
\begin{cases}
-n(n+4)/(6(n+1)(n+3)) & \text{Dirichlet},\\
-(n(n+4)+6)/(6(n+1)(n+3)) & \text{Neumann}.
\end{cases}
$$

For the Dirichlet condition, $c_4=V_{xy}(0)/(12(n+1)(n+3))$. For the Neumann condition with $n>0$, multiply that quotient by $1+6/(n(n+4))$. Both proportionality factors are strictly decreasing in positive $n$. The distinct available orders therefore force both $V_{xy}(0)=0$ and $c_4=0$. If one Neumann order is zero, its endpoint identity directly gives $V_{xy}(0)=0$ because $J_0=-1/3$. The other positive order gives $c_4=0$.

As a numerical check, composite midpoint quadrature with 4096 equal subintervals reproduced all 21 displayed values of $J_n$ for even orders $0$ through $20$ and their applicable boundary conditions to absolute error below $10^{-7}$. The exact product integrals above establish the formula for every order.

**What worked.** Every normalized chart at an exposed orthogonal crossing must satisfy all three conditions

$$c_2=0,\qquad c_4=0,\qquad \partial_{xy}|F'|^2(0)=0.$$

The two independent phases from one prescribed incident wave prevent cancellation of curvature information against the transformed potential. **Where it stops.** The three conditions give necessary information about finite jets. Straight perpendicular lines satisfy them and support both local boundary conditions for suitable Helmholtz solutions.

## Experiment 3. Test genuine circular arcs

Two distinct genuine circles crossing orthogonally have a second distinct intersection on their full supporting circles. Send their first intersection to zero and their second to infinity by a Möbius map, then rotate and scale to send their images to the two axes. Its inverse has the form

$$
 F(w)=p+\frac{A w}{1-bw},\qquad A\ne0.
$$

Both axes have genuine circles as images. Thus the pole $1/b$ lies on neither axis, since a line through the pole maps to a line. Both $\Re b$ and $\Im b$ are nonzero. Here $c_2=c_4=0$ and

$$
 V(w)=k^2 |A|^2 |1-bw|^{-4},\qquad
 V_{xy}(0)=-24 k^2|A|^2(\Re b)(\Im b)\ne0.
$$

Indeed the quadratic part of $V/(k^2|A|^2)$ is $3b^2w^2+4|b|^2|w|^2+3\bar b^2\bar w^2$. This contradicts Experiment 2. In this circular case, with the axes exactly straight, the degree $n+4$ identity and $J_n\ne0$ even exclude a single nonzero real analytic local solution with both wall conditions.

**What worked.** The positive wavenumber supplies a mixed derivative that detects two finite curvature radii at a right angle. A straight-line wall paired with a circle can have $V_{xy}=0$, in agreement with separable circular harmonics. **Where it stops.** Strictly nested circles or curves have no crossing to examine. General oblique rational angles require different compatibility equations.

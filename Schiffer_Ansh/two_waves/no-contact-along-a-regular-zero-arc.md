# No contact anywhere along a regular zero arc

We remove the determinant condition in [the shrinking-gap proof](when-components-approach-a-zero-wall.md). The normal derivatives may agree in direction to any finite order at the point of contact. Instead of the first derivative change, we use a whole interval of values near the nearest body. The result is local and needs only two independent real limiting solutions.

## 1. Statement

In a fixed disk in the plane let $\Gamma_n$ be $C^2$ graphs $x=g_n(y)$ converging in $C^2$, with $g_n(0)=g_n'(0)=0$. Let $C_n$ consist of finitely many separated sound-soft bodies with $C^2$ boundaries on the outer side $x>g_n(y)$. No uniform number, capacity or shape bound is required. Suppose locally
$$
   (h_n,0)\in\partial C_n,\qquad
     \operatorname{dist}(C_n,\Gamma_n)\ge h_n>0,\qquad h_n\to0.    \tag{1}
$$
Thus the origin is a closest point on the wall in coordinates translating and rotating with the configuration.

Let $u_n,v_n$ be real solutions of $(\Delta+k^2)w=0$, $k>0$ fixed, off $\overline C_n$ in the disk, with zero values on $\partial C_n$ and $\Gamma_n$. They solve the equation through the graph. Extend them by zero in $C_n$. Suppose that in $L^2$ on the disk
$$
         u_n\to u_*,\qquad v_n\to v_*,
$$
where $u_*,v_*$ are **independent** real Helmholtz solutions throughout the disk.

**Theorem.** If at least one of $\nabla u_*(0),\nabla v_*(0)$ is nonzero, (1) is impossible.

For instance, take the real and imaginary parts of a limiting total field for one physical plane wave on a connected exterior. Their independence on any fluid disk follows by continuation to infinity, where no nonzero real combination of the incident cosine and sine decays. Thus under the convergence above an approaching component can only reach a zero at which **both** gradients vanish. With two measured fields, any nonzero limiting gradient in the four real parts suffices, by taking an independent partner. The local assumptions are on the field of the smaller obstacle at a second zero wall. No varying incident direction is used.

On a neighborhood of a compact regular subarc, if such convergence and local graph bounds hold and closest points stay on that subarc, the conclusion gives a uniform positive lower bound on the gap along the sequence. Otherwise take a convergent subsequence of closest points and use their moving normal coordinates.

## 2. A nonzero second field at the scale of the gap

Use the estimates of [Section 3 of the shrinking-gap proof](when-components-approach-a-zero-wall.md). To clarify the dependence, we recall precisely what is needed from that argument. The absolute-value mean estimate and (7) there give uniform local boundedness and local $H^1$ bounds after extension by zero. On the inner side the homogeneous Dirichlet gradient Hölder estimate on uniformly $C^2$ graphs gives bounded $C^{1,\alpha}$ norms up to the edge on smaller disks, as in [the boundary estimates here](continuation-through-the-inner-wall.md). In particular the limits vanish on the limiting graph and we have convergence of first derivatives there from inside by compactness. Make convergent, uniformly invertible real changes of the pair to arrange
$$
                     \partial_x u_n(0)=1,\qquad \nabla v_n(0)=0 .
                                                                    \tag{2}
$$
The zero tangential derivatives follow from the graphs. The new $v_*$ is still nonzero as a solution, but its order $m$ at zero can be any integer at least two. It is finite by analyticity.

Here are the two conclusions of that argument for any $\rho_n\to0$. Write $X=x/\rho_n$, $Y=y/\rho_n$.

1. $U_n=u_n(\rho_n X,\rho_n Y)/\rho_n\to X$ locally in $L^2$.
2. If $V_n$ are real multiples of $v_n(\rho_n X,\rho_n Y)$ bounded in $L^2$ on a fixed disk, they have subsequential limits in $L^2$ on smaller disks, and **every limit is harmonic throughout the disk**.

Neither part uses a second-order expansion for $v_n$. For the first, the inner expansion $u_n=x+O(|(x,y)|^{1+\alpha})$ follows from (2). Upper and lower distance barriers on circles of arbitrarily small fixed radii give $0\le U\le X$ on the outer half for a subsequential limit. Taking the absolute value on just the outer side preserves the subsolution inequality because the normal derivative is positive on the wall. Thus $X-U$ is nonnegative superharmonic and vanishes on the inner half, forcing $U=X$. For the second conclusion the mean and energy estimates give uniform boundedness and compactness on smaller disks. There the distance bound gives $|V|\le C X$ outside and bounded normal derivatives of $V_n$ on the wall. For small fixed $\epsilon>0$ one can apply the outer absolute value to $U_n\pm\epsilon V_n$. It does not change the limits. This gives $\Delta(X\pm\epsilon V)\ge0$, hence harmonicity.

### A comparison on three disks

For a function $f$ put
$$
          L_f(s)=\left(\frac{1}{\pi s^2}\int_{B_s}|f|^2\right)^{1/2},
             \qquad L_n=L_{v_n},\qquad D=m+\tfrac12 .
$$
There is a fixed small $s_0>0$ such that for all sufficiently large $n$,
$$
                L_n(s)\le 2^D L_n(s/2)
                    \qquad (s=s_0, s_0/2,s_0/4,\ldots).           \tag{3}
$$
Indeed choose $s_0$ so the strict inequality holds for $v_*$ at all these radii, since $L_{v_*}(s)$ is asymptotic to a positive constant times $s^m$. If the assertion fails take the first bad dyadic radius $s=s_n$ along a subsequence. Then $s_n\to0$ by convergence at each fixed radius, and
$$
        L_n(2s_n)\le 2^D L_n(s_n),\qquad
        L_n(s_n/2)<2^{-D}L_n(s_n).
$$
The middle norm is positive. Scale by $s_n$ and divide by $L_n(s_n)$. By the second conclusion above there is a harmonic limit $P$ in $B_2$ with
$$
           L_P(1)=1,\qquad L_P(1/2)\le 2^{-D},\qquad
                                  L_P(2)\le 2^D .
$$
For the last bound first integrate over smaller disks and then exhaust $B_2$. For a real harmonic function the expansion in homogeneous harmonics gives $L_P(t)^2=\sum_{\ell\ge0}c_\ell t^{2\ell}$ with $c_\ell\ge0$, by orthogonality. Cauchy–Schwarz yields
$$
                           L_P(1)^2\le L_P(1/2)L_P(2).
$$
Equality is forced. Equality requires a single nonzero $c_\ell$, so $2^\ell=2^D$, impossible for the noninteger $D$. This proves (3).

Now choose a dyadic $s_n$ with $h_n\le s_n<2h_n$. Use the scale $\rho_n=h_n$ and set
$$
         U_n=\frac{u_n(h_n X,h_n Y)}{h_n},\qquad
         V_n=\frac{v_n(h_n X,h_n Y)}{L_n(s_n)} .
$$
The denominator is positive by (3) and convergence at $s_0$. The bounds (3) give bounded $L^2$ norms on every fixed disk, by taking successively larger dyadic radii. Pass to limits $X,P$ where $P$ is harmonic on the whole plane. Moreover
$$
     \int_{B_2}|V_n|^2\ge \pi(s_n/h_n)^2\ge\pi ,
$$
so $P\not\equiv0$. Every compact subset of $X<1$ is free of the scaled bodies for large $n$ by (1) and convergence of the scaled signed distance to $X$. Here the convergence is smooth by interior estimates with wave number $\kappa_n=k h_n$. Hence
$$
                P(0,Y)=0,\qquad \nabla P(0,0)=0 .                 \tag{4}
$$
Only the existence of this nonzero harmonic limit is needed below.

## 3. Values on the entire last segment

The nearest point in scaled coordinates is $p=(1,0)$. We will follow the real segment $0\le s<1$ **without stopping at a prescribed derivative**. Write $F_n$ for either $U_n$ or $V_n$, and $F$ for its limit $X$ or $P$. We first show
$$
 \begin{aligned}
  &0\le U_n(s)\le 1+o(1) \quad\text{near }p,\\
  &V_n(s)-P(p)U_n(s)\to0\quad\text{along every sequence }s\to1,\\
  &\int_0^1|\nabla F_n(s)|\,ds\le C,\qquad
    \sup_{0\le s<1}\left|\int_0^s
                     \partial_Y(F_n-F)(t,0)\,dt\right|=o(1).
 \end{aligned}                                                     \tag{5}
$$
On the ray an argument $s$ alone means the point $(s,0)$.

For any small fixed $\delta>0$ choose a circle about $p$ with radius between $\delta$ and $2\delta$ on which the fields converge uniformly to their references. This is the circle averaging argument of [Section 4 here](when-components-approach-a-zero-wall.md), using the local energy estimate and strong $L^2$ convergence. The circle misses the bodies since $U_n$ is positive there. In its interior,
$$
        U_n\ge0,\qquad
        |V_n-P(p)U_n|\le (C\delta+o(1))U_n                        \tag{6}
$$
by comparison at wave number $\kappa_n$. The constant is independent of small $\delta$ by smoothness at $p$. Also $U_n\le1+2\delta+o(1)$ inside. For example compare with the positive radial solution taking the upper rim bound on the circle, whose ratio to that bound converges uniformly to one as $\kappa_n\to0$. This gives the first two conclusions in (5), using interior convergence before reaching any fixed such disk.

For the integrals, work with one such fixed disk and a slightly smaller concentric disk. The measure $\mu_n=(\Delta+\kappa_n^2)U_n$ on the bodies is nonnegative there. For $\sigma_n=(\Delta+\kappa_n^2)F_n$ we have $|d\sigma_n|\le C d\mu_n$ by (6) and comparison of normal derivatives. Both masses in total variation tend to zero on the smaller disk by distributional convergence and positivity. On a still smaller disk, as in [equation (10) of the gap proof](when-components-approach-a-zero-wall.md),
$$
           F_n(X,Y)= F(X,Y)
          +\frac{1}{2\pi}\int\log|(X,Y)-q|\,d\sigma_n(q)
          +o_{C^1}(1),                                             \tag{7}
$$
where the measures are restricted to the smaller disk. This uses only harmonicity of $F$, the small volume term $-\kappa_n^2 F_n$, and local $L^2$ convergence. Apply (7) at $p$ to $U_n$, using its zero boundary value. All distances to the restricted sources are less than one. We get
$$
                 \int\log(1/|p-q|)\,d\mu_n(q)=2\pi+o(1).
$$
The potential is continuous at $p$ for each configuration by the smooth boundary and the logarithmic kernel.

Since $|q|\ge1$, we have $|s-q|\ge1-s$ and $|p-q|\le2|s-q|$ for $0\le s\le1$. The integrated cost of $1/|s-q|$ is at most $C(1+\log(1/|p-q|))$ for the restricted sources. This proves the absolute integral bound in (5) by (7). For the transverse derivative the absolute integral of the singular kernel is bounded by
$$
               \int_0^1\frac{|\Im q|}{(s-\Re q)^2+(\Im q)^2}\,ds
                          \le\pi
$$
with zero integrand for real sources off the segment. This time the small masses suffice. The parts of the integrals before the final small disk use ordinary interior convergence. This proves (5).

## 4. The common zero would make the second field linear

Write $z=X+iY$, $w=X-iY$, and use $\Phi_n^F$ for the complex continuation of $F_n$, with $\Phi^F$ the corresponding harmonic limit. The latter is an entire sum of a function of $z$ and a function of $w$, since the physical limit is entire harmonic on the plane. We claim
$$
            \Phi_n^F(s,w)=\Phi^F(s,w)
                      +\tfrac12(F_n(s)-F(s))+o(1)                \tag{8}
$$
uniformly for $0\le s<1$ and $w$ in a fixed small complex neighborhood of $[-1,0]$.

To verify (8), use a simply connected patch in the scaled fluid containing the reflected neighborhood and the real segment up to any desired point short of $1$. The choices are consistent by taking the base neighborhood fixed and appending a thin straight tube in the open unit disk. Product continuation from the physical diagonal and the triangle integral of [equation (6) here](finite-data-for-nested-matches.md) apply. Join $\bar w$ to $s$ through zero. The physical values are bounded, and the integral of the absolute first derivatives along the path is bounded by (5) and interior convergence. Thus all product values on the triangle are uniformly bounded. The constant is independent of the tube width since the integral estimate uses just the path length, the diagonal data and the mixed coefficient. Consequently
$$
                 (\Phi_n^F)_{zw}=-\kappa_n^2\Phi_n^F/4=o(1)
$$
there. In particular at $(t,0)$ the $z$ derivative differs from its value on the physical diagonal $(t,t)$ by $o(1)$ uniformly for $0\le t<1$. At $(s,w)$ the $w$ derivative differs from its value at $(\bar w,w)$ by $o(1)$, so it converges uniformly to the reference $w$ derivative. Integrate first in $z$ from $(0,0)$ to $(s,0)$. The diagonal derivative is $(\partial_X-i\partial_Y)F_n/2$. The $X$ integral gives half the physical change and the transverse error tends to zero by (5). Integrating next from $(s,0)$ to $(s,w)$ proves (8).

For the first field, (8) reads
$$
                     \Phi_n^X(s,w)=\tfrac12(w+U_n(s))+o(1).
$$
The numbers $-U_n(s)$ stay within $o(1)$ of $[-1,0]$ by (5) and interior convergence. Rouché's theorem on a fixed small circle about each $-U_n(s)$ inside the neighborhood gives exactly one simple root in that circle. These roots $w=T_n(s)$ satisfy
$$
                       T_n(s)=-U_n(s)+o(1)                       \tag{9}
$$
uniformly. They form a holomorphic graph locally along the entire segment by uniqueness, continuity of $U_n(s)$ and the simple-root equation. At zero the graph contains the scaled physical zero arc because the first gradient is nonzero. Substitution into the second field and the identity theorem give
$$
                           \Phi_n^P(s,T_n(s))=0
                               \qquad (0\le s<1).                 \tag{10}
$$

Fix any $0<t<1$. For each sufficiently large $n$ take the last point $s_n<1$ with $U_n(s_n)=t$. It exists because $U_n(1)=0$ and $U_n(s)\to s$ at every fixed $s<1$. For the same reason $s_n\to1$. Equations (5), (8)–(10) give
$$
                     \Phi^P(1,-t)+\tfrac12 P(p)(t-1)=0
                                    \qquad(0<t<1).                \tag{11}
$$
Write $\Phi^P(z,w)=A(z)+B(w)$. Equation (11) forces $B$ to be affine by the identity theorem. By (4), $A(z)+B(-z)=0$ first on the imaginary axis and hence everywhere. Therefore $A$ too is affine. The zero value and zero gradient at the origin now force $P\equiv0$, contrary to its normalization. This proves the theorem.

**What worked.** The comparison on three disks prevents loss of the second independent field at an arbitrarily tiny gap. Testing only the slope at $p$ could miss a nonlinear harmonic limit. Using every value between 0 and 1 in (11) rules out all such limits simultaneously. The [checks](check_regular_contact.py) give an explicit polynomial for which the slope test alone fails and verify the interval identity on polynomial bases.

**Limit.** If all limiting gradients vanish, the first rescaling need not give $X$ and the positive comparison near $p$ is no longer available by this proof. The theorem concerns approaches to a second zero wall under local convergence. It gives no direct contradiction for an isolated pair of fixed, separated obstacles.

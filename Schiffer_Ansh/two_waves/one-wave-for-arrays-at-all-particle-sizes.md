# One wave identifies planar arrays at every particle size

Use closed planar sound-soft solids with $C^2$ boundaries and connected exterior. The data are the full complex far field at one prescribed incident direction. Scale distances by $k$ so $k=1$.

**Theorem 1.** Fix $a>0$. Put
$$
       x_j=a\cos\frac{(2j-1)\pi}{2N},\qquad
       b_N=\frac{a}{4N^2},\qquad 1\le j\le N.                     \tag{1}
$$
Choose any nonempty admissible solid inside $\overline B_{b_N/2}(0)$. At each $x_j$ place a copy translated to $x_j$ after any orthogonal transformation about the origin. For **all sufficiently large $N$ depending only on $a$**, their union is determined by **any one incident plane wave** against every admissible competitor.

The template can change with $N$ and can have arbitrarily many components. There is no lower bound on particle size. For example the theorem covers all choices of common disk radius $0<r_N\le b_N/2$, including $r_N=\exp(-\alpha N)$ for any fixed $\alpha>0$ and large $N$. The latter have strictly intermediate limiting logarithmic capacity by [formula (7) of the capacity argument](one-wave-near-a-segment-by-capacity.md#3-many-small-pieces-and-the-transition-in-size). Both prescribed waves are therefore more than sufficient on these arrays, even when their directions are opposite.

## 1. A criterion allowing different shapes

Consider a finite family of disjoint closed disks $B_j$ containing an obstacle $D$ in their interiors, with each $D\cap B_j$ nonempty. On each disk let $\psi$ equal zero on the solid, one on the outer circle and be harmonic between them. Put $\psi=1$ off the disks. Define
$$
     m_j=\int_{B_j}|\nabla\psi|^2,\qquad M=\sum_j m_j,\qquad
     d\nu=\frac1M\sum_j \partial_n\psi\,ds\big|_{\partial B_j},    \tag{2}
$$
with $n$ pointing out of the disk. The derivative is taken from inside. Integration by parts and the maximum principle show that $\nu$ is a probability and the mass on each circle is $m_j/M$. For any compactly supported $H^1$ function $f$ vanishing on the solid,
$$
                  \int\nabla\psi\cdot\nabla f=M\int f\,d\nu.      \tag{3}
$$
Here $ds$ denotes arclength and the traces are Sobolev traces. A different solution $\psi$ is used for each configuration.

Write $I=[-a,a]$ and let $\mu_I$ be normalized angular measure transported to $I$ by $\theta\mapsto a\cos\theta$, $0<\theta<\pi$. Denote logarithmic energy by $\mathcal E$ as in the [capacity argument](one-wave-near-a-segment-by-capacity.md#1-estimates-for-logarithmic-energy).

**Theorem 2.** There exists $\delta(a)>0$ such that any one plane wave determines $D$ against every admissible competitor if
$$
    \bigcup_j B_j\subset\{z:\operatorname{dist}(z,I)<\delta\},
               \qquad \mathcal E(\nu)\le\log(2/a)+\delta.         \tag{4}
$$
There is no condition on $M$.

First derive Theorem 1. Take the disks of radii $b_N$ from (1). Distinct centers satisfy
$$
      |x_j-x_l|\ge2a\sin^2\frac{|j-l|\pi}{2N}
                        \ge 2a |j-l|^2/N^2 .
$$
All $m_j$ are equal by invariance. On each circle the conditional probability in (2) has density at most three times normalized arclength. Indeed for any nonnegative smooth outer boundary data, take their harmonic extension $h$ to the full disk. Green's identity for $\psi,h$ shows
$$
      \int_{\partial B_j}h\partial_n\psi
             =\int_{\partial(D\cap B_j)} h\partial_{n_D}\psi ,
$$
where $n_D$ points into the fluid. The right-hand weight is nonnegative and has mass $m_j$. At every point of the inner half disk, $h$ is bounded by three times the outer average by the disk Poisson kernel. This proves the density bound.

Consequently the self-energy of each conditional probability is at most $\log(1/b_N)+C$, by integrability of the logarithmic singularity after scaling. The cross energy between two different circles differs from $\log(1/|x_j-x_l|)$ by at most $C/|j-l|^2$ by the separation estimate. Thus
$$
      \mathcal E(\nu)\le
      \frac{\log(1/b_N)}{N}+\frac1{N^2}
                 \sum_{j\ne l}\log\frac1{|x_j-x_l|}+O(N^{-1})
             =\log(2/a)+o(1)
$$
uniformly in the template. The last equality is the product calculation in [formula (6) of the capacity argument](one-wave-near-a-segment-by-capacity.md#3-many-small-pieces-and-the-transition-in-size). This proves (4) eventually. Equal values of $m_j$ alone suffice in this deduction, so the shapes may also differ if they have equal energies in the cells and fit in the inner half disks.

## 2. The limiting field

Suppose (4) holds with $\delta_l\to0$ but there are distinct matching competitors. Index the configurations by $l$. Pass to a subsequence with converging incident directions and
$$
                           M_l\to M_*\in[0,\infty].
$$
Let $U_l$ denote the total fields extended by zero. By [Section 5 of the segment proof](two-nonparallel-waves-near-any-segment.md#5-passing-from-thin-obstacles-to-the-segment) the $U_l$ are bounded in $H^1$ on every fixed ball. That energy argument needs only eventual absence of the material on compact sets off $I$, since $I$ has zero area and connected complement. Extract a weak local $H^1$, strong local $L^2$ and almost everywhere limit $U$. It solves Helmholtz off $I$ and is the limiting incident plane plus an outgoing field near infinity.

By [formulas (2)–(4) of the capacity argument](one-wave-near-a-segment-by-capacity.md#1-estimates-for-logarithmic-energy) we have
$$
   \mathcal E(\nu_l-\mu_I)\to0,\qquad
       \int f_l\,d(\nu_l-\mu_I)\to0                              \tag{5}
$$
for continuous functions $f_l$ of fixed compact support bounded in $H^1$. Indeed the function $g_I$ there tends uniformly to zero on the supports in (4). The integral against $\mu_I$ is a bounded functional on $H^1$ of any ball containing $I$ in its interior. This follows by the trace theorem and the one-dimensional embedding of $H^{1/2}$ into $L^4$, since the density $1/(\pi\sqrt{a^2-t^2})$ is in $L^{4/3}(-a,a)$.

If $M_*=\infty$, apply (3) to $|U_l|$ times a fixed smooth cutoff equal to one near $I$. The right side divided by $M_l$ is bounded by $C/\sqrt{M_l}$ by Cauchy–Schwarz. Thus (5) gives $\int |U_l|\,d\mu_I\to0$, forcing $U|_I=0$ by weak trace convergence. The [one-wave segment theorem](one-wave-near-any-segment.md) excludes any real analytic zero arc off $I$ in this case.

Suppose $M_*<\infty$. The functions $\psi_l$ tend strongly to one locally in $L^2$ because $0\le\psi_l\le1$ and the union of the disks has area tending to zero. Also $\|\nabla\psi_l\|_2^2=M_l$ is bounded. For a smooth compactly supported test $\varphi$, use $\psi_l\varphi$ in the weak equation for $U_l$ and then apply (3) with $f=U_l\varphi$. This yields
$$
  0=\int \psi_l(\nabla U_l\cdot\nabla\varphi-U_l\varphi)
       +M_l\int U_l\varphi\,d\nu_l
       -\int U_l\nabla\psi_l\cdot\nabla\varphi.
$$
The last integral tends to zero by strong $L^2$ convergence of $U_l$ and shrinking area of the support of the gradient. Using (5) and weak trace convergence now gives
$$
     \int(\nabla U\cdot\nabla\varphi-U\varphi)
                       +M_*\int_I U\varphi\,d\mu_I=0 .             \tag{6}
$$
This extends by continuity to compactly supported $H^1$ tests by the same trace embedding with $L^8$ for the two factors. For $M_*=0$ the unique solution with the given incident wave is the incident wave itself. We next exclude zero arcs off $I$ also for $0<M_*<\infty$.

## 3. Continuation of the field in (6)

Use $s=x+i\theta$, $\Phi(s)=a\cosh s$, $V(s)=U(\Phi(s))$ for $x>0$. We work modulo $2\pi$ in $\theta$. The pullback is locally $H^1$ up to $x=0$. This follows by conformal invariance of Dirichlet energy and local integrability of $|U(z)|^2/|z\mp a|$ at the endpoints using finite-exponent Sobolev embeddings. The trace at zero is even in $\theta$ since $U$ is a single $H^1$ function across $I$.

Test (6) in these coordinates with any smooth function $\eta$ of bounded $x$ support up to $x=0$ having even trace there. Indeed the corresponding test in the plane is $H^1$ off the endpoints by agreement of the two traces. It is bounded and of finite Dirichlet energy at the endpoints, so extends across them by logarithmic cutoffs. Since $|\Phi'|^2=(a^2/2)(\cosh 2x-\cos 2\theta)$, (6) becomes
$$
   \int_{x>0}(\nabla V\cdot\nabla\eta-|\Phi'|^2 V\eta)\,dx\,d\theta
      +\beta\int_0^{2\pi} V(0,\theta)\eta(0,\theta)\,d\theta=0,
                  \qquad \beta=M_* /(2\pi).                      \tag{7}
$$
The factor $2\pi$ accounts for the two preimages of the interior of the segment on the boundary circle.

Use real orthonormal periodic eigenfunctions $Y$ of
$$
             -\partial_\theta^2+(a^2/2)\cos 2\theta
$$
of definite parity, with eigenvalues $\lambda$. For $f(x)=\int_0^{2\pi} V(x,\theta)Y(\theta)\,d\theta$ set $Q(x)=(a^2/2)\cosh 2x$. The weak equation first implies that each coefficient extends smoothly to $x=0$ by its ordinary equation. Testing (7) in an even mode with arbitrary endpoint value, and using evenness of the trace in odd modes, gives
$$
  f''=(\lambda-Q)f,\qquad
  \begin{cases}
        f'(0)=\beta f(0)&\text{for even }Y,\\
        f(0)=0&\text{for odd }Y.
  \end{cases}                                                     \tag{8}
$$
Continue each coefficient by the ordinary equation to all real $x$. We verify that these extensions give a smooth periodic solution on the whole cylinder with
$$
                    |V|+|\nabla V|\le C\exp(Ce^{|x|}).             \tag{9}
$$

When $t\ge0$ and $\lambda\ge Q(t)$ we have
$$
           |f(-t)|\le |f(t)|,\qquad |f'(-t)|\le |f'(t)|.           \tag{10}
$$
For odd modes the extension is odd. For even modes write $f(t)=f(0)(c(t)+\beta h(t))$, where $c,h$ have initial data $(1,0),(0,1)$ respectively. They and their derivatives are nonnegative on $[0,t]$ by the nonnegative coefficient in (8), for instance by iterating the integrated equation. As $c$ is even and $h$ odd, (10) follows from $\beta\ge0$. On $[0,t]$ both $|f|$ and $|f'|$ are nondecreasing in either parity.

For clarity, the smoothness and growth estimates for the sums follow as follows.

* On $[-T,T]$, $T\ge1$, all modes with $\lambda\ge Q(T)$ are bounded in value and first derivative by their respective bounds at $T$. At $T$ the physical field is smooth on the ellipse, so the coefficients of $V$ and $V_x$ decrease faster than any power of $1+|\lambda|$, by repeated integration against the angular operator. All higher derivatives in $x$ on this interval cost at most polynomial factors in $1+|\lambda|$ by (8). The same polynomial bounds hold for $Y$ and any fixed number of derivatives by its ordinary equation, normalization and Sobolev embedding. The eigenvalues grow quadratically in their ordered index by comparison with the periodic Laplacian and the bounded potential. Thus all differentiated sums converge uniformly on compact cylinders. The remaining modes there are finite in number.
* At variable $t\ge1$, the angular derivatives of $V(t,\cdot)$ and $V_x(t,\cdot)$ of each fixed order are bounded by $C_p e^{C_p t}$, by the plane wave and the exterior Green formula with the chain rule, enlarging constants on compact intervals. The preceding coefficient estimate at $T=t$ therefore bounds the sum for $\lambda\ge Q(t)$ in value and first derivatives at $-t$ by $C e^{Ct}$.
* For the remaining modes let $t_0=0$ if $\lambda\le Q(0)$ and otherwise solve $Q(t_0)=\lambda$. At $-t_0$ the value and derivative are bounded by $Ce^{Ct_0}$, using (10) and the physical bounds for $t_0\ge1$, and compact smoothness for $t_0<1$. On $t_0\le r\le t$ use the vector $(f(-r),e^{-r} f'(-r))$. Its first order system has matrix norm at most $C e^r$, since $|\lambda-Q(r)|\le C e^{2r}$ by the fixed lower eigenvalue bound. Integration gives a bound $C\exp(Ce^t)$ for both components. There are $O(1+e^t)$ such modes and all needed angular factors are at most polynomial in $1+e^t$. This proves (9).

By [the one-sided continuation theorem](one-sided-continuation-in-elliptic-coordinates.md), a real analytic zero arc off $I$ would give a whole zero ellipse $x=t>0$. For each mode $f(t)=0$. Integration of (8) against $\bar f$ gives
$$
  \int_0^t (|f'|^2+(\lambda-Q)|f|^2)\,dx
                            +\beta|f(0)|^2=0 .
$$
This holds in both parities. All $\lambda>Q(t)$ are excluded, leaving only finitely many angular modes for all $x$. The incident plane on the expanding ellipses tends weakly to zero in angular $L^2$ by integration away from its two stationary angles, with arbitrarily small neighborhoods of these angles removed first. Its norm is constant and the scattered trace tends uniformly to zero. This contradicts finite dimensionality. Hence there is no real analytic zero arc off $I$.

## 4. Finishing the comparison

In all cases the zeros of $U$ are locally finite off $I$ by the analytic nodal argument in [Section 5 of the segment proof](two-nonparallel-waves-near-any-segment.md#5-passing-from-thin-obstacles-to-the-segment). That section now gives the contradiction with just one field. In detail the far bound from the fixed enclosing sphere confines the competitors. A competitor contained in the true obstacle is impossible for large $l$ by the Dirichlet eigenvalue area bound since the true area tends to zero. Otherwise a component of the exterior of the true obstacle outside the closure of the unbounded common exterior carries a restriction of $U_l$ with zero Dirichlet data, and has area bounded below. Its extension by zero has a subsequential nonzero strong $L^2$ limit $W$ bounded in $H^1$ and supported in a fixed ball, as $U$ is nonzero almost everywhere. The quotient $W/U$ is a locally $H^1$ indicator off $I$ and the isolated zeros, so is constant on that connected set. It vanishes at infinity, a contradiction. This proves both theorems. $\square$

**What worked.** The energy $M$ records the effect of all the small pieces. The normalized outer flux controls the limiting angular distribution regardless of the value of $M$. For finite positive $M_*$ the two sides of the segment give one constant coefficient in (7). Its sign controls continuation of the large angular modes by (10).

**What did not suffice.** The total logarithmic capacity of the solid alone leaves an intermediate regime. Here the spatial distribution in (4) is essential to the proof. General arrays can have a nonconstant coefficient in (7), coupling different angular modes. The result gives no numerical threshold for $N$. The [checks](check_all_particle_sizes.py) test the flux normalization, geometry, signs, critical scale and continued radial estimates.

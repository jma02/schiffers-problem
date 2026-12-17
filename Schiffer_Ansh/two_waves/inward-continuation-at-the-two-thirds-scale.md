# Inward continuation over a larger collar of a convex planar obstacle

Let $D$ be a fixed bounded strictly convex planar sound-soft obstacle with **real analytic boundary of strictly positive curvature**. Let $U$ be its physical total field for a plane wave $e^{ikd\cdot x}$, with $d$ fixed, and $\nu$ its outward unit normal. Write
$$
                         l_k=\left(\frac{\log k}{k}\right)^{2/3}.
$$

**Theorem.** For every fixed $B>0$ and compact subarc $J$ of the illuminated side $d\cdot\nu<0$, the following holds at all sufficiently large $k$. The field continues through the boundary and
$$
            |U(p-\rho\nu(p))|\ge c_J \rho,\qquad
                   p\in J,\quad 0<\rho\le B l_k .                   \tag{1}
$$
Consequently any strictly contained sound-soft competitor $K\Subset D$ giving the same full complex far field at this direction misses the entire indicated closed collar. There is no assumption on the number, curvature or separation of its components beyond admissibility.

For **two** distinct prescribed directions use the union of the corresponding patches. For example, with opposite directions one may take every point satisfying $|d\cdot\nu|\ge\eta$ for any fixed $0<\eta<1$. On any sequence of strictly nested matches with $k\to\infty$,
$$
        \frac{\min_{p\in J}\operatorname{dist}(p,\overline K)}{l_k}
             \longrightarrow\infty,\qquad
        \frac{|D\setminus K|}{l_k}\longrightarrow\infty             \tag{2}
$$
for compact illuminated subarcs $J$. For the area assertion use a patch of positive length. Use a slightly larger compact illuminated patch for the distance assertion, by the smooth tubular projection. At each $k$ this uses only the original incident fields at that frequency.

The [earlier illuminated collar calculation](../scratchpad2/inner-clearance-on-an-illuminated-analytic-arc.md) gives arbitrary fixed multiples of $\log k/k$ and only needs analyticity on a local patch for continuation. We require a globally analytic wall. The new point is to propagate tangential frequencies separately. Counting all of them as growing at rate $k$ loses the larger depth in (1).

## 1. Coordinates and real exterior data

Parametrize the boundary counterclockwise by arclength $s$ of period $P$. Regard the parametrization $\gamma$ as complex valued. Its holomorphic extension gives conformal coordinates $X(s,t)=\gamma(s+it)$ in a fixed collar, with $t>0$ inward. This follows from $|\gamma'|=1$ on the real line, compactness and the local inverse theorem. In these coordinates the equation for $u=U\circ X$ is
$$
      u_{tt}+u_{ss}+k^2 u=-k^2 b(s,t)u,\quad
          b=|\gamma'(s+it)|^2-1,\qquad u(s,0)=0.                    \tag{3}
$$
For some $\sigma>0$ and all sufficiently small real $t$ the Fourier coefficients on the circle of length $P$ satisfy
$$
           \sum_{\xi} e^{\sigma|\xi|}|\widehat b(\xi,t)|\le C|t|,
                             \qquad \xi\in(2\pi/P)\mathbb Z.        \tag{4}
$$
Indeed extend the two factors as $\gamma'(s+it)$ and $\overline{\gamma'(\bar s+it)}$ in complex $s$ on a common strip. Their product equals one at $t=0$ by analyticity. Shift the Fourier contour in a smaller strip.

We use two facts about the exterior at real points.

1. The field is polynomially bounded in $k$ in the fixed exterior collar.
2. On any compact illuminated subarc there is, for every integer $N$, a finite reflected-ray approximation $W_N$ defined on both sides, zero on the wall, with
$$
 \begin{split}
 \|\partial_t (u-W_N)(\cdot,0)\|_{C^j}&=O_{N,j}(k^{-N}),\\
 \|(\partial_t^2+\partial_s^2+k^2(1+b))W_N\|_{L^\infty}&=O_N(k^{-N}).
 \end{split}                                                        \tag{5}
$$
Here and below choose enough terms for the requested finite orders of precision. The approximation consists of the incident wave and one reflected phase times a finite classical amplitude. Both phases have $s$-derivative bounded in absolute value by $1-c$ on a slightly smaller patch for small $|t|$, since their boundary tangential derivatives agree and $|d\cdot\nu|$ is bounded below there.

We recall details to fix precisely the exterior input. For the outward normal current the function $k^{-1}e^{-ikd\cdot y}\partial_\nu U(y)$ has globally polynomial derivative bounds of order $O_j(k^{j/3})$, a classical expansion on each compact illuminated patch and rapid decay on compact shadow patches. See [Ecevit and Eruslu, Theorem 1](https://arxiv.org/pdf/1609.02216#page=5) and the [illuminated ray calculation](../scratchpad/illuminated-rays.md). In the outgoing single layer representation with the negative of this physical current, the logarithmic singularity of the two-dimensional kernel is integrable uniformly on the collar, giving fact 1. For example use $O(1+|\log z|)$ for $H_0^{(1)}(z)$ at $0<z\le1$ and $O(z^{-1/2})$ above one.

For fact 2, at $p$ in the patch set $\beta=-d\cdot\nu(p)>0$ and $a=d+2\beta\nu(p)$. In physical ray coordinates $x=p+v a$ put $\psi(x)=d\cdot p+v$. The map is locally nonsingular at $v=0$ and $\nabla\psi=a$. The following exterior calculation supplies the approximation up to the wall, without any estimate of an interior ray integral.

Lift the planar single layer to the three-dimensional kernel $e^{ikR}/(4\pi R)$ by integrating in the extra real coordinate. This identity follows, for instance, by first using positive imaginary part of $k$ and integrating the fundamental solution equation, then taking the outgoing limit. Put the origin at $p$, use $d=(\alpha,-\beta,0)$, $a=(\alpha,\beta,0)$, and write a point of the lifted wall as $Y=(y,-f(y),z)$ with $f(0)=f'(0)=0$ and $f''(0)=\kappa(p)>0$. Then $R=|va-Y|$. On $0\le v\le v_0$ with $v_0$ small, the only stationary point of $d\cdot Y+R$ on the illuminated part is the origin. Indeed stationarity away from the singularity requires $z=0$ and either the incident direction itself from the source to the observer or specular reflection. The incident backward ray misses the solid by the supporting line at $p$ (at $v=0$ it meets only $p$). A reflecting illuminated stationary point minimizes the convex function $d\cdot Y+|va-Y|$ on the solid by its inward gradient normal to the support. The minimum is unique by strict convexity in the plane and the strict support inequality, also at $v=0$ by the incident-line test. Glancing would require the incident ray. Thus outside a small cutoff near the origin, a compact deep-shadow part contributes a rapidly decreasing error by the current estimate and the other parts by nonstationary phase. On the unbounded $z$ tails use $|\partial_z R|$ bounded away from zero and integrate by parts, gaining integrable decay after the first integration. All statements persist after any fixed number of $p,v$ derivatives by taking more integrations.

For clarity about uniformity as $v\downarrow0$, use the phase increment $q=d\cdot Y+R-v$ in the cutoff integral. Its level equation after squaring is
$$
           F= |Y|^2-(d\cdot Y)^2+2q\,d\cdot Y+4v\beta f(y)-q(q+2v)=0 .
$$
For $q>0$ near zero there is no extraneous sign, since $d\cdot Y=v+q+R$ is impossible by $d\cdot Y\le v\,d\cdot a+R$. The density for integrating in $q$ with the factor $1/R$ is given by $2\delta(F)\,dy\,dz$ times the smooth amplitude and surface Jacobian, since $\partial_q F=-2R$ at the root. This notation denotes integration over a level divided by its gradient length. At $q=0$ the positive quadratic part in $(y,z)$ is
$$
                   (\beta^2+2v\beta\kappa)y^2+z^2 .
$$
For small $q,v$ move to the unique nearby critical point of $F$ in $(y,z)$ and use the Morse lemma with parameters. This gives $F=|Z|^2-m(q,v)$ in two real coordinates, with $m$ smooth, $m(0,v)=0$ and $m(q,v)>0$ for $q>0$ by evaluation at the origin. Equivalently use the positive square root of the averaged Hessian in Taylor's formula about the critical point. The density is the angular integral of a smooth amplitude at radius $\sqrt m$, smooth down to $m=0$ by evenness and Taylor expansion, with every fixed number of parameter derivatives. At $q=0$ its Jacobian factor relative to $v=0$ is $(1+2v\kappa/\beta)^{-1/2}$.

Consequently repeated integration by parts in $\int_0^\infty e^{ikq}(\cdots)\,dq$ gives the scattered wave in the form $-e^{ik\psi}\sum k^{-j}a_j$, to every fixed order including derivatives, uniformly up to $v=0$ from outside. A cutoff in $q$ near zero can be used, treating the rest by nonstationary phase. The boundary value fixes $a_0(p,0)=1$ and $a_j(p,0)=0$ for $j\ge1$. In particular
$$
                         a_0(p,v)=(1+2v\kappa/\beta)^{-1/2}.         \tag{6}
$$
Substitute the expansion into Helmholtz and compare powers. The transport equations are $2\nabla\psi\cdot\nabla a_0+(\Delta\psi)a_0=0$, and the same left side on $a_j$ equals $i\Delta a_{j-1}$. Continue their solutions to small negative $v$ by integration along the rays with the given boundary values. Truncating after enough terms and adding the incident wave gives (5). This construction extends only a finite approximation at this stage.

## 2. Exponential control of the large tangential frequencies

Take $\tau=B' l_k$ for any fixed $B'>0$. In particular
$$
                 k\tau^{3/2}=(B')^{3/2}\log k .
$$
We first work throughout the periodic coordinate, including the shadow. Put $T=100$, choose a sufficiently large constant $M$ independent of $k$, and set
$$
 H=k\sqrt{M\tau},\qquad
 \phi_\xi=\max\{H,\sqrt{(\xi^2-k^2)_+}\}.
$$
For a real parameter $w$ the notation $e^{w\phi}$ denotes multiplication by $e^{w\phi_\xi}$ on Fourier coefficients. The Lipschitz constant of $\phi$ is at most $1+k/H$. Thus for $0\le w\le T\tau$ and all large $k$,
$$
       e^{w|\phi_\xi-\phi_\eta|}\le e^{\sigma|\xi-\eta|/2}.
$$
By (4) and the convolution inequality, multiplication by $b(\cdot,t)$ has norm at most $C|t|$ on the weighted Fourier $\ell^2$ space for all these $w$. The constant can be taken independent of $M\ge1$. The same holds with $\phi$ capped at any finite height at least $H$.

**Exterior estimate.** Write $q_0=\partial_t u(\cdot,0)$. We claim that for some fixed exponent $P_0$
$$
                    \|e^{T\tau\phi/2}q_0\|_2\le C k^{P_0}.          \tag{7}
$$
On $-T\tau\le t\le0$ use the weight $w(t)=(t+T\tau)/2$, initially with the capped multiplier. For $\phi_\xi=H$ the weighted norm is polynomial by fact 1 and $e^{T\tau H/2}=k^{T\sqrt M(B')^{3/2}/2}$. For $\phi_\xi>H$ the one-dimensional equation for each coefficient is
$$
              (\partial_t^2-\phi_\xi^2)\widehat u_\xi
                                    =-k^2\widehat{bu}_\xi .
$$
Use Dirichlet data $\widehat u_\xi(-T\tau),0$ at the two ends. The homogeneous term is the first datum times $\sinh(-t\phi_\xi)/\sinh(T\tau\phi_\xi)$. After weighting this multiplier is bounded by two for large $k$. The absolute Dirichlet Green kernel is at most $e^{-\phi_\xi|t-v|}/(2\phi_\xi)$ by comparison with the line kernel. After the change of weight from $v$ to $t$ its norm on the large frequencies is bounded by $e^{-H|t-v|/2}/(2H)$. Hence with $X_0=\sup_t\|e^{w(t)\phi}u(t)\|_2$ for the capped weight, the forcing contributes at most
$$
                       C k^2 T\tau H^{-2} X_0=(CT/M)X_0 .
$$
Choose $M$ so that this coefficient is below $1/2$. This bounds $X_0$ by a fixed power of $k$ uniformly in the cap.

At the endpoint $t=0$ the Green kernel derivative is bounded by $2e^{-\phi_\xi|v|}$ by the hyperbolic sine formula. The weighted homogeneous derivative multiplier is bounded by $C\phi_\xi e^{-T\tau\phi_\xi/2}\le C'/\tau$. This gives a polynomial endpoint derivative bound on the large frequencies. On the remaining ones use the polynomial physical current and the same bound on $e^{T\tau H/2}$. Removing the cap by monotone convergence proves (7).

**Interior estimate.** For $0\le t\le\tau$ solve (3) with initial data $0,q_0$ and weight $w(t)=T\tau/2-2t$. For the free equation the sine propagator from a derivative datum is
$$
 S_\xi(v)=
 \begin{cases}
 \sin(v\sqrt{k^2-\xi^2})/\sqrt{k^2-\xi^2},&|\xi|<k,\\
 v,&|\xi|=k,\\
 \sinh(v\sqrt{\xi^2-k^2})/\sqrt{\xi^2-k^2},&|\xi|>k .
 \end{cases}
$$
For $v\ge0$,
$$
     e^{-2v\phi_\xi}|S_\xi(v)|\le C/H,\qquad
     e^{-2v\phi_\xi}|S_\xi'(v)|\le C .
$$
Indeed $|S_\xi(v)|\le v e^{v\phi_\xi}$. Use the integral equation
$$
                u(t)=S(t)q_0-k^2\int_0^t S(t-v)b(\cdot,v)u(v)\,dv .
$$
After the weight change it is a Volterra equation on $\ell^2$ with bounded kernel of norm at most $C k^2\tau/H$. Successive substitution converges by the factorial bound for ordered integrals. Its norm costs at most a factor $\exp(C k^2\tau^2/H)$, polynomial in $k$ by the choice of $\tau$. Differentiating the integral with $S'$ gives the derivative estimate, and for some fixed $P$
$$
      \sup_{0\le t\le\tau}
       \big(\|e^{48\tau\phi}u(t)\|_2+
                    \|e^{48\tau\phi}\partial_t u(t)\|_2\big)\le C k^P .
                                                                       \tag{8}
$$
The positive weights give all required spatial derivatives on dropping a small part of the weight. The constructed solution and the physical field glue weakly at zero by their common value and derivative. In physical coordinates elliptic regularity and analyticity therefore give a genuine continuation. In particular (8) is obtained without a prior interior growth assumption.

## 3. Propagation of the local approximation

We show that on a slightly smaller illuminated patch the approximation (5) continues to hold for the fields and their first derivatives with any prescribed algebraic precision on $0\le t\le\tau$. The number of terms retained can depend on this precision and on $B'$.

Choose a large constant $D_0>4M$ and put
$$
          \Gamma=k\sqrt{D_0\tau},\qquad
          \Gamma\tau=A\log k,\qquad A=\sqrt{D_0}(B')^{3/2}.
$$
Let $\Pi$ project onto the frequencies $\xi^2\le k^2+\Gamma^2$. Denote the local error by $v=u-W_N$. We will use, for any fixed smooth cutoff $\chi$ compactly supported on the patch,
$$
 \sup_{0\le t\le\tau}
 \left(\|(1-\Pi)(\chi v)\|_{H^2_s}
         +\|(1-\Pi)\partial_t(\chi v)\|_{H^2_s}\right)
                 \le C_{\chi,N,D_0} k^{P+5}e^{-16\Gamma\tau}.       \tag{9}
$$
To see this, split $u$ at $\xi^2=k^2+\Gamma^2/4$. Above that cutoff $\phi_\xi\ge\Gamma/2$, so (8) gives (9) even after multiplication by $\chi$. In fact reserve $16\tau$ of the weight for the two derivatives in $s$, using $|\xi|\le k+\phi_\xi$. For the lower part of $u$, the gap to the frequencies of $1-\Pi$ is at least $cD_0 k\tau$ for large $k$. The Fourier coefficients of the smooth cutoff decay faster than every inverse power, while $k\tau\ge c_{B'}k^{1/3}$. Thus the leakage in $H^2$ is smaller than any power of $k^{-1}$ by convolution and (8). For $W_N$ use repeated integration by parts on the support of $\chi$ since both phases have $s$-derivative bounded by $1-c$ in absolute value. The phase including a Fourier test has derivative of magnitude at least $c'(k+|\xi|)$ for $|\xi|\ge k$. This gives the same rapid bound, also after one $t$ derivative. Since $e^{-16\Gamma\tau}=k^{-16A}$ with $A$ fixed, these bounds prove (9).

Take nested smooth cutoffs $\chi_0,\ldots,\chi_m$ in this patch, each next one equal to one near the support of its predecessor, and $\chi_0=1$ on the desired smaller patch. The finite integer $m$ will be chosen after $D_0$. Set
$$
       v_j=\Pi(\chi_j v),\qquad
       E_j(t)=\|\partial_t v_j(t)\|_2+\Gamma\|v_j(t)\|_2,\qquad
       R_k=k^{P+9}e^{-16\Gamma\tau}.
$$
For $j<m$ we have
$$
   E_j(t)\le C_m e^{2\Gamma t}(k^{-N}+R_k)
            +C_m\frac{k}{\Gamma}\int_0^t
                              e^{2\Gamma(t-z)}E_{j+1}(z)\,dz .      \tag{10}
$$
Here and below constants may also depend on the fixed number of approximation terms. For details, the equation for $v_j$ has free derivative datum of size $O(k^{-N})$ and zero value by (5). Its forcing in $L^2$ is bounded by
$$
   C k^2\tau\, E_j/\Gamma+
              C_m\big((k/\Gamma)E_{j+1}+k^{-N}+R_k\big).
$$
The first term is multiplication by $-k^2 b$ on $v_j$, followed by projection. The constant in this term uses only (4). Its high-frequency remainder is covered by (9). The commutator with the cutoff is $2\chi_j'\partial_s v+\chi_j''v$, for which use $\chi_{j+1}v$, (9), and the bound $|\xi|\le2k$ on $\Pi$ for large $k$. Finally use (5) for the equation error.

On the retained frequencies $|S_\xi'(z)|+\Gamma|S_\xi(z)|\le2e^{\Gamma z}$ by the explicit formula, including the limiting case of zero rate. Thus Duhamel's formula and the scalar integral Gronwall inequality give (10), since $2C k^2\tau/\Gamma\le\Gamma$ on increasing $D_0$ once. Importantly this increase is independent of the number of cutoffs.

Iterating (10), with $E_m\le C_m k^{P+3}$ from (8) and the finite approximation, gives
$$
    \sup_{0\le t\le\tau} E_0(t)
       \le C_m e^{2\Gamma\tau}
          \left(k^{-N}+R_k+
                    (k\tau/\Gamma)^m k^{P+3}\right).                \tag{11}
$$
Indeed multiplying each inequality by $e^{-2\Gamma t}$ leaves ordered integrals with no exponential factors. The factor $k\tau/\Gamma=\sqrt{\tau/D_0}$ is $O(k^{-1/4})$. For any target inverse power, first choose $D_0$ large enough for the $R_k$ term since $P$ is fixed independently of $D_0$. Next choose $m,N$ large enough for the other terms. On the low frequencies the passage to a uniform norm and one spatial derivative costs at most $C k^2$ by Cauchy–Schwarz in the Fourier series. Equation (9) controls the discarded frequencies uniformly by the one-dimensional Sobolev embedding. This proves the asserted local propagation.

## 4. The inward inequality

On the inward normal at $p$, the reflected coordinate has $v=-\rho/\beta(p)+O(\rho^2)$, uniformly on the trimmed patch. By (6), $a_0\ge1+c\rho$ there for small $\rho>0$ by the strict positivity of curvature. Every higher amplitude vanishes at the wall, and the finite sum of its weighted corrections is $O_N(\rho/k)$. The phases are real, so the reverse triangle inequality gives $|W_N|\ge c'\rho$. Choose $B'>2B$ to cover the physical normal segments in the conformal chart, where $t=\rho+O(\rho^2)$. By (9)–(11) the first derivatives of the difference from $W_N$ can be made $O(k^{-1})$. The difference itself is zero on the wall, so it is $O(\rho/k)$ along the segments, giving (1).

For a strictly contained competitor the fields agree outside $D$ by Rellich's lemma. Along a normal segment down to its first contact with $\overline K$, the continued field must agree with the competitor's physical field by continuation in the fluid. At that contact it would be zero. This contradicts (1). The distance and area conclusions in (2) follow since $B$ is arbitrary. $\square$

**What worked.** Very large tangential frequencies decay when propagated from the physical exterior to the zero wall. Across a depth $\tau$ the remaining frequencies near the transition have growth bounded by $\exp(C k\tau^{3/2})$. The local cutoff estimates accumulate this growth just once.

**Limits.** Neither the estimates nor (1) are uniform as the illuminated patch approaches grazing. The proof permits a competitor farther inside. It uses the analytic strip of the entire periodic parametrization in (4). The [checks](check_inward_collar.py) concern the phase reduction, the weighted kernels and the growth scales. They do not serve as evidence for an exact scattering match.

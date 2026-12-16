# One plane wave at a segment with an arbitrary polynomial density

Let $I=[-a,a]$ on the real axis, $a>0$. Scale lengths by the prescribed wavenumber so that the free equation is $(\Delta+1)U=0$. For a real polynomial $P$ nonnegative on $[-1,1]$, consider
$$
   \int_{\mathbb R^2}(\nabla U\cdot\nabla\varphi-U\varphi)
       +\int_{-a}^a U(t,0)\varphi(t,0)P(t/a)
                           \frac{dt}{\pi\sqrt{a^2-t^2}}=0          \tag{1}
$$
for compactly supported smooth tests, with $U\in H^1_{\rm loc}$. Assume $U$ equals one prescribed plane wave plus an outgoing field outside a disk.

**Theorem.** The zeros of $U$ are locally finite off $I$ for **every** incident direction, including incidence along $I$.

**Corollary for sound-soft obstacles.** In [the polynomial density result, Section 7](two-waves-at-a-segment-with-polynomial-density.md#7-actual-sound-soft-obstacles), one wave suffices. More explicitly, fix $a$ and a degree bound. Cover the true obstacle by disjoint circular cells as in (15) there. Let $\nu$ be the probability formed from the outward flux of the harmonic function taking values zero on the material and one on the cell circles. If the cells lie sufficiently close to $I$ and $\nu$ is sufficiently close in $H^{-1}(B_{a+2})$ to a probability of the form $P(t/a)\,dt/(\pi\sqrt{a^2-t^2})$ with that degree bound, **any single incident plane wave determines the true obstacle among all admissible competitors**. This includes the examples of varying disk sizes there. There is no lower bound on the angle of a pair of waves or on the particle sizes. The neighborhoods are qualitative.

The preceding proof used two nonparallel waves twice. It needed two positive exponential growth rates and it excluded a zero ellipse by reflection of the incident wave. We remove the first requirement by varying the imaginary part of a logarithm over a longer interval. For the second, when the direction is along the segment we compare two growth estimates on the region between the segment and the proposed zero ellipse in complex coordinates.

## 1. The estimates to be used

Call [the polynomial density proof](two-waves-at-a-segment-with-polynomial-density.md) the preceding proof. Use its notation
$$
 \Phi(s)=a\cosh s,\quad u=e^s,\quad v=e^t,\quad L=s+t=X+ih,\quad
           U_0=|u|,\quad V_0=|v|,\quad w=1/v,\quad W=|w|.
$$
Thus $u=e^L w$. The subscripted moduli distinguish them from the physical field $U$. The column $T(s,t)$ now consists just of the continuations of $U(\Phi(s))$ and its conjugate from $t=\bar s$. With $d_1+i d_2$ the unit incident direction, put $\alpha=i(d_1-i d_2)/2$, $\gamma=i(d_1+i d_2)/2$. Its incident column $T^i$ has entries $\exp(\pm(\alpha\Phi(s)+\gamma\Phi(t)))$. The column is entire in $s,t$, periodic under $(s,t)\mapsto(s+2\pi i,t-2\pi i)$ and therefore a holomorphic function of $u,L$. Use $d=\max(1,\deg P)$, taking $d=1$ also for $P=0$.

Sections 1–4 of the preceding proof through its (10) apply with two entries. For large $U_0$,
$$
       |T-T^i|\le C(1+|h|)\exp\big(C\sqrt{U_0}+CN+C\sqrt{U_0 N}\big),
                   \qquad N=1+V_0+W^d .                           \tag{2}
$$
With $d\ge2$ write
$$
      b(q)=\frac{P((q+q^{-1})/2)}{2\pi q}
                =c q^{d-1}+O(|q|^{d-2}),\qquad c\ne0 .
$$
The following bounds are uniform on closed angular subintervals.

* If $\Re(c e^{id\arg w})>0$, both entries satisfy (2) with $N=1+V_0+W$. For $d=1$ this holds at every angle.
* In each open sector $\Re(c e^{id\arg w})<0$, some **one fixed nonzero combination** $\lambda\cdot(T-T^i)$ satisfies this smaller bound on all closed angular subintervals inside the sector.

For the last assertion choose the combination by the terminal condition in Section 3 of the preceding proof on one ray, costing just one linear constraint on two coefficients. Its proof first gives $|R(q)|\le Ce^{C|q|}$ on that ray for the diagonal value of the even part. This bound propagates with the **same** combination along a chain of nearby rays. Indeed on a compact angular subinterval of the sector an inward chord from $2\rho e^{i\theta_0}$ to $\rho e^{i\theta}$ has $\Re(b\dot q)>0$ for sufficiently large $\rho$ and $|\theta-\theta_0|$ sufficiently small, uniformly for starting angles there. The linear-weight estimate (7) of that proof uses only the bound already available on the initial ray. It gives the same type of bound on the next ray. A finite chain suffices on the compact subinterval joining the starting ray to the target interval. The constants may increase along the chain. Changes of lift add only the logarithmic increments already included in (2), and one can take a single angular lift on the sector.

We call an angle of $u$ exceptional if $\Re(\alpha e^{i\arg u})=0$. There are two such angles. Away from them the incident modulus for one sign grows at least as $\exp(c_0 U_0-C(V_0+W))$ with $c_0>0$. If the smaller bound holds on both entries, this precludes a joint zero when
$$
       \frac{1+V_0+W}{U_0}\quad\text{and}\quad
                   \frac{\log(2+|h|)}{U_0}                         \tag{3}
$$
are sufficiently small. If the smaller bound holds only on a combination, the same conclusion holds wherever the coefficient of the growing sign in that combination is nonzero. We will arrange this by choice of $h$.

## 2. The two sums over a strip

As in Section 5 of the preceding proof consider a closed irreducible joint zero curve in $(u,L)$ with nonconstant $L$. We recall two consequences and detail the estimates needed later.

First, if the curve enters $X>B_0$ for sufficiently large fixed $B_0$, its projection to $L$ is dense in that half-plane. Indeed on a sufficiently small disk therein there is a fixed angle of $u$ separated from both exceptional angles, with $\arg w=\arg u-h$ strictly inside a sector of the first kind in Section 1, for all $L$ in the disk. For $d=1$ use any angle away from the exceptional ones. The angular margins and disk radii can be chosen uniformly, by choosing from compact subarcs of positive length and using periodicity in $h$. Then (3) is small for large $U_0$ since $W/U_0=e^{-X}$ and $V_0/U_0=e^X/U_0^2$. Thus a neighborhood of some $u_*$ is omitted. The fiber supremum of $\log|u/(u-u_*)^2|$ is subharmonic, with value $-\infty$ on empty fibers, as proved there. Propagate density through a chain of overlapping disks. We use also the local version on any relatively open and closed part above a connected strip, which is either empty or has dense projection there.

Second, on compact height intervals inside
$$
                                 -\pi<h<\pi                         \tag{4}
$$
as $X\to\infty$, no joint zeros have $U_0/V_0$ bounded above and below by positive constants. Indeed the [product estimate of the one-sided proof](one-sided-continuation-in-elliptic-coordinates.md#1-estimates-for-the-two-complex-variables) uses the square root $(a/2)e^{L/2}+O(1)$ with no additional turn. Its argument still stays in a compact subinterval of $(-\pi/2,\pi/2)$ on every such interval in (4). The large-argument estimates for both signs therefore still give the product of the scattered terms $O(e^{-X/2})$, whereas at a joint zero that product equals one. In particular on each strip with $X$ sufficiently large and heights in the given interval the portion $U_0>V_0$ is relatively open and closed, and there $U_0/V_0\to\infty$ uniformly.

We will twice use the following observation in this portion. On a strip $X>X_0$, $h\in J$ with $\bar J$ compact in (4), let a relatively open and closed part have either property
$$
 \begin{array}{lll}
 \text{(i)} & \arg u\to\theta_0, & \xi=u,\\
 \text{(ii)}& \arg w\to\theta_0,\quad W\ge c_1 e^{X/(d-1)},\quad d\ge2,
                                        & \xi=w .
 \end{array}                                                       \tag{5}
$$
Convergence is uniform modulo $2\pi$ as $X\to\infty$. Then this part must be empty sufficiently far to the right.

Here is the verification. For some integer $k_0>d$ use
$$
                 H(L)=\sum (e^{i\theta_0}/\xi)^{k_0}               \tag{6}
$$
on that part, with projection multiplicities on its normalization. In (i), on each shell $A\le U_0\le2A$ use $\eta=u/A$. We can restrict to shells with $A\ge c e^{X/2}$, indeed $A/e^{X/2}$ can be taken uniformly large as $X\to\infty$. On $1/8<|\eta|<8$ the log modulus of each entry is at most $C A^d$ by (2), also when $L$ varies on a small disk about the chosen point. At some fixed $\eta$ of modulus one, one entry has modulus at least one throughout that disk. Choose $\arg u$ away from the two exceptional angles with $\arg w$ in a sector of the first kind as in the density argument. Then (3) is small. In (ii) take shells $A\le W\le2A$ and $\eta=w/A$. Now $e^X A\le C A^d$ on the relevant shells, so the same two estimates hold by (2)–(3), choosing the test angle of $w$ instead. The constants and disk radii can be uniform by compact angular choices.

The [counting and area estimate](one-sided-continuation-in-elliptic-coordinates.md#3-a-holomorphic-sum-even-for-infinitely-many-sheets) now gives $O(A^d)$ roots per shell per fiber and $O(A^d)$ scaled area above a smaller disk. It applies to the chosen scalar entry, which vanishes on our curve. More explicitly the upper bound and one lower value bound the integral of the absolute logarithm by $C A^d$ on a smaller annulus by the supermean inequality on overlapping disks. Taking the Laplacian in $\eta$ gives the first count. Integration of the count, and Jensen in the other variable followed by integration in $\eta$, give the two projected areas. Thus (6) costs $O(A^{d-k_0})$ per dyadic shell. As in (14) of the preceding proof smooth cutoffs at $|\xi|\sim A$ have bounded derivatives in the scaled coordinates; integration by parts on the curve leaves an error $O(A^{d-k_0})$. The sum is holomorphic and exponentially small in $X$ in either case of (5).

Restrict to sufficiently large $X$ so every summand has argument in $(-\pi/4,\pi/4)$. If the part is nonempty there, $\Re H>0$ on the strip by the minimum principle. The imaginary part of $\log H$ tends uniformly to zero, so the interior gradient estimate and the Cauchy–Riemann equations give $(\log H)'\to0$ along its center line. This contradicts exponential decay, proving the observation.

## 3. Varying the height to use the available combination

Take the strip $|h|<7\pi/8$, $X$ large. If a curve as in Section 2 reaches the right half-plane there, density gives a nonempty part with $U_0>V_0$ or its reverse. Conjugate interchange $(s,t)\mapsto(\bar t,\bar s)$ preserves joint zeros and reflects the height, so take $U_0>V_0$.

We first eliminate every closed angular subinterval in the interior of a first-kind sector for $w$, **uniformly over the full height interval**. Otherwise take points with $X\to\infty$ and $h$ tending to a limit in $[-7\pi/8,7\pi/8]$. Take limiting arguments of $u,w$. By (3) and $U_0/V_0\to\infty$, the limiting angle of $u$ must be exceptional. On a small open height interval about the limiting height, possibly extending slightly beyond the original strip but still inside (4), restrict $\arg u$ to a small open neighborhood of this exceptional angle. Choose them so that $\arg w=\arg u-h$ stays in a compact subinterval of the first-kind sector and the other exceptional angle is avoided. For all large $X$ this portion of $U_0>V_0$ is relatively open and closed: its angular endpoints are excluded by (3). On it $\arg u$ tends uniformly to the selected angle by the same estimate. This contradicts (5)(i). When $d=1$ this finishes the argument.

For $d\ge2$ the second-kind sectors have width $\pi/d\le\pi/2$. Enlarge each by a small fixed margin, say $\pi/(16d)$ on both sides. By the preceding paragraph all remaining points lie in these disjoint enlarged sectors once $X$ is sufficiently large. Each defines a relatively open and closed portion on the original strip. Fix a nonempty one. Its projection is dense by Section 2.

Choose the combination of Section 1 on the original, unenlarged sector. Select a sign with nonzero coefficient. There is an open subinterval of heights with closure in $(-7\pi/8,7\pi/8)$ for which the **entire enlarged sector**, after rotation by $h$, lies strictly inside the semicircle where this sign grows. In fact the allowable heights modulo $2\pi$ form an interval of length $\pi-\pi/d-\pi/(8d)>\pi/4$, while the omitted set of heights has length $\pi/4$. Take a smaller closed subinterval with positive margins. For all its heights the chosen sign has growth rate bounded below by a positive constant times $U_0$, up to $O(V_0+W+1)$ in the exponent.

On this substrip (2) forces $U_0\le C W^d$ at every point of our portion for large $X$, since $V_0/U_0\to0$ and $W/U_0=e^{-X}$. Thus $W\ge c_1 e^{X/(d-1)}$. By (3) with the chosen combination, $\arg w$ cannot remain in any compact subinterval of the original open sector. Nor can it remain in either added margin away from the two bounding rays, by the first-kind exclusion. Thus $\arg w$ tends uniformly to the set of just these two angles. Split into their disjoint neighborhoods over the interior of the height interval for large $X$. Both portions are relatively open and closed there. Property (5)(ii) excludes each one. This contradicts density of the projection of the original portion.

Consequently no joint curve with nonconstant $L$ reaches $X>B_0$. The descent and bounded-product argument of Section 6 of the preceding proof now shows that any real analytic zero arc must lie on a confocal ellipse $x=x_0>0$. That argument uses just one wave and its conjugate, also if the logarithmic coefficient vanishes identically. The entire ellipse is then zero. Reflection about the line rules this out immediately for $d_2\ne0$, since the odd part is the odd incident field. We treat $d_2=0$ next.

## 4. Incidence along the segment

Here $d_1=\pm1$. We use new positive real variables $r,t$ and write
$$
      s(r)=\operatorname{arsinh}(r/a)-i d_1\pi/2,\qquad
             F(r,t)=T_+(s(r),-s(t)),
$$
where $T_+$ is the first entry of the column. Both developed coordinates are simple: $\Phi(s(r))=-i d_1 r$, $\Phi(-s(t))=-i d_1 t$. Consequently
$$
        F_{rt}=F/4,\qquad F^i(r,t)=e^{(r+t)/2}.                   \tag{7}
$$
The sign in (7) comes from the two factors $-i d_1$. Since the physical field is even, (2) of the preceding proof continues to the diagonal here. For $R(t)=F(t,t)$ it gives
$$
 R'(t)+b_0(t)R(t)=2F_r(t,t),\qquad
              b_0(t)=\frac{P(-i d_1 t/a)}{2\pi\sqrt{a^2+t^2}}.     \tag{8}
$$
Indeed $F_r-F_t$ on the diagonal is the sum of the two complex derivatives divided by $\sqrt{a^2+t^2}$. Since $P$ is real, $\Re b_0$ tends to zero, $+\infty$, or $-\infty$ by considering the even powers of $P$.

The zero ellipse gives $T_+(s,2x_0-s)=0$ for all complex $s$ by the identity theorem. In these variables this says
$$
   F(f(t),t)=0,\qquad
       f(t)=a\sinh(2x_0+\operatorname{arsinh}(t/a))
                    =m t+O(1/t),\qquad m=e^{2x_0}>1 .            \tag{9}
$$
The function $f$ is strictly increasing with $f(t)>t$. For any fixed $t_0>0$ we have
$$
        |F_r(r,t_0)-\tfrac12 e^{(r+t_0)/2}|
                                      \le C e^{C\sqrt r},\qquad r\ge1.
                                                                    \tag{10}
$$
This follows from (2) with fixed second coordinate, and Cauchy's estimate on disks of fixed radius in the complex $r$ variable for large $r$.

**Crude growth from the putative ellipse.** We claim that for some $C$,
$$
           |F|+|F_r|\le C e^{C(r+t)},\qquad r\ge t\ge1.           \tag{11}
$$
In $r\ge f(t)$, $t\ge1$ write $G=F_r$ and use
$$
      F(r,t)=\int_{f(t)}^r G(y,t)\,dy,\qquad
      G(r,t)=G(r,1)+\tfrac14\int_1^t F(r,z)\,dz .
$$
Both integrations stay in that region. Taking suprema with weight $e^{-H(r+t)}$ first on the part $r\le N$ costs $1/H$ and $1/(4H)$ respectively. Thus (10) gives (11) there for a fixed large $H$ independently of $N$.

In $f(1)\le r\le f(t)$ instead use
$$
      F(r,t)=-\int_r^{f(t)}G(y,t)\,dy,\qquad
      G(r,t)=G(r,f^{-1}(r))+\tfrac14\int_{f^{-1}(r)}^t F(r,z)\,dz .
$$
Use the weight $e^{-H'(Ct-r)}$ with $C>1+\sup_{t\ge1} f(t)/t$ and $H'$ large. The value of $G$ on the curve is controlled by the preceding estimate since $Ct-f(t)>t$. On $t\le N$ the two integral norms are at most $1/H'$ and $1/(4CH')$. This proves (11) in the second region. The remaining part of $r\ge t\ge1$ is compact up to its edges.

**A sharper diagonal bound.** For every $\lambda>1/2$ we claim
$$
                           |R(t)|\le C_\lambda e^{2\lambda t}.     \tag{12}
$$
Fix $H$ larger than $\lambda$ and the exponent in (11). For $0<\eta<1$ put
$$
          A(r,t)=e^{\lambda(r+t)}+\eta e^{H(r+t)},\qquad
          D=\sup_{r\ge t\ge t_0}|G(r,t)|/A(r,t) .
$$
This is finite by (11). We choose $t_0$ large below, independently of $\eta$.

Choose a small $\epsilon>0$ with
$$
             K=\frac{2}{2\lambda-\epsilon},\qquad
                     K/(4\lambda)<1 .
$$
If $\Re b_0\to0$ or $+\infty$, take $t_0$ so $\Re b_0\ge-\epsilon$ thereafter. Integrating (8) forward bounds $|R(t)|/A(t,t)$ by $C+KD$, since the weighted integrating factor is at most $e^{-(2\lambda-\epsilon)(t-z)}$ from $z$ to $t$. If $\Re b_0\to-\infty$ take $t_0$ with $\Re b_0\le-2H-2\lambda$ thereafter. Integrate (8) backwards from infinity. The terminal contribution vanishes by (11) and the weighted integrating factor from $z\ge t$ is at most $e^{-2\lambda(z-t)}$. This gives the same bound.

For $r\ge t$ now write
$$
 F(r,t)=R(t)+\int_t^r G(y,t)\,dy,\qquad
 G(r,t)=G(r,t_0)+\tfrac14\int_{t_0}^t F(r,z)\,dz .                \tag{13}
$$
In the first formula the coefficient of $D$ after division by $A(r,t)$ is at most
$$
      K e^{-\lambda(r-t)}
                  +\lambda^{-1}(1-e^{-\lambda(r-t)})\le K.
$$
Thus the second formula and (10) give $D\le C+K D/(4\lambda)$, uniformly in $\eta$. This proves (12) by letting $\eta\downarrow0$.

**Contradiction on the ellipse.** Set $S=F-F^i$. It satisfies (13) with $G,R$ replaced by $S_r,S(t,t)$. Choose positive constants $p,q$ with
$$
        pq>1/4,\qquad p+q>1,\qquad
                  pm+q<(m+1)/2 .                                \tag{14}
$$
Indeed at $p=1/(2\sqrt m),q=\sqrt m/2$ the last expression on the left is $\sqrt m<(m+1)/2$, and one may increase both constants slightly. Choose $\lambda>1/2$ so $2\lambda<p+q$. Then $|S(t,t)|\le C e^{(p+q)t}$ by (12), and $|S_r(r,t_0)|\le C e^{p r}$ by (10). Use the weight $e^{-pr-qt}$ on $t_0\le t\le r\le N$. The two integrals in (13) cost at most $1/p$ and $1/(4q)$. Their product is less than one, so
$$
                             |S(r,t)|\le C e^{pr+qt}
$$
independently of $N$. At $r=f(t)$ the right side is $o(e^{(f(t)+t)/2})$ by (14). This contradicts (9) and completes the zero-arc exclusion. Local finiteness follows by the analytic nodal argument of the preceding proof. $\square$

## 5. Application to arrays

Use Section 7 of the preceding proof with one field and one sequence of incident directions. Compactness of the unit circle gives a limiting direction. In the case of bounded total cell energy the limiting field satisfies (1), so the present theorem supplies local finiteness off $I$. In the case of energy tending to infinity, the limiting trace is zero on $I$ and [the one-wave Dirichlet segment proof](one-wave-near-any-segment.md) supplies it. In the final indicator argument simply use $W_1/U_1$ off the segment and the isolated zeros. This proves the stated corollary without any angular restriction.

**What worked.** The short strip alone left the possibility that the fixed combination controlled the decaying incident sign. A longer strip lets us rotate each narrow angular sector into the growing half-plane. In (12) the two exponential weights allow backward integration even when the initial bound is much larger than the desired one. The [checks](check_rotated_sectors.py) test the angular coverage, the coordinate and boundary signs and the strict inequalities for narrow and wide ellipses.

**What did not suffice.** The odd incident term vanishes for incidence along the segment, so reflection cannot handle that direction. The exponential margin in (14) tends to zero as $m\downarrow1$, and the argument gives no uniform size for the neighborhood of a segment. No assertion here applies to arbitrary positive densities or to arbitrary two-wave configurations.

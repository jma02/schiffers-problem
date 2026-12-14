# One prescribed wave bounds the continued zero curves up to every planar wall

Let $D$ be any nonempty bounded planar sound-soft obstacle with $C^2$ boundary and connected exterior $E$. Fix a wavenumber $k>0$ and **one** incident plane wave of direction $d$. Use the complex coordinates
$$
             z=x_1+i x_2,\qquad w=x_1-i x_2,\qquad
             E^*=\{\bar z:z\in E\},
$$
regarded as independent in $E\times E^*$. Continue the total field and its physical complex conjugate together from real points along paths in this product. Let $Z$ consist of the complex curve germs on which both continued fields vanish, taking all determinations and projecting down to $E\times E^*$. Isolated joint zeros are excluded.

**Theorem.** There is a finite $B=B(D,k,d)$ such that
$$
                           |z|+|w|\le B\quad ((z,w)\in Z).       \tag{1}
$$
For each $\delta>0$ there is a finite $N_\delta$ such that for every fixed $w\in E^*$ there are at most $N_\delta$ different partners $z$ in $Z$ with $\operatorname{dist}(z,\partial E)\ge\delta$. The same holds with the coordinates interchanged. No separation of the fixed coordinate from the wall is needed.

This gives the [nonparallel two-wave bounds](two-waves-up-to-rough-walls.md) also for **opposite waves**, since either one suffices. In particular, suppose a real analytic arc of a proposed rival lies in $E$ on the boundary of the unbounded joint exterior. Agreement of the patterns forces its complexification into $Z$ by Rellich uniqueness and the zero boundary condition. All its continuations staying in the product must obey (1). The result concerns the whole continued curve, independent of which paths of continuation one uses.

The difficulty with a single direction is that its incident exponential and the opposite exponential in the conjugate row can both have bounded modulus at large $z$. In that case we will have to follow zeros over an entire interval. After a square root change of variable the phase is quadratic. We compare the scattered field with its value at one fixed point of the opposite wall. A direct bound on its size is inadequate for this comparison. The mixed derivative equation instead gives an error relative to its growth **along the strip where the zeros lie**.

## 1. A finite projection near a proposed escape

We use [the elimination theorem](eliminating-all-component-windings.md) and [the quadratic confinement bound](../scratchpad2/all-dimensional-complex-confinement.md). We recall precisely what is needed.

* $Z$ is locally a closed analytic curve, with only finitely many local branches. Use its normalization, so a point records a local branch. Normalization is proper over compact subsets of the curve.
* If $|z|$ is sufficiently large, $w$ stays in a fixed bounded set. For $w$ in any compact subset of the open $E^*$, $|z|$ stays bounded, over all determinations. Neither coordinate can be constant on a branch. Indeed at fixed $w$ the incident exponential in one row grows exponentially along a suitable ray in $z$, whereas the scattered part on any fixed determination there has growth at most $\exp(C\sqrt{|z|})$. The other case follows in the same way.

Here and below we write $d$ also for the complex number of modulus one representing the direction. In a local reference chart write the pair of total fields on a determination as
$$
                 I+W^0+P_m,\qquad P_m=\sum_j m_jP_j,\qquad
         I_\pm=\exp\big(\pm i k(\bar d z+d w)/2\big).              \tag{2}
$$
Here $W^0$ is the reference scattered pair, $P_j$ is the entire pair added by one positive turn of the logarithm for component $j$ and $m$ is an integer vector. Discard components with identically zero outgoing layer. On a connected normalized curve let $\Pi$ project orthogonally off the real vectors $v$ such that $P_v$ vanishes identically there. The projected shift $a=\Pi m$ is well defined on any local branch in the reference chart, by subtracting zero identities. On the branch
$$
                             I+W^0+P_a=0.                         \tag{3}
$$
Use the continuous size $M$ of the projected lifted arguments as in [equation (6) of the two-wave proof](two-waves-up-to-rough-walls.md). In detail, for one source point $y_j$ on each retained wall, put
$$
       M=\left|\Pi\left(\frac{\Im\log((z-y_j)(w-\bar y_j))}{2\pi}
                    \right)_j\right|
$$
on the determination carrying the zero germ. The definition is independent of the choice of that determination by the same subtraction. On reference charts with bounded arguments $|M-|a||\le C$.

We list the single-wave estimates used from [Sections 1–2 of that proof](two-waves-up-to-rough-walls.md). They use just the field and its physical conjugate.

1. In the large $z$ region, over disks of fixed radius in $z$ and bounded small fluid patches in $w$ extending to the wall, $W^0$ and its $z$ derivative are bounded by $\exp(C\sqrt{1+|z|})$. Its Hölder bound in $w$ with exponent $1/2$ has the same estimate. The same bounds hold for $P_v$ with $v$ a real unit vector, even on full bounded $w$ disks and down to $z=0$. These follow by the Bessel series and the integrable logarithm in the layer representation. On compact subsets of the first exterior one has the corresponding local estimates up to the opposite wall.
2. For any such $v$ and any finite $w_0$ the pair $P_v(\cdot,w_0)$ is nontrivial. Otherwise conjugation and interchange of the two rows make $P_v(\bar w_0,\cdot)$ zero as well. Then $4\partial_z\partial_w P_v=-k^2P_v$ gives zero everywhere by Taylor recursion. Independence of the nonzero component far amplitudes excludes this. Indeed a vanishing linear combination extends each participating outgoing layer through its own body by the other layers, forcing that entire outgoing solution to vanish.

We give the compactness consequence explicitly. For a compact first-coordinate set $Q\subset E$ and $w$ in a bounded boundary chart, $M$ is bounded over $Q$. If it were unbounded, pass to limits $z_*,w_*$ and $v=\lim a/|a|$. Divide (3) by $|a|$. Some row of the limiting $P_v(\cdot,w_*)$ is nonzero on a small circle about $z_*$. Thus the same row stays nonzero on that circle for all the scaled functions in the tail over one common connected fluid patch at $w_*$. Each selected branch inside the circle then projects onto that whole patch. Indeed the component over the disk times the patch is proper over the patch by the missing circle and local properness of normalization, and the projection is open by nonconstancy. The projected shift in this chart stays fixed. Above one interior $w'$ there are only finitely many branches in the closed disk, contradicting unbounded shifts.

With $M$ bounded, take limits of triples $(z,w,a)$ instead. The pair at any limiting $w,a$ is nontrivial in $z$ by the incident growth ray, also at a boundary value of $w$ by the same layer estimates. The same circle argument now gives only finitely many possible $a$ locally among the triples, by moving to a common interior $w'$. For each such shift the zero count inside the circle of the chosen row stays bounded by the argument principle. A finite cover gives the uniform partner bound on $Q$. In particular, at any fixed wall point $w_*$ only **finitely many** values of $z$ in $Q$ can arise as limits as $w\to w_*$, since in each of the finitely many charts and shifts the limiting row has only finitely many roots in its disk.

Suppose now that $|z|\to\infty$ along a sequence. We may take $w\to w_*\in\partial E^*$. Take a sufficiently large $L$ with no limiting point on $|z|=L$, using the preceding paragraph on a compact annulus. Shrinking to a small simply connected fluid patch $U$ at $w_*$, there are no points of $Z$ on that circle over $U$. We take $U$ to be a small rectangle in boundary graph coordinates. The part of the normalized curve over
$$
                               |z|>L,\qquad w\in U               \tag{4}
$$
is **proper and finite over $U$**. Indeed over each compact subset of $U$ the compact-coordinate bound excludes infinity, and $|z|=L$ is excluded. Each fiber is discrete by nonconstancy. The projection therefore has a finite degree, counting multiplicities, and finitely many connected components, each covering $U$. These arguments apply again with a larger circle avoiding the limiting values and a smaller patch.

## 2. Controlling the turns and obtaining a strip

In (4), the size of the larger of the two incident rows in (3) gives
$$
           |\Im(\bar d z)|\le C\big(1+\sqrt{|z|}+\log(2+M)\big).
                                                                    \tag{5}
$$
We first prove $M$ bounded in (4). We cannot replace the left side of (5) by $|z|$ everywhere. We will use that replacement only when $\bar d z$ is on the positive imaginary ray.

Here is the local estimate needed at such crossings. For all large $T$, the values of $M$ on
$$
        T/2\le M\le 2T,\qquad L<|z|\le C_1\log T,\qquad w\in U      \tag{6}
$$
are covered by $o(T)$ intervals of bounded length. The constant $C_1$ can be any fixed one. This is the small disk estimate of [Section 3 of the two-wave proof](two-waves-up-to-rough-walls.md) applied with the radius bound included in (6). We spell out the estimate and how finite degree simplifies the count.

Put $R=\log T$, $h=\exp(-R^{3/4})$. For a point $(z_0,w_0)$ of (6) assume $|z_0|>L+4$ by the compact bound on $M$. In (3) divide by $|a|$ and set $v=a/|a|$. For each row let $D_\pm=\partial_z\mp i k\bar d/2$. The maximum over both rows and $|z|\le1$ of $|D_\pm P_{v,\pm}(z,w_0)|$ is bounded below by a fixed positive number. This follows by compactness from nontriviality in Section 1, since a nonzero exponential killed by the corresponding derivative operator cannot have the growth bound of $P_v$. Choose a row achieving this bound. The three-circle theorem about $z_0$ at radii $1/2$, $|z_0|+1$ and $2(|z_0|+1)$ gives a maximum at least $\exp(-C\sqrt R\log R)$ on the smallest disk for that derivative expression. The operator kills the incident term and its application to $W^0/|a|$ costs at most $C\exp(C\sqrt R)/T$. Cauchy's estimate then gives for the selected scalar row $F$ of the divided expression
$$
    \max_{|z-z_0|\le1}|F(z,w_0)|\ge e^{-C\sqrt R\log R},\qquad
    \max_{|z-z_0|\le9}|F(z,w_0)|\le e^{C\sqrt R}.
$$
For the upper bound the scaled incident term at the center is bounded by (3), and its factor of change is bounded on the disk.

Center at a point of the first disk giving the lower bound. Jensen's formula with radius 7 gives $O(\sqrt R\log R)$ zeros through radius 6. On a circle of radius between 5 and 6 with no zeros, divide by the interior disk Blaschke factors. The log modulus of the quotient is bounded below by $-C\sqrt R\log R$ through radius 4 by Harnack's inequality applied to its difference from the upper log bound. Choose $2<s<3$ at distance at least $1/(4(n+1))$ from the distances of the $n$ removed zeros to $z_0$. Each factor on $|z-z_0|=s$ then has modulus at least $c/(n+1)$. This gives the lower bound $\exp(-C\sqrt R(\log R)^2)$ on that circle. Changing $w$ within $C_0 h$ costs at most $C e^{C\sqrt R}h^{1/2}$ for any fixed $C_0$, so the circle stays free of zeros.

Cover $U$ by $O(h^{-2})$ connected open pieces of diameter at most $C_0h$ within $U$, with one sample in each. This follows by a grid in the boundary graph coordinates. The circle argument of Section 1 moves each branch to the corresponding sample without changing the projected shift in that chart. Thus $M$ changes by at most a fixed constant. There are only boundedly many branches per sample by the degree in (4). This proves the interval count since $h^{-2}=o(T)$.

On each component of (4) start at one fixed point and follow any path. Use a continuous lift of $\arg(\bar d z)$, divided by $2\pi$, denoted by $\theta$. With $\mathbf 1$ the vector of ones, throughout these paths
$$
                            M=\big|\Pi\mathbf 1\big|\,|\theta|+O(1).
                                                                    \tag{7}
$$
Indeed the arguments of $1-y_j/z$ have bounded single-valued choices and those of $w-\bar y_j$ do also in $U$. The initial argument offsets are fixed. If $M$ is unbounded, $b=|\Pi\mathbf 1|>0$, and one can reach arbitrarily large positive or negative $\theta$. For each large $T$ this supplies crossings of the positive imaginary ray with $\theta\in\mathbb Z+1/4$ and $3T/4\le b|\theta|\le 3T/2$, taking a single sign. All are in (6) for suitable $C_1$ by (5). Each interval of bounded length covers the $M$ values of only boundedly many of these distinct levels by (7). Their number is at least $c_b T$, a contradiction. This proves boundedness of $M$ on (4), since there are only finitely many components.

Increase the cutoff circle and shrink $U$ as at the end of Section 1. By (5) select one component carrying an unbounded sequence, on which for a fixed sign $\sigma\in\{1,-1\}$,
$$
       z=\sigma d t^2,\qquad \Re t>0,\qquad |\Im t|\le H          \tag{8}
$$
for a fixed $H\ge1$. Indeed $\bar d z$ is now in two disjoint sectors about the real half-axes, and $|\Im(\bar d z)|\le C\sqrt{|z|}$. Use the square root with positive real part. We have a fixed determination of both fields on the product of the chosen $z$ sector outside the cutoff and $U$, carrying all the zeros on this component. This product is simply connected, and the identities continue from one starting germ.

## 3. Paths exponentially close to a fixed boundary point

The sum of $t$ over a fiber of this component, counted with multiplicity, is holomorphic on $U$ by the local symmetric functions of a finite map. Its imaginary part is bounded by (8) and the degree. Its derivative at a point of distance $s$ from the patch boundary is thus $O(1/s)$ by the interior harmonic gradient estimate. Integrating from a fixed positive depth along the transverse lines in our boundary graph patch, and using positivity of every $\Re t$, gives
$$
              \Re t\le C(1+\log(1/r))                              \tag{9}
$$
in a smaller patch, where $r$ denotes vertical distance above the boundary graph in rotated coordinates. The distance $s$ is comparable to $r$ there.

For some $\eta>0$ and every large $T$, for **every** $x\in[T-1,T+1]$ there is a point of the component with
$$
              \Re t=x,\qquad |w-w_*|\le C e^{-\eta T}.             \tag{10}
$$
Indeed choose $\eta$ small enough that at depth $e^{-\eta T}$ the bound (9) is below $T-1$. Take a member of the escaping sequence above $T+1$ with $w$ within $e^{-\eta T}$ of $w_*$ and with smaller depth. Lift the transverse segment inward to that depth starting at this point. The proper finite map lifts that compact path continuously, including through branch points by the local power parametrization. The intermediate value theorem gives (10).

## 4. Freezing the scattered field on the wall

Write $W_\pm(z,w)$ for the scattered terms on the fixed determination, including its fixed turns. Define
$$
       f_\pm(t)=W_\pm(\sigma d t^2,w_*),\qquad
       \Lambda=\limsup_{x\to+\infty}
             \frac{\log\max(1,|f_+(x)|,|f_-(x)|)}{x}.
$$
These boundary values are uniform limits on compact subsets in the $t$ sector, by the layer estimates in Section 1. They are holomorphic there with growth at most $\exp(C(1+|t|))$. In particular $0\le\Lambda<\infty$.

For every fixed $J>0$ we have
$$
       \max_{\substack{x_0\le\Re t\le T+J\\ |\Im t|\le J}}
                  (1+|f_+(t)|+|f_-(t)|)\le e^{\Lambda T+o(T)},    \tag{11}
$$
with $x_0$ sufficiently large for the strip used. Here is an elementary sector argument. On the real ray the log modulus is at most $(\Lambda+\epsilon)\Re t+C_\epsilon$. Choose a small angle $\phi>0$ in the sector. On the ray at angle $\phi$ the same bound holds after adding $C'_\epsilon\Im t$ with $C'_\epsilon$ large by the global growth bound. This harmonic majorant applies in between after increasing its constant on a fixed inner arc. To justify the comparison at infinity, add $\delta\Re(t^2)$ with $\phi<\pi/4$, apply the maximum principle on truncated sectors and let $\delta$ decrease to zero. The lower ray uses the other sign of $\Im t$. Letting $\epsilon$ tend to zero proves (11).

We need a stronger estimate than the global Hölder bound at the moving points. For $|\Re t-T|\le1$, $|\Im t|\le H$, $|w-w_*|\le C e^{-\eta T}$ in $U$, we claim
$$
          |W_\pm(\sigma d t^2,w)-f_\pm(t)|
                  \le \exp\big((\Lambda-\eta/2)T+o(T)\big).       \tag{12}
$$
Join a fixed first-coordinate base $z_c$ to $z=\sigma d t^2$ by following the positive real $t$ ray from a fixed large point and then the vertical segment to $t$. This has $z$ length $O(T^2)$. Join $w_*$ to $w$ in the closed patch by a path of length $O(e^{-\eta T})$, interior except at the start, using the boundary graph. For points $z',w'$ on the two paths the mixed equation gives, in each row,
$$
 \begin{aligned}
       W(z',w')-W(z',w_*)&=W(z_c,w')-W(z_c,w_*)\\
              &\quad-\frac{k^2}{4}
                  \int_{z_c}^{z'}\int_{w_*}^{w'} W(s,q)\,dq\,ds .
 \end{aligned}
$$
This holds by a limit from the interior. Let $D_T$ be the supremum of the left side in modulus on these paths. The first difference on the right is $O(e^{-\eta T/2})$ by the fixed-base Hölder estimate. Hence
$$
             D_T\le C e^{-\eta T/2}
                    +C T^2 e^{-\eta T}(D_T+e^{\Lambda T+o(T)})
$$
by (11). Absorption gives (12). This use of the mixed equation is important because the constant in the global exponential bound for the layer may exceed $\Lambda$ by more than $\eta$.

Put $\kappa=k/2$ and
$$
       g_\pm(t)=f_\pm(t)+\exp\big(\pm i\kappa(\sigma t^2+d w_*)\big).
$$
At the points of (10) both total fields vanish. The actual incident magnitudes there are at most $e^{\Lambda T+o(T)}$ by (11)–(12). Replacing $w$ with $w_*$ in the exponent changes the values by at most that bound times $O(e^{-\eta T})$. Thus with $\delta_0=\eta/4$, for every large $T$ and each $x\in[T-1,T+1]$ there is some $|y|\le H$ with
$$
            \max_{\pm}|g_\pm(x+i y)|
                         \le e^{(\Lambda-\delta_0)T}.             \tag{13}
$$

We can select $T\to\infty$ and one fixed row for which at some $|y_T|\le H$,
$$
                         |f_\pm(T+i y_T)|\ge e^{\Lambda T-o(T)}.  \tag{14}
$$
If $\Lambda>0$, take the sequence in its definition with $y_T=0$ and pass to a common row. If $\Lambda=0$, use (10) at $x=T$. At least one actual incident modulus is at least one since the two incident terms are reciprocal. Thus one scattered term has magnitude at least one there. Equation (12) gives (14) after selecting a row.

## 5. A vertical line where cancellation is impossible

We prove the estimate that contradicts (13). First recall a disk inequality in a convenient form. Let $F$ be holomorphic on a neighborhood of $|\zeta-c|\le 4r$ and suppose
$$
       \log|F|\le A,\qquad \log|F(c)|\ge -D,\qquad A,D\ge0.
$$
With $\log^-u=\max(0,-\log u)$ we have
$$
 \int_{\Re c-r}^{\Re c+r}
     \sup_{\substack{\Re\zeta=x\\|\zeta-c|\le r}}
         \log^-|F(\zeta)|\,dx \le C r(A+D).                      \tag{15}
$$
To see this, Jensen's formula bounds the number of zeros through radius $3r$ by $C(A+D)$. Choose a radius between $2r$ and $3r$ free of zeros and divide by the disk Blaschke factors there. The log modulus of the quotient is at most $A$ on the boundary and at least $-D$ at the center. Harnack's inequality gives a lower bound $-C(A+D)$ on the inner disk. Each removed factor for a zero $\zeta_j$ has modulus at least $|x-\Re\zeta_j|/(4r)$ on that disk, by the disk factor formula. The resulting logarithmic cost integrates to $O(r)$ per zero. This proves (15), including the harmless infinite values on individual vertical lines.

For the row in (14) and its sequence set
$$
 F_T(\zeta)=e^{-\Lambda T} f_\pm(T+\zeta),\qquad
 G_T(\zeta)=e^{-\Lambda T} g_\pm(T+\zeta),\qquad
 J_T=G_T-F_T .
$$
On every fixed disk the log upper bound of $F_T$ is $o(T)$ by (11). Its log modulus at $i y_T$ is at least $-o(T)$. Apply (15) centered there with fixed $r$ large enough to cover the rectangle $|\Re\zeta|\le1$, $|\Im\zeta|\le H$. Given any $\epsilon>0$, outside a subset of $[-1,1]$ of length $o(1)$ we have
$$
         |F_T(x+i y)|\ge e^{-\epsilon T}
                              \quad\text{for all } |y|\le H.       \tag{16}
$$
For the incident term, on every fixed disk,
$$
       \log|J_T(x+i y)|=T\,b(y)+O(1),\qquad
       b(y)=-\Lambda\mp2\kappa\sigma y .
$$
Write $y_0$ for the unique root of this real affine function, of slope magnitude $k>0$.

Fix a small $r>0$, independent of $T$. For $|y-y_0|\ge r$ the absolute value of $b(y)$ is at least $kr$. Choose $\epsilon<\min(kr/4,\delta_0/4)$. On the lines in (16) the larger term in $G_T=F_T+J_T$ dominates the smaller there by an exponentially growing factor, using also the upper bound on $F_T$. In particular $|G_T|>e^{-\delta_0 T}$ there for large $T$.

It remains to control $|y-y_0|\le r$. Cover the part with $|x|\le1$ by at most $C/r$ disks of radius $4r$ with centers on the line at distance $2r$ from $y_0$ on the side $b>0$. Take the centers spaced by $r$ in the horizontal direction. On each disk enlarged to radius $16r$ the log upper bound for $G_T$ is $C k r T+o(T)+O(1)$. At the center $J_T$ has log modulus $2krT+O(1)$, so $|G_T|\ge1$ there for large $T$. Apply (15) with inner radius $4r$ on each disk. Summing the integrals shows that the set of $x\in[-1,1]$ for which some $|y-y_0|\le r$ has $|G_T(x+i y)|\le e^{-\delta_0 T}$ has length at most
$$
                         C k r/\delta_0+o(1).
$$
Here the numerical constant is independent of $r$, and we first hold $r$ fixed as $T\to\infty$. Take $r$ so small that the first term is below one. Together with (16) this leaves a vertical line with $|G_T|>e^{-\delta_0 T}$ everywhere on $|y|\le H$. This contradicts (13).

We have bounded $|z|$. The curve set is invariant under $(z,w)\mapsto(\bar w,\bar z)$ by the use of both rows and reflection of the continuation paths, giving the bound on $|w|$. The finite partner count at any positive clearance now follows from Section 1 by compactness. This proves the theorem.

## 6. What the bound does and where it stops

The proof uses the incident wave and its conjugate on the same determination. It gives no second illumination. The partner bound counts partners **at positive clearance** for each fixed value of the other coordinate. It does not bound the number of partners that themselves approach the wall. Section 1 separately proves finiteness of the projected shifts with just one coordinate in a compact exterior region. That distinction is used in [the repeated continuation argument](exceptional-directions-and-closed-paths.md).

The [finite checks](check_one_wave_rough_bounds.py) test the phase change, the mixed equation, the disk factor estimate and the rank calculation in that application. They do not test asymptotic nonexistence of branches. The exclusion proved here is for unbounded continued curves. A bounded extra curve could still give a rival wall for the prescribed measurements.

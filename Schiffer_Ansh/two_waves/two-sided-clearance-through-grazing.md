# Opposite waves separate both sides of an analytic convex boundary

Let $D$ be a fixed bounded strictly convex planar sound-soft obstacle with real analytic boundary of strictly positive curvature. Write $\nu$ for its outward normal and $U_d$ for its physical total field with incident wave $e^{ikd\cdot x}$. Fix $d$, and put
$$
                 h=k^{-1/3},\qquad \beta(p)=-d\cdot\nu(p).
$$

**Theorem.** There are $c,c_1>0$ such that for all sufficiently large $k$, the field continues across the wall and
$$
 |U_d(p-\rho\nu(p))|\ \ge\
      c_1\frac{|\rho|}{(h+|\beta(p)|)^2},
 \qquad 0<|\rho|\le c h^2,\quad p\in\partial D,\quad \beta(p)\ge0 .
                                                                    \tag{1}
$$
For each fixed $B>0$ one may include $\beta(p)\ge-Bh$, with constants allowed to depend on $B$.

**Consequence for two prescribed opposite waves.** Suppose $K$ is any admissible sound-soft obstacle with the same two full complex far fields as $D$ for $d,-d$ at this $k$. There is a constant $c_2>0$, independent of $K$, such that either

* $D$ is a component of $K$ and all other components have distance at least $c_2 k^{-2/3}$ from $\overline D$, or
* $\operatorname{dist}(\overline K,\partial D)\ge c_2 k^{-2/3}$.

In the second case each component is wholly inside or wholly outside. In particular a connected competitor meeting $D$ must equal $D$ or lie strictly inside at the indicated distance. The comparison requires no prior inclusion. We allow the competitor to vary with $k$.

The [previous logarithmic estimate](../scratchpad2/all-dimensional-grazing-shadow-clearance.md) uses a thinner collar. The [inward continuation proof](inward-continuation-at-the-two-thirds-scale.md), cited below by its equation numbers with prefix I, reaches a greater depth on compact illuminated subarcs but loses uniformity as $\beta\downarrow0$. We use its global frequency estimate and prove the local comparison through both tangencies.

## 1. The wall data near tangency

Use the conformal coordinates of (I.3), $X(s,t)=\gamma(s+it)$, with the boundary parametrized counterclockwise by arclength and $t>0$ inward. Set $u=U_d\circ X$, $\chi=d\cdot X$ and
$$
        S=(s-s_*)/h,\quad T=t/h^2,\quad
        v=e^{-ik\chi}u,\qquad g(s)=h^2 e^{-ik\chi(s,0)}u_t(s,0),
$$
where $s_*$ is a tangency. Work on a small fixed arc about $s_*$. Write $A=1+|S|$ at a real center, so $A\asymp 1+|\beta|/h$. In particular $hA$ stays bounded. When taking complex $s$ we extend the two real components of $X$ holomorphically in $s$ at fixed real $t$.

For arbitrarily large fixed $N$ we have on the arc
$$
    g(s)=\sum_{\ell,m}h^{2\ell+3m} b_{\ell m}(s)
                  \Psi^{(\ell)}(Z(s)/h)+O_N(k^{-N}).                 \tag{2}
$$
Here the sum is a sufficiently long finite rectangle, the coefficients are smooth, $Z$ is real and has a simple zero with the sign of $\beta$, and the inward sign is included in $b_{\ell m}$. This is the surface current expansion of Melrose and Taylor, in the normalization of [Domínguez, Graham and Smyshlyaev, (5.2)–(5.8)](https://api.newton.ac.uk/website/v0/events/preprints/NI07004#page=16). See also [Ecevit and Eruslu, Theorem 1](https://arxiv.org/pdf/1609.02216#page=5). The real positive expansion $\Psi(x)\sim\sum_{j\ge0}c_j x^{1-3j}$, $c_0\ne0$, holds with differentiated remainders. Matching the leading term of $hg$ on the open illuminated side with the reflected field in (I.5) gives $b_{00}c_0 Z=2i\beta$. Thus $b_{00}(s_*)\ne0$. We use that $\Psi$ has no real zeros, by the [positive half-line proof](../scratchpad2/fock-positive-real-nonvanishing.md) and [shadow residue estimate](../scratchpad2/fock-shadow-no-zeros.md).

We need complex bounds for the profiles only. For some $\epsilon,a>0$ and each fixed $\ell$,
$$
\begin{aligned}
 |\Psi^{(\ell)}(z)|&\le C_\ell(1+|z|)^{1-\ell}
                         &&(|\arg z|\le\epsilon),\\
 |\Psi^{(\ell)}(-z)|&\le C_\ell e^{-a\Re z}
                         &&(\Re z\ge1,\ |\Im z|\le\epsilon/\Re z).
\end{aligned}                                                       \tag{3}
$$
On compact sets use entireness. For the second estimate the residue formula before taking absolute values is a constant times
$$
          e^{iz^3/3}\sum_{j\ge1}
                 \frac{\exp(-z e^{-i\pi/6}\lambda_j)}
                      {\operatorname{Ai}'(-\lambda_j)},
$$
where $-\lambda_j$ are the negative Airy zeros in decreasing order. The series converges locally normally where $\Re(z e^{-i\pi/6})>0$, so the identity extends there. On the indicated strip the cubic exponential costs at most $\exp(C\epsilon\Re z)$, absorbed by the first residue for small $\epsilon$. Cauchy's formula on slightly smaller disks gives the derivative bounds, reducing $a$.

For the first estimate put $w=-x$ in the defining integral with Fourier factor $e^{-ixz}$ and prefactor $e^{-iz^3/3}$. Deform to
$$
     w=z^2 W,\quad W=1+(1-i/2)y,\quad -\infty<y<\infty.
$$
The denominator is $\operatorname{Ai}(e^{-i\pi/3}w)$. The pole ray has angle $-2\pi/3$. For positive $z$ rotate the two ends in their decay sectors to the directions of the displayed line through zero, then translate the line to the right. No pole is crossed. A sufficiently small rotation for complex $z$ retains these properties. The Airy argument here stays in a closed subsector of $|\arg|<\pi$ and $|W|\asymp1+|y|$. By the [uniform Airy expansion](https://dlmf.nist.gov/9.7.E5) the modulus for large $|z|$, including the differential, is bounded by
$$
 C|z|^{5/2}(1+|y|)^{1/4}\exp(\Re(z^3 F(y)))\,dy,\quad
 F=i(-1/3+W-2W^{3/2}/3).
$$
Use the principal square root. We have $F(0)=0$ and
$$
       F'(y)=\frac{(-1-3i/4)y}{1+\sqrt W}.
$$
The real part of $(-1-3i/4)/(1+\sqrt W)$ is at most $-c/(1+\sqrt{|y|})$. Indeed for $y<0$ the imaginary part of $\sqrt W$ is positive, and for $y\ge0$ its argument lies between $-\tfrac12\arctan(1/2)$ and zero. The modulus of the quotient is at most $C/(1+\sqrt{|y|})$. Thus after a small rotation of $z$ we still have
$$
             \Re(z^3 F(y))\le -c |z|^3\min(y^2,|y|^{3/2}).
$$
Integrating gives $O(|z|)$, and Cauchy's formula inside the sector proves (3).

Replace each smooth symbol in (2), including $Z$, by the Fourier sum over $|\xi|\le h^{-1/2}$ of a smooth periodic extension agreeing on a slightly larger arc. Preserve reality of $Z$ on the real axis. Denote the resulting sum by $g_N$. Smoothness gives errors smaller than every power of $h$ in any fixed real derivative of each symbol. On $|\Im s|\le C h$ the truncated symbols have bounded derivatives of all fixed orders by absolute summation. Consequently
$$
             g-g_N=O_N(k^{-N}) \quad\text{on the real arc}.         \tag{4}
$$
Indeed (3) gives polynomial bounds on every real derivative of the profiles, also across the simple zero. For some $r_0,\alpha_0>0$, on disks about real centers in the $S$ coordinate we have
$$
 \begin{array}{c|c|c}
                   &\text{radius }r&\sup |g_N|\\ \hline
 \beta\ge0         &r_0&C_N A\\
 \beta<0           &r_0/A&C_N e^{-\alpha_0 A}.
 \end{array}                                                       \tag{5}
$$
For large $A$ the real profile argument has size comparable to $A$ and varies by at most $Cr$ on a disk. Apply (3), and use boundedness on compact sets for the remaining centers. These estimates impose no analyticity on the original smooth symbols.

## 2. A local solution for the approximate data

The identities $\chi_{ss}+\chi_{tt}=0$ and $\chi_s^2+\chi_t^2=1+b$ of (I.3) give the equation
$$
   v_{TT}+2i h^{-1}\chi_t v_T
                 =-h^2 v_{SS}-2i\chi_s v_S,\qquad
            v(S,0)=0,\quad v_T(S,0)=g(s).                           \tag{6}
$$
Solve it with datum $g_N$ instead, calling the solution $v_N$. For some fixed $T_*>0$ and real $|T|\le T_*$, the bounds of (5) hold for $v_N$ and $\partial_T v_N$ on the concentric half disks, with new constants and possibly a smaller $\alpha_0$.

Here are details of this uniform existence assertion. Invert the left side by first solving for the derivative. Its kernel from $T'$ to $T$ is
$$
      \exp\left(-2i h^{-1}\int_{T'}^T\chi_t(s,h^2 z)\,dz\right).
$$
As $\chi_t$ is real for real $s$ and its $s$ derivative is bounded, the kernel has modulus at most $C$ on the disks for $|T|\le1$. Integrating once more gives a kernel bounded by $C|T-T'|$. The same statements hold in the negative time direction. Iterate the right side of (6) starting with the homogeneous solution. For $j\ge1$ take $j$ equally spaced radius losses from $r$ to $r/2$. Cauchy's formula and the ordered time integrations bound the $j$th contribution to the derivative by
$$
    C\sup |g_N|\,
           \left[C\left(\frac{j}{r}+\frac{h^2 j^2}{r^2}\right)\right]^j
                      \frac{|T|^{2j}}{(2j)!}.                       \tag{7}
$$
For the value there is an extra factor $|T|/(2j+1)$. Indeed the initial value term is bounded by $C|T|\sup|g_N|$, and each value integration gains two time powers with the corresponding factorials. For the final derivative integration it gains one. This argument applies equally to a source on the right of (6), starting with $C|T|\sup|\text{source}|$ for the derivative and $C|T|^2\sup|\text{source}|$ for the value.

Bound the power of the sum by $2^j$ times the sum of the powers. The first series is bounded by $C\exp(C T^2/r)$ since $(2j)!\ge j!\,j^j$. The second is geometric for $Ch|T|/r$ sufficiently small by $(2j)!\ge(2j/e)^{2j}$. Now $h/r$ is uniformly bounded in (5). In the shadow choose $T_*$ so small that $\exp(C T_*^2 A/r_0)$ costs less than half the available exponential decay in the exponent. These estimates prove convergence on the half disks, and differentiation on smaller disks verifies (6). The series agree on overlaps since each iterate is the same there. Thus
$$
                     W=e^{ik\chi}v_N
$$
solves the exact equation (I.3) locally on both sides for these times. In particular no truncation error in the differential equation has to be propagated from one side to the other.

## 3. Comparison with the physical continuation

On a smaller fixed arc we claim that for some fixed $T_0>0$,
$$
           |u-W|\le C k^{-3}|t|,\qquad |t|\le T_0 h^2 .             \tag{8}
$$
We give the frequency estimates because an argument using only the real error in (4) for elliptic Cauchy data would not justify (8).

Put $\tau=(\log k/k)^{2/3}$ and use the multiplier $\phi_\xi$ of (I.7)–(I.8), with $\phi_\xi\ge\sqrt{(\xi^2-k^2)_+}$. For a fixed $P\ge 1$,
$$
 \sup_{|t|\le h^2}
  \big(\|e^{40\tau\phi}u\|_2+\|e^{40\tau\phi}u_t\|_2\big)
                           \le C k^P.                                \tag{9}
$$
For $t\ge0$ this is (I.8). For $t\le0$ the exterior proof of (I.7) already bounds the weighted value on $[-100\tau,0]$ with weight parameter $(t+100\tau)/2$. On $[-h^2,0]$ the derivative bound follows by differentiating the same Dirichlet Green formula. On the high modes its kernel derivative is bounded by $C e^{-\phi_\xi|t-z|}$ by the two hyperbolic sine factors, and the derivative of the term from $-100\tau$ costs at most $C\phi_\xi e^{-(t+100\tau)\phi_\xi}$ before weighting. On the other modes the weight is polynomial, and the unweighted derivative is polynomial by integrating (I.3) projected on those modes from the known wall current. This proves (9).

Fix an integer $Q>P+40$ and take $N>Q+5$ in (2). Set
$$
     \Gamma=Lh^{-2}\log k,\qquad
     \Pi=1_{\{\xi^2\le k^2+\Gamma^2\}} .
$$
We show that for $L$ sufficiently large and any fixed smooth cutoff $\zeta$ supported inside the arc,
$$
   \|(1-\Pi)(\zeta f)\|_{H_s^2}
         +\|(1-\Pi)(\zeta f_t)\|_{H_s^2}=O_{\zeta,N}(k^{-Q}),
     \qquad f=u,W,\quad |t|\le \min(1,T_*)h^2.                      \tag{10}
$$
For $u$ split at $\xi^2=k^2+\Gamma^2/4$. Above it (9) gives arbitrary algebraic decay since $\tau\Gamma=L(\log k)^{5/3}$. Below it the frequency separation from $1-\Pi$ is at least $cL^2 h^{-1}(\log k)^2$, so the rapidly decreasing cutoff coefficients suffice, as in (I.9).

For $W,W_t$ write the integrands of their Fourier coefficients, apart from the cutoff, as
$$
       e^{ik\chi(s,t)-i\xi s} H(s,t),\qquad
       H=v_N\quad\text{or}\quad ik\chi_t v_N+h^{-2}(v_N)_T.
$$
By (5)–(7) these amplitudes are holomorphic on the indicated half disks, bounded by $C_N k^2$, and bounded by $C_N k^2 e^{-\alpha_1 A}$ on the shadow disks for a fixed $\alpha_1>0$. Frequencies above $k^2$ in absolute value are harmless by repeated real integration by parts. Indeed the disks have radius at least $c h^2$ in $s$, so real derivatives of order $j$ of the cutoff field and its $t$ derivative cost at most $C_{N,j,\zeta} k^{2+j}$.

It suffices for $\sqrt{k^2+\Gamma^2}<|\xi|\le k^2$ to obtain individual bounds $O(k^{-Q-6})$. End the real integration on the shadow side at $A=J\log k$, omitting a tail $O_N(k^2 e^{-\alpha_1J\log k})$. Choose $J$ sufficiently large in terms of $Q,\alpha_1$. Take the other endpoint off the cutoff support on the illuminated side. Shift the segment by $-i\operatorname{sgn}(\xi)\delta$, with
$$
             \delta=\frac{b_0 h}{J\log k}
$$
for a fixed sufficiently small $b_0>0$. The rectangle stays in the disks. On a shift of magnitude $0\le y\le\delta$ the phase factor has modulus at most
$$
      \exp\big(-y[|\xi|-k-Ck(h^2+y^2)]\big)
                         \le e^{-y(|\xi|-k)/2}.                      \tag{11}
$$
Indeed $|\chi_s(s,t)|\le1+C h^2$ on the real axis by conformality and the imaginary Taylor remainder after the linear term is $O(y^3)$. Also $|\xi|-k\ge cL^2 h^{-1}(\log k)^2$.

Extend $\zeta$ to $s+iy$ by $\sum_{j=0}^{m}(iy)^j\zeta^{(j)}(s)/j!$ with signed $y$. Its $\bar\partial$ derivative is $O_{\zeta,m}(|y|^m)$. Thus the integral error over the rectangle in Cauchy's formula is at most $C k^2 h^{m+1}$ by (11). The vertical edge in the shadow has the same exponential saving as the omitted tail, and the other vertical edge vanishes. The shifted segment contributes at most $C k^2 k^{-c b_0 L^2/J}$. Take $m$ and then $L$ sufficiently large. This proves the individual bounds and hence (10) by summation. The constants $J,L$ need no further adjustment for any finite collection of fixed cutoffs.

Choose $0<T_0\le\min(1,T_*,1/L)$. For nested fixed cutoffs $\zeta_j$, each next one equal to one on a neighborhood of the preceding support, set $w_j=\Pi(\zeta_j(u-W))$, $E_j=\|\partial_t w_j\|_2+\Gamma\|w_j\|_2$. The argument of (I.10), in either time direction, gives for $0\le t\le T_0h^2$ and each sign
$$
 E_j(\pm t)\le C e^{2\Gamma t}(h^{-2}k^{-N}+k^{2-Q})
         +C\frac{k}{\Gamma}\int_0^t e^{2\Gamma(t-z)}E_{j+1}(\pm z)\,dz .
                                                                    \tag{12}
$$
Indeed both value data vanish, and (4) gives the derivative error. The forcing from multiplication by the metric perturbation is bounded by $C k^2 h^2 E_j/\Gamma$ plus the tail in (10) times $Ck^2$. The commutator $2\zeta'_j\partial_s+\zeta''_j$ costs $C k E_{j+1}/\Gamma$ plus the same tail bound. The free sine propagator and its derivative cost at most $2e^{\Gamma t}$ in this norm, and $k^2h^2/\Gamma^2=1/(L\log k)^2$ absorbs the metric term by Gronwall as in (I.10).

After multiplying by $e^{-2\Gamma t}$, each step costs a factor $C k h^2/\Gamma=C h/(L\log k)$. At the last cutoff we have $E_j\le C k^{P+5}$ by (9) and (5)–(7). Take sufficiently many fixed steps so that this contribution is below $k^{-10}$ before restoring the exponential. The exponential costs at most $k^2$ once, and the low frequency uniform norm costs at most $Ck$ by Cauchy–Schwarz. Using (10) for the discarded modes gives $|\partial_t(u-W)|\le C k^{-3}$ on the inner arc. Integration proves (8).

## 4. Lower bound for the local solution

We prove $|v_N|\ge c|T|/A^2$ on the required real arc, reducing $T_0$ if necessary. First consider large $A$ on the illuminated side, so $\beta\asymp hA$. Use the reflected approximation
$$
  W_1=e^{ik\chi}-e^{ik\psi}(a_0+k^{-1}a_1),\qquad V_1=e^{-ik\chi}W_1 .
$$
The phase and amplitudes are as in (I.5)–(I.6), composed with $X$. In physical coordinates $x=\gamma(y)+z(d+2\beta(y)\nu(y))$ they satisfy
$$
     \psi=d\cdot\gamma(y)+z,\qquad
     a_0=(1+2\kappa(y)z/\beta(y))^{-1/2},\qquad
     a_1|_{z=0}=0 .
$$
Here $\kappa$ is the positive curvature. We use the [scaled ray calculation, Section 2](../scratchpad2/intermediate-illuminated-fock-clearance.md) on the two sides. In a complex box about the real center of tangential size $c\beta$ and normal size $c\beta^2$,
$$
       |\partial_x^\alpha a_j|\le C_\alpha\beta^{-3j-2|\alpha|},
                        \qquad j=0,1 .                              \tag{13}
$$
Indeed scale $y-s,z$ by $\beta$ and the two physical displacements by $\beta,\beta^2$ respectively. The scaled forward map is uniformly analytic with triangular differential of diagonal entries one at the center. Its inverse is uniformly analytic on a smaller fixed scaled box. There $\beta(y)$ is comparable in modulus to $\beta$. The first transport correction integrates a bounded multiple of $\Delta a_0$ over a ray interval of length $O(\beta)$, giving (13) by Cauchy's formula. These estimates apply on fixed $S$ disks and $|t|\le T_0h^2$ once $A$ is large.

The difference $\nabla\psi-d=2\beta(y)\nu(y)$ is $O(\beta)$ on that box. Hence $\partial_t(\psi-\chi)$ is $O(\beta)$ on an $s$ disk of radius $c'\beta$, since the conformal coordinates with $|s-s_{\rm center}|\le c'\beta$, $|t|\le c'\beta^2$ stay in the box by Taylor expansion. Its $s$ derivative is $O(1)$ on a smaller such disk. The phase difference vanishes at $t=0$, so
$$
                  |\partial_S[k(\psi-\chi)]|\le C k h|t|=C|T|.
$$
It follows from reality at the center that $e^{ik(\psi-\chi)}$ is bounded on fixed $S$ disks. Thus $V_1$ satisfies (6) with a residual of size at most
$$
            C h^4 k^{-1}|\Delta a_1|\le C (h/\beta)^7\le C' A^{-7}
                                                                    \tag{14}
$$
there, since the lower transport terms cancel and the conformal metric is bounded.

We next compare the wall derivatives. Uniformly on the real diameter of a fixed $S$ disk,
$$
                   |g_N-\partial_T V_1(S,0)|\le C_N A^{-5}.         \tag{15}
$$
To see this, expand (2) after multiplication by $h$, using the positive large-argument expansion with derivatives. The term from indices $\ell,m,j$ is a bounded smooth factor times
$$
                    k^{-\ell-m-j} Z^{1-\ell-3j}.
$$
With $n=\ell+m+j$ this is $O(\beta(k\beta^3)^{-n})$. The differentiated asymptotic remainders have the same bound at the first omitted order. Keep $n=0,1$ and use $k\beta^3\asymp A^3$. At every fixed illuminated point these coefficients equal those of $h\partial_T V_1(S,0)$ by uniqueness of the asymptotic expansion and (I.5). The latter has just one additional term of order $k^{-2}\partial_t a_1=O(k^{-2}\beta^{-5})$ by (13). This comparison is pointwise in the coefficients on the entire punctured arc. Divide the remainder by $h$, and use (4) with $A\le C/h$, to obtain (15). No uniformity of the constants in (I.5) at grazing is used.

On the complex disk the derivative difference is at most $C_N A$ by (5), (13) and the boundary phase derivatives. Apply the maximum principle to its logarithmic modulus on the upper and lower half disks with (15) on the diameter. On a sufficiently small concentric disk the harmonic measure of the diameter is at least $5/6$, by scaling and continuity at its midpoint. Hence the difference is at most $C_N A^{-4}$ there. Use (7) with this derivative datum and the source (14) on a fixed smaller disk. This gives
$$
                     |v_N-V_1|\le C_N |T| A^{-4}                    \tag{16}
$$
at the real center, uniformly for large $A$.

Finally $z_t=-1/\beta$ at $t=0$ by taking the normal component in the ray coordinates. Along the real coordinate curve, (13) yields
$$
    a_0=1+\kappa t/\beta^2+O(t^2/\beta^4),\qquad
    k^{-1}|a_1|\le C\frac{|t|}{\beta^2}(k\beta^3)^{-1}.
$$
For either sign of $t$, the reverse triangle inequality gives $|V_1|\ge c |T|/A^2$ once $A$ is sufficiently large. Increasing the fixed threshold for $A$ absorbs (16).

For bounded $A$ the leading term of (2) is bounded away from zero in modulus by $b_{00}(s_*)\ne0$ and the nonvanishing of $\Psi$ on compact real intervals. The higher terms tend uniformly to zero. Hence $|g_N|\ge c>0$ by (4). Equations (5)–(7) give
$$
                      v_N=Tg_N+O(T^2)
$$
uniformly here, since $\chi_t/h$ is bounded on these real centers. Choose $T_0$ smaller after fixing the large-$A$ threshold and the desired finite shadow range. This proves the local lower bound in both regimes.

By (8) and $A\le C/h$, the same estimate holds for $u$ with a smaller constant. Off the tangency arcs on compact illuminated patches the estimate for $t>0$ follows from (I.1). For $t<0$ it follows from the physical exterior expansion up to the wall in Section 1 of that proof, since the leading amplitude decreases by at least $c|t|$, the higher terms vanish at the wall and the first derivative remainder is $O(k^{-1})$. On a straight normal of signed depth $\rho$ the conformal coordinates are $s=s(p)+O(\rho^2)$ and $t=\rho+O(\rho^2)$. The change in $\beta$ is $O(\rho^2)=o(h)$ for $|\rho|\le c h^2$, so one can start with a slightly larger fixed shadow range. This proves (1).

## 5. From two fields to arbitrary competitors

Apply (1) to $d$ and $-d$ and take the smaller collar width. On each of the two open collars
$$
             C_\pm=\{p\pm r\nu(p):p\in\partial D,\ 0<r<c h^2\}
$$
the pair of continued fields has no common zero, since one direction always illuminates $p$. Each collar is connected. We first show that there is a point in $C_+$ accessible from infinity in the joint exterior. At the support point with $\nu=-d$, the [zero-free reflected ray estimate](../scratchpad/illuminated-rays.md) gives $U_d(p+r\nu)\ne0$ for every $r>0$ at sufficiently high frequency. If the ray met $\overline K$, the farthest meeting point would have zero Dirichlet value by Rellich's lemma, equality farther along the ray and continuity, an impossibility.

Travel from this ray along any path in $C_+$. Until a first meeting with $\overline K$, both fields agree with the physical fields of $K$ by unique continuation. At a first meeting both would vanish. Hence $C_+$ is disjoint from $\overline K$ and the two pairs agree throughout it.

If some point of $\partial D$ is outside $\overline K$, cross there into $C_-$. The continued fields coincide with the physical fields of $K$ across the crossing by unique continuation. The same first-meeting argument on paths in $C_-$ excludes every point of $\overline K$ there. No point of $\partial D$ can belong to $\overline K$ either, since it would have to be approached by interior points of $K$ in the collars. This gives the second alternative.

Otherwise $\partial D\subset\overline K$. As the exterior of $K$ is connected, it has no point inside $D$ by separation by $\partial D$. Thus $D\subset K$ by regularity of the obstacle, and the empty outer collar makes $D$ a whole component. The tubular neighborhood theorem gives the asserted distances, reducing $c$ if necessary. $\square$

**What worked.** The normal oscillations in (6) have a bounded integrating factor on suitable complex tangential disks. This allows a fixed scaled normal interval. The frequency projection then controls the discrepancy from the physical solution with only a polynomial loss. Opposite incidence makes the two resulting nonvanishing regions cover each full collar.

**Where it stops.** This does not exclude material deeper inside or separate components farther outside. It concerns a fixed analytic positively curved planar host at high frequency. Two directions that are not opposite can leave a common shadow. The [checks](check_grazing_collar.py) concern the algebra and scales used in the proof.

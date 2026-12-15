# A logarithmic condition at the inner circle, with no outer bound

Consider two bounded planar Jordan domains $\overline K\subset W$. Compare the $C^2$ sound-soft obstacles $A\cup K$ and $A\cup W$ with connected exteriors. The common material $A$ is empty or separated by a positive distance from $\overline W$ and outside it. Let $F$ take $a<|t|<1$ conformally onto $W\setminus\overline K$, with the inner circle mapping to $\partial K$, and be holomorphic and one-to-one in a neighborhood of this closed annulus. Suppose $F$ is holomorphic throughout $\rho<|t|<1/\rho$, $0<\rho<a$. Write
$$
 B=-\log\rho,\quad L=-\log a,\quad H(w)=F(e^w),\quad
 X(w)=H(w),\quad Y(w)=\overline{H(-\bar w)} .
$$

**Theorem.** For some sufficiently small $\delta>0$ assume
$$
 m(\theta)=\sup_{\substack{0<s\le\delta\\ |v-\theta|<2s}}
          \log(2+|F(\rho e^{s+iv})|),\qquad
              \int_0^{2\pi} m(\theta)\,d\theta<\infty .                \tag{1}
$$
There is **no size assumption** on $F$ near $|t|=1/\rho$. If even one prescribed incident plane wave at $k>0$ gives the same complete complex far field for the two obstacles, then $F$ continues holomorphically through both $\rho e^{i\theta}$ and $\rho^{-1}e^{i\theta}$ for every $\theta$ in some nonempty open interval. In particular, a natural boundary on either circle rules out an exact match at any two prescribed directions, including opposite directions.

For example, (1) holds if for some $q>1$ the circular integrals of $\log^q(2+|F|)$ stay bounded near the inner circle. To see this, take the negative Laurent powers as a disk function of $\rho/t$, since the other powers are bounded there. The positive logarithm, with 2 added inside the log as in (1), has a positive harmonic majorant given by Poisson integration of an $L^q$ function. Indeed compare on increasing circles and take a weakly convergent subsequence in $L^q$. The cone maximum of the Poisson integral is bounded by a constant times the centered maximal function of that density, by summing over intervals of lengths doubling from $s$. This is integrable by the $L^q$ maximal inequality. In particular, any positive power moment of the inner values suffices.

We use the [simultaneous-boundary argument](simultaneous-boundaries-of-the-gap.md), which treats bounded inner values. Two issues arise with unbounded values. First, even the regular part of a continued wave needs a growth estimate. Second, knowing only one real projection of $X$ seems to leave open escape in the perpendicular direction. A square root on a suitable subdomain will control that escape. Section 5 exhibits outer growth excluded by [the two-unbounded-edges proof](paired-continuation-with-two-unbounded-edges.md).

## 1. The disk over the exterior and a harmonic majorant

Let $E,E'$ be the exteriors of $A\cup K,A\cup W$, respectively. In $1<|t|<1/\rho$ let $\Omega$ be the component of $F^{-1}(E')$ adjacent to the unit circle, containing an outer collar by the initial univalence. Take a holomorphic universal covering $t:\mathbb D\to\Omega$ based in this collar. On the disk, with variable $\zeta$, use
$$
 w=\log t,\quad X=X(w),\quad Y=Y(w),\quad
 u_j=\log((X-c_j)/r_j),\quad P=1+\sum_j\log|1+u_j|,
$$
choosing one disk of center $c_j$ and positive radius $r_j$ compactly inside each material component of $A\cup K$. Choose the lifts from the collar. We have $0<\Re w<B$, $\Re u_j>0$. Both $|w|$ and $P$ have bounded circular second moments by equality of the mean squares of the centered real and imaginary parts of a holomorphic function, applied to $w$ and to $\log(1+u_j)$.

Take $\delta$ smaller if needed, in particular $\delta<\min(1,B,2(B-L))$. At $w=B-h+i\theta$, $0<h\le\delta$, set
$$
 R(w)=2+\sup_{\substack{h/2\le s\le\delta\\ |v-\theta|\le s/2}}
                               |Y(B-s+iv)|.
$$
For $h>\delta$ set $R$ to a fixed constant bounding $2+|Y|$ there. We can increase constants freely below. For $|\phi-\theta|\le h/2$ one has $\log R(w)\le m(\phi)$. The disk Poisson integral of $m$ at $e^{w-B}$ is therefore at least $c\log R(w)$ on the collar, by integrating just over this interval.

There exists a positive harmonic $Q$ on the covering disk with uniformly integrable circular values such that
$$
          Q\ge 1+\log R(w)+\log(2+|w|)+P .                         \tag{2}
$$
Indeed, for $\log R$ use the preceding Poisson integral composed with $e^{w-B}$, scaled and increased by a constant. Truncating the nonnegative input $m$ gives bounded harmonic functions, with the positive remainder having arbitrarily small circular means by its value at the center. This proves uniform integrability. For $P$ use $P$ itself. For $|w|$ use the Poisson integral of the absolute value of its $L^2$ boundary function, available by the power series and Parseval. This proves (2).

## 2. Controlling the incident phase when $Y$ is large

Suppose the patterns agree for direction $d=(d_1,d_2)$. Put
$$
            p=k^2/4,\qquad
            \eta=ik(d_1-id_2)/2,\quad \sigma=ik(d_1+id_2)/2 .
$$
We claim that on the covering disk
$$
 |\Re(\eta X)|\le C\left(R^2+\sqrt{(1+|X|)R}+\log(2+|w|)+P\right).     \tag{3}
$$

We detail the dependence on $R$. As in [Sections 1–2 of the simultaneous-boundary proof](simultaneous-boundaries-of-the-gap.md), complexify the total field of $A\cup K$ and its conjugate separately. Each has incident term $\exp(\pm(\eta X+\sigma Y))$. The continued total fields vanish at the lifted outer endpoint $(X(w),Y(w))$ by the outer zero and continuation from the unit collar. Their pullbacks $V(z,w)$ in the logarithmic rectangle vanish also at $z=b(w)=w-2L$ by the inner zero. These continuations require only the open strips $|\Re z|,|\Re w|<B$.

First keep $\Im w$ in one bounded turn, using finitely many patches. Near the edge fix a closed horizontal rectangle in $|\Re z|<B$ containing $0,b(w)$ in its interior. The rectangle exists because $-B<B-2L<B$. Put $D=V_z$ and
$$
 J_w f(z)=H'(z)\int_{b(w)}^z f(v)\,dv,\qquad G=e^{pYJ_w}D .
$$
The inner zero and $V_{zw}=-pH'(z)Y'(w)V$ give
$$
      D_w=-pY'J_wD,\qquad
      G'=(\partial_w e^{pyJ_w})e^{-pyJ_w}G\big|_{y=Y(w)},             \tag{4}
$$
where the partial derivative holds $y$ fixed. On continuous functions holomorphic inside the rectangle, $J_w$ and its parameter derivative are uniformly bounded. Thus the exponentials, their partial derivatives in $w$ and the coefficient of $G$ are bounded by $C e^{C R}$ for $|y|\le R+1$, by the exponential series. Hereafter $R=R(w)$ is fixed at the target.

Approach along the normal $v=B-s+i\theta$ from $s=\delta$ to $s=h$. Initial traces up to depth $\delta$ are bounded on compact paths. Split the remaining path at
$$
                     s_0=\delta e^{-C_0 R}
$$
with $C_0$ sufficiently large. For $h\le s\le\delta/2$, Cauchy's estimate on disks of radius $s/4$ gives $|Y'(v)|\le C R/s$ by the window defining $R$. For $s>\delta/2$ use the fixed compact bound.

On the part with $s\ge s_0$ we obtain $\int |Y'|\,|dv|\le C R^2$. The first equation of (4) gives $\|D\|\le C e^{C R^2}$ by integration. If $h<s_0$, use the equation for $G$ on the rest. Its length times the coefficient bound is at most $C\delta e^{-C_0R}e^{CR}\le C$, so $G$ and then $D$ also satisfy the bound $C e^{C R^2}$ there. The same holds for $G$ on the full path. No bound on the total variation of $Y$ all the way to the edge was used.

Let $g_{\rm sc}(v)$ be the trace at $z=0$ with the incident term removed. On this path it has the form $\Gamma(v,Y(v))$, where
$$
 \Gamma(v,y)=\int_{b(v)}^0(e^{-pyJ_v}G(v))(z)\,dz
                       -\exp(\pm(\eta H(0)+\sigma y)).
$$
For $|y|\le R$ the function and its partial derivatives $\Gamma_v,\Gamma_y,\Gamma_{vy}$ are bounded by $C e^{C R^2}$ by (4) and Cauchy's estimate in $y$.

To apply this estimate, first use a direct physical horizontal path from $X_b=H(0)$ to large $X$ in $E$, going out along a fixed corridor, around a bounded angle and then radially. This has length $O(1+|X|)$ and positive separation from the walls. At the initial vertical coordinate the horizontal scattered trace and its derivative there are bounded by $C e^{C\sqrt{1+|X|}}$ by the [compact layer estimate](outer-natural-boundary-of-the-gap.md). In the [two-coordinate formula (6)](rational-maps-of-the-gap.md), the kernel
$$
       J(z)=\sum_{n\ge0}\frac{(-pz)^n}{(n!)^2}
$$
at arguments of size $O((1+|X|)R)$ is bounded by $C e^{C\sqrt{(1+|X|)R}}$. The initial term and horizontal integral obey this estimate with larger constants.

The vertical integral is
$$
       \int_0^w J((X-X_b)(Y(w)-Y(v)))\,d g_{\rm sc}(v).
$$
Initial compact pieces are harmless. On the normal segment set
$$
       S(v,y)=\int_0^y J((X-X_b)(Y(w)-q))\Gamma_q(v,q)\,dq.
$$
The term with $Y'$ is the endpoint difference of $S(v,Y(v))$ minus the integral of $S_v(v,Y(v))\,dv$. Together with the remaining term involving $\Gamma_v$ this bounds the direct scattered field by
$$
                 C\exp\!\left(C R^2+C\sqrt{(1+|X|)R}\right).
$$
All estimates also hold away from the edge by compactness of the vertical paths in one turn.

For completeness the cost of changing the lift is the one in [Section 2 of the simultaneous-boundary proof](simultaneous-boundaries-of-the-gap.md). Each horizontal or vertical turn adds an entire function of the two physical coordinates, obtained by replacing the logarithm in the layer potential by its increment. Its kernel is a constant multiple of the regular Bessel series and has the same bound $C e^{C\sqrt{(1+|X|)R}}$ for these arguments. This continuation identity starts on the collar, so it remains valid on the strip even when the reflected coordinate leaves the physical domain. The winding differences cost a factor at most $C(1+|w|+\sum_j |u_j|)$, since the direct path has bounded argument change and the vertical path uses a bounded turn before adding the complete turns. Apply the bound at the zeros to both signs of the incident exponential and take logarithms. Since $|\sigma Y|\le C R$, we get (3). For bounded $X$ it holds directly.

## 3. A square root rules out concentration at infinity

Write $f=\eta X$. Equations (2)–(3) and the elementary bound on the geometric mean give, for a fixed $C_1>0$,
$$
                  |\Re f|\le |f|/4+e^{C_1 Q}.                         \tag{5}
$$
Let $g$ be the Green function of $E'$ with pole at infinity, zero on its boundary. Then $U=g(X)$ is positive harmonic on the covering disk. Since $U=\log|f|+O(1)$ for large $|f|$, large $U$ gives $|f|\ge c e^U$. We show that **the circular values of $U$ are uniformly integrable**. A bound on their means alone would allow loss of the entire positive mean at a singular boundary set.

For large $T$ put $a_T=4e^{C_1 T}$ and use the open set $Q<T$. When $|f|\ge a_T$ there, (5) implies $|\Re f|\le |f|/2$. Thus $f$ avoids both real rays of modulus at least $a_T$, and the principal square root gives a positive harmonic function
$$
                  V_T=\Re\sqrt{a_T^2-f^2}\qquad(Q<T).
$$
Whenever $|f|\ge a_T$ on this set,
$$
             \Re(a_T^2-f^2)\ge a_T^2+|f|^2/2,
                 \qquad V_T\ge |f|/\sqrt{2}.                         \tag{6}
$$
At the disk center $V_T(0)\le a_T+|f(0)|$ for $T>Q(0)$.

Fix a radius $r<1$ in the covering disk. Write $\mathcal P_r$ for Poisson extension from its circle and let $M=(C_1+2)T$. In the component of $|\zeta|<r$, $U<M$, $Q<T$ containing zero, compare $U$ with
$$
 \mathcal P_r[\min(U,M)]
 +\frac{2M}{T}\mathcal P_r[(Q-T/2)_+]
 +C_2 M e^{-M} V_T .                                                  \tag{7}
$$
For all large $T$ the first summand dominates on the circular part. On the part $Q=T$ the second is at least $M$ by subharmonicity of $(Q-T/2)_+$. On $U=M$ with $Q<T$, (6) and $|f|\ge c e^M$ make the third at least $M$ for fixed sufficiently large $C_2$. At corners the same lower limits suffice. Hence (7) majorizes $U$ by the maximum principle. At zero the mean value property gives
$$
 \operatorname{avg}_{r}(U-M)_+
    \le \frac{2M}{T}\operatorname{avg}_{r}(Q-T/2)_+
              + C_2 M e^{-M}(a_T+|f(0)|).
$$
The right side tends to zero uniformly in $r$, proving the claim. In particular the argument uses only one real projection in (5).

## 4. A bounded sequence suffices for continuation

The positive harmonic $U$ has finite cone limits almost everywhere with boundary mean $U(0)>0$. This follows from uniform integrability and the Poisson formula, or by taking a weak limit of its circular measures, which is absolutely continuous by uniform integrability. Both $X$ and $Y$ also have finite cone limits almost everywhere. Indeed $\log(2+|X|)\le C+U$ and $\log(2+|Y|)\le Q$. For a holomorphic function with this kind of harmonic majorant, multiply by the exponential of a holomorphic function with real part minus that majorant. The product and multiplier are bounded and have angular limits almost everywhere, and the multiplier has nonzero limit almost everywhere by boundary uniqueness. The function $w$ has the same limit property by its circular second moments. Finally $Q$ has finite angular limits almost everywhere.

Thus on a positive length set of the covering circle,
$$
      X\longrightarrow X_*\in E',\quad Y\longrightarrow Y_*\in\mathbb C,
      \quad w\longrightarrow w_*,\qquad \Re w_*=B,                    \tag{8}
$$
and $Q$ stays bounded in each fixed cone near its vertex. Indeed $U_*>0$ excludes the walls. The limit of $t$ cannot be interior to $\Omega$, since a terminal radius would stay on a single sheet of an evenly covered disk and have an interior limit in the covering disk. An intermediate radius with $X_*\in E'$ would belong to $\Omega$, while the unit circle maps to $\partial W$. This proves (8).

We explain why a tangential approach of $w$ to $w_*$ causes no issue. At one of these covering-circle points restrict to a sufficiently short cone. Its $X$ values lie in a fixed interior disk about $X_*$, on a fixed physical lift by connectedness. Use the horizontal rectangle of Section 2 followed from $0$ by a fixed chain of physical disks ending in this last disk. Keep all joints and moving endpoints strictly interior. Use $D$ for the horizontal derivatives of the two real components of the total field after complexification, in each chart. The definition of $J_w$ on the chain multiplies the primitive from $b(w)$ by the derivative of the physical projection in each chart. Equation (4) holds on this product space by the same inner zero. See [Section 3 of the simultaneous-boundary proof](simultaneous-boundaries-of-the-gap.md).

The estimate for $D,G$ in Section 2 applies on this fixed chain as well, taking $C_0$ large enough for its operator norms. The normal paths used to estimate them can leave the covering image, since only the inner zero is needed for (4) and the horizontal chain is fixed. The strip is open all the way up to the edge. The imaginary parts of the relevant $w$ stay in a bounded interval, so the compact initial bounds are uniform for this chain. By (2) the target values $R(w)$ are bounded in the cone. We get **uniform bounds for $D,G$** on the chain, even on slightly enlarged charts by fixing those enlargements first. We do not infer that $G$ converges along the projected path.

Recall the differential system of [Sections 3–4 of that proof](simultaneous-boundaries-of-the-gap.md). With $\xi$ the physical projection, write $Z=H(b)$, let $A_0,A_1$ be the two derivative vectors at the respective zeros $b,X$, and take
$$
       M_1=\int_b^X V\,d\xi,\qquad M_2=\int_b^X(X-\xi)V\,d\xi .
$$
Then $A_1X'-A_0=pY'M_1$ and $M_1'=-(X-Z)A_0-pY'M_2$, with derivatives in the local coordinate $w$. If $A_0,A_1$ are generically independent the first identity solves for $X',Y'$. Otherwise differentiate the common ratio of their entries. The partial derivatives of the ratios in $w$ at fixed horizontal parameter vanish at the zeros, and the common ratio along the zeros is nonconstant by independence of the two real fields and Cauchy uniqueness. This determines $X'$. One nonzero entry of $M_1$, or of $M_2$ if $M_1$ vanishes identically, determines $Y'$. Both moments cannot vanish identically together by the second equation, since $X-Z$ and $A_0$ are not identically zero. These calculations and the clearing of denominators are also given in [Sections 3–4 of the two-unbounded-edges proof](paired-continuation-with-two-unbounded-edges.md).

Thus a product $\Delta$ of holomorphic denominators is not identically zero on the covering disk. It is single-valued there since the horizontal paths are lifted from the collar, and the primitives agree on overlapping chains. At $\Delta\ne0$ the formulas and (4) give a holomorphic differential equation for $(G,X,Y)$ in $w$. By angular boundary uniqueness $\Delta$ cannot tend to zero in cones at every point of the positive length set in (8). For the version with no size bound on $\Delta$, see [the Poisson argument in Section 4 here](simultaneous-boundaries-of-the-gap.md). Hence there is a sequence in one such cone tending to its vertex with $|\Delta|$ bounded below by a positive constant.

Pass to a subsequence on which $G$ converges in the sup norms on the smaller closed charts, by the bounds on enlarged charts and compactness for holomorphic functions. The limiting state has nonzero denominator by continuity of interior evaluations and primitives. The holomorphic differential equation near this state has a common positive existence radius for all sufficiently late members of the sequence, by Picard iteration on a fixed smaller neighborhood. The resulting functions of $w$ agree with the original $X(w),Y(w)$ near each starting point by local uniqueness, since $w$ is a local coordinate on the cover. The disks eventually contain $w_*$. By the identity theorem on the intersection with the strip this gives continuation of both coordinates through $w_*$. Reflection gives the required two arcs.

## 5. Example outside the outer integral condition

Let $(\theta_j)_{j\ge1}$ enumerate the dyadic fractions of a turn, with $\theta_1=0$, and define on the unit disk
$$
 \begin{aligned}
 U_1(z)&=\exp\!\left(\sum_{j\ge1}2^{-j}
                (1-e^{i\theta_j}z)^{-1/2}\right),\\
 U_2(z)&=\exp\!\left(\sum_{j\ge1}2^{-j}
           \frac{1+e^{-i\theta_j}z}{1-e^{-i\theta_j}z}\right),\\
 F(t)&=t+\epsilon\left(U_1(\rho/t)+U_2(\rho t)\right),
                      \qquad a=1/2,\quad \rho=1/4 .
 \end{aligned}
$$
Use principal powers. The series converge locally uniformly and have positive real parts in the exponents. On the compact annulus $0.49\le|t|\le1.01$ the perturbation without $\epsilon$ has bounded divided differences, by holomorphy near the diagonal and compactness off it. Thus small $\epsilon>0$ gives the required injectivity and wall orientation. At every listed angle both edges have unbounded radial values because of the corresponding single term, while the opposite series stays bounded at that edge. This gives two natural boundaries.

For the inner edge, with $\operatorname{dist}$ denoting distance modulo $2\pi$, the cone condition gives
$$
       m(\theta)\le C+C\sum_{j\ge1}2^{-j}
                      \operatorname{dist}(\theta,\theta_j)^{-1/2}.
$$
Indeed $|1-e^{-s+i(\theta_j-v)}|$ is bounded below by a constant times $s+\operatorname{dist}(v,\theta_j)$, and $|v-\theta|<2s$. The majorant is integrable. No positive power of the inner values has bounded circular means, since on angles $|\theta|<s$ the first term alone gives growth at least $\exp(c/\sqrt s)$ before multiplication by $\epsilon$.

At the outer edge $t=\rho^{-1}e^{-s+i\theta}$, on $|\theta|<s$, the first term in the real part of the exponent for $U_2$ is at least $c/s$ by the Poisson kernel formula. The other real parts are positive. Thus $\log(1+|F(t)|)\ge c'/s$ there for small $s$. The outer logarithms fail uniform integrability even on a single shrinking interval. The theorem still excludes matching for any one incident plane wave.

[Finite checks](check_no_outer_bound.py) cover the square-root inequality, the depth split and the radial estimates of the example. They do not establish the continuation theorem.

**Scope.** This gives a necessary condition on the map of a strictly nested planar gap. Isolated singularities can leave paired regular arcs. Nothing here excludes a match in that case or addresses all pairs of obstacles.

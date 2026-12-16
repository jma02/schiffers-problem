# Opposite waves for a rational exterior with a simple pole at zero

**Theorem.** Let $D$ be a planar sound-soft Jordan solid whose exterior is parametrized by the following map, regular and univalent on the closed unit exterior in the sphere,
$$
             f(w)=aw+b_0+\frac{b_1}{w}
                 +\sum_{j=1}^N\sum_{\ell=1}^{m_j}
                              \frac{c_{j,\ell}}{(w-p_j)^\ell},
      \qquad 0<|b_1|<|a|,\quad 0<|p_j|<1 .
$$
Here the $p_j$ are distinct and $c_{j,m_j}\ne0$. For any fixed $k>0,d\in S^1$ and bounded sound-soft solid $D'$ with $C^2$ boundary and connected exterior,
$$
    u_D^\infty(\hat x,\pm d)=u_{D'}^\infty(\hat x,\pm d)
             \quad(\hat x\in S^1,\ \text{both signs})\quad\Longrightarrow\quad D=D'.
$$
Together with the [nonparallel theorem](simple-pole-at-zero.md), this gives **every pair of distinct directions fixed in advance**. The [case without a pole at zero](rational-exteriors-with-multiple-poles.md) has the same conclusion. There is no restriction on the number or multiplicities of the nonzero finite poles.

The issue specific to opposite directions is a possible nonzero constant displacement. We obtain two expansions for the displacement by continuing the *same* branch. Their first discrepancy is proportional to the constant. The proof that the branch is common uses different arguments according to the angle of incidence.

## 1. Locating a branch and fixing its displacement

We can take $N\ge1$ since an [ellipse](../scratchpad/soft-ellipse-all-k.md) needs only one direction. Keep the notation
$$
\begin{aligned}
 X&=f(1/t)-f(1),\qquad Y=\overline{f(\bar u)-f(1)},\qquad
 \lambda=k^2/4,\qquad \alpha=ik\bar d/2,\qquad \beta=ikd/2,\\
 c&=a/\bar b_1,\qquad \sigma=c\alpha,\qquad \gamma=\beta/c,\qquad D_0=\alpha-\gamma .
\end{aligned}
$$
The total fields $U_+,U_-$ have incident terms $e^{\pm(\alpha X+\beta Y)}$ after normalization by constant phases. Both and their physical conjugates vanish on the continued zero curve of a proposed distinct competitor. This is the [off-rim reduction](simple-pole-at-zero.md). Take the normalized component through the arc in the product of covering disks. Further identities from the arc hold on it by continuation.

The [fixed pair proposition](fixed-lifts-with-shared-poles.md) gives a pair of lifts sharing nonzero height measure. At $t=0,u=\bar p_j$ the horizontal traces are the incident traces plus small errors and the vertical traces are small. This alternative is excluded by Sections 2–3 of the [nonzero-pole proof](rational-exteriors-with-multiple-poles.md). Those sections use just these local trace bounds, the pole charts and the common measure. We are left with $t=u=0$ where the original diagonal is
$$
       X=P(Y)=cY+\Delta(Y),\qquad
       \Delta(Y)=\delta_0+d_m Y^{-m}+O(Y^{-m-1}),\qquad m\ge1,\ d_m\ne0 .      \tag{1}
$$
Here $\Delta$ is holomorphic at infinity and nonconstant. A constant would give a rational identity between $A(t)=X$ and $B(t)=Y$ on the diagonal. Their additional poles at $1/p_j$ and $\bar p_j$ are disjoint.

Use a square root $\kappa^2=-\lambda c$ and set
$$
           T=\kappa Y,\qquad w=\alpha c/\kappa,\qquad
                  L=w+1/w,\qquad E(Y)=\alpha P(Y)+\beta Y.
$$
Thus $|w|=\sqrt{|c|}>1$ and $E=LT+\alpha\Delta$. The fixed pair proposition and [all-scale comparison](affine-comparison-on-every-scale.md) give zeros with $X/Y\to c$ and every required bounded simultaneous phase shift of $X,Y$, up to $o(1)$. More precisely in a fixed log disk of radius $80$ about the comparison centers, with $z=\log X$, $v=\log Y$, we have $z-z_c=v-v_c+o(1)$ on the restricted component and missed projections of length $o(1)$ in the half-radius disk. Previous turns cost $O(\log|Y|)$ there. We may therefore specify angles on consecutive half-turns while keeping both lifts fixed.

Call an angular interval strict for the plus sign if
$$
                     \Re(LT)>2|\Re T|+\epsilon |T|                          \tag{2}
$$
for some fixed $\epsilon>0$, and reverse $L$ for the minus sign. The sign can be chosen when selecting a point. In a strict plus interval at zeros with $X/Y\to c$, the [two exponential estimates, Section 2](simple-pole-at-zero.md) give
$$
        e^{D_0(X-cY-\delta_0)}=1+o(1).
$$
Indeed both residue moduli in the comparison tend in ratio of pole to saddle radius to $|w|>1$. The true two leading terms are $e^{\alpha X+\beta Y}$ and $-e^{D_0\delta_0+\gamma X+\sigma Y}(1+o(1))$, and both exponents have the required margin over the background. Thus at a selected sufficiently large zero,
$$
             X=P(Y)+C+o(1),\qquad D_0 C\in 2\pi i\mathbb Z .                 \tag{3}
$$
The period $C$ may depend on the selection and is only known at this stage to be $o(|Y|)$.

Fix one such point and its period. In a smaller strict sector around it, from half the selected radius to infinity, there is a simple holomorphic zero
$$
                      X=P(Y)+b(Y),\qquad b(Y)=C+o(1)                       \tag{4}
$$
as $|Y|\to\infty$. It contains the selected point and is common to the fields. To check uniformity despite the possibly large $C$, put $X=P(Y)+C+u'$ for bounded $u'$. Divide the plus field by $e^{E(Y)+\gamma C}$. The normalized result is $e^{\alpha u'}-e^{\gamma u'}+o(1)$ uniformly on a fixed small disk, as the initial selection goes out. In fact $e^{D_0 C}=1$, $C=o(|Y|)$ uniformly in the stated range, and both the strictly smaller background and the relative slit error in the two exponential estimates remain negligible. The cost of the selected access in the log is $O(\log|Y_{\rm selected}|)$. Rouché's theorem on a small circle and the nonzero derivative $D_0$ give the assertion. The other zero identities hold by continuation from the local regular graph on the normalized curve. For each individual selection we henceforth hold $C$ and all lifts fixed.

## 2. Two terms beyond the limiting period

We prove a comparison valid on any closed smaller strict sector for a fixed determination, with bounded $b$ and $X=P(Y)+b$. Define
$$
 r(b,Y)=e^{-\gamma b-E(Y)}
                 \big(e^{\alpha X+\beta Y}-U_+(X,Y)\big) .
$$
We claim
$$
 r(b,Y)=1-\frac{\gamma b}{c}\Delta'
       +\left(\frac{\gamma^2 b^2}{2c^2 D_0}
                   +\frac{\alpha\gamma b}{c^2 D_0^2}\right)\Delta''
                        +O(|Y|^{-m-3}\log |Y|) .                          \tag{5}
$$
Here primes denote derivatives in $Y$. In the strict minus sector use the same formula after changing $\alpha,\gamma,D_0$ to their negatives. These statements use the actual continued fields on the respective determinations.

First $r(0,Y)=1+O(e^{-d|Y|})$ for some $d>0$ since the difference from a matching diagonal determination has two small traces and satisfies (6) of the simple pole proof. For each fixed $l\ge1$,
$$
             \partial_b^l r(b,Y)=O_l(|Y|^{-l-1}\log |Y|).                  \tag{6}
$$
Indeed use the inverse Laplace representation (3) and its vertical counterpart in [Section 1 of the fixed pair proof](fixed-lifts-with-shared-poles.md), or the contours of Section 2 of the simple pole proof. The plane was subtracted, the background is exponentially small after normalization, and the vertical residue after normalization is independent of $b$. Near its pole $v=\sigma$, differentiating the remaining integrand in $b$ gives a factor $(-\lambda/v-\gamma)^l$ vanishing to order $l$. On the radial slit $v=t\sigma$ the remainder after the pole is bounded by $C(1+|\log(1-t)|)$ near one. The log of the normalized exponential is at most $C-c_* |Y|(1-t)$ there by the strict endpoint derivative. The integral gives (6). One may fix the small terminal part of the slit for $b$ in a larger disk. All other parts have a strict gap and are holomorphic contributions with exponentially small derivatives on smaller disks by Cauchy. In particular the circular radius can be frozen at $b=0$ when taking derivatives. The slit is separated from the saddle pole radius since $|w|>1$.

Here is a direct verification that these bounds determine (5). The mixed equation $U_{XY}=-\lambda U$ gives
$$
  r_{bY}+\gamma r_Y+
       (cD_0+(\alpha-2\gamma)\Delta')r_b
        -(c+\Delta')r_{bb}+\gamma D_0\Delta' r=0.                         \tag{7}
$$
Insert the displayed polynomial on the right of (5). At the order of $\Delta'$ its linear coefficient gives $-\gamma D_0\Delta'$. At the order of $\Delta''$, the terms from $r_{bY}+\gamma r_Y$ are $-(\gamma+\gamma^2 b)\Delta''/c$, canceled by $c(D_0\partial_b-\partial_b^2)$ on the quadratic correction. Products of two first derivatives and third derivatives of $\Delta$ are $O(|Y|^{-m-3})$ since $m\ge1$. Thus the residual is of this last order, also after fixed $b$ derivatives.

Let $e$ be the difference between $r$ and that polynomial. The constant coefficient $e(0,Y)$ is exponentially small and the derivative of order $m+2$ in $b$ already has the required bound by (6). Initially all derivatives of orders $1,\ldots,m+1$ at $b=0$ are $O(|Y|^{-2}\log |Y|)$ by (6). If these bounds hold with power $p$ in place of two, Cauchy on disks of radius proportional to $|Y|$ in a slightly larger sector improves the $Y$ derivatives by one power. Differentiate the equation for $e$ in $b$ at zero, beginning with $m$ derivatives and descending to zero. Solve at each step for the coefficient of the first $b$ derivative in that differentiated equation, using $cD_0+(\alpha-2\gamma)\Delta'$ bounded away from zero and the already improved next derivative. This gives power $\min(p+1,m+3)$ for all the indicated orders. A finite iteration and Taylor's formula with the uniform derivative of order $m+2$ prove (5).

At a zero with $b\to C$ the equation is $e^{D_0 b}=r$. Taking the log near one, using $2m+2\ge m+3$ and replacing $b$ in the corrections by $C$, gives
$$
 b=C-\frac{\gamma C}{cD_0}\Delta'
        +\left(\frac{\gamma^2 C^2}{2c^2 D_0^2}
                    +\frac{\alpha\gamma C}{c^2D_0^3}\right)\Delta''
                              +o(|Y|^{-m-2}).                              \tag{8}
$$
For the minus sign only the last coefficient changes sign. Consequently **a branch having the same expansion in powers of $1/Y$ through degree $m+2$ in strict sectors of both signs must have $C=0$**, since $\Delta''$ has nonzero leading coefficient $m(m+1)d_m$. We next justify the required common expansion.

## 3. Continuing one branch between the two signs

We use the following elementary observation. Suppose $b(Y)$ is bounded and holomorphic on a terminal sector of opening less than $\pi$ connecting two open intervals of rays. If it has expansions through the same finite degree in powers of $1/Y$ on the two intervals, the coefficients agree. Indeed, suppose the lower coefficients already agree, subtract them and multiply by $Y^l$ to test the next one. On boundary rays chosen inside the two intervals the result is bounded. It has at most polynomial growth between them, so is bounded there by the maximum principle after multiplication by $e^{-\epsilon e^{-i\theta}Y}$ with $\theta$ the middle direction and then $\epsilon\downarrow0$. Rescale $Y=R z$ and use normal families on the interior sector. Every subsequential limit on it is constant by its value on the first open interval and the identity theorem, hence has that value on the second. This proves the observation by induction.

We also use the following last step. When $C=0$, the simple root in (4) is exponentially small in every smaller strict sector in which it is obtained. Indeed at $b=0$ the field on our determinations is a difference from a matching diagonal field, bounded by $\exp(2|\Re T|+O(\sqrt{|T|}))$ by (6) of the simple pole proof. Its normalized value is exponentially small by (2) or its reverse, and the normalized derivative at the root tends to $\pm D_0$. The same conclusion follows by a uniform lower bound proportional to the distance from the simple root on a small disk. If $b$ extends boundedly to a sector containing a closed angular half-plane with a strict interval at one of its edge rays, this decay implies $b=0$. In fact restrict to a slightly translated half-plane in that sector. A nonzero bounded holomorphic function extending through the finite boundary line has integrable negative log after scaling to modulus at most one, against harmonic measure on the line, by Jensen's formula and Fatou. Exponential decay on a tail is incompatible with the weight comparable to $(1+|Y|^2)^{-1}$.

**Case 1. $L$ is nonreal.** In a right half-plane of $T$, angular intervals just inside the two imaginary rays are strict for opposite signs. This also holds in the next half-plane with $T$ replaced by $-T$ and $L$ by $-L$. To connect the two intervals use
$$
                         W=U_+-\overline{U_-}
$$
on the real plane, then continue. It vanishes on the proposed curve. It is nonzero as a solution, since otherwise the scattered part of $U_+$ is simultaneously outgoing and incoming, hence zero by Rellich uniqueness, impossible for the Dirichlet data.

We check that $W$ has two small traces on the specified pair. The horizontal incident terms cancel. For the vertical trace use the proof of the [small trace proposition](equal-pole-small-traces.md) on a matching diagonal determination, with a small horizontal trace on the **lifted exterior** in place of an entire one. Here are the details justifying this use.

* On each fixed bounded angle interval the initial exponential estimate for the vertical trace follows already for the individual direct reflected fields from [the centered continuation bound (3)](../scratchpad2/rational-centered-continuation.md). The horizontal trace of the difference at any fixed large vertical anchor remains small on the exterior by bounded transport after cancellation. The diagonal identity holds on the matching lifted access.
* The [equal-order Laplace calculation](../scratchpad2/equal-track-laplace-test.md) explicitly allows lifted exterior domains. In (5)–(6) of the small trace proof the second integral for $Q$ is now rotated only **after** a fixed large cutoff. From the starting ray follow a connecting circular arc there, then the rotated tail, taking the cutoff so $Z_0+w+ct$ stays on the horizontal exterior on the arc and tail for all bounded shifts used. Along the initial segment it is in the starting exterior by the choice of $Z_0=cY_0+\delta_0$. The fixed prefix is bounded for small transform parameter. The tail has exactly the same $\exp(C/|\zeta|)$ bound by the square root estimate on the horizontal trace over bounded lifted angles. The coefficient identity (4) and the reversal in (8) there use no other values of the horizontal trace.
* The inversion therefore gives a small vertical trace at the chosen horizontal anchor. Compact transport to the base and the small changes of determination proved in the original proposition give the assertion on the required access. The calculation is valid on any fixed bounded interval of lifted angles by rotating coordinates oppositely and using matching accesses.

Fix the same initial accesses for the two traces of $W$. Put $z=\log X,\ v=\log Y,\ L_0=\log\lambda+i\pi$, and
$$
                H=(z+v+L_0)/2,\qquad x=(v-z+L_0)/2 .
$$
For $\Im H$ near $\pi n$ use $T_n=(-1)^n e^H$, $s_n=(-1)^n e^x$, so $s_n X=-\lambda Y/s_n=T_n$. At the original ratio $X/Y=c$ these are $\kappa Y,\kappa/c$ for one choice of $\kappa$. For the small traces the amplitude in the angular formula is
$$
          D_n(x)=W_0+\mathcal F(x-i\pi n)+\mathcal G(x+i\pi n),             \tag{9}
$$
where the two entire functions of a log argument use precisely the definitions in (6) of the [opposite-direction proof](opposite-waves-for-rational-exteriors.md), based at the original anchor. Both $D_n$ and $D_{n+1}$ cannot vanish identically. Section 3 of that proof shows that this would make both transforms periodic by subtraction and would give $W=0$ by contour inversion. It uses only small traces on lifted exteriors.

By the fixed-disk comparison in Section 1 we can choose two consecutive half-turns and within each one an angle in a strict plus interval a fixed small distance inside the corresponding right half-plane of $T_n$. The lifts and accesses in (9) are common to both choices. In detail $H-H_c=v-v_c+o(1)$ and $x=x_c+o(1)$ on the comparison component. The two possible limiting square roots correspond to the two signs of $\kappa$ and have uniform strict margins on suitably chosen intervals. The projected estimate supplies points in either interval. Take a sufficiently far center and the index of the two for which $D_n$ is not identically zero. Use its corresponding choice of $\kappa$ and make the selection (3)–(4) there. Until the end of this case hold the determinations, the index and $C$ fixed.

We explain how $W$ continues (4) to a minus interval. On the closed angular subsector of $\Re T>0$ joining the two intervals we use the original anchor in (14) of the [trace proof](rational-exteriors-and-algebraic-arcs.md). We record the contour detail for a tilted ray. In the horizontal integral use the polar coordinate $s_n\rho e^{i\theta}$ with
$$
  R=\Re T_n,\qquad A=\Re(T_n e^{i\theta}),\quad B=\Re(T_n e^{-i\theta}),
            \qquad \rho=\max(1,B/(1.5R)).
$$
The two real exponents before and after including the terminal factor are $A\rho+B/\rho$ and $B/\rho$. The latter is at most $1.5 R$. Off the saddle arc the former has a strict gap from $2R$. Indeed when $\rho=1$ it is $2R\cos\theta$. Otherwise use $A\le2R\cos\theta-B$ and $B\ge1.5R$. The contour is uniformly bounded and agrees with the original circle on a fixed short arc about zero. The terminal ray interpolates between the two exponents, and compact prefixes have bounded corrections. On the short arc $\Re(T_n e^{\pm i\theta})$ is bounded below by a positive multiple of $|T_n|$, so the integral extends to infinity with an exponential gap. For the vertical integral exchange $A,B$ and invert the radial factor. This proves the saddle formula with amplitude (9) throughout this subsector. Use $S=T_n$ and log variable $x$ in (9).

Let $x_*$ be the limiting log ratio as $Y$ tends to infinity on (4). For all bounded $b$ in $X=P(Y)+b$ on the same lifts,
$$
          x-x_*=-\frac{\delta_0+b}{2cY}+O(Y^{-2}),\qquad S=T+O(1).          \tag{10}
$$
Let $k_0$ be the finite order of $D_n$ at $x_*$. Normalize $W$ by multiplying by $\sqrt{4\pi S}e^{-2S}$. If $k_0=2l$, multiplication by $S^l$ gives a nonzero constant limit locally uniformly in $b$, impossible on (4). If $k_0=2l+1$, multiplication by $S^{l+1}$ gives a nonconstant affine function of $b$ in the limit. Indeed in the Taylor expansion of $D_n(x+i\theta)$ a power $\theta^{2j}$ has normalized leading moment $(2j-1)!!/(2S)^j$ and odd powers integrate to zero. For order $2l+1$ the term with one factor $x-x_*$ and $2l$ factors $i\theta$ has nonzero slope by (10). The term of degree $2l+2$ gives only a constant at this scale. Higher terms and corrections to the Gaussian give $o(1)$ by the uniform real Gaussian bound on closed subsectors. The same calculation for $2l$ uses just the leading even moment. This is also the simple central root calculation in [Section 2 of the angular comparison](different-poles-of-the-two-angular-integrals.md).

The affine function has root $C$ by (4). Rouché on a fixed small circle about $C$ therefore supplies a unique holomorphic root of $W$ there throughout the intervening sector at large radius, tending to $C$. It coincides with (4) on the initial interval and carries all the continued zero identities. Thus (8) holds at one end and its minus version at the other. The bounded continuation observation gives $C=0$.

Near each imaginary ray of $T$ the respective strict inequality persists **across** the ray since $L$ is nonreal. The simple root construction now extends the same branch through both rays, by uniqueness within the small circle and the common limit zero. These extensions are exponentially small in the corresponding strict sectors. The bounded half-plane argument at the start of this section gives $b=0$.

**Case 2. $L$ is real.** Since $|w|>1$, $w$ is real. Choose $\kappa$ so $w>1$, hence $L>2$. Now there is a strict plus sector about the positive real $T$ ray and a strict minus sector about the negative ray. Select (3) in the former. To pass through the imaginary axis we prove, on any fixed bounded range of lifted angles and bounded $b$ disks,
$$
 \begin{aligned}
  e^{-E(Y)}U_+(P(Y)+b,Y)&=e^{\alpha b}-e^{\gamma b}+o(1)
                                                  &&(\Re T\ge-1),\\
  e^{ E(Y)}U_-(P(Y)+b,Y)&=e^{-\alpha b}-e^{-\gamma b}+o(1)
                                                  &&(\Re T\le 1).          \tag{11}
 \end{aligned}
$$
Inside closed strict subsectors this was already proved. We justify uniformity near the imaginary rays, where neither residue need grow.

For the plus sign use the two inversion integrals (3) of the [fixed pair proof](fixed-lifts-with-shared-poles.md), with fixed terminal anchors on the central rays of a small angular neighborhood of either imaginary ray of $T$. Put $x'=X-X_0$, $y'=Y-Y_0$. Use fixed circle radii $|\kappa/c|,|\kappa|$ in the horizontal and vertical integrals respectively. Both pole radii exceed these by the fixed factor $w$. Both singularities are swept, since their arguments relative to the central decay directions are at $\pm\pi/2$ and the tails are tilted slightly past these angles. The horizontal residue gives $e^{\alpha X+\beta Y}$, the vertical one gives $-e^{D_0\delta_0+\gamma X+\sigma Y}$. Here normalized residues include the translations. Their sum after normalization gives the stated limit, by (1).

On the horizontal circle take the variable $(\kappa/c)e^{i\theta}$ and on the vertical circle take $\kappa e^{i\theta}$. Both exponents are $2T\cos\theta$ plus functions bounded with their first angular derivatives for bounded $b$. The same circle estimate applies to the anchor term $J(x'y')$. After normalization by $e^{E(Y)}$, the modulus of the exponential is uniformly bounded for $\Re T\ge-1$ since $L>2$. The circle integrals are $o(1)$ in that normalization. In fact delete short intervals around $\sin\theta=0$ costing at most a constant times their total length. Off those intervals integrate by parts using $-2T\sin\theta$ as the phase derivative, splitting at each endpoint on the slit. There the two boundary values of the transform are regular since the pole radius is strictly larger. This costs $O(1/|T|)$ with the deleted intervals fixed, and we then let their lengths decrease to zero.

On each infinite tail the real exponent before normalization is $A r+B/r$ with $r\ge1$, $A\le-c_*|T|$ and $B\ge c_*|T|$ on a sufficiently small neighborhood of the imaginary ray. Indeed the two terms have opposite real parts of order $|T|$ there at the chosen tilt on the central ray. The normalized value at $r=1$ is bounded as on the circles. The derivative is at most $-c_* |T|$, so each tail costs $O(1/|T|)$. On the vertical slit put $v=\kappa r$ with $1\le r\le w$. The exponent is
$$
                   (r+1/r)T+O(1).
$$
The correction and its derivative are uniformly bounded. The remaining jump after removal of the pole is bounded by $C(1+|\log(w-r)|)$, which is integrable. Since $2\le r+1/r\le L$, the normalized exponential stays bounded for $\Re T\ge-1$. Delete small intervals at both endpoints and integrate by parts on the remainder, where $1-1/r^2$ is bounded away from zero and the jump has bounded derivative. Letting the endpoint lengths tend to zero proves $o(1)$. The proof for the minus sign reverses $T,\kappa,\alpha,\gamma,\sigma$ simultaneously. This proves (11).

On a fixed small circle about $C$, each limiting difference in (11) is nonzero and has precisely one simple zero inside. The two holomorphic branches therefore extend across the entire right and left parts indicated, for all sufficiently large $|T|$. On the right the branch issued from (4) also makes $U_-$ vanish by continuation, so on the overlapping strip it is the unique root from the left. Continue on a bounded lifted interval, for example $-3\pi/4<\arg T<3\pi/4$, joining through both imaginary rays. This gives a bounded common branch tending to $C$. Choose a sector of opening less than $\pi$ from a plus interval to a minus interval across an imaginary ray. The initial observation of Section 3 applied to (8) proves $C=0$. The branch is exponentially small in smaller strict sectors. The indicated angular interval contains a closed angular half-plane whose boundary rays are both strict, by a small rotation. Hence the bounded half-plane argument gives $b=0$ also in this case.

We have proved $X=P(Y)$ on an open part of the continued curve. Both pole charts are simple, so $t=u$ there. Continuing that identity back to the physical arc gives $t=1/\bar t$, which puts the arc on the original rim. This contradicts the off-rim reduction and proves the theorem.

**What worked.** At a nonreal phase, the field with canceled incident term gives a root continuing from one growing sign to the other. At a real phase, direct oscillatory estimates give an overlap across the line where growth disappears. The term linear in $C$ multiplying $\Delta''$ in (8) then removes the period in both cases.

**Where this stops.** The proof assumes the residue at zero is strictly smaller in modulus than the leading coefficient at infinity. If $|w|\le1$ the two residues need not appear above the background. Neither that case nor a higher-order pole at zero is settled by this argument.

[Checks](check_periodic_shift.py) verify the differential equation residual, the sign-sensitive coefficient, the simple central root and the phase estimates.

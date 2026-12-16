# Two prescribed waves for rational exteriors with two simple poles

**Theorem.** Let the exterior of a bounded planar sound-soft obstacle $D$ be the image of the exterior of the unit disk under
$$
        f(z)=az+b+\frac{c_1}{z-p_1}+\frac{c_2}{z-p_2},
       \qquad ac_1c_2\ne0,\quad 0<|p_j|<1,\quad p_1\ne p_2.               \tag{1}
$$
Assume $f$ is injective and regular on the closed exterior in the sphere. Fix any $k>0$ and any two directions $d_1\ne\pm d_2$ in advance. For every bounded sound-soft competitor $D'$ with $C^2$ boundary and connected exterior,
$$
 u^\infty_D(\hat x,d_i)=u^\infty_{D'}(\hat x,d_i)
           \quad(\hat x\in S^1,\ i=1,2)
                     \quad\Longrightarrow\quad D=D'.                     \tag{2}
$$

There is no assumption on the number of components of $D'$ or on the continuation of its boundary. For instance (1) works whenever $\sum_j |c_j|/(1-|p_j|)^2<|a|$, by divided differences. The poles can be negatives of each other, and the two residues need not have any symmetry.

We prove a pointwise estimate for **any** number of distinct nonzero simple poles first. This step matters because the [separate estimates at the ordinary poles](every-ordinary-pole-requires-a-finite-coordinate.md) concern singular measures on the boundary of a disk. The sum of the masses of all the lifts need not be finite. Simply summing their Poisson integrals would give no useful pointwise bound. For two poles the resulting pointwise estimates imply equality in four integrated inequalities. The positions of the poles then rule out a competing arc.

## 1. A pointwise bound independent of the choice of lift

Allow $N\ge1$ terms $c_j/(z-p_j)$ in (1). We use the notation and results of [the paired cusp proof](paired-cusps-of-a-common-zero-curve.md). If (2) fails, the last-exit, contact and strictly interior arguments there give a reached regular analytic arc of common zeros off the original rim. In the independent coordinates $X=x_1+i x_2$, $Y=x_1-i x_2$ write
$$
 X=f(1/t),\qquad Y=\overline{f(\bar u)},\qquad
 r_j=\bar p_j,\quad s_j=1/p_j .
$$
The physical arc has $u=1/\bar t$. Use a disk covering the normalization of the irreducible complex curve through this arc for the two total fields and their physical conjugates. Write $\xi,\eta$ for the maps of the parameter disk to the two covering disks of the sphere punctured at $0,\infty,r_j,s_j$. The functions $t,u$ are their projections to this punctured sphere.

Use $h_j(z)=\log^+(1/|z-j|)$ at a finite puncture and $h_\infty(z)=\log^+|z|$, with cutoffs in disjoint cusp charts changing the heights by bounded amounts. Write
$$
 h_r=\sum_j h_{r_j},\qquad h_s=\sum_j h_{s_j},\qquad h_*=h_r+h_s .
$$
Here and below choose nonnegative cutoffs and leave sufficiently small end neighborhoods unchanged. Set
$$
 D_1=\log\frac1{1-|\xi|^2},\quad D_2=\log\frac1{1-|\eta|^2},
 \quad P=P_1(\xi)+P_2(\eta),\qquad
 E=1+P+\log(2+D_1+D_2)
$$
using the positive harmonic functions in Section 2 of the paired cusp proof.

**Claim.** On the parameter disk, uniformly over all lifts,
$$
 \begin{aligned}
 2h_0(t)&\le h_s(u)+CE,        &2h_\infty(u)&\le h_r(t)+CE,\\
 2h_\infty(t)&\le h_*(u)+CE,   &2h_0(u)&\le h_*(t)+CE .                      \tag{3}
 \end{aligned}
$$
The second line is already known from (2) there. We prove the first inequality. The other follows by the same argument with the projections exchanged and punctures reflected by $z\mapsto1/\bar z$.

At any lift $a_0$ of the puncture $t=0$ let $h=H_{a_0}(\xi)$ be its harmonic height, so $h=h_0(t)+O(1)$ on the lifted chart, uniformly in $a_0$. Fix $A$ large enough that $h>A$ stays in this chart. On each component $\Omega$ of $h>A$ we need a harmonic function $B$ with
$$
                          E\le B\le C E .                                   \tag{4}
$$
The constant must be uniform in both the lift and the component. Each $\Omega$ is simply connected by the minimum principle applied inside Jordan curves. We can take $B$ to be $1+P$ plus the least harmonic majorant of the subharmonic function $\log(2+D_1+D_2)$ on $\Omega$. Subharmonicity follows by differentiating, as in Section 2 of the paired cusp proof.

Here are the uniform estimates for this choice. At an arbitrary $x\in\Omega$ take a conformal disk onto $\Omega$ centered at $x$. Denote circular means in this disk by brackets. For either projection $v=\xi,\eta$ with projected point $p=t,u$ and distance function $D_i$, (3) of the paired cusp proof gives
$$
           \langle D_i\rangle\le C(1+D_i(x))+ C\langle h_j(p)\rangle        \tag{5}
$$
at every radius, for any one puncture $j$. Indeed the function $\Psi_j$ of hyperbolic Laplacian one used there has upper bound $C(1+h_j)$ and lower bound $-C-C\log(1+\sum_l h_l)$ with the sum over all punctures. On the cover this lower bound is at least $-C(1+D_i)$ since the logarithm of a cusp height is bounded by distance from the fixed base plus a constant. Equivalently, all the harmonic heights at the base are uniformly bounded and the disk Harnack inequality applies. The mean of $D_i-\Psi_j(p)$ is its value at $x$, proving (5).

Use $j=r_1$ for the first projection and $j=0$ for the second. The first stays over the end $t=0$, so $h_*(t)$ is bounded. By the last inequality of (3) we have $h_0(u)\le C E$ throughout $\Omega$. Thus $m=\langle D_1+D_2\rangle$ satisfies
$$
                m\le C(1+D_1(x)+D_2(x)+P(x))+C\log(2+m).
$$
Absorb the logarithm and apply Jensen once more to obtain $\langle\log(2+D_1+D_2)\rangle\le CE(x)$. Passing to the increasing limit of the harmonic replacements on concentric disks proves existence and (4), since $x$ was arbitrary and the least majorant is intrinsic to $\Omega$.

By the weaker estimate $h_0(t)\le h_*(u)+h_0(u)+h_\infty(u)+CE$ from the paired cusp proof, each component $G$ of
$$
                             h>A+C_1B
$$
in $\Omega$ lies over one single lifted end $b$ of $u$, if $C_1$ is sufficiently large. Indeed the projected height of $u$ must then exceed a fixed cutoff and the lifted charts are disjoint. Taking $C_1$ larger to absorb the bounded chart errors, extend $h-A-C_1B$ on $G$ by zero to the whole parameter disk and call the extension $v_G$. Then $v_G$ is nonnegative subharmonic by extension at level zero, and
$$
                     v_G\le h,\qquad v_G\le H_b(\eta).
$$
At an interior boundary point of $\Omega$ the upper limit is zero as $h\to A$. The least harmonic majorant of $v_G$ on the original disk is therefore bounded by both harmonic functions. Its representing measure is dominated by both $\mu_{\xi,a_0}$ and $\mu_{\eta,b}$.

By [the ordinary pole theorem, (1)](every-ordinary-pole-requires-a-finite-coordinate.md), $\mu_{\xi,a_0}$ is dominated by half the sum of the $\eta$ measures at the lifts of the $s_j$. These measures for distinct $\eta$ lifts are supported on disjoint radial-limit sets up to null sets. Thus the majorant is zero unless $b$ lies over an $s_j$, and even then it is at most $\tfrac12 H_b(\eta)$. In particular on $G$,
$$
                  h\le A+C_1B+\tfrac12 h_s(u)+O(1).
$$
Off these components the same inequality follows directly from their definition. Apply (4) and allow for the bounded heights outside the deep part of the charts. This proves (3).

## 2. Two poles force equality in the means

Now let $N=2$. Use circular means in the original parameter disk with its origin on the real arc. As in [Section 2 of the degree two proof](rational-exterior-degree-two.md), the involution of the arc gives $u(\bar\zeta)=1/\overline{t(\zeta)}$ after rotation. With $M=\langle h_\infty(t)\rangle$ we have
$$
 \langle h_j(t)\rangle=M+O(1),\qquad \langle h_j(u)\rangle=M+O(1)
                \quad(j=0,\infty,r_1,r_2,s_1,s_2).
$$
Indeed the logarithms of the moduli of the differences from the omitted finite values are harmonic, and the involution compares the two sets of means. Since the projections are inner, $\langle D_1\rangle\to\infty$ by Fatou's lemma. By (5) on the original disk $M\to\infty$ and $\langle D_1+D_2\rangle=O(M)$. Consequently $\langle E\rangle=O(\log(2+M))=o(M)$.

Write $\|g\|_1=\langle|g|\rangle$. The first line of (3) now gives
$$
 \|2h_0(t)-h_s(u)\|_1+\|2h_\infty(u)-h_r(t)\|_1=o(M).                       \tag{6}
$$
In each difference the positive part has mean $o(M)$ and the signed mean is bounded. Where $h_\infty(t)>0$ we have $h_0(t)=0$ by the choice of cutoffs, so (6) makes the integral of $h_s(u)$ over this set $o(M)$ with normalized angular measure. Thus the second line of (3) gives an $o(M)$ bound for the mean of the positive part of $2h_\infty(t)-h_r(u)$. Apply the same argument on $h_0(u)>0$ with $h_r(t)$. Comparing the signed means again yields
$$
 \|2h_\infty(t)-h_r(u)\|_1+\|2h_0(u)-h_s(t)\|_1=o(M).                       \tag{7}
$$

Put
$$
 S(z)=(z-s_1)(z-s_2)=z^2-S_1z+S_0,\qquad
 R(z)=(z-r_1)(z-r_2)=z^2-R_1z+R_0,\qquad Q=S/R.
$$
The functions
$$
                    P_t=Q(u)/t^2,\qquad P_u=Q(t)/u^2                       \tag{8}
$$
are holomorphic without zeros on the parameter disk. Since $\log|Q(z)|=h_r(z)-h_s(z)+O(1)$, (6) and (7) give
$$
                     \|\log|P_t|\|_1+\|\log|P_u|\|_1=o(M).                 \tag{9}
$$

## 3. The algebraic consequence, including opposite poles

Use an indeterminate $z$ and put
$$
 V(z)=\frac{S(z)}{P_u R(z)},\quad
 L(z)=-S_1+P_t z^2 R_1,\quad
 K(z)=(1-P_t z^2)V(z)+S_0-P_t z^2R_0 .
$$
At $z=t$ we have $u^2=V(t)$ and $K(t)+L(t)u=0$ by (8). Hence $t$ is a root of the polynomial
$$
            (P_u R(z))^2\big(K(z)^2-L(z)^2V(z)\big).                      \tag{10}
$$
Its coefficients are polynomials in $P_t,P_u$ and fixed constants. Every coefficient $b$ thus has $\langle\log^+|b|\rangle=o(M)$ by (9). If there is a highest coefficient $b_m$ not identically zero, Jensen's formula after removing a possible zero at the origin gives $\langle\log^+|1/b_m|\rangle=o(M)$. The polynomial root bound at each point except the isolated zeros of $b_m$ gives
$$
                \langle\log^+|t|\rangle
           \le O(1)+\sum_{j\le m}\langle\log^+|b_j|\rangle
                      +\langle\log^+|1/b_m|\rangle=o(M).
$$
This contradicts the definition of $M$ up to a bounded cutoff error. A nonzero constant polynomial is likewise impossible.

Therefore (10) vanishes identically as a polynomial at every point of the parameter disk. At each such point $V$ has two simple zeros, since $S,R$ have disjoint roots. If $L$ were nonzero as a polynomial, $V=(K/L)^2$ would have only even orders. Thus $L=K=0$ identically in $z$. This forces $S_1=R_1=0$, the case of opposite poles. In this case the leading and constant coefficients in
$$
 (1-P_t z^2)(z^2+S_0)+P_u(S_0-P_t z^2 R_0)(z^2+R_0)=0
$$
give $P_u=-1/R_0$. The middle coefficient gives $(1-S_0/R_0)(1+P_t R_0)=0$. Since $|S_0|>1>|R_0|$, we also have $P_t=-1/R_0$.

In particular the reached arc satisfies the fixed polynomial relation
$$
                         u^2 R(t)+R_0 S(t)=0 .                             \tag{11}
$$
This is precisely where we use the [algebraic arc theorem](rational-exteriors-and-algebraic-arcs.md), in its form for a reached common zero arc. Indeed (11) makes $u$ algebraic over $\mathbb C(t)$. Both physical coordinates are rational functions of $t,u$, so they are algebraically dependent. Substituting $X=x_1+i x_2$, $Y=x_1-i x_2$ into a nonzero polynomial relation gives a nonzero polynomial in $x_1,x_2$ by the invertible linear substitution. One of its real and imaginary coefficient parts is nonzero and vanishes on the real arc. The reached-arc conclusion of that theorem forces the arc onto the original rim, a contradiction. This proves (2).

**What worked.** A uniform bound for the harmonic error on one lifted end converts the separate measure estimates to inequalities at every point. Two poles then give equality at the scale of the circular means. The exceptional case in polynomial elimination gives an actual algebraic relation with constant coefficients, so it too is excluded.

**Where this stops.** For $N>2$ the first comparison has mean $2M+O(1)$ on the left and $NM+O(1)$ on the right. This leaves room in the inequality and (6) no longer follows. A pole at zero, multiple poles, opposite incident directions and unrestricted smooth true obstacles require further arguments.

[Exact checks](check_rational_degree_three.py) cover the four balances, the elimination identity, the opposite-pole coefficients and the surplus for a third pole. The analytic estimates are proved above and in the linked arguments.

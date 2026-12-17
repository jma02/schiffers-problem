# Analyticity at a planar contact with one free coordinate

**Theorem.** Take a bounded nonempty planar sound-soft obstacle with $C^2$ boundary and connected exterior, at a fixed $k>0$. Use two distinct prescribed incident plane waves, possibly opposite. Suppose a joint complex zero curve of the four real and imaginary parts of the total fields arrives on one determination at $(0,b)$ in coordinates $z=x_1+ix_2,w=x_1-ix_2$. As in the [one-branch theorem](one-branch-at-a-smooth-wall.md), fix the determination by a path in the second coordinate from the physical lift to $b$. No simplicity condition at the arrival is imposed. The first coordinate is on a smooth ($C^\infty$) boundary patch, with horizontal tangent and fluid above. The second coordinate is free, in the open conjugate exterior. **The boundary is real analytic at zero.**

Equivalently, a smooth nonanalytic point cannot be reached in this manner. Reflection interchanges the coordinates. The theorem is local. In particular it assumes neither that a joint curve must arrive at such a point nor that both boundary coordinates can be treated as free.

The issue with the [second-order obstruction](the-formal-displacement-stops-at-second-order.md) was the absence of an actual family of curves. We will only continue the given functions along circular arcs. If a continuation first leaves a prescribed small neighborhood of its Taylor approximation, the equations at the exit point detect the very same nonzero quadratic coefficient. No existence of a family is assumed.

## 1. Equations and the consequence of formal division

Suppose the wall is not analytic at zero. We use the following results, in the indicated order.

* [One branch](one-branch-at-a-smooth-wall.md) and [the coefficient proof](two-more-coefficients-at-a-smooth-wall.md) give the arriving graph $w=b+t(z)$ with $t(z)\sim c_0 z^N$, $N\ge1$, $c_0\ne0$. They give the smooth expansions at the edge and the equations below. Here $h_i$ is the order of $V_i(z,0)$ at the physical point, $m_i$ the order of $V_i(0,w)$ at $b$, $e=Nm_i-h_i$, and $K_i=z^{-e} V_{i,z}(z,b+t(z))/V_{i,z}(z,\bar z)$ on the edge.
* [Exclusion of agreement](excluding-agreement-to-every-order.md) and [the first difference](first-difference-at-a-smooth-wall.md) show that for a real basis of four rows with distinct orders $h_i$, the normalized derivative ratios $K_i$ have common nonzero constant $k_0$, and $K_2-K_1$ has order $2s+1$, $s\ge1$.
* The [all-order proof](every-order-at-an-isolated-nonanalytic-contact.md) gives the linear identities (4) below. The [quadratic proof](the-formal-displacement-stops-at-second-order.md) rules out extending the resulting first variation to second order, with the opposite axis fixed.

Here is the system to which we apply these facts. Use the smooth chart $w=\psi(\xi)$ of the lower half-disk onto the conjugate fluid, $\psi(0)=0,\psi'(0)=1$. On the diameter $z_*(x)=\overline{\psi(x)}$. Write $D=\xi\,d/d\xi$. Use polynomials $z_0,T_0,A_i^0$ of arbitrarily high accuracy for the expansions of $z_*,t,V_i(\cdot,b)$, as in Section 1 of the coefficient proof. Here $V_i$ is a complexified row. Its reference field $V_i^r$ uses $A_i^0$ in place of the axis at $b$, keeping the other data fixed. It is holomorphic in the first variable on a full small disk and reaches $\psi(\xi)$ smoothly on the lower side. Put
$$
 \begin{aligned}
 Z&=z_0+\delta,\quad T=T_0(Z)+T_0'(Z)Z^{-e}\eta,\qquad
 Q_i=V_{i,z}^r(z_0,\psi),\\
 I_Z f&=\int_0^\xi f\,dZ,\quad J_{i,l}=I_Z^l B_i,\quad J_{i,0}=B_i,
 \qquad P_i(w)=\sum_{l\ge0}\frac{(-p(w-b))^l}{l!}J_{i,l},          \tag{1}\\
 B_i&=-V_i^r(Z,b+T)-\sum_{l\ge1}\frac{(-pT)^l}{l!}J_{i,l},\\
 M_i&=\frac{V_i^r(Z,\psi)+P_i(\psi)}{Q_i}=0
                            \qquad(1\le i\le4).                    \tag{2}
 \end{aligned}
$$
The exponent $e$ is the common integer of the coefficient proof, $p=k^2/4$. The $B_i$ here are axis corrections, not graphs. On the diameter take the actual solution $Z=z_*$, $T=t(z_*)$, $B_i=(V_i(\cdot,b)-A_i^0)(z_*)$. Use (1) first on that diameter and then along a continuation path. These equations are exact, with no truncation in $l$.

For the formal calculation use the full reference expansions. The zero-order terms of (2) vanish. Eliminate $B_i$ by iterating its equation and write the terms through degree two in $u=(\delta,\eta)$ as
$$
                 M_i=\delta+\mathcal L_i\eta+\mathcal Q_i(u)
                                   +\text{terms of degree at least three}.       \tag{3}
$$
Here $\mathcal Q_i$ is homogeneous quadratic, including the variation of $dZ$ in (1). Coefficients in a *linear* operator are written as powers of $\xi$ followed by bounded rational functions of $D$, meaning bounded at infinity. They are interpreted on high-order inputs using $(D+h)^{-1}f=\xi^{-h}\int_0^\xi v^h f(v)\,dv/v$ along the path. The coefficients of $\mathcal L_i$ have nonnegative degrees. The quadratic operations have a fixed lower bound on their degrees before counting the two inputs, and use products, scalar Laurent series, integrals and at most first derivatives of inputs. Indeed each unvaried integration gains one degree, and a varied integration replaces its measure by $d\delta$. Only finitely many such replacements occur at a fixed variation order.

By Sections 1–2 of the all-order proof, there are a scalar $\lambda\sim\ell\xi^s$, $\ell\ne0$, and linear operators $\mathcal A_i,\mathcal B_i$ such that
$$
 \mathcal J=D^{-1}-\lambda,\qquad
 \mathcal L_i-\mathcal L_1=\mathcal A_i\mathcal J,\qquad
 \mathcal J=\sum_{i=2}^4 \mathcal B_i(\mathcal L_i-\mathcal L_1).    \tag{4}
$$
Indeed the divided row $W$ there is a finite combination of row differences, and the multiplier taking $W$ to $\mathcal J$ is invertible by triangular recursion. The $\mathcal A_i$ have nonnegative degrees, and the $\mathcal B_i$ may start at a fixed negative degree from the row divisions. All have bounded rational coefficients at each degree. These are formal identities usable to **any finite order**. No convergence of their coefficients in $\xi$ is claimed.

Put
$$
 \mathcal N=\sum_{i=2}^4\mathcal B_i(M_i-M_1),\qquad
 \mathcal R_i=M_i-M_1-\mathcal A_i\mathcal N .                     \tag{5}
$$
Then $\mathcal N$ has linear term $\mathcal J\eta$, and $\mathcal R_i$ has no linear term. Denote their quadratic parts by $\mathcal N_2,\mathcal R_{i,2}$.

**Key coefficient.** Introduce a differentiation symbol $E$ by
$$
          DE=GE,\qquad G=(1-D\lambda)/\lambda.
$$
Then $\mathcal J E=0$ and $-\mathcal L_1 E=-\kappa E$ with $\kappa(0)=k_0$. The notation means to apply the operator to $E$ before removing the symbol. In these coordinates $\kappa$ is the pullback of the scalar of the all-order proof. At least one Laurent series
$$
             F_i=E^{-2}\mathcal R_{i,2}(-\kappa E,E)               \tag{6}
$$
is nonzero.

To prove this, on terms $E^2 f$ the action of $\mathcal J$ after removing $E^2$ is $(D+2G)^{-1}-\lambda$. Its leading action on every Laurent $f$ is multiplication by $-\ell\xi^s/2$, so it is invertible by triangular recursion over Laurent series. If all (6) vanished, take
$$
       u=\epsilon(-\kappa E,E)+\epsilon^2 E^2(\delta_2,\eta_2).
$$
First make $\mathcal N=0$ through degree two by solving for $\eta_2$ with this inverse. Then make $M_1=0$ through that degree by choosing $\delta_2$. The identities (5) give all four equations through degree two.

This is exactly an extension forbidden by the quadratic proof. In detail, change base coordinate to $z=z_0(\xi)$, where $w=\psi(\xi)=S(z)$ formally. The physical first coordinate becomes $Z=z-\epsilon\kappa E+O(\epsilon^2)$. Reexpress the remote graph in its first coordinate $Z$. Its first displacement is $T_0'(Z) Z^{-e} E(Z)$, and the second is $E(Z)^2$ times a Laurent series. The axis corrections $B_i$ start at first order and also have powers $E^j$ after this substitution. Indeed Taylor substitution and reversion through order two only differentiate their coefficients using the stated rule for $E$. In the first coordinate $Z$, integration against $dZ$ on power $j$ is precisely $I_j$ of the quadratic proof. This follows by differentiation and uniqueness, since on each positive power the differentiated operator is invertible. Thus (1) gives just the varying first-axis field used there. Changing the constant reference axis $w=b$ to $w=0$ uses the invertible exponential of $pb I_j$ on the inputs, by the binomial formula. There is no independent variation from the opposite coordinate. This proves (6) is nonzero for some $i$. Fix that $i$ and write $m=\operatorname{ord} F_i$, a fixed integer of either sign.

## 2. Continuing from each end of a semicircle

For small $r>0$ start at either $r$ or $-r$ on the diameter and follow the lower semicircle $|\xi|=r$ toward the other end. Choose a large fixed integer $L$. The polynomial approximations in (1) are taken much more accurate than $r^{3L}$, also after any fixed losses in the estimates below. We justify continuation as long as
$$
          |\delta|+|\eta|+\sup_{i,\,l\ge1}|J_{i,l}|\le r^L .         \tag{7}
$$
At the start the left side is $o(r^L)$. In estimates on the arc, constants may depend on the finite truncations but are independent of $r$ and the length traversed.

Regard $J=(J_{i,l})_{l\ge1}$ as a bounded sequence. With $J$ given, (2) expresses the $B_i$ algebraically. Use $M_1=M_2=0$ to solve locally for $\delta,\eta$. At zero increments the two rows of their Jacobian are $(1,K_i^0)$ up to errors of arbitrarily high order, by (9) of the coefficient proof. Here $K_i^0$ is the reference value of $K_i$ in the chart. Their determinant has order $2s+1$ with nonzero coefficient. The change of the matrix under (7) is $O(r^{L-c})$ for some fixed $c$, because $Q_i$ has order $h_i-1$, $Z$ stays comparable to $r$, and all series in the bounded sequence have factorial denominators. Thus the matrix stays invertible, and the implicit functions and their first derivatives cost at most fixed powers of $r^{-1}$. More precisely, writing $Z=\Phi(\xi,J)$, the partial derivative $\Phi_\xi$ with $J$ held fixed is $z_0'+O(r^{L-c})$, allowing $c$ to increase. This follows by differentiating (2) at fixed increments first. The zero-increment residual and its derivative are of arbitrarily high order, and the difference is $O(r^{L-c})$.

Let $\mathcal U$ be the sequence with entries $B_i,J_{i,1},J_{i,2},\ldots$ in each row. The unnormalized equation in (2) gives $B_i=O(r^L)$ under (7), since the linear coefficient of $\eta$ before normalization is $-Q_i K_i^0$ in the remote trace, and the change along the reference graph vanishes to high order. The primitive equations reduce to
$$
       J'=\mathcal U Z',\qquad Z'=\frac{\Phi_\xi}{1-\Phi_J\mathcal U}.
                                                                    \tag{8}
$$
The product in the denominator is $O(r^{L-c})$. This is a regular local ordinary differential equation in the bounded-sequence norm, holomorphic in the interior and smooth up to the diameter away from zero. Local solutions follow by the integral contraction on short intervals. If (7) persists at a finite endpoint, bounded derivatives give limits in the sequence norm and the implicit Jacobian is still invertible, so continuation is possible there. Along the arc,
$$
      |D\delta|+|D\eta|\le C r^{L-c},\qquad
                 \|J\|_\infty=O(r^{L+1}),                         \tag{9}
$$
where the second bound follows by integrating (8) over length at most $\pi r$. All power losses $c$ here are independent of $L$ once $L$ is large.

The continuations depend holomorphically on the interior point, including when $r$ varies. To see this without assuming analytic data on the diameter, write the right side of (8) as $J'=f(\xi,J)$. The initial data on the real segment satisfy this same differential equation by (1)–(2). In polar coordinates $\xi=r e^{i\theta}$ the angular equation is $J_\theta=i\xi f$. Differentiating in $r$ shows that $J_r-e^{i\theta}f$ solves the homogeneous linear variational equation with zero initial value. This is the Cauchy–Riemann equation. Smooth dependence used here follows by differentiating the short-interval contraction, continued over any compact subarc. The implicit variables are holomorphic too. Consequently $M_3,M_4$ vanish on the continuation. They vanish on the starting real interval, so reflection of the zero trace gives vanishing just inside, then the identity theorem applies along each continued arc. These arguments apply locally up to a first equality in (7), by continuity and the strict Jacobian bounds. In particular **all** the equations used in (5) hold on the whole traversed path.

## 3. Detecting the quadratic coefficient on an actual arc

We give details on errors since a disagreement smaller than every Taylor power at the starting point can grow along an arc. We use only estimates up to the first equality in (7). For an expression on the arc use the supremum of its value and its Euler derivative. Initial integrals along the starting real segment are always included.

For any fixed $h$ the inverse $(D+h)^{-1}$ is bounded in this arc norm up to its initial value. Indeed the integration kernel along the arc has modulus at most $\exp(\pi|\Im h|)$ in angular measure, and the Euler derivative is the input minus $h$ times the output. Initial values are computed on the real segment from zero. For finitely many rational operations they are as small in powers of $r$ as needed by taking the reference accuracy sufficiently high. All inputs involving increments there vanish to that accuracy apart from fixed shifts. The rational product and shift rules of the first-difference proof hold along this path as well, by differentiation with the same initial integrals. In particular no bound on a growing solution of a singular differential equation has been used to bound these regular integrals.

The following order conventions make precise how the finite identities (3)–(5) apply. Write $O_1$ for a bound including the Euler derivative. A loss denoted by $c$ may be increased a fixed finite number of times, independently of large $L$. On the arc one has, using finite truncations,
$$
 \begin{aligned}
       \delta+\mathcal L_1\eta &=O_1(r^{2L-c}),\\
       D^{-1}\eta-\lambda\eta &=O_1(r^{2L-c}),\\
       \mathcal R_{i,2}(u) &=O_1(r^{3L-c}).                        \tag{10}
 \end{aligned}
$$

Here and below the power estimates can be obtained with the following order of choices.

1. The lower bounds on coefficient degrees for the first two variations, for (4)–(5), and the loss in (9) are fixed. For a target degree $m$ in (6), only fixed initial segments of the quadratic operations can contribute, even if a first derivative of an input costs the loss of (9) or the pole order $s$ of $G$. Fix truncations of those quadratic operations far enough that their discarded terms are $o(r^{2L+m})$ under (7)–(9). For (10) itself one may retain more terms, as specified next.
2. Take $L$ large compared with these fixed losses and $|m|$. In computing (10), expand linear operators far enough to leave errors $O_1(r^{3L})$ after all outside shifts, for instance through $3L$ plus a fixed margin. Expand the quadratic operators there as far as needed for $O_1(r^{3L-c})$, then discard their higher degrees separately when evaluating (6). All operands in a product of operators have fixed lower degree bounds, so a fixed margin over the chosen cutoff suffices. Finally take the reference accuracy large enough for all these finitely many operations on the initial segment, including all poles of their rational coefficients. Only then shrink $r$.
3. To verify the estimates directly in (1)–(2), an integration against $dz_0$ costs $O(r)$ in the arc norm, and replacing the measure by $d\delta$ costs $O(r^{L-c})$, by (9). Both statements follow by integrating in angle and evaluating the integrand for the Euler derivative. On the starting segment use the high-order diameter data. Equivalently, for the whole path one may bound the input and Euler derivative on the segment with an extra factor $(|\xi|/r)^a$ for any fixed large $a$ allowed by the reference accuracy. This bounds the integral from zero as well. The operator multiplying $B_i$ in the sum over positive $l$ in (2) then has norm $O(r)$ or smaller. Its inverse after adding the identity is a convergent geometric expansion, and terms with many unvaried integrations give the required high powers. The Taylor remainders of order three in the increments cost $O_1(r^{3L-c})$. Indeed the scalar factors have bounded derivatives up to each fixed order except for fixed powers from $Z^{-e}$ and $1/Q_i$. The first three variations of the geometric inverse are products of bounded inverses and at most three variations of the integrated terms. Such variations use only $D\delta,D\eta$ besides the increments, since a varied measure is inside an integral. Further integrations introduce no new negative shifts. These bounds justify the third-order remainder independently of the degree to which the linear operators are expanded.
4. Taylor expanding the smooth scalar coefficients with the same accuracy now gives (3). Every unvaried primitive uses $\xi(D+1)^{-1}$ on its integrand in ordinary coordinate measure. Divisions by the fixed powers in (4)–(5) cost only the corresponding fixed shifts. Apply those finite combinations to the exact zero equations. Their linear parts agree through the chosen order by (4). This gives (10). Constants in estimates for finite rational operations may depend on $L$ but their power losses come only from the outside shifts, not from the number of these operations.

We next evaluate the quadratic expression without equating an actual function with the formal symbol. Use the truncated $\lambda$ in (10), nonzero off zero. Applying $D$ to the second line gives
$$
                D\eta=G\eta+O(r^{2L-c}),\qquad
                      G=(1-D\lambda)/\lambda .                   \tag{11}
$$
Division by $\lambda$ costs only $s$ powers. The following substitution rule holds for $j=1,2$, any fixed Laurent polynomial $a$, and fixed $h$,
$$
   (D+h)^{-1}(a\eta^j)
        = b\eta^j+O_1(r^{(j+1)L-c})+O_1(r^{jL+K}),\qquad
                  b=(D+jG+h)^{-1}a .                             \tag{12}
$$
Here $K$ is any prescribed fixed positive integer and the formal $b$ is truncated sufficiently far. Solve for $b$ successively since $jG$ has a pole of order $s$. Applying $D+h$ to $b\eta^j$ leaves $a\eta^j$ plus a truncation error of arbitrary fixed extra order and $j b\eta^{j-1}(D\eta-G\eta)$. Equation (11) bounds the latter. The initial difference at the starting end of the arc is negligible. The regular integral estimate above proves (12), including the derivative. In particular (12) holds through the requisite accuracy for each factor of a bounded rational operator by partial fractions. The lower degree bound of $b$ is at least that of $a$ plus $s$, independently of $K$.

Apply (12) to the first line of (10), keeping enough fixed degrees. It gives
$$
            \delta=-\kappa\eta+O_1(r^{2L-c})+O_1(r^{L+K}).
$$
For this calculation the discarded high degrees of $\mathcal L_1$ are bounded as in step 3, with $K$ increased by the fixed derivative loss. Now compute $\mathcal R_{i,2}(u)$ through the fixed degree required for (6). In each product use this formula and (11), and in each integration use (12). If the varied measure occurs, write its integrand in Euler measure as $fD\delta$ and use the derivative estimate before integration. The derivative of this integrand is never needed. Errors propagated through the retained quadratic expression are $O(r^{3L-c})$ plus $o(r^{2L+m})$ by taking the fixed precision $K$ large enough. There are only finitely many retained operations, with fixed losses before choosing $L$. The resulting coefficient is exactly (6), because (11)–(12) implement its differentiation and integration rules. Consequently, uniformly along the arc,
$$
     0=( [\xi^m]F_i )\,\xi^m\eta^2+o(r^{2L+m}).                    \tag{13}
$$
Here we used the last line of (10) with $L$ large enough that $3L-c>2L+m$.

As $[\xi^m]F_i\ne0$, (13) gives $\eta=o(r^L)$ on the entire traversed portion, and then $\delta=o(r^L)$ too. Together with (9) this precludes a first equality in (7) for small $r$. Both continuations therefore exist on the entire lower semicircle for every sufficiently small $r$. They give two holomorphic solutions on the lower half-disk, with (7) and (9) up to its two open radii. One has the correct data on the positive radius and the other on the negative radius.

## 4. The two continuations agree

We require exact equality, since (7) alone would allow two solutions differing by a flat function. Along any ray of the closed lower half-disk the $J_{i,l}$ are now the primitives from zero on that ray. Indeed they have zero limit and (8) holds with bounded $Z'$ there. Thus the original integral equations can be compared radially, without any initial mismatch.

Use $a_1,a_2$ for the differences of the two values of $\delta,\eta$, respectively. On a ray of length $R$ use the norm
$$
 \|f\|_d=\sup_{0<r<R} r^{-d}(|f|+|Df|),\qquad
                    N_d=\|a_1\|_d+\|a_2\|_d .
$$
Fix $M>3s$, then a sufficiently large fixed weight $d$, then $L$ sufficiently larger still in the preceding argument. All lower bounds on $L$ in Section 3 allow this. We have $N_d<\infty$ by (9). The linear expansions give, with fixed finite truncations,
$$
 \|a_1+\mathcal L_1 a_2\|_{d+M}
       +\|D^{-1}a_2-\lambda a_2\|_{d+M}\le C N_d.                 \tag{14}
$$
Indeed expand (3) through more than $M$ degrees plus the fixed losses of (4), and apply the combination defining $\mathcal N$. This time the constant terms cancel on subtraction. The linear tails gain the required powers. The nonlinear difference has one factor bounded by $N_d$ in weight $d$ and at least one small factor in weight $L-c$, by (7)–(9). Integration against $dZ$ and its difference has the same estimates on rays as in step 3, by integrating powers radially. This is also the Lipschitz estimate (5) of the first-difference proof, which uses only a ray for each evaluation. Choose $d$ high enough for the finitely many rational denominators and outside shifts, so all the inverse factors $(D+h)^{-1}$ involved are bounded in the relevant weights. In particular $\mathcal L_1$ in (14) is bounded in weight $d$. The constants are independent of small $R$.

Choose a ray $\xi=re^{i\theta}$, $-\pi\le\theta\le0$, with
$$
                  \Re(1/\lambda(\xi))\le C_0 .                   \tag{15}
$$
For $s\ge2$ the leading coefficient $\ell^{-1}e^{-is\theta}$ attains a strictly negative real part. For $s=1$ either this is still true or the two end rays have zero leading real part, in which case the remaining terms are bounded there. The leading term and, when needed, the constant term of $1/\lambda$ are fixed before choosing $d$. Take $d>C_0+1$.

Let $f=D^{-1}a_2$ and $g=f-\lambda a_2$. Then
$$
                       Df=\lambda^{-1} f-\lambda^{-1}g .
$$
From radius $u$ to radius $r\ge u$ on the chosen ray the homogeneous solution multiplier has modulus at most $(r/u)^{C_0}$ by (15). Since $f(u)=O(u^d)$ the initial term vanishes as $u\downarrow0$. By (14) and variation of constants,
$$
             |f(r)|\le C N_d r^{d+M-s},\qquad
             |a_2(r)|\le C N_d r^{d+M-2s}.
$$
Differentiating $g=f-\lambda a_2$ gives a possible further loss of $s$ powers in $Da_2$. This is why $M>3s$ was chosen. As $D\lambda=O(r^s)$, this yields
$$
      \|a_2\|_d\le C R^{M-3s} N_d,\qquad
      \|a_1\|_d\le C\|a_2\|_d+C R^M N_d .
$$
For small $R$ this forces $N_d=0$. The two first coordinates agree on the ray, hence everywhere by the identity theorem, or by reflection of the zero difference if the ray is a boundary radius.

There is now a single holomorphic $Z$ below the diameter with both required traces. It is continuous at zero by (7). Gluing to $\overline{\psi(\bar\xi)}$ above gives a holomorphic function across the diameter by Morera's theorem. Its derivative at zero is one. Its real trace parametrizes the actual wall, contradicting nonanalyticity. This proves the theorem.

**What worked.** A finite quadratic coefficient suffices to prevent the continuation from leaving the Taylor neighborhood. The comparison of the two resulting solutions needs only one ray, and uses high polynomial weights even in the borderline case. The [checks](check_contact_continuation.py) test the change of parameter, the two different actions of the primitive and the quadratic compatibility calculation. The estimates and continuation are proved above.

**Remaining geometric issue.** This rules out a specific way for a continued joint zero curve to end at a smooth nonanalytic wall. It gives no contradiction at an analytic wall, a contact where both coordinates are on walls, or a general boundary point with only $C^2$ regularity. It is not a uniqueness theorem for two arbitrary measurements.

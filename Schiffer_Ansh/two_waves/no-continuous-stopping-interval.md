# An accumulating pair cannot have an interval of continuous finite stopping times

Fix one bounded planar sound-soft obstacle $D$ with $C^2$ boundary and connected exterior, and one $k>0$. Suppose distinct pairs of directions converge, each pair consisting of two different directions whose full complex patterns are jointly matched by one admissible competitor different from $D$. The competitors may change. Allow coalescence and opposition in the limiting pair.

Take the changed component, subsequence and strip in Section 2 of the [finite-limit theorem](finitely-many-limiting-directions.md). In the free complex coordinate the strip is parametrized by $w=w(s,t)$, smoothly and with nonsingular real derivative. The paths are labeled by $s$ and followed from the rim up to $t=\tau(s)$ while $z=Z(w)$ is regular with nonzero derivative and remains in the accessible limiting fluid. The function $\tau$ is lower semicontinuous, and may be infinite.

**Theorem.** There is no nonempty open interval on which $\tau$ is finite and continuous.

Equivalently a strip with such an interval excludes the proposed accumulation. In particular even a continuous graph of stops with no bound on its slope suffices. The [earlier separation test](separation-of-terminal-paths.md) under regularity hypotheses still allowed two quadratic forms proportional to a common square.

## 1. Two real boundary values

Suppose there is such an interval. Use a smaller interval and an adjacent open region on the reached side of its graph. The single-valued holomorphic histories $P(w)(x,y)$ there use a common anchor $z_0$ on the rim. See [the strip continuation in Section 1](separation-of-terminal-paths.md). Use the four real limiting rows, with the angular derivative for the second pair of rows in case of coalescence. For $p=k^2/4$ put
$$
\begin{aligned}
 J(X,Y)&=\sum_{n\ge0}(-pXY)^n/(n!)^2,\\
 P'(w)(x,y)&=\mu J(x-Z(w),y-w),\\
 \mu&=A'(w)-P_y(z_0,w),\\
 b&=A''(w)-P_{yy}(z_0,w),\qquad
 h=A'''(w)-P_{yyy}(z_0,w).
\end{aligned}                                                       \tag{1}
$$
The trial derivatives do not differentiate the history parameter. The functions $A$ are anchored characteristic edges, holomorphic through the small free-coordinate patch. The function $Z$ is bounded by the diameter bound on the changed region after choosing a fixed origin.

The histories extend continuously to the graph, and their $w$ derivatives are bounded in the open patch, in a fixed trial bidisk norm. Indeed along the paths of uniformly bounded length the linear equation (1) has bounded coefficients since $Z$ is bounded, using interior Cauchy estimates. Thus the histories converge uniformly along the final vertical pieces, and continuity of $\tau$ gives continuity of the boundary values. Alternatively join two nearby marks by going down to just below the lowest intervening height and back up, using a horizontal segment in strip coordinates. This connector has length tending to zero by continuity. In particular $\mu,b,h$ have continuous boundary values. No boundary continuity of $Z$ is needed.

One entry $\mu_j$ is nonzero on a subinterval. Otherwise extend all $\mu_j$ by zero to the other side. We recall the boundary uniqueness argument for this possibly irregular graph. A holomorphic function continuous and zero on the graph extends holomorphically by zero locally. Indeed on the reached side apply the interior energy estimate separately to the two harmonic parts with compact local cutoffs times their signed truncations at height $\epsilon$, vanishing where the part has modulus at most $\epsilon$. The tests are supported away from the graph. Absorption gives locally finite squared gradient integral uniformly as $\epsilon$ decreases. The truncated zero extensions converge locally in $H^1$, with the gradient extended by zero. Thus the Cauchy–Riemann equations hold distributionally on the whole patch and the extension is holomorphic. It vanishes identically. If every $\mu_j$ vanished identically, (1) would give constant histories and constant differences $A(w)-P(z_0,w)$ on the patch. This contradicts the nonconstant cosine fiber in [Section 2 of the common null vector proof](terminal-null-vector.md), or follows by backward uniqueness in (1) to the starting rim.

Shrink so $\mu_j$ is bounded away from zero. For another row $l$ define
$$
                  m=\mu_j,\qquad q=\mu_l/m,\qquad
                  g=(b_l-q b_j)/m,\qquad v=i g/m .                 \tag{2}
$$
These are holomorphic with continuous boundary values. In the open region differentiating (1) gives
$$
                 \mu'=b+p(z_0-Z)\mu,\qquad q'=g.                   \tag{3}
$$
The same relations hold for the frozen motion at a stop, with $Z$ replaced by its fixed terminal value.

**Both $q$ and $v$ are real on the whole boundary interval.** Indeed almost every label is a good finite stop there by the strip construction, including the area estimate and avoidance of the critical projections in the finite-limit proof. By the [common harmonic arc theorem](common-harmonic-arc-at-limiting-pairs.md), for almost all these stops the four frozen real parts vanish on a common arc. Since $m\ne0$, that arc has tangent parametrization $dw/dt=i/m$ using the frozen $\mu_j$. The derivative of the $l$-th frozen real part along it is $\Re(iq)$, so $q$ is real all along the arc. Its derivative there is $v$ by (3), hence real too. At the mark the frozen quantities in (2) are exactly the boundary quantities in (2). Continuity gives the assertion everywhere.

For at least one choice $l$ the boundary values of $g$ are nonzero on a further subinterval. If every $g$ were zero along the boundary, the same boundary uniqueness argument gives $q'=0$ throughout, so every $q$ is a real constant. This would give a nontrivial constant real row $\ell$ with $\ell\mu=0$ throughout the open patch. The holomorphic identity continues on the arriving strip all the way to the starting rim. By (1) and the zero initial history we would have $\ell P=0$ there, so the corresponding real total field would vanish on an open physical set. This contradicts independence of the four fields, including for opposite and coalescing directions, proved in [Section 2 of the dependent derivative proof](dependent-derivatives-at-limiting-pairs.md). Fix $l$ and shrink so $g$ stays away from zero.

## 2. Straightening a boundary assumed only continuous

Let $f(s,t)=\Im q(w(s,t))$. Its value on the graph is zero, and its two first derivatives on the reached side have continuous limits with nonzero gradient on the graph, by $q'=g$. We claim there is a subinterval where the limiting $f_t$ is nonzero.

If not, the limiting $f_s$ is bounded away from zero and has constant sign on a smaller interval. By shrinking, this holds in an entire rectangle below the graph, meaning the part of a small coordinate rectangle with $t<\tau(s)$. There cannot be two labels with the same height $t$ and a strictly higher graph between them, as $f$ on the intervening horizontal segment would be strictly monotone and zero at both ends. Consequently $\tau$ is monotone on some nonempty subinterval. In detail, an interior height strictly greater than both endpoint heights on any closed subinterval would give the excluded segment by an intermediate level. Choosing a point of minimum on a closed interval, the function must then be nonincreasing to its left and nondecreasing to its right.

On a monotone subinterval, take two labels $s_1<s_2$ and integrate first horizontally at the lower height and then vertically to the higher endpoint, using limits from just below the lower height. With $|f_s|\ge c>0$ this gives
$$
       c |s_2-s_1|\le
       \omega(|\tau(s_2)-\tau(s_1)|)\,|\tau(s_2)-\tau(s_1)|,
$$
where $\omega(a)\to0$ as $a\downarrow0$ by uniform continuity of the derivative up to the graph and $f_t=0$ on it. Summing over fine partitions of a compact monotone interval gives zero on the right in the limit, a contradiction.

Choose now an interval with $|f_t|\ge c>0$ throughout the reached patch. Then $\tau$ is locally Lipschitz. For any two nearby labels take the minimum height between them and some label at that minimum. Integrate horizontally from it to each endpoint at the minimum height by limits from below, then vertically up to the endpoint. The height increments are bounded by $\sup|f_s|/c$ times the respective horizontal distances. This proves the assertion even if the graph is not monotone. In fact $\tau$ is $C^1$: the same paths have length bounded by a constant times the label difference, and linearization of $f$ along them gives $\tau'=-f_s/f_t$ with the continuous boundary derivatives.

Thus $q$ is a holomorphic coordinate on a one-sided patch taking the boundary onto a real interval. For detail, after flattening this $C^1$ graph in real coordinates, extend the $C^1$ function $q$ to the other side by $2q(s,0)-q(s,-t)$ in flattened coordinates with fluid below. The derivative at the boundary is nonsingular, so the real inverse function theorem applies. Use the original holomorphic inverse on the reached half. Since $v$ is holomorphic and continuous up to that interval with real values, Schwarz reflection extends $v$ as a holomorphic function of $q$ through the interval.

## 3. Recovering the missing coordinate

The reflected derivative recovers $Z$. Indeed
$$
 \begin{aligned}
        b'&=h-\tfrac{p^2}{2}(z_0-Z)^2\mu,\\
       v\,\frac{dv}{dq}&=\frac{i}{m}\frac{dv}{dw}
        =-\frac{h_l-qh_j-3g b_j}{m^3}
                            +\frac{2p(z_0-Z)g}{m^2}.              \tag{4}
 \end{aligned}
$$
For the second line use $m'=b_j+p(z_0-Z)m$ and
$g'=(h_l-qh_j-2g b_j)/m-p(z_0-Z)g$. In particular (4) contains no derivative of $Z$ and its coefficient of $Z$ is nonzero. Rearrange it as
$$
             Z=z_0-\frac{m^2}{2pg}
              \left(v\frac{dv}{dq}
                       +\frac{h_l-qh_j-3g b_j}{m^3}\right).         \tag{5}
$$
Here $v(q)$ and its derivative are known holomorphic functions on a full disk. All other entries on the right are analytic functions of $q,w,P$ by (1) and (2). Consequently
$$
        \frac{dw}{dq}=\frac1g,\qquad
        \frac{dP}{dq}(x,y)=\frac{\mu}{g}\,J(x-Z,y-w)                \tag{6}
$$
is a regular analytic ordinary differential equation with $Z$ supplied by (5). At a point of the interval the unknowns have continuous limits. Solve from those values on a disk. Uniqueness on a radial segment in the reached half disk gives the original solution there, since the continuous limit and bounded right side give the integral equation up to the initial point. By the identity theorem this continues the original germs. The analytic Banach space assertion in (6) uses only multiplication by the displayed entire kernel and bounded interior derivative evaluation on a fixed closed trial bidisk. The derivative $dw/dq$ is nonzero, so $Z(w)$ itself continues through this boundary patch.

This is impossible. Choose a good finite stop there. The continued graph is nonconstant and is a finite local parametrization even if $Z'$ vanishes at the stop. The [angular trace contradiction, Section 3](finitely-many-limiting-directions.md) applies: the continued angular family is analytic through the parameter disk with a nonzero value at the center for at least one incidence, whereas infinitely many distinct matching angles give physical zero arcs lifting into that disk. This proves the theorem.

**What worked.** Freezing the first coordinate preserves the first derivative of the ratio $q$. Two real boundary values then give reflection of one function in the coordinate of the other. The coefficient of $Z$ in the next derivative recovers the missing graph.

**Where this stops.** The argument excludes continuous finite stopping intervals, with no modulus of continuity or differentiability assumed. A positive length set of finite stops for a lower semicontinuous function need not contain such an interval. A single exceptional pair also does not imply the sequence used here.

[Finite checks](check_continuous_stopping.py) verify the identities (3)–(6) and the vanishing partition bound on monotone examples.

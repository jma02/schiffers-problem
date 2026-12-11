# Accessible meromorphic sectors are impossible, including at nonanalytic contacts

Let $K$ be any admissible $C^2$ obstacle in dimension $n\ge2$, with one fixed traveling plane wave. Use the [physical continuation component and joint total fields](complex-infinity-all-dimensions.md). Suppose
\[
             X(t)=t^{-m}(h+O(t)),\qquad m\ge1,\qquad d\cdot h\ne0,
\]
is meromorphic at zero, and arises on a continued joint hypersurface. Assume that some punctured sector
\[
                 0<|t|<\epsilon,\quad \theta_1<\arg t<\theta_2
\]
is accessible. This means it avoids all source quadrics and the continued joint identity holds there on a lift. It is enough for a subarc of the continued meromorphic identity to reach this sector, since the sector can be narrowed to be simply connected.

**Theorem.** No such sector exists. In particular no analyticity at any contact point of the true obstacle is required. The argument also excludes one-path access to an end with the single-contact condition in §2.

## 1. Uniform separation at a power scale

By the general complex infinity theorem $h^2=0$. For $y\in\partial K$ let
\[
                     S_y(t)=X(t)^2-2X(t)\cdot y+y^2 .
\]
These functions belong to one finite-dimensional space of Laurent germs, spanned by $1$, the components of $X$ and $X^2$. By elimination of leading powers take a basis $f_j(t)=t^{n_j}(1+O(t))$ with distinct integer orders. In $S_y=\sum c_j(y) f_j$ the coefficients are continuous and their maximum absolute value is uniformly bounded below by a positive constant. Indeed $\partial K$ is compact and no $S_y$ can vanish identically by the sector hypothesis.

On any strictly smaller sector, for sufficiently small $|t|$,
\[
                    |S_y(t)|\ge c_0\max_j |c_j(y)t^{n_j}|           \tag{1}
\]
uniformly in $y$. Otherwise choose a violating sequence $t_l\to0,y_l$ with ratio tending to zero. Divide $S_{y_l}(t_l z)$ by the maximum in (1) and pass to convergent normalized coefficients. On a fixed disk about $z=1$ the resulting functions converge locally uniformly to a nonzero Laurent polynomial vanishing at 1. This contradicts Hurwitz since $t_l z$ lies in the original sector. Thus reciprocal distances have at worst polynomial growth. The differentiated expansions give $|S'_y/S_y|\le C/|t|$ there. On a fixed internal ray the continued logarithms grow at most logarithmically, with uniformly bounded initial values from a compact access.

Nullity gives $S_y(t)=O(|t|^{-2m+1})$. The integer and half-integer Hankel formulas used in §2 of the general theorem now give
\[
  \log^+(|W(X(t))|+|W^*(X(t))|)
               \le C\big( |t|^{-m+1/2}+1+|\log |t||\big).
\]
Indeed the inverse powers cost only polynomial factors by (1), and the remaining regular series grow at most exponentially in the modulus of the square root, with the possible logarithm just bounded. On a generic internal ray the larger reciprocal incident modulus has logarithm asymptotic to a positive constant times $|t|^{-m}$. This contradicts joint cancellation.

## 2. A single contact with nonzero first displacement

Suppose only that a continuous path tending to zero in the parameter lies on the lifted joint germ. Assume
\[
 t^m S_y(t)=c-2h\cdot y+t^p B(y)+O(t^{p+1}),\qquad p\ge1,            \tag{2}
\]
in $C^1$ on a real neighborhood of $K$, and the real affine fiber $2h\cdot y=c$ meets $K$ at exactly one point $y_0$, with $B(y_0)\ne0$. We show the path reaches an accessible sector.

By tangency in §5 of the general theorem, rotate real coordinates about $y_0$ and multiply (2) by a nonzero complex constant so the leading affine expression becomes $-2(y_1+i y_2)$, with the positive first axis outward. This is possible by orthogonality and equal length of the real and imaginary parts of $h$. Use $u$ for the remaining real coordinates. Locally $K$ is $y_1\le\psi(y_2,u)$, with zero first jet at the origin. Moreover $\psi(0,u)\le0$ since the limiting fiber misses the interior.

Write $t=\rho e^{i\theta}$ and $b(\theta)=\Re(e^{ip\theta}B(0))/2$ in the normalized coordinates. All possible zeros in $K$ approach the origin uniformly as $\rho\to0$ by uniqueness of contact. The two real equations determine $(y_1,y_2)$ uniquely near zero for each small $u$ by the implicit function theorem. On these solutions, uniformly as $(\rho,u)\to(0,0)$,
\[
  y_1-\psi(y_2,u)=-\psi(0,u)+\rho^p(b(\theta)+o(1)),\qquad
  \partial_\theta(y_1-\psi(y_2,u))=\rho^p(b'(\theta)+o(1)).
\]
Indeed $y_2=O(\rho^p)$, its angular derivative has the same bound, and the derivative of $\psi$ tends to zero. The angular errors in (2) follow from the convergent series.

Fix small $\eta>0$ so $b'$ is bounded away from zero whenever $|b|\le2\eta$. For small $\rho$, angles with $b\ge\eta$ avoid all of $K$, while $b\le-\eta$ gives an interior zero at $u=0$. Interior zeros are impossible on the physical continuation component. From an accessible angle in the transition range rotate at fixed $\rho$ toward increasing $b$ until reaching $b=\eta$. The signed displacement is strictly increasing for every possible nearby $u$, so no new contact can intervene. Points away from the contact neighborhood were already excluded uniformly. Thus the path reaches a fixed open sector with $b>\eta$, after a further small rotation if needed. Continue the identity in the meromorphic parameter there and apply §1.

## 3. Planar consequence

In dimension two no nonzero null vector is orthogonal to a real incident direction. Along a meromorphic path with null leading vector one characteristic $z=X_1+iX_2$ or $w=X_1-iX_2$ has a pole of order $m$, and the other has smaller pole order or is regular. If both have poles then $|t^m X^2|\to\infty$, excluded on a continued joint germ by the [even-dimensional theorem](even-null-infinity.md). Otherwise take $z$ to have the pole. The other coordinate must tend to the conjugate of a physical boundary point by the finite contact theorem, and cannot be constant at that point by accessibility. Write $w(t)=w(0)+a t^j+O(t^{j+1})$, $a\ne0$. Near zero, $z$ is always free. The other coordinate maps by a local power followed by translation, using a holomorphic change of parameter. The exterior of the conjugate wall is locally one-sided with a regular tangent. Each local inverse sector of this side contains a strictly interior angular subsector reaching zero. More explicitly, in the changed parameter the inverse images of the boundary are regular polar graphs of the bounding angles as functions of radius, since a regular wall arc has strictly increasing distance from its base point on each outgoing half. An access in any one of the intervening exterior sectors thus reaches a whole smaller sector, also in the original parameter. Apply §1. This excludes one-path access to any meromorphic joint end in the plane.

The argument leaves general higher-dimensional one-path access through several contacts or higher-order degeneracies unresolved. It does not imply that an arbitrary proposed rival supplies a meromorphic end.

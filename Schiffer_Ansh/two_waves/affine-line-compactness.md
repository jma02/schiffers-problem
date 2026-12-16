# Finiteness on a complex line of far fields for smooth planar families

Fix $k>0$ and one plane wave with direction $d$. Let $\mathcal K$ be a compact family of bounded nonempty planar sound-soft obstacles with smooth boundaries and connected exteriors. Use $C^\infty$ convergence of boundary embeddings, with admissible limits. Disconnected material is allowed.

**Theorem.** For any two complex functions $f,w$ on the observation circle,
$$
 \#\{D\in\mathcal K:\ u_D^\infty(\cdot,d)= f+c w
                         \text{ for some }c\in\mathbb C\}<\infty.       \tag{1}
$$
In particular an infinite sequence of distinct obstacles converging smoothly to an admissible limit cannot have collinear patterns, even if every pattern is different. For two directions fixed before measurement, the same finiteness holds if just **one** of the two columns is confined to such a line. It also applies to an affine line of ordered pairs of patterns. For example, a compact smooth family split into groups by fixed measurements of the first column has finite groups if the possible unmeasured part of that column in each group is a multiple of one given function.

The [finite list for a single pattern](../scratchpad/finitely-many.md) addresses a point. The [countability theorem](one-wave-in-any-finite-dimensional-space.md) allows a space of any finite dimension without compactness. Here we exclude accumulation on a line. No analytic boundary, uniform extension across the walls, ordering of the obstacles, or nonvanishing assumption on their normal derivatives is imposed.

## 1. A real parameter and a local obstruction

Suppose there is an infinite sequence of distinct obstacles in (1). Use the finite list for a single pattern to take the patterns distinct. Pass to a smoothly convergent subsequence with limit $D$. Write $E$ for its exterior, $\Gamma=\partial D$, $s$ for arclength, $\nu$ for the normal into $E$, and $r$ for signed normal distance, positive in $E$. Write the new walls as $r=h_j(s)$ with $h_j\to0$ in $C^\infty$. Let $p$ be the total field of $D$. By continuity of the forward problem the limiting pattern is that of $D$. One can see continuity by pulling the problems inside a fixed large circle back by diffeomorphisms converging smoothly to the identity, fixed near the circle. Use the exact outgoing boundary condition there on the scattered part. The invertible variational operator changes by $o(1)$ in operator norm, giving convergence near the circle and hence of the patterns.

Outside a ball the new total fields are $p+c_j W$, where $W$ is a fixed nonzero outgoing solution, $c_j\ne0$ distinct and $c_j\to0$. This follows from Rellich uniqueness, using a nonzero difference to choose $W$. On a large circle take the Hermitian form
$$
 [u,v]=\frac{1}{2ik}\int(\bar u\,\partial_\nu v-v\,\partial_\nu\bar u).
$$
It is zero on the diagonal of each total field by Green's formula, and $[W,W]>0$ by radiation. Thus $2\Re(c_j[p,W])+|c_j|^2[W,W]=0$. The reciprocals $1/c_j$ lie on a real line missing zero. Write $1/c_j=\alpha+\beta/t_j$ with $t_j$ real tending to zero, where $\Im(\alpha/\beta)\ne0$. Pass to a subsequence and change the sign of $\beta$ if necessary so $t_j>0$ decrease strictly. Rescale each total by a nonzero constant to get
$$
 u_j=p+t_j v,\qquad v=(W+\alpha p)/\beta
                         \quad\text{outside the ball}.               \tag{2}
$$
The same identity holds in the common exterior of $D,D_j$, which is connected for sufficiently small graphs. Indeed one removes just a collar up to $\max(0,h_j)$ from $E$. These common exteriors exhaust $E$ on compact subsets and their pairwise intersections are connected by the same description. Thus (2) defines one smooth solution $v$ on $E$. In particular
$$
 \Im(v\bar p)\longrightarrow\Im(\alpha/\beta)\ne0
                                    \quad (|x|\to\infty).            \tag{3}
$$

Put $P=p/r$ near $\Gamma$, smoothly filled in at zero, and $a=P(s,0)=\partial_\nu p$. Call an arc regular here if $a\ne0$ and $(\arg a)'\ne0$ there. All but finitely many points are on such arcs. Indeed every nonzero real projection of $p$ is nontrivial by the incident wave at infinity. Its normal derivative has only finite order zeros. An infinite order zero would make all derivatives of the field zero by the equation and the Dirichlet condition. This contradicts finite boundary order for the harmonic lift $e^{kz}\Re(c p(x))$ in one more dimension, by [Kenig and Zhao, Theorem 1.1](https://arxiv.org/pdf/2107.06324). In particular $a$ has only finitely many zeros. At each one divide out its finite arclength power. The remaining nonzero smooth complex function has a phase whose derivative cannot vanish to infinite order, since a real projection perpendicular to its value would then vanish to infinite order. This also holds away from the zeros. Compactness proves the assertion.

We need the following local fact on any regular arc. Put
$$
                 g=\Im(v/P).
$$
If $v$ is smooth up to the arc and $v(s,0)\ne0$ there, then **$g$ cannot vanish to infinite order along the arc**.

To prove this, work on a short interval and write $\equiv$ for equality of all derivatives along it. Set
$$
 x=\Re(p/v),\quad y=\arg v,\quad A=|v|.
$$
If $g\equiv0$ then $p\equiv xv$, $x=0$ with nonzero normal derivative and $y$ has nonzero tangential derivative. Use $(x,y)$ as coordinates. The two Helmholtz equations give
$$
 \nabla x\cdot\nabla y\equiv0,\qquad
 \operatorname{div}(A^2\nabla x)\equiv
 \operatorname{div}(A^2\nabla y)\equiv0.                             \tag{4}
$$
Indeed use the real and imaginary parts of $v\Delta x+2\nabla v\cdot\nabla x\equiv0$ and the imaginary part of $\bar v\Delta v$. With $L=|\nabla x|/|\nabla y|$, the Jacobian of the coordinates is $|\nabla x||\nabla y|$ in absolute value to all orders. Hence (4) says
$$
 \partial_x(A^2L)\equiv0,\qquad \partial_y(A^2/L)\equiv0.
$$
Write $A^2L\equiv b(y)^2$, $A^2/L\equiv a_0(x)^2$ with positive smooth factors obtained by restriction to $x=0$ and to a fixed $y$, respectively. Define $X$ and $Y$ by $X'=a_0(x)$, $X(0)=0$, $Y'=b(y)$. The two gradients are now orthogonal and equally long to all orders. Reflect $Y$ if needed. The inverse physical map $F(X,Y)$, viewed as complex valued, satisfies the Cauchy-Riemann equations to all orders along $X=0$.

Let $m=|F_X|^2$. Then $\Delta_{X,Y}\log m\equiv0$, by the Cauchy-Riemann equations for $\log F_X$. Also $v\circ F\equiv B(X)Q(Y)$ where $B=\sqrt{a_0(x)}$ and $Q=\sqrt{b(y)}\,e^{iy}$. The transformed equation gives
$$
                  k^2 m\equiv -B''/B-Q''/Q.
$$
Consequently $m_X(0,Y)=c$ and $m_{XX}(0,Y)=e$ are constants. The function $M(Y)=m(0,Y)>0$ solves
$$
                 M M''= (M')^2+c^2-eM .
$$
It is real analytic by the analytic ordinary differential equation. The phase of $F_X(0,Y)$ has derivative $c/(2M)$, so the wall parametrization, with derivative $iF_X(0,Y)$, is analytic. The equation for $Q$ along the wall is linear with analytic coefficients. Both fields have analytic Cauchy data there since $\partial_X$ is a normal derivative scaled by $\pm\sqrt M$ and $p\equiv xv$. Analytic Cauchy existence and uniqueness by continuation from zero Cauchy data extend the actual fields analytically through the arc. Thus $\Im(v\bar p)$ vanishes on an open set, contradicting (3) by real analyticity in $E$. This proves the local fact.

## 2. Every sufficiently late obstacle contains the limit

Suppose $h_i<0$ on an interval. We claim $u_i(s,0)=0$ throughout it. Otherwise choose a regular subarc with $u_i(s,0)\ne0$. By (2), $v$ is smooth up to this subarc with nonzero trace. No other $h_j$ can be zero at a point of it, by continuity in (2).

If another graph is negative somewhere there, restrict to the overlap. The two physical fields solve for $p,v$ analytically across the arc by (2). On a smaller rectangle all sufficiently late fields are given by (2) up to their graphs, by continuation from above the graphs. There $\Im(v\bar p)=0$. At each fixed $s$ the graph heights are distinct since $v\ne0$ and the $t_j$ are distinct. The analytic function on that normal line has accumulating zeros, so it vanishes near the arc, contradicting (3).

Otherwise all other graphs are positive on the chosen subarc. Again their heights are distinct sufficiently near the arc. Now $g(s,h_j)=0$ and smoothness on the closed fluid side forces every normal derivative at zero to vanish by repeated Rolle's theorem. This contradicts Section 1, proving the claim.

On a component of $\{h_i<0\}$ the strip $h_i<r<0$ therefore has zero data on both sides for $u_i$. The solution belongs to $H^1_0$ there, by truncating its real and imaginary parts away from zero, including at any tips. The one-dimensional Poincaré inequality along normals bounds its squared norm by $C\|h_i\|_\infty^2$ times its Dirichlet energy. For large $i$ the equation forces it to vanish in the strip, impossible. Discarding finitely many terms gives
$$
                       h_j\ge0.                                      \tag{5}
$$

## 3. Boundary traces, including at zeros of the normal derivative

We justify the boundary limits used below. The fixed solution $v$ need not initially have classical values on $\Gamma$. We will show that it has at most polynomial growth in $1/r$, has a distributional boundary value $\mu$, and that on each regular arc
$$
             \mu=-a\,\sigma,\qquad \sigma\ \text{a positive measure}.   \tag{6}
$$
Here and below a positive measure may be zero. All derivatives of $v$ have distributional traces approached along smooth nonnegative graphs converging to zero in $C^\infty$, whenever the evaluation is from the fluid side and is smooth up to the graph. This applies in particular to all convex combinations of finitely many of the graphs in (5), as explained below.

Take a large outer circle and let $O_j$ be the fluid inside it above the graphs. Set $Q_U(b)=\int_U(|\nabla b|^2-k^2|b|^2)$. We have $Q_{O_j}(v)\ge-C$. Otherwise normalize by the $L^2$ norm along a subsequence with energy tending to minus infinity. The norms diverge and the normalized gradients are bounded. Pull back to the fixed fluid by diffeomorphisms tending smoothly to the identity. Compactness in $L^2$ contradicts local convergence to zero since $v$ is fixed on $E$.

The real part of the outer circle integral of $\bar p\,\partial_\nu u_j-\partial_\nu\bar p\,u_j$ is $O(t_j)$ by (2). Green's identity gives the same integral on the graph with the normal into the fluid. There $p=-t_j v$ and $u_j=0$. Writing $G_j$ for the strips $0<r<h_j$ gives
$$
  O(t_j)= Q_{G_j}(p)+t_j^2 Q_{O_j}(v)+O(t_j^2).
$$
Indeed the $p$ term is the energy below the graph and the $v$ term is minus its flux into the fluid times $t_j^2$, with a fixed outer circle term. The strip identity also follows by subtracting the Green formulas above the two walls. Normal Poincaré using just the lower zero shows $\int_{G_j}|\nabla p|^2\le C t_j$.

Near a zero of $a$ of order $l$ put $s=0$ there. The first Taylor polynomial of $p$ that is nonzero is a complex multiple of $\Im(s+ir)^{l+1}$ by the equation and zero trace. Its gradient has size comparable to $(|s|+r)^l$ uniformly in angle. On a sufficiently short interval this yields
$$
 \int h_j(|s|+h_j)^{2l}\,ds\le C t_j,\qquad
 |p(s,h_j)|\le C h_j(|s|+h_j)^l .                                   \tag{7}
$$
The estimates hold with $l=0$ away from the zeros. Thus $\mu_j=v(s,h_j)=-p(s,h_j)/t_j$ is bounded in $L^1$ away from these finitely many points and $\int |s|^l|\mu_j|\,ds$ is bounded near each one.

Here are details that prevent unbounded lower moments at those points. Use smooth cutoffs equal to one on smaller intervals, disjoint for the different zeros. From each test function subtract its Taylor polynomial through degree $l-1$ at each zero times the corresponding cutoff. On the remainder the pairings with $\mu_j$ are bounded by a fixed $C^m$ norm by (7), where $m$ is the maximum order or zero. If any of the finitely many moments on the removed monomials were unbounded, divide by the largest absolute moment along such a subsequence. After extraction the data converge as distributions to a nonzero finite sum of point masses and their derivatives.

This is impossible for solutions tending to zero on every interior compact set with their outer data going to zero. For details, impose the actual value of $(\partial_\nu+i)v$ on the fixed outer circle. For any smooth interior test source of compact support solve the transposed problem with that source, zero graph value and homogeneous outer condition $(\partial_\nu+i)b=0$, using bilinear Green pairing. The mixed problem is invertible by the Fredholm alternative, since the imaginary part gives zero trace on the outer circle in the homogeneous problem and Cauchy uniqueness then applies. The compact perturbation argument uses the gradient plus mass form on functions with zero inner trace and compactness of the mass and boundary trace terms. Under smooth pullback the inverses are uniformly bounded on the variational spaces by perturbation, and smooth data give convergence in every fixed smooth norm by boundary elliptic estimates. Hence the limiting distribution annihilates all inner normal derivatives of these test solutions, including the arclength Jacobian which tends to one.

Those derivatives separate the point distributions. In fact their span is dense in any fixed $C^m$ norm on smooth boundary data. Prescribe an arbitrary smooth normal derivative with zero trace on the fixed inner boundary, and recursively choose higher normal Taylor coefficients so the Helmholtz residual vanishes to arbitrarily high finite order there. This is possible since the coefficient of the second normal derivative is one. Cut off the Taylor polynomial within the collar. Its residual can be approximated in any preassigned finite Sobolev norm by sources supported away from the boundary, taking enough Taylor terms first. The inverse estimate in higher Sobolev norms and trace embedding give the asserted approximation. This proves boundedness of the lower moments.

Thus $\mu_j$ are uniformly bounded distributions of finite order. Both Cauchy data on the graphs have this property. For the normal derivative pair against a smooth graph value, solving the homogeneous Helmholtz equation with that value and homogeneous outer condition as above. Green's identity expresses the pairing using $\mu_j$ and the fixed outer data, with uniform finite-order estimates by the same regularity. Green representation on $O_j$ now bounds $v$ by $C r^{-N}$ for some fixed $N$ near the wall. For a point at distance $r$ take $j$ with $\max h_j<r/2$ and estimate the finitely many derivatives of the fundamental solution on the graph. Interior estimates give polynomial bounds for each derivative too.

For clarity, polynomial bounds give the asserted graph limits directly. For a derivative of $v$, itself a solution in Cartesian coordinates, use Green's formula above a smooth graph $r=H(s)>0$. To test its value or normal derivative, choose complementary Cauchy data on the graph for a smooth test function, incorporating the surface Jacobian. As in the Taylor construction just given, arrange its residual to be $O((r-H)^M)$ with uniform constants, cutting it off in a fixed collar. Use the coordinate $r-H(s)$, whose second derivative coefficient in the equation stays positive. All coefficients depend continuously on the graph in smooth norms. The volume integral converges by dominated convergence as $H\to0$ smoothly, taking $M$ larger than the growth exponent. This proves convergence to a distribution independent of the graphs. Multiplying by smooth coefficients gives the same assertion for normal coordinate derivatives. Tangential differentiation at a constant height commutes with the limiting trace.

For a graph touching zero, first raise it by a positive constant, then let the constant decrease to zero whenever the solution is smooth up to that graph from above. The formula still applies by the same domination. For convex combinations of a finite collection of graphs, $v$ has smooth values from above at all positive heights and is smooth up to the highest side of each individual graph by (2). More precisely, at each $s$ the combination lies above a lowest graph of the collection. Use the smooth representative $(u_j-p)/t_j$ above that lowest graph. All derivatives agree where two choices meet by taking limits from above. On compact intervals the finitely many representatives bound all derivatives on and above the combination. This suffices for the limiting formula, also at ties. Convergence as all indices tend to infinity is uniform in the convex weights by the sequential criterion.

In particular $\mu_j\to\mu$. On a regular arc, $h_j/t_j$ are locally bounded positive measures by (7), and $P(s,h_j)\to a$ smoothly, giving (6).

## 4. The normal derivative on an interval where the trace vanishes

We give the local kernel estimate needed to treat moving pieces of wall with no common interval. Write $b_1$ for the trace of $\partial_r v$. On a regular arc use a smooth cutoff $\chi\ge0$ supported there and equal to one near a shorter interval $I$. Where $\mu$ is zero in a neighborhood of $s\in I$, we have
$$
 b_1(s)=\int \left(\frac{1}{\pi(s-t)^2}+K(s,t)\right)
                          \chi(t)\,d\mu(t)+B_1(s),                   \tag{8}
$$
with $B_1$ bounded in $C^1(I)$ and
$$
 |K(s,t)|\le C(1+|\log|s-t||),\qquad
 |\partial_s K(s,t)|\le C/|s-t|
$$
off the diagonal, taking the arc short. These bounds are independent of the size of the neighborhood on which $\mu$ vanishes. Also $v$ is smooth up to any open arc on which $\mu$ is smooth.

Here are details of (8). In the boundary representation use the real fundamental solution $\Phi=-Y_0(k|x-y|)/4$ of $-\Delta-k^2$ and the normal into the exterior. The contribution from the inner wall is the double layer of $\mu$ minus the single layer of $b_1$. The outer circle contributes smooth functions. The normal derivative from the fluid side of the single layer has jump term $-b_1/2$, so
$$
            b_1=2H\mu-2R b_1+\text{smooth},                         \tag{9}
$$
where $H$ is the normal derivative of the double layer and $R$ the averaged normal derivative of the single layer. For distributional data take the same identities on the parallel curves at positive height and let the height tend to zero. The kernels below converge as operators on smooth tests, with the same true for their transposes, after smooth identification. This also gives the interior representation with the limiting traces.

On each arclength circle let $|D_s|$ denote the Fourier multiplier $|2\pi n/\mathrm{length}|$. Then
$$
       2H=-|D_s|+L_1,
$$
where $L_1$ has kernel a smooth function plus a smooth coefficient times $\log|2\sin(\pi(s-t)/\mathrm{length})|$. For $R$ the logarithmic coefficient has the additional factor $\sin^2(\pi(s-t)/\mathrm{length})$. Terms between different components are smooth. To see the formulas use the logarithmic expansion of $\Phi$, with leading term $-(2\pi)^{-1}\log|x-y|$ and remaining logarithmic coefficient divisible by $|x-y|^2$. In $R$ the normal dot product with the chord vanishes quadratically. For $H$ one can use
$$
 H=\partial_s S\partial_s+k^2\sum_{\ell=1}^2 \nu_\ell S\nu_\ell
$$
on a single component with $S$ the boundary single layer. This follows by resolving the mixed Hessian into tangent and normal terms using $\Delta\Phi=-k^2\Phi$ off the source, integrating the source tangent derivative by parts and taking the trace. The single layer has principal kernel $-(2\pi)^{-1}\log|2\sin(\pi(s-t)/\mathrm{length})|$ and the remaining logarithmic part vanishes quadratically before differentiation. The Fourier series of this logarithm gives the stated multiplier. The single-layer jump above also follows from the leading kernel by integrating $-r/(2\pi((s-t)^2+r^2))$ as $r\downarrow0$. These calculations first apply to smooth data on each parallel curve.

For the estimates, $L_1$ gains one Sobolev derivative and $R$ gains three. Indeed the logarithm has Fourier coefficients $-1/(2|n|)$ for $n\ne0$ in angular coordinates, and multiplication by the sine squared takes a second difference up to a constant factor. Smooth coefficients in the two variables preserve the estimates by their rapidly decreasing double Fourier coefficients. Thus (9) improves regularity locally by iteration, using cutoffs on successively smaller arcs and smoothness off the diagonal. On a regular arc $\mu$ is locally a measure and hence locally in $H^{-1}$, so $b_1$ is locally in $H^{-2}$. Smooth $\mu$ gives smooth $b_1$ there, and the layer representation gives smoothness up to the arc by the smooth layer trace formulas and boundary regularity. One may localize the smooth densities, since the remote terms are smooth across the arc.

Substitute (9) into its $R$ term once. The terms $R L_1\mu$ and $R^2 b_1$ are locally at least $H^3$, hence $C^1$. The remaining correction $R|D_s|$ has a bounded kernel with bounded first $s$ derivative away from the diagonal, uniformly up to it. Indeed move $|D_t|$ onto the kernel of $R$. For the differentiated kernel use $|D_t|$ as the periodic Hilbert transform of a derivative. After $\partial_t\partial_s$ the worst term is a smooth coefficient times the logarithm. Its Hilbert transform in $t$ is bounded, since the logarithm transforms to a bounded sawtooth and subtracting the coefficient at the evaluation point cancels the singular denominator. The same estimate holds without $\partial_s$. Finally the off-diagonal kernel of $-|D_s|$ is $1/(\pi(s-t)^2)$ plus a smooth term locally, by the same Fourier formula. This gives (8).

On an open gap of the support of $\sigma$ inside $I$ consider the real function
$$
             T(s)=\partial_r g(s,0)=\Im(b_1(s)/a(s)).
$$
Combining (6) and (8) gives on every such gap
$$
 T'(s)= -\frac{(\arg a)'(s)}{\pi}
            \int \frac{\chi(t)}{(s-t)^2}\,d\sigma(t)
        +O\left(1+\int\frac{\chi(t)}{|s-t|}\,d\sigma(t)\right).       \tag{10}
$$
In fact $\Im(a(t)/a(s))=(t-s)(\arg a)'(s)+O((s-t)^2)$ with smooth Taylor remainder. Differentiate the leading quotient holding $t$ fixed. The constants in (10) are uniform on $I$.

## 5. Where can the walls still move?

Define a closed subset $S_0$ of $\Gamma$ by
$$
       S_0=\bigcap_N \overline{\bigcup_{j\ge N}\{s:h_j(s)>0\}}.
$$
On each regular arc this set equals the support of $\sigma$ there. Outside $S_0$ all sufficiently late graphs are the zero graph locally, so $\mu=0$. Conversely on an open interval with zero measure the preceding section gives smooth $v$ with zero boundary value. Then $p+t_jv$ divided by $r$ stays nonzero near any compact subinterval for large $j$, so the graphs must be zero there.

The set $S_0$ is infinite. For a fixed $i$, no endpoint of a component of $\{h_i>0\}$ can be outside $S_0$. Otherwise near that endpoint $v$ is smooth up to $\Gamma$ with zero trace by (2) using one late field whose graph is zero there. The nontrivial solution $p+t_i v$ vanishes both on $\Gamma$ and on the approaching upper graph. This is impossible even at a zero of the normal derivative. At the endpoint take the first nonzero Taylor term, which exists by the finite boundary order used in Section 1. It is a nonzero multiple of $\Im(s+ir)^m$ in centered coordinates. After division by $r$ the leading term along $r=o(|s|)$ is a nonzero multiple of $s^{m-1}$, while $h_i$ is tangent there by (5). This proves the endpoint assertion. If $S_0$ were finite, on each of the finitely many complementary intervals or circles every $h_i$ would either be positive throughout or be zero throughout. At one point of each it is eventually zero. Continuity would give $h_i=0$ everywhere eventually, a contradiction.

We show next that $S_0$ contains an interval. Suppose it has empty interior. Choose a regular arc meeting $S_0$, possible by the finiteness of the exceptional points. Use $I,\chi$ as above with a compact subinterval of the interior of $I$ carrying positive mass. On every complementary gap $(l,u)$ with both endpoints in the interior of $I$,
$$
                  T(l+)=T(u-)=0.                                   \tag{11}
$$
Indeed fix any point in that gap. For every sufficiently late $j$ the whole gap has $h_j=0$ by the endpoint assertion. From the gap side use the smooth representative $(u_j-p)/t_j$ up to the end, including its derivatives there. For any two such late indices their graphs take distinct values arbitrarily near the endpoint. To see this, $h_j$ cannot be identically zero in any neighborhood of a support point, since (2) would then give $\mu=0$ there. Where $h_j>0$ close to the endpoint, equality of the two heights would give $p=0$ at a small positive height, impossible on this regular arc. The functions $g$ vanish on both graphs. Between their distinct heights the normal derivative of $g$ vanishes somewhere. Taking a sequence to the endpoint and using one fixed lower graph along a subsequence shows that this derivative at the endpoint is zero. Its value is independent of the representative by limits from above. This proves (11).

On a smaller regular interval the phase derivative is bounded away from zero. The integral
$$
                     J(s)=\int\frac{\chi(t)}{(s-t)^2}\,d\sigma(t)
$$
is arbitrarily large **uniformly on some open subintervals** there. Indeed subdivide a compact interval of positive mass into $N$ equal parts. On a part carrying at least $1/N$ of its mass the integral is bounded below by a positive constant times $N$. One can enlarge that part by one part-length on each side, decreasing the bound by at most a factor of nine. The error in (10) is $O(1+\sqrt{J})$ by Cauchy-Schwarz. Hence for large $N$, $T'$ has strict constant sign on the gaps within the enlarged interval. This interval cannot contain two different support points, since between them it would contain a whole gap by the empty-interior assumption. If it contains only one support point, that point is an atom. An isolated atom is impossible on a regular arc. In an adjacent gap, (8) gives $T(s)$ a nonzero simple pole with coefficient proportional to the mass times the phase derivative, contradicting the finite one-sided derivative trace from (2) on that gap. Here an adjacent gap may extend outside $I$. It is enough that a late graph be zero on the gap up to the atom, which follows from the endpoint assertion by fixing a single point inside. This contradiction proves the claim.

## 6. Divided differences on an interval

Choose a regular open interval inside $S_0$ and work on compact subintervals. Every sufficiently late graph is positive on a dense open subset, since an open zero interval would make $\mu$ vanish there by (2). Any fixed finite collection of these graphs is therefore simultaneously positive on a dense subset. At those points the heights are pairwise distinct by (2) and the simple zero of $p$.

Fix $m\ge1$ and take $m+1$ such graphs. At a point of simultaneous positivity, the divided difference of order $m$ of $g(s,\cdot)$ at their heights is zero. In its integral form this says
$$
     \int_{\lambda_i\ge0,\ \sum_{i=0}^m\lambda_i=1}
       \partial_r^m g\left(s,\sum_{i=0}^m\lambda_i h_{j_i}(s)\right)
                 \,d\lambda=0 .                                    \tag{12}
$$
Normalization of simplex measure does not matter. The formula follows from the fundamental theorem of calculus by induction. The integral extends continuously to the entire interval, even at height zero, by the finitely many smooth representatives above the lowest graph as in Section 3. Thus (12) holds everywhere. Taking all indices to infinity in distributions gives
$$
                         \partial_r^m g|_{r=0}=0
                             \qquad(m\ge0),                          \tag{13}
$$
where $m=0$ follows already from (6). Dividing pointwise by a single graph height at its zeros would not justify this step.

In fact $v$ is now smooth up to the chosen interval. To see this put $q=\Re(v/P)$ and choose a smooth branch $\phi=\arg P$. Take the imaginary part of $(\Delta+k^2)(P(q+ig))/P=0$ at the boundary in distributions. All terms involving $g$ vanish by (13). We have $P_r/P$ real at the wall, since $\Delta p=0$ there and $p=rP$ in normal coordinates. Consequently
$$
         2\phi_s(s,0)\,\partial_s q(s,0)
            +\Im\left(\frac{\Delta P}{P}\right)(s,0) q(s,0)=0 .
$$
The first coefficient is nonzero. An integrating factor gives smooth $q(s,0)$, either nowhere zero or identically zero on the interval. The latter contradicts the support assertion of Section 5. Thus $\mu=a q(s,0)$ is smooth and nonzero. Section 4 gives smoothness of $v$, and (13) now holds in the classical sense. This contradicts the local obstruction of Section 1, proving (1).

**What worked.** The flux identity turns the complex line into a real parameter. Energy in the thin region controls possible singular boundary values. The normal derivative calculation excludes accumulation solely on a closed set with no interval. On an interval, divided differences force all the derivatives needed to deduce analyticity from the two equations.

**Where this stops.** The line must be fixed for the whole family. Two arbitrary patterns always span some affine line, and an isolated pair of obstacles with identical patterns is consistent with (1). For dimension two or higher in the space of changes, the single real parameter in (2) is no longer available in general. Compactness is in smooth boundary coordinates, not just containment in a ball.

[Checks](check_affine_line.py) verify the parameter normalization, boundary Taylor orders, separated equations, kernel signs, divided differences and the leading gap estimate on finite models. The proof uses the distributional limits above independently of those checks.

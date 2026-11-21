# Can an exposed piece of a second obstacle be smooth but nowhere analytic?

Fix one incident plane wave, its direction $d$, and any $k>0$. Throughout this note an analytic patch means a relatively open piece of boundary which is a real-analytic embedded hypersurface. A real-analytic two-dimensional disk means the local image of a real-analytic immersion of rank two, restricted to a small disk on which it is embedded. All conclusions concern exact complex far-field data.

## Result

Suppose the obstacles have the same far field and $D_1\not\subseteq D_2$. Then the boundary of $D_1$ has the following feature, in the part exposed to the common unbounded exterior and away from $\overline{D_2}$.

| Boundary condition | Dimension | Forced feature |
|---|---|---|
| Dirichlet | $N\ge2$ | A real-analytic hypersurface patch |
| Neumann | $N=2,3$ | A real-analytic hypersurface patch |
| Neumann | $N\ge4$ | An embedded real-analytic two-dimensional disk |

Consequently Problem 1 has an affirmative answer for $m=1$ within any class in which **each** candidate lacks the corresponding feature anywhere on its boundary. There is no bound on $k$, obstacle size, or number of components. With the feature excluded for $D_1$ alone, the conclusion is the one-sided inclusion $D_1\subseteq D_2$. Absence of analytic patches is stronger than failure to be analytic at one point. No priority claim is intended.

## Experiment 1. Locate the patch before using continuation

Write $E_j=\mathbb R^N\setminus\overline{D_j}$ and let $G$ be the unbounded component of $E_1\cap E_2$. Rellich's lemma and unique continuation identify the total fields in $G$. A domain with $C^2$ boundary in the usual one-sided sense is the interior of its closure. Thus $D_1\not\subseteq D_2$ supplies a point of $D_1\cap E_2$. Join it to a point outside a large ball by a path in the connected open set $E_2$, traversed from the far end. Its first contact with $\overline{D_1}$ is at a point $p\in\partial D_1\cap E_2\cap\partial G$. Take a sufficiently small boundary chart around $p$, entirely in $E_2$. The exterior side of that chart is connected, meets the path before first contact, and therefore lies in $G$. Call its boundary patch $S$.

The field $u_2$ is analytic in an open neighborhood across $S$. On the exterior side it agrees with $u_1$. Therefore $u_2=0$ on $S$ in the soft case and $\partial_{\nu_1}u_2=0$ on $S$ in the hard case. The latter follows also from the weak conormal condition in the chart, since $u_2$ is smooth across the patch.

**What worked.** The path singles out a patch where continuation through the candidate boundary is legitimate even if the joint exterior is disconnected. **Limit.** A boundary patch hidden from $G$ need not carry the same Cauchy data by this argument.

## Experiment 2. Detect a hypersurface by one analytic scalar

If a nonzero real-analytic function $h$ on a connected neighborhood vanishes on a $C^1$ hypersurface patch $S$, then every relatively open subpatch contains a smaller analytic hypersurface patch. Indeed, take the least vanishing order $q\ge1$ attained on the subpatch. The order is finite by analyticity. At a point attaining it, choose a derivative $g=\partial^\alpha h$ of order $q-1$ with $\nabla g\ne0$. The minimum-order property gives $g=0$ everywhere on the chosen subpatch. The implicit function theorem makes $g=0$ a smooth analytic hypersurface locally. Since the original hypersurface lies in it and has the same dimension, it is relatively open in it locally.

For sound-soft obstacles take $h=\Re u_2$. This is nontrivial throughout the connected exterior by continuation and the incident asymptotics, for instance along a ray perpendicular to $d$ its limit is 1. The lemma gives the claimed patch in every dimension.

**What worked.** Using the least order on a patch handles points where the complex field and its gradient both vanish. **Limit.** A round sphere meets the analytic-patch condition, so this necessity gives no contradiction for two analytic shapes. A related sound-soft nonanalytic-boundary approach appears in [Ramm, 2005](https://www.math.ksu.edu/~ramm/papers/487j.pdf).

## Experiment 3. Detect a hard surface with the two real gradients

Write $u=u_2=a+ib$, $X=\nabla a$, $Y=\nabla b$, and $W=X\wedge Y$, the array of two-by-two minors of the gradient pair. We first show that at least one fixed Cartesian component of $W$ is a nontrivial analytic function on $E_2$ when $D_2$ is nonempty.

Let $F(\omega)$ be the far field and $s=(N-1)/2$. It cannot vanish identically. Otherwise Rellich makes $u$ the incident plane wave everywhere in $E_2$. For a hard obstacle this would force $d\cdot\nu=0$ everywhere, contradicted by maximizing $d\cdot x$ on $\overline{D_2}$. For a soft obstacle the plane wave is nowhere zero. If one candidate is empty, the same argument excludes equality with any nonempty candidate.

Choose $\omega\notin\{d,-d\}$ with $F(\omega)\ne0$, possible by continuity. The outgoing gradient on this ray is

$$
\nabla u^s(r\omega)=ik\omega\,r^{-s} e^{ikr}F(\omega)+O(r^{-s-1}).
$$

This derivative expansion follows by representing the outgoing solution with Green's formula on a fixed enclosing sphere and differentiating the outgoing fundamental solution there. In particular it does not require differentiating an unspecified big-O remainder. Substitution into $W=(2i)^{-1}\nabla\bar u\wedge\nabla u$ gives

$$
W(r\omega)=k^2 r^{-s}\operatorname{Im}\!\left(e^{ikr(1-\omega\cdot d)}F(\omega)\right)d\wedge\omega+o(r^{-s}).
$$

The phase runs through arbitrarily many periods, so along a sequence some fixed component of $r^sW$ has a nonzero limit. This component cannot vanish on any open ball of $E_2$.

On the exposed patch $S$, both analytic vector fields $X,Y$ are tangent by the hard boundary condition. There are two cases on any open piece of $S$.

* If $X,Y$ are dependent everywhere there, the nontrivial scalar component just found vanishes on that piece. Experiment 2 gives an analytic hypersurface patch. This applies automatically when $N=2$.
* If they are independent at $p$ on that piece, let $\Phi_X,\Phi_Y$ denote their local flows. The analytic map $(t_1,t_2)\mapsto\Phi_Y^{t_2}(\Phi_X^{t_1}(p))$ takes its values in $S$ because uniqueness of the local ordinary differential equation keeps each tangent flow in the $C^2$ surface. Its differential has rank two at zero. It therefore gives an embedded analytic disk in $S$ after restriction. For $N=3$ this disk is relatively open in $S$. This argument requires no commutation of the flows.

**What worked.** Scattering of the prescribed plane wave rules out global gradient dependence. Points where dependence persists along a surface are covered by a nonzero analytic minor. **Limit.** In $N\ge4$, two independent flows need not span a hypersurface. For example, for a ball the total field is invariant under rotations fixing $d$. Away from the axis both gradients and their iterated brackets remain in the two-dimensional meridian plane through the point and axis. More tangential directions cannot be assumed.

## Experiment 4. Construct nonempty obstacle classes explicitly

Here is a family satisfying even the higher-dimensional restriction. Enumerate the rationals in $(-2,2)$ without repetitions as $q_n$, $n\ge1$. Set

$$
L(x)=|x|^2+\frac{1}{16N}\sum_{j=1}^N\sum_{n\ge1}2^{-n}|x_j-q_n|^3,
\qquad D=\{L<1\}.
$$

The series and its first two derivatives converge locally uniformly. The function is strongly convex, $L(0)<1$, and $L\ge |x|^2$. Its unit level is therefore a compact regular $C^2$ hypersurface of a bounded convex obstacle with connected exterior.

No nonconstant regular real-analytic arc $\gamma$ lies on this level. Some coordinate has nonzero derivative on an interval. Its image is an interval inside $(-2,2)$, so at some $t_0$ it crosses a $q_n$ with nonzero derivative. The right derivative of the second derivative of $|\gamma_j(t)-q_n|^3$ minus the left derivative there is $12|\gamma'_j(t_0)|^3>0$. Every other summand has zero jump or a jump of the same sign (including simultaneous crossings). The second derivatives of the unweighted summands are uniformly Lipschitz on a compact parameter interval, since the $q_n$ are bounded and $\gamma$ has bounded derivatives through order three. Dominated convergence thus permits the one-sided difference quotients to be summed. The total jump for $L\circ\gamma$ is positive, incompatible with constancy.

**What worked.** This gives concrete shapes for all dimensions, with arbitrarily large diameters after dilation. The patches theorem also covers smooth nowhere-analytic boundaries in the dimensions in which only hypersurface patches are excluded. **Limit.** This example uses a $C^2$ function with dense third-derivative jumps. It gives no example of coincident data.

# One prescribed incident wave and a layer following a smooth nonanalytic curve

Work in the plane at $k=1$ after scaling lengths by $k$. Fix any $0<a<b$. Let $\Gamma$ be a simple closed $C^\infty$ curve strictly enclosing $\overline B_b$, with **one open arc containing no nonempty real analytic subarc**. It need not be star shaped. Take closed central solids with
$$
 \overline B_{a-\eta_n}\subset K_n\subset\overline B_{a+\eta_n},
 \qquad
 \overline B_{b-\eta_n}\subset W_n\subset\overline B_{b+\eta_n}
$$
and arbitrary common material $A_n$ within distance $\epsilon_n$ of $\Gamma$, where $\epsilon_n,\eta_n\to0$. Assume $K_n\cup A_n$ and $W_n\cup A_n$ are bounded sound-soft solids with $C^2$ boundaries and connected exteriors.

**Theorem.** Fix **one** plane wave in advance. If the full complex patterns coincide along a sequence, its total field $U_n$ for $K_n\cup A_n$ obeys
$$
 h_n=\|U_n\|_{L^2(\operatorname{int}W_n\setminus K_n)}\to0,
 \qquad \liminf_n \epsilon_n\log(1/h_n)>0.                         \tag{1}
$$
Outside $\Gamma$ the fields converge on compact sets to the total field for the filled interior of $\Gamma$. There is no assumption on the multiplicity of the limiting annular eigenvalue.

Consequently the wave distinguishes the two solids for all large $n$ in either of the following cases.

1. Some normal segment across the layer, from signed distance $-\epsilon_n$ to $+\epsilon_n$, stays at distance at least $w_n>0$ from $A_n$, where $\epsilon_n^2/w_n\to0$. Its location may vary. More generally a chain of $o(1/\epsilon_n)$ doubling steps in the fluid of the smaller configuration between fixed disks in the gap and outside $\Gamma$ suffices.
2. On just one subarc of the indicated nonanalytic arc, take local orthogonal coordinates in which the curve is $y=f(x)$, with the outside above. Near that subarc each occupied vertical section of $A_n$ is an interval $[f(x)-p,f(x)+q]$ with $p,q\ge0$ and $\min(p,q)\ge c_0\max(p,q)$ for a fixed $c_0>0$. There are no restrictions on the number of pieces, the widths of the occupied sections in the horizontal direction or the gaps. We may replace the fixed balance by (1) of the [radial interval estimate](arbitrarily-many-radial-intervals.md), with $s=C\epsilon_n$ for a fixed sufficiently large $C$.

The main new point is a local implication for a quotient of the two normal derivatives. We prove it first. It will apply to the **difference** of the two limiting fields even when neither derivative is known explicitly.

## 1. A quotient of normal derivatives

**Lemma.** Let $u_1,u_2$ be real solutions of $\Delta u_j+u_j=0$ on one side of a smooth planar arc, smooth up to it, both zero on it. Suppose on the arc
$$
                 \partial_\nu u_2=\rho\,\partial_\nu u_1,          \tag{2}
$$
where $\rho$ is a real-valued real analytic function in a full neighborhood. At points where $\partial_\nu u_1\ne0$ and $\nabla\rho\ne0$, the arc is real analytic.

**Proof.** Write $z=X_1+iX_2$, $w=X_1-iX_2$. We use the same symbols for holomorphic extensions to independent variables. If $P$ is a small one-sided patch and $P^*=\{\bar z:z\in P\}$, the fields are holomorphic in $P\times P^*$ and smooth up to the product of the wall arcs, after shrinking the patch. This statement continues neither variable across the wall.

Here are details of this local fact. Apply Green's representation on a small one-sided domain, keeping the other edges away from the point. The wall term is a single layer with smooth density, since the trace is zero. Near the wall the two-dimensional kernel at a source $\xi$ is the sum of an analytic function of $(z-\xi)(w-\bar\xi)$ and an analytic coefficient of the same argument times
$$
                         \log(z-\xi)+\log(w-\bar\xi).
$$
This is the usual power series of the order-zero Hankel function, with the two branches conjugate on the physical slice. Use a smooth cutoff on a short source arc. After rotating to a graph, take a cut from each source pointing vertically into the other side, with reflected choices for $w$. All remote terms are locally holomorphic across the arc. In derivatives of the local logarithmic integrals one can transfer derivatives of the log to the smooth factors by integration by parts, since on the parametrized arc $\partial_z\log(z-\xi(t))=-(1/\xi'(t))\partial_t\log(z-\xi(t))$, and likewise for $w$. Thus only undifferentiated logarithms are needed. Their arguments have bounded angles and the integrals of their absolute values over a source interval of length $d$ near the point are $O(d(1+|\log d|))$, by projection onto the graph coordinate. This gives continuity of each derivative up to both sides of the product patch. The equation there is $u_{j,zw}=-u_j/4$ by continuation from the physical slice.

Rotate so the arc has horizontal tangent at the point $z_0$. Along the arc, parametrized by $z$, put $w(z)=\bar z$ and write $d/dz$ for differentiation along the arc divided by the complex tangent. For $\xi$ now a free point of $P$ set
$$
                  B_j(z)(\xi)=u_{j,z}(\xi,w(z)).
$$
Since $u_j(z,w(z))=0$, the equations and the fundamental theorem of calculus give
$$
 \frac{d B_j(z)(\xi)}{dz}
           =-\frac{w'(z)}4\int_z^\xi B_j(z)(t)\,dt.                  \tag{3}
$$
In particular the right side is zero at $\xi=z$. Both gradients are normal, so (2) reads $B_2(z)(z)=\rho(z,w(z))B_1(z)(z)$. Differentiating this equality, using (3) at the diagonal, gives
$$
 w'(z)=
 \frac{\partial_\xi B_2(z)(z)-\rho\,\partial_\xi B_1(z)(z)
                           -\rho_z B_1(z)(z)}
      {\rho_w B_1(z)(z)}.                                         \tag{4}
$$
The denominator is nonzero at $z_0$ by the two assumptions and reality of $\rho$.

Equations (3)–(4) are an ordinary differential equation with unknowns $w,B_1,B_2$. For precision take $P$ a simply connected graph patch with a short opposite edge and two vertical sides, and the Banach space of holomorphic functions on $P$ with the function and first derivative continuous on its closure, using both supremum norms. Take the actual values at $z_0$ as initial data. The integral operator in (3) is bounded in this space uniformly in $z$, since there are paths of uniformly bounded length. Evaluation of the function and its derivative at $z$ are bounded linear maps, holomorphic in $z$ in the interior, continuous on the closure for each fixed function. Hence in a fixed small ball about the initial data the right side is bounded and uniformly Lipschitz in the unknowns for all $z$ sufficiently near $z_0$ on the closed fluid side. For the denominator use continuity at the fixed initial function, then its uniform norm bound on perturbations.

Integrate the right side from $z_0$ on a smaller graph patch of diameter $d$. A continuous function on its closure holomorphic inside has a path-independent primitive up to the boundary, obtained by approximation of boundary paths from inside. Paths from $z_0$ can be taken of length at most $C d$. Thus on the space of continuous triples holomorphic inside, the integral map stays in the chosen ball and is a contraction for small $d$. Its fixed point on the arc agrees with the original data by ordinary uniqueness along the arc. In particular $w(z)$ now extends holomorphically to the fluid side with continuous first derivative and with $w(z)=\bar z$ on the arc.

The map $(z+w(z))/2$ has derivative one at the point, takes real boundary values, and maps a one-sided neighborhood onto one side of a real interval locally. Indeed its real Jacobian is invertible up to the boundary, so one can apply the inverse function theorem in a flattened boundary chart with a $C^1$ extension. Its holomorphic inverse has boundary values on the original arc. To reflect the inverse, its **real part** on the interval is the independent real coordinate itself. Subtract the identity and use Schwarz reflection for imaginary boundary values. This gives a regular analytic parametrization, as required. $\square$

## 2. Limits on the two sides

Suppose the patterns agree. As $K_n$ lies strictly inside $W_n$ for large $n$, Rellich's lemma and connectedness identify the fields outside $W_n\cup A_n$. In particular $U_n$ vanishes on both central boundaries. It is nonzero in the gap by continuation. As in [Section 1 of the thin layer proof](a-thin-layer-with-one-opening.md), extension by zero from the central gap gives the normalized fields $U_n/h_n$ there a uniform $H^1$ bound by the Dirichlet identity. Strong $L^2$ compactness gives a limit of norm one supported in $a\le |X|\le b$ and solving the Dirichlet eigenvalue problem at one in that annulus. If there is no such eigenvalue we are done. Otherwise separation into angular orders gives a finite sum $V$ of radial Bessel solutions times angular harmonics. It is analytic throughout the punctured plane and $O(|X|^{-1/2})$ at infinity. Finiteness also follows from the angular energy bound, since orders $|m|>b$ have Rayleigh quotient above one.

Write $t$ for signed distance to $\Gamma$, positive outside. The [uniform doubling theorem](planar-doubling-along-fluid-paths.md) propagates local boundedness of $U_n/h_n$ from an interior disk of the gap along every compact fluid path between $\overline B_a$ and $\Gamma$. Thus these functions converge smoothly on compact subsets there to $V$ after extraction. Here and below compact convergence follows from local boundedness by interior estimates and uniqueness of continuation. In a fixed small inner collar we have
$$
                  |U_n|/h_n\le C |t|^{-P}\quad(t\le-2\epsilon_n)    \tag{5}
$$
for a fixed $P\ge1$, using chains with step size proportional to distance from the curve. The [exterior bound](unrestricted-planar-enclosure.md) and the same doubling theorem give compact convergence of $U_n$ outside $\Gamma$ to a field $U^+$ which equals the incident wave plus an outgoing wave. Outgoing behavior passes to the limit for example by the exterior representation on a fixed enclosing circle.

For use with the traces, the signed distance is smooth with bounded Laplacian in a fixed small collar. On its two edges $U_n/(1+h_n)$ is bounded. The modulus extended by zero through $A_n$ satisfies $(\Delta+1)|U_n|\ge0$ in distributions, by convex truncation. Comparison with a multiple of $\cos(2t)$ in a sufficiently small collar bounds the divided fields throughout it. Testing with the conjugate times a squared cutoff bounds the local $H^1$ norms of the zero extensions, since the traces on the material vanish. Consequently the two limiting traces are equal.

We use the elementary fact that a real analytic function in a connected neighborhood cannot vanish on an open subarc of our nowhere-analytic patch unless it vanishes identically. Otherwise choose the smallest order of a nonzero derivative anywhere along the subarc. A derivative of one order less vanishes throughout the subarc and has nonzero gradient somewhere, so the implicit function theorem gives an analytic subarc. Apply this to real and imaginary parts when necessary. In particular $V$ cannot vanish on such a subarc.

It follows first that $h_n$ cannot tend to infinity along any subsequence, since the two traces above would be $V$ and zero. Pass to $h_n\to h<\infty$. We now have the same uniform collar bounds for the undivided fields, and $U^+|_\Gamma=hV|_\Gamma$. Smooth boundary regularity gives smoothness up to $\Gamma$ on the outside. Write
$$
                    Z=U^+-hV\quad\text{outside }\Gamma .
$$
The real and imaginary parts of $Z$ are linearly independent on every open set there. Any nonzero real projection is a nontrivial sinusoid plus a decaying term along the incident ray, by the decay of $V$. In particular no nonzero real projection of $\partial_\nu Z$ can vanish on an entire subarc, by zero Cauchy data and continuation.

We claim the identity
$$
                   \operatorname{Im}(\overline V\,\partial_\nu Z)=0 \tag{6}
$$
is impossible even on a subarc of the nowhere-analytic patch. Choose a smaller arc on which $V$ and $\partial_\nu Z$ are nonzero. After a common constant phase rotation we can take both real parts nonzero locally. Then (6) gives (2) for the real and imaginary parts of $Z$ with $\rho=\operatorname{Im}V/\operatorname{Re}V$. This is real analytic in a full neighborhood. It cannot be constant on the arc, by independence of the normal derivatives. Somewhere its tangential derivative is nonzero. The lemma contradicts the choice of arc.

If $h>0$, (6) follows directly. Indeed $\operatorname{Im}(\overline U_n\nabla U_n)$ extended by zero has zero distributional divergence in the collar by the equation and the zero boundary data. The local strong $L^2$ and weak $H^1$ convergence pass this identity to the piecewise limit. Equality of its two normal components gives $h\operatorname{Im}(\overline V\,\partial_\nu Z)=0$. Hence $h=0$ and $U^+$ is the total field for the filled interior of $\Gamma$. The argument applies after starting with any subsequence, giving the asserted convergence.

## 3. Small transmission and the sign on an arc

Put $g=\partial_\nu U^+$, with $\nu$ pointing outwards from the filled interior of $\Gamma$. We show that if $\epsilon_n\log(1/h_n)\to0$ along a subsequence, (6) follows again, now with $Z=U^+$. We give the estimates for curved collars.

Let $M_n=\max_{|t|\le\epsilon_n}|U_n|$. Then
$$
         M_n=O(\sigma_n),\qquad
         \sigma_n=\epsilon_n+h_n^{1/(P+1)} .                         \tag{7}
$$
First $M_n\to0$ by the disk mean inequality at a maximizing point, using strong local $L^2$ convergence and continuity of the limiting field with zero trace on $\Gamma$. Indeed the defect in the mean inequality for radius $R$ is $O(R^2)$ by the uniform modulus bound. Take the limit for fixed $R$ first, then decrease $R$. On either side, at distance $d=|t|-\epsilon_n\ge0$ from the layer, comparison gives $|U_n|\le M_n+C d$ in a fixed small collar. Use $M_n+B(2d/l-d^2/l^2)$ with $B$ fixed large and $l$ fixed small on $0\le d\le l$. Its second derivative dominates the bounded curvature and value terms. Now take radius $R=\delta M_n$ with $\delta>0$ sufficiently small and fixed. If $\epsilon_n>R/16$ the desired estimate already holds. Otherwise the disk of radius $R/8$ centered $3R/4$ along the inward normal from the maximizer is in $t\le-R/2$. By (5) the modulus there is at most $C h_n R^{-P}$. Elsewhere the bound is $M_n+C R$. Thus
$$
            M_n\le(1-1/64)(M_n+C R)+C h_n R^{-P}+C R^2 ,
$$
which proves (7).

On $t=\epsilon_n$ the difference $U_n-U^+$ is $O(\sigma_n)$, and at $t=l$ it is $o(1)$ by compact convergence. Comparing its modulus with a constant times $\sigma_n\cos(2(t-\epsilon_n))$ plus an $o(1)$ multiple of the same quadratic in $d=t-\epsilon_n$ as above gives
$$
                      |U_n-U^+|\le C\sigma_n+o(1)t
                   \qquad (\epsilon_n\le t\le l).                  \tag{8}
$$
There is no need for a rate of convergence away from the curve.

On a small arc where $\operatorname{Re}(\omega g)>0$ for a fixed unit complex number $\omega$, work locally inside the arc. From (8) and Taylor expansion we have $\operatorname{Re}(\omega U_n)>0$ for $D\sigma_n\le t\le l_0$ with $D$ large and $l_0$ sufficiently small. The functions $u_n=(-\operatorname{Re}(\omega U_n)/h_n)_+$ therefore satisfy
$$
 u_n=0\ (t>D\sigma_n),\quad
 u_n\le C|t|^{-P}\ (t<-D\sigma_n),\quad
 u_n\le C/h_n\ \text{everywhere locally}.                           \tag{9}
$$
They obey $(\Delta+1)u_n\ge0$. We recall the short argument for crossing the strip. At a large value $m$ take a disk of radius $R=B_0(\sigma_n+m^{-1/P})$ centered there with $B_0$ large. Off a band of width $C_0(\sigma_n+m^{-1/P})$ about the curve, (9) gives $u_n\le m/4$ by choosing $C_0$ first. The band occupies at most one eighth of the disk by the local graph bound. The mean inequality with defect $O(R^2)\sup u_n$ then forces a value at least $2m$ in the disk. From an initial value tending to infinity the total radii until the global bound is exceeded are at most
$$
               C(\sigma_n(1+\log(1/h_n))+m^{-1/P})=o(1).
$$
This is impossible on a compact subarc, giving uniform local boundedness. The same reasoning works with a bound $B_n$ in the band alone if $\sigma_n\log^+ B_n\to0$ and the supremum outside the band grows at most polynomially in $1/\sigma_n$.

At any point on the arc, use the mean inequality at points just inside the curve, passing to the limit first for a fixed disk. The limits are zero outside and $(-\operatorname{Re}(\omega V))_+$ inside. Taking the inner centers to the curve and then sending the radius to zero bounds the inner trace by half itself, since the curve bisects small centered disks up to an area fraction tending to zero. Hence $\operatorname{Re}(\omega V)\ge0$ there. This holds for every rotation with $\operatorname{Re}(\omega g)>0$, so $V$ lies on the nonnegative real ray through $g$ wherever $g\ne0$. This implies (6), a contradiction. This proves (1).

A clear normal segment as in case 1 permits a doubling chain across the layer of cost $O(1+\epsilon_n/w'+|\log w'|)$ where $w'=\min(w_n,\epsilon_n)$. Use fixed small fractions of $w'$ inside and near the ends, increasing geometrically to the fixed depths outside. This is $o(1/\epsilon_n)$ by hypothesis. Any chain of the stated cost from a fixed gap disk where $U_n=O(h_n)$ to a fixed outer disk where the limit is nonzero contradicts (1).

## 4. Sections on one patch, with arbitrarily small gaps

For case 2 let $z_0=y-f(x)$ denote vertical height above the graph in this section only. We describe the application of the [local strip estimate](arbitrarily-many-radial-intervals.md) in Cartesian coordinates to avoid imposing any global geometry on $\Gamma$. On a smaller chart $t$ and $z_0$ have the same sign and comparable absolute values. Take $s=C\epsilon_n$ large enough in proportion to $\epsilon_n$ that the layer has $|z_0|\le s$, and $|z_0|\ge 6s$ implies $|t|\ge2\epsilon_n$. The constants are fixed on the chart. By (1), $\sigma_n=O(s)$ and $h_n\le\exp(-c/s)$ for some $c>0$.

Choose a still smaller interval on which $\operatorname{Re}(\omega g)>0$. Set $v=\operatorname{Re}(\omega U_n)$ and $u=(-v/h_n)_+$. These are measured rows to which the real doubling estimate applies, since a single traveling plane wave has nontrivial real part after every rotation. The lower power bound follows from (5). By (8), $v\ge c_1 z_0$ for $Ds\le z_0\le l_1$ for suitable fixed $D,l_1,c_1>0$. We check explicitly the changes in the proof of the local strip estimate.

* Use the strip $-16s\le z_0\le 2Ds$. Its upper edge has $u=0$, and on the bottom $h_n u\le C h_n s^{-P}$. On an interval $a_0<x<b_0$ compactly inside the sign interval, compare $h_n u$ with
$$
        C\cos(\lambda z_0/s)\left(
           h_n s^{-P}+e^{-\mu(x-a_0)/s}+e^{-\mu(b_0-x)/s}\right).
$$
First take $\lambda>0$ small so the cosine is at least $1/2$, then $\mu>0$ small compared with $\lambda/(1+\sup |f'|)$. For the exponential terms the leading Laplacian divided by the term and multiplied by $s^2$ is bounded above by $\mu^2-\lambda^2(1+(f')^2)+2\lambda\mu |f'\tan(\lambda z_0/s)|$. The term from $f''$ is $O(s)$ and the potential adds $s^2$. Thus this is a supersolution for large $n$, also for the summand without an exponential. It gives (2) of the local estimate on smaller intervals.
* Define the vertical maximum there with the two endpoints shifted by $f(x)$. All disk chains use the actual Euclidean metric and $V=1$. For the upper Harnack chain one may use $\psi=\cos(y-y_*)$ for a constant $y_*$ in a sufficiently short chart. The target heights in the two chains are now $z_0=3Ds/2$ and $-8s$. In a box of horizontal width $20L=o(s)$ the change of $f$ is $o(s)$. Thus both targets retain the fixed margins of order $s$ used in (5)–(10) of the local estimate. Equivalently stop at the first crossing of the corresponding target graph. The diagonal cones there already use the Lipschitz constant of $f$. The thin rectangles use the actual vertical coordinates relative to $f(x_0)$, exactly as in (11)–(12) there. Comparison between the cuts uses a positive cosine on the short chart.
* For the smaller steps of [Section 1 of the radial proof](radial-intervals-with-arbitrarily-small-gaps.md), the graph variant uses disks of radii $O(s/J)=o(s)$ in a box of the same order of width. The shift of the strip edges in such a box is again $o(s)$. The averaging argument there discards a band of thickness $O((1+\sup |f'|)s/J)$ about the graph. Its material segment comparison uses vertical sections towards the graph, and a clear disk still translates vertically away from it. These steps use neither the value of $f(x_0)$ nor the angular coordinate. The lower and upper paths end at the shifted targets just checked.

Thus the conclusion of Section 4 of the local estimate gives $u\le s^{-A}$ in the strip on compact subintervals, with fixed $A$. The mean argument after (9), now with band width $O(s)$ and polynomial bound, gives the same sign conclusion without a transmission hypothesis. It gives (6) on this patch, again impossible.

**What worked.** Subtracting the continued inner limit from the exterior field makes the two real fields zero on the curve. Current continuity or sign comparison then gives a quotient known in a full neighborhood. Equations (3)–(4) determine the missing conjugate coordinate using only the fields on the available side.

**What remains.** The exponential estimate alone permits very weak transmission through a general layer. The local reflection argument yields no contradiction when the surrounding curve is analytic. The central disk limits are used to continue the inner limit to infinity with decay.

[Checks](check_nonanalytic_layer.py) verify the differentiation of the quotient, the current cancellation and the signs of the curved strip barriers.

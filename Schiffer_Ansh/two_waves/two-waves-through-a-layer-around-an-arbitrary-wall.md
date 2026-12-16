# Two prescribed waves through a layer around an arbitrary outer wall

We work in the plane with the sound-soft condition and full complex far fields. Scale lengths by $k$ so that $k=1$. All solids are closed, bounded, with $C^2$ boundaries and connected exteriors. A solid can have several components. Fix two distinct directions $a,b$ in advance. They may be opposite.

Let $W$ be a closed Jordan solid with $C^2$ boundary. Suppose
$$
 K_n\subset\{X\in W:\operatorname{dist}(X,\partial W)\ge d\},\qquad
 d>0,\qquad d_H(\partial W_n,\partial W)\to0,\qquad
 K_n\subset\operatorname{int}W_n .                                  \tag{1}
$$
Here $d_H$ is Hausdorff distance. Assume $W_n$ lies in the shrinking neighborhood of $W$ in the sense $\sup_{X\in W_n}\operatorname{dist}(X,W)\to0$. We require **no limit of $K_n$** and no uniform bound on its number of components, curvature or gaps. Compare the two configurations
$$
                          K_n\cup A_n,\qquad W_n\cup A_n,           \tag{2}
$$
where both are admissible. The common material is confined within distance $\epsilon_n\downarrow0$ of a fixed smooth simple closed curve $\Gamma$ strictly enclosing $W$.

**Theorem.** If both patterns match along a sequence, $\partial W$ must be real analytic. This first assertion needs no further condition on $\Gamma$.

Suppose now that $\partial W$ is real analytic. There is an outer collar of $\partial W$, depending only on $W,d$, in which the following statements hold. Take any $\Gamma$ in this collar containing an open arc with no real analytic subarc. No circular symmetry is assumed. Let $B$ be a fixed small closed disk in the inner collar of $\partial W$ disjoint from the region allowed for $K_n$, as specified in the proof. For complex $c=(c_1,c_2)$ let $U_n(c)$ be the total field of the first configuration with incident field
$$
                 P(c)=c_1 e^{ia\cdot X}+c_2 e^{ib\cdot X},
      \qquad h_n(c)=\sup_B|U_n(c)|.
$$
Write $U_W(c)$ and $U_\Gamma(c)$ for the corresponding total fields of $W$ and of the filled interior of $\Gamma$. Every sequence of matches has a subsequence of one of the following two kinds.

1. **Both waves reach the inner collar.** Uniformly for $\|c\|=1$,
$$
                  0<C_1\le h_n(c)\le C_2<\infty .                  \tag{3}
$$
Outside $\Gamma$ the fields converge on compact sets to $U_W(c)$. In a collar of $\Gamma$, including across the material by zero extension, they converge strongly in $H^1$ to $U_W(c)$. Where either limiting field is nonzero the added material has locally vanishing $H^1$ capacity.
2. **Both waves decay exponentially.** For a constant $\lambda>0$,
$$
                 \sup_{\|c\|=1}h_n(c)\le\exp(-\lambda/\epsilon_n)
                   \quad\text{for all large }n.                     \tag{4}
$$
Outside $\Gamma$ the fields converge on compact sets to $U_\Gamma(c)$. In this case the added material cannot have capacity tending to zero on any open subarc of $\Gamma$.

Here convergence of the fields is uniform over unit coefficient vectors. All statements about the capacity of compact material $F$ use
$$
 \operatorname{cap}(F)=\inf\{\|\chi\|_{H^1(\mathbb R^2)}^2:
       \chi\in C_c^\infty(\mathbb R^2;\mathbb R),\
       \chi\ge1\ \text{on a neighborhood of }F\}.
$$
In (3) the capacity of the **entire** $A_n$ tends to zero if $\Gamma$ is a sufficiently small $C^1$ normal graph over $\partial W$. The smallness for this last assertion may also depend on the first incident wave.

**Applications.** The following two conditions separately exclude (4).

* A normal segment through the layer from signed distance $-\epsilon_n$ to $+\epsilon_n$ stays at distance $w_n>0$ from $A_n$, with $\epsilon_n^2/w_n\to0$. Its position may vary. More generally it suffices to have a chain of $o(1/\epsilon_n)$ fluid doubling steps from the disk $B$ to a fixed disk outside $\Gamma$.
* On just a subarc of the specified nowhere-analytic patch, in graph coordinates $y=f(x)$ with the exterior above it, every occupied vertical section near the arc is $[f(x)-p,f(x)+q]$ with $p,q\ge0$ and $\min(p,q)\ge c_0\max(p,q)$, $c_0>0$ fixed. The more general balance (1) of the [radial interval estimate](arbitrarily-many-radial-intervals.md) also suffices with $s=C\epsilon_n$.

Under either condition, both prescribed waves together distinguish (2) for all sufficiently large $n$ in each of the following situations.

* $\Gamma$ is a sufficiently small $C^1$ normal graph as above and $\liminf\operatorname{cap}(A_n)>0$. For example this includes a layer with a component of diameter bounded below.
* $K_n$ tends to an admissible $K$ in signed distance, and the **fixed** pair $K,W$ is distinguished by at least one of the two prescribed waves without any added material. For a given $W$ there are at most finitely many possible exceptional $K$ by the [one-pattern finite list](../scratchpad/finitely-many.md). This conclusion on varying layers imposes no lower bound on the capacity.

## 1. Normalizing in a disk of the fluid

Pass to any sequence of unit vectors $c_n\to c$. Write $U_n=U_n(c_n)$ and $h_n=h_n(c_n)$. This choice will be important for the uniform lower bound. Linearity gives equality of the two far fields for these combinations. The total fields agree outside $W_n\cup A_n$ by Rellich's lemma and connectedness. Hence $U_n=0$ on $\partial W_n$ for large $n$. Also $h_n>0$, since the two distinct exponentials are independent and their combination cannot be outgoing.

Use tubular coordinates for $\partial W$, taking the inner collar thinner than $d/2$, and take $B$ strictly within it with a concentric fourfold disk still inside. The first configuration has **no material** between the inner edge of this collar and the inside edge of the surrounding layer. By [uniform doubling in fluid disks](planar-doubling-along-fluid-paths.md), which includes complex combinations for opposite directions, the fields $U_n/h_n$ are bounded on compact subsets of the connected region from the inner edge up to $\Gamma$. Use finite chains from $B$ to each fixed compact set. Interior estimates and extraction give a Helmholtz solution $V$ there with $\sup_B|V|=1$. Since the zero traces on $\partial W_n$ approach $\partial W$, we have
$$
                             V|_{\partial W}=0 .                    \tag{5}
$$
This argument needs only strict enclosure of $W$ by $\Gamma$, even before choosing the outer collar in the theorem.

A nonzero real projection of $V$ is real analytic and its zero set contains $\partial W$. At any zero of order $m$ its first nonzero homogeneous term is harmonic, so on the circle it has $2m$ simple zeros. Dividing the polar expansion by $r^m$ gives regular analytic zero arcs by the implicit function theorem. Using signed $r$ pairs opposite rays into a single regular arc. The tangent lines of the different branches are distinct. Thus the $C^2$ curve must follow a single analytic branch near every point, proving the first assertion.

## 2. A fixed distance of continuation across the outer wall

For real analytic $\partial W$, the continuation of $V$ past this wall has a width bounded below in terms of the wall and the **inner** collar alone. We give details since the initial width outside $\partial W$ can be arbitrarily small. In particular this assertion does not use analytic bounds on any of the moving boundaries.

Choose local holomorphic coordinates $X_1+iX_2=F(z)$ with $F$ regular and one-to-one on a disk, sending the diameter to the wall and the upper half to the inner collar. Write $F^*(w)=\overline{F(\bar w)}$. The complexified equation in the chart is
$$
       H_{zw}=-Q(z,w)H,\qquad Q(z,w)=F'(z)(F^*)'(w)/4,\qquad
                       H(x,x)=0\quad(x\text{ real}).               \tag{6}
$$
On a smaller fixed disk the initial solution is holomorphic for $z$ in the upper half and $w$ in the lower half, smoothly up to the diameter in either coordinate. To see the uniform size, use Green's formula in the image of the upper half-disk. The straight edge has zero trace and smooth normal derivative. The two logarithms with sources on this edge give precisely the separate continuations, as in [Section 1 of the quotient lemma](a-layer-following-a-smooth-nonanalytic-curve.md). In the chart the extra factors $(F(z)-F(x))/(z-x)$ and their reflections are nonzero holomorphic factors, so their local logarithms cause no obstruction. Sources on the semicircle stay away from the smaller product by injectivity. Nothing depends on the size of the density.

Continue first to both coordinates in the lower half-disk by solving
$$
 H(z,w)=H(0,w)-H(0,z)
                   -\int_z^w\int_0^z Q(t,v)H(t,v)\,dt\,dv .        \tag{7}
$$
The right side is a contraction on continuous functions holomorphic inside the product of closed lower half-disks of radius $r$ if $2r^2\sup|Q|<1$. It agrees with the original solution on real $z$ and lower $w$ by the same integral equation restricted to that set. Equation (7) there is obtained by integrating (6) and using $H(z,z)=0$. Gluing gives a holomorphic function of the first variable across the diameter for lower $w$. Interchange coordinates to continue to both upper halves as well. We now have both axes $H(z,0),H(0,w)$ on full disks, holomorphic by gluing along their diameters. Finally solve (6) by double integration from those axes on a full product, agreeing with the original solution by uniqueness. All choices of radii depend only on the chart.

On the physical slice these continuations agree on overlapping small normal rectangles by uniqueness from the inner collar. Finitely many charts and a smaller tubular width give a fixed outer collar. Choose $\Gamma$ strictly inside this collar. In particular $V$ now extends through all of $\Gamma$, with no decay assumption and no assumption of continuation to infinity.

## 3. What a single sequence of combinations can do

We use the [argument for a layer following a smooth nonanalytic curve](a-layer-following-a-smooth-nonanalytic-curve.md), referred to below as the layer proof. Its central disks were used to obtain a normalized solution extending through $\Gamma$ and decaying at infinity. We have just supplied the extension. Here we must allow that the extension belongs to the actual scattering solution.

By the [exterior estimate](unrestricted-planar-enclosure.md) applied to each wave and doubling from a fixed outer disk, $U_n$ converges after extraction on compact sets outside $\Gamma$ to $U^+=P(c)+$ an outgoing wave. The bound in (5) of the layer proof,
$$
        |U_n|/h_n\le C |t|^{-P_0}\qquad(t\le-2\epsilon_n),           \tag{8}
$$
holds in a fixed inner collar of $\Gamma$ with signed distance $t$ positive outside. Indeed the chain from a fixed depth costs $O(1+|\log|t||)$ disks, with $P_0\ge1$ fixed. On a small fixed collar of $\Gamma$ the zero extensions of $U_n/(1+h_n)$ are uniformly bounded and locally bounded in $H^1$. This is the modulus comparison with $\cos(2t)$ and cutoff testing in Section 2 of the layer proof, using the compact bounds on both edges. Consequently the two limiting traces agree. If $h_n\to\infty$ this would give $V=0$ on $\Gamma$, impossible on the nowhere-analytic patch. Indeed a nontrivial analytic function cannot vanish on that patch, by the minimum derivative argument in Section 2 there.

Pass to $h_n\to h<\infty$. The same collar bounds hold for the undivided fields. We have $U^+=hV$ in trace on $\Gamma$, so the outside solution is smooth up to the boundary. On the outer side near $\Gamma$ define
$$
                            Z=U^+-hV .
$$

**Positive limit.** If $h>0$, divergence of $\operatorname{Im}(\overline U_n\nabla U_n)$ is zero across the layer, passing to the limit by strong $L^2$ and weak $H^1$ convergence. The jump of its normal component gives
$$
                    \operatorname{Im}(\overline V\,\partial_\nu Z)=0
                           \quad\text{on }\Gamma.                 \tag{9}
$$
We show that $Z=0$ in the outer collar. Otherwise its normal derivative cannot vanish throughout an open arc, by its zero trace and Cauchy uniqueness. On a smaller nowhere-analytic patch $V$ and $\partial_\nu Z$ are both nonzero. After rotating both by the same constant phase, their real parts are nonzero there. Equation (9) gives
$$
       \partial_\nu\operatorname{Im} Z
          =\rho\,\partial_\nu\operatorname{Re} Z,\qquad
                  \rho=\frac{\operatorname{Im}V}{\operatorname{Re}V}.
$$
The quotient is real analytic in a full neighborhood. If nonconstant on the arc, its tangential derivative is nonzero somewhere, and the lemma in Section 1 of the layer proof makes a subarc real analytic. If constant, a further rotation makes $V$ real on the patch, hence real throughout the collar by the same minimum derivative argument applied to its imaginary part. It makes $Z$ real by (9) and Cauchy uniqueness. Thus $U^+$ would be real after a fixed rotation in its whole exterior.

Here is the needed check for opposite incidences. Whenever $U^+$ is real after rotation, $P(c)$ must be real after that rotation. Indeed its corresponding imaginary part tends to zero at infinity. A finite sum of distinct real-frequency exponentials with that property is zero, as seen by averaging its squared modulus on a generic ray with distinct projected frequencies. The rotated outgoing difference must then also be real, so is zero by the radiation condition and Rellich's lemma. Consequently $U^+=P(c)$, including in the standing wave case. Now the analytic function $P(c)-hV$ vanishes on our nowhere-analytic patch and is zero in the collar. This too forces $Z=0$.

Gluing $U^+$ to $hV$ on the entire region between $\partial W$ and $\Gamma$ gives the total field $U_W(c)$ by (5) and exterior uniqueness.

**Zero limit.** If $h=0$, $U^+=U_\Gamma(c)$ by exterior uniqueness. Its two real components are independent. Otherwise the preceding real-field argument gives $U_\Gamma(c)=P(c)$, which cannot vanish on a closed Jordan curve. For two nonzero coefficients this would make $\exp(i(b-a)\cdot X)$ constant on that curve, forcing it into a line. The one-term case is immediate.

In this case
$$
                      \liminf_n\epsilon_n\log(1/h_n)>0.            \tag{10}
$$
Indeed if the product tends to zero on a subsequence, Section 3 of the layer proof gives (9) with $Z=U_\Gamma(c)$ on the nowhere-analytic patch. Its estimates use only (8), the two collar bounds, the smooth outside limit and $h_n\to0$. Specifically they bound the maximum on the layer by $C(\epsilon_n+h_n^{1/(P_0+1)})$, compare each real projection with its limiting normal derivative above the layer and use the disk mean inequality on its negative part divided by $h_n$. The sign implication for all phases gives (9). The normal quotient argument just given contradicts independence. This proves (10), including for varying coefficients and opposite incidence.

## 4. The two alternatives cannot occur together

Suppose first some sequence has $h_n\to h>0$. The weak $H^1$ limit near $\Gamma$ is now a **single smooth solution** $U=U_W(c)$ across the collar. Convergence is strong on smaller collars. In fact for a compactly supported smooth nonnegative cutoff $\chi$ there,
$$
       \int\chi|\nabla U_n|^2
             =\int (\chi+\tfrac12\Delta\chi)|U_n|^2.               \tag{11}
$$
This follows by testing with $\chi\overline U_n$ and taking real parts. The right side converges to the corresponding integral for $U$, which satisfies the same identity. Weak convergence and convergence of the weighted norms prove the claim.

On any closed patch where $|U|\ge c_*>0$, the material has capacity tending to zero. Take a smooth cutoff equal to one on the patch and supported in the collar, and multiply it by $2|U-U_n|/c_*$. These continuous functions are at least two on the material in the patch. Their $H^1$ norms tend to zero by strong convergence. For each $n$ approximation by convolution gives smooth tests still at least one near the indicated compact set, by uniform continuity. Such a patch exists with nonempty relative interior in $\Gamma$, since $U$ cannot vanish on the nowhere-analytic arc.

If a second sequence of unit combinations on this same subsequence has $h_n\to0$, its weak $H^1$ limit in the collar is zero on the inner side and $U_\Gamma(\widetilde c)$ on the outside for some limit $\widetilde c$. On the patch just obtained that limit solves Helmholtz **through** the curve. To see this, use the vanishing capacity cutoffs, first truncating to $[0,1]$ so that they equal one near the relevant material. Multiply each compactly supported test in the interior of the patch by one minus the cutoff. These tests are valid in the fluid and converge strongly in $H^1$ to the original test. Weak convergence proves the equation. Vanishing on the inner side now implies vanishing in the exterior by continuation, contradicting the nonzero incident field. The same argument alone shows that a zero limit rules out capacity tending to zero on any open patch.

For the precise subsequence dichotomy take $m_n=\max_{\|c\|=1} h_n(c)$. The preceding boundedness argument for varying coefficients shows this sequence is bounded. Take a convergent subsequence and maximizers with converging coefficients. If its limit is zero, (10) for the maximizers gives (4). If positive, minimizing coefficients cannot yield any subsequence tending to zero, by the preceding patch argument. This gives (3). Apply the corresponding convergence argument to each coordinate vector. All extracted limits are prescribed, so the conclusions hold on the chosen subsequence. Linearity then gives uniformity on the whole unit sphere.

## 5. The capacity conclusion and the applications

We prove the assertion about small normal graphs. Apply the positive alternative to $U_W(1,0)$ and take its real part $u$. This is nonzero as a function by its incident term. It is analytic through $\partial W$ by the same continuation as in Section 2, applied from the other side. The normal derivative of $u$ has only finitely many zeros on the wall by analyticity and Cauchy uniqueness. Off small neighborhoods of these zeros a thin enough collar contains no zeros of $u$ other than the wall. At each exceptional point use the signed polar expansion from Section 1. All other zero branches have tangent distinct from the tangent to the wall. In sufficiently small neighborhoods their tangent directions stay separated from the local wall tangent by a fixed positive angle. A sufficiently small $C^1$ normal graph strictly outside the wall thus meets them transversely. The intersection of the graph with $\{u=0\}$ is compact and discrete, hence finite.

Each of these finitely many points has arbitrarily small neighborhoods of arbitrarily small capacity. For radius $0<r<1$ use the radial function one on $[0,r^2]$, zero on $[r,\infty)$ and linear in the logarithm in between. Its gradient energy is $2\pi/\log(1/r)$ and its squared $L^2$ norm at most $\pi r^2$. Enlarge by a constant factor and smooth if necessary. Off such neighborhoods the local capacity conclusion covers the remaining material for large $n$ by compactness and containment of $A_n$ in shrinking neighborhoods of $\Gamma$. Adding the finitely many cutoffs, then making the exceptional neighborhoods arbitrarily small, gives $\operatorname{cap}(A_n)\to0$. In the other direction a compact connected set of diameter $D_0$ projects onto an interval of length $D_0$ along the line of a diameter. On each perpendicular line above that interval any capacity test has squared one-dimensional $H^1$ norm at least one, by integrating the derivative of its square. Integrating gives capacity at least $D_0$.

For a normal passage, use balls with radii small fixed multiples of $\min(w_n,\epsilon_n)$ near the segment, growing geometrically up to fixed depths on either side. The cost is $O(1+\epsilon_n/w'+|\log w'|)$ for $w'=\min(w_n,\epsilon_n)$, which is $o(1/\epsilon_n)$. Fixed compact paths connect the ends to the two comparison disks with bounded additional cost once fixed depths have been reached. Doubling contradicts (4). For the section hypothesis it suffices to use (4) for **one coordinate wave**, so real doubling is available even for an opposite pair. Equation (8) and the collar estimates in the zero limit case are exactly the hypotheses used in [Section 4 of the layer proof](a-layer-following-a-smooth-nonanalytic-curve.md). That argument gives (9) on the indicated patch for the coordinate wave, which has independent limiting real components. This excludes (4) as well.

Finally suppose $K_n\to K$ in signed distance. In the positive alternative the fields for each coordinate wave converge to a solution in the region between $K$ and $\Gamma$, by doubling along compact paths from $B$. This region is connected by the exterior hypothesis on $K$ and the empty annulus inside $\Gamma$. On a thin fixed collar of $\partial K$ disjoint from the layer, the fields are bounded on the outside edge and vanish on the inner edge by the signed distance assumption and zero extension. The modulus comparison and local $H^1$ estimate in Section 3 apply there too, using signed distance to $\partial K$. The weak limit vanishes inside $K$ and has zero exterior trace. On the outer side near $\Gamma$ it agrees with $U_W$ for that wave by (11) and Section 3. Hence it joins to $U_W$ outside and gives the solution for $K$. This forces the two unperturbed patterns of $K,W$ to agree at both directions, proving the last application.

**What worked.** A fixed fluid disk gives control of every normalized input independently of the geometry farther inside. The continuation width comes from the limiting outer wall. A patch where the added material has small capacity for one input lets the equation pass through that patch for every input. This gives the uniform alternative for two waves.

**What remains.** Arbitrary pairs of obstacles need not have a surrounding layer of this form. In the positive alternative with vanishing capacity the conclusion for a convergent inner sequence reduces the problem to its fixed limiting pair. In the exponential alternative neither the disposition nor the number of very small gaps is controlled without additional hypotheses.

[Checks](check_layer_alternatives.py) verify the integral equation on a reflected Helmholtz example, the cutoff identity and the logarithmic capacity calculation.

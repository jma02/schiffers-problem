# How many pieces does a shrinking layer need?

Use the [one-wave thin layer problem](a-thin-layer-with-one-opening.md) in the plane. Scale lengths by $k$ so the wavenumber is one. Compare sound-soft solids
$$
                           K_n\cup C_n,\qquad W_n\cup C_n
$$
with $C^2$ boundaries and connected exteriors. The central solids are squeezed between concentric closed disks of radii $a\pm\eta_n$ and $b\pm\eta_n$, respectively, with $\eta_n\to0$ and $a,b$ the [annular crossing of orders 1 and 20](two-prescribed-annulus.md). Suppose
$$
     C_n\subset\{x:\big||x|-c\big|\le\epsilon_n\},\qquad
     \epsilon_n\downarrow0,\qquad c>b,\qquad Z_1(c)Z_{20}(c)\ne0 .
$$
Here $Z_j$ are the radial Bessel combinations vanishing at $a,b$. The material can have any number of components. Suppose the full complex far fields agree between the two configurations for **one** incident plane wave for each $n$. The incident direction may vary.

**Theorem 1.** Write $N_n$ for the number of components of the common material and $P_n$ for their total perimeter. If $P_n\to0$, there is a constant $q>0$ such that for all sufficiently large $n$,
$$
               N_n\ \ge\ \frac{q}{\epsilon_n^3}
                                   \log\frac1{\epsilon_n P_n}.     \tag{1}
$$
The same conclusion holds with $N_n$ the number of disks in **any** finite cover of $C_n$ whose sum of radii $P_n$ tends to zero. There are no conditions on separation or on ratios between the radii. In particular the conclusion applies to a match of two prescribed waves whenever the stated one-wave hypotheses hold.

**Theorem 2 (local form).** Omit $n$. Use a finite cover by closed disks of positive radii $r_i$ about $x_i$, taking only disks that meet the material. Write $J_i$ for the set of angles whose rays meet the closed disk of radius $1000r_i$ about $x_i$. Write $\theta_i$ for the angle of $x_i$, arbitrary at zero. For an angular interval $I$ put $I^{+u}=\{\theta:\operatorname{dist}(\theta,I)\le u\}$ on the circle. There is a finite $B\ge1$ such that for every interval $I$ and all large $n$,
$$
  \left| I\setminus \bigcup_i J_i\right|
   \ \le\ B\epsilon^3
         \sum_{\theta_i\in I^{+B\epsilon^2}}
                  \frac1{\log(e^2+\epsilon^2/r_i)} .               \tag{2}
$$
Here $|\cdot|$ is angular length. The constants may depend on the matching sequence but are independent of the covers and intervals. Even intervals depending on $n$ are allowed. For instance an interval of length $\epsilon^2$ with half its length outside the indicated projections requires at least a constant times $1/\epsilon$ centers within angular distance $B\epsilon^2$, with an additional logarithmic cost for tiny disks.

The argument will count how many times one must enlarge disks to carry a field bound from one side of the layer to the other. A packet of very small obstacles can be crossed in one enlargement if its logarithmic cutoffs have small energy. This last observation is essential for the logarithm in (1).

## 1. A local doubling inequality with holes

Let $U_n$ be the smaller configuration's total field for the matched wave. Use zero extensions on the solid. We may rotate each configuration to fix the direction. The [thin layer result](a-thin-layer-with-one-opening.md), Sections 1–2 and 4, gives
$$
  h_n=\|U_n\|_{L^2(\operatorname{int}W_n\setminus K_n)}>0,\qquad
             \log(1/h_n)\ge \gamma/\epsilon_n                     \tag{3}
$$
with $\gamma>0$ for all large $n$. In the open region $a<|x|<c$, the fields divided by $h_n$ are uniformly bounded on compact subsets. In $|x|>c$ the unnormalized fields converge smoothly on compact sets to the total field of the disk of radius $c$. Both real and imaginary parts of this limit are nonzero as functions, by the incident wave and decay at infinity. All that we need for the doubling argument is a nonzero smooth far exterior limit of each real row.

Fix a small collar of $S_c$ separated from the central pieces. There are constants $t_*>0$, $\delta>0$, $D>1$ such that for $x$ in the collar and $0<t<t_*$,
$$
 \begin{gathered}
 g\in H^1_0(B_{8t}(x)),\qquad
 g=1\ \text{a.e. on } C_n\cap B_{6t}(x),\qquad \int|\nabla g|^2\le\delta\\
 \Longrightarrow\quad
                  \sup_{B_{2t}(x)}|U_n|\le D\sup_{B_t(x)}|U_n|.     \tag{4}
 \end{gathered}
$$
The hypothesis is the existence of such a $g$. We take $t_*$ small enough to miss all central material in the enlarged disks. We prove (4) for each real row, which gives the displayed version after adjusting $D$.

Rescale to $x+tX$. Dirichlet energy is unchanged. Minimize that energy for the constraint on $g$ in $B_8$ and write $h=1-g$ for the minimizer's complement. Then $0\le h\le1$, $h=0$ on material in $B_6$ and $h$ is harmonic off the material there. These statements follow by truncation, interior variations and ordinary Dirichlet regularity locally at the smooth walls in $B_6$. No regularity where the constraint ends at radius six is needed. Also
$$
                     \int_{B_8}(|1-h|^2+|\nabla h|^2)\le C\delta
$$
by Poincaré's inequality. Take six centers evenly spaced on $S_{1.5}$. About each center consider circles of radii $1.6$ to $1.7$. Except on a set of radii of length at most $C'\delta$ we have $h\ge1/2$ everywhere on the circle. This follows by integration in radius and the one-dimensional supremum bound by the $H^1$ norm of $1-h$ on the circle.

For completeness we specify the local use of [doubling through perforated disks](doubling-through-perforated-disks.md), Sections 1–3. In each real row there are at most $M$ components of $\{|v|\ge l\}$ reaching $10l$ at any regular positive level $l$, counting in a fixed enclosing disk as there. Such components near the collar have a uniform positive lower diameter in physical coordinates. Both facts hold after any real scalar normalization and the diameter bound persists in the rescaled coordinates. Choose $\delta$ so that at least half the radius interval is good at each center. We can select $2M^2+1$ good radii with fixed positive separation by deleting short intervals about the previous selections. Each circle meets $B_1$ along the ray from its center toward the origin and the starting segment has a fixed margin in $B_1$.

Normalize the row by its supremum in $B_1$. If the supremum is zero, the fluid connectedness and unique continuation give the conclusion whenever $B_1$ meets fluid, and the small energy condition precludes a solid $B_1$. Section 3 of the linked proof now bounds the maximum on at least one of the selected circles about each center. In that proof all small balls at the marked points are inside $B_6$, so this local $h$ suffices in the two-sign comparison of Section 2. The constants are uniform since the wavenumbers after rescaling are $t\le t_*$. The small-disk maximum principle extends the bound throughout each selected disk, taking $t_*$ sufficiently small. The six disks of radius $1.6$ already cover $B_2$: the squared distance to a nearest center is at most $\max(1.5^2,4+1.5^2-6\cos(\pi/6))<1.6^2$. This proves (4).

## 2. How many enlargements does one ray need?

Write $\epsilon=\epsilon_n$ and fix any angle $\theta$ outside all $J_i$. On its ray take the radial interval $[c-2\epsilon,c+2\epsilon]$. Split it into dyadic cells, with the whole interval at level zero. At a cell of length $t$ let $x$ be its left endpoint in the plane and define
$$
                 m(x,t)=\sum_{\substack{|x_i-x|\le7t\\ r_i<t/100}}
                                   \frac1{\log(t/r_i)} .
$$
Call the cell bad if $2\pi m(x,t)>\delta$. Every other cell permits (4) at $x,t$. Indeed, every covering disk meeting $B_{6t}(x)$ satisfies $1000r_i<|x_i-x|\le6t+r_i$, so occurs in the sum. For each term take the cutoff equal to one up to radius $r_i$ about $x_i$, decreasing linearly in the logarithm of distance to zero at radius $t$, extended by zero. Its energy is $2\pi/\log(t/r_i)$. The maximum of the cutoffs lies in $H^1_0(B_{8t}(x))$, equals one on the required material and has energy at most the sum. The empty maximum means zero.

First split to depth eight, giving 256 cells of length $\epsilon/64$. Thereafter subdivide a cell if it **or any of its descendants** is bad. This is a finite tree for each finite cover because the sum vanishes at all sufficiently small scales. Write $L(\theta)$ for the number of leaves. The first and last depth-eight cells and all their descendants have $m=0$. Indeed, for the relevant tiny disks, the distance to their centers is at least $\epsilon-\epsilon/64-t/100>7t$ since they meet the layer. Thus the first and last leaves have length $\epsilon/64$.

On each leaf, (4) is available at its left endpoint at every successively halved scale starting at the leaf length, by considering the leftmost descendants. Start with a bound on the disk of radius $\epsilon/64$ at the first endpoint. Read the leaves in order. At length $t$ one doubling carries the bound to the disk of radius $t$ about the right endpoint. If the next length is smaller we restrict. If larger, double at the new left endpoint through the intervening dyadic lengths using descendants of the new leaf. The total number of upward changes of one level is at most $2L(\theta)-2$, by following the edges of this full binary tree in depth-first order and counting traversals toward the root. Thus the entire crossing costs at most $3L(\theta)$ applications of (4).

From a fixed inner collar at positive distance from the layer we reach the first endpoint disk in $O(1+|\log\epsilon|)$ free-fluid doublings. Use radius $1/64$ of the distance to the layer and steps of half that radius, shortening the last step. The same construction outward, increasing radii, takes the last disk to a fixed outer collar. A bounded number of fixed disks there reaches a disk on which the limiting disk field is nonzero, uniformly over the starting angle. These are the free-fluid steps in [Section 5 of the thin layer proof](a-thin-layer-with-one-opening.md), and also follow from (4) with $g=0$. Thus (3) implies, uniformly over the indicated angles,
$$
             \gamma/\epsilon\le\log(1/h_n)
                       \le C(1+|\log\epsilon|+L(\theta)).
$$
Consequently $L(\theta)\ge \sigma/\epsilon$ for some $\sigma>0$ and all large $n$.

## 3. Counting over an interval

Choose a sufficiently large fixed $A\ge1$, and let $t_0$ be the first dyadic cell length at most $A\epsilon^2$. Thus $A\epsilon^2/2<t_0\le A\epsilon^2$. For large $n$ this level is deeper than eight. Even splitting everywhere to this level would cost only $4\epsilon/t_0\le8/(A\epsilon)$ leaves. Choose $8/A<\sigma/2$. At each deeper split including those at length $t_0$, charge one additional leaf to a bad descendant, allowing the cell itself. A bad cell at length $t_j=2^{-j}t_0$ can be charged at most $j+1$ times, by its ancestors down from the $t_0$ level. If $b_j(\theta)$ is the number of bad cells among **all** cells of length $t_j$ then
$$
                  \frac{\sigma}{2\epsilon}\le
                          \sum_{j\ge0}(j+1)b_j(\theta) .           \tag{5}
$$

Integrate (5) on $I$ outside the $J_i$. A disk in $m(x,t_j)$ has radial coordinate within $7t_j$ of the left endpoint, at most 16 possible grid positions, and angle within $C t_j$ of the ray since the radii are bounded below. The bad-cell indicator is at most $2\pi m(x,t_j)/\delta$. Hence
$$
 \int_{I\setminus\bigcup_i J_i} b_j(\theta)\,d\theta
       \le C t_j \sum_{\substack{\theta_i\in I^{+C t_0}\\r_i<t_j/100}}
                                    \frac1{\log(t_j/r_i)} .
$$
For $r<t_j/100$,
$$
  \log(e^2+\epsilon^2/r)\le \log(t_j/r)+3+j\log 2,\qquad
  \frac1{\log(t_j/r)}\le\frac{4+j}{\log(e^2+\epsilon^2/r)} .
$$
Indeed $\epsilon^2/t_j<2^{j+1}$ and $\log(t_j/r)>\log100$. Sum in (5) using $\sum_{j\ge0}(j+1)(4+j)2^{-j}=24$. The resulting bound has a factor $\epsilon t_0\le A\epsilon^3$, proving (2). $\square$

To obtain (1) let $I$ be the full circle. When $P=\sum_i r_i\to0$, every center is bounded away from the origin, and $|\bigcup_i J_i|\le C P\to0$. With $N$ disks, concavity gives
$$
       c_0\epsilon^{-3}
          \le\sum_i\frac1{\log(e^2+\epsilon^2/r_i)}
          \le\frac{N}{\log(e^2+\epsilon^2 N/P)}
$$
for a positive $c_0$. In fact the second derivative of $1/\log(e^2+1/x)$ for $x>0$ has the sign of $2-(1+2e^2 x)\log(e^2+1/x)<0$. First use $N\ge2c_0\epsilon^{-3}$ in the logarithm. The result is (1) after reducing the constant. A connected component of a smooth planar solid can be covered by one disk centered in the component with radius its perimeter, since its diameter is bounded by the length of the outer boundary. This gives the perimeter version. $\square$

**What worked.** Integrating the number of expensive enlargements over angles gives two powers of the layer width from the scale $\epsilon^2$, and a third from the required attenuation in (3). The logarithmic cutoffs keep track of disks much smaller than that scale. Inspecting descendants makes the count valid even when successive steps have very different lengths.

**Limits.** This does not exclude a large enough collection or a layer whose enlarged disks cover every ray. The cubic bound uses the shrinking width and (3). It is not a consequence of a vanishing limiting trace alone. The [finite checks](check_shrinking_layer_count.py) exercise the tree count, the logarithmic sum, the concavity estimate and the local disk covering. They do not test scattering numerically.

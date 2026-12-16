# Surrounding pieces at arbitrarily many scales

Use the planar sound-soft problem at $k=1$ and [the disk inclusions and layer (1)](a-finite-number-of-pieces-in-a-thin-layer.md) for $K_n\cup A_n,W_n\cup A_n$ with $0<a<b<c$. Thus the central solids tend to the disks of radii $a,b$ by inclusions, and the common material lies within radial distance $\epsilon_n\to0$ of the circle of radius $c$. Use $C^2$ boundaries and connected exteriors.

**Theorem.** At the [annulus of orders 1 and 20](two-prescribed-annulus.md), fix **any two distinct directions**, including opposites. Suppose the angular projections of the components of $A_n$ are proper intervals with disjoint interiors. Measure angular length in $x=c\theta$, and set $y=c\log(|X|/c)$. For each component write $w_i$ for its projected length. It suffices to have, for some fixed $C$ and $0<\beta<1$,
$$
              \left(\max_{\text{component }i}|y|\right)^{1+\beta}
                                  \le C w_i.                      \tag{1}
$$
Then at least one full complex pattern distinguishes the two obstacles for all sufficiently large $n$. The component shapes, numbers and gaps are otherwise arbitrary.

For example one may have $w_i$ much smaller than $\epsilon_n^2$ for **every** component except one. Condition (1) measures a component against its own position and thickness. It permits tall narrow pieces as well as very flat ones and imposes no regularity bound uniform in $n$.

The result holds also in both of the following forms.

* For general $a,b,c$ use $N$ prescribed directions distinct up to sign if $2N\ge t+2$, where $t$ is the dimension of the space of eigenfunctions of the limiting gap at eigenvalue one whose radial continuations vanish at $c$. In particular at orders 1 and 20 a single prescribed direction suffices unless one radial factor vanishes at $c$.
* One may mark only some components. Each marked component must have a proper interval of projection with **no other material component projecting into its interior**. For each marked component use its midpoint $x_i$ and a length $s_i$ satisfying
$$
                s_i\ge\max(w_i,\max_{\text{component }i}|y|).
$$
Allow arbitrary other material provided every point of it satisfies $|x-x_i|\le C_0\sqrt{s_i}$ and $|y|\le s_i$ for **some** marked component, with $C_0$ fixed and circular distance in $x$. Require $\max_i s_i\to0$ and
$$
           \sum_{j\in\mathbb Z}
            \ \max_{\,2^{-j-1}<s_i\le2^{-j}}\frac{s_i^2}{w_i}
                           \longrightarrow0 .                    \tag{2}
$$
Here and below empty maxima are zero. No bound on how many marked components are in any one range is needed.

To see the link, when all components are marked and their maximum width tends to zero, take $s_i=\max(w_i,\max_{\text{component }i}|y|)$, where the second maximum is over that component only. Under (1) the terms in (2) are at most $C'2^{-j(1-\beta)}$ when $s_i<1$. The geometric tail tends to zero. We treat widths not tending to zero separately in Section 4.

## 1. A varying bound on the thickness of the layer

For (2) we prove the local comparison of [the proof using finitely many angular intervals](a-finite-number-of-pieces-in-a-thin-layer.md), henceforth the interval proof. We use its Section 1 assumptions on $v_n,h_n$ with either orientation of $y$. The positive side has limiting trace zero and derivative $d>0$ into that side on a fixed interval, and $v_n/h_n$ converge on compact sets on the negative side. Work on compact subintervals. As before we first have uniform doubling in physical fluid disks. We will specify what is needed for the auxiliary solutions without doubling. All estimates concern positive $h_n\to0$, which may go to zero at any rate.

Suppress $n$ in the following functions. For $r>0$ put
$$
         L(r)=r^{-1/2}+\max_i \frac{s_i}{w_i}
                                  \min(1,(s_i/r)^2).              \tag{3}
$$
It is continuous, strictly decreasing from infinity to zero, with $|L'|\le2L/r$ almost everywhere and $L(r)\le (R/r)^2 L(R)$ for $0<r<R$. The integral of the maximum term over $(0,\infty)$ tends to zero. Indeed in the group $u/2<s_i\le u$ its contribution is bounded pointwise by
$$
                 \frac{2}{u}\left(\max_i\frac{s_i^2}{w_i}\right)
                                    \min(1,(u/r)^2)
$$
with maximum over that group. Integration gives at most four times the group maximum. Sum and use (2).

Choose $K=K_n\to\infty$ sufficiently slowly. Define $q,S,T$ by
$$
       K L(q)=\log(1/h_n),\qquad S=\max(q,\max_i s_i),\qquad
                  T(r)=K^3\int_0^r L(t)\,dt .
$$
We can arrange $S\to0$ and $T(S)\to0$. For every fixed positive integer $K$, $q\to0$ since $L$ is bounded at any fixed positive argument by monotonicity and the integral estimate for its second term. Thus $S\to0$ and $T(S)\to0$ for each such $K$. Increase $K$ one integer at a time only after both quantities stay below $1/K$ for that integer.

Choose the height $\rho$ by
$$
 T(\rho(x))=\max\left(T(q),\max_i\{T(s_i)-|x-x_i|\}\right).          \tag{4}
$$
Thus $q\le\rho\le S$ and
$$
                 h_n\le\exp(-K L(\rho)),\qquad
         |\rho'|\le\frac1{K^3 L(\rho)}\le\frac{\sqrt{\rho}}{K^3}.
                                                                    \tag{5}
$$
The entire material lies in $|y|\le 2\rho(x)$ for large $n$. Indeed the decrease of $T$ between $s_i$ and $s_i/2$ exceeds $C_0\sqrt{s_i}+s_i$ for large $K$, so every marked piece and every point assigned to it has the required height. The following estimates will be useful, with $r=\rho(x)$.

* On $|u|\le K^2 rL(r)$ we have $\rho(x+u)/r=1+O(1/K)$ and $L(\rho(x+u))/L(r)=1+O(1/K)$. The derivative of $T$ on $[r/2,2r]$ is at least $K^3 L(r)/4$, giving the first assertion. The second follows from (3). These neighborhoods have widths tending uniformly to zero by $K^3 rL(r)\le T(S)$.
* On $|u|\le H r$ with $H$ fixed,
$$
           K|L(\rho(x+u))-L(r)|\le 4H/K^2                         \tag{6}
$$
for large $n$, by differentiating the composition and using (5).
* For $|u|\ge r$ and $|u|$ small, $|\rho(x+u)-r|\le C |u|^{3/2}$. Indeed $\rho$ is Lipschitz with constant tending to zero, so on the segment its values are at most $2|u|$ and (5) applies.

The last bound gives the integrable majorant $C|u|^{-1/2}$ in the Poisson integral estimate [(10) for unequal disks](shrinking-layers-with-unequal-disks.md). The first two bounds control respectively the loss along a path and the change in the exponential weight used below.

## 2. Paths and comparison

By doubling from fixed depth we have the receiving estimate
$$
                 |v_n|/h_n\le C |y|^{-P}\qquad(y\le-6\rho(x))    \tag{7}
$$
near the circle. In fact disks of a small fixed fraction of the depth stay clear with fourfold enlargements, by the material bound and the Lipschitz estimate. The same descent along the ray works at every greater depth in this strip. From (5), $h_n\le\rho^M$ for every fixed $M$ for large $n$. The variable scale proof, [Section 2](shrinking-layers-with-unequal-disks.md), now gives
$$
          |v_n(x,y)-v(x,y)|\le C\rho(x)+o(1)y
$$
for small $y\ge0$. Its proof uses (7), the strip bound, the zero trace on material, the Poisson estimate checked above, and slow variation of $\rho$ on fixed multiples of $\rho$. In particular
$$
                    v_n(x,y)\ge\gamma y\quad(y\ge D_0\rho(x))     \tag{8}
$$
near the circle for some fixed $D_0\ge 8$ and $\gamma>0$ on compact parts of the interval.

Call a marked center selected if $\rho(x_i)=s_i$. At such a center set $r=s_i$ and $D=2D_0$. In the rectangle
$$
      |x-x_i|\le K^2rL(r),\qquad -16r\le y\le 2Dr
$$
the top data are positive and on the bottom $|v_n|\le C h_n r^{-P}\le\exp(-K L(r)/2)$ for large $n$, by (5), (7) and slow variation. On the middle half of its horizontal range,
$$
                          (-v_n)_+\le\exp(-K L(r)/4).              \tag{9}
$$
Indeed apply the cosine and exponential barrier from [(9) of the interval proof](a-finite-number-of-pieces-in-a-thin-layer.md) with scale $r$. The lateral contribution is bounded by $C\exp(-\lambda K^2 L(r)/4)$ for fixed $\lambda>0$. This proves (9) uniformly.

Use the two Jordan domains over the projection of the selected component from Section 1 of the interval proof. In that construction the parameter $s$ is now $r$, since the component itself lies within height $r$, and its entire width is at most $r$. No other component enters the projection interior. Both parameter arc lengths $l$ at the two faces satisfy
$$
                    \log^+(1/l)\le C_D(1+r/w_i)\le C_D' L(r),    \tag{10}
$$
by the rectangle bound there. The upper path has positive sign all the way to the material. Indeed the central value is at least $\gamma D r$ by (8), while the negative Poisson contribution divided by $1-|z|$ in the unit disk is at most
$$
                 C\max(1,l^{-2})\exp(-K L(r)/4)=o(r)
$$
by (9), (10) and $L(r)\ge r^{-1/2}$. The same small Green comparison applies, the area of the physical rectangle tending uniformly to zero. On the lower path the disk doubling argument there gives
$$
                      |v_n|/h_n\le \exp(C_1 L(r))                \tag{11}
$$
with fixed $C_1$ by (10) and the power bound of that argument. The latter uses only a central parameter disk mapping into $Y=-y>6r$ with (7) valid. To ensure this even with the varying scale, take that disk small enough that $Y>7r$, using Harnack on $Y+2r$ with center $8r$.

Join the two paths in the material and extend at the center line to the boundaries of
$$
                  -20\rho(x)\le y\le 3D\rho(x).                   \tag{12}
$$
The original paths are within these bounds by slow variation. The added vertical portions satisfy (7) and (8). Write $u_n=(-v_n/h_n)_+$. On this crossing of (12),
$$
                     e^{-K L(\rho(x))}u_n\le C                    \tag{13}
$$
by (6) and (11). For an auxiliary solution that has (7) and (11) on the original lower path we get the same conclusion, since (8)–(10) on its upper side do not require doubling. The constant $D$ can be increased for the upper path independently of the lower path.

## 3. From path bounds to trace signs

Every point of the angular interval is within $T(S)=o(1)$ of a selected center or itself satisfies $\rho=q$. Indeed if the floor in (4) does not attain the maximum, a maximizing center must be selected by the triangle inequality. At a point with $\rho=q$ the whole vertical crossing satisfies (13) by the fixed strip bound and $e^{-K L(q)}=h_n$. We can therefore bracket any compact subinterval by two crossings inside a slightly larger interval of the same strict sign.

We first show (13) everywhere in (12) between the crossings. It holds on the lower and upper edges by (7), (8). If the maximum $Q_n$ of the left hand side were unbounded, take a point attaining it with horizontal coordinate $x_0$, set $r=\rho(x_0)$ and consider a box of horizontal half-width $H r$ about $x_0$ for fixed large $H$. With heights divided by $r$ the part of (12) in the box lies between $-21$ and $4D$ for large $n$. By (6),
$$
                    e^{-K L(r)} u_n/Q_n
$$
is at most two on the artificial sides and tends uniformly to zero on the actual edges and crossings. Compare with the cosine and exponential barrier as in (9), now for this last function in the scaled box. Its value on the center line is at most $C(o(1)+e^{-\lambda H/2})$ with $\lambda>0$ and $C$ independent of $H$. For large fixed $H$ this contradicts its value one. The comparison is legitimate on the parts between the crossings, as in Section 2 of the interval proof. This establishes (13).

The exponential estimate is sufficient because its logarithm has a small integral **over the shrinking range of possible heights**. For a fixed small strip on a smaller interval, (7), (8), (12) and (13) give for $y\ne0$
$$
 \begin{aligned}
       \log^+ u_n(x,y)&\le F_n(|y|),\\
       F_n(t)&=C_2+P\log^+(1/t)+
                 {\bf1}_{t\le C_3S}\,K L(t/C_3),\qquad C_3=20+3D .
 \end{aligned}                                                     \tag{14}
$$
Use the convention $\log^+0=0$. The last term is decreasing until the cutoff and has integral $C_3 T(S)/K^2=o(1)$. The other terms are integrable near zero, independently of $n$.

Here is the mean value argument with this changing bound. On $0<t<t_0$ let $b_n(v)$ be the length of $\{t:F_n(t)>v\}$. At a point where $u_n=m$ is large, average on a disk of radius $64 b_n(\log(m/4))$. This radius is positive, taking $P\ge1$. Where values above $m/4$ are allowed, the vertical coordinate lies in a strip of half-width $b_n(\log(m/4))$ by monotonicity. Thus that portion has area less than one eighth of the disk. As in the interval proof the supremum on the disk must exceed $2m$ when the disk is sufficiently small, since $\Delta u_n\ge -V u_n$. For $v=\log(m/4)$ the total distance in iterating such increases is bounded by
$$
        64\left(b_n(v)+\frac1{\log 2}\int_v^\infty b_n(t)\,dt\right)
           =64\left(b_n(v)+\frac1{\log 2}
                       \int_0^{t_0}(F_n(t)-v)_+\,dt\right).         \tag{15}
$$
If $m\to\infty$ with $n$, this tends to zero by (14), using the integral bound also to estimate $b_n(v)$. Thus starting on a smaller compact neighborhood one could iterate indefinitely within the larger neighborhood, impossible for each fixed continuous field. This proves uniform local boundedness of $u_n$.

By (8), $u_n$ tends to zero above the line at every fixed positive depth. Averaging at points approaching any point of the line now gives zero upper limit exactly as in [(11) of the interval proof](a-finite-number-of-pieces-in-a-thin-layer.md). In particular the limiting receiving trace is nonnegative where continuous. Reverse signs for $d<0$.

This proves the same local comparisons everywhere that Section 4 of the interval proof used under its dense projection assumption. In the two-variable reciprocity step there, the auxiliary sector tests are bounded in modulus by $C_\phi(v_n+C h_n\cos(C_2 y))$ after the sign choice. By (7) and (11) they and their differences with fixed multiples of the measured solution inherit precisely the two needed receiving bounds with the same $\rho,K$. The constants can change, since $K\to\infty$. Thus that step, including the distributional traces on the moving circles, applies here. For clarity, the polynomial bound on the entire moving clear side used for those traces is obtained directly from doubling down to distance from the edge $|X|=c\pm\epsilon_n$ as in [(14) of the unequal disk proof](shrinking-layers-with-unequal-disks.md), independently of (14) above.

Consequently for nonopposite directions all real projections of the two small rows in Section 3 of the interval proof give $p_1G_2-p_2G_1=0$ everywhere, contradicting its (13). For opposite incidence at orders 1 and 20, Section 4 of that proof gives exterior independence using the comparison in reverse, then the same local identity and the reciprocal trace equation there, a contradiction by the opposite-wave Fourier calculation. This proves the assertion under (2).

## 4. A component whose width does not go to zero

We include a separate argument, requiring no condition on the height relative to width. Suppose along a subsequence there is a component whose projection has interior free of other projections and whose width tends to $w_*>0$. Take it to be a proper interval for each $n$, and pass to converging midpoints. The limiting width may be the whole circumference. Use local logarithmic coordinates centered at these midpoints, cutting the angular variable outside the open projection.

We claim that on either side, a sequence of real fields with uniform fluid disk doubling and compact convergence to a solution **smooth up to the limiting circle** must have limiting trace zero on some open arc. The fields vanish on material, but need no uniform bound in the layer.

Use $Y$ pointing into the given side. Take the Jordan domain of Section 1 of the interval proof over the whole projected width, now with top at a fixed small $Y=2l_0$ and base point at $Y=l_0$ on the central vertical. Its bottom material arc lies within $|Y|\le 2\epsilon_n$. The normalized disk maps $f_n$ with positive derivative at zero converge on compact subsets to the disk map $f$ onto the open rectangle
$$
                    |x|<w_*/2,\qquad 0<Y<2l_0 .
$$
Indeed the domains contain every compact subset of the rectangle eventually and are in arbitrarily small enlargements of it. Boundedness and a fixed interior ball give subsequential compactness of the maps and inverses by normal families, with nonzero derivatives at the base points by Schwarz's lemma in the two directions. Local inversion then gives inverse limits, with normalization fixing the map.

The parameter arcs of material contain a common open subarc after extraction. This follows from the rectangle comparison (5) there with $\pi D s/w$ replaced by $\pi l_0/w$ and denominator argument $\pi(2l_0+4\epsilon_n)/w$. On a smaller such arc the pulled-back fields are uniformly bounded up to the circle. Indeed start with compact convergence near the base point. Use the same parameter power estimate and weighted maximum as for (7) of the interval proof. The Green error can be made smaller than $1/32$ by choosing $l_0$ small, since the area in logarithmic coordinates is bounded by $2\pi c(2l_0+4\epsilon_n)$. This bound suffices for that argument. On a still smaller arc the fields converge to zero towards the boundary uniformly in $n$ for large $n$. One can flatten the parameter circle by a local Möbius map. On a half-disk of radius $r$ with zero diameter data, the supremum on the concentric half-disk of radius $\tau r$ is at most $(C\tau+1/32)$ times the larger supremum by the harmonic measure of the semicircle and the Green estimate. Take $\tau$ small and iterate, as in [Section 2 of the circle domain proof](bounded-component-count-near-a-four-mode-annulus.md).

The limit map carries this arc to the bottom of the rectangle. Indeed $Y\circ f_n$ is harmonic, uniformly bounded and at most $2\epsilon_n$ in absolute value on the arc. The same half-disk comparison gives $Y\circ f=0$ on it. Boundary correspondence for the limiting rectangle now gives an open bottom interval. The smooth physical limit has zero trace on that interval, proving the claim.

In the opposite case, any real dependence of the four exterior limits would give a standing wave as a limit on the exterior side by the argument in Section 4 of the interval proof. Its real approximants have uniform doubling by their nonzero far exterior limit. A nonzero standing wave cannot vanish on a circular arc, so the exterior limits are independent. In the nonopposite case this already follows from the incident parts. For every unit coefficient sequence we therefore have sequential doubling after extraction.

Choose a gap-orthonormal basis of real fields for the smaller configuration. There are $2N$ rows, including four in the two-direction case, by [the independence argument](two-prescribed-eigenspaces.md). Unit coefficient normalization in the incident basis prior to gap rescaling gives the doubling estimate just proved for each row. By gap compactness and propagation on $a<|X|<c$, the limits are orthonormal members of the limiting gap eigenspace, continued radially, exactly as in Section 3 of the interval proof. Apply the claim on the inner side to each row. Each trace vanishes on an interval, hence identically by its finite trigonometric expansion. This gives $2N\le t$, impossible. At the annulus of orders 1 and 20 one has $t\le2$ by [the radial calculation](no-third-circle.md). This treats the remaining subsequences and proves the theorem.

**Experiment.** For $j=m,\ldots,2m-1$ take $s$ equal to $0.51,0.75,1$ times $2^{-j}$. The script integrates the maximum term in (3) using its formula between consecutive sizes. Here is that integral for three choices of width.

| Width | $m=16$ | $m=32$ | $m=64$ | $m=128$ |
| --- | ---: | ---: | ---: | ---: |
| $s^{1.75}$ | 0.28343 | 0.01834 | 0.0000718 | $1.10\cdot10^{-9}$ |
| $s^2 j^2$ | 0.02617 | 0.01149 | 0.00536 | 0.00258 |
| $s^2 j$ | 0.54908 | 0.49461 | 0.46831 | 0.45539 |

In the last row $\max_i s_i^2/w_i=1/m\to0$ but the sum in (2) tends to $\log 2$. The integral does not tend to zero either. On the disjoint ranges $[2^{-j-1},2^{-j}]$ the piece at $s=2^{-j}$ contributes at least $1/(2j)$ to the integral. Thus using only the worst ratio across all scales fails for this argument. Repeating every piece eleven times leaves both numerical quantities unchanged.

**What worked.** A single global layer width can overestimate the cost of crossing small pieces by arbitrarily large factors. The function (3) measures that cost on each scale. The integral in (15) counts all possible increases in the negative part, and (2) makes the additional distance tend to zero. Neither the number of pieces per scale nor the number of scales enters separately.

**What remains.** If (2) fails, the integral in (15) need not tend to zero by this estimate. Overlapping angular projections can also put different components on the two sides of a crossing. The theorem uses the disk limits in (1) of the interval proof and does not settle the unrestricted prescribed problem. The [checks](check_variable_angular_scales.py) test the scale and integral estimates.

# Hausdorff neighborhoods and instability of volume within an open uniqueness class

Work with bounded nonempty closed sound-soft solids with $C^2$ boundary and connected exterior in $\mathbb R^n$, $n\ge2$. Fix $B>0$. Call a solid identifying on the band if each prescribed plane wave separately, at every $0<k\le B$, identifies the solid against every admissible competitor by its full complex far field. Write $F_D(k,\hat x,d)$ for the far field.

**Theorem 1.** For Hausdorff distance $d_H$ on the filled solids, there is an open dense class identifying on the band. This holds without a component bound, and also in the separate space with any fixed number of components.

**Theorem 2.** Let $\mathcal U_B$ denote the interior of the solids identifying on the band for the stronger metric
$$
                      d_H(D,K)+|D\mathbin{\triangle}K|.             \tag{1}
$$
For every admissible $D$, every measurable $0\le f\le1$ on $D$ and every sequence $B_j\to\infty$ with $B_j\ge B$, there exist solids $A_j\in\mathcal U_{B_j}\subset\mathcal U_B$ strictly inside $D$ with the **same number of components** such that
$$
  \begin{aligned}
        d_H(A_j,D)&\to0,\qquad
        \mathbf1_{A_j}\ \overset{*}{\rightharpoonup}\ f\mathbf1_D
                          \quad\text{in }L^\infty,\\
     \sup_{\substack{a\le k\le b\\\hat x,d\in S^{n-1}}}
        |F_{A_j}(k,\hat x,d)-F_D(k,\hat x,d)|&\to0
                    \qquad (0<a<b<\infty).
  \end{aligned}                                                     \tag{2}
$$
Here $f\mathbf1_D$ means zero extension. In dimension two $A_j$ can also be taken in the relative Hausdorff interior for the fixed component count at the indicated frequencies.

**Corollary.** Even on $\mathcal U_B$ with any fixed component count, recovering the volume from either one or two prescribed full patterns at frequencies on the band is nowhere continuous in the uniform data norm. This remains true given the entire kernel in (2) with locally uniform convergence at positive frequencies. Indeed choose any $D$ in that class and $f=0$. Every volume is uniquely defined by the data on this class. The volumes along (2) tend to zero while $|D|>0$. For $D$ outside the class (2) still holds but this inverse-map claim makes no assumption about the uniqueness of its data.

The two constructions serve different purposes. Theorem 1 for unbounded component counts uses sets of low capacity. In (2) the limit with $f=0$ still scatters like $D$.

## 1. Small capacity with unrestricted Hausdorff perturbations

We use the one-sided [planar](../scratchpad/planar-nicholson-radius.md) and [higher-dimensional](../scratchpad/uniform-soft-capacitary-radius.md) capacity estimates. A capacity radius strictly below $1/(80 B)$ suffices. The radii here are normalized to agree with the ordinary radius on balls. It is enough to construct, within any prescribed Hausdorff tolerance, a solid whose entire sufficiently small closed neighborhood has capacity radius below that threshold. Any true solid in the resulting Hausdorff ball then qualifies by monotonicity.

Choose a finite net of distinct interior points approximating $D$ in Hausdorff distance. With unrestricted component count, take very small disjoint closed balls about the points, still inside $D$. For $n\ge3$ the Newtonian capacity of the union with radii increased to $t$ is bounded above by $N(n-2)|S^{n-1}|t^{n-2}$ by subadditivity, where $N$ is the number of points. For $n=2$ let $L$ bound all distances in the union, taking $L\ge1$. A probability measure on it with masses $p_i$ in the disks has logarithmic energy at least
$$
                  \log(1/L)+\sum_i p_i^2\log(L/(2t))
                  \ \ge\ \log(1/L)+N^{-1}\log(L/(2t)).
$$
Use the kernel $\log(1/|x-y|)$ and take $2t<L$. Thus the logarithmic capacity is at most $L(2t/L)^{1/N}$. First choose $t$ small enough and then choose the actual solid with radii $t/2$. Both bounds allow all solids in a sufficiently small Hausdorff neighborhood.

For fixed component count in $n\ge3$, take a net in each component of $D$. Join the points inside their respective open components by embedded finite trees of piecewise smooth arcs. Such trees can be built by simple polygonal paths to the current tree stopped at first contact, subdividing edges at the contact points. Choose thin smooth solid neighborhoods of the trees inside the original components. These are balls with protrusions joined along a tree, with connected exterior by the [tube construction](open-dense-one-wave-identification-on-any-bounded-band.md#3-dense-references-with-the-original-number-of-components). In particular take small balls around vertices joined by thin tubes on edges and round the junctions. A finite union of these trees has neighborhoods of arbitrarily small Newtonian capacity. Indeed its $s$-neighborhood has volume $O(s^{n-1})$. Use a cutoff equal to one within distance $t^2$, zero beyond $t$ and affine in log distance in between. Summing the Dirichlet integral on dyadic distance ranges gives $O(1/|\log t|)$ for $n\ge3$. Thus one can place the solid strictly within the inner neighborhood leaving room for a Hausdorff perturbation as above. The planar assertion with fixed component count is already part of the [band theorem](open-dense-one-wave-identification-on-any-bounded-band.md#2-comparison-of-distances), which gives a stronger approximation in that case.

## 2. Control of volume and scattering together

We adapt the [prescribed density construction](../scratchpad/soft-dense-unique-microstructures.md) so that every approximation is interior to a class identified on a whole frequency band. Work with a sequence of grids of side $t\downarrow0$, $t<1/2$. Retain the closed cubes $C$ strictly inside $\operatorname{int}D$. Replace their prescribed volume fractions $\operatorname{avg}_C f$ by the closest numbers in $[t,1-t]$. Inside each cube place a smooth convex body with exactly the adjusted fraction. This is possible by dilating a rounded cube inside it, choosing the initial fraction greater than $1-t$.

The union approximates $D$ in Hausdorff distance. Its indicators converge weak-* as in (2), since testing first against a continuous function costs at most the modulus of continuity at $\sqrt n\,t$ times $|D|$, the adjustment error $t|D|$ times the supremum norm and a vanishing boundary collar term. Approximation in $L^1$ gives all the tests. As in Section 3 of the band theorem, connect pieces in the same original component by tubes with total added volume as small as desired. Keep these intermediate solids strictly inside $D$ and use volume addition $o(t^n)$.

Use the open dense result for (1) with upper frequency $B_j$ at the $j$-th mesh. Choose $A_j$ with the same number of components as the intermediate solid, strictly inside it, with metric error below $t^{n+2}$. The construction of the dense references in the band theorem permits this choice and gives the additional planar relative interior assertion. Indeed those references have neighborhoods for (1) with unrestricted count as well as Hausdorff neighborhoods within any fixed planar count bound. Although this last perturbation can make additional cuts, in each retained cube the final fraction is at least $t-t^2\ge t/2$. Neither convergence of the indicators nor Hausdorff convergence is affected.

For any function $w\in H^1(C)$ zero on the final solid,
$$
                  \int_C |w|^2\le\frac{2t}{\pi^2}
                                            \int_C|\nabla w|^2.     \tag{3}
$$
In fact the squared mean times $|C|$ is at most $(1-t/2)\int_C|w|^2$ by Cauchy–Schwarz. Apply the mean-zero Poincaré inequality with constant $t^2/\pi^2$ to the variance. Thus every locally weak $H^1$ limit of the zero-extended fields vanishes in $\operatorname{int}D$, by summing (3) on cubes covering each interior compact set.

To verify the last assertion of (2), take arbitrary converging parameters $k_j\to k\in[a,b]$ and $d_j\to d$. With unit incidences the total fields are bounded in local $H^1$. Otherwise normalize by a divergent $H^1$ norm on a fixed ball containing $D$ with a margin. Estimates on a fixed outer annulus and the outgoing representation bound the normalized fields on larger balls. Take weak local $H^1$ and strong local $L^2$ limits. Equation (3) gives zero inside $D$, hence zero trace. Outside $D$ the limit solves the free equation with zero incident part and outgoing condition by the same representation, so is also zero. The cutoff identity
$$
     \int|\nabla(\chi U_j)|^2
                        =\int(k_j^2\chi^2+|\nabla\chi|^2)|U_j|^2
$$
for real compactly supported $\chi$ equal to one on the normalization ball contradicts normalization. With bounded norms, the same proof gives the unique physical solution for $D$ with the limiting incident. Convergence of both Cauchy data on the outer sphere by interior estimates yields convergence of far fields uniformly in observation angle. Compactness of the parameter set and ordinary continuity for $D$ give (2).

**What worked.** The minimum material fraction in each cube gives a direct field estimate even after the final perturbation into an open uniqueness class. Taking the frequency bounds to infinity along the sequence does not require a uniform neighborhood radius.

**What remains.** No two distinct solids here have exactly equal full data on the band. The estimates preclude deducing exact uniqueness or volume control for a given pair by sending a data tolerance to zero without additional compactness. Neither small Hausdorff displacement nor exact individual identifiability gives that missing compactness of the material indicators. The [checks](check_band_density.py) cover the mass adjustment, the cell constant and the capacity bounds.

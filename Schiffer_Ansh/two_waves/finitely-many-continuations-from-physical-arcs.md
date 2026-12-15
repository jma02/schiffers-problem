# Finitely many equations for all continuations from physical zero arcs

Let $D$ be a nonempty bounded planar sound-soft obstacle with $C^2$ boundary and connected exterior $E$. Fix $k>0$ and one plane wave incident from direction $d$. The same results hold for two directions prescribed in advance, including opposite directions. In the latter case use both total fields on the same path throughout.

Write $z=x_1+i x_2$, $w=x_1-i x_2$ and $E^*=\{\bar z:z\in E\}$. Continue the real and imaginary parts of the total field separately as a column $V$ in $E\times E^*$, starting on the physical plane $w=\bar z$. Collect all the complex curve germs on which the entries vanish together, allowing all determinations. Project to $E\times E^*$, discard isolated zeros and separate the local branches at crossings. More precisely, use the normalization of this reduced analytic curve, denoted below by $\mathcal R$. We measure diameters by Euclidean distance in the base $E\times E^*$. A connected component of $\mathcal R$ describes continuation along a curve without switching branches at a crossing.

**Theorem.**

1. For every $\epsilon>0$ only finitely many connected components of $\mathcal R$ have diameter at least $\epsilon$. Along any sequence of distinct components both coordinates approach their respective walls uniformly and the diameters tend to zero.
2. On any one connected component, a finite list of determinations per chart suffices to give every zero germ. The charts can be taken from a single finite cover, including charts reaching the walls in both variables. More precisely the projected changes of determination in (2) below take only finitely many values per chart.
3. Only finitely many components carry the complexifications of physical zero arcs. Consequently one finite choice of lists in part 2 works for **all** continuations starting at such arcs.

In particular, suppose the far fields of $D$ and a second obstacle coincide. On any real analytic arc of the second boundary in $E$ exposed to the unbounded common exterior, Rellich uniqueness and the Dirichlet condition give exactly the physical zeros in part 3. The lists depend on $D,k,d$ (or the two prescribed directions) and the reference charts, independently of the proposed competitor.

A loop can add a field that vanishes on a whole continued curve. Part 2 allows all such changes. It counts the different equations needed **on the curve**, and does not claim that every lifted logarithm is bounded.

## 1. Local equations and compact subsets of one exterior

We give details of the inputs because a local finiteness assertion in the open product alone gives no control at two walls. The [elimination theorem](eliminating-all-component-windings.md) gives a nonzero single-valued holomorphic equation containing all the germs in the open product, and local analyticity of the reduced union. The normalization is proper and finite over compact subsets of that union. By the [one-wave bound](one-wave-up-to-rough-walls.md) both coordinates are bounded throughout $\mathcal R$. Thus a finite cover by small product charts suffices. We use pairs of smaller and larger charts, with the smaller closures contained in the larger charts relative to the closed exteriors. In each coordinate take a disk or a simply connected one-sided patch at a wall, with room to enlarge slightly.

In a chart take a reference determination $V^0$. With one entry of the integer vector $m$ for each retained obstacle component the equations are
$$
 V^0+P_m=0,\qquad P_v=\sum_j v_jP_j,\qquad
 V^0_{zw}=-pV^0,\quad (P_j)_{zw}=-pP_j,\quad p=k^2/4.       \tag{1}
$$
Here $P_j$ is the entire column added by a positive logarithmic turn about component $j$. Discard zero layers. For two waves stack the columns, dropping a component only if both layers are zero. The logarithms in the layer kernel are those of $(z-y)(w-\bar y)$ for source points $y$ on the wall. The jumps are the regular Bessel layers, with a fixed imaginary factor. The reference fields are $C^1$ up to both walls, with the mixed derivative in (1) continuous there. See [the wall regularity argument](../scratchpad2/finite-wall-free-characteristic.md), Section 1, and [the joint determination formulas](two-waves-up-to-rough-walls.md), Section 1.

Two facts about fixed coordinate lines will be useful.

* At fixed $w$ even on its wall, $V^0+P_v$ cannot vanish on a $z$ disk for any fixed real $v$. On continuation to an incident growth ray the incident part has exponential growth in $|z|$, whereas the remaining terms are bounded by $\exp(C\sqrt{1+|z|})$. The layer estimate allows the integrable logarithm at the fixed wall point. The roles can be interchanged.
* For real $v\ne0$, $P_v$ cannot vanish on any coordinate line. In the real quadrature convention, conjugation interchanges $z,w$ with $\bar w,\bar z$ and changes the sign of the imaginary factor. A zero line therefore supplies the transverse zero line as well. Taylor recursion in (1) at their intersection gives $P_v\equiv0$. This contradicts independence of the retained component layers. Indeed for each wave the regular layer identifies the linear combination of the outgoing far amplitudes by the plane wave formula for $J_0$ and uniqueness of the Fourier transform on the circle. If that combination is zero, Rellich uniqueness extends each participating outgoing layer through its own body by the other layers. An entire outgoing solution is zero. Apply this to each wave to get $v=0$.

In both assertions a zero subarc of the wall in the variable coordinate is also impossible, by one-sided uniqueness. For instance extend a zero trace by zero across the arc and apply Morera's theorem. These facts exclude constant coordinates on our curves.

For a connected component $C$ of $\mathcal R$ put
$$
 K_C=\{v\in\mathbb R^s:P_v|_C=0\},\qquad
 \Pi_C=\text{orthogonal projection onto }K_C^\perp,\qquad
 a=\Pi_C m,                                                     \tag{2}
$$
where $s$ is the number of retained components. Along every path on $C$ one can continue a determination carrying the starting zero germ. The identities persist by the identity theorem. Two choices at the same germ differ by an integer vector in $K_C$, by subtraction and the same theorem. Thus within a chart $a$ is well defined and locally constant on $C$, and $V^0+P_a=0$ along the germ.

Use a point $y_j$ strictly inside each retained body for measuring arguments. The period is unchanged from a source on its boundary, since the winding of an exterior loop is constant on the connected body. On the lift carrying a zero germ put
$$
 M=\left|\Pi_C\left(\frac{\Im\log((z-y_j)(w-\bar y_j))}{2\pi}
                    \right)_j\right| .                          \tag{3}
$$
Start the logarithms real on the physical plane. Subtraction as above makes $M$ continuous and single-valued on $C$. Reference arguments are bounded in our finitely many charts. Thus $|M-|a||$ is uniformly bounded and reference changes on overlaps use only finitely many integer vectors.

**Compactness with one free coordinate.** When either coordinate ranges over a compact subset of its open exterior, only finitely many components $C$ occur and only finitely many $a$ occur per chart. Here and below the other coordinate may approach its wall.

To see this take a converging sequence $(z_n,w_n)\to(z_*,w_*)$ with $z_*\in E$ and use a product chart at the limit. First suppose $|a_n|\to\infty$. Divide $V^0+P_{a_n}$ by $|a_n|$ and take a subsequence with limit $P_v$, $|v|=1$. In the bounded case take $a_n\to a_*$, giving the limit $V^0+P_{a_*}$. In either case choose a row nonzero on a small circle about $z_*$ at $w_*$. The same row stays nonzero on the circle for the tail over a common connected fluid patch at $w_*$. Each selected branch inside that circle can be followed to some point over the same fixed interior $w'$ of this patch. Indeed the connected portion of the normalization inside the disk times the patch containing the selected point has fixed $a_n$. Its projection to the patch is proper by the missing circle and properness over interior compact sets. It is open by nonconstancy and hence onto. Over $w'$ in the closed disk there are only finitely many normalized points, by local analyticity and absence of constant coordinates. This excludes unbounded shifts and gives finiteness of the components and shifts by the subsequence argument. Reference changes preserve the conclusion. This is the compact-region argument of [Section 1 of the one-wave bound](one-wave-up-to-rough-walls.md).

## 2. Paths approaching both walls

We prove the following obstruction in one product chart. Work in a smaller closed part of it so all limit points have neighborhoods in the chart. Suppose compact paths on the normalization have projected images $L_n$ of diameter bounded below by a positive number, with both coordinates approaching their walls uniformly. Denote the components and chart shifts by $C_n,a_n$. Suppose either the $C_n$ are pairwise distinct or the $a_n$ are pairwise distinct. Then none of the following cases can occur, even on a subsequence.

* The germs on the paths satisfy one fixed equation $F_n=F=V^0+P_m=0$ with fixed integer $m$.
* $|a_n|\to\infty$. Take $F_n=(V^0+P_{a_n})/|a_n|$.
* $K_{C_n}\ne\{0\}$. Choose $v_n\in K_{C_n}$ of norm one and take $F_n=P_{v_n}$.

In the last two cases we pass to a subsequence so $F_n\to F=P_v$ with $|v|=1$. In all cases the convergence is $C^1$ on closed subpatches up to the walls. Each selected germ satisfies $F_n=0$. It still carries the **original** zero identities (1), which will be needed even if $F_n$ is just a consequence of them.

**A regular pair of wall intervals.** In the Hausdorff metric pass to a limit $L$ of the $L_n$. It is compact, connected, has positive diameter and lies in the product of the two wall arcs. We have $F=0$ on $L$. We will also use small connected subsets of $L$ near a given point. Start the paths at points converging to that point, reverse or restrict their parameter intervals as necessary, and stop on first reaching a small prescribed distance. A subsequential limit of these subpaths is a connected compact subset of $L$ containing the given point and reaching that distance.

Some point of $L$ has $F_z\ne0$ or $F_w\ne0$. Otherwise take such a small connected subset and let $I,J$ be its projections. These are short closed intervals along the walls, possibly singletons. If either is a singleton, vanishing on the other interval contradicts the coordinate-line facts in Section 1. Otherwise on $I\times J$ we have
$$
 \|F_z\|_\infty\le p\,{\rm length}(J)\|F\|_\infty,\qquad
 \|F_w\|_\infty\le p\,{\rm length}(I)\|F\|_\infty.
$$
Indeed at each $z\in I$ there is a point over it with $F_z=0$. Integrate $F_{zw}=-pF$ along $J$, using continuity from the fluid. Use the other projection for the second inequality. Starting at any zero and integrating along the two intervals gives
$$
 \|F\|_\infty\le 2p\,{\rm length}(I)\,{\rm length}(J)\|F\|_\infty .
$$
For short enough intervals this would give zero on the product, again impossible.

Interchange coordinates if needed and take a row with nonzero $w$ derivative. Near the regular point its zero set is a graph $w=f(z)$, and the corresponding graphs for $F_n$ are $w=f_n(z)$ with $f_n\to f$ in $C^1$ on a common smaller disk. Here one first extends the functions in $C^1$ across the sides and applies the real implicit function theorem. In a flattened coordinate $t\ge0$ one can use $3u(-t)-2u(-2t)$ on $t<0$, successively in both variables. The real derivative in $w$ at the point is invertible because it is complex multiplication by a nonzero number. In the case of an entire limit take the actual holomorphic limit on the full box when extending. More explicitly, extend only $V^0$ in the scaled expressions and keep all the $P$ terms entire. For the fixed equation take identical extensions for every $n$.

Take a small connected subset of $L$ in this box as above. Its $z$ projection is a nondegenerate interval and $f$ maps that interval to the other wall. The map is nonconstant on every subinterval by Section 1. At the paired points its real derivative is complex linear by the Cauchy–Riemann equations up to the boundary. On some shorter open interval it is nonzero. We can shrink about any interior pair there. Each such pair is a limit of points of $L_n$.

**Which side is fluid?** Choose signed distances $\rho_1,\rho_2$ positive in the respective fluids. The derivative of $\rho_2(f(z))$ in the first inward fluid normal direction is nonzero along this shorter interval. Indeed the derivative of $f$ is conformal and takes tangents to tangents. On a small box the normal derivative for $f_n$ thus has one strict sign, bounded away from zero. Use the straight normals in a tubular neighborhood of the first wall.

Take points of $L_n$ tending to an interior pair. If the sign is positive, move $z$ a fixed small distance along its inward fluid normal. Both coordinates remain in the fluid along $(z,f_n(z))$. In the fluid the scalar equation defining $f_n$ is holomorphic and simple in $w$. The selected zero germ is an open part of this graph. Hence the original identities (1) persist along the segment by the identity theorem, even when the graph was obtained using $P_{v_n}$ alone. The continuation stays on $C_n$ with the same $a_n$. The endpoints now have first coordinates in a fixed compact subset of $E$. This contradicts the compactness assertion of Section 1.

Suppose the sign is negative. The limit graph sends the first fluid strictly outside the second fluid locally, since $\rho_2(f(z))=0$ along the wall interval. For the fixed equation $f_n=f$, already a contradiction. In the other two cases $f$ is holomorphic across the walls. We explain why this also leaves no room for the selected paths.

Move from the selected interior points along the normals **back to** the first wall. The second signed distance increases, so the same continuation argument gives a path of actual joint zeros ending with $z$ on the wall interval and $w$ strictly in its fluid. No positive lower bound uniform in $n$ on this last distance is needed. Apply the [one-free-coordinate wall theorem](../scratchpad2/finite-wall-free-characteristic.md) to just one measured wave. Every relative neighborhood of this landing point in the first wall contains a real analytic open subarc. Choose one strictly within the paired interval. Its image under $f$ is an analytic open subarc of the second wall because $f$ is holomorphic with nonzero derivative there.

Fix a pair in these two analytic subarcs. On a full neighborhood of this pair there is a **nonzero holomorphic equation** $H=0$ containing all the arriving zero germs in the fluid. To justify this local use of the [elimination theorem](eliminating-all-component-windings.md), the physical solution extends across each of the two real analytic Dirichlet patches by analytic boundary regularity. Move the integration wall slightly inward just there, using smooth displacements supported in those patches. Green's formula gives the same fields on the original exterior, now represented by layers on the displaced boundary. If the patches overlap, use a single displacement positive near both points. The reference determinations therefore extend holomorphically to a full product neighborhood. So do the reference logarithms based inside the bodies and the entire jumps. In constructing the elimination equation we use the points $y_j$ of (3) from the outset, since only the periods of the logarithms enter the construction. The nonzero equation of Section 2 of that proof is formed from finitely many derivatives and these logarithms by polynomial operations, hence extends and is still a nonzero germ by the identity theorem. One can use the equation for the first wave alone.

Write the fixed pair as $(z_0,w_0)$. The graphs $f_n$ extend holomorphically over a common disk about $z_0$ for large $n$. Indeed in the last two cases their defining rows now converge holomorphically on a full box to the row of $P_v$ with simple $w$ derivative. The local holomorphic implicit graphs agree with $f_n$ at nearby fluid points with both coordinates in the fluid, by uniqueness of the local root. Denote the extended graphs by $g_n$. They converge to $f$. There are such fluid germs for every sufficiently large $n$ because the chosen pair belongs to $L$. Thus $H(z,g_n(z))=0$ throughout that disk by the identity theorem.

Only finitely many holomorphic graphs in a sufficiently small common box can satisfy this last identity. Divide out the largest power of $z-z_0$ from $H$, so its restriction at $z_0$ is nontrivial in $w$. Choose a small zero-free circle about $w_0$ for that restriction. After shrinking the $z$ disk, the number of roots inside the circle is uniformly bounded by the argument principle and all the $g_n$ in the tail stay inside. More distinct graphs than this bound would have distinct values at some common $z$, since coincidences between finitely many distinct holomorphic functions are isolated. This is impossible. A subsequence of the $g_n$ therefore equals $f$ identically, contradicting the negative sign at the nearby fluid points. This proves the obstruction.

## 3. Proof of the theorem

Suppose there are distinct $C_n$ of diameter at least $\epsilon$. By Section 1 their images approach both walls uniformly. Choose a point on each, passing to a subsequence converging in a smaller chart. On each component join that point to one at projected distance at least $\epsilon/3$ by a path, possible by connectedness of the Riemann surface. Stop at the first exit from a ball of fixed sufficiently small radius about the starting point. The stopped images stay in a closed subpatch of a single larger chart. The projected shift is constant along each stopped path. If infinitely many $K_{C_n}$ are nonzero, the third case of Section 2 applies. Otherwise $a_n=m_n$ is integral in the tail. Either its norm tends to infinity on a subsequence or a subsequence is constant. Both are excluded by Section 2. This proves part 1.

Now fix $C$ and suppose infinitely many distinct chart shifts occur. Pass to a convergent sequence of base points with distinct shifts, working in a larger chart about the limit. The shifts remain distinct after selection of a subsequence since chart transitions take only finitely many values. The limit lies on both walls by Section 1. Join the points on $C$ to a fixed base point of $C$. Again stop at a small fixed radius in the larger chart, possible since the base point lies in the open product. On the stopped paths both coordinates must tend uniformly to their walls. Otherwise infinitely many distinct shifts would occur with one coordinate in a fixed compact subset of its exterior. When $K_C\ne\{0\}$ use the third case of Section 2. When $K_C=\{0\}$ the shifts are distinct integer vectors so their norms tend to infinity. This too is impossible.

For each attained value of $a$ choose an actual integer representative $m$ from one such determination on $C$ in the chart. At every other germ with that $a$, the difference of representatives lies in $K_C$, so the chosen representative supplies exactly the required zero identity. This proves part 2. In particular $M$ in (3) is bounded on $C$, even though the projection of the full integer lattice onto $K_C^\perp$ need not be discrete.

For part 3 the physical zeros are bounded since the incident wave has modulus one and the scattered wave tends to zero. In the interior the zero set of the first real row is locally a finite union of real analytic arcs. This follows by expanding at a zero, using the nonzero leading homogeneous harmonic polynomial and its simple angular roots. Use those roots on small circles and the implicit function theorem after dividing by the leading radial power.

For a point on a wall take a conformal half-disk coordinate $\tau$ centered there, with diameter on the wall. For the first real row $u$ the [finite-order estimate (2)](finite-partners-at-a-simple-remote-zero.md) gives
$$
 \partial_\tau u=h c\,\tau^{h-1}+o(|\tau|^{h-1}),
       \qquad h\ge1,\qquad c\in i\mathbb R\setminus\{0\}.
$$
The estimate is uniform up to the diameter. Integration in radius and differentiation in angle give
$$
 r^{-h}u(r e^{i\theta})\longrightarrow 2\Re(c e^{ih\theta})
                  \quad\text{in }C^1([0,\pi])
$$
after choosing the upper half-disk. The limiting angular zeros are simple. The two endpoint zeros are already on the wall. Thus in the open half-disk, for small $r>0$, precisely $h-1$ regular arcs occur, each a graph in $r$. The first real row is nontrivial by its incident asymptotics. On each such arc an open physical zero interval for all rows forces all of them to vanish along the arc by real analyticity inside the fluid. Each regular arc with this property lies on just one connected component of the normalization by continuation. A finite cover of the bounded closed region in question, separating the finitely many local arcs also at interior crossings, proves part 3.

**Additional consequence.** If $K_C\ne\{0\}$ the number of partners on this particular component is uniformly bounded, even when both coordinates approach the walls. Indeed choose one nonzero $v\in K_C$. At any limiting pair, some row of the entire $P_v$ is nontrivial in the variable coordinate with the other coordinate fixed. A small isolating circle and the argument principle give a local bound uniform in the fixed coordinate. Use a finite cover of the compact closure of the image.

**What remains.** The argument does not rule out infinitely many components shrinking into pairs of wall points. They cannot all arise from physical zero arcs. More importantly for two prescribed directions, even one continued physical curve satisfying a single choice of equations can still pass these tests. The proof gives no contradiction from that curve alone.

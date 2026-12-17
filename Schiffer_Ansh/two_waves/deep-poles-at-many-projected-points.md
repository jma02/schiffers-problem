# Deep poles at many projected points

Fix the exterior $G$ of $m\ge3$ disjoint closed disks with infinity included. On its compact double $Z$ fix **any finite set** $B$ of points in the open halves away from their infinities, invariant under conjugate exchange of halves. Also fix integers $N,r\ge1$. Use the trees from [the shared projection result](several-poles-over-the-same-point.md) for the points of $B$. The depth of a marked vertex is the length of its reduced word.

**Theorem.** There is $d_0$ depending only on $G,B,N,r$ with the following property. Let $f$ be rational, injective and regular on the closed exterior, $f(z)=az+O(1)$ at infinity, $a\ne0$. Suppose the finite poles of $f$ and its conjugate map, counted together, number at most $N$, have orders at most $r$, lie in open reflected tiles, project into $B$, and all have depth at least $d_0$. Then the obstacle with exterior $f(G)$ is determined against any bounded sound-soft $C^2$ competitor with connected exterior by **any two nonparallel prescribed plane waves at every $k>0$**.

Neither distinct projections nor nonadjacent marks are needed. To get examples, choose finitely many ordinary finite exterior parameters and take their images by sufficiently long reduced words of even length. Use those points as poles, with any fixed positive orders, and add the resulting principal parts with small nonzero coefficients to the identity. As in [the limit set examples](poles-on-the-reflection-limit-set.md), the exterior Lipschitz bound for this perturbation can be made less than one for each fixed configuration. The projected points and their conjugates can be kept fixed while the depths increase.

The issue is to estimate visits to a prescribed tile **from a puncture**. Counting every pair of times as in (2) of the limit set proof would lose a power of the cutoff and would not work here.

## 1. Counting lifted punctures from a compact base

Delete $B,p_z,p_w$ from $Z$, including any unused points of $B$. Give the resulting surface its hyperbolic metric. Choose disjoint small standard cusp neighborhoods off the seams. In the universal covering disk each lift of a cusp neighborhood is a horoball. In upper half-plane coordinates sending its ideal point to infinity, normalize the stabilizer to translation by 1 and the horoball to $\Im z>Y$, with $Y$ fixed for that end. Its height function on the **whole disk** is the positive harmonic function $\Im z$ in these coordinates. Inside the horoball the usual log height in a reciprocal local parameter is $2\pi\Im z+O(1)$.

Fix a point $b$ of the disk projecting into the compact complement of the open cusp neighborhoods. For a chosen puncture consider all its lifted horoballs within hyperbolic distance $R$ of $b$. Read the geodesic from the ideal point of a lift **toward** $b$, recording the walk in the reflected tree with root at that puncture. Fix a vertex at depth $d$. Then
$$
      \sum_{\text{lifts whose walk visits the vertex}}
                        \operatorname{height}_{\rm lift}(b)
                     \ \le\ C(1+R)q^d,\qquad 0<q<1.                      \tag{1}
$$
Here and throughout (1) the sum is restricted by distance $R$. Constants depend only on the fixed punctured surface and its tiling. Without the visit restriction the bound is $C(1+R)$.

To prove this, fix a model lift at infinity. For each lift in the sum transport $b$ by a deck transformation identifying that lift with the model, choosing the translate $x+iy$ with $0\le x<1$. The resulting orbit points are distinct and uniformly hyperbolically separated since the base projects into the compact part. We have $Y e^{-R}\le y\le Y$. In a band $u/2<y\le u$ the intervals $[x-y,x+y]$ have bounded overlap by separation, for the centers with heights in that band. This already gives the unrestricted estimate by summing $O(1+R)$ dyadic bands.

For a visit, the vertical ray from infinity to $x+iy$ contains a point $x+ih$ in the specified tile with $y\le h\le Y$. The target is in the tree obtained by unfolding the model lift. The deck identification preserves the labels and the indicated root. We claim that the union of intervals $[x-h,x+h]$ for the visits has length at most $C q^d$. It suffices to consider a finite family. Select disjoint intervals in decreasing order of length. Their triples cover the union.

Write $z_j=x_j+ih_j$ for the selected points and let $b_0=i(2Y+2)$. Take hyperbolic disks of fixed small radius about $z_j$. Their images in the reflected tree lie in a fixed-radius tree ball about the target by the collar estimate of Section 1 of the limit set proof. For the disk of radius chosen sufficiently small these disks avoid $b_0$. Dirichlet mass from $b_0$ of reaching their union before an outer exhaustion boundary is at most $Cq^d$ by the return barrier in that section, since $b_0$ is in the root tile and there are boundedly many nearby tiles. The same estimate applies to an exhaustion of the half-plane cut at those disks.

For a lower bound use the half-plane Green functions
$$
                G_j(z)=\log\left|\frac{z-\bar z_j}{z-z_j}\right| .
$$
Outside the small disk at $z_j$, this is bounded above by $C\,\Im z\,h_j/|z-\bar z_j|^2$, by the hyperbolic distance formula or by taking the logarithm of $1+4\Im z\,h_j/|z-z_j|^2$ and dividing by two. This bound is at most a fixed multiple of the Poisson integral of the selected interval, by bounding the Poisson denominator above on that interval. Hence the sum of the Green functions outside the union is bounded by a constant by disjointness. It tends to zero at the ideal boundary for this finite family. At $b_0$ the sum is at least $c\sum h_j$ since $0\le x_j\le1$ and $h_j\le Y$. The maximum principle in the cut exhaustion therefore gives $\sum h_j\le C q^d$, proving the claim. In each dyadic band the smaller intervals of radii $y$ have bounded overlap and are contained in this union. The sum of their radii is at most $C q^d$ in each band. This proves (1).

## 2. Allowing the initial point of the zero curve to vary

Suppose a real common zero arc off the walls is reached on an original or first reflected determination. Use the parameter disk of [the derivative-free proof](two-nonparallel-waves-without-a-derivative-test.md) and its two disk projections. Work first with one of these, denoted by $\xi$, and put $b_*=\xi(0)$. Here the fixed accesses from the original field anchor to $b_*$ may depend on the arc. Write $H$ for the large log height cutoff and fix $K>1$.

Call a lift over a point of $B$ bad at this scale if within distance $K H$ of $b_*$ and **no** access from the field anchor to its cutoff horocycle, of cylindrical length and crossing count at most $H^{10}$, has a reverse walk avoiding every mark. The endpoint on the horocycle may be chosen freely. Use fixed cylindrical metrics, comparable to the flat cusp metric and to the hyperbolic metric on the compact part. For this definition restrict further to lifts that are reachable at cylindrical distance at most $H^6$ from $b_*$. We claim
$$
 \limsup_{H\to\infty}\frac1H
       \sum_{\rm bad}\operatorname{height}_{\rm lift}(b_*)
                 \le C K\sum_{\rm marks} q^{d},                           \tag{2}
$$
where $d$ in the sum is the depth of the individual mark. In particular the constant does **not** depend on the initial point or its histories.

First take any fixed disk point $b$ projecting into the compact part. The distance cutoff from $b$ is at most $K H+O_b(1)$, allowing dependence on $b_*$ here. Use a fixed finite access to $b$, followed by the geodesic from $b$ toward the selected ideal point down to the cutoff horocycle. The latter segment has length $O_b(1)+K H$ in the hyperbolic metric. It has polynomial cylindrical access cost after replacing intermediate cusp excursions by turns on their cutoff circles. Here are the details. In the upper half-plane chart of the final lift the horizontal displacement from $b$ to a reachable horocycle point is $O_b(1)+O(H^6)$, since the horizontal differential is bounded by a fixed multiple of the cylindrical length element inside the horoball and by a multiple of hyperbolic length outside. The geodesic is vertical there. Thus its horocycle endpoint is also reachable within cylindrical length $O_b(1)+O(H^6)$. For each intermediate horoball use its own horizontal coordinate. The total displacement between endpoints is bounded by this same order and the parts of the geodesic outside it cost $O_b(1)+KH$ in that coordinate. With slightly enlarged disjoint horoballs, only $O_b(1)+O(KH)$ excursions are needed. This gives the required bound below $H^{10}$ for large $H$, including the fixed access to $b$. The seam word is unchanged by these replacements.

Consequently a bad lift must have a reverse geodesic visiting one of the marks **or** ending within fixed tree distance of a mark, the latter allowance for the old access to $b$. The latter possibility requires an additional observation to avoid dependence on its length. If the old access has $L$ crossings, the tile at the end of the reverse geodesic in this latter case belongs to the finite ball of radius $L$ around one of the marked vertices. We now show the height sum from such endpoints is $o(H)$ for every fixed finite collection of tiles, without requiring a uniform bound on $L$.

Indeed on each fixed tile all the transported orbit points $x+iy$ of Section 1 ending there project to at most finitely many points on the reflected planar covering surface, since their base point downstairs is the same. For each such point $z_0$ that surface has a positive superharmonic function with a unit logarithmic pole there. In the reflected plane take
$$
           C+\int_\Lambda\log|z-a|\,d\mu(a)-\log|z-z_0|
$$
where $\mu$ is a probability measure on the limit set with bounded logarithmic potential on bounded sets, from [the branching construction, Section 2](one-wave-three-or-more-disks.md). The difference is bounded near infinity and bounded below elsewhere, so a constant suffices. Use the conjugate plane when required. Pulling back to the half-plane dominates a sum of its Green functions with poles at **any finite subset** of the indicated orbit points, by comparison on an exhaustion. Evaluate at a point above the strip away from the fiber. The resulting bound on $\sum y$ is finite, independently of $H$. This gives the desired $o(H)$. Combining with (1) proves the bound in (2) with $b$ in the height evaluation, for every such fixed $b$, with the same leading constant.

If $b_*$ is not in the compact part, use its own lifted horoball. Omit this one lift from the sum at cost $O_{b_*}(1)$. For fixed $H$ the sum is finite by orbit separation and each remaining height is bounded on that horoball by disjointness. Thus its value at $b_*$ is the Poisson average on the bounding horocycle. Every fixed point $b$ on that horocycle satisfies the estimate just proved. The unrestricted estimate of Section 1 bounds the sum there by $C(1+KH+\operatorname{dist}_{\rm hyp}(b,b_*))$. The distance grows at most logarithmically in the absolute horizontal coordinate, integrable for the Poisson kernel. Applying the upper limit inequality under this domination after division by $H$ proves (2).

## 3. Applying the estimate

Use the single Dirichlet means of Section 3 of the derivative-free proof, with heights at all $b\in B$ in fixed reciprocal charts and at the two ordinary infinities in their physical charts. Heights near the latter differ by bounded amounts depending on $f$ from the fixed ones. Denote by $L_P,L_Q$ the two sums of ordinary heights as there. At these means
$$
          \langle L_P+L_Q\rangle\ge c_0 H,\qquad
          \langle D_P+D_Q\rangle\le C H+O(1),                             \tag{3}
$$
where $D_P,D_Q$ are hyperbolic distances of the two disk lifts from their initial points. The leading constants depend only on the fixed geometry. Indeed the first bound follows by equality of separate height means up to bounded terms and the main cuts carrying mass $1-o(1)$. For the second use the Poisson construction of the linked proof with the fixed cusp charts, since hyperbolic distance from the disk center differs by a bounded amount from the radial log function there. The changes of base points and physical charts cost additive constants. The moment estimate (6) there also gives mass $o(1)$ for either cylindrical distance exceeding $H^5$.

Discard those large cylindrical distances and both hyperbolic distances above $KH$ (meaning discard if either exceeds its bound). The latter exclusions cost at most $C/K+o(1)$ in mass. Retain the usual short-list restriction at heights at least $H^{3/4}$, using a fixed depth larger than all marks. Its lost mass is $o(1)$ for each fixed map. At remaining points with $\max(L_P,L_Q)\ge 2H^{3/4}$ the larger ordinary side is reflected. We consider a partner at an auxiliary end of height $j$.

First, with arbitrary pole orders bounded by $r$, the coarse comparison is
$$
            h=\max(L_P,L_Q)\le C_r j + O_f(1+\log H) .                    \tag{4}
$$
Here the lower-order constants may depend on the waves and $k$. For a compact partner take $j=0$. To check (4) choose paths of compact lengths and crossing counts polynomial in $H$ using the cylindrical distances. With $|X|=e^j$ in the auxiliary chart, all coordinates on the radial segments and their total variations are bounded by $C_f(1+|X|)^r$, uniformly in the lists. This follows by the finite pole expansions and compact separation of deep tiles. Even with adjacent marks the log costs of all auxiliary transfers are polynomial in $H$ and $1+|X|$, of degree bounded just in terms of $r$ for the latter variable. In detail give the paths arclength using the sum of the physical variations of all intermediate coordinates plus the compact parameter lengths. Write $U\ge1$ for an upper bound for all moduli and this total length, taken as $C_f H^b(1+|X|)^r$ with fixed $b$. With backward length $s$ each differentiated kernel times its coordinate differential is bounded in modulus by
$$
                   C_k U\exp(C_k\sqrt{Us})\,ds .
$$
Use a weight decreasing as $\exp(-K_k U\,\text{length})$ along the path. The integral norm is at most $1/2$ for large $K_k$ by rescaling $Us$. Hence each transfer costs at most $O_k(1+U^2)$ in log when returning to unweighted norms. Compact sources and the original bounded-coordinate trace have the same polynomial bound, allowing the sum over polynomially many crossings. In the final characteristic equation the reflected ordinary trace has a signed rate at least $c e^h$ by nonparallelism. The opposite argument of modulus at most $U$ costs at most a polynomial in $U$ and $H$ in the earlier log errors and $C U e^{-2h}\exp(C U e^{-2h})$ in relative error on the last half of the ordinary ray, by the estimate preceding (4) of the derivative-free proof. Thus $e^h$ cannot exceed a fixed sufficiently large polynomial in $U,H$. This gives (4) with the required independence of its leading coefficient.

In particular $j$ must be large. The lifted horoball is within the two distance cutoffs of Section 2: a path to the endpoint costs at most $H^5+O(1)$ in the cylindrical metric and meets the horocycle on the way in unless already starting inside. If this lift is **not bad**, choose the access in its definition and follow the cutoff horocycle to the desired final ray. The additional turns have polynomial cost since horizontal displacement is bounded by cylindrical length up to fixed factors, using the chosen access and a path to the actual endpoint. The radial walk is now entirely unmarked. The compact part costs a polynomial in $H$ in log and the radial coordinates and variations are uniformly bounded on these unmarked vertices. The proof of (4) therefore gives $h=O_f(1+\log H)$, impossible. This use of a different access preserves the specified disk lift: two paths to the same lifted point project to homotopic paths.

Thus all retained mixed pairs use bad lifts. The sum of their ordinary heights in the mean is at most
$$
             C_r' K H\sum_{\rm marks} q^d+o(H)                            \tag{5}
$$
by (2) and (4), with fixed geometry allowed in $C_r'$. Indeed each auxiliary height on its lifted horoball is at most a constant times the corresponding positive harmonic height plus a bounded error. Pull the sum of the selected harmonic functions back by the appropriate disk projection and use its mean identity. Sum the results in both orders.

## 4. Finishing the proof

The remaining large ordinary pairs have both ends ordinary. Section 3 of the derivative-free proof gives the same puncture and $|S-T|\le C_f$ there. Even if the smaller ordinary end were initially below the short-list threshold, the ordinary estimate (4) there puts it above that threshold. Use the meromorphic equation construction of Section 4 there with denominator order $L$ and weight threshold $\lfloor 12L/5\rfloor$ on the two diagonal pairs. For fixed sufficiently large $L$ the logarithm of the chosen nonzero function is bounded above by
$$
             -\tfrac1{10}L(L_P+L_Q)+O_f(1)
$$
on these pairs, and by $L(L_P+L_Q)+O_f(1)$ everywhere. By (3) choose $K$ sufficiently large, then $d_0$ sufficiently large, that the total ordinary height mean off the indicated pairs is less than $c_0 H/20$ for large $H$. Indeed the large-distance loss is at most $2H(C/K+o(1))$, (5) costs at most $C_r' K H N q^{d_0}+o(H)$ and all remaining losses are $o(H)$. This makes the logarithmic mean tend to minus infinity, hence the projected common zero germ lies on a compact curve.

Increase $d_0$ if necessary so $m(m-1)^{d_0-1}>N$. In every auxiliary tree a reduced prefix at depth $d_0$ can be chosen that is not the prefix of any marked word. All shorter vertices are unmarked. Extend this prefix indefinitely. Thus the clean path condition of Section 1 of the shared projection result holds, so compactness for the off-wall arcs gives equality of the obstacles. That part of the proof allows all orders and adjacent marks.

**What worked.** Measuring the visits from the puncture uses only one interval estimate in each dyadic band. A fixed old access can change the walk near its last vertex, but its contribution to the height sum stays bounded by a Green function comparison. [Checks](check_deep_pole_paths.py) cover the interval estimate, Green kernel comparison, weight margins and clean prefixes.

**Limits.** The depth here is relative to a fixed punctured double. The proof supplies no uniform depth as the projected points vary or coalesce. It uses at least three disks and two nonparallel directions.

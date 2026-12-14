# Disk arrays and totally disconnected singularities of the wall reflection

Fix a sound-soft obstacle $D$ consisting of finitely many nonempty planar disks with pairwise disjoint closures. Fix any $k>0$ and any one incident traveling plane wave. For an analytic Jordan curve with interior $W$, the relation
$$
                         f(z)=\bar z,\qquad z\in\partial W
$$
defines a holomorphic function in a collar of the curve. For instance, use a local regular parametrization $\gamma(t)$ and set $f(\gamma(t))=\overline{\gamma(\bar t)}$.

**Theorem.** Let $D'$ be a bounded sound-soft obstacle with connected exterior and finitely many disjoint regular analytic Jordan walls. For each wall suppose $f$ continues as a single-valued meromorphic function on $W\setminus E$, agreeing with the collar, where $E\subset W$ is compact and totally disconnected. This means that every connected subset of $E$ is a point or empty. The set can be different for each wall. Then
$$
       u^\infty_D(\hat x,d)=u^\infty_{D'}(\hat x,d)
                \quad\text{for every }\hat x\in S^1
          \quad\Longrightarrow\quad D=D'.
$$
There is no bound on the size, length or cardinality of $E$. The theorem permits essential singularities and their accumulations in the hypothesis. In particular the same conclusion holds for two waves chosen in advance.

Equivalently, the interior conformal map $F$ of each wall may be meromorphic on the sphere off a compact totally disconnected subset of $|t|>1$ (possibly including infinity). In fact, on the collar of the unit circle,
$$
                     f(F(t))=\overline{F(1/\bar t)}.               \tag{1}
$$
Here $F$ is holomorphic and one-to-one on a neighborhood of the closed disk by analytic boundary reflection. Formula (1) transfers either continuation to the other, using the inverse map in the unit disk.

**Local assertion.** For at least two disks, start with a real analytic arc on which a reached germ of the total field vanishes. Suppose its reflection function continues into a neighborhood of **one** accumulation point of the reflected images of infinity, single-valuedly and meromorphically there off a relatively closed totally disconnected set. A chain of continuing germs to that punctured region suffices. Then the arc is part of a circle or line. No condition is imposed on the rest of the wall.

## 1. The data used from the disk equations

It suffices to consider at least two disks by the [one-disk result](../scratchpad/soft-disk-angular-fibers.md). Identify the plane with $\mathbb C$, with independent complexified coordinates $z=x_1+ix_2$ and $w=x_1-ix_2$. Write $s_i(z)=c_i+a_i^2/(\bar z-\bar c_i)$ for inversion in disk $i$ of center $c_i$ and radius $a_i$. For reduced words $g$ in these inversions, including the empty word, set
$$
        P=\{g(\infty)\},\qquad
        \Lambda=\{\text{accumulation points of }P\},\qquad
        \Sigma=P\cup\Lambda,\qquad
        \Omega=\widehat{\mathbb C}\setminus\Lambda .
$$
Points of $P$ are called marks. Use conjugate sets for $w$. An ordinary point means one outside the full closed set $\Sigma$ or its conjugate. Both closed sets are totally disconnected. The marks are isolated in them. The nested disk description in Section 4 gives these facts also for two disks. The word taking infinity to a given mark is unique since a nonempty reduced word takes infinity strictly inside its first disk. All group elements preserve the sets $P,\Lambda,\Omega$.

Here are the analytic ingredients from [the characteristic continuation proof](../scratchpad/disk-array-schottky.md), Experiments 1–3, and [the growing-sector expansion](two-directions-at-a-disk-center.md), Section 3. The scattered traces $H(z),G(w)$ at fixed opposite anchors $w_0,z_0$ continue along every ordinary path on their respective spheres. In the characteristic formula
$$
\begin{aligned}
 U(z,w)={}&e^{ik(\bar d z+d w)/2}
       +H(z)+G(w)-H(z_0)J(z-z_0,w-w_0)\\
    &+\int_{z_0}^z J_u(z-s,w-w_0)H(s)\,ds
     +\int_{w_0}^w J_v(z-z_0,w-s)G(s)\,ds,\\
 J(u,v)={}&\sum_{j\ge0}\frac{(-k^2uv/4)^j}{(j!)^2},
\end{aligned}                                                        \tag{2}
$$
the paths fix the determinations. The kernel and its first derivatives are bounded by $C(1+|u|+|v|)\exp(C\sqrt{|uv|})$. Write $\tau=k/2$.

* At infinity either scattered trace on any fixed turn is $O_\epsilon(e^{\epsilon |T|})$ for every $\epsilon>0$.
* For any nonempty word $g$, use its holomorphic form $X(T)=g(T)$ for even length and $X(T)=g(\bar T)$ for odd length. Thus $X(\infty)=g(\infty)$ and $X'(T)=O(|T|^{-2})$. On every fixed lift,
$$
      |H(X(T))|\le C_\epsilon e^{(\tau+\epsilon)|T|},
      \qquad H(X(T))=c e^{\alpha T}(1+O(1/|T|))                 \tag{3}
$$
where the second estimate is in any closed growing sector $\Re(\alpha T)\ge\delta |T|$, $\delta>0$, for an $\alpha$ of modulus $\tau$ and $c\ne0$. The statements for $G$ use the conjugate words. The coefficient $\alpha$ is one of $ikd/2,ik\bar d/2$. In particular on a maximizing ray the exponential rate is exactly $\tau$.

Under agreement of the patterns we have the holomorphic identity $U(z,f(z))=0$ on a germ of each rival wall. Indeed from infinity approach an ordinary point of the wall in the rival fluid along a path avoiding $\Sigma$. Rellich uniqueness gives agreement initially and the continued true germ agrees with the physical rival solution throughout that path by real analytic continuation. At the endpoint the true germ is regular on this lift. The Dirichlet condition and the identity theorem give the claimed complex germ. This also works at a wall hidden behind a true disk.

The identity continues along every path of the given graph avoiding the two closed sets in the corresponding coordinates. Such paths reach every ordinary pair on the graph. In a coordinate disk the inverse image of a compact totally disconnected set by a nonconstant meromorphic function is locally closed and totally disconnected, since fibers are discrete. Closed totally disconnected sets do not separate planar domains. For a finite list one may detour past each in turn keeping positive clearance from the sets already avoided on each compact path. See the [parameter-surface argument](../scratchpad/disk-array-entire-parametrized-rivals.md), Section 1. This applies also with the deleted set $E$.

## 2. Comparison at marks, including poles of the graph

At any ordinary $z$ where the graph is meromorphic, $f(z)$ must be ordinary. In fact a path with $w$ approaching an isolated finite mark along a growing ray of (3) is impossible while $z$ stays in a compact subset of a fixed ordinary disk with a fixed determination. The $w$ integral on the last ray is $O(e^{\lambda l}/l^2)$ for $|T|=l$ and $\Re(\alpha T)=\lambda l>0$, by $X'(T)=O(l^{-2})$. The $z$ history is bounded. The variable part in the ordinary disk can be evaluated along a chord, regardless of the path length. This contradicts (3). A ray to infinity maximizing the incident wave in $w$ is likewise impossible since the scattered terms in (2) then cost at most $C_\epsilon e^{\epsilon |w|}$ for any $\epsilon>0$, by the fixed-turn estimate and kernel bound. These arguments apply whenever $z$ stays in a bounded simply connected ordinary region on whose closure its trace extends on the chosen lift, by using bounded paths there. If $f$ actually took an isolated marked value, such a ray would lift locally by factoring the power at the point, including at a pole. A value in $\bar\Lambda$ would give isolated marked values by openness.

Now suppose $p=g(\infty)$ is a finite mark where $f$ is meromorphic. The same finite ray argument with the coordinates interchanged excludes an ordinary $f(p)$. A value in $\bar\Lambda$ would give marked values at nearby ordinary points, since $p$ is isolated. Thus
$$
                  h(p):=\overline{f(p)}=b(\infty)\in P
$$
for a word $b$, possibly empty. We use $h$ as an antiholomorphic map into the sphere. In the local coordinate $1/T$ at infinity consider
$$
                         b^{-1} h g .                              \tag{4}
$$
**This map fixes infinity, is unramified there and has derivative of modulus at least one there**, with equality if $b$ is nonempty. For an antiholomorphic local map the modulus means the absolute value of its coefficient of the conjugate variable.

To verify this, use $z=X(T)$ and $w=Y(S)$ with $Y$ the holomorphic form of the conjugate word for $b$, or $Y(S)=S$ if $b$ is empty. Then $S=C T^m(1+O(1/T))$ with $m\ge1$, $C\ne0$. Conjugations in (4) have no effect on the order or scale. If $b$ is nonempty, both coordinates stay bounded. On a ray maximizing the target growth, the $G$ term has rate $\tau |C|$ on scale $|T|^m$. Its own integral is lower order relative to this term. Indeed along $T=l e^{i\theta}$ the derivative of $\Re(\alpha' S)$ is bounded below by $c_1 l^{m-1}$ for large $l$, with $\alpha'$ the target exponent, and $|dw/dl|=O(l^{-m-1})$. Split at $l/2$ and integrate the exponential bound from (3) on this growing tail. The source trace and its integral cost at most $C_\epsilon e^{(\tau+\epsilon)l}$. Thus $m=1$ and $|C|\le1$. The local inverse gives the reverse inequality.

If $b$ is empty, maximize the incident exponential in $w$ instead. Its logarithmic modulus is $\tau |C|l^m+o(l^m)$. All scattered terms together have bound
$$
             C_\epsilon\exp((\tau+\epsilon)l+
                           \epsilon |w|+O(\sqrt{|w|}))
$$
up to polynomial factors, using a fixed turn for $w$ and the ray in $T$. Since $\epsilon$ is arbitrary this again gives $m=1$, $|C|\le1$. The derivative modulus at infinity is $1/|C|$ in both cases. In particular no assumption that a pole pairs with a particular center is needed.

## 3. Removing the deleted set away from the limit points

The following argument is local on any connected open set on which the graph is given off a relatively closed totally disconnected set. Fill in every point where $f$ extends meromorphically. The extensions agree by uniqueness, and the residual set $S$ is relatively closed and totally disconnected. We show
$$
                               S\subset\Lambda.                   \tag{5}
$$

Consider a proposed residual point outside $\Sigma$. Enclose it by a small Jordan region $V$ with closure in an ordinary disk and with boundary missing $S$. We may use piecewise smooth boundaries. Indeed a compact totally disconnected set has arbitrarily small relatively open and closed neighborhoods of each of its points. Separate such a compact piece from the remaining set and take a sufficiently fine finite union of grid squares around the piece, slightly thickened to separate corner contacts. The outer polygonal contour around the point, with holes filled in, suffices. This construction in an arbitrarily small disk will also give loops of winding one below.

**No approach on a fixed determination.** Suppose $z_j\to s\in S\cap V$ with $w_j=f(z_j)\to w_*$ ordinary, where the continued identities agree with one local determination of (2) near $(s,w_*)$. This holds, in particular, along any path for which both coordinates have ordinary limits, and for initial portions of a single lifted path in the $w$ plane with ordinary endpoint as long as $z$ stays in $V$.

The local equation $U(z,w)=0$ is nontrivial. Divide out any common power of $z-s$ so the result at $s$ is not identically zero in $w$. It has a root at $w_*$. Choose a small ordinary circle about that root isolating it, with the equation nonzero on the circle for $z$ in a small disk $B$ about $s$. For large $j$ the graph starts inside the circle. It cannot leave it on the connected $B\setminus S$, by continuing the local identity up to a first exit. Weierstrass preparation gives a monic local polynomial for these roots. After removing repeated factors over the field of meromorphic germs, shrink $B$ so its roots are simple holomorphic branches locally on $B\setminus\{s\}$, with no poles of coefficients there.

A loop in $B\setminus S$ winding once about $s$ returns the selected root to itself because $f$ is single-valued there. Such a loop, connected to the start by a path, exists by the contour construction above. It generates the fundamental group of $B\setminus\{s\}$. Thus the branch extends single-valuedly throughout that punctured disk, remains bounded by the root circle and extends through $s$. This contradicts the definition of $S$.

**Uniform separation from the marked set.** The compact image of $\partial V$ misses $\bar\Sigma$ by Section 2. If the closure of $f(V\setminus S)$ met $\bar\Sigma$, take a small target disk about the contact, disjoint from this boundary image. It contains an isolated mark, possibly infinity, and ordinary image points of $V\setminus S$. From an ordinary image point which is not a critical value, draw a path in this disk to the mark, ordinary until the endpoint, ending along a growing ray as in Section 2. At infinity any ray of strictly positive incident growth suffices. The path may avoid every critical value of $f$ on $V\setminus S$. They are countable, so exclude their countably many ray angles, and join to the ray in the open complement of the marked set by polygonal segments perturbed to avoid the countable set. For example, in each of a chain of small open balls choose intermediate vertices avoiding the countably many forbidden lines through the endpoints.

Lift the path by the local inverse from a chosen preimage in $V\setminus S$. It cannot hit $\partial V$. A stop before the mark has a subsequence tending to a point of $\overline V$. At an interior regular point local inversion continues the lift, since the target path tends to the noncritical value and eventually stays in its inverse chart. At a point of $S$ the fixed-determination argument applies, because the target follows one path and the source stays in a fixed ordinary disk. Thus the whole terminal ray lifts, contradicting Section 2. We have proved that $f(V\setminus S)$ stays in a compact subset of the ordinary target, in particular that $f$ is bounded there.

**A maximum principle argument.** Let $\pi$ map the unit disk as a universal cover of $V\setminus S$. The covering surface is a disk by uniformization and boundedness of the nonconstant coordinate. The bounded holomorphic functions $\pi$ and $f\circ\pi$ have radial limits almost everywhere by Fatou's theorem. An interior limit of $\pi$ in $V\setminus S$ is impossible by an evenly covered neighborhood, since a radial tail would stay in one sheet and converge inside the covering disk. A limit in $S$ is also impossible whenever both limits exist, by the compact ordinary target and the fixed-determination argument. Hence almost every radial limit of $\pi$ belongs to $\partial V$. It follows by the Poisson bound after composition with $\pi$ that
$$
       \sup_{V\setminus S}|v|\le \max_{\partial V}|v|               \tag{6}
$$
for every bounded holomorphic $v$ on $V\setminus S$ continuous up to $\partial V$.

For completeness, split $f$ by the Cauchy integral of its values on $\partial V$. Write $C_{\rm in}$ and $C_{\rm out}$ for the interior and exterior values of the integral with kernel $1/(2\pi i(\xi-z))$. On the collar they continue with $C_{\rm in}-C_{\rm out}=f$, by moving the contour a little either way. Thus $v=f-C_{\rm in}$ inside and $v=-C_{\rm out}$ outside define a bounded holomorphic function on the sphere off $S\cap V$, vanishing at infinity. By (6) and the exterior maximum principle its supremum is attained on $\partial V$, where it is holomorphic. It is constant, hence zero. This extends $f$ throughout $V$, a contradiction. No assumption on the analytic capacity of $S$ entered the argument.

Only points of $\Sigma$ can now remain. At an isolated finite mark the punctured neighborhood is ordinary, and $f$ there omits infinity and at least two conjugate centers by Section 2. The isolated singularity is meromorphically removable by the great Picard theorem. This proves (5).

## 4. Rescaling near a limit point for three or more disks

Suppose the continued graph is given in a neighborhood of one $\ell\in\Lambda$ off the deleted set. By (5) it is meromorphic throughout that neighborhood off $\Lambda$. We show it must be fractional linear. Work in a small disk $U$ about $\ell$ where $h(z)=\overline{f(z)}$ maps $U\setminus\Lambda$ to $\Omega$, by Section 2. We give details of the geometry and compactness used below.

For a reduced word $g=s_{i_1}\cdots s_{i_n}$ let $B_g$ be the closed disk obtained by applying $s_{i_1}\cdots s_{i_{n-1}}$ to the original closed disk $i_n$. At each level the $B_g$ are disjoint. The disks for children $g s_i$ with $i\ne i_n$ lie strictly inside $B_g$. Their diameters shrink uniformly to zero, since each inversion contracts distances on any other original disk by at most a common factor below one. Intersecting the successive unions gives $\Lambda$. There are uncountably many limit points for at least three disks, by the choices of successive letters.

We will use two uniform estimates.
$$
           \sum_{|g|=n}\operatorname{diam}(B_g)^2\longrightarrow0,
       \qquad \operatorname{dist}(g^{-1}\infty,\Lambda)
                            \longrightarrow0\quad(|g|\to\infty).  \tag{7}
$$
The distance assertion follows by using the disks for reversed words. For the first, the prefix mapping the original last disk onto $B_g$ has pole in a different original disk, or is the identity. On that last disk and a fixed slightly larger disk the ratio of its largest and smallest length scales is uniformly bounded by the fractional linear derivative formula. At the first subdivision a fixed positive area fraction is left over in each disk. Bounded distortion leaves a uniform positive fraction at every subdivision, proving (7). The same argument gives disjoint round collars about the circles $\partial B_g$ at any fixed level, with width a uniform positive fraction of their radii and disjoint from $\Lambda$. Indeed use slightly enlarged and slightly reduced original disks, with the enlarged siblings disjoint and their images strictly inside the reduced parent, then use the uniform scale ratio. The collars may be taken to have one common relative width.

We record a property of the maps of $\Omega$. A holomorphic or antiholomorphic self-map $L$ of $\Omega$ fixing infinity with derivative modulus at least one there is a Euclidean isometry preserving $\Lambda$. There are only finitely many such isometries.

First take a holomorphic self-map. Its iterates form a normal family by Montel's theorem since they omit $\Lambda$. At the fixed point the derivatives of iterates stay bounded by local convergence in the coordinate $1/z$, so the modulus must be one. Take positive iterates whose derivatives tend to one and extract a locally convergent subsequence. Its limit is a self-map by Hurwitz's theorem, since the derivative is one and all points of $\Lambda$ are omitted. A self-map fixing infinity tangent to the identity is the identity. Otherwise the first coefficient after the linear term that differs from the identity grows linearly under iteration, contrary to normality there. Thus the iterates have a subsequence tending to the identity and the original map is injective. For an antiholomorphic map apply this to its square.

To see that this injection is affine or conjugate affine, conjugate the output if needed and subtract the affine part of its Laurent expansion at infinity. Denote the holomorphic injection before subtraction by $L_0$. It is bounded off a neighborhood of infinity since the image of that neighborhood contains a neighborhood of infinity and $L_0$ is injective. In each collar from (7) choose a concentric circle $C_g$ with
$$
                  \sum_{|g|=n}\operatorname{length}(L_0(C_g))^2
                                  \le C .
$$
Indeed, on a circle of radius $r$ the squared image length is at most $2\pi r\int |L_0'|^2\,|dz|$. Average with $dr/r$ over the collar. The image areas sum to a bounded quantity by injectivity, disjointness and boundedness there. On the complement of the chosen disks use the Cauchy formula at a fixed finite $z\in\Omega$ for the remainder after subtracting the affine part. The outer integral tends to zero at infinity. In each hole integral we can subtract a separate constant and ignore the affine part because $z$ is outside the hole. Each integral is then bounded by
$$
            C_z\operatorname{diam}(B_g)\operatorname{length}(L_0(C_g)).
$$
The denominator is uniformly separated from zero for large levels since the disks shrink to $\Lambda$. The sum tends to zero by Cauchy–Schwarz and (7). This proves the affine assertion. The iterates tending to the identity, or the same assertion for the square, give derivative modulus one, and the inverse preserves $\Omega$ as well. Indeed in the holomorphic case the preceding iterates converge to the affine inverse and omit $\Lambda$, so Hurwitz applies. In the antiholomorphic case use the inverse of the square. All Euclidean isometries preserving $\Lambda$ fix the center of its smallest enclosing disk. An infinite closed subgroup of the orthogonal group in the plane contains all rotations, which would force $\Lambda$ to contain a circle. This proves finiteness. Call this finite group $\mathcal L$.

Choose one word $g_0$ with $\ell\in B_{g_0}\subset U$ and use all its descendants, including itself. For every compact $K\subset\Omega$ the maps $g$ on deep descendants take $K$ into $U\setminus\Lambda$. In fact $g^{-1}\infty$ approaches $\Lambda$ and
$$
         g(z)=g(\infty)+\frac{A_g}{z-g^{-1}\infty}
              \quad\text{or its version conjugating the denominator}.
                                                                    \tag{8}
$$
Here $|A_g|\le C\operatorname{diam}(B_g)$ by evaluating the scale on the original last circle, which is uniformly separated from the pole in the last disk. More explicitly the pole is the image by the last inversion of a point of a different disk or infinity, uniformly inside the last disk. The last circle maps onto $\partial B_g$. Thus $g(K)$ is within $O_K(\operatorname{diam}(B_g))$ of $g(\infty)$.

For each such word let $b_g$ be the unique word taking infinity to $h(g(\infty))$. Form the maps
$$
                           H_g=b_g^{-1} h g .
$$
They are eventually defined on every compact subset of $\Omega$ and take values there in $\Omega$. By Montel and a diagonal extraction, any sequence with $|g|\to\infty$ has a subsequence, of constant orientation, converging locally uniformly in the spherical metric. Each fixes infinity with derivative modulus at least one by (4). The limit is therefore nonconstant, still fixes infinity and takes values in $\Omega$ by Hurwitz. The preceding argument puts it in $\mathcal L$.

Consequently one can choose $L_g\in\mathcal L$ of the same orientation with $H_g-L_g$ tending to zero in the sense of spherical distance uniformly on every compact subset of $\Omega$ as the depth increases. For example minimize the uniform distance on one fixed compact neighborhood of infinity. The finitely many possibilities are distinguished there, and subsequence compactness gives the assertion on all other compact sets.

**Agreement on adjacent disks.** For all sufficiently deep edges $g,g s_i$ we have the exact identity
$$
                     b_{g s_i}L_{g s_i}(g s_i)^{-1}
                            = b_g L_g g^{-1}.                    \tag{9}
$$
Indeed $H_g(s_i\infty)$ is a mark and approaches $L_g(s_i\infty)$ in spherical distance. The latter has only finitely many possible values in $\Omega$, and $P$ is closed and discrete there. Thus the values agree exactly for all large depths. In particular
$$
                 B=b_{g s_i}^{-1} b_g L_g s_i
$$
preserves $\Omega$ bijectively and fixes infinity. It belongs to $\mathcal L$ by applying the self-map argument to it or its inverse, whichever has derivative modulus at least one. Now
$$
                  H_{g s_i}= B s_i^{-1}L_g^{-1} H_g s_i .
$$
The right side approaches $B$ locally uniformly, since $B,L_g,s_i$ have only finitely many choices. Thus $L_{g s_i}=B$ eventually. All the assertions are uniform over deep edges, as otherwise a contrary sequence would have a convergent subsequence of the kind just analyzed. This proves (9).

Fix a word $a$ past this depth. Throughout its descendant tree the map $M=b_g L_g g^{-1}$ is now one fixed antiholomorphic fractional linear map. Set $v=M^{-1} h$, holomorphic as a sphere-valued map off $\Lambda$ in $B_a$. On the closed original exterior tile $K$ (including its circles and infinity), $L_g^{-1} H_g$ approaches the identity. Thus
$$
             v(g(z))=g(L_g^{-1}H_g(z)),\qquad
             |v(g(z))-g(z)|\le C\operatorname{diam}(B_g)
                                \qquad (z\in K) .                 \tag{10}
$$
Indeed both arguments of $g$ lie in one compact subset of $\Omega$, so (8) applies. Take $a$ deep enough for this bound. The tiles $g(K)$ for the subtree cover $B_a\setminus\Lambda$ by the disk subdivision. In particular $v$ has no poles there.

Use the Cauchy formula for $v(z)-z$ inside $B_a$ with the descendant disks of level $n$ deleted. Their boundary integrals at each fixed interior $z$ off $\Lambda$ are bounded in sum by $C_z\sum_{|g|=n}\operatorname{diam}(B_g)^2$ by (10), so they vanish in the limit. The outer integral gives a holomorphic extension across $\Lambda$ inside $B_a$. But $v(g(\infty))=g(\infty)$ for all these descendants. These points accumulate inside $B_a$, forcing $v$ to be the identity. Hence $h=M$ on a patch and then by continuation on the original arc. The physical arc lies on a circle or line since an anti-Möbius map fixing an arc pointwise is reflection in a generalized circle (send three fixed points to $0,1,\infty$).

## 5. Two disks and the conclusion for the rival

For two disks the rescaling step can be replaced by a scalar argument. By the [two-disk coordinates](../scratchpad/two-disks-arbitrary-wall.md), Experiment 1, one fractional linear coordinate $T$ takes the two limit points to zero and infinity and takes the marks to
$$
                           Q^{\mathbb Z}\cup bQ^{\mathbb Z},
                      \qquad Q>1,\quad Q^{-1}<b<1.
$$
Indeed both inversions exchange the two limit points, and their product becomes a positive dilation. Normalize $T(\infty)=1$ and choose the ordering of the disks. Exchange the endpoints if needed so the point under study goes to zero. In this coordinate $H(t)=\overline{T(h(T^{-1}(t)))}$ is holomorphic and nonzero throughout a punctured disk about zero by (5) and Section 2. It takes marks to marks and ordinary points to ordinary points.

Choose a circle $|t|=r$ between successive marked moduli, with a fixed open annulus around it missing all marks. On that annulus the functions
$$
                          Q^{j_n}H(Q^{-n}t)
$$
omit zero, infinity and one for all large $n$ and any integers $j_n$. Choose $j_n$ so the modulus at $r$ is in $[1,Q]$. By Montel and Hurwitz their moduli are bounded above and away from zero on the whole circle, since no subsequential limit can vanish or have a pole there. Thus $\log|H|$ has bounded oscillation on $|t|=Q^{-n}r$. Its circular mean is affine in the logarithm of radius by harmonicity. Consequently $|H|$ grows at most polynomially in the inverse radius on these circles, and throughout by the maximum principle on intervening annuli. It extends meromorphically at zero.

The marked values $H(Q^{-n})$ then force $H(t)=Ct^m$ for a nonzero integer $m$. In fact a finite nonzero limit would imply eventual constancy of the discrete values and hence constancy of the function. For a zero or pole of order $m$ with sign, the quotients $H(Q^{-n})Q^{nm}$ lie in the same two progressions and tend to the nonzero leading coefficient, so again they are eventually constant. On the original arc we obtain $\bar t=Ct^m$ since $h$ fixes physical points. If $m=1$ the argument is fixed modulo $\pi$. Otherwise the modulus is fixed. This puts the arc on a generalized circle, as claimed.

We finish the obstacle comparison. For a rival wall whose closed interior meets $\Lambda$, the collar and the assumed continuation give the neighborhood required in Section 4 or 5. The whole analytic Jordan wall is a circle by real analytic continuation and compactness. For a wall avoiding $\Lambda$ together with its interior, (5) makes $f$ meromorphic throughout the interior. Then (1) extends $F$ meromorphically to the sphere, so $F$ is rational. The wall is algebraic in the sense of lying on a polynomial zero set, since $F(t)$ and $\overline{F(1/\bar t)}$ are rational functions of the same variable and hence algebraically dependent. The [local algebraic-arc theorem](../scratchpad/disk-arrays-against-semialgebraic-rivals.md), Sections 2–4, makes it a circle as well. That argument only needs the reached zero germ of Section 1. The connected exterior now makes the rival an array of filled disks. [Identification within disk arrays](../scratchpad/disk-arrays-from-singular-locations.md) gives equality with $D$.

**Example.** Let $C_0$ be the middle-thirds Cantor set in $[2,3]$. Enumerate its distinct interval endpoints $x_j$ in order of construction and put
$$
        p_j=x_j+i2^{-j},\qquad
        F(t)=t+\tfrac14\sum_{j=1}^\infty\frac{2^{-j}}{t-p_j}.
$$
The series converges locally uniformly away from $C_0$ and the poles. It is meromorphic at infinity and has genuine poles at the $p_j$, accumulating on all of $C_0$. On $|t|\le 5/4$ we have $|F'-1|\le 4/9<1$, proving injectivity there by integration on segments. This gives a regular analytic rival wall with a nonrational interior map to which the theorem applies. The [checks](check_disk_rescalings.py) cover this derivative bound and the rescaling formulas in an asymmetric array.

**What worked.** Lifting short paths to isolated marks confines the graph over ordinary points. The maximum principle then removes arbitrary totally disconnected deletions there. Near a limit point, normalization at each mark and the discrete values at its neighbors force exact agreement of the limiting isometries after changing coordinates. The two-disk case instead uses bounded oscillation on geometric circles.

**Limit.** The local proof needs a single-valued meromorphic graph off the deleted set. A branch of a reflection may be genuinely multivalued around a point, in which case even the loop in Section 3 need not return the selected root. The result does not handle all analytic rivals or the general two-prescribed-wave problem.

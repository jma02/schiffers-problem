# Eliminating all component windings in the continued wall equations

Let $D$ be a bounded nonempty sound-soft obstacle in $\mathbb R^n$, $n\ge2$, with $C^2$ boundary $\Sigma$ and connected exterior. There may be any finite number of components. Use one prescribed traveling plane wave of wavenumber $k>0$ and direction $d$. Write $U$ for its total field and $U^*$ for the analytic continuation of its complex conjugate from real points. In independent complex coordinates $X\in\mathbb C^n$ write $X^2=X\cdot X$ with the bilinear dot product. Let $\mathcal E$ be the component containing the physical exterior in
$$
        \{ X : (X-y)^2\ne0\text{ for every }y\in\Sigma\}.
$$
Continue both fields together along paths in $\mathcal E$. Consider all complex hypersurface germs on which both vanish, over **all** these determinations. Write $Z$ for the union downstairs, forgetting how each germ was reached. Isolated simultaneous zeros in two variables, and more generally pieces of dimension less than $n-1$ outside the hypersurfaces, are excluded.

A real analytic rival patch exposed to the common exterior and lying in the true fluid gives precisely such a hypersurface germ if the patterns agree. Indeed Rellich uniqueness and the Dirichlet condition give both zeros on the real patch, and its real analytic coordinates continue the identities to complex parameters. The two identities use the measured wave and its physical conjugate. No response for a new direction is supplied.

## 1. Results

**Theorem 1.** In every even dimension, a single nonzero holomorphic function on $\mathcal E$ vanishes on $Z$. In particular $Z$ is locally a closed analytic union of finitely many hypersurface germs. In odd dimension local finiteness already follows from the finitely many determinations. For multiple incident directions the same local finiteness holds for common hypersurfaces on simultaneous determinations by taking a subcollection of the local factors for one direction.

**Theorem 2.** In the plane identify the exterior with $E\subset\mathbb C$, write $E^*=\{\bar z:z\in E\}$ and use
$$
     z=X_1+iX_2,\qquad w=X_1-iX_2,\qquad
                   \mathcal E=E\times E^* .
$$
For every compact $L\subset E^*$ there is a constant $B_L$ such that
$$
                (z,w)\in Z,\quad w\in L
                      \quad\Longrightarrow\quad |z|\le B_L.      \tag{1}
$$
Interchange the coordinates for the other inequality. If all walls of $D$ are real analytic there exist constants $B,N$ depending on $D,k,d$ such that
$$
 \begin{aligned}
         (z,w)\in Z &\ \Longrightarrow\ \max(|z|,|w|)\le B,\\
         \#\{w:(z,w)\in Z\}&\le N\quad(z\in E),\\
         \#\{z:(z,w)\in Z\}&\le N\quad(w\in E^*).
 \end{aligned}                                                      \tag{2}
$$
No single common path or bound on winding numbers is required for sequences of points in (1) or (2). The bound on the number of possible values counts all sheets together. These conclusions therefore apply to two distinct waves specified in advance, including opposite directions. Section 5 gives an explicit obstacle comparison. Section 6 gives the higher-dimensional conclusion.

The issue for a disconnected obstacle is that continuation around different components adds independent integer multiples of several entire functions. A determinant eliminating one integer need not eliminate any of the others. Instead we use derivatives of finite order and eliminate even arbitrary **complex** multiples. One open set where this enlarged problem admits no common hypersurface is enough.

## 2. A finite test for an arbitrary number of additive changes

We prove an analytic lemma. Suppose $V=(V_1,V_2)$ is a pair of holomorphic germs continuable along all paths on a connected domain in $\mathbb C^n$. Differences after loops are sums of constant multiples of single-valued holomorphic pairs $P_1,\ldots,P_m$. Suppose scalar germs $\ell_j$ have the corresponding constant differences, so $V-\sum\ell_jP_j$ is single-valued. For any local determination consider the family
$$
                   V+\sum_{j=1}^m a_j P_j,\qquad a\in\mathbb C^m. \tag{3}
$$
If on one nonempty open subset there is **no** point through which the two entries in (3) vanish on a common hypersurface for any constant vector $a$, all common hypersurface germs anywhere in (3) lie in the zero set of one nonzero single-valued holomorphic function.

To prove this, at a point $x$ take Taylor polynomials in the increment $t$ through degree $l$. For the two entries form the matrix whose columns are their products by $t^\beta$, $|\beta|\le l$, truncated to degree $l$. Use the ordinary monomial basis, of size $M_l=\binom{l+n}{n}$. Its corank (number of rows minus rank) is the dimension of the local quotient by the two entries and all monomials of degree above $l$.

The common hypersurface condition is exactly
$$
                \operatorname{corank}\ge \binom{l+n-1}{n-1}
                            \quad\text{for all }l\ge0 .           \tag{4}
$$
Indeed a common local factor of positive order $b$ makes the dimension at least $M_l-M_{l-b}$, taking negative indices as zero. This follows by multiplication by the factor, which raises the lowest degree by exactly $b$. The case of two identically zero entries also satisfies (4). Conversely a unit gives zero quotient. For two nonunits without a common factor, choose a linear coordinate making both regular in $t_n$ and apply Weierstrass preparation. The two monic polynomials have a nonzero resultant in the first $n-1$ variables, belonging to the ideal. A zero resultant would give a common factor by Gauss's lemma over the factorial ring of convergent power series in those variables. Division by the first polynomial makes the quotient a module generated by at most its degree many elements over the ring of the first $n-1$ variables modulo the resultant. Truncating in those variables alone already bounds the dimension by $O((1+l)^{n-2})$, by the same order calculation for a single nonzero factor. This contradicts (4) for large $l$.

Use for the Taylor coefficients in the matrix the following numerators, each divided by $\alpha!$
$$
       \partial^\alpha V(x)-\sum_j \ell_j(x)\partial^\alpha P_j(x)
                   +\sum_j u_j\partial^\alpha P_j(x).            \tag{5}
$$
The subtracted numbers $\ell_j(x)$ are frozen at the center. All derivatives in (5) act only on the original pair and the jump pairs. The coefficients are globally single-valued, and varying $u$ is exactly the constant shift in (3) at this center. The vanishing minors of (4) therefore give a countable family of polynomials in $u$ with single-valued holomorphic coefficients.

Here are details that ensure the elimination gives a nontrivial equation. For each integer $s\ge1$ use the minors for $0\le l\le s$ and ask for a polynomial identity expressing 1 as their sum with polynomial multipliers of degree at most $s$. Equating coefficients gives a finite linear system $A_s c=e_s$ with a fixed right side. For each $s$ the ordinary and augmented matrices attain their respective maximal ranks off proper analytic subsets of the full domain. By Baire's theorem choose a point of the given open set attaining all these maxima simultaneously. No common root $u$ exists there by (4). The weak Nullstellensatz gives a certificate for some finite $s$, since an identity in the ideal uses only finitely many generators and finite degrees. Hence for that $s$ the two maximal ranks coincide. Choose a maximal nonvanishing minor $H$ of $A_s$. Wherever $H\ne0$ the system remains consistent and a common root is impossible. This proves the lemma.

At any point, the zero set of $H$ has only finitely many local irreducible hypersurface factors. Take a small neighborhood where their representatives are irreducible and the germs of the original pair have determinations on the whole neighborhood. If one such determination vanishes on an open piece of a factor, it vanishes throughout the factor by the identity theorem. Shrink the neighborhood as necessary using local irreducible decomposition. Thus the union over the permitted determinations is locally a union of entire factors and is closed analytic, including at intersections. This last assertion holds for actual path determinations even though the lemma allowed the larger family (3).

## 3. Why the enlarged family fails on an open set

Take $n$ even and put $\nu=(n-2)/2$, $p=(n-1)/2$. The exterior scattered field is a sum of single layers over the connected source walls with the physical conormal densities, using a constant times
$$
                s^{-\nu} H_\nu^{(1)}(ks),\qquad s^2=(X-y)^2 .
$$
The physical conjugate uses the incoming kernel and conjugated density. By the [integer-order series](https://dlmf.nist.gov/10.8), an increment of $2\pi i$ in $\log s^2$ adds a constant nonzero multiple of $s^{-\nu}J_\nu(ks)$, entire in $s^2$, to each kernel, with the corresponding signs and factors. The turn number is constant on each connected wall. Use the resulting integrated pairs as $P_j$ and take $\ell_j=(2\pi i)^{-1}\log((X-y_j)^2)$ at one fixed point $y_j$ of that wall. These choices give (5).

Discard components whose individual outgoing layers are zero in the exterior, as their continuations and corresponding jumps there vanish. In detail, a zero outgoing far amplitude has zero Fourier integral of its density on the real frequency sphere. The regular kernel is a constant times the integral of plane waves over that sphere, so the regular jump is identically zero as well. The remaining individual far amplitudes are linearly independent over $\mathbb C$. A relation gives a vanishing sum of exterior fields by Rellich's lemma. A term with nonzero coefficient then extends through its own solid by the other terms. It is entire and outgoing and must vanish. Here connected exterior and the disjoint material components allow the extension. The same independence holds for the conjugate family. At least one component remains since a plane wave cannot vanish on the obstacle.

Use $X=r\theta$, $\theta^2=1$, and the direct roots $s=r-\theta\cdot Y+O(1/r)$ for source points $Y$, uniform on compact angular charts. On any bounded connected chain of such charts leading to a real angle the direct branches are reached for large positive real $r$, then by varying $r$ in a small sector around that ray. The complex unit quadric is connected for $n\ge2$. These points lie in $\mathcal E$ since $s^2/r^2$ stays near one. Other determinations are covered by (3).

Choose an open angular ball with compact closure on which $\Im(d\cdot\theta)>1$, and restrict $r$ to a small open sector in the first quadrant so that for $r=R+iy$,
$$
        \delta R<y<2\delta R,\qquad
                     \Im(r d\cdot\theta)>y+cR
$$
with $\delta,c>0$. Such angles exist by taking an imaginary part parallel to $d$ and a perpendicular real part of the required length. We claim no common hypersurface germs for (3) occur here for sufficiently large $R$.

Suppose otherwise along a sequence, with possibly different complex shift vectors $a$. Write $N=1+\max_j|a_j|$ (or 1 for the empty vector). Use $W,W^*$ for the two shifted scattered entries. They are paired by the same shifts even though those shifts may be complex. On fixed angular charts in this sector and down to the positive ray, the [Hankel expansions](https://dlmf.nist.gov/10.17) give exact representations
$$
 \begin{aligned}
      W   &=N r^{-p}(e^{-ikr}A+e^{ikr}B),\\
      W^* &=N r^{-p}(e^{-ikr}C+e^{ikr}D_0).
 \end{aligned}                                                       \tag{6}
$$
The coefficients are bounded holomorphic functions differing from their leading angular functions by $O(1/|r|)$ uniformly after normalization. This follows by splitting the regular kernel into the two Hankel kernels, factoring their exponential signs before integrating and using the displayed distance expansion. In particular the second incident modulus $|e^{-ikr d\cdot\theta}|$ forces $N\ge c_1 |r|^p e^{kcR}$. After selection the vectors $a/N$ converge to a nonzero complex vector and the starting angles converge to $\theta_0$. In (6) the limiting leading functions $A_0,C_0$ are nonzero as analytic functions. Each is a linear combination, with nonzero coefficient vector, of the individual far amplitudes or their conjugated versions, at one of the two angular signs. Independence on any open complex angular patch follows by continuation to the real sphere. In particular $G=A_0 C_0$ is not identically zero.

We adapt the [product argument at complex infinity](../scratchpad2/complex-infinity-all-dimensions.md), Section 1. At joint zeros $WW^*=1$, so
$$
             (A+e^{2ikr}B)(C+e^{2ikr}D_0)
                             =r^{n-1}e^{2ikr}/N^2 .             \tag{7}
$$
Thus $G(\theta_0)=0$. In angular coordinates take a complex line through $\theta_0$ on which $G$ is nontrivial and a small closed line disk centered there with $|G|\ge 4b>0$ on its boundary. Use parallel disks through the starting angles, still with $\Im(d\cdot\theta)>1$ and with the same radius. When $n=2$ this is just a disk in the one angular coordinate.

For each sequence member keep $a$ fixed. Continue $r$ horizontally from $R+iy$ to $L+iy$ where
$$
                     L^{n-1}=b N^2 e^{2ky}.
$$
In particular $L/R\to\infty$. On this segment the left side of (7) tends uniformly to $G$ on the disks, and the right side has modulus at most $b+o(1)$. Thus there are no boundary roots on the whole segment. The roots in the line disk are a finite collection, counted with multiplicity. The product of the first shifted total field over these roots is holomorphic in $r$ on a connected thin neighborhood of the segment by Weierstrass preparation or the symmetric functions of the roots. It vanishes identically near the start. Indeed intersecting the joint hypersurface germ with the radial and line coordinates leaves dimension at least one, and the finite root condition excludes a vertical curve at one fixed $r$. Therefore the product vanishes all along the segment. At a root where the first total vanishes, (7) implies the second vanishes too.

At the endpoint, however, $N |L+iy|^{-p}e^{ky}\le b^{-1/2}$. Both scattered terms are bounded by (6), whereas the second incident exponential is unbounded uniformly on the angular disk since $y/L\to0$. This contradiction proves the claimed open exclusion for all complex shifts. The lemma of Section 2 proves Theorem 1.

The proof remains valid when the exterior field has a Green representation by both single and double layers on smooth inner parallel surfaces to the original walls, wherever the field continues physically into a collar. Treat the two layers on each surface together. Differentiating the regular kernel in the source normal still gives an entire function of $X$. In (6) the source derivative of the distance is bounded and has its limiting angular factor with $O(1/|r|)$ error, so the same expansion holds with the combined far amplitudes. The argument discarding a zero component uses the differentiated plane-wave formula for its jump.

## 4. From individual paths to arbitrary sequences

For clarity we give the projection argument, extending [the connected-wall proof](../scratchpad2/uniform-even-complex-confinement.md), Section 3. Consider any product chart
$$
             |\xi|>T_0,\qquad b\in B
$$
in the continuation domain, with $B$ an open ball of $n-1$ variables. Assume each vertical fiber (fixed $b$) of $Z$ is discrete and no continuing germ can escape along a path with $|\xi|\to\infty$, $b\to b_*\in B$. We claim that the set of $b_*$ admitting **sequences** of points of $Z$ with these limits is open and closed in $B$.

Closedness follows by diagonal selection. At a proposed cluster value $b_*$ take $T>T_0$ whose circle is free of points over $b_*$. By Theorem 1 and compactness, a smaller base ball about $b_*$ has no points over that circle either. Restrict to $|\xi|>T$ over this ball. The projection is locally described by monic polynomials by Weierstrass preparation. Remove from the ball the discriminants of a countable cover of such charts, taking reduced polynomials. These exceptional sets are countably many local analytic pieces of positive complex codimension. The remaining values are dense and any two can be joined in the ball by a polygonal path of such values. One can also end at $b_*$ with all earlier values regular. Indeed the intermediate vertices ruled out by an open segment from either fixed endpoint lie on radial extensions of real codimension at least two pieces and have measure zero, as seen on a countable collection of smooth strata and bounded dilation intervals. In one complex dimension this just avoids countably many points.

Any inverse branch lifts such a path up to its endpoint. At a proposed stop a bounded subsequence has a cluster point on the curve by local closedness and exclusion of the lower circle. A small circle isolating that root in the limiting fiber stays free of roots over nearby base values. A tail entering that circle stays inside and converges to the root. At a regular value it continues by local inversion. Without a bounded subsequence the lifted path would escape, contrary to hypothesis. Along the regular path, a determination carrying the joint germ at the start continues the zero identities by local uniqueness of the regular branch. At a regular starting point one takes any such determination.

Thus the cardinality over regular values is constant, by lifting in both directions. If it were finite, lift all of them towards $b_*$ along the same path. Surround the finitely many terminal roots by disjoint isolating disks. Near $b_*$ these disks contain at least the full regular cardinality, counted with multiplicity, by constancy of the local root counts and the lifted tail. The same conclusion for zero regular cardinality uses no disks. Any further roots outside would persist at nearby regular values by the local polynomial description. Thus no escaping sequence could exist there. It follows that every regular fiber is infinite and unbounded, by discreteness and the empty lower circle. Density and diagonal selection now give the cluster property throughout the smaller ball.

For (1) use $\xi=z$ and $b=w$ locally in $E^*$ with $T_0$ outside the source. There is no vertical piece. Indeed an open part of such a line would carry one determination locally, and continuation with fixed $w$ to a ray of maximal incident growth would put a term of size $\exp(k|z|/2+O(1))$ against scattered terms bounded by $\exp(O(\sqrt{|z|}))$ on fixed turns. The [finite free coordinate theorem](../scratchpad2/unrestricted-positivity.md) rules out each escaping path with $w$ tending to an interior value. It allows arbitrarily many components, since along the last part in a small $w$-disk all relative logarithmic shifts are fixed. Therefore any cluster value would give every $w\in E^*$ by connectedness. But [the uniform quadratic bound](../scratchpad2/all-dimensional-complex-confinement.md) gives
$$
           |zw|\le C(1+|z|+|w|)                                   \tag{8}
$$
on all these germs. This excludes sufficiently large finite cluster values. Compactness gives (1), and reversing the roles proves its counterpart.

For analytic walls, extend the physical solution through a collar by analytic boundary regularity and use the Green representation on inner parallel walls of a slightly smaller solid. The exterior $E'$ of that solid contains the closure of $E$ in the finite plane. Theorem 1 applies to this representation by the last paragraph of Section 3. The fixed-path argument just used still applies, since the differentiated kernels have the same fixed-turn growth in the free coordinate and the total far amplitude is unchanged. More explicitly, in the [path proof](../scratchpad2/unrestricted-positivity.md) the two log coefficients on a free product are entire regular-kernel integrals with the source derivative included. They give the same Herglotz waves by the differentiated plane-wave representation. In (8) we only need the case of both coordinates outside a fixed large disk. There the inner representation agrees with the original one on corresponding determinations. To see this, at a point there compare with a fixed path coming from the large physical exterior. Any other path changes logarithms by one integer per wall. On moving a wall inward the integrated regular jump for that wall is unchanged by Green's identity in the thin collar, using the scattered field and the regular kernel there. All integer changes can be realized on the original exterior product by moving one coordinate around the individual components. Equivalently one may apply the large-coordinate estimates directly to the differentiated layers.

Thus (1) holds on the enlarged product. If a coordinate tended to infinity over the original product, (8) would bound the other coordinate, which would then lie in a fixed compact subset of the corresponding enlarged exterior. This contradicts (1). The resulting bounded set of pairs has compact closure in the enlarged product. The analytic union there has no vertical or horizontal pieces anywhere, since at any fixed coordinate a line identity can be continued through the connected opposite exterior to a growing ray. In a neighborhood of each point of the compact closure of the pairs, local polynomial preparation bounds the number of partners in either projection. Summing the degrees over a finite cover gives (2). This proves Theorem 2.

## 5. A wall making arbitrarily many turns

For $0<\alpha<1/4$ irrational let $W$ be the image of the unit disk by
$$
                     F(t)=t(1-t/2)^\alpha ,
$$
using the branch positive in the second factor at zero. Take any nonempty admissible $K$ inside $|x|\le1/3$ and any common components $A$ outside $|x|\le3$, possibly none, with both configurations admissible. Then one prescribed wave distinguishes
$$
                          A\cup K,\qquad A\cup W
$$
at every frequency. No analyticity of $A,K$ is required.

In fact $F$ is regular and one-to-one through the unit circle. On $|t|\le11/10$ the quantity $\Re(tF'/F)=1-\alpha\Re(t/(2-t))$ is positive, using the removable value at zero. On each circle the argument therefore increases strictly through one turn, and the argument principle gives univalence. The wall contains the disk of radius $2^{-1/4}$ in its interior and lies inside radius 2.

Under agreement continue the physical zero identity by
$$
                       z=F(t),\qquad w=F(1/t),
$$
starting at $t=1$. Go along the real segment to $19/10$ and then around $|t-2|=1/10$ any number of times. On the segment the $z$ modulus is at least $20^{-1/4}$ and on the circle at least $(19/10)20^{-1/4}$. On both pieces the $z$ modulus is at most $21/10$. The $w$ modulus along both paths is at least $(10/21)2^{-1/4}>1/3$ and less than 2. Thus both coordinates remain in compact subsets of the corresponding true exteriors, including after further turns.

On every return $w$ is unchanged while $z$ is multiplied by $e^{2\pi i\alpha}$. Infinitely many distinct values of $z$ accumulate in the product at that same $w$. By Theorem 1 the intersection with this line is analytic locally, so there must be a vertical piece. This was excluded in Section 4. The turns here are genuine. The argument of $z$ changes by $2\pi\alpha$ per loop, so the $z$ coordinate winds indefinitely around the inner solid. Assuming that only a single fixed determination occurs near the accumulating pairs would miss this case.

## 6. Higher dimensions

Here is the consequence of Theorem 1 for the location of the common hypersurfaces. Let $X_j\in Z$, $X_j/\lambda_j\to h\ne0$, $|\lambda_j|\to\infty$. Then $h^2=0$, the ratios $X_j^2/\lambda_j$ stay bounded, and every limit $c$ of these ratios satisfies
$$
                 c\in \widehat{2h\cdot\Sigma}
                              \ \setminus\ (2h\cdot D).          \tag{9}
$$
Here $D$ denotes the open material and the hat fills the bounded complementary components of a compact planar set. Odd dimensions are covered by [the odd-dimensional theorem](../scratchpad2/uniform-odd-complex-confinement.md). In even dimensions (9) removes the connected-wall assumption of [the previous result](../scratchpad2/uniform-even-complex-confinement.md).

The [uniform quadratic bound](../scratchpad2/all-dimensional-complex-confinement.md) gives $|X^2|\le C(1+\|X\|)$, proving the first two assertions. Suppose $d\cdot h\ne0$, normalize by $\xi=d\cdot X$ so the limiting $h$ has $d\cdot h=1$, and pass to a convergent ratio $q=X^2/\xi$. Write $Y=X/\xi$. On $d\cdot Y=1$ use $Y^2=q/\xi$ and $n-2$ other coordinates $\beta$ near $h$. These are valid local coordinates because a nonzero null vector cannot be parallel to the real vector $d$. Near any limiting $(q,\beta)$ with $q\notin 2h\cdot\Sigma$ we have a product $|\xi|>T_0$, $b=(q,\beta)\in B$ on which
$$
                   (X-y)^2=\xi(q-2Y\cdot y+y^2/\xi)
$$
is uniformly comparable in modulus to $|\xi|$ for all source points. If the product meets $\mathcal E$, it belongs to that component by connectedness. If it does not, it contributes no cluster values.

No vertical piece is possible by the incident exponential on an imaginary $\xi$ ray against the fixed-turn scattered bound $\exp(O(\sqrt{|\xi|}))$. The [finite free limit exclusion](../scratchpad2/complex-infinity-all-dimensions.md), Sections 2–4, excludes an escaping lift with convergent base inside the product. On such a tail the logarithms of the parenthetical factors can be chosen locally near the limiting base, leaving fixed relative turn offsets. Thus Section 4 above applies to all determinations together. If the limiting $q$ were outside the filled projection, move it with the same limiting direction through the unbounded component of the complement of $2h\cdot\Sigma$. The cluster property is open and closed there and hence persists to arbitrarily large finite $q$, contrary to the uniform quadratic bound at the fixed direction.

If $d\cdot h=0$, normalize instead by $\xi=e\cdot X$ for a real vector $e$ with $e\cdot h\ne0$. On $e\cdot Y=1$ use coordinates $Y^2,\eta=d\cdot Y,\beta'$ near the normalized $h$. They are independent since the complex span of $d,e$ contains no nonzero null vector perpendicular to $d$. Suppose the limit of $q=X^2/\xi$ lies outside the filled projection. Choose a polynomial $P$ of modulus greater than one at the limit and strictly below one on the projected sources, by polynomial separation in the plane. Take the chart small enough to retain the strict source bound on all nearby limiting directions. For a small fixed $\epsilon>0$ on $|\eta|=\epsilon$, the nonperpendicular result just proved excludes $|P(q)|\ge1$ for bounded $q$ and sufficiently large $|\xi|$, by compactness. Choose $M$ so large the uniform quadratic bound excludes $|q|=M$ in the chart.

Fix $\xi,\beta'$ at a proposed sequence point and intersect $Z$ with this two-variable slice in
$$
             |q|<M,\qquad |P(q)|>1,\qquad |\eta|<\epsilon .
$$
The slice near the point has dimension at least one. The strict source bound keeps the closed region away from the source quadrics at large $|\xi|$. By Theorem 1, closedness and the two exclusions, the positive-dimensional part can have boundary only at $|P(q)|=1$. A maximum of $|P(q)|$ above one would be attained inside, forcing constant $q$ on a positive-dimensional component, impossible since it would fill an $\eta$ disk and reach its forbidden edge. This gives the upper inclusion. Scaling back preserves planar filled projections.

Finally, every access in $\mathcal E$ avoids $(X-y)^2=0$ even for $y\in D$. For $X=x+it$ the real solutions in $y$ form the sphere $y=x+v$ with $v\perp t$ and $|v|=|t|$, varying continuously as a compact set and starting outside the material. This sphere cannot enter $D$ without touching $\Sigma$. If $c=2h\cdot y$ for an interior point, the functions $(X_j-y)^2/\lambda_j$ of the real variable $y$ converge in $C^1$ locally to $c-2h\cdot y$. The real and imaginary parts of $h$ are independent, so a zero persists on a small real two-disk through that interior point, a contradiction. This proves (9).

**What worked.** At a common hypersurface the ranks of all the truncated multiplication matrices drop. Testing the larger complex family on one angular chart makes elimination possible on the full continuation domain. Local analytic finiteness then turns an exclusion for a single path into one for arbitrary sequences. The [exact checks](check_component_windings.py) illustrate the order test, the frozen logarithms and the example of Section 5.

**Limit.** No explicit derivative order or effective value of $N$ was obtained. Even a bounded analytic curve with finitely many partners can terminate on the boundary of the continuation domain. The argument does not exclude every additional physical zero wall for two prescribed waves.

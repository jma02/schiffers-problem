# Can common extra obstacles turn a one-wave match into a two-wave match?

Fix $k>0$ in $\mathbb R^n$, $n\ge2$. Use bounded nonempty sound-soft solids with $C^2$ boundary and connected exteriors. Denote the total field of an obstacle $D$ at direction $d$ by $U_D(d)$. All patterns are full and complex.

Start with two distinct obstacles $D_1,D_2$. Let $G$ be the unbounded component of their joint exterior. Write $E_i$ for the individual exteriors. Take a nonempty connected component $C$ of $E_i\setminus\overline G$ for one index $i$. Put
$$
   X=\{u\in H^1_0(C;\mathbb R):(\Delta+k^2)u=0\},\qquad h=\dim X .
$$
We allow any added material $A$ with $\overline A\subset G$, separated from the old obstacles, such that $D_1\cup A,D_2\cup A$ are admissible. We also allow $A=\varnothing$. There is no bound on its size or number of components. The old obstacles may already contain common material.

## 1. Keeping the original measurement

**Theorem 1.** Suppose $h\le5$ and $D_1,D_2$ match at a direction $c$. If $D_1\cup A,D_2\cup A$ match at two distinct directions $a,b$, then

1. $c\in\{a,b\}$.
2. The full pattern at $c$ of **all four obstacles is identical**.
3. Each component of $A$ has Dirichlet multiplicity at least two at $k^2$, and the old common total at $c$ vanishes on its whole boundary.
4. There are only **finitely many** possible $A$ and unordered pairs $\{a,b\}$.

In particular, adding any number of small components having first Dirichlet eigenvalue above $k^2$ cannot yield a two-wave example this way. Even one component of the addition with multiplicity zero or one suffices for exclusion. Another consequence holds when the list of obstacles for the original measurement contains no proper enlargement of $D_i$ by separated material. Then no nonempty addition works. This last conclusion needs a result about the original list, beyond mere finiteness.

**Proof.** Removing $\overline A$ from $G$ leaves a connected unbounded open set. Paths can be detoured around the finitely many added components in disjoint thin connected exterior collars contained in $G$. Each component has connected boundary by the connected-exterior assumption. Hence the same $C$ is a region of disagreement for the enlarged pair as well. Explicitly the new unbounded exterior is $G\setminus\overline A$, and intersecting the complement of its closure with $E_i\setminus\overline A$ gives $E_i\setminus\overline G$. All three fields
$$
       U_{D_i}(c),\qquad U_{D_i\cup A}(a),\qquad U_{D_i\cup A}(b)      \tag{1}
$$
therefore restrict to the complexification of $X$ by the [zero trace argument](two-prescribed-eigenspaces.md).

The three scattered waves of (1) have complex rank at most two. Otherwise the three totals would have six independent real and imaginary parts in $X$. Indeed any real relation continues from $C$ through the connected exterior $E_i\setminus\overline A$ to infinity. The real part of the incident sum would decay, hence vanish by averaging its square. The scattered sum would be purely imaginary and outgoing, hence zero. The last two scattered waves are independent, since no nonzero two-plane sum can vanish on a whole bounded obstacle boundary.

Express the first scattered wave in the other two and subtract the corresponding total fields. The result is a sum of at most three plane waves, zero on $\partial C$. If nonzero, division by one term makes the other two terms, of constant lengths, sum to a fixed nonzero complex number on $\partial C$. Intersection of circles leaves at most two choices. Thus an exponential in a nonzero difference direction takes finitely many values on $\partial C$, impossible by following perpendicular lines from an open ball of $C$ to the boundary. The cases of one or two terms are immediate. Hence the incident identity selects precisely one of the two signed directions, with coefficient one. This proves items 1 and 2.

By exterior uniqueness the old total at $c$ is zero on $\partial A$. Its real and imaginary parts on each component of $A$ are independent by continuation in $E_i$ and the traveling incident term at infinity. This proves item 3. Each $D_i\cup A$ belongs to the [finite list](../scratchpad/finitely-many.md) for the original measurement at $c$, which gives only finitely many $A$ by taking the set difference. For each enlarged pair the [direction count](how-fast-two-matching-directions-separate.md) gives at most two matching directions. This proves item 4.

The same argument uses just the three measurements and the common passage to infinity. For example, if one comparison uses common auxiliary material $A_0$ and another uses $A_1$, items 1 and 2 still follow if their two aligned exteriors for side $i$ have an unbounded common component containing $C$. For a fixed first comparison, the second obstacles then both belong to the original finite list. Item 3 as stated uses addition of material.

## 2. Tests using extension of the solutions in $C$

Here we no longer assume a match for the original obstacles. Let $Y\subset X$ consist of the real solutions that extend as Helmholtz solutions throughout $E_i$. There is no condition at infinity on this extension. Let $Y_0\subset Y$ consist of those whose extensions tend to zero at infinity. Put
$$
                s=h-\dim Y,\qquad s_0=h-\dim Y_0 .
$$
These numbers refer to the old obstacle and $C$, independently of $A$. Extension is unique by connectedness. In particular $s\le s_0$.

**Theorem 2.** Suppose the enlarged pair matches at two distinct directions $a,b$, possibly opposite. Then

* $s_0\ge4$ for nonopposite directions, and $s_0\ge2$ in all cases.
* Every component $B$ of the added material has real Dirichlet multiplicity $h_B$ at $k^2$ satisfying
$$
                               h_B+s\ge4 .                           \tag{2}
$$
* At least $\max(0,2-s)$ complex linearly independent incident combinations of $e_a,e_b$ already give equal patterns for $D_1,D_2$ and keep those same patterns after adding $A$.

Thus if $s_0\le1$ even a **single** match is impossible, and if $s_0\le3$ only opposite directions can give a two-wave match. If $s=0$ no addition can create a new matching pair. If $s=1$ and the two old far-field differences are linearly independent as functions of the observation direction, no addition can give a match at those two directions.

**Proof.** The four real and imaginary parts of the two enlarged totals on side $i$ span a four-dimensional real subspace $V\subset X$. This uses the [independence proof including opposite waves](two-prescribed-eigenspaces.md). On the exterior of $D_i\cup A$ the extension of any member of $V\cap Y$ must agree with its physical linear combination, by continuation from $C$. In particular it vanishes on $\partial A$. Restriction to the interior of any one added component $B$ is injective by continuation throughout $E_i$. This proves (2) since $\dim(V\cap Y)\ge4-s$.

For a decaying extension the real incident combination must decay and hence vanish identically. The map from the four coefficients to the real incident combination has rank four for nonopposite directions and rank two for opposites. Thus $\dim(V\cap Y_0)$ is at most zero or two respectively. For a single wave its two incident parts are independent. This proves the assertions about $s_0$.

The complex span of the two total fields meets the complexification of $Y$ in dimension at least $2-s$. For each member the continuation across $A$ still has zero trace on $\partial D_i$ since the addition is separated. It has the same incident part and outgoing correction at infinity, so it gives the original physical solution of $D_i$ for that combination. To see the assertion for the other obstacle, in $G$ use this continuation, and in the exterior of $D_{3-i}\cup A$ use the other enlarged total. These definitions agree on $G\setminus\overline A$ by the match and together cover $E_{3-i}$. They give the old solution there by the same uniqueness argument.

## 3. How to check extension in a nested comparison

Take $D_1=K\Subset W=D_2$ with connected $C=W\setminus\overline K$, and choose side $i=1$. For a real $f\in X$, form
$$
 p_f(x)=\int_{\partial W}\Phi_k(x,y)\partial_{\nu_W}f(y)\,dS_y,
                              \qquad x\in W ,
$$
as in [the interior test](exact-interior-test-for-any-two-obstacles.md). Then
$$
 \begin{aligned}
       f\in Y &\ \Longleftrightarrow\
                    p_f\text{ has an entire Helmholtz extension},\\
       f\in Y_0 &\ \Longleftrightarrow\
                    p_f\text{ has such an extension tending to zero at infinity}.
 \end{aligned}                                                       \tag{3}
$$
Indeed Green representation on $C$ gives $f=p_f+z_f$ where $z_f$ is the layer from the inner boundary with normal pointing out of $C$. It is outgoing in $E_1$. An extension of $p_f$ therefore gives one of $f$, real by continuation of its imaginary part from $C$. Conversely an extension of $f$ minus $z_f$ glues to $p_f$ on $W$ since $E_1\cap W=C$. They cover all space. The decay assertion follows from $z_f=o(1)$.

For example every $p_f$ that is a superposition of plane waves with a smooth density on the sphere gives a mode in $Y_0$. Such a superposition decays uniformly at infinity by cutting off small caps around the two stationary directions and integrating by parts on the rest. In a concentric spherical shell the angular expansion of $f$ uses only finitely many spherical harmonics, since the angular energy of degree $l$ on an outer radius $b$ is at least $l(l+n-2)/b^2$ times the squared norm of that mode. The radial solutions of each retained order extend for all larger radii and decay there by the Bessel asymptotics. Hence $s_0=0$, excluding even one plane wave with arbitrary added components.

For a different use of (3), if a four-dimensional shell has just one nonzero mode known to extend through $E_1$, then $s\le3$ and every added component must resonate at $k^2$ in any two-wave example. If that mode also decays, the only possible directions are opposite. With three such extendible modes even without decay, $s\le1$ and at least one mixture already matches without the addition.

## 4. A direct exclusion for confocal shells in every dimension

For $s_1<s_2$ let the inner and outer walls be
$$
                     \sum_{j=1}^n\frac{x_j^2}{a_j+s_l}=1,
              \quad l=1,2,\qquad \min_j(a_j+s_1)>0 .
$$
The $a_j$ need not be distinct. **One prescribed incident plane wave distinguishes these choices even after adding arbitrary common material outside the larger ellipsoid.** Here a short operator argument avoids computing any extension dimensions or separated eigenfunctions. It is related to the [separable chamber argument](../scratchpad/free-chambers-separable-walls.md). In the present case the shell has the true inner wall as part of its boundary.

Define
$$
  P=\sum_{i<j}(x_i\partial_j-x_j\partial_i)^2+\sum_j a_j\partial_j^2
       =\operatorname{div}(T\nabla),\qquad
  T=|x|^2 I-xx^t+\operatorname{diag}(a_1,\ldots,a_n).
$$
This commutes with $\Delta$. It preserves the Dirichlet eigenspace on the shell. For the boundary assertion, in collars of the two walls solve the level equation for $s=s(x)$ and put
$$
        N_j=x_j/(a_j+s),\qquad \lambda=|x|^2-s .
$$
Direct differentiation gives
$$
               TN=\lambda N,\qquad
               \nabla s=2N/|N|^2,\qquad N\cdot\nabla\lambda=0 .
$$
For a smooth eigenfunction $f$ the field $(T-\lambda I)\nabla f$ is tangent to every nearby level and vanishes at the wall. Its divergence there is zero. Tangential derivatives vanish there, and differentiating its zero normal component along the normal gives zero since the field itself vanishes there. In
$$
 P f=\lambda\Delta f+\nabla\lambda\cdot\nabla f+
                           \operatorname{div}((T-\lambda I)\nabla f)
$$
the other two terms also vanish there by the Dirichlet and Helmholtz equations. Smoothness up to the walls follows from their smoothness by elliptic regularity. This proves preservation.

If a wave matched, the smaller configuration's physical total field $U$ on $C$ would belong to this finite-dimensional eigenspace, complexified. A nonzero polynomial $Q$ would satisfy $Q(P)U=0$ there and hence throughout the connected physical exterior. Translations and infinitesimal rotations preserve the $O(|x|^{-(n-1)/2})$ decay of the outgoing part under every fixed finite product of their generators. For instance differentiate the usual Green representation on a fixed large sphere. The radial phase has zero angular derivative and the smooth angular amplitudes and their derivatives have the same uniform bound.

On the incident wave, $P^j e_d$ is $e_d$ times a polynomial of degree $2j$ with homogeneous top part
$$
                        (-k^2)^j(|x|^2-(d\cdot x)^2)^j .
$$
This follows by induction since the only degree gain of two occurs when both rotation derivatives hit the exponential. Along a ray perpendicular to $d$, the leading term of $Q(P)e_d$ therefore cannot decay, even for constant $Q\ne0$. This contradicts the relation on $U$. The same proof works for any nonzero finite sum of distinct incident waves by taking a generic ray and separating the leading trigonometric sum.

**What worked.** The old waves and any proposed new waves have to fit in the same space on the unchanged region. Each independent solution continuing through the added material gives an independent Dirichlet mode inside every one of its components. For confocal shells a differential operator supplies a direct contradiction at infinity.

**Where this stops.** The finiteness in Theorem 1 concerns additions to fixed obstacles. It leaves open which of the finite additions work, and the argument needs the original walls to stay fixed. Theorem 2 can be silent when few solutions extend. The confocal argument uses preservation of both walls.

[Checks](check_adding_material.py) test the dimension bounds and the confocal identities with exact arithmetic.

# Six local solutions suffice for finiteness, including opposite waves

**Theorem.** Both finiteness results in [Theorems 1 and 2 for six solutions](six-solutions-and-nonparallel-directions.md) hold for **every pair of distinct incident directions**, including opposite ones.

More explicitly fix $k>0$ in $\mathbb R^n$, $n\ge2$, and use bounded nonempty $C^2$ sound-soft solids with connected exteriors. Fix a bounded connected nonempty open region $C$ of real Dirichlet multiplicity at most six at $k^2$. There are only finitely many choices of $D$ and an unordered pair of distinct incident directions with $C$ in the exterior of $D$ and both total fields zero on $\partial C$, if either a common enclosing ball or a common bound on the number of connected boundary components is imposed on $D$. One may include all competitors giving the same two full complex patterns, without a bound on the competitors. In the plane one may instead fix two transverse analytic crossing germs with their exposed sector and at most six independent local solutions vanishing on both. Then the same finiteness of matching triples holds.

We prove two statements. First the [common zero patch theorem](common-zero-patches-of-four-real-fields.md) holds for opposite plane waves. Second, for the component-count bound it suffices to study the possible blocking walls near a fixed path and a single enclosing sphere. No directional estimate on the extent of a bounded component is needed.

## 1. Two opposite waves still constrain every possible common patch

Let $U_+,U_-$ be the total fields of one fixed obstacle $D$ in the directions $d,-d$. In its connected exterior $E$ take the real four-vector
$$
            F=(\Re U_+,\Im U_+,\Re Z,\Im Z),\qquad
            Z=U_+-\overline{U_-}.
$$
This is an invertible real change of the original four rows. We seek a nonzero real analytic function on $E$ vanishing on every open $C^2$ hypersurface patch where $F$ takes values in any fixed real two-plane through zero. The plane may change with the patch.

We use the determinant and resultant of [equations (1)–(2) in the common patch proof](common-zero-patches-of-four-real-fields.md). Recall their meaning in any two coordinates $X,Y$ on a two-dimensional slice. With an invertible frame $[F,F_X,F_Y,F_{XY}]$, write the coordinates of $u^2F_{XX}+2uvF_{XY}+v^2 F_{YY}$ as $(A,B,C,Q)$. In this note the coordinates are already **divided by the frame determinant**. For a curve on a patch, parametrized as $Y=Y(X)$ with slope $z$, the conditions are
$$
             Q(1,z)=0,\qquad z'=z B(1,z)-C(1,z).                    \tag{1}
$$
Differentiate the first along the curve using the second. The vertical chart interchanges $X,Y$. The homogeneous formula there is
$$
  R=(u^2+v^2)(u\partial_X+v\partial_Y)Q
               -(-vB+uC)(-v\partial_u+u\partial_v)Q .
$$
For $u=1$ and $Q(1,z)=0$, this is $1+z^2$ times the differentiated equation, by homogeneity. To show that the resultant is nonzero at a point we will check the incompatibility at every complex projective root of $Q$, avoiding isotropic roots $1+z^2=0$. We use the undivided determinant formula for analyticity. An invertible **constant** change of the four rows does not change the coordinates or the test for a zero resultant.

Choose the origin inside the obstacle. For a unit vector $e\perp d$ take coordinates
$$
                s=kd\cdot x,\qquad t=k|x|
$$
on planes parallel to $\operatorname{span}(d,e)$, keeping the remaining linear coordinates fixed. These are local coordinates off $x\cdot e=0$. We use either these coordinates or their linear combinations. The coordinate differential operators have coefficients analytic on $E$ after clearing powers of $x\cdot e$. Thus multiplying the undivided determinant and resultant product by a sufficiently high power of $x\cdot e$ gives a real analytic function on all of $E$, zero also on the exceptional hyperplane. On each patch with nonsingular frame the slice is transverse, since otherwise $F,F_X,F_Y$ would all be in the two-plane. Hence vanishing on all the stated patches is automatic. It remains to find $e$, coordinates and points proving nonidentity.

On the central plane consider the rays
$$
        \theta(\lambda)=\lambda d+\sqrt{1-\lambda^2}\,e,
             \qquad -1<\lambda<1,\qquad \lambda=s/t .
$$
Write $p=(n-1)/2$, $b(t)=(\cos t,\sin t)^t$ and $j(t)=b'(t)$. The far-field expansion on this half-plane gives real matrices depending analytically on $\lambda$ with
$$
 \begin{aligned}
   (\Re U_+,\Im U_+)^t&=b(s)+t^{-p}\left(N(\lambda)b(t)+O(t^{-1})\right),\\
   (\Re Z,\Im Z)^t&=t^{-p}\left(M(\lambda)b(t)
                         +t^{-1}M_1(\lambda)b(t)+O(t^{-2})\right).
 \end{aligned}                                                       \tag{2}
$$
The same expansions can be differentiated through three derivatives in $s,t$ on compact subintervals of $-1<\lambda<1$. Indeed the outgoing layer has an expansion in $e^{it}t^{-p}$ times inverse powers of $t$ by the large-argument Hankel expansion for its kernel on the compact source wall. Conjugation gives the incoming terms. The differentiated expansions follow by the Hankel derivative identities or the differentiated layer representation. Coefficients as functions of observation direction are analytic on the sphere and in particular bounded at the ends of the meridian.

### 1.1. A meridian with an invertible leading matrix

Suppose $M$ is invertible at some point on one of the meridians. Take
$$
       X=(s+t)/2,\qquad Y=(s-t)/2,\qquad
       A_X=-pI+(1-\lambda)M^{-1}M',\quad
       A_Y=pI+(1+\lambda)M^{-1}M' .
$$
We can choose $\lambda$ in an interval of invertibility so that neither $A_X$ nor $A_Y$ has zero symmetric part. Indeed if the symmetric part of $A_X$ vanished on an interval, then
$$
        (MM^t)'=\frac{2p}{1-\lambda}MM^t .
$$
Consequently $MM^t$ would be a nonzero constant matrix times $(1-\lambda)^{-2p}$ on that interval and hence on the whole meridian by analyticity, contradicting boundedness at $1$. For $A_Y$ the corresponding factor is $(1+\lambda)^{-2p}$, contradicting boundedness at $-1$. The exceptional sets thus have empty interior and are locally discrete where the matrices are defined.

At a point $s_0=\lambda t_0$, $t_0\to\infty$, multiply the lower rows by the constant matrix $t_0^p M(\lambda)^{-1}$. Subtract $t_0^{-p}N(\lambda)$ times the new lower rows from the first two. With $S=s-s_0$, $T=t-t_0$ bounded, the resulting upper rows equal $b(s)+O(t_0^{-p-1})$. The lower rows are
$$
 b(t)+t_0^{-1}
    \left[(S-\lambda T)M^{-1}M'-pT I+M^{-1}M_1\right] b(t)
        +O(t_0^{-2}).                                               \tag{3}
$$
The bounds include derivatives through three. The subtraction in the upper rows is important when $n=2$. The leading frame for $(b(s),b(t))^t$ is uniformly invertible, with columns
$$
        (b(s),b(t)),\quad (j(s),j(t)),\quad
        (j(s),-j(t)),\quad (-b(s),b(t)).
$$

Let $P_i,Q_i$ for $0\le i\le3$ be the frame coordinates of $F_{XX}+F$ and $F_{YY}+F$ respectively, in the changed rows. Each is $O(t_0^{-1})$ with its first derivatives. As in [the two-root calculation (3)–(4)](common-zero-patches-of-four-real-fields.md), the quadratic has roots close to the two axes. On them the two tests to first order are $\partial_X P_3-2P_2$ and $\partial_Y Q_3-2Q_1$, with errors $O(t_0^{-2})$. In (3) the leading perturbations of $F_{XX}+F$ and $F_{YY}+F$ are confined to the last pair of rows and equal
$$
                     2t_0^{-1}A_X j(t),\qquad -2t_0^{-1}A_Y j(t).
$$
Resolving in the leading frame gives $P_3=t_0^{-1}b^t A_X j+o(t_0^{-1})$, $P_2=-t_0^{-1}j^t A_X j+o(t_0^{-1})$, and $Q_3=-t_0^{-1}b^t A_Y j+o(t_0^{-1})$, $Q_1=-t_0^{-1}j^t A_Y j+o(t_0^{-1})$. The same estimates hold after one differentiation of the formulas. Thus at the marked point the two tests multiplied by $t_0$ are
$$
              3j^t A_X j-b^t A_X b+o(1),\qquad
              3j^t A_Y j-b^t A_Y b+o(1).                             \tag{4}
$$
All vectors on the right are evaluated at $t_0$. For a real matrix $A$ the trigonometric polynomial $3j^t A j-b^t A b$ vanishes identically only if its symmetric part is zero, as seen by using its two orthogonal eigenvectors. Choose a phase avoiding the zeros of both polynomials, and let $t_0$ grow along that phase modulo $2\pi$. Both tests are then nonzero, proving nonidentity.

### 1.2. The leading matrix is singular everywhere

The two real decaying rows cannot have their leading values in a **fixed** real line for every direction. Otherwise a nonzero real combination, of the form $\Re(c Z)$, would have zero leading amplitude. This combination equals $\Re(c w_+-\bar c\, w_-)$ for the outgoing scattered fields. Its two oscillating terms cannot cancel for all radii unless the outgoing amplitude vanishes. This is impossible by independence of the two scattered waves.

At the forward direction $d$ the leading matrix is nonzero. Indeed the outgoing amplitude of $Z$ is that of $w_+$, which is nonzero at $d$. To see this, if $\rho$ is the outgoing single-layer density of $w_+$, its forward value is a nonzero dimensional factor times $\int e^{-ikd\cdot y}\rho(y)\,dS_y$. This integral cannot vanish since the layer has trace $-e_d$ and the [flux identity (5)](opposite-waves-and-decaying-inputs.md) has strictly positive right side. Zero scattering would contradict the sound-soft condition.

Consequently some meridian has an interval with rank one and nonconstant image line of $M$. Otherwise all the meridians near $d$ would have the same constant line by continuity at $d$, then by analyticity on the sphere the line would be fixed everywhere. Choose a point on such a meridian with $\lambda\ne0$ where the line has nonzero derivative. Use $X=s,Y=t$.

We describe the limiting frame at $s_0=\lambda t_0$ for $t_0$ of a chosen phase. At the chosen $\lambda$ use constant linear combinations of the lower rows so the first leading row of $M$ is a unit row $m$, the second is zero and the derivative of the second is $m$. This is possible because locally a rank-one matrix is a column times a row, and the column and its derivative are independent. Multiply these two lower rows by $t_0^p,t_0^{p+1}$ respectively. In the last row the first correction from $M_1$ is a linear combination of $m b(t)$ and its quarter-period shift. Subtract the multiple of the preceding row to leave only the shifted part. Finally rotate the first two rows to remove the phase $s_0$. In the variables $S,T$ of (3) the limiting four-vector, with convergence through three derivatives on bounded neighborhoods, is
$$
       \left(\cos S,\ \sin S,\ g,\ (S-\lambda T)g+c h\right)^t,
       \qquad g=\cos(T+\phi),\quad h=\sin(T+\phi),                   \tag{5}
$$
where $c$ is fixed and real, while $\phi$ can be chosen freely by choosing $t_0$ modulo $2\pi$. This follows from $s/t=\lambda+(S-\lambda T)/t_0+O(t_0^{-2})$ in (2).

We check (1) directly for (5). Where $h\ne0$ the frame determinant is $h^2$. Write
$$
                    r=g/h,\qquad L=c+(c-\lambda)r^2 .
$$
The coordinates $B,C,Q$ of the second directional derivative at $(1,z)$ are
$$
              B=0,\qquad C=r(z^2-1),\qquad
              Q=-L+2z+(L-2\lambda)z^2 .                            \tag{6}
$$
For verification one can subtract the value of $S-\lambda T$ at the mark times the third row from the last row before computing at any mark. The $ST$ derivative then has last entry $-h$, and the $TT$ derivative has last entry $(2\lambda-c)h$. The expressions in (6) are valid along the whole chart.

The vertical direction is excluded by choosing $L\ne2\lambda$. Neither $1$ nor $-1$ is a root of the quadratic since $|\lambda|<1$, and neither $i$ nor $-i$ is a root. Substitution of $z'=-r(z^2-1)$ and $dr/dT=-(1+r^2)$ gives
$$
        \frac{d}{dS}Q(1,z)
                   =-2r(z^2-1)\big[1+(2L-3\lambda)z\big].
$$
At $r\ne0$ a common root would therefore require
$$
                   -L(2L-3\lambda)^2-3L+4\lambda=0.                 \tag{7}
$$
If $c\ne\lambda$, only finitely many real values of $r$ are forbidden by (7), $r=0$ and $L=2\lambda$. If $c=\lambda$, (7) has left side $\lambda(1-\lambda^2)\ne0$, and $L\ne2\lambda$ as well. Choose a phase with $h\ne0$ and an allowed $r\ne0$ at $T=0$. The resultant and frame determinant of the limiting jet are nonzero. Convergence through order three gives the same conclusion for all sufficiently large marks of this phase. The row changes, though depending on the mark, are fixed invertible matrices when differentiating there. This finishes the proof of the common zero patch theorem in the opposite case.

## 2. A compact set that every bounded common component must meet at its boundary

Use the proof of [six-solution finiteness](six-solutions-and-nonparallel-directions.md), with $H_{ij}$ denoting the component containing the starting region or sector for experiments $i,j$. Section 1 there already permits opposite directions. By its two-color argument we need only exclude an infinite family with every $H_{ij}$ bounded. For a **common radius bound** the bounded components automatically stay inside that ball. Section 3 there applies as written, using the analytic function just proved for opposite incidence. The rest of the radius proof is unchanged.

For a **component-count bound** we give an argument which does not require a radius bound on $H_{ij}$, even for fixed $i$. Fix $i$ and let $E_i$ be its connected exterior. Take a sphere enclosing the obstacle strictly and a compact path in $E_i$ from the starting region to that sphere. For a crossing take the initial segment on an interior ray of the chosen sector, starting just after the vertex. We explain this qualification below. If $H_{ij}$ contains the entire sphere it must be unbounded. Indeed the exterior $E_j$ is connected and has a path from the sphere to infinity. After the last meeting with the sphere the path is also in $E_i$.

We need a fixed starting point. For a region it is any interior point. For a crossing, the radius of the germ agreement could depend on $j$. Choose an interior ray and a short segment sufficiently close to the vertex for experiment $i$. Both $F_i$ and its analytic zero-patch equation can be taken analytic through the vertex in a neighborhood. The total fields have analytic germs there under the matching hypothesis. For the opposite proof choose the origin strictly inside $D_i$, so the coefficient $|x|$ is analytic near the vertex and the powers clearing denominators are harmless. The analytic equation is nontrivial also in the vertex neighborhood by continuation. Choose the ray in the sector so its restriction is not identically zero, using the first nonzero homogeneous term. Shrink the segment to avoid any further zero. A first exit of $H_{ij}$ along that segment would have to lie in $E_i$ on a smooth boundary patch subject to the analytic equation, impossible. Thus a fixed point of that ray near the crossing belongs to every $H_{ij}$.

Let $P$ denote the nontrivial analytic zero-patch equation on $E_i$. Every $\partial H_{ij}\cap E_i$ lies in $\{P=0\}$ by the two independent common fields. There is a connected open neighborhood $O\Subset E_i$ of the compact path and the sphere such that $O\setminus\{P=0\}$ has only finitely many connected components. Here is one justification of the local analytic fact used in this assertion. Near a zero, choose a direction of finite order and apply Weierstrass preparation on a small product box. Over the field of fractions of analytic germs in the base variables take the square-free part of the monic polynomial. Off the zero set of a nonzero analytic base function, the two polynomials have the same zeros and the latter has simple roots. Indeed clear denominators in the divisibilities between the polynomial, its square-free part and a power of that part, and exclude the discriminant. Shrink the base so no root meets the two real ends of the interval, using the original prepared polynomial at the center. By induction on dimension the complement of the excluded base set has finitely many connected components locally, the one-dimensional assertion following from isolated zeros. Over each connected piece the ordered real roots are continuous and give finitely many connected open strips. Every open component of the complement in the box meets at least one strip since the excluded base set has empty interior. This proves the assertion locally, including repeated factors. Use a finite union of such neighborhoods meeting the compact connected path and sphere.

Since each $H_{ij}$ has no boundary within any of those finitely many components, pass to an infinite subfamily with identical membership in them. The sets $H_{ij}\cap O$ are then identical by regular openness relative to $O$ and density. The component of this intersection containing the fixed starting point is common to the subfamily, and is a proper subset of $O$ by the sphere argument. At any one of its relative boundary points the same smooth patch of $\partial D_j$ with the same fluid side occurs for every remaining $j$. This follows by taking a graph chart there inside $E_i$, where the connected fluid half belongs to $H_{ij}$ and touches the chosen component. For two remaining indices $j,l$, the patch is accessible in $H_{jl}$ through that common component and the starting point, using also the initial ray segment in the crossing case.

The common-patch lemma therefore fixes a whole connected boundary component shared by the remaining subfamily. The component is new because its chosen patch lies in $E_i$. Repeat as in Section 4 of the six-solution proof to contradict the common bound on component counts. This proves the theorem.

**What worked.** Subtracting a conjugate wave exposes the radial oscillations. Even when their two leading coefficients are dependent, the change of their image line supplies another coordinate after rescaling. For the component count, a sphere and a path replace the need to bound the whole blocked region.

**Where this stops.** The finiteness concerns a fixed region or fixed crossing germs. The analytic equation still uses two independent real relations and so does not directly cover bounded common components at dimension seven. The argument leaves individual matching pairs possible.

[Checks](check_opposite_patches.py) test the determinant calculations in both ranks and the exceptional polynomial in (7).

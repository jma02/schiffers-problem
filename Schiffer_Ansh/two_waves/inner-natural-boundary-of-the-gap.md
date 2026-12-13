# An inner circle of singularities for the map of a planar gap

Let $\overline K\subset W$ be bounded Jordan domains in the plane, and let $A$ be empty or consist of common components separated from $\overline W$ in its exterior. Assume $K\cup A,W\cup A$ are $C^2$ sound-soft obstacles with connected exteriors. Let $F$ map $a<|t|<1$ conformally onto $W\setminus\overline K$, taking the inner circle to $\partial K$, and be regular and one-to-one on a neighborhood of the closed annulus.

**Theorem.** Suppose $F$ extends holomorphically to

$$
       \rho<|t|<R,\qquad 0<\rho<a<1,\qquad R>1/\rho .
 \tag{1}
$$

Suppose also that at almost every angle $\theta$ the map is bounded in some inward cone of approach from the annulus to $\rho e^{i\theta}$. Explicitly, for some $h,c,M>0$ depending on $\theta$,

$$
 |F(\rho e^{s+i\phi})|\le M
          \quad(0<s<h,\ |\phi-\theta|<cs).
 \tag{2}
$$

If the far fields agree for one prescribed incident plane wave, then $F$ continues holomorphically through an open arc of $|t|=\rho$. Thus a natural boundary there excludes matching at every positive frequency for every prescribed direction. In particular (2) holds if $F$ is bounded near the inner circle. No injectivity is required on the extension in (1).

There is a local version. In $1<|t|<1/\rho$ take the component next to the unit circle of the inverse image of the physical exterior of $A\cup W$. There is a nonempty open arc of $|t|=1/\rho$ through which this component reaches that exterior, as proved below. On **any** such arc it suffices that (2) hold for a set of positive angular length on the corresponding arc at radius $\rho$, with the same angles. The continuation occurs through a subarc of that inner arc.

For example take $a=1/2$, $\rho=1/8$ and

$$
          F(t)=t+\epsilon\sum_{j=1}^{\infty}
                          2^{-j}(\rho/t)^{2^j}.
$$

The sum is bounded by one for $|t|>\rho$. On $|t|\ge0.49$ its absolute divided difference is at most $(1/0.49)\sum_{j\ge1}(\rho/0.49)^{2^j}<1$, by factoring differences of powers of reciprocals. Thus $0<|\epsilon|<1/2$ gives the required univalence on a collar. At every point of the inner circle whose angle is a dyadic fraction of a turn, the derivative multiplied by $t$ is unbounded on radial approach. Indeed all sufficiently late phases of the differentiated sum are one. Density of these points gives the natural boundary. Arbitrary admissible common obstacles outside the larger wall are allowed.

The [outer-circle proof](outer-natural-boundary-of-the-gap.md) treated the other inequality $R<1/\rho$ with a singularity on the **outer** circle. Here it is the inner coordinate that may fail. We cannot assume the two zero points are joined by a simple arc in the physical plane, since $F$ can fold. The proof keeps the integration path in the parameter plane. Two moments cannot both vanish identically as the endpoints move.

## 1. Two traces available on the same sheet

Assume equality. The total field $U$ of $K\cup A$ vanishes on both walls. Use independent coordinates $X=x_1+ix_2$, $Y=x_1-ix_2$, in which $U_{XY}=-pU$, $p=k^2/4$. Write

$$
 L=-\log a,\quad B=-\log\rho,\quad H(z)=F(e^z),\quad
 H^\#(y)=\overline{H(\bar y)},\qquad V(z,y)=U(H(z),H^\#(y)).
$$

Here $B>L$. The wall identities and mixed equation are

$$
 V(z,-z)=V(z,-2L-z)=0,\qquad V_{zy}=-p H'(z)(H^\#)'(y)V.
 \tag{3}
$$

The identities start on their respective physical rims. Base the traces $f(z)=V(z,0)$, $g(y)=V(0,y)$ at the point $F(1)$, which lies in the physical fluid of $K\cup A$.

Both traces continue to $-B<\Re z<B$ in their own variables. We give the argument since the two identities must be used on compatible determinations. Start on a slightly enlarged strip $-L-\delta<\Re z<\delta$ by continuation from the gap and local analytic Dirichlet regularity as in [Section 3 of the rational-map proof](rational-maps-of-the-gap.md). Use the fixed real accesses from $0$ to $-L$ on both base coordinates. The two-coordinate formula (6) there changes either fixed coordinate to its wall base and back. The diagonal formula (5) there determines one trace from the other at either wall, by integration on the reflected strip. Both formulas work through zeros of the coordinate derivatives. Consequently the two traces extend by the reflections $z\mapsto-z$ and $z\mapsto-2L-z$, intersecting each new strip with $-B<\Re z<B$. Reflection in the outer rim first reaches the positive of every available negative real part. The inner reflection then extends the negative side by $2L$ until it reaches $-B$. The overlaps are connected and all the formulas agree on the original germs. On the logarithmic strips this gives single-valued traces by uniqueness. The two-coordinate formula gives $V$ on the product of the strips, and (3) holds wherever the indicated pairs are in that product.

We next need $f$ to extend across part of $\Re z=B$. Denote the exterior of $A\cup W$ by $E'$ and let $\Omega$ be the component in the local version of the theorem. It contains a whole collar outside $|t|=1$. The bounded set $F(\Omega)$ is open in $E'$, since $F$ is nonconstant, and is a proper nonempty subset since $E'$ is unbounded. It has a relative boundary point in $E'$ by connectedness. Take a sequence of preimages and a subsequential limit $t_*$ in the closed annulus. It cannot be on $|t|=1$, since that rim maps to $\partial W$. An interior limit would have a neighborhood in the inverse image of $E'$ meeting $\Omega$, hence contained in it, contradicting the boundary choice. Thus $|t_*|=1/\rho$. By (1) a small disk about this point maps into $E'$ and its inside portion belongs to $\Omega$. This gives the asserted open arc.

On any such arc $f$ extends locally across the line $\Re z=B$. Indeed follow a path in $\Omega$ from the outer collar to the final disk. With $Y$ fixed at the original base coordinate, the physical horizontal trace continues on this image path by the Green formula, since the image lies in the exterior of $K\cup A$. It agrees with $f$ at the start and hence throughout the lifted path. We can choose any required logarithmic lift by first turning in the collar. Use a short arc and one such lift. The two-coordinate formula now continues $V$ in its first variable to this added disk with the second variable still in its strip.

## 2. Removing the derivative of the unknown coordinate

Use $w$ near the chosen arc of $\Re w=B$ on the side $\Re w<B$. Set

$$
   Y(w)=H^\#(-w),\qquad z_1(w)=w,\qquad z_2(w)=w-2L,
   \qquad X_i(w)=H(z_i(w)).
$$

The point $z_2(w)$ stays strictly inside the horizontal strip since $B>L$. The functions $X_1,X_2$ cannot agree identically on an arc. Otherwise $F(t)=F(a^2t)$ on an open annulus by the identity theorem, which forces every nonconstant Laurent coefficient to vanish. The zeros of $X_1-X_2$ and of $H'(z_i(w))$ on the arc are therefore isolated. Use a smaller arc avoiding them, retaining a positive-length subset satisfying (2) when using the local hypothesis. Take a closed rectangle in the extended horizontal domain containing both $z_i(w)$ in its interior for $w$ in this small neighborhood, including the short segment joining them. This is possible by narrowing the imaginary range and using the small disk of extension at the right end.

Use the space of continuous functions on this rectangle holomorphic inside it, with the supremum norm. Define

$$
 D(w,z)=V_z(z,-w),\quad
 J_w h(z)=H'(z)\int_{z_1(w)}^z h(s)\,ds,\qquad
 L_w h=\int_{z_1(w)}^{z_2(w)}h(s)\,ds .
$$

The operators are bounded and holomorphic in $w$ even across the edge. This follows by taking primitives and using interior evaluation, with the endpoints a fixed positive distance from the rectangle boundary. From (3),

$$
 V(z,-w)=\int_{z_1(w)}^z D(w,s)\,ds,\quad
 D_w=-pY'(w)J_wD,\qquad L_wD=0 .
 \tag{4}
$$

The first variable here is the **parameter** $z$, so the factor $H'$ in $J_w$ is essential. No division by $H'$ on the intervening rectangle is needed.

As in the [two-level argument](two-levels-at-any-circular-natural-boundary.md), put $G(w)=\exp(pY(w)J_w)D(w)$. The terms with $Y'$ cancel exactly, giving

$$
 \begin{aligned}
 G'(w)&=\mathcal A(w,Y(w))G(w),\\
 \mathcal A(w,y)&=\big(\partial_w e^{pyJ_w}\big)e^{-pyJ_w},\\
 0&=\Phi(w,G(w),Y(w)),\qquad
 \Phi(w,g,y)=L_w(e^{-pyJ_w}g).
 \end{aligned}
 \tag{5}
$$

The partial derivative keeps $y$ fixed. Everything on the right is holomorphic across the edge as a function of the listed independent variables and is bounded as an operator on a smaller patch for bounded $y$. In particular on any approach of bounded length and bounded $Y$, the function $G$ stays bounded and has a norm limit by the integral equation.

## 3. A bounded approach with a nonzero equation gives continuation

Suppose $w$ approaches an edge point $w_*$ along a horizontal segment on which $Y$ is bounded. Write $G_*$ for the limiting value of $G$. We claim that if

$$
                    \Phi(w_*,G_*,y)\not\equiv0
                        \quad\text{as a function of }y,
 \tag{6}
$$

then $Y$ continues holomorphically through an open subarc.

Choose a circle $|y|=M$ enclosing the bounded values and free of zeros of the function in (6). It stays free of zeros for $w,G$ sufficiently near their limits. From a late point of the approach segment, move to any point of a small inside half-disk along a straight segment. Up to a first exit of $Y$ from the circle, the first equation in (5) keeps $G$ within the chosen neighborhood by the uniform bound on $\mathcal A$ and the short length. The last equation forbids the exit. Thus $Y$ is bounded on the half-disk and $G$ extends continuously to its edge by boundedness of $G'$.

At each edge point the cluster set of $Y$ is connected, being the intersection of nested compact connected sets obtained by closing the images of the inside half-disks. It lies among the finitely many roots inside the circle by (5), hence is a singleton. This gives a continuous extension of $Y$ to the edge. Let $m$ be the least multiplicity attained by these selected roots on the open edge. The function $\partial_y^{m-1}\Phi(w,G(w),Y(w))$ vanishes there, hence vanishes inside by reflection across a straight zero edge. At a point where the multiplicity is $m$ this equation has nonzero derivative in the last variable. It expresses $Y$ holomorphically in terms of $w,G$ there, for instance by the contour formula for the unique simple root in a small disk. Substituting into (5) gives a regular holomorphic differential equation for $G$. Picard iteration from the edge value in the supremum norm continues $G$, and uniqueness on an inward segment follows by integrating from the continuous edge limit. This also continues $Y$, proving the claim. Conjugating and using the local exponential coordinate gives the asserted continuation of $F$.

## 4. The two moments that prevent persistent cancellation

Suppose the asserted continuation fails. Use coordinates $w=B-s+ix$. By (2), with the same angular variable since $Y(w)=\overline{F(e^{-\bar w})}$, there is a compact set $E$ of positive length on the chosen short arc and common constants $h,c,M>0$ for which

$$
           |Y(B-s+ix)|\le M
             \quad (0<s<h,\ \operatorname{dist}(x,E)<cs).
 \tag{7}
$$

Indeed take the countably many choices with rational constants and then a compact subset of positive length. The angular sets for fixed constants are measurable by continuity. Shrink $h$ so the whole region is inside the patch. On this region with $s<h/2$, $G$ and $G'$ are uniformly bounded. For each fixed $x$ move up to $s=h/2$ while staying in (7) and use the uniform bound at that compact interior level and (5).

For every $x_0\in E$ the limit $G_*(x_0)$ exists on the approach $x=x_0$. The failure of continuation and Section 3 imply that $\Phi(B+ix_0,G_*(x_0),y)$ vanishes for **every** $y$. For each fixed $y$ the holomorphic function
$w\mapsto\Phi(w,G(w),y)$ is bounded on the region in (7) with $s<h/2$ and tends to zero uniformly as $s\downarrow0$ there. In fact join $x$ to a nearest point $x_0$ at level $s$ and then follow its normal segment to the edge. This costs length at most $(1+c)s$ and the function has uniformly bounded derivative on those segments.

For completeness, this forces the function to vanish identically. Divide by an upper bound so its modulus is at most one and denote the result by $b$. Let

$$
 P_E(x,s)=\frac1\pi\int_E\frac{s\,dt}{s^2+(x-t)^2},\qquad
 \gamma=1-\frac{2}{\pi}\arctan c<1 .
$$

On the sides $\operatorname{dist}(x,E)=cs$ we have $P_E\le\gamma$ by omitting the centered interval of radius $cs$. Thus $P_E-\gamma-2s/h$ is nonpositive on the sides and the top of the region. For any $N>0$, the subharmonic function

$$
                 \log|b|+N(P_E-\gamma-2s/h)
$$

is also nonpositive on a sufficiently low horizontal cutoff by uniform convergence to zero. The maximum principle and removal of the cutoff give this inequality throughout. The harmonic factor is positive on some open subset, since $P_E(x,s)\to1$ at a density point of $E$ as $s\downarrow0$. This last fact also follows by splitting the integral into dyadic intervals around the point. Letting $N$ increase forces $b$ to be zero on an open set and hence identically zero.

Apply this to a sequence of fixed $y$ with a finite accumulation point and use holomorphy in $y$. We obtain for every interior $w$ of the patch

$$
              L_w e^{p(Y(w)-y)J_w}D(w)=0
                          \quad\text{for all }y.
$$

All the moments $L_w J_w^j D(w)$ vanish. Repeated integration gives

$$
 L_w J_w^jD=\frac1{j!}
       \int_{z_1}^{z_2} (X_2-H(z))^jD(w,z)\,dz.
$$

This formula follows by exchanging the order of integration and taking a primitive in $H(z)$. It holds through critical points and repeated image points. In particular for every polynomial $P$,

$$
                     \int_{z_1}^{z_2} P(H(z))D(w,z)\,dz=0 .
 \tag{8}
$$

A single such collection of moments on a folded path need not recover the density by the usual simple-arc argument. Instead differentiate (8) in $w$. The interior contribution is zero. Indeed by (4) it is $-pY'(w)$ times

$$
 \int_{z_1}^{z_2} P(H(z))H'(z)V(z,-w)\,dz
      =-\int_{z_1}^{z_2} Q(H(z))D(w,z)\,dz=0,
$$

where $Q'=P$, the endpoint terms vanish by the two wall equations, and the last equality uses (8). Since $z_1'=z_2'=1$, the remaining terms give

$$
               P(X_2)D(w,z_2)=P(X_1)D(w,z_1).
$$

Taking just $P(X)=1$ and $P(X)=X$ and using $X_1\ne X_2$ gives $D(w,z_1)=D(w,z_2)=0$ throughout the patch. Thus $V$ and $V_z$ vanish on the noncharacteristic curve $(z,y)=(w,-w)$. For instance setting $r=z+y$ and keeping $z$ as the second coordinate, the mixed equation determines $\partial_r^2 V$ from $V$ and $\partial_z\partial_r V$ in these coordinates. The two zero data first give $\partial_r V=0$ at $r=0$ by tangential differentiation. Recursion makes every Taylor coefficient zero. This contradicts continuation back to the nonzero physical total field and proves the theorem.

**What worked.** Using the parameter derivative in (4) allows folds between the two walls. Differentiating the moments at moving endpoints then separates the endpoint derivatives. The proof needs neither a simple image arc nor a growth bound away from the indicated cones.

**Where this stops.** The result does not treat the case where both coordinate maps become singular at corresponding parameters. Nor does it treat an inner circle with no positive-length set of bounded cones on the accessible arcs. No general continuation assumption on an arbitrary nested pair has been proved here.

# One real measurement through a superposition of two disk arrays

Work in the plane at a fixed $k>0$. Let $K$ be a nonempty bounded sound-soft solid with $C^2$ boundary and connected exterior. Let $A,B$ each be a finite union of pairwise disjoint closed disks outside and separated from $K$. Either list may be empty. There is no separation assumption between the lists. Write $U_A(p)$ for the total field of $K\cup A$ with incident field $p$.

**Theorem 1.** Let $p,q$ each be a nonzero complex linear combination of at most two plane waves. If
$$
                \Re U_A(p)=\Re U_B(q)                                      \tag{1}
$$
on any nonempty open subset of the common fluid, then $p=q$ and $A=B$. This includes mixtures of opposite waves for which both real incident fields vanish identically.

**Corollary 2.** Fix also a bounded admissible solid $W$ strictly containing $K$, with connected gap $C=\operatorname{int}W\setminus K$. Consider all arrays $A$ outside and separated from $W$ and all pairs $P$ of distinct signed directions for which
$$
         u^\infty_{K\cup A}(\cdot,d)=u^\infty_{W\cup A}(\cdot,d)
                          \quad\text{for both }d\in P.                       \tag{2}
$$
Let $h$ be the real Dirichlet multiplicity of $k^2$ in $C$. If $h\le7$, **all matches use the same array**, with at most $\lfloor h/2\rfloor$ signed directions in total. If $h\le5$ even the unordered pair is unique whenever it exists. Two different arrays satisfying (2), even with different pairs, require $h\ge8$.

Consequently at $h\le7$ every symmetry of $K,W$ preserves the array. An opposite pair is impossible if the central obstacles have a common rotation other than the identity or a half-turn. Indeed such a rotation would produce a second disjoint pair of signed directions on that array.

This settles the remaining opposite-wave case of the [earlier real-field result](identifying-disk-arrays-from-a-real-field.md). The key step is local. It needs no information about the incident wave or the behavior at infinity.

**Lemma 3.** Suppose a nonzero real analytic Helmholtz solution vanishes on two transversely crossing circular arcs near their intersection. For each crossing circle, suppose the solution also continues along a real path to a zero arc of a companion circle whose closed disk is disjoint from the closed disk of that crossing circle. This is impossible. The two paths may be different. The companions may coincide.

Here and below a circular arc has finite positive radius. Continuation along a real path means overlapping real analytic solution germs, with no requirement on other determinations at points of that path.

## 1. A crossing leaves only finitely many possible singular points

Translate the crossing to zero, rotate one tangent line to angle zero and denote the other angle by $\theta$ modulo $\pi$. The first nonzero homogeneous term of the solution is harmonic, so $\theta=p_0\pi/m$ in lowest terms, $m\ge2$. The other intersection of the two full circles is some $-1/c$. Put
$$
 f(t)=\frac{t}{1-ct},\qquad f^\#(t)=\overline{f(\bar t)},\qquad
 \omega=e^{-2i\theta},\qquad X_j=f(\omega^j t),\quad Y_j=f^\#(\omega^j t)
$$
with indices modulo $m$. The two tangent lines in the parameter plane map to the circles, since $f'(0)=1$ and $f(\infty)=-1/c$. In the independent complex variables $z=x_1+i x_2$, $w=x_1-i x_2$, the complexified germ satisfies
$$
 U_{zw}=-\kappa U,\qquad \kappa=k^2/4,\qquad
                    U(X_j,Y_j)=U(X_j,Y_{j+1})=0 .                           \tag{3}
$$
Indeed on the two lines the conjugate parameter is respectively $t$ and $\omega t$. Complexify and rotate the parameter. These identities include $m=2$.

Write $F(z)=U(z,0)$, $G(w)=U(0,w)$ and $J(v)=\sum_{\ell\ge0}(-\kappa v)^\ell/(\ell!)^2$. Reality gives $G(w)=\overline{F(\bar w)}$. Since $U(0,0)=0$,
$$
 U(X,Y)=\int_0^X J((X-u)Y)\,dF(u)
             +\int_0^Y J(X(Y-v))\,dG(v).                                    \tag{4}
$$
Check the traces on the two axes and differentiate to verify the equation. Uniqueness of the analytic germ follows by Taylor coefficients. Formula (4) also gives continuation along any pair of coordinate paths carrying the two traces.

We use the [integral equations for the crossing](one-wave-at-every-circular-crossing.md) in a different way. Write $a_X=(F\circ X)'$, $a_Y=(G\circ Y)'$ for the $2m$ unknowns. For each of the $2m$ pairs $(X,Y)$ in (3), differentiate (4) along the parameter to get
$$
 0=a_X(t)+a_Y(t)+\int_0^t
      \big[K_{X,Y}(t,s)a_X(s)+K_{Y,X}(t,s)a_Y(s)\big]\,ds,\qquad
 K_{X,Y}(t,s)=\partial_t J((X(t)-X(s))Y(t)).                               \tag{5}
$$
The matrix of the terms outside the integral has rank $2m-1$. Its kernel consists of the constant value on all $X$ entries and its negative on all $Y$ entries, by going around the connected cycle. Its only row relation is the sum over $(X_j,Y_j)$ minus the sum over $(X_j,Y_{j+1})$.

**Differentiate that relation on the integral terms once more.** Keep any $2m-1$ of (5) and use this differentiated equation as the last row. Since $K_{X,Y}(t,t)=-\kappa X'(t)Y(t)$, the new row applied to the kernel vector with $X$ entries one is $-\kappa D(t)$, where
$$
 D(t)=\sum_j \left[X'_j(Y_j-Y_{j+1})-Y'_j(X_j-X_{j-1})\right].               \tag{6}
$$
No derivative of an unknown occurs. Thus wherever $D$ is finite and nonzero and the maps are finite, one can solve for all $2m$ entries in terms of their past integrals.

To check $D\not\equiv0$, reparametrize by $z=X_0$. Then
$$
 X_j=\frac{\omega^j z}{1+c(1-\omega^j)z},\qquad
 Y_j=\frac{\omega^j z}{1+(c-\bar c\omega^j)z}.
$$
The expression (6) with derivatives in $z$ is $D(t)/X'_0(t)$. As $z\to\infty$ the two neighbors $Y_0,Y_1$ tend to
$$
                b_0=\frac1{c-\bar c},\qquad b_1=\frac{\omega}{c-\bar c\omega}.
$$
They are finite since a vanishing denominator would make the corresponding wall a line, and distinct since $c\ne0$ and $\omega\ne1$. All bounded maps have derivatives $O(z^{-2})$. Only $X_0=z$ among the $X$ maps is unbounded. If all $Y$ maps stay bounded the limit in (6) with $z$ derivatives is $b_0-b_1$.

Otherwise $\eta=c/\bar c=\omega^r$ for one $r\ne0,1$ and $Y_r=\eta z$. Now $X_r\to-b_0$ and $X_{r-1}\to-b_1/\omega$, so the limit is
$$
              b_0-b_1+\eta(b_0-b_1/\omega)=2(b_0-b_1)\ne0 .
$$
This proves the assertion in all cases.

The solution of (5) therefore continues along every parameter path avoiding a finite set after a sufficiently short initial segment. Exclude the poles of the maps and the zeros and poles of the rational function $D$. Start inside the disk of the original analytic germ, so a possible zero at the origin causes no problem. Invert the new matrix on the rest of the path. The kernels after inversion are holomorphic in the endpoint and integration variable away from the indicated obstructions, with the matrix inverse applied only at the endpoint. Integrals over the initial segment give a known holomorphic term. On each further compact piece of length $L$ with kernel norm bounded by $M$, the $n$-fold iterated integral is bounded in norm by $(ML)^n/n!$. This gives continuation, holomorphic locally by using short final disks with the earlier integrals fixed. We need only necessity of the modified equations for the original germ.

Integrate $a_{X_0}$ and use the fractional linear inverse of $X_0$. It follows that **$F$ continues along all paths off a finite set** after the initial segment. Include $X_0(\infty)$ and all finite images of the excluded parameters in that set. All paths here can be taken piecewise smooth. The same conclusion holds for $G$ by reality.

## 2. What each zero circle does to a singular point

We give the path details because two zero arcs can be reached on different continuations. If necessary choose an anchor $b$ very close to zero, different from all the circle centers in Lemma 3. The new traces
$$
        F_b(z)=U(z,\bar b),\qquad G_b(w)=U(b,w)=\overline{F_b(\bar w)}
$$
still have the finite exceptional set property. Indeed use (4) with one coordinate fixed, starting with a short path from zero to $b$ in the initial germ. For these traces (4) has lower limits $b,\bar b$, replaces the factors $X,Y$ outside differences by $X-b,Y-\bar b$, and adds $U(b,\bar b)J((X-b)(Y-\bar b))$.

Let $\Sigma$ consist of finite endpoints of paths from $b$ on which $F_b$ continues up to but not through the endpoint, allowing all determinations. Then $\Sigma$ is finite. Any compact prefix carrying analytic germs can be perturbed off the finite exceptional set without changing the terminal germ, by using a chain of overlapping disks. An endpoint outside that set is therefore regular, since a final disk around it misses the set. Likewise if $\Sigma$ is empty the trace continues along every finite polygonal path, by taking the first failure if one exists. The monodromy theorem on the plane then gives an entire function.

For a circle of center $a$ and radius $R$ reached as in Lemma 3, define
$$
                I(z)=a+\frac{R^2}{\bar z-\bar a}.
$$
We claim
$$
                    p\in\Sigma,\quad p\ne a\quad\Longrightarrow\quad
                                    I(p)\in\Sigma.                           \tag{7}
$$

First, along a real access path $\beta$ from $b$ to the arc, $F_b$ and $G_b$ continue along $\beta$ and its conjugate. Here is one way to see this without any global domain assumption. The real solution along the access has complexified germs in overlapping bidisks about $(x,\bar x)$. If the traces have reached $x$, their integral formula gives the prescribed germ there by uniqueness of continuation. Fix the second endpoint at $\bar x$ and vary the first endpoint in that bidisk. The formula now prescribes the known function $U(z,\bar x)$. Its derivative gives an integral equation for $F_b'$ with coefficient $J(0)=1$ at the new endpoint. The previous integrals are holomorphic functions of that endpoint. The iteration following (6) extends $F_b$ across this disk. Exchanging the coordinates gives $G_b$. The joint formula agrees with the given germ throughout the bidisk by the identity theorem. A finite chain along the access proves the assertion.

Choose $\beta$ avoiding $a$, with endpoint on the arc. The zero identity there is
$$
                   U(X,S(X))=0,\qquad S(X)=\bar a+\frac{R^2}{X-a}.
$$
Let $\gamma$ carry $F_b$ to a singular endpoint $p\ne a$. Avoid $a$ by perturbing a compact prefix if needed. After the access $\beta$, take $X$ along the reverse of $\beta$ and then along $\gamma$, and take the other coordinate along $S(X)$. The first trace retracts the access and then follows precisely its given determination. The differentiated zero identity in the translated formula (4) determines the other trace along this path. The unknown density is the derivative of $G_b(S(X))$ and its coefficient is one. This gives continuation on each compact prefix as in (5). If the second trace extended through $S(p)$, solving the same equation in the reverse role on a short final disk would extend the first through $p$. Both coordinates are finite and $S'(p)\ne0$. The conjugate second trace is $F_b$ on the geometric path $\beta$ followed by the inverted reverse access and then $I(\gamma)$. This proves (7).

Apply (7) first to one crossing circle and its companion. If $\Sigma\ne\varnothing$, it must be exactly a pair of points, one strictly inside each disk, exchanged by both inversions. Indeed start at any point of $\Sigma$, invert in a disk whose closure misses the point, and alternate. All subsequent steps go from one disk into the interior of the other, so no center is used as an input to its own inversion. Each inversion strictly contracts distances on the other disk, with uniform factor less than one by
$$
               |I(x)-I(y)|=\frac{R^2 |x-y|}{|x-a|\,|y-a|}.
$$
On either disk two steps thus have a unique fixed point. Finiteness makes the alternating orbit eventually periodic, and contraction forces it onto these two fixed points. The inversions exchange them, so reversing the steps puts the original point in the same pair.

Repeat with the second crossing circle and its companion. Both crossing inversions must exchange the same pair. Their product is a nonidentity fractional linear map fixing both points of the pair and both intersections of the circles. These four points are distinct since each intersection is fixed by the individual inversions, whereas the points of the pair are exchanged. This is impossible. Hence $\Sigma$ is empty.

Both traces are now entire and the translated formula (4) gives an entire solution in both coordinates. On the real plane it must vanish on both crossing circles in full. This too is impossible for a nonzero field. In each disk the projection onto every nonzero angular mode of the solution belongs to the finite-dimensional Dirichlet eigenspace. Orthogonality leaves only finitely many orders, counting order zero as well. Regularity at the center gives the radial factors $J_{|\ell|}(kr)$, where the subscript denotes the ordinary Bessel function of the first kind. By the plane wave Fourier expansion the solution has the form
$$
                   \int_{\mathbb S^1} e^{ik(x-a)\cdot d} P_a(d)\,ds(d)
$$
with a trigonometric polynomial $P_a$ for either center $a$. The representation extends globally by analyticity and the density is unique by taking angular Fourier coefficients on variable radii. Changing centers multiplies the density by $e^{ik(a'-a)\cdot d}$. For distinct centers this factor has an essential singularity at zero in the complex angular variable $\zeta=d_1+i d_2$, by substituting $d_1=(\zeta+\zeta^{-1})/2$, $d_2=(\zeta-\zeta^{-1})/(2i)$. It cannot turn a nonzero Laurent polynomial into a Laurent polynomial. This proves Lemma 3.

## 3. The common fluid and the incident fields

Let $H$ be the component outside $A\cup B$ containing a ball from (1). Removing $K$ from $H$ leaves it connected. Each component of $K$ there can be bypassed in a thin connected exterior collar separated from the disks. Thus (1) holds throughout $H\setminus K$.

The common real field is nonzero. Otherwise, by continuation in the first physical exterior and decay of the scattered wave, $\Re p$ tends to zero at infinity. A finite plane sum doing this is identically zero by averaging its squared modulus over large balls. The scattered field is then purely imaginary and outgoing, hence zero by the incoming and outgoing radiation conditions and Rellich's lemma. The nonzero $p$ cannot vanish on $\partial K$, as is also shown below.

If both lists contain at least two disks, two distinct circles cannot meet on $\partial H$. At such a meeting each analytic Dirichlet wall gives a real analytic extension through its circle, for instance by the [annulus formula](continuation-through-a-ring-of-balls.md). The two germs agree by equality on nearby open fluid points. Tangency is impossible since the leading harmonic term has simple angular zeros, and the implicit function theorem after division by the leading radial power gives at most one zero arc in each tangent ray direction. At a transverse meeting the circles belong to opposite lists. Each has a companion in its own list, reached by continuation through that list's connected physical exterior. Lemma 3 applies.

It follows that every circle meeting $\partial H$ lies entirely in $\partial H$, since the intersection is relatively open and closed on the circle. Count identical circles just once. The corresponding disks are disjoint since a circle strictly inside another disk could not meet $\partial H$. Their connected outside equals $H$, as it contains $H$ and has no boundary point of $H$ in it. Every point of the joint fluid lies outside these disks. Thus $H$ is the entire complement of $A\cup B$.

If one list has at most one disk, the same connectedness follows directly. Start with its exterior and add the disjoint disks in the other list one at a time. A disk contained in the first disk does nothing. Otherwise an exterior path with endpoints outside the added disk can be detoured along a slightly larger concentric circle between its first and last encounters with this larger circle. Take the enlargement small enough to miss the earlier disks of its own list and both endpoints. The portion of the larger circle outside the first disk is connected whenever nonempty, as the excluded part is at most one closed arc or a point. This includes tangencies.

We can now use (1) at infinity and at the whole wall of $K$. As in the nonvanishing argument, $\Re(p-q)=0$ and the scattered fields agree. Hence $p-q$ vanishes on $\partial K$. The real sum $-i(p-q)$ has at most four signed directions. A nonzero such sum cannot vanish on a closed smooth wall. Indeed reality pairs opposite directions, giving at most two cosines with positive amplitudes and phase shifts. One cosine has only parallel zero lines. For two, use the two phases as independent affine coordinates. If the amplitudes are equal the zero set is a union of two transverse families of lines, in which a regular $C^1$ curve cannot turn from one line to another. For unequal amplitudes the derivative in the coordinate with larger amplitude never vanishes on the zero set, so the other coordinate has no extremum on a regular zero curve. None of these sets contains a smooth closed boundary component.

Therefore $p=q$. The [disk-array theorem with common material, Theorem 2](a-round-gap-with-any-number-of-holes.md) now gives $A=B$, proving Theorem 1.

## 4. Two prescribed measurements

For a match (2), the two smaller-obstacle fields vanish on $\partial C$ by exterior equality and their own boundary conditions. The real parts of all complex combinations of these two fields span a real four-dimensional subspace of the Dirichlet eigenspace on $C$. The nonvanishing argument of Section 3 proves injectivity of the map from the two complex coefficients. For two matches the corresponding spaces intersect in dimension at least $8-h$. When $h\le7$, a nonzero common member gives (1), so Theorem 1 identifies the arrays.

On one fixed array any set of at most four distinct matching directions gives twice that many independent real fields. A dependence would give a nonzero purely imaginary incident sum of at most four terms with zero scattered field, excluded by the closed wall argument. Thus for $h\le7$ the union of all matching pairs contains at most $\lfloor h/2\rfloor$ directions. A common symmetry sends a match to a match, with the orthogonal part acting on directions and translation contributing only constant phases. This proves Corollary 2 and its symmetry consequence.

**What worked.** Differentiating the dependent equation of the cycle controls singularities on every continuation. The disjoint disks then constrain those singularities even for a decaying real field. This removes the need for a surviving incident exponential in the earlier comparison.

**Where this stops.** The corollary identifies the auxiliary disks for fixed central walls in small multiplicity. It does not exclude the existence of one matching array. The argument uses exact circular arcs for the crossings and companions.

[Checks](check_finite_trace_continuation.py) test the differentiated row, both limits in (6), and the fixed pair for disjoint disks.

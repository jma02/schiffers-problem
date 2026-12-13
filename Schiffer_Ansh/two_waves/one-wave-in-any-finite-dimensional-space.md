# One prescribed plane wave in any finite-dimensional space of far fields

Fix $n\ge2$, $k>0$ and **one** direction $d\in S^{n-1}$. The obstacles are nonempty bounded sound-soft open solids with $C^2$ walls and connected exteriors. They may have several components.

**Theorem 1.** For every finite-dimensional complex space $V$ of functions of the observation direction, the set

$$
 \big\{D:\ u_D^\infty(\cdot,d)\in V\big\}
 \tag{1}
$$

is at most countable. An affine space works as well, by taking its linear span. Thus on any nonconstant continuous path of closed obstacles in the Hausdorff metric the patterns for a single prescribed direction have infinite-dimensional span. Indeed a connected countable metric space is a point, by taking distances to a fixed point.

**Theorem 2.** Fix any nonempty bounded connected open set $C$. Allow the direction $d$ to vary. There are at most countably many pairs $(D,d)$ such that $C$ lies in the exterior of $D$ and the total field vanishes on $\partial C$ in its continuous exterior values. Even if we include an arbitrary obstacle $D'$ with the same full complex far field at $d$, there are at most countably many triples $(D,d,D')$.

For example, hold $K\Subset W$ fixed with connected $C=W\setminus\overline K$. Among all common auxiliary obstacles $A$ separated from $\overline W$, there are at most countably many choices of $(A,d)$ giving a match for $K\cup A$ and $W\cup A$. No upper bound on the Dirichlet multiplicity, number of components or enclosing radius is assumed. A connected rotation group preserving $C$ must fix each realizing triple, since its orbit is connected. This applies to each direction separately.

The [earlier proof for two waves](two-waves-in-any-finite-dimensional-space.md) used two independent linear phases. Here a change of variables makes the single incident phase an exact coordinate. On its zero level, a product of outgoing and incoming amplitudes cannot remain equal to one all the way to the forward direction.

## 1. An equation for all possible wall patches

Let $w_1,\ldots,w_b$ be outgoing solutions outside a ball with linearly independent far fields $f_1,\ldots,f_b$. We prove that there is a nontrivial real analytic function $G$ there with the following property. Continue all $w_i$ from infinity on any common connected passage. Then $G$ continues there away from the origin and vanishes on every relatively open smooth wall patch where

$$
 e^{ikd\cdot x}+\sum_{i=1}^b c_i w_i(x)=0
 \tag{2}
$$

for some constants $c_i$. The same $G$ works for all these constants. A passage means a connected open set including the exterior of the initial ball on which the solutions are given consistently. Removing the origin leaves it connected. We can take $b\ge1$ since a plane wave alone never vanishes.

We use two-dimensional surfaces through $x$. Write $s=|x|$, $\theta=x/s$. For each coordinate vector $e$ we will choose an analytic path of directions $\eta_\theta(t)$ near $t=0$ so that

$$
 \eta_\theta(0)=\theta,\qquad
 \eta_\theta'(0)=e-(e\cdot\theta)\theta .
$$

For $\theta$ in an open cap near $d$, the path will be analytic on $[0,1]$, end at $d$, and the $f_i$ restricted to it will be linearly independent. To construct it, choose $b$ directions in $d\cdot\xi>1/2$ at which the evaluation matrix of the $f_i$ is invertible. Their evaluation vectors span by analyticity and independence on the sphere. Interpolate a vector polynomial $q_\theta(t)$ with initial value $\theta$, derivative $e$, those $b$ directions at distinct intermediate nodes, and $d$ at $1$. Use ordinary Hermite interpolation, so the coefficients depend analytically on $\theta$. Add a sufficiently large positive multiple of $d$ times the product of squared distances from all the nodes, including $0,1$. Then $d\cdot q_\theta(t)>0$ on $[0,1]$ for $\theta$ in a small cap, by positivity at the nodes and compactness away from them. Normalize $q_\theta$ to length one to get $\eta_\theta$. For all other $\theta$ the germ at zero still exists and depends analytically on $\theta$.

Use the surface

$$
 x'=s(1+z)\eta_\theta(t).
 \tag{3}
$$

At every $x\ne0$ at least one choice of $e$ gives a regular surface transverse to the proposed wall. If the radial vector is tangent, take a transverse coordinate vector. Otherwise any independent coordinate vector works. The intersection then contains a regular curve through $x$.

For this $e$ take (2) at $x'$ and its complex conjugate on real coordinates. Divide each by the corresponding incident value at $x$ and allow the coefficients in the two equations to be independent complex unknowns. The resulting germs in $z,t$ are denoted by $g_+,g_-$. In particular their prescribed terms are $e^{\pm ikd\cdot(x'-x)}$. In the space of Taylor polynomials modulo $(z,t)^N$ form the columns given by all monomial multiples of these germs of degree in the multiplier less than $N$, truncated to the same order. A curve of common zeros implies

$$
  \operatorname{rank}\le N(N+1)/2-N\qquad(N\ge1).
 \tag{4}
$$

In fact a quotient algebra of dimension $a<N$ has its maximal ideal to power $a$ equal to zero, by strict descent of the powers until zero. This includes the zero algebra with $a=0$. Expressing $z^a,t^a$ in the ideal modulo terms of order $N$ and evaluating on the curve would give $\max(|z|,|t|)^a=O(\max(|z|,|t|)^N)$, impossible.

The minors for (4) are polynomials in $2b$ unknowns over the countable field generated over $\mathbb Q(i)$ by the analytic coefficient functions, using fractions. If their ideal contains $1$, clearing the denominators in one finite expression for $1$ yields a nonzero analytic function vanishing wherever (4) holds. It continues on the stated passages since it uses only the surface coefficients, spatial derivatives of the fields, and analytic factors from the incident wave. Take its squared modulus and multiply over $e$ to obtain $G$. It suffices to prove that the ideal cannot be proper.

## 2. Expanding along a ray

Suppose the ideal is proper. Choose $\theta$ in the cap, distinct from $d$ and not parallel to $e$, such that restriction to $s\theta$ is injective on the countable field. This is possible by Baire's theorem. The directions where a given nonzero analytic numerator or denominator vanishes identically along the ray form a closed set with empty interior. This auxiliary choice does not change the prescribed incident direction.

Put $p=(n-1)/2$, $h=1/s$. On this ray multiply the two germs by $e^{\mp iksz}$, respectively, and absorb nonzero factors depending only on $s$ in the unknowns. We use a new scalar coordinate, unrelated to the notation for a physical total field. The prescribed terms become $\exp(\pm iku/h)$ with

$$
 u=(1+z)(d\cdot\eta_\theta(t)-1)-(d\cdot\theta-1).
 \tag{5}
$$

Use $(u,t)$ as the coordinates from now on, possible since $d\cdot\theta-1\ne0$. Write $R=1+z$ as a function of them, so $R=(u+d\cdot\theta-1)/(d\cdot\eta_\theta(t)-1)$. The outgoing terms are combinations of

$$
 W_i=s^p e^{-iksR}w_i(sR\eta_\theta(t)),
 \tag{6}
$$

and the incoming terms use their conjugates on real coordinates. Multiplication by units and changing coordinates preserve (4), since they preserve the truncated ideal dimension. These operations can first be made over the fraction field of analytic functions of $s$ on the ray. Extending the coefficient field preserves properness, and restriction to the smaller field generated by the new coefficients does too.

We recall why the Taylor coefficients of (6) and their conjugates embed by asymptotic expansion in the Laurent series field $\mathbb C((h))$. In [Section 2 of the two-wave proof](two-waves-in-any-finite-dimensional-space.md) the normalized outgoing kernel on an axis and Green's formula give the following representation for the normalized field at radius $a$ and direction $\eta$:

$$
 a^p e^{-ika}w_i(a\eta)
     =a^p\int_0^\infty e^{-a\lambda}\lambda^{p-1}b_i(\eta,\lambda)\,d\lambda .
 \tag{7}
$$

Here $b_i$ is real analytic locally in $\eta$ and along $\lambda\ge0$, with at most exponential growth in $\lambda$ for each fixed derivative. Indeed choose the axial frame there by an analytic rotation locally in $\eta$. The source points on the fixed Green sphere then have analytic coordinates, and differentiating the axial exponential and transverse angular mean preserves the bounds. In (6) take $a=sR$ and change variables to $\mu=R\lambda$. The factor inside the integral becomes $R^{-p}b_i(\eta_\theta(t),\mu/R)$ with the same properties for each Taylor coefficient at $(0,0)$. Hence that proof of injectivity applies directly. In detail, for $m=\lceil p\rceil$ convolve the density with $\lambda^{m-p-1}/\Gamma(m-p)$ if $m>p$. This replaces $s^p$ by $s^m$ and gives a density $\lambda^{m-1}$ times an analytic function by rescaling the convolution to $[0,1]$. Integration by parts $m$ times gives a constant plus a Laplace transform of an analytic function. These expressions are closed under addition, multiplication by convolution and conjugation. A zero asymptotic expansion forces the constant and all Taylor coefficients of the density to vanish, hence the function vanishes identically. This justifies passing to fractions as well.

In particular the expansion of (6) belongs to $\mathbb C[[h,u,t]]$ and has constant coefficient in $h$

$$
                R^{-p} f_i(\eta_\theta(t)).
 \tag{8}
$$

This follows either from (7) or from the leading far-field term with the common outgoing normalization. Now extend the proper polynomial ideal to $\mathbb C((h))$. By the weak Nullstellensatz it has a solution over an algebraic closure. The finite list of unknowns belongs to a single field $L=\mathbb C((\rho))$ with $\rho^q=h$ for a positive integer $q$, by the elementary root argument at the end of [Section 2 of the two-wave proof](two-waves-in-any-finite-dimensional-space.md).

## 3. The single exponential cannot satisfy the resulting polynomial

In $L[[u,t]]$ the two equations now have the form

$$
 E+A,\qquad E^{-1}+B,\qquad E=\exp(iku/\rho^q),
 \tag{9}
$$

with $A,B$ in $\mathbb C[[\rho,u,t]][\rho^{-1}]$. By (4) the quotient by (9) has infinite dimension over $L$, since its quotients modulo $(u,t)^N$ have dimensions at least $N$. In particular both germs vanish at the origin and $A,B$ are nonzero. Write $\rho^{a_+}$ and $\rho^{a_-}$ for the first powers of $\rho$ in $A,B$, respectively, allowing negative exponents. By (8) the first coefficients are

$$
 R^{-p} f(\eta_\theta(t)),\qquad R^{-p} g(\eta_\theta(t)),
$$

where $f$ is a nonzero combination of the $f_i$ and $g$ a nonzero combination of their conjugates. Indeed independence on the path prevents cancellation at the smallest power among the unknown coefficients, even if the combination vanishes at $t=0$.

The ideal of (9) contains $AB-1$. Set $T=\rho^{-\min(a_{+}+a_{-},0)}(AB-1)$, an element of $\mathbb C[[\rho,u,t]]$ in this ideal. The key point is

$$
                      T(0,0,t)\not\equiv0.
 \tag{10}
$$

If $a_{+}+a_{-}<0$ this follows from independence on the path, and if $a_{+}+a_{-}>0$ the value is $-1$. If $a_{+}+a_{-}=0$, vanishing identically would give, by setting $u=0$ in (5),

$$
 (1-d\cdot\eta_\theta(t))^{n-1}f(\eta_\theta(t))g(\eta_\theta(t))
                   =(1-d\cdot\theta)^{n-1}.
 \tag{11}
$$

Both sides continue analytically along $[0,1]$, with no denominator remaining. At $t=1$ the left side vanishes and the right side is positive. This proves (10).

Let $m$ be the finite order in (10). We have $m>0$ since (9) vanishes at the origin in $u,t$. The quotient of $\mathbb C[[\rho,u,t]]$ by $T$ is generated by $1,t,\ldots,t^{m-1}$ over $\mathbb C[[\rho,u]]$. Indeed reduce first modulo $(\rho,u)$, where $T$ is $t^m$ times a unit. Lift the remainder and the quotient, then repeat the division on the error at each successive total degree in $\rho,u$. These successive corrections converge formally.

Choose $l\ge0$ with $\rho^l A$ integral in the three variables. Multiplication by it on this finite module is represented on the generators by an $m$ by $m$ matrix over $\mathbb C[[\rho,u]]$. Its monic characteristic polynomial $H$ satisfies $H(\rho^l A)=0$ modulo $T$ by Cayley-Hamilton, which works even with a redundant generating set by lifting the multiplication to the free module. Consequently the ideal of (9) in $L[[u,t]]$ contains

$$
                         H(-\rho^l E).
 \tag{12}
$$

This series in $u$ alone is nonzero. In fact for **any** nonzero polynomial $\sum_j H_j(\rho,u)Y^j$ over $\mathbb C[[\rho,u]]$ substitute $Y=E$ and $u=\rho^q v$. The latter substitution is injective on $L[[u]]$ with values in $L[[v]]$, coefficient by coefficient. Each $H_j(\rho,\rho^q v)$ has polynomial coefficients in $v$ at every power of $\rho$. At the smallest power present among them a vanishing identity would give

$$
                      \sum_j P_j(v)e^{ijkv}=0
$$

with polynomials $P_j$ not all zero. This is impossible by taking $v$ down the negative imaginary axis and using the largest index with nonzero polynomial. Apply this to the nonzero polynomial $H(-\rho^l Y)$.

Thus (12) puts a power of $u$ in the ideal, since a nonzero one-variable series is a power times a unit. Also $T(\rho,0,t)$ is a nonzero series over $L$ by (10). Modulo $u$ it puts a power of $t$ in the ideal. The quotient by (9) is therefore finite-dimensional over $L$ by filtering by the powers of $u$. This contradicts (4), proving the assertion of Section 1.

## 4. Counting the physical obstacles

Suppose (1) contains an uncountable family. Restrict to an uncountable subfamily in a common ball whose patterns have minimal complex affine dimension among such subfamilies. Every further uncountable subfamily has the same affine hull. Choose the $w_i$ from scattered waves forming a basis of the linear span of these patterns, using Rellich uniqueness outside the ball. Each total wave there has form (2).

For clarity we recall the [passage argument](countability-from-variation-of-the-far-fields.md). Use the countable collection of passages consisting of the exterior of the ball and a finite chain of overlapping rational balls from there. Mark all obstacles whose exterior contains a given passage if there are at most countably many such obstacles. Otherwise, a finite affine basis from those obstacles continues the total fields of the entire affine hull onto the passage, by affine combinations. Subtracting the plane wave gives continuations of every $w_i$. On each such passage $G$ is nontrivial and vanishes on each open wall patch where one of these continued fields is zero. The origin may be omitted.

Take the isolated zeros of $G$ on coordinate lines with rational transverse coordinates. Their union is countable and dense along every such patch. Indeed in each smaller graph cylinder some rational line in the graph direction has a nonzero value somewhere in the cylinder by analyticity and continuity, and its intersection with the graph is an isolated zero along that line. At each selected point vanishing of a continued total field is an affine condition on its pattern. If that condition does not hold on the entire affine hull, mark all family members satisfying it. There are at most countably many by minimality. Only countably many obstacles have been marked in total.

For two unmarked obstacles let $H$ be the unbounded common exterior component. Their total fields vanish on $\partial H$. At a common wall point this is immediate. At a point of just one wall take a passage in the other exterior reaching the patch through $H$ and including a small ball across the patch. The continuation of the first field vanishes on the patch since it agrees with its physical values on the adjacent fluid side. Hence $G$ vanishes there. At the dense selected points the affine condition must hold for the whole hull since the first obstacle was unmarked. The other physical field vanishes on the patch by continuity. This argument off the origin suffices by continuity there too.

The outgoing difference vanishes in $H$ by exterior uniqueness. For an irregular union boundary the usual imaginary flux proof works by cutting off and approximating the real and imaginary parts in $H^1$ by truncations away from zero, using their continuity and zero boundary values. Thus all unmarked obstacles have one far field, contradicting the [one-wave finite-list theorem](../scratchpad/finitely-many.md). This proves Theorem 1.

For Theorem 2 group the obstacles by integer enclosing balls and finite rational chains in their exterior from infinity to one fixed point in $C$. On $C$ all the total fields belong to the same finite-dimensional complex Dirichlet eigenspace at $k^2$. Zero trace in $H^1_0(C)$ follows by the same truncation argument and finite dimension by compactness on a bounded set. In each group any linear relation on $C$ continues to infinity. Taking a single field for each distinct direction, a finite relation would give a sum of distinct plane waves tending to zero. Averaging on a line with distinct projected frequencies rules this out. Thus only finitely many directions occur per group. For each of them a basis of the restrictions to $C$ spans all the corresponding fields at infinity as well, hence their far fields lie in a fixed finite-dimensional space. Apply Theorem 1, take the countable union, and use the finite-list theorem for $D'$. This proves Theorem 2.

**What worked.** The product equation $AB=1$ reduces the two surface variables to a finite module over the single phase variable. Scaling that variable by $1/s$ would force an exponential to satisfy a polynomial relation. The forward endpoint in (11) is what makes the reduction finite, even when the unknown coefficients have poles.

**Where this stops.** Theorem 1 counts obstacles whose patterns belong to a common finite-dimensional space. It allows several obstacles with exactly the same pattern. Theorem 2 fixes the physical set $C$, which can itself vary with the two obstacles. Neither theorem excludes an isolated pair matching two prescribed directions.

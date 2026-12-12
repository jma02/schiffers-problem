# Two prescribed waves in any finite-dimensional space of far fields

Let $n\ge2$, $k>0$ and $d_1,d_2\in S^{n-1}$ with $d_1\ne d_2$. Opposite directions are allowed. Use bounded nonempty sound-soft obstacles with $C^2$ boundary and connected exterior, allowing several components.

**Theorem 1.** Let $V$ be **any finite-dimensional complex vector space** of functions of the observation direction. There are at most countably many obstacles $D$ such that
$$
         u_D^\infty(\cdot,d_1)\in V,\qquad
         u_D^\infty(\cdot,d_2)\in V .                              \tag{1}
$$
The same holds with separate finite-dimensional affine spaces for the two columns, by enlarging $V$ to their linear span.

**Theorem 2.** Fix any nonempty bounded connected open set $C\subset\mathbb R^n$. Consider all obstacles $D$ with $C\subset E_D=\mathbb R^n\setminus\overline D$ and all distinct directions $d_1,d_2$ for which the two total fields of $D$ vanish on $\partial C$ in their continuous exterior traces. There are at most countably many choices of $(D,\{d_1,d_2\})$. If one includes an arbitrary competitor $D'$ with both complex patterns equal to those of $D$ in these directions, there are still only countably many triples.

For example fix $K\Subset W$ with connected $C=W\setminus\overline K$. There are at most countably many admissible common auxiliary obstacles $A$ and pairs of directions giving both equalities for $A\cup K,A\cup W$ when $\overline A\cap\overline W$ is empty. One may vary all the positions, shapes, sizes and numbers of components of $A$. A continuous family of such choices over an interval must be constant, using the Hausdorff metric on closed obstacles. Also every connected group of rotations preserving $C$ must preserve the entire realizing triple, by rotating the triple and using connectedness. Here we use that a connected countable metric space is a singleton.

These results remove the dimension restriction in the [three-dimensional calculation](three-dimensional-changes-of-two-patterns.md) and the multiplicity restriction in the [fixed-region argument](fixed-region-varying-arrays.md). Countability permits isolated matching pairs. The fixed-region assertion requires exactly the same open set $C$ for every realization.

## 1. A local equation for every possible wall

We prove the following assertion. Let $w_1,\ldots,w_b$ be any finite list of outgoing Helmholtz solutions outside a ball. On this exterior there is a nontrivial real analytic scalar $G$, given by a polynomial in spatial coordinates, the $w_i$, their conjugates and finitely many of their derivatives, with the following property. On any connected open continuation from that exterior where all the $w_i$ are defined, $G$ vanishes on **every** relatively open regular $C^2$ hypersurface patch on which
$$
 e^{ik d_j\cdot x}+\sum_i c_{ji} w_i(x)=0,\qquad j=1,2              \tag{2}
$$
for some complex constants. The same $G$ works for all choices of the constants. No bound on their size is required.

First we describe how to use the assertion. If (1) holds for an uncountable family, choose an uncountable subfamily in a common ball of minimal complex affine dimension of the paired patterns, as in [Sections 1–2 of the passage argument](countability-from-variation-of-the-far-fields.md). Choose as the $w_i$ the scattered waves of both columns of a finite affine basis. By Rellich uniqueness all scattered waves on the exterior are linear combinations of these. On any rational passage supporting an uncountable subfamily one can continue every $w_i$ by using an affine basis selected from that subfamily and subtracting the known plane waves. The scalar $G$ therefore continues there and is nontrivial. The proof in Section 2 of that argument applies directly. It uses only vanishing on relatively open wall patches. In brief, isolated zeros on rational coordinate lines give a countable set dense on all such patches. After removing countably many exceptions, vanishing of a continued pair at one of those points forces vanishing for every tuple in the affine hull. Comparing any two remaining obstacles on their common exterior now gives both zero traces on its boundary and hence identical patterns. The [one-wave finite-list theorem](../scratchpad/finitely-many.md) gives a contradiction. This proves Theorem 1 given the assertion.

For Theorem 2 group the exteriors by integer enclosing balls and finite chains of rational balls in the fluid from infinity to one fixed point of $C$. Within each of these countably many groups the physical solutions are defined on a common connected set from $C$ to infinity. On $C$ they belong to the complex Dirichlet eigenspace at $k^2$. This follows by applying the truncation $(f-t)_+-(-f-t)_+$ to each real part $f$ and passing to the $H^1$ limit as $t\downarrow0$. The dimension is finite by compactness, with no regularity requirement on $\partial C$. Any linear relation on $C$ extends to infinity, where the plane-wave parts must cancel identically by averaging on a ray with distinct projected frequencies. Thus only finitely many directions occur per group, and **all** scattered far fields in that group belong to one finite-dimensional space, by taking a basis of the restrictions on $C$ and subtracting the incident terms. Apply Theorem 1 for each pair and the finite-list theorem for $D'$.

We now work toward the local assertion. Fix a unit coordinate vector $e$. For a physical point $x$ consider the two-variable parametrization
$$
                   x'=x+u x+v e .
$$
We will obtain a nontrivial analytic scalar $G_e$ vanishing wherever (2) holds along a curve through $x$ in this plane, with $x,e$ independent. Once we have this, take the product over the coordinate vectors $e$ to obtain $G$. At each point $x\ne0$ take a plane transverse to the hypersurface. If the radial vector $x$ is tangent, take a transverse coordinate vector $e$, and otherwise take any coordinate vector independent of $x$. In either case the intersection contains a regular curve through the point. Continuity handles $x=0$. The product is nontrivial by unique continuation of real analytic functions on the exterior.

Use three germs in $u,v$ at zero. Take the two equations (2) with the plane waves divided by their values at $x$, absorbing the same factors in the unknown coefficients of the outgoing waves. Take also the conjugate of the first equation, allowing its coefficients to be independent unknowns. Thus the three fixed terms are $e^{ik d_j\cdot(ux+ve)}$ for $j=1,2$ and $e^{-ik d_1\cdot(ux+ve)}$. The other terms are combinations of $w_i(x')$ or of $\overline{w_i(x')}$, with conjugation on real coordinates followed by Taylor expansion.

For each integer $N\ge1$ use the vector space of polynomials in $u,v$ modulo $(u,v)^N$. Its dimension is $l_N=N(N+1)/2$. Form a matrix with columns all products of the three Taylor polynomials by monomials of degree less than $N$, truncated in this space. A common curve through zero forces
$$
                    \operatorname{rank}\le l_N-N
                      \quad\text{for every }N .                    \tag{3}
$$
Indeed if the quotient by the columns has dimension $a<N$, its maximal ideal has $a$-th power zero by the strictly descending chain of nonzero powers, since the ideal is nilpotent. The zero quotient is included by taking $a=0$. Thus $u^a,v^a$ are combinations of the germs modulo terms of order $N$. Evaluating on any sequence of nonzero common zeros tending to zero gives a contradiction. This uses no analyticity of the curve itself.

The minors expressing (3) are polynomials in the finitely many unknown coefficients over the field generated over $\mathbb Q(i)$ by their real analytic coefficient functions on the exterior, using fractions. This is a countable field. If the polynomials have no simultaneous solution over its algebraic closure, the weak Nullstellensatz gives a finite polynomial combination equal to 1 over that field. Indeed if the ideal were proper a maximal ideal would give a solution over a finite extension. Clearing denominators gives a nonzero polynomial expression in the analytic coefficient functions that vanishes whenever all the minors vanish. Take the squared modulus as $G_e$. The identity obtained by clearing denominators continues on all the stated passages. It remains to prove that the system has no solution over the algebraic closure.

## 2. Passing to a series at infinity without losing identities

Choose a real unit vector $\theta$ such that $\theta,e$ are independent, and the two linear forms
$$
       \ell_j(u,v)=ik(d_j-\theta)\cdot(u\theta+v e),\qquad j=1,2
                                                                    \tag{4}
$$
are independent over $\mathbb C$. Indeed the even part in $\theta$ of the determinant without the factors $ik$ is
$$
           (d_1-d_2)\cdot e-
            ((d_1-d_2)\cdot\theta)(e\cdot\theta).
$$
This is not identically zero. First take $\theta$ perpendicular to the difference, then take both scalar products nonzero if needed. Also choose the ray $x=s\theta$ so restriction to it is injective on the countable coefficient field above. For any nonzero numerator or denominator, the directions on which it vanishes identically along the ray form a closed set with empty interior by analyticity. The countable union of these closed sets cannot contain a nonempty open set by the Baire category theorem. We use only existence of one auxiliary ray in the proof. Both incident directions were prescribed.

On this ray change $u$ to $u/s$, so the displacement is $y=u\theta+v e$. Multiply the two outgoing equations by $e^{-ik\theta\cdot y}$ and the conjugate equation by its inverse. Both the coordinate change and multiplication by a unit preserve the quotient dimensions in (3). Put $p=(n-1)/2$ and normalize the outgoing functions as
$$
           W_i(s,y)=s^p e^{-ik(s+\theta\cdot y)}w_i(s\theta+y).
                                                                    \tag{5}
$$
Use their conjugates on real arguments for the third equation. The factors depending only on $s$ are absorbed in the unknown coefficients. We can make these changes over the field of fractions of analytic functions on a sufficiently late part of the ray. If the original system has a solution over an algebraic closure, the transformed ideal stays proper over this field, since extension of a coefficient field cannot turn a proper polynomial ideal into the unit ideal. Equivalently one can take a common algebraically closed extension and make the substitutions there.

The ring generated over $\mathbb C$ by the Taylor coefficients in $u,v$ of (5) and their conjugates embeds by asymptotic expansion into $\mathbb C[[h]]$, $h=1/s$. Moreover the expansion of (5) has the form
$$
                    \sum_{j\ge0} h^j P_{ij}(u,v)                   \tag{6}
$$
with polynomial coefficients. The injectivity here matters. Merely having formal expansions to all orders would allow a nonzero denominator to disappear.

Here is a proof. For positive axial distance $a$ and transverse vector $z\in\mathbb R^{n-1}$, the outgoing fundamental solution at $(a,z)$ is a nonzero constant times
$$
 e^{ika}\int_0^\infty e^{-at}
       [t(t-2ik)]^{p-1}
       \int_{S^{n-2}}\exp\big(i\sqrt{t(t-2ik)}\,\omega\cdot z\big)
                 \,d\omega\,dt .                                   \tag{7}
$$
Use normalized angular measure, including the two points when $n=2$, and continuous powers on $t>0$. The angular mean is entire in $t(t-2ik)$ by evenness. On the axis the integral without the mean gives a solution of the radial equation $f''+2pf'/a+k^2 f=0$. Integrate by parts using
$$
          \frac{d}{dt}[t(t-2ik)]^p
                   =2p(t-ik)[t(t-2ik)]^{p-1}.
$$
Its leading asymptotic is a nonzero multiple of $e^{ika}a^{-p}$ with the corresponding differentiated expansion, directly from the endpoint $t=0$. Thus it is proportional to the outgoing radial fundamental solution, by the radial Wronskian. Away from the axis (7) satisfies Helmholtz since $(ik-t)^2+k^2=t(t-2ik)$. It is analytic and rotation invariant in the transverse variables, even for one transverse variable. Its series in $|z|^2$ is determined recursively by its values on the axis using the equation. This proves (7) by analytic continuation. Differentiation under the integral near real points is justified since the square root has bounded imaginary part on the positive axis and grows at most linearly there.

Represent $w_i$ by Green's formula on a fixed enclosing sphere, with its single and double layers. In (7) the axial distance is $s+\theta\cdot y$ minus the axial coordinate of the source. The exponential phase in (5) cancels the corresponding oscillation. Each Taylor coefficient in $u,v$ is therefore of the form
$$
           s^p\int_0^\infty e^{-st} t^{p-1} a(t)\,dt,               \tag{8}
$$
where $a$ is analytic near every point of $[0,\infty)$ and it and each fixed derivative grow at most exponentially. This follows directly from (7) on the compact source sphere, including source derivatives. At any given order of $t$ the coefficient before Taylor expansion in $y$ is polynomial in $y$. Indeed the axial exponential uses $-t\theta\cdot y$, and only finitely many terms of the transverse angular mean contribute. This proves the form (6) by termwise endpoint expansion. For each finite order the error estimate follows by splitting at a small fixed positive $t$, applying Taylor's formula on the first interval and exponential decay on the second.

For injectivity let $m=\lceil p\rceil$. If $m>p$, write $s^{p-m}$ as the Laplace transform of $t^{m-p-1}/\Gamma(m-p)$ and convolve in (8). This puts (8) in the form $s^m$ times the transform of $t^{m-1} b(t)$ with the same analyticity and growth. Substitute the integration variable $t u$ in the convolution to see this, with an integrable beta weight on $0<u<1$. For integer $p$ take $b=a$. Integrating by parts $m$ times now gives a constant plus the Laplace transform of an analytic function of at most exponential growth. This class is closed under sums and products by convolution, and under conjugation on the real ray. If the formal expansion of such a function vanishes, its constant and all the Taylor coefficients of its Laplace density at zero vanish. Analyticity along the positive axis gives zero density everywhere. This proves the asserted embedding, and the field of fractions embeds into $\mathbb C((h))$.

The transformed minors have coefficients in this smaller field, which includes the complex constants. If their ideal is proper over the ray field it is proper over the smaller field too. It then stays proper over $\mathbb C((h))$ and has a solution over its algebraic closure by the weak Nullstellensatz. There are finitely many variables even though all orders $N$ are used.

We record the elementary series fact used twice below. Finitely many algebraic elements over $\mathbb C((h))$ can be taken in $\mathbb C((\rho))$ with $\rho^q=h$ for one positive integer $q$. To see the root assertion for a monic polynomial of degree $d>1$, translate away the coefficient of degree $d-1$. If the remaining lower coefficients $a_i$ are not all zero, substitute $X=h^\alpha Z$ with $\alpha=\min_{i<d}\operatorname{ord}_h(a_i)/(d-i)$, and divide by $h^{d\alpha}$. After a finite root of the parameter the coefficients are integral and the reduced polynomial has a nonzero lower term. Since its next-to-leading coefficient is zero, it cannot be a single repeated root. Split into two coprime monic factors modulo the parameter and lift the factorization one coefficient at a time. At each step the corrections of degrees below the two factor degrees are uniquely determined by coprimality. Induct on degree, allowing further finite roots at each step. This proves the assertion, and applies also with a different series variable.

## 3. The formal obstruction

Suppose such a solution exists. Work over $K=\mathbb C((\rho))$ as just described. We have three germs in $K[[u,v]]$ of the form
$$
    E_1+A_1,\qquad E_2+A_2,\qquad E_1^{-1}+B_1,\qquad
                  E_j=\exp(\ell_j(u,v)).                            \tag{9}
$$
Here $A_1,A_2$ are $K$-linear combinations of (6) and $B_1$ a combination of the conjugate series. In particular all three belong to $\mathbb C[u,v][[\rho]][\rho^{-1}]$. The ideal of (9) contains
$$
                              A_1 B_1-1 .                           \tag{10}
$$
We first check that (10) cannot be the zero series, allowing all the unknown coefficients to have poles.

Restrict to $v=0$. Moving by $u\theta$ just replaces $s$ by $s+u$ in the outgoing expansion, with a change in the amplitude normalization. Thus (6) on this line is
$$
         \sum_{l\ge0} h^l a_{il}(1+hu)^{-p-l},\qquad
                        a_{il}=P_{il}(0,0) .                        \tag{11}
$$
The same formula holds with conjugated constants for the incoming expansion. This identity also follows by expanding (8) at $s+u$. Substitute $u=S/h$ formally into the restricted series. This is legitimate since the coefficient of $h^j$ in (11) has degree at most $j$ in $u$. More explicitly the result lies in $\mathbb C[[S]][[\rho]][\rho^{-1}]$ and at any fixed power of $S$ the substitution just shifts the series order by a finite amount. At any power of $\rho$ the coefficient of $A_1B_1$ is now a **finite** sum of multiples of $(1+S)^{-2p-l}$ with integers $l\ge0$. At order zero it cannot equal 1. Indeed $2p=n-1>0$ and the finite sum tends to zero on the positive real axis. This proves nonvanishing of (10).

Multiply (10) by a power of $\rho$ to obtain $T\in\mathbb C[u,v][[\rho]]$ with nonzero polynomial constant coefficient $T_0(u,v)$ in $\rho$. Each germ of (9) must vanish at $u=v=0$ over $K$ by (3) for $N=1$, so $T_0(0,0)=0$. Apply an invertible linear change of $u,v$ so that $T_0(0,v)$ has finite positive order $d$ at $v=0$. The two linear forms in (4) remain independent.

We must still handle the case where clearing denominators multiplies both exponentials by positive powers of $\rho$. We give the algebra explicitly to avoid assuming that the limiting curve is regular or that the coefficients in (9) stay bounded.

**A monic equation for the curve.** Factor
$$
         T=Q P,\qquad
         P\in\mathbb C[[\rho,u]][v],\qquad
         P\ \text{monic of degree }d,\quad P(0,0,v)=v^d,
$$
where $Q$ is a unit at the origin and each coefficient in $\rho$ of $P,Q$ is polynomial in $v$ with coefficients algebraic over $\mathbb C(u)$ in $\mathbb C[[u]]$. In detail, factor $T_0=P_0Q_0$ first over $\mathbb C[[u]][v]$, lifting the coprime factors $v^d,T_0(0,v)/v^d$ at $u=0$. At each power of $u$ obtain the correction to $P_0$ by dividing the current error by the second factor modulo $v^d$ and choosing degree less than $d$. The remaining correction to $Q_0$ follows by division by $v^d$. Its degree is bounded by $\deg_v T_0-d$, including when the degree at $u=0$ drops. The coefficients of $P_0$ are algebraic over $\mathbb C(u)$ because its roots are roots of the polynomial $T_0$ over that field. This gives the same assertion for $Q_0$. Now lift in $\rho$ by the same procedure, using $Q_0$ invertible modulo $P_0$ since the resultant at $u=0$ is nonzero. At each power of $\rho$ only polynomial division and an invertible finite linear system over the algebraic coefficients are used. This proves the factorization. Since $Q(0,0,0)\ne0$, it is also a unit over $K[[u,v]]$. Hence $P$ belongs to the ideal of (9).

**Two equations for the exponential values.** For $j=1,2$ choose $b_j\ge0$ with $D_j=\rho^{b_j}A_j$ in $\mathbb C[u,v][[\rho]]$. Reduce $D_j$ modulo $P$ in the free rank-$d$ algebra $\mathbb C[[\rho,u]][v]/(P)$ by reducing the series successively in $\rho$. Its multiplication matrix has entries with each coefficient in $\rho$ algebraic over $\mathbb C(u)$, by the monic division just described. Let $H_j(X)$ be the characteristic polynomial. By Cayley-Hamilton, $H_j(D_j)$ is zero modulo $P$. This statement holds also in the full series ring, since the quotients from monic division converge coefficientwise in $\rho$. In the ideal of (9) we therefore have
$$
                         H_j(-\rho^{b_j}E_j).
$$
In the **polynomial** $H_j(-\rho^{b_j}X)$ divide out the greatest common power of $\rho$ from its coefficients. The resulting polynomial $J_j(\rho,u,X)$ has nonzero reduction $J_{j,0}(u,X)$ with coefficients algebraic over $\mathbb C(u)$. We have
$$
                  P,\quad J_1(\rho,u,E_1),\quad J_2(\rho,u,E_2)
       \quad\text{in the ideal of (9) over }K[[u,v]].                \tag{12}
$$

**Specialization and contradiction.** For each $N$, the span of the monomial multiples of (12) modulo $(u,v)^N$ is contained in the space of columns in (3). Its rank cannot increase on setting $\rho=0$, since the entries are now integral power series. Thus the quotient
$$
 \mathbb C[[u,v]]/(P_0,\ J_{1,0}(u,E_1),\ J_{2,0}(u,E_2))           \tag{13}
$$
has dimension at least $N$ over $\mathbb C$ for every $N$. It is a finite module over $\mathbb C[[u]]$, since $P_0$ is monic of degree $d$ with $P_0(0,v)=v^d$. Indeed reduce modulo $u$ by $v^d$, lift the remainder to degree below $d$ and repeat on the error divided by $u$. This gives division for arbitrary formal series.

The module (13) stays nonzero after inverting $u$. Otherwise a common power of $u$ would annihilate its finite set of generators, giving finite complex dimension. Taking a maximal ideal of this nonzero finite algebra over $\mathbb C((u))$ gives a root $v=v(u)$ of $P_0$ in a finite extension. By the elementary series fact it is a fractional power series of positive order, or zero, since the polynomial is monic and reduces to $v^d$. The images of the exponentials are the substitutions $E_j(u,v(u))$. This follows from division by $P_0$ before inverting $u$, or by direct substitution since $v(u)$ has zero constant term. Both values satisfy their nonzero polynomial equations over algebraic extensions of $\mathbb C(u)$, so both are algebraic over $\mathbb C(u)$.

But $v(u)$ is itself algebraic over $\mathbb C(u)$ as a root of $T_0$. At least one of $\ell_j(u,v(u))$ is nonconstant since the two forms are independent and both have zero constant term. For a nonconstant such algebraic series $f$, $\exp f$ cannot be algebraic over $\mathbb C(u)$. Otherwise $u$ is algebraic over $\mathbb C(f)$ by the polynomial relation for $f$, giving a nonzero polynomial identity $B(f,\exp f)=0$ over $\mathbb C$. Substitution of the positive-order series $f$ is injective on $\mathbb C[[z]]$, so $B(z,e^z)=0$ identically, impossible by growth along the positive real axis. This contradiction proves the local assertion and both theorems.

**Check on the kernel.** The [numerical comparison](check_axial_kernel.py) evaluates (7) at axial distance $2.3$, transverse length $0.85$ and $k=1.7$ for $n=2,3,4,5,8,11$. With the constant set by the axial asymptotic, the relative differences from the outgoing Hankel formula were below $10^{-26}$ at 36 decimal digits of working precision. This checks the sign and normalization in (7). The proof uses the integral identity itself.

**What worked.** Multiplying the first equation by its conjugate counterpart eliminates one exponential on the wall. The remaining scalar equation has a nonzero polynomial at its first surviving order, even after allowing poles in all the coefficients. The two independent incident phases cannot both become algebraic on the curve it determines. The argument works for opposite incidences as well because the outgoing phase is subtracted from both.

**What remains.** The scalar equation confines possible wall patches and gives countability. It need not prevent two distinct obstacles from belonging to the same fiber. In particular this does not prove that two prescribed directions always identify an arbitrary obstacle.

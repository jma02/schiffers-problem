# Two incident directions and a finite-dimensional space of outgoing fields

Let $E\subset\mathbb R^n$, $n\ge2$, be connected and open and contain the exterior of a ball. Take any finite-dimensional complex space $V$ of outgoing solutions of $(\Delta+k^2)w=0$ on $E$, with $k>0$. Fix **two distinct** unit directions $d_1,d_2$, possibly opposite. For $w_1,w_2\in V$ consider
$$
                  u_j(x)=e^{ikd_j\cdot x}+w_j(x),\qquad j=1,2 .
$$

**Theorem.** There is a nonzero real analytic function on $E$ whose zero set contains **every open $C^1$ hypersurface patch** in $E$ on which both $u_j$ vanish, allowing the two outgoing corrections to vary freely from patch to patch.

In particular these common walls cannot sweep through an open set. No bound on the coefficients of the corrections is required. Finitely many incident directions with at least two distinct members can be treated by taking any pair. The same argument does not treat one incident direction and its complex conjugate. The conjugate of an outgoing wave is incoming.

We prove this with local equations for a common zero, ordinary outgoing propagation to infinity, and an algebraic obstruction there. The point of the local equations is that **the walls themselves never have to be continued to infinity**. Only a finite collection of analytic coefficients needs to be evaluated there.

## 1. How to test a common wall

Fix a real origin and first work off that point, which does not disconnect $E$. Write $x=R\omega$ with $R>0$, $|\omega|=1$. Use a basis $w_l$ of $V$. In a displacement variable $y$ centered at $x$ put
$$
 \begin{aligned}
   L_j(y)&=ik(d_j-\omega)\cdot y,\\
   H_l(y)&=e^{-ikR-ik\omega\cdot y} w_l(x+y),\\
   G_j(y)&=e^{L_j(y)}+\sum_l a_{jl}H_l(y).
 \end{aligned}                                                       \tag{1}
$$
At fixed $x$ these are the two original fields divided by the nonvanishing factors $e^{ikd_j\cdot x+ik\omega\cdot y}$, with an invertible rescaling of each row of arbitrary coefficients. Holomorphic Taylor series in $y$ are understood near zero.

Choose a coordinate $b$ with $\partial_bG_1(0)\ne0$. Define the tangent differential operators
$$
                   T_i=(\partial_bG_1)\partial_i
                         -(\partial_iG_1)\partial_b,\qquad i\ne b .
$$
In the finitely many unknowns $a_{jl},z$ the following are polynomial equations with analytic coefficients in $x$:
$$
 \begin{aligned}
       G_1(0)&=0,\qquad z\partial_bG_1(0)=1,\\
       (T_{i_1}\cdots T_{i_m}G_2)(0)&=0\qquad(m\ge0).
 \end{aligned}                                                       \tag{2}
$$
Include the empty word. These equations are precisely the condition of vanishing of $G_2$ on the formal graph of $G_1=0$ through zero with this simple coordinate. Indeed, restricted to the graph, $T_i$ is differentiation in the free coordinate times the unit $\partial_b G_1$. Induction on order recovers every Taylor coefficient of the restriction. This argument works over any characteristic-zero coefficient field. A real wall with this nonzero derivative supplies such a graph by the implicit function theorem. The real wall projects onto an open set of the remaining coordinates since its tangent space is killed by the differential, and real open sets determine holomorphic germs.

For each $b$ we will prove that (2) has no solution over the algebraic closure of the fraction field of analytic functions, by evaluating the coefficients formally at infinity as specified below. Here is the exact elimination step. If the equations have no common solution over an algebraically closed field, the weak Nullstellensatz applied to the ideal they generate writes one as a polynomial combination of **finitely many** equations. For that finite list and a finite degree bound on the multipliers, this is a consistent linear system comparing coefficients in the unknowns. Its rank and augmented rank are computed using only polynomial expressions in the analytic coefficients of (2). We will choose the formal evaluation so it preserves all those ranks. The same system is then consistent over the fraction field of the analytic functions. Clearing denominators gives a nonzero analytic function that vanishes wherever the physical equations (2) have a solution.

One may remove the normalization (1) at this last step to obtain analytic functions **also at the origin**. Here are details. The unnormalized equations use $e^{ikd_j\cdot(x+y)}+\sum_l c_{jl}w_l(x+y)$ instead of $G_j$, with the same tangent test and the additional unknown for the reciprocal derivative. If these unnormalized equations had a solution over the algebraic closure of the field of fractions of analytic functions on $E$, they would have one over the corresponding enlarged field off the origin. Changing units as in (1) preserves the graph, simplicity and vanishing of the other row, giving a solution there for (2). Thus the unnormalized system too has a polynomial certificate, and one clears its denominators on $E$. The ring of complex-valued real analytic functions on either connected open set is a domain, by the identity theorem.

Multiply the resulting functions for all choices of $b$ and take the squared modulus. This covers every regular point of every common patch. Regular points for the first field are dense on each patch: otherwise its full gradient and its value vanish on an open piece. Extension by zero from one side solves Helmholtz across that piece by Green's formula, contradicting continuation and the incident plane term at infinity. Continuity covers the remaining points.

## 2. Faithfulness of evaluation at infinity

Set $\epsilon=R^{-1/2}$. We need two facts about (1).

1. With $\omega$ fixed, the $H_l$ have expansions in nonnegative integer powers of $\epsilon$ with **polynomial** coefficients in $y$. Each such polynomial satisfies
$$
                     \Delta P+2ik\omega\cdot\nabla P=0.             \tag{3}
$$
2. For every polynomial expression in finitely many Taylor coefficients of the $H_l$ and $e^{L_j}$, if its expansion along the ray is identically zero, the expression itself vanishes on the ray for all sufficiently large $R$.

The second assertion requires care since an asymptotic series alone need not detect exponentially small functions. We give a direct Laplace integral proof. Put $\lambda=(n-1)/2$, $s=1+iu$, and integrate over the unit sphere perpendicular to $\omega$ with normalized area measure, or the average of the two points for $n=2$. Up to a nonzero constant depending on $n,k$, the outgoing fundamental solution evaluated at $R\omega+y$ is
$$
  e^{ikR}\int_0^\infty e^{-kRu}
        u^{\lambda-1}(u-2i)^{\lambda-1}
        e^{iks\omega\cdot y}
       \int_{\eta\perp\omega,\ |\eta|=1}
                     e^{ik\sqrt{1-s^2}\eta\cdot y}\,d\sigma(\eta)\,du .
                                                                    \tag{4}
$$
Use the branch continuous from $u=0$ for $(u-2i)^{\lambda-1}$. The inner average is independent of the square root determination and entire in $1-s^2$ by symmetry. For any fixed bounded complex $y$ the integral and its derivatives converge locally uniformly for $R$ sufficiently large, by an exponential bound in $u$. Each integrand plane solves Helmholtz in $y$.

To verify (4), on the axis it is a radial argument function of $R+\omega\cdot y$. At $y=0$ the integral with its prefactor solves the radial equation in $R$. In the variable $s$ use
$$
       \frac{d}{ds}(1-s^2)^\lambda
                 =-(n-1)s(1-s^2)^{\lambda-1}
$$
and integrate by parts on the ray $1+i[0,\infty)$, with zero endpoint terms. The result has nonzero leading term proportional to $e^{ikR}R^{-\lambda}$ by scaling at $u=0$, with the outgoing derivative by differentiation. This fixes the radial outgoing solution up to the constant. A transverse-rotation-invariant analytic Helmholtz solution is determined by its axial values: expand in powers of the squared transverse radius and use the equation successively, with transverse Laplacian coefficients $2j(2j+n-3)$ at order $j\ge1$. In dimension two use evenness in the transverse coordinate. This proves (4) near the axis and then throughout the required bounded displacement region.

Exterior Green representation on a fixed sphere expresses each $w_l$ in terms of (4) and source derivatives, replacing $y$ by $y-\xi$ for source points $\xi$. After the factor in $H_l$ is included, the remaining axial displacement exponential is $e^{-ku\omega\cdot y}$, times a factor depending on the bounded source. The Taylor coefficients of the integrand in $u$ after removing $u^{\lambda-1}$ are therefore polynomials in $y$, also after the source derivatives. Integration gives powers $R^{-\lambda-j}$ with factors $\Gamma(\lambda+j)k^{-\lambda-j}$ by integrating the Taylor polynomial on a short interval and estimating its remainder and the exponential tail. The same computation applies to all fixed $y$ derivatives. The normalized equation gives (3) coefficient by coefficient.

For a polynomial expression in the jets, each term with $l\ge1$ Laplace factors is the Laplace transform at $kR$ of a convolution
$$
                          u^{l\lambda-1} a_l(u),
$$
where $a_l$ is analytic near zero and real analytic on the positive half-line, of at most exponential growth at infinity. Indeed set the convolution variables equal to $u$ times simplex coordinates. The product of the coordinate weights of exponent $\lambda-1$ is integrable, and the analytic factors have uniform neighborhoods on compact intervals. Products involve only finitely many factors. Add all these densities and a possible constant outside the transforms. The resulting density has a convergent expansion in half-integer powers near zero, with powers greater than $-1$. A first nonzero power would give a nonzero leading term in the asymptotics by the same elementary integration, and the constant is detected separately. Hence a zero formal result forces the combined density to vanish first near zero and then everywhere by analyticity. This proves the second assertion.

For the rank argument of Section 1 there are only countably many minors to check, ranging over finite lists in (2) and integer degree bounds. For each that is not identically zero its expansion has at least one coefficient nonzero on an open dense set of directions. Indeed if the whole expansion were zero on every ray, the preceding paragraph would force vanishing in the far exterior, and the expansion coefficients are real analytic in direction by (4) in local orthogonal frames. A common large lower bound on $R$ suffices for the Laplace representations in all directions. Use Baire's theorem to choose a direction preserving all nonzero minors. We impose in addition
$$
 (a_1(d_1-\omega)+a_2(d_2-\omega))\cdot\omega\ne0
              \quad\text{for every }(a_1,a_2)\in\mathbb Z^2\setminus\{0\}.
                                                                    \tag{5}
$$
Each excluded equation is a proper linear section of the sphere since $d_1\ne d_2$. In particular neither $d_j$ equals $\omega$. The two vectors $d_j-\omega$ are linearly independent since a real line cannot contain three distinct points of the sphere. All the choices are for the proof only; the two physical incident directions remain fixed. There is no exceptional set of incident pairs.

## 3. Reduction to a plane and a common root

Fix this $\omega$. Suppose (2) has a solution over the algebraic closure of $\mathbb C((\epsilon))$, the field of formal Laurent series in $\epsilon$. By the formal Newton–Puiseux theorem the finitely many unknowns lie in $\mathbb C((\tau))$ for some $\tau=\epsilon^{1/N}$, $N\ge1$. Multiply each row by the smallest nonnegative integral power of $\tau$ clearing negative powers in its correction. It now has the form
$$
     B_j(\tau,y)=\tau^{m_j} e^{L_j(y)}
                          +\sum_{\ell\ge0}\tau^\ell P_{j\ell}(y),   \tag{6}
$$
where each $P_{j\ell}$ is a polynomial satisfying (3). Only finitely many terms of the Laurent multipliers and original expansions contribute at each order. If $m_j>0$ then $P_{j0}\ne0$. If $m_j=0$ then $e^{L_j}+P_{j0}\ne0$ since $L_j$ is nonconstant. Thus each reduction $B_j(0,y)$ is nonzero as a series, and it vanishes at $y=0$ by (2).

Restrict $y$ to a real two-plane spanned by $\omega$ and a unit vector $v\perp\omega$. The plane can be chosen so that:

* $L_1,L_2$ remain independent there;
* the differential of $B_1$ at $y=0$ over $\mathbb C((\tau))$ does not vanish there;
* for every $m_j>0$ the highest homogeneous part of $P_{j0}$ is nonzero on $v$.

For the last statement, (3) implies that the highest homogeneous part is independent of the coordinate along $\omega$. Hence it is nonzero somewhere in the perpendicular space. For the differential one can use any one nonzero coefficient of its series. Independence follows by (5) for the individual axial components and independence of the two full forms, since their axial components are nonzero and the transverse linear form obtained by eliminating that coordinate is not zero. These are finitely many proper algebraic exclusions. For $n=2$ the whole plane already has the required properties. In coordinates $s\omega+tv$ the top part in the last test is a nonzero constant times $t^{\deg P_{j0}}$. In particular
$$
  m_j>0\quad\Longrightarrow\quad
  P_{j0}\text{ cannot vanish identically along a line through zero
                  other than the }\omega\text{ axis}.             \tag{7}
$$
Here (7) concerns the restricted polynomial, and also holds for complex lines.

In this plane choose linear coordinates $(X,Y)$ so the $Y$-direction is simple for the first row over $\mathbb C((\tau))$ and neither $B_j(0,0,Y)$ vanishes identically. This avoids the zeros of a finite set of nonzero homogeneous polynomials. The common formal graph from (2) restricts to a common formal graph in the plane: the first row divides the second in the formal displacement ring over $\mathbb C((\tau))$ by the simple-root condition. After restriction, solving the first row for $Y$ gives a root in $X\mathbb C((\tau))[[X]]$ of both rows.

We also need a root with the order of expansion reversed. Regard (6) as series in $\mathbb C[[\tau,X,Y]]$. By formal Weierstrass preparation in $Y$ each is a unit times a monic polynomial $W_j(Y)$ with coefficients in $\mathbb C[[\tau,X]]$ reducing to a positive power of $Y$ at $\tau=X=0$. Their resultant is zero, since there is the preceding common root over the iterated field with $X$ last and the coefficient ring injects into that field. Now embed the same coefficient ring into $\mathbb C((X))[[\tau]]$ instead. The resultant remains zero. Over the algebraic closure of $\mathbb C((X))((\tau))$ the two monic polynomials have a common root $Y_*$ of nonnegative $\tau$-order: a negative order would make the leading monic term dominate. More precisely, take
$$
     K=\bigcup_{q\ge1}\mathbb C((X^{1/q})).
$$
By Newton–Puiseux this field is algebraically closed, and applying the same assertion over $K$ gives $Y_*\in K[[\tau^{1/q'}]]$ for some $q'$. Its constant term $Y_0$ in $\tau$ has positive $X$-order or is zero, by the reductions of the monic polynomials at $\tau=X=0$.

There is now a well-defined substitution of $Y_*$ in each original row, with zero result. In detail, for each coefficient of $\tau$ first substitute $Y_0$ in the Taylor series and its $Y$ derivatives in the $X$-adic sense. Then use Taylor expansion in $Y_*-Y_0$ of positive $\tau$-order, or just its constant term if the increment is zero. This is a ring homomorphism, by the product rule at each fixed order. It kills both $W_j$, hence the original series. The branch
$$
                         y_0=(X,Y_0(X))
$$
therefore lies on both leading zero sets. Below, $L_j$ and the polynomials are written in these plane coordinates.

For completeness the two formal facts just used admit short proofs.

* In preparation over $\mathbb C[[\tau,X]]$ first remove a unit depending on $Y$ so the series reduces to $Y^d$ modulo $(\tau,X)$. Divide $Y^d$ by this series by iterating correction of the error one order at a time in $(\tau,X)$. At each order split the error into powers below $d$ and a multiple of $Y^d$. Put the former into the remainder and correct the quotient by the latter multiplier. The quotient starts at one and is a unit, and the remainder has degree below $d$ with coefficients in $(\tau,X)$. This gives the asserted monic factor. See also [Weierstrass preparation, Section 10](https://www.math.lmu.de/~morel/Teaching/ExSheetAlg/commalg.pdf#page=30).
* For the fractional Laurent series assertion over an algebraically closed field of characteristic zero, start with a monic polynomial and translate its unknown to kill the next coefficient. For degree $d>1$, unless it is a pure power, let $b$ be the minimum of $\operatorname{ord}(a_i)/(d-i)$ over nonzero lower coefficients $a_i$. Substitute the unknown times the parameter to power $b$ and divide out the leading scale. After a finite root of the parameter the polynomial is integral and monic, with some nonzero lower coefficient after reduction. Since its next coefficient is zero it cannot reduce to a power of one linear factor. Split the reduction into two coprime monic factors. Lift the factorization order by order: the corrections of degrees below the respective factor degrees solve the linear equation given by multiplication by the opposite factor and summation. That map is bijective by coprimality and dimension. Apply induction to the smaller degrees. This also covers coefficients already in a common finite fractional extension.

## 4. Two independent phases cannot come from one root

We first show that $Y_0$ is algebraic over $\mathbb C(X)$. If some $m_j>0$ this follows from $P_{j0}(X,Y_0)=0$. Otherwise $P_{j0}(y_0)=-e^{L_j(y_0)}$ for both rows, so neither leading polynomial is zero. Differentiation along $X$ gives
$$
      \left(\nabla P_{j0}-P_{j0}\nabla L_j\right)(y_0)
                                  \cdot(1,Y_0')=0 .
$$
The determinant of these two polynomial rows vanishes on $y_0$. It is a nonzero polynomial: its top homogeneous part is the product of the top parts of $P_{10},P_{20}$ times $\det(\nabla L_1,\nabla L_2)\ne0$. This proves algebraicity in the remaining case.

Set $f_j=L_j(y_0)$. There is no nonzero integer combination of $f_1,f_2$ that is constant. Indeed they both have zero constant term. When some $m_j>0$, such an identity would put $y_0$ on a line through zero on which $P_{j0}$ vanishes. A line containing this branch is parametrized by $X$ and the vanishing is identically along that line. By (7) the line would have to be the $\omega$ axis, contrary to (5). If both $m_j=0$, each $e^{f_j}$ is algebraic over $\mathbb C(X)$. This already gives a contradiction because the independent forms cannot both vanish on a nonconstant branch, and the exponential of a nonconstant algebraic series of positive order is transcendental, as shown below.

It follows in the first case that $e^{f_1},e^{f_2}$ are algebraically independent over $\mathbb C(X)$. We give the argument to include formal branches. A nonconstant algebraic Puiseux series $f$ of positive order has $X$ algebraic over $\mathbb C(f)$, by the polynomial relation and transcendence of $f$ over the constants. If $e^f$ were algebraic too, it would be algebraic over $\mathbb C(f)$. Substitution of $f$ for $z$ is injective on $\mathbb C[[z]]$ by its positive order. This would make $e^z$ algebraic over $\mathbb C(z)$, impossible by comparing the largest exponential on the positive real axis in a polynomial identity. More generally, exponentials of finitely many algebraic series of positive order or zero, with nonconstant pairwise differences, are linearly independent over the field of algebraic Puiseux series. In a shortest dependence, divide by one term and differentiate. The coefficients remain algebraic by implicit differentiation. The resulting shorter relation forces each derivative of a remaining term to vanish, so some exponential of a nonconstant difference would be algebraic. This proves the assertion by using the distinct exponent sums for monomials in the two exponentials.

On the other hand consider two polynomials in the **single** variable $Y$ over $\mathbb C(X,\tau)$,
$$
                 R_j(Y)=-\tau^{-m_j}
                            \sum_{\ell=0}^{m_j}\tau^\ell P_{j\ell}(X,Y).
$$
They satisfy a nonzero polynomial relation $Q(R_1,R_2)=0$ over this field, since there is just one indeterminate. For example the monomials through total degree $l$ grow quadratically in number while their degrees in $Y$ grow at most linearly. Clear denominators in $\tau$ and remove the largest common power of $\tau$ from the coefficients of $Q$. The relation now has a nonzero reduction over $\mathbb C(X)$. But at the common root $Y_*$ both $R_j(Y_*)$ have nonnegative $\tau$-order and their constant terms are $e^{f_j}$ by (6). All omitted terms after division by $\tau^{m_j}$ have positive order. Reducing the relation at $\tau=0$ contradicts the algebraic independence just proved.

Thus (2) has no solution over the formal algebraic closure. Sections 1–2 transfer that obstruction to a single nonzero analytic function on $E$, proving the theorem. $\square$

**What worked.** The polynomial test permits arbitrary sizes of outgoing corrections. A direct limit after normalization could lose both incident waves. Keeping just enough terms for the first nonzero incident contributions makes the two phase factors values of polynomials at one common root. The axial part of the Helmholtz equation prevents the only possible linear phase resonance.

**Limits.** A proper analytic zero set can still contain a particular closed wall. This theorem does not exclude a single prescribed pair of obstacles giving equal data. The finite [checks](check_formal_wall.py) exercise the radial integral, the polynomial drift equation and the algebraic reduction. They are not used to infer an infinite-order identity.

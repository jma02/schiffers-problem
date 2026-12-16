# Three local solutions at a prime angle denominator

**Theorem.** Take two transverse circular arcs in the plane or a
line and a circular arc. Suppose the angle between chosen rays
is $p\pi/q$ in lowest terms, with $q$ prime and $7\le q\le43$.
At every $k>0$ the real vector space of germs of real analytic
solutions of
$$
                      \Delta u+k^2 u=0
$$
vanishing on both arcs has dimension **at most two**.

Consequently, if the arcs occur on the two sound-soft walls
at a crossing on the boundary of the unbounded common exterior,
two arbitrary distinct prescribed plane waves determine which
of the two obstacles is present. This includes opposite directions.
Indeed agreement would give four independent real analytic germs
by the [crossing argument](polynomial-test-at-any-crossing.md#4-applying-the-local-calculation-to-the-prescribed-waves).
No ordering, size or symmetry assumption is made on the two
obstacles. For prime denominators below seven the
[small denominator calculation](circular-arcs-at-a-crossing.md)
already gives the conclusion for two genuine circles, and for
a line and circle except at a right angle.

The [four-order calculation](circular-crossings-by-reduction.md)
covers every denominator through 20. Here we reduce **at the
denominator itself**. This makes all possible orders give the
same residue, eliminating the search over their values in the
first test. The argument gives a sufficient test for any odd
prime $q\ge7$. The verified range in the theorem is finite.

## 1. Three equations in characteristic $q$

Use the variables of
[Section 1 of the four-order calculation](circular-crossings-by-reduction.md).
For convenience recall that $\omega=e^{-2\pi i p/q}$,
$x=c/\bar c$, $s=-k^2/(4|c|^2)$, where $-1/c$ is the second
intersection after placing the crossing at zero with first
tangent horizontal. Write

$$
 d=(q-3)/2,\quad X=n(n+q),\quad
 D(X)=\prod_{j=1}^{d+1}(X+j(q-j)),\quad Z=x+\omega/x,\quad
 S(x)=x+\omega^{(q+1)/2}.
$$

If there are three germs, elimination of equal leading terms
gives three distinct orders $n_i\in q\mathbb N$ with $n_i>0$.
First assume $S(x)\ne0$. For these three orders
$X_i=n_i(n_i+q)$ are roots of the polynomial in $X$

$$
  P_*(X,Z,s)=\frac{D(X)L_q(n;x,s)}
                     {n(\omega-1)x^{d+1}S(x)},                   \tag{1}
$$

where $L_q$ is the first trace difference divided by $s$.
The only new normalization is division by $\omega-1$. The degree
in $X$ is at most $d$ and the total degree in $Z,s$ at most $d$.

Reduce $\mathbb Z[\omega]$ at the ideal $(q,\omega-1)$ with
residue field $\mathbb F_q$. This is possible since the
cyclotomic polynomial $1+t+\cdots+t^{q-1}$ vanishes at $1$
modulo $q$. Every coefficient of (1) is integral at this ideal.
We justify this carefully because direct interpolation at
multiples of $q$ no longer works.

Treat $n$ as a formal variable with the convention $\omega^n=1$
in the phases, as in the
[rational recurrence](polynomial-test-at-any-crossing.md).
Below and including offset $q$, the factors from integration
have denominators $a$ or $n+a$ for $1\le a<q$. Each is a
unit in the ring of power series in $n$ over the localized
coefficient ring. For a monomial with second exponent $b$ or
$n+b$ the trace difference has factor $\omega^b-1$. Use

$$
             \frac{\omega^b-1}{\omega-1}\ \longmapsto\ b .
$$

At intermediate offset $m<q$, $m>0$, the subtraction of pure
terms divides the trace difference by $\omega^m-1$. Cancel
$\omega-1$ first, leaving the denominator $m$ after reduction.
At the final offset take just the normalized trace difference.
At $n=0$ the starting terms cancel so the division by $n$ is
exact, and at least one integration has supplied the factor
$s$. This proves integrality of the series coefficients before
the factors in $x$ are removed. Division by $S(x)$ uses a
monic polynomial, and passage from invariant Laurent powers to
$Z$ uses only monic subtractions. Thus the coefficients of
$P_*(n(n+q),Z,s)$ in $n$ are integral. Descending from the
largest power of $X$ using the leading term $n^{2j}$ of $X^j$
proves the assertion for $P_*$ itself.

Homogenize (1) to degree $d$ with a third parameter $T$.
As in [Section 2 of the four-order calculation](circular-crossings-by-reduction.md),
we can extend the reduction to the parameters in a valuation
ring and scale $(Z,s,1)$ so the reduced projective point is
defined, even for nonintegral parameters. Divisibility by the
monic cubic in $X$ with roots $X_i$ survives. Since all three
reduce to zero, the coefficients of $1,X,X^2$ of the reduced
homogeneous polynomial must vanish at that common point.

In characteristic $q$ we have $X=n^2$ and $D(0)\ne0$. Thus
the same three equations are obtained using the coefficients
of $n,n^3,n^5$ in

$$
             \frac{L_q(n;x,s)}{(\omega-1)x^{d+1}S(x)}.          \tag{2}
$$

Indeed multiplication by $D(n^2)$ acts by an invertible lower
triangular matrix on those three coefficients, and the division
by $n$ then gives the desired even powers. Denote the three
homogeneous forms from (2) by $F_0,F_1,F_2$. It suffices to
check that the products

$$
           s^a Z^b T^{e-d-a-b} F_j,\qquad
       e=3d-2,\quad a,b\ge0,\quad a+b\le e-d,\quad 0\le j\le2    \tag{3}
$$

span every form of degree $e$ over $\mathbb F_q$. This is
ordinary Gaussian elimination. If they span, a common zero
over **any** extension field would have $Z^e=s^e=T^e=0$,
which is impossible for a projective point.

## 2. Computing the forms and the symmetric test

The [verifier](check_prime_crossing.py) computes (2) modulo
$n^6$ with exact integer operations. It samples $x$ at one
element from each reciprocal pair in $\mathbb F_q^*$ excluding
$-1$ and including $1$ once. The $d+1$ sums $Z=x+1/x$ are
distinct since a sum determines the two roots of the
corresponding monic quadratic. The divisors $S(x)=x+1$ are
nonzero here. Interpolation determines every coefficient in
$Z,s$ and the degree bound determines the homogenization.

For detail on the recurrence, the starting monomials are
$w^n-v^n$. Keep separate coefficient arrays for powers with
the factor $w^n$ and those with $v^n$. Index either array by
the extra exponents $(a,b)$ of $w,v$. If the array including
pure terms already determined is $B$, the contribution before
division by the new exponents is given by the series identity

$$
        (1-xw)^2(1-v)^2 M=sxwv B.                               \tag{4}
$$

This follows by summing $j l x^j w^j v^l$ over $j,l\ge1$ in
[the original recurrence](circular-arcs-at-a-crossing.md).
It lets one find each coefficient of $M$ using at most eight
earlier coefficients of $M$ and one of $B$. For $a,b>0$ divide
by $(n+a)b$ for the first array or $a(n+b)$ for the second.
For example division by $n+a$ on the series $\sum v_j n^j$
gives coefficients $u_j=(v_j-u_{j-1})/a$, starting at $u_{-1}=0$.
At each offset set the pure terms by the two trace equations
described in Section 1. At the final offset omit the pure terms
and read the difference, with the factor $s$ removed. The
verifier checks the terms independent of $s$ separately by
the single integration formula. Before dividing by
$x^{d+1}(x+1)$ the coefficient of $n^{2h+1}$ there is
$\sum_{j=1}^{q-1}2x^j/j^{2h}$, from
[equation (3)](circular-crossings-by-reduction.md) after the
additional division by $\omega-1$.

When $S(x)=0$, the first equation vanishes identically for
every order. Then $x$ is primitive of order $2q$ and
$\omega=x^2$. Use the second trace equation as in
[Section 5 of the four-order calculation](circular-crossings-by-reduction.md).
Now require **three** roots in $n(n+2q)$. In this calculation
we work at the auxiliary prime $\ell$ in the table, with the
indicated images of $x$. We use (4) with the actual orders
sampled by the earlier interpolation procedure and with the
original trace factors $\omega^b-1$. The earlier offset $q$
uses the equal split of the trace sum in that procedure.
The verifier checks that the coefficient of $s^{q-2}$ in the
cleared second equation is a nonzero constant, so $s$ can
be reduced. The univariate gcd test enumerates possible
multisets of three residues with multiplicity. The intersection
of the lists over the indicated images of $x$ must include
the residues of the same three integers if a solution exists.

The ranks in (3) and the data for the second test are as follows.
The final intersection is empty in each row.

| $q$ | Rank in (3) | $\ell$ | Images of $x$ |
|---:|---:|---:|:---|
| 7 | 15 | 29 | 4 |
| 11 | 66 | 67 | 3, 5 |
| 13 | 105 | 53 | 4 |
| 17 | 210 | 103 | 3, 10 |
| 19 | 276 | 191 | 11 |
| 23 | 435 | 139 | 8, 10 |
| 29 | 741 | 233 | 29, 49 |
| 31 | 861 | 311 | 11, 41 |
| 37 | 1275 | 149 | 4, 7 |
| 41 | 1596 | 739 | 8, 47 |
| 43 | 1770 | 173 | 4, 9 |

Run `python check_prime_crossing.py` from this directory with
Python 3.8 or newer and the adjacent
[univariate verifier](check_circular_crossing.py). All numerical
tests use exact arithmetic. This proves the theorem.

**What worked.** Dividing out the common phase factor before
reduction gives a regular recurrence at the angle denominator.
Only five orders beyond the constant term in the formal variable
are needed for the first test, independently of the size of the
three actual orders.

**Where this stops.** The proof does not give uniform full rank in
(3) for all primes. For a composite denominator the intermediate
trace divisions and integrations can fail to be units after
reduction. The theorem also allows two independent real solutions
and hence does not by itself exclude a single matching wave.

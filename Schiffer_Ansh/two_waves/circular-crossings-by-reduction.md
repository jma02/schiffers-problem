# Four vanishing orders at a crossing of circular arcs

**Theorem.** Let two bounded nonempty planar sound-soft obstacles
with $C^2$ boundaries and connected exteriors cross transversely
at a point of the boundary of their unbounded common exterior.
Suppose both walls are circular arcs near this point, and the
angle is $p\pi/q$ in lowest terms, $2\le q\le20$. At every $k>0$
and for **any two distinct plane wave directions**, including
opposite directions, the two full complex far fields cannot
agree for both waves. For $3\le q\le20$ one arc may be straight.

Only the two local arcs are prescribed. The conclusion allows
additional common or different material elsewhere. The
[earlier calculation](circular-arcs-at-a-crossing.md) proves
the theorem for $q\le10$. An irrational multiple of $\pi$
already rules out agreement at one direction. We prove the
remaining cases $11\le q\le20$ by exact integer calculations.
The [verifier](check_crossing_reduction.py) uses Python 3.8
or later with the standard library and the adjacent
[trace recurrence](check_circular_crossing.py). Run
`python check_crossing_reduction.py` from this directory.

The improvement requires a different test. Previously four
orders forced a polynomial in the order to vanish identically.
Here the polynomial may have degree **eight**. We use that the
same four integers must work after each reduction of the angle,
even when the geometry and frequency parameters change under
the reductions.

## 1. The polynomial to be tested

A match gives four independent real analytic Helmholtz solutions
near the crossing, zero on both arcs. This is the
[continuation and independence argument](polynomial-test-at-any-crossing.md#4-applying-the-local-calculation-to-the-prescribed-waves)
applied to the real and imaginary parts of the two physical
fields. In particular the argument includes opposite directions.
The leading homogeneous harmonic of order $n$ must vanish on
both tangent lines, so $q\mid n$ and the allowed leading terms
at that order form a line. Elimination thus gives four distinct
positive orders $n_i$ in $q\mathbb N$.

Put the crossing at zero with tangents at angles $0,p\pi/q$ and
the other intersection of the extended circles at $-1/c$.
The change of variables $z=w/(1-cw)$ sends the two tangent
lines to the two arcs. Use the two trace recurrences (1)–(2) in
[the earlier calculation](circular-arcs-at-a-crossing.md).
Write

$$
 \omega=e^{-2\pi i p/q},\qquad x=c/\bar c,\qquad s=-k^2/(4|c|^2),
 \qquad d=\lfloor(q-3)/2\rfloor.
$$

The first defect $L_q(n;x,s)$ is the trace difference at offset
$q$ divided by $s$, with the factor $x$ retained. Recall

$$
 \begin{aligned}
 X&=n(n+q),\qquad D(X)=\prod_{j=1}^{d+1}(X+j(q-j)),\\
 S(x)&=\begin{cases}
     x^2-\omega & q\text{ even},\\
     x+\omega^{(q+1)/2}&q\text{ odd}.
 \end{cases}
 \end{aligned}
$$

The [reflection in the order](polynomial-test-at-any-crossing.md#2-why-the-degree-is-small)
makes $D(X)L_q(n;x,s)/n$ a polynomial in $X$ of degree at most $d$.
The [symmetry argument](arithmetic-of-two-circular-arcs.md)
gives $S(x)\mid L_q(n;x,s)$ for all positive multiples $n$ of
$q$. Section 5 below handles $S(x)=0$ separately.

For $S(x)\ne0$ set

$$
    Z=x+\omega/x,\qquad
    P(X,Z,s)=\frac{D(X)L_q(n;x,s)}{n x^{d+1} S(x)}.                \tag{1}
$$

This is a polynomial of total degree at most $d$ in $(Z,s)$
as well as degree at most $d$ in $X$. Here are the details.
The symmetry of the two trace equations gives

$$
                    L_q(n;x,s)=x^q L_q(n;\omega/x,s).
$$

Indeed replace the two formal variables $(w,v)$ by $(v,\omega w)$.
The two evaluation lines $v=w$ and $v=\omega w$ are exchanged,
up to rescaling along the lines. The starting pair $w^n-v^n$
changes sign. In an integration raising the two exponents by
$j,l$ the factor $x^j$ becomes $x^j\omega^l=x^{j+l}(\omega/x)^l$.
All earlier trace subtractions are unique,
so the transformed solution has the common factor $-x^m$ at
offset $m$ compared with the solution at $\omega/x$.
At offset $q$ the line exchange reverses the trace difference
and the line rescaling contributes $\omega^{n+q}=1$.
This proves the symmetry. The denominator in (1) transforms
with the same factor $x^q$.

A term of $s$-degree $a$ has $a+1$ integrations and its powers
of $x$ in $L_q$ range from $a+1$ to $q-a-1$.
After division by $S(x)$ and $x^{d+1}$ they range from
$-(d-a)$ to $d-a$. An invariant Laurent polynomial with these
bounds is a polynomial in $Z$ of degree at most $d-a$, by
successively subtracting multiples of $Z^{d-a}$ and lower
powers. Polynomial dependence on $X$ follows also by interpolating
at $d+1$ orders before these operations.

Thus we require
$$
                \prod_{i=1}^4(X-X_i)\mid P(X,Z,s),
             \qquad X_i=n_i(n_i+q).                              \tag{2}
$$
Divisibility is at the same parameters for all four integers.
It makes sense even if the specialized polynomial is zero.

## 2. Reduction including unbounded parameters

Use the following primes $\ell$ and images $w$ of $\omega$ in
$\mathbb F_\ell$. Below $w$ denotes a residue.
The last two columns concern Section 5.

| $q$ | $\ell$ | $w$ | Second prime | Image of $x$ in Section 5 |
|---:|---:|:---|---:|---:|
| 11 | 23 | 2, 3, 4 | 67 | 3 |
| 12 | 37 | 8, 23 | 73 | 7 |
| 13 | 53 | 10, 13, 15 | 53 | 4 |
| 14 | 43 | 2, 8, 27 | 113 | 2 |
| 15 | 61 | 12, 15, 16, 22 | 61 | 4 |
| 16 | 97 | 8, 12, 18, 27 | 97 | 19 |
| 17 | 103 | 8, 9, 13, 14 | 103 | 3 |
| 18 | 109 | 4, 34, 43 | 73 | 6 |
| 19 | 191 | 5, 6, 25, 30, 36 | 191 | 11 |
| 20 | 101 | 32, 39, 41, 44 | 241 | 5 |

Each $w$ has exact order $q$, hence defines reduction of
$\mathbb Z[\omega]$ by the cyclotomic polynomial, as justified
in [Section 2 of the earlier calculation](circular-arcs-at-a-crossing.md).
The coefficients of (1) are regular at each indicated reduction.
Indeed the verifier interpolates first in $X$ using actual multiples
$n$ of $q$ with distinct $X$ residues and $0<n\bmod\ell\le\ell-q$.
The recurrence divides only by nonzero elements there. It uses
shifts strictly below $q$, and the phases $\omega^m-1$ for
$1\le m<q$. Interpolation in $Z$ uses nonzero test values of
$x$ with $S(x)\ne0$ modulo $\ell$ and distinct $Z$ residues.
One may lift the $x$ samples to the same integers before
reduction since these are polynomial identities. The verifier
checks that the coefficient of $s^d$ is a nonzero constant
independent of $X$ after reduction.

For clarity, a reduction can always be taken in a valuation
ring containing the localized coefficient ring and having the
same maximal ideal on it. Here is a proof. In a field containing
all the parameters choose by the chain union argument and
Zorn's lemma a maximal local overring $R$ dominating that local
ring, ordered by local domination. Write $\mathfrak m$ for its
maximal ideal. If $a\ne0$ is outside $R$, then
$\mathfrak m R[a]=R[a]$, since otherwise localization at a
maximal ideal containing that ideal would enlarge $R$.
Writing $1$ as a polynomial in $a$ with coefficients in
$\mathfrak m$ shows that $1/a$ is integral over $R$, by
dividing by the highest power and using that the constant
term minus one is a unit. Then $R[1/a]$ is a finite module
and its reduction modulo $\mathfrak m$ is nonzero by the
determinant argument for finite modules. Localizing again
shows $1/a\in R$. Thus any two nonzero elements are comparable
by divisibility. We write $v$ for the corresponding additive
valuation and reduce elements of $R$ modulo $\mathfrak m$.
The residue field may extend $\mathbb F_\ell$.
Explicitly $v(a)\ge v(b)$ for $b\ne0$ means $a/b\in R$,
with strict inequality when $a/b\in\mathfrak m$. For rational
numbers the ordering and reduction of ratios are the ordinary
ones at $\ell$, independent of $w$.

Homogenize $P$ in $(Z,s)$ to degree $d$ using $T$.
Scale $(Z,s,1)$ by the inverse of an entry of smallest valuation.
The reduced triple is nonzero and satisfies (2) with the
homogeneous polynomial and the reduced $X_i$, even for repeated
residues, because the divisor is monic. The point $[0:1:0]$
is impossible by the leading coefficient in $s$.

The possible residues of $X_i$ are $a(a+q)$ for
$a\in\mathbb F_\ell$. In each sorted triple take three equations,
one for each occurrence of a residue $r$, using the coefficient
of $Y^l$ in $P(r+Y,Z,s)$ for occurrence number $l+1$.
These are polynomial equations homogeneous in $Z,s,T$ after
the indicated homogenization. For each pair with at least one
ordinary evaluation, eliminate $s$ by the resultant with both
degrees set to $d$, using an ordinary evaluation first.
A common solution implies that these binary resultants have
a common projective zero $[Z:T]$. Each resultant is homogeneous
of degree $d^2$ or zero, by scaling $Z,T$ in the determinant
or the product formula for the roots of the first polynomial.
This remains true if the second polynomial has a smaller degree
in $s$ by keeping the leading zeros in its coefficient list.
The verifier evaluates at $T=1$ by Euclidean division and
interpolates at $d^2+1$ distinct points. It includes independent
checks against the Sylvester determinant.

A common finite root needs a nonconstant gcd in $Z$, allowing
the all-zero case. A root at infinity needs the coefficients
of $Z^{d^2}$ all zero. Retain a triple if either test is
possible and intersect the lists for all $w$. Keep precisely
those sorted quadruples all of whose triples survive, with
repetitions included. Pruning loses no necessary case because
the integer residues are independent of $w$.

The computation verifies that every remaining quadruple has
**four distinct residues**, of the form
$$
                   r_j=-j(q-j)\pmod\ell,\qquad 1\le j\le d+1.
$$
We label the four by increasing subscripts $i<j<k<l$, using
$k$ only as an index below. In particular, let
$\delta_j$ be the actual integer $X$ at residue $r_j$ plus
$j(q-j)$. All four shifts are strictly positive multiples
of $\ell$. This strict positivity will matter when the
parameters reduce to infinity.

## 3. Comparing the first nonzero terms at infinity

For each remaining quadruple we now retain more information
than mere solvability modulo $\ell$. For a given $w$ check
the following.

* The gcd of all six finite pair resultants is constant and
  nonzero. This eliminates finite parameters. Section 4 gives
  a separate check when the origin has to be considered.
* At $[Z:s:T]=[1:y:0]$ the four polynomials in $y$ have gcd a
  nonzero monomial. A constant eliminates the quadruple at
  once. Otherwise the only possible point is $[1:0:0]$.

We can skip a choice of $w$ when a required test fails. For
each choice that passes, put $t=1/Z,\ y=s/Z$ before reduction.
Both have strictly positive valuation. Write

$$
       H(X,y,t)=t^d P(X,1/t,y/t),\qquad R_j=-j(q-j)
$$

with $R_j$ now an actual integer. To describe the constant term
in $y$, use the one-integration term from
[equation (4) of the arithmetic proof](arithmetic-of-two-circular-arcs.md).
It gives

$$
 P(X,Z,0)=\frac{D(X)}{x^{d} S(x)}
      \sum_{a=1}^{q-1}
        \frac{(2a-q)(\omega^{-a}-1)x^{a-1}}{X+a(q-a)}.             \tag{3}
$$

For even $q$ omit the zero middle summand. At $R_j$ only
$a=j,q-j$ remain after cancellation. In particular the degree
of $P(R_j,Z,0)$ in $Z$ is $d-j+1$, by its leading power at
$x=\infty$. Thus $H(R_j,0,t)$ vanishes to order **exactly**
$e_j=j-1$ at zero in characteristic zero. Also $H(X,0,0)$
is a nonzero multiple of $\prod_{a=2}^{d+1}(X+a(q-a))$.
For $2\le j\le d+1$ the verifier checks that
$H_X(R_j,0,0)$ remains nonzero and computes

$$
 B_j=-\frac{[t^{e_j}]H(R_j,0,t)}{H_X(R_j,0,0)},\qquad
 C_j=-\frac{H_y(R_j,0,0)}{H_X(R_j,0,0)}                            \tag{4}
$$

in the residue field. The subscript range starting at two
accounts for all remaining quadruples in this step.
By the equation $H(R_j+\delta_j,y,t)=0$ one has the exact
form, with coefficients in the valuation ring,

$$
            \delta_j=b_j t^{e_j}+c_j y,\qquad
                 \bar b_j=B_j,\quad\bar c_j=C_j .                \tag{5}
$$

Here the bars mean reduction. Indeed subtract $H(R_j,y,t)$
and divide the difference by $\delta_j$ to obtain a unit.
Then subtract $H(R_j,0,t)$ from $H(R_j,y,t)$ to extract
a factor $y$. Equation (3) is needed before reduction to
extract the full power of $t$ in (5).

Use the four subscripts $i<j<k<l$. Among the choices of $w$
permitting (5), keep those with $B_i B_j C_k C_l\ne0$.
With $g=\gcd(e_i,e_j)$ the verifier finds at least two
different values of **each** of

$$
                  \frac{C_k}{C_l},\qquad
                  \frac{B_i^{e_j/g}}{B_j^{e_i/g}}.              \tag{6}
$$

Here is why this is impossible for the prescribed integers.
Among $\delta_j,\delta_k,\delta_l$ consider the ones of least
valuation. This selection depends only on the integers and
$\ell$. If $v(y)\le e_j v(t)$, then by (5) both $\delta_k$
and $\delta_l$ have valuation $v(y)$ and $\delta_j$ has at
least that valuation. The reduction of $\delta_k/\delta_l$
is $C_k/C_l$. If $v(y)>e_jv(t)$, then $\delta_j$ alone has
least valuation and
$$
         \overline{\delta_i^{e_j/g}/\delta_j^{e_i/g}}
                           = B_i^{e_j/g}/B_j^{e_i/g}.
$$
Thus the same alternative applies to **all** retained reductions
and one of the two ratios must be fixed. This contradicts (6).

## 4. Two quadruples that also require the origin

For $q=18$ with subscripts $(1,3,5,7)$ and $q=20$ with
$(2,4,6,8)$, we check for every listed $w$ that the six finite
resultants have nonzero monomial gcd in $Z$. At $Z=0$ the four
polynomials in $s$ also have nonzero monomial gcd. The only
possible finite reduction is therefore $(Z,s)=(0,0)$.
The check at infinity again gives only $[1:0:0]$ if anything.

For these subscripts $P(R_j,0,0)=0$ in characteristic zero.
Indeed $x^2=-\omega$ gives $Z=0$ and $S(x)\ne0$. In (3) the
two surviving terms contain the factor
$1+\omega^j x^{q-2j}=0$ since $j$ has the parity of $q/2$.
At a possible finite reduction the verifier checks that all
$P_X(R_j,0,0)$ are units and forms the two columns in
$\mathbb F_\ell^4$

$$
        a_j=-P_Z(R_j,0,0)/P_X(R_j,0,0),\qquad
        b_j=-P_s(R_j,0,0)/P_X(R_j,0,0).                           \tag{7}
$$

The vector of four positive integer shifts, divided by an entry
of smallest valuation and reduced, defines a projective point
over $\mathbb F_\ell$ independent of $w$. With a finite
reduction it must lie in the span of the two columns (7).
Indeed, as in (5), the shifts can be expressed exactly as a
matrix times $(Z,s)$ with matrix reducing to (7). The two
columns are independent as checked in the verifier, so scaling
by a least-valuation parameter gives a nonzero reduced vector.
At infinity, which occurs as a possibility only in the second
quadruple, (5) places the point in the span of
$(1,0,0,0)^t$ and $(C_i,C_j,C_k,C_l)^t$ by scaling with the
smaller valuation of $t^{e_i},y$. The two leading columns
are independent here too, and $B_i\ne0$ for the indicated
reductions. These span tests work even when the parameters
reduce in an extension field, since membership of a rational
vector in a span of rational columns is unchanged by field
extension.

For each $w$ take the union of its allowed projective lines
and intersect over all $w$. The verifier enumerates each line
using the $\ell+1$ coefficient pairs $(1,a)$ and $(0,1)$ and
checks that the intersection meets **none** of the finite
lines. Thus either no case remains or every reduction must
be at infinity. In the latter case Section 3 applies.

## 5. The symmetric geometry and the computation

If $S(x)=0$, then $x$ is a primitive $2q$th root of unity,
$\omega=x^2$, and the first defect is an identity in the
order. As in [equations (4)–(6) of the earlier calculation](circular-arcs-at-a-crossing.md)
the second defect, after clearing denominators, is

$$
  \frac{L_{2q}(n;x,s)}{n}
      \prod_{j=1}^{q-1}\big(n(n+2q)+j(2q-j)\big).
$$

It is a polynomial of degree at most $q-2$ in $n(n+2q)$
and at most $q-2$ in $s$. Use the last two columns of the
table. The verifier checks that the coefficient of $s^{q-2}$
is a nonzero constant modulo this prime. Hence $s$ is integral
at the reduction by any one of the four equations. Otherwise
the highest power would have strictly lowest valuation. The four
roots in the order variable must survive with multiplicities.
The earlier univariate gcd test enumerates all multisets of
size four of residues $a(a+2q)$, using successive coefficients
at a repeated root. For each row the resulting list is empty.

For reproducibility, the numbers of quadruples reaching the
last checks in Sections 3 and 4 after intersecting the triple
lists are as follows.

| $q$ | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Quadruples | 1 | 1 | 5 | 5 | 15 | 15 | 35 | 36 | 70 | 70 |

All are excluded. The verifier uses the recurrence at extra
sample orders as a check on the interpolated polynomial. It
does not place an upper bound on any actual vanishing order.

**What worked.** Passing to $Z$ halves the geometry degree.
The reduced equations still have solutions at infinity for
many possible order residues. Comparing the first nonzero
terms of the same four integer shifts in different reductions
eliminates those solutions.

**Where this stops.** The proof gives a finite range of angle
denominators. Its first test and comparison of shifts are
available at larger denominators, but the elimination has to
succeed there as well. The argument requires a transverse
crossing and does not address a strictly nested pair.

# Crossing circular arcs distinguish two prescribed waves

Consider two planar sound-soft obstacles with $C^2$ walls and connected exteriors. Assume that their walls cross transversely at a point on the frontier of the unbounded common exterior. In a neighborhood of that point each wall is an arc of a circle. Neither circle needs to occur anywhere else on the boundary. The two radii are arbitrary, and there may be other obstacle components.

**Theorem.** Let the angle between chosen tangent rays be $p\pi/q$ in lowest terms. For $2\le q\le10$, at every $k>0$, **any two distinct prescribed incident plane waves distinguish the obstacles**, including opposite directions. For $2\le q\le6$, any one plane wave suffices. An irrational multiple of $\pi$ already excludes one wave by the harmonic leading term. For $3\le q\le10$ one of the two arcs may instead be straight.

The result uses the following bounds on the dimension of the real space of analytic Helmholtz solutions near the crossing that vanish on both arcs.

| $q$ | 2 | 3, 4, 5, 6 | 7, 8 | 9, 10 |
|---|---|---|---|---|
| Upper bound | 0 | 1 | 2 | 3 |

Indeed by [the crossing argument](polynomial-test-at-any-crossing.md#4-applying-the-local-calculation-to-the-prescribed-waves) a matching plane wave gives two independent real solutions, and a matching pair gives four. The proof below uses exact integer computations. The [standalone verifier](check_circular_crossing.py) needs only Python 3.8 or later and works with every frequency at once.

## 1. Two tests with unknown frequency and geometry

Move the crossing to zero, with rays at angles $0,\alpha=p\pi/q$. Write the second intersection of the two full circles as $-1/c$, $c\ne0$. This also works for a transverse line and circle. The map
$$
             F(w)=\frac{w}{1-cw}
$$
takes the two tangent lines to the given circles or line. Indeed it maps zero to zero with derivative one and takes infinity to the second intersection. Both lines in the chart are therefore straight to every order. In particular the geometric reflection test alone imposes no restriction here.

Put
$$
        \omega=e^{-2i\alpha},\qquad x=c/\bar c,\qquad
        s=-k^2/(4|c|^2),\qquad
        h=\max(2,\lfloor(q-1)/2\rfloor).
$$
Suppose there are $h$ independent real solutions, with distinct positive leading orders $n_1,\ldots,n_h$ after elimination. Each order is a multiple of $q$. We will get a contradiction for $3\le q\le10$, and treat $q=2$ directly.

Use the recurrence and [Theorem 2 of the polynomial test](polynomial-test-at-any-crossing.md). For clarity we give the full scaled computation here. For a positive multiple $n$ of $q$, start with $w^n-v^n$, $v=\bar w$. At offset $d$, the powers are $w^A v^B$, $A+B=n+d$. Scale every coefficient at this offset by $\bar c^{-d}$. In (6) of that proof $a_j=jc^{j-1}$. Thus a scaled coefficient $b$ contributes at offset $d+j+l$ the coefficient
$$
              \frac{b\,s j l x^j}{(A+j)(B+l)}
\tag{1}
$$
at powers $A+j,B+l$ for $j,l\ge1$. This uses $c^{j-1}\bar c^{l-1}/\bar c^{j+l}=x^j/|c|^2$.

For each positive offset take the sum $B_0$ of its new mixed coefficients and the sum $B_1$ weighted by $\omega^B-1$. At offsets below the target add the two pure powers $w^{n+d},v^{n+d}$ with coefficients
$$
        b_*-B_0,\quad -b_*,\qquad
        b_*=\begin{cases}
               B_1/(\omega^d-1),&q\nmid d,\\
               B_0/2,&q\mid d .
             \end{cases}
\tag{2}
$$
At target $m=q$ or $2q$ put $L_m(n)=B_1/s$, without adding pure powers. This is a polynomial in $s$ of degree at most $\lfloor(m-1)/2\rfloor-1$. Indeed every integration brings one factor $s$ and raises the offset by at least two. In even degree the term using only $j=l=1$ at every step is a radial power times $w^n-v^n$ with zero trace difference, so the putative top coefficient vanishes.

At $m=q$ there are no earlier compatibility conditions. With
$$
      D_m(X)=\prod_{\substack{1\le j<m/2\\q\nmid j}}(X+j(m-j)),
       \qquad X=n(n+m),
$$
the expression $D_q(X)L_q(n)/n$ is a polynomial in $X$ of degree at most $\lfloor(q-1)/2\rfloor-1$. All $h$ orders must be roots. Hence $L_q(n)$ vanishes identically in $n$. In particular the leading large-$n$ term gives
$$
     0=A_q(x)=\sum_{j=1}^{q-1}(2j-q)(\omega^{-j}-1)x^{j-1}.
\tag{3}
$$
In detail, one integration contributes
$$
 \frac{L_q(n)}{n}\bigg|_{\text{one integration}}
       =\sum_{j=1}^{q-1}
          \frac{(2j-q)(\omega^{-j}-1)x^j}{(n+j)(n+q-j)} .
$$
Every additional integration costs another factor $O(1/n)$ before division by $n$, and the factors in (2) are bounded. Multiply by $n^2$ and divide by $x\ne0$.

Since the first test is now an identity, the next necessary condition is that
$$
      P(X)=D_{2q}(X)L_{2q}(n)/n,\qquad X=n(n+2q)
\tag{4}
$$
be a polynomial of degree at most $q-2$ vanishing at all $X_i=n_i(n_i+2q)$. We include the possibility $P=0$. In either case
$$
                       \prod_{i=1}^h (X-X_i)\ \mid\ P(X).
\tag{5}
$$
For $q=2$ the test at 2 vanishes automatically, and (4) with $m=4$ gives the constant $4x(1-x^2)$. A zero would give $x=1$ or $x=-1$, so $c$ is real or purely imaginary and one of the two lines stays straight. This is impossible for two genuine circles, proving the stated dimension zero.

For $3\le q\le10$ compute the coefficients of (4) by interpolation at $q-1$ positive multiples of $q$. For arbitrary $x,s$ we mean the interpolation polynomial, even if the first test fails. At a putative solution it is precisely (4) by the identity of the first test. Its coefficients are polynomials in $s$ of degree at most $q-2$. All computations use rational operations in $x,s,\omega$.

## 2. Why a prime calculation suffices

We spell out the reduction because $s$ is initially an arbitrary real number, and four distinct integer roots can coincide after reduction.

* For a primitive $d$th root of unity $\zeta$, we may reduce $\mathbb Z[\zeta]$ modulo a prime $\ell$ by sending $\zeta$ to **any** element of order $d$ in $\mathbb F_\ell$ when $d\mid\ell-1$. Indeed its minimal polynomial is the cyclotomic polynomial, whose roots after reduction are exactly those elements by factoring $Z^d-1$ and using separability. To recall the irreducibility argument, the monic minimal polynomial $f$ of $\zeta$ and the complementary factor $g$ in $Z^d-1$ are integral. For a prime $r\nmid d$, if $\zeta^r$ were a root of $g$ then $f(Z)$ would divide $g(Z^r)$. Modulo $r$ this is $g(Z)^r$, impossible since the two factors of $Z^d-1$ remain coprime. Repeating with the conjugates shows that all primitive roots belong to $f$.
* We can invert any denominators with nonzero image. If a new complex number satisfies a polynomial over this ring whose leading coefficient has nonzero image, the reduction extends to the ring with this number adjoined, possibly with values in the algebraic closure of the finite field. Indeed localize at the kernel of the reduction and make the polynomial monic. Adjoining the number then gives a finite module over the local ring. Its quotient by the maximal ideal is nonzero. Otherwise a finite generating column would equal a matrix with entries in that ideal times itself. Subtracting from the identity gives a matrix with unit determinant, contradicting generation of a ring containing one. Taking a maximal ideal of the nonzero quotient gives the extension. This works successively for $x$ and $s$ whenever the indicated leading coefficients survive.
* For the interpolation, the verifier takes the first $q-1$ positive multiples $n$ of $q$ with residues strictly between $0$ and $\ell-2q$ and distinct $n(n+2q)$ modulo $\ell$, skipping repetitions. Every denominator in (1), (2) and interpolation has nonzero image. Indeed an exponent in (1) is a positive offset at most $2q$ or $n$ plus such an offset. All primes used exceed $4q$. The polynomial division in (5) is by a monic polynomial, so reduction preserves divisibility **including multiplicities**. We do not evaluate any rational expression at the unknown $n_i$ after reduction.

Here is the common test for divisibility used in both tables below. Over the chosen finite field form the list of possible residues
$$
          \mathcal L=\{a(a+2q):a\in\mathbb F_\ell\}.
$$
For a sorted multiset of residues in this list, a residue $r$ appearing $b$ times requires the first $b$ coefficients of $P(r+Z)$ in $Z$ to vanish. For $P(X)=\sum_j A_j(s)X^j$ these are
$$
        \sum_{j\ge i}{j\choose i} r^{j-i} A_j(s)
                             \qquad(0\le i<b).
\tag{6}
$$
Together with any other required equations in $s$, they have a common solution in the algebraic closure precisely when their polynomial gcd is nonconstant or all are zero. The verifier appends residues one by one, including repetitions, stopping a branch when the gcd is a nonzero constant. This checks all possible integer orders without a size cutoff.

## 3. The two eliminations

**First elimination.** The polynomial (3) has degree $q-2$ and nonzero constant term. It has the factor
$$
 S(Z)=\begin{cases}
       Z^2-\omega,&q\ \text{even},\\
       Z+\omega^{(q+1)/2},&q\ \text{odd}.
      \end{cases}
$$
Indeed these roots satisfy $x^2=\omega$ and $x^q=-1$, which make the terms indexed by $j$ and $q-j$ cancel in (3). We show that **only** these roots need be considered. If $S(x)\ne0$, then $x$ is a root of $A_q/S$. Reduce at the prime and primitive image of $\omega$ below. The verifier checks that $A_q$ splits with $q-2$ distinct roots and its leading coefficient survives. Thus the reduction of $x$ must be in the last column.

| $q$ | Prime | Image of $\omega$ | Roots of $A_q/S$ |
|---|---|---|---|
| 3 | 19 | 7 | none |
| 4 | 41 | 32 | none |
| 5 | 41 | 10 | 7, 19 |
| 6 | 61 | 48 | 15, 52 |
| 7 | 127 | 8 | 9, 15, 65, 90 |
| 8 | 193 | 43 | 18, 56, 60, 94 |
| 9 | 181 | 43 | 7, 25, 32, 102, 161, 169 |
| 10 | 521 | 125 | 161, 167, 230, 329, 372, 470 |

For each listed root compute $L_q(n)$ at the first $\lfloor(q-1)/2\rfloor$ interpolation samples. At least one row retains a nonzero coefficient of $s^{\lfloor(q-1)/2\rfloor-1}$, so $s$ can be reduced too. For $7\le q\le10$ the gcd of the rows is a nonzero constant. For $q=5,6$ include (6) for multisets of size $h=2$. No multiset survives. This proves $S(x)=0$.

**Second elimination.** Now $x$ is a primitive $2q$th root of unity and $\omega=x^2$. Reduce anew, with the images of $x$ below. In each case the coefficient of $s^{q-2}$ in the interpolation polynomial (4) is a nonzero constant in $X$, as verified directly. Hence the equation $P(X_1)=0$ permits extending each reduction to $s$, irrespective of the unknown integer $X_1$. Apply (6) for **two** roots. We only need the first two among the $h$ required orders.

| $q$ | Prime | Images of $x$ | Numbers of surviving residue pairs in the same order |
|---|---|---|---|
| 3 | 13 | 4 | 0 |
| 4 | 17 | 8 | 0 |
| 5 | 31 | 27, 15 | 2, 6 |
| 6 | 37 | 8, 29 | 3, 3 |
| 7 | 29 | 4, 5 | 6, 7 |
| 8 | 97 | 8, 12 | 16, 7 |
| 9 | 37 | 3, 4 | 2, 6 |
| 10 | 41 | 2, 5, 8 | 9, 2, 8 |

For each row the intersection of these lists of pairs is **empty**. The reductions of $s$ may change between the columns of a row, but the two integer values $X_1,X_2$ have exactly the same residues at that prime in every column. Consequently no pair of orders is possible once the first test is an identity and $S(x)=0$. This contradicts the assumed $h$ solutions and proves the theorem.

**Reproduction and scope.** Run [check_circular_crossing.py](check_circular_crossing.py) with Python. The function `defect` implements (1)–(2) using the horizontal exponent and the exponent of the frequency variable as indices. `interpolate` computes (4) by Lagrange interpolation. `multisets` performs the gcd tests (6), and `first` and `second` check the two tables including the extension conditions. The arithmetic is part of the proof. Looking only for real roots of (4) would discard the integer restriction that makes the second elimination work. At $q\ge11$ four orders need no longer force the first polynomial to be identically zero. The argument has no conclusion for general noncircular arcs or for nested boundaries.

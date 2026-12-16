# Arbitrary circular limits for two prescribed waves

The [opposite-incidence proof](opposite-incidences-at-all-layer-radii.md)
used a gap eigenspace of dimension four with angular orders 1 and
20. We now allow arbitrarily many different angular orders in the
gap. Only modes vanishing also on the **third circle** enter
the dimension condition.

**Theorem.** Fix $0<a<b<c$ in the plane at frequency $k=1$.
Let $E$ consist of the real Dirichlet eigenfunctions at eigenvalue
1 in $a<r<b$, together with zero. Continue each by its finite
angular expansion to all $r>0$. Suppose

$$
                  \dim\{u\in E:u(c,\cdot)=0\}\le2 .              \tag{1}
$$

Consider the two obstacles $K_n\cup A_n,\ W_n\cup A_n$ with the
disk inclusions and the shrinking layer in
[the preceding theorem](opposite-incidences-at-all-layer-radii.md),
using the **present** $a,b,c$. Under any of the following conditions,
every fixed pair of distinct incident directions distinguishes the
two obstacles for all sufficiently large $n$, including opposite
directions.

* There is a straight radial passage of clearance $w_n$ with
  $\epsilon_n^2/w_n\to0$.
* More generally there are disk chains in both directions with
  $o(1/\epsilon_n)$ steps, as specified in the preceding theorem.
* The common material is a row of equal disks with arbitrary
  positive gaps, or the dense clear tip condition there holds on
  every angular interval.

For a direct test of (1), in each angular order $l\ge0$ start
a radial solution at $a$ with value zero and derivative one.
Count it only if it vanishes at both $b,c$, with weight 1 at
order zero and 2 otherwise. The sum is the dimension on the
left of (1), and only $l<b$ need be considered by the energy
identity. In particular the condition allows any single such
order, including order zero. Scaling gives the same test and
result at fixed $k>0$ in coordinates $kx$.

The [nonopposite case](all-radii-for-two-waves.md) follows from
its general count theorem. We treat opposite incidences using
a stronger version of the exterior Fourier obstruction.

## 1. Independence of the shifted multipliers

Write $H_n=H_n^{(1)}(c)$ and $q_n=2/(\pi c |H_{|n|}|^2)$.
For every integer $L\ge0$ the asymptotic expansions at infinity of

$$
               1,\quad q_{n+1}/q_n,\quad\ldots,\quad q_{n+L}/q_n
                                                                    \tag{2}
$$

are linearly independent over the rational functions of $n$.
This is an assertion about formal series, so even agreement through
all algebraic orders is ruled out for a nontrivial relation.

By Section 1 of [the two-tail calculation](opposite-wave-fourier-obstruction.md)
the expansion $B(n)$ of $H_{n-1}/H_n$ has real coefficients and
zero radius of convergence in $x=1/n$. It is transcendental over
$\mathbb C(n)$. To see this last step without a convergence
assumption, suppose a formal series $B$ solves an irreducible
polynomial equation $P(x,B)=0$ after clearing denominators.
The derivative $P_y(x,B)$ has finite order $s$ at zero by
separability. Take a truncation $b$ leaving $B=b+x^N u$ with
$N>s$. Then $x^{-N-s}P(x,b+x^N y)$ is analytic near $x=0$,
since its linear coefficient has order zero after division,
higher powers vanish at $x=0$, and the constant term before
division is divisible by $x^{N+s}$ by the formal equation.
The new equation is linear at zero with nonzero linear coefficient.
The analytic implicit function theorem gives its convergent
solution, whose series must be $u$ by recursive uniqueness.
This contradicts divergence.

Define rows $R_{-1}=(0,1)$, $R_0=(1,0)$ and

$$
           R_{j+1}=\frac{2(n+j)}{c}R_j-R_{j-1},\qquad
           R_j=(A_j,D_j).
$$

Then $H_{n+j}/H_n=A_j+D_j H_{n-1}/H_n$. Thus the expansion for
shift $j$ in (2) is $(A_j+D_j B)^{-2}$. Consecutive rows have
nonzero constant determinant. For $i<j$ the determinant of rows
$i,j$ is a nonzero polynomial of degree $j-i-1$, by the same
recurrence in $j$ starting with zero and that constant. In
particular $D_j\ne0$ for $j>0$. The functions
$(A_j+D_j y)^{-2}$ for $j>0$ have distinct double poles over
$\mathbb C(n)$ and are independent together with 1. The
transcendence of $B$ proves the assertion by substitution.

## 2. A test for any two independent angular polynomials

Write $Q$ for the multiplier with coefficients $q_n$. On $r=c$
let $P_1,P_2$ be the traces of $\cos(d\cdot x),\sin(d\cdot x)$.
Suppose $f_1,f_2$ are real distributions on the circle, and put

$$
          G_i=Q(f_i-P_i).
$$

For any two independent real trigonometric polynomials $p_1,p_2$
and any nonzero function $D$ holomorphic on the punctured plane
with $|D(z)|\le C\exp(C\sqrt{|z|}+C/\sqrt{|z|})$,
the following conditions are incompatible.

$$
 \begin{aligned}
       p_1 G_2-p_2 G_1&=0,\\
       D f_i&=Z_i\quad (i=1,2)\quad
          \text{off finitely many angles}
 \end{aligned}                                                     \tag{3}
$$

Here $z=\exp(i\theta)$ and $Z_i$ are trigonometric polynomials.

Indeed, as in Section 3 of
[the two-tail calculation](opposite-wave-fourier-obstruction.md),
each $f_i$ is the restriction of $Z_i/D$ up to the indicated
possible singularities. Suppose either has a singular contribution
on the unit circle or the meromorphic quotients have any poles
elsewhere in the punctured plane. For some $R\ge1$ the **positive**
Fourier tails have the form

$$
             R^n (f_i)_n=\sum_\zeta \zeta^n B_{i,\zeta}(n)
                                  +O(\sigma^n),                 \tag{4}
$$

with finitely many different unit $\zeta$, polynomials
$B_{i,\zeta}$ not all zero, and $\sigma<1$. For $R=1$ subtract
circle principal parts by radial limits and use finite sums of
delta derivatives for point-supported terms, as in that calculation.
Both tails cannot have only exponentially decreasing remainders
if a singularity is present. Reality makes the negative and positive
tails conjugate. Otherwise take the nearest pole modulus outside
the unit circle, using reality to reflect any inside pole.
One takes the nearest among both components, allowing zero
polynomials for one of them.

Let $k_0$ be the largest exponent among $p_1,p_2$. Use Fourier
coefficient $n+k_0$ of the first line of (3), multiplied by
$R^n/q_n$. The $\ell$-th shift, $0\le\ell\le 2k_0$, has at
frequency $\zeta^n$ the formal expansion

$$
 \frac{q_{n+\ell}}{q_n}\left(\frac{\zeta}{R}\right)^\ell
 \left[(p_1)_{k_0-\ell} B_{2,\zeta}(n+\ell)
       -(p_2)_{k_0-\ell} B_{1,\zeta}(n+\ell)\right].
$$

Terms from $P_i$ have faster than exponential decay. At each
$\zeta$ the sum of the displayed expansions over $\ell$ must
vanish formally. Otherwise the largest remaining power of $n$
would give a nonzero finite exponential sum tending to zero,
impossible by Cesàro averaging. By (2) every bracket must
vanish identically. Replacing $n+\ell$ by the same indeterminate
in each bracket, independence of $p_1,p_2$ forces both polynomials
$B_{i,\zeta}$ to be zero. This contradicts (4).

Hence $Z_i/D$ are holomorphic throughout the punctured plane
and agree with $f_i$ on the circle without singular terms.
If one $Z_i$ is nonzero, $D$ has only finitely many zeros and
is a Laurent polynomial by the growth argument in Section 4 of
[the two-tail calculation](opposite-wave-fourier-obstruction.md).
Then so are $f_1,f_2$. If both $Z_i$ vanish, both $f_i$ vanish.
In either case the first line of (3) is impossible. In coefficient
$n+k_0$ divide by $q_n i^n \exp(-in\arg d) J_n(c)$. The terms
from all lower exponents tend to zero by the fixed argument
large order formulas. The even and odd orders then force both
$(p_2)_{k_0}=0$ and $(p_1)_{k_0}=0$ from the cosine and sine
incident waves respectively. This proves the test.

## 3. Application of the test

We give the steps that change from the
[opposite-incidence proof](opposite-incidences-at-all-layer-radii.md).
Assume matching on a subsequence for $d,-d$. Retain its notation
for the real and imaginary parts $X_{i,n},Y_{i,n}$ of the two
standing fields, its exterior limits and its gap norms. All
compactness, chain and tip estimates in Section 1 there only
need the finite angular expansion of $E$.

First the four exterior real limits are independent. Otherwise
a nonzero standing incident wave $P$ has zero limiting outgoing
correction, since a real outgoing correction vanishes. Its real
field must have gap norm tending to infinity, because $P(c,\cdot)$
has infinitely many Fourier coefficients. Dividing by that norm
gives a unit inner limit in $E_0=\{u\in E:u(c,\cdot)=0\}$.
If $E_0=0$ this is already impossible. By (1) the remaining
possibilities are a single radial order, or one nonradial pair.
The sign conclusion of
[the sector comparison](reciprocal-transfer-on-a-sector.md)
requires $P(c,\cdot)$ to agree in sign with a nonzero normal
derivative from that space wherever both are nonzero.

In the radial case the derivative is constant. But $c>\pi/2$,
since a gap eigenfunction extended by zero to $(-c,c)^2$
has Rayleigh quotient 1, giving $1\ge\pi^2/(2c^2)$.
Hence $\cos(c\cos\theta-\beta)$ changes sign for every $\beta$.
In a nonradial order $l\ge1$, both $b-a$ and $c-b$ exceed
$\pi$, since after multiplication by $\sqrt r$ the radial
equation has coefficient $1-(l^2-1/4)/r^2<1$. The interval
Poincaré inequality gives the spacing bound. Thus $c>2\pi$.
In the open half-turn measured from the incident direction the
standing wave has at least four successive simple zeros with
equally spaced cosines. They cannot coincide with equally spaced
angular zeros, by the second difference argument in Section 1
of the opposite-incidence proof. This proves independence.

We can therefore apply uniform real doubling to all combinations
by subsequence extraction. Choose two orthonormal real coefficient
vectors giving fields $u_{i,n}$ orthogonal on the gap to the zero
extensions of $E_0$, at a cost of at most two equations. As in
Section 2 there, both gap norms tend to zero. To recall why,
a diverging selected norm would give a unit inner limit in
$E_0$ orthogonal to it. Every bounded field in the original
real span with bounded coefficients and gap norm has zero
limiting trace, by the current comparison with a normalized
diverging field if one exists, and otherwise by the finite trace
test on each traveling wave. These arguments use only the finite
angular sum and radial uniqueness. The selected limits in the gap
are therefore zero by orthogonality.

Divide the selected fields by the larger of their two gap norms.
Let $p_i$ be the resulting limiting inner traces and $G_i$ the
normal derivatives into the exterior of the unscaled exterior
limits. At least one $p_i$ is nonzero by orthogonality to $E_0$.
Both are real trigonometric polynomials. The $G_i$ are independent
analytic functions by exterior independence, zero trace and Cauchy
uniqueness. The sign comparison applied from outside to inside
to every real combination gives $p_1 G_2-p_2 G_1=0$.
Consequently $p_1,p_2$ are independent.

We must still check cancellation of the two limiting incident
parts. Write their real standing coefficients as $L_{i,1},L_{i,2}$
for the cosine and sine respectively. By (4) of the
opposite-incidence proof, the positive Fourier coefficients of
$G_i$, after removing the common nonzero factor
$-2i\, i^n \exp(-in\arg d)/(\pi c H_n)$, are
$L_{i,1}$ for even orders and $-i L_{i,2}$ for odd orders,
up to errors smaller than every inverse power of $n$.
Indeed the errors are the incoming coefficients from conjugated
outgoing fields, bounded by $C/|H_n^{(1)}(r_0)|$ on using any
fixed exterior radius $r_0>c$.

If either polynomial $L_{2,k}p_1-L_{1,k}p_2$, $k=1,2$,
is nonzero, take the largest exponent $h$ among these nonzero
polynomials. In coefficient $n+h$ of $p_1 G_2-p_2 G_1=0$
divide by the common factor above. At exponents larger than $h$
only the errors survive and these still tend to zero after any
fixed shift, since the Hankel ratios cost at most a polynomial.
Lower exponents vanish in the limit as before. The two parities
force both coefficients at $h$ to vanish, a contradiction.
Thus independence of $p_1,p_2$ gives $L_{i,k}=0$ for all $i,k$.

By an invertible real change **of the two selected fields only**,
arrange that their exterior limits are the original $Y_i^+$.
Apply this same change to $p_i,G_i$, retaining the previous common
normalization. The real exterior traces $f_i$ of $X_i^+$ exist
as distributions by exterior doubling. Since $Y_i^+$ have zero
trace, $G_i=Q(f_i-P_i)$ in the original standing basis.
If $X_{i,n}$ has bounded gap norm on a subsequence then $f_i=0$.
Otherwise extract a subsequence with divergent norm. Pair
$X_{i,n}$ divided by that norm with the first selected field
in the reciprocity conclusion of
[the sector comparison](reciprocal-transfer-on-a-sector.md).
Exactly as in Section 3 of the opposite-incidence proof this gives

$$
            A G_1 f_i=B z_i p_1
$$

away from finitely many zeros, with $z_i$ a nonzero trigonometric
polynomial, $A+B=1$ and $A>0$. Hence (3) holds with $D=G_1$,
which has the stated growth by its multiplier formula and the
polynomial bounds for distribution coefficients. Section 2
contradicts (3), proving the theorem.

[Checks](check_hankel_shift_independence.py) verify the polynomial
determinants and sample the formal shift identities.

**What worked.** Distinct double poles separate every fixed shift.
This removes any need for the two surviving angular functions to
be a cosine and sine of the same order.

**Where this stops.** We have not excluded two different orders
vanishing on the same three circles in general. The proof also
requires one of the listed access or disk conditions and limits
with concentric central walls.

# A Fourier obstruction for opposite waves, including singular traces

This is a test for a limiting field on the **outside** of a circular
layer. At opposite incidence one can prescribe the standing incident
waves $\cos(d\cdot x)$ and $\sin(d\cdot x)$ by linear combination.
Assume their complex total fields in $r>c$ have real traces on the
circle in the distribution sense. Write $f_1,f_2$ for the traces
and $g_1,g_2$ for the radial derivatives of their imaginary parts.
Here $k=1$. The scattered parts are outgoing.

Let $Q$ denote the Fourier multiplier on the circle with
strictly positive real coefficients

$$
        q_n=\frac{2}{\pi c\,|H_{|n|}^{(1)}(c)|^2},
           \qquad n\in\mathbb Z .
$$

Then $g_i=Q(f_i-P_i)$, where $P_i$ is the corresponding real
incident trace. Indeed the outgoing derivative multiplier is
$(H_{|n|}^{(1)})'(c)/H_{|n|}^{(1)}(c)$, whose imaginary part is
$q_n$ by the Wronskian. Evenness in $n$ gives the assertion for
real boundary data. This identity holds after any common real
linear change of the two fields.

**Theorem.** Let $P=P_1+iP_2$ after any invertible real linear
change of the two standing waves. Take any complex distribution
$F$ on the circle and put $G=Q(F-P)$. For any integer $m>0$ the
following conditions are incompatible.

1. $G=\tau(\theta)e^{im\theta}$ with $\tau$ real and not identically
   zero.
2. For some trigonometric polynomial $Z$, possibly zero,
   $\tau F=Z$ off a finite set of angles, as distributions there.

The complex notation here encodes a pair of real functions. The
statement permits singular distributions at the excluded angles.
It will matter that a polynomial angular factor cannot absorb an
arbitrary change in the two Hankel orders.

## 1. A nonrational asymptotic series

For each positive integer $d_0$ the ratio
$\rho_n=q_{n+d_0}/q_n$ has a full asymptotic expansion in $1/n$,
starting with $(c/(2n))^{2d_0}$. This formal series is not the
expansion at infinity of a rational function of $n$.

Here are details to establish the last assertion. Put
$H_n=H_n^{(1)}(c)$, $a=c/2$ and $b_n=H_{n-1}/H_n$ for large
positive $n$. The [large order asymptotic](https://dlmf.nist.gov/10.19)
gives $b_n\sim a/n$, and the three-term recurrence gives

$$
              b_n=\frac{a}{n-1-a b_{n-1}}.                      \tag{1}
$$

It determines an expansion $B(n)$ to every order, with real
coefficients. Indeed substitution of an approximation of error
$O(n^{-s})$ at $n-1$ gives error $O(n^{-s-2})$ at $n$, and one
can start with zero. This also constructs the unique formal
series $B(n)=O(n^{-1})$ satisfying (1).

The series has zero radius of convergence in $1/n$. All its
coefficients are nonnegative by (1), since a shift $n\mapsto n-1$
preserves that property. Coefficientwise,

$$
 B(n)\ \succeq\ \frac a{n-1}
                   +\frac{a^2}{(n-1)^2}B(n-1) .
$$

Iterating, for each fixed $j\ge1$ it dominates
$a^{2j-1} n^{-2(j-1)}/(n-j)$. This lower bound alone gives
limsup of the coefficient roots at least $j$ for every $j$.

The recurrence expresses $H_{n+d_0}/H_n$ as
$A(n)+D(n)b_n$ with real polynomials and $D$ nonzero. For the
first step these polynomials are $n/a,-1$. At each further
step the degree of $D$ increases by one, by the recurrence.
Thus the expansion of $\rho_n$ is $(A+D B)^{-2}$ since the
formal series is real. If it were rational then the Laurent series
$A+D B$ would converge near infinity, by the convergent binomial
expansion of a square root after removing its leading monomial.
This would make $B$ convergent, a contradiction.

## 2. A relation between opposite Fourier tails

Use subscripts for Fourier coefficients and $z=e^{i\theta}$.
From reality of $\tau$ and the first condition we have
$G_{-n}=\overline{G_{n+2m}}$. Thus with $d_0=2m$,

$$
       F_{-n}-P_{-n}
            =\rho_n\,\overline{F_{n+2m}-P_{n+2m}} .              \tag{2}
$$

The coefficients of $P$ decay faster than any exponential in
either direction by the Bessel expansion.

In particular the following behavior of $F$ is impossible.
For a common $R\ge1$, finitely many distinct unit numbers $\zeta$,
and polynomials $A_\zeta,B_\zeta$ not all zero, suppose

$$
 \begin{aligned}
  R^n F_{-n}&=\sum_\zeta \zeta^n A_\zeta(n)+O(\sigma^n),\\
  R^n\overline{F_{n+2m}}&=\sum_\zeta \zeta^n B_\zeta(n)+O(\sigma^n),
                  \qquad 0<\sigma<1 .
 \end{aligned}                                                    \tag{3}
$$

Then (2) implies the formal identities $A_\zeta=\rho B_\zeta$
for every $\zeta$, where $\rho$ is the expansion from Section 1.
Indeed if any difference were formally nonzero, take the largest
power of $n$ remaining across all the differences and divide by
it. The resulting finite sum of distinct unit exponentials tends
to zero, so every leading coefficient vanishes by Cesàro averaging
against the conjugate exponentials. This proves the identities,
which contradict nonrationality.

## 3. Removing possible singularities

The positive-order Hankel asymptotic gives
$q_n\le C^{n+1}/((n-1)!)^2$ for $n\ge1$. Since Fourier coefficients
of a distribution have polynomial growth, $G$ and
$\tau=z^{-m}G$ extend holomorphically to $0<|z|<\infty$,
with bounds

$$
           |\tau(z)|\le C\exp(C\sqrt{|z|}+C/\sqrt{|z|}).         \tag{4}
$$

For example absorb powers of $n$ into the geometric factor and
use $\sum x^n/(n!)^2\le\exp(2\sqrt x)$ for $x\ge0$.
By the second condition $F$ equals the meromorphic function
$Z/\tau$ on the unit circle except at finitely many points,
including the finitely many zeros of $\tau$ there.

If there are poles on the circle, subtract their principal parts,
taking their distributional radial limits from $|z|>1$. These
exist since $(z-z_0)^{-l}$ for $|z_0|=1$ expands on the outer
side in negative powers with polynomially growing coefficients.
The remaining meromorphic function is holomorphic on an annulus
about the circle. Any further discrepancy with $F$ is supported
at finitely many points, hence a finite sum of delta derivatives.
For completeness, a distribution of order $s$ supported at one
point vanishes on functions whose derivatives through order $s$
vanish there. Multiply such a test by cutoffs shrinking to the
point and use Taylor expansion to make the $C^s$ norm tend to
zero. A partition of unity gives the finite set version.

Thus the coefficients have the form (3) at $R=1$ unless all
singularities and point contributions are absent. Indeed the
positive tail first detects any point distributions, as the
chosen principal parts have only negative powers. The negative
tail then detects every nonzero principal part by its highest
pole order at each point. This contradicts Section 2. We conclude
$F=Z/\tau$ on an annulus containing the unit circle.

If $Z/\tau$ has any poles elsewhere in the punctured plane,
choose the smallest $R>1$ for which there is a pole at modulus
$R$ or $1/R$. Subtracting the finitely many principal parts
there leaves a function holomorphic in a slightly larger annulus.
The outer poles contribute polynomial times geometric sequences
to the positive tail, the inner ones to the negative tail. This
again gives (3), with at least one polynomial nonzero. Thus
$Z/\tau$ is holomorphic throughout the punctured plane.

## 4. Finishing the obstruction

If $Z$ is not identically zero, $\tau$ has only finitely many
zeros in the punctured plane, counted with multiplicities, since
each must be canceled by $Z$. Divide out the polynomial of these
zeros. The resulting zero-free holomorphic function has the form
$z^k\exp L(z)$ with $k$ integral and $L$ single-valued holomorphic.
Indeed remove the winding around zero and integrate the logarithmic
derivative. By (4), on circles of radius $r$ tending to infinity
or to zero, $\Re L$ is bounded above by
$C(1+\sqrt r+1/\sqrt r)$. Its circular mean is constant by
the Laurent expansion. Hence its mean absolute value satisfies
the same bound with a new constant. For each $j>0$, its Fourier
coefficient $(L_j r^j+\overline{L_{-j}}r^{-j})/2$ then forces
$L_j=L_{-j}=0$ by taking the two limits. Thus $\tau$ is a Laurent
polynomial, and $F=Z/\tau$ is a Laurent polynomial as well.
If $Z=0$ we already have $F=0$.

Finally (2) for a Laurent polynomial $F$ gives
$P_{-n}=\rho_n\overline{P_{n+2m}}$ for all large $n$. At each
even order the incident coefficient vector before the real
change of basis is supported in its cosine entry, and at each
odd order in its sine entry. The invertible change therefore gives
$|P_{\pm n}|\asymp |J_n(c)|$ for positive $n$. But
$J_n(c)\sim(c/2)^n/n!$, so the right side has magnitude
$o(|J_n(c)|)$. This is the final contradiction.

[Checks](check_opposite_fourier.py) test the coefficientwise
lower bound in (1) and both tail scalings.

**What worked.** The two Fourier tails of a meromorphic function
have polynomial factors at the nearest poles. The ratio dictated
by the two opposite waves cannot equal a quotient of such factors,
even to all algebraic orders.

**Where this stops.** This test needs the two trace identities
in the statement. It does not by itself show that scattering
through any particular layer produces them.

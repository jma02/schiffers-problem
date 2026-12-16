# A surrounding layer with a different center

**Theorem.** In the plane at $k=1$ take any $0<a<b$ and any
nonzero point $y$ with $|y|+b<c$. Let the central obstacles
$K_n,W_n$ be squeezed between disks of radii $a\pm\eta_n$ and
$b\pm\eta_n$, respectively, centered at $y$, with $\eta_n\to0$.
Let the common material $A_n$ be in $c-\epsilon_n\le |x|\le c+\epsilon_n$
about the **origin**, with $\epsilon_n\downarrow0$. Assume
$K_n\cup A_n$ and $W_n\cup A_n$ are admissible bounded sound-soft
obstacles with $C^2$ boundaries and connected exterior.

Every single prescribed plane wave distinguishes these two obstacles
for all sufficiently large $n$ in any of the following cases.

* A radial segment through the layer has clearance $w_n$ with
  $\epsilon_n^2/w_n\to0$. More generally a chain of
  $o(1/\epsilon_n)$ doubling steps reaches a fixed exterior disk
  from a fixed disk of the gap, in the sense of
  [the disk chain condition](opposite-incidences-at-all-layer-radii.md).
* The layer consists of disjoint disks of radius $\epsilon_n$
  centered on $|x|=c$, with arbitrary positive gaps.
* Even with arbitrary other common material in the layer there
  are such disks with clear tips becoming dense on **one** fixed
  angular interval, as in [the row theorem](equal-disks-in-a-thin-layer.md).

There is no condition on how many modes occur at the two central
radii. In particular this holds at every layer radius strictly
enclosing the larger limiting disk, as long as the two centers
differ. The constants need not be uniform as $y\to0$.

## 1. Opposite growth of two angular extensions

Use $z=\exp(i\theta)$ and write $f^*(z)=\overline{f(1/\bar z)}$.
Let $g$ be the radial derivative of the total field on the disk
of radius $c$ for incidence at angle $\alpha$. Its coefficients are

$$
        g_m=-\frac{2i}{\pi c}
              \frac{i^{|m|}\exp(-im\alpha)}{H_{|m|}^{(1)}(c)} .
$$

Both $g,g^*$ are holomorphic for $0<|z|<\infty$. On the ray
$i\exp(-i\alpha)(c/2)z=x>0$ there is a $\kappa>0$ such that
as $x\to\infty$,

$$
              g(z)\sim(2/c)x\exp x,\qquad
              |g^*(z)|\le C\exp((1-\kappa)x).                   \tag{1}
$$

The first follows by summing the positive orders using
[the fixed argument asymptotic](https://dlmf.nist.gov/10.19).
For clarity set $u=c/2$ and

$$
           b_n=\frac{-i\,n!}{\pi u^{n+1}H_{n+1}^{(1)}(c)} .
$$

Then $b_n\to1$ and the positive order contribution to $g$ is
$(2/c)x\sum_{n\ge0} b_n x^n/n!$. For $g^*$ it is the analogous
sum with $-x$ and $\bar b_n$. Nonpositive orders stay bounded.
We verify the exponential saving in the alternating sum because
a fixed number of asymptotic terms does not suffice.

For $|n-x|\le x/8$, put $J=\lfloor x/8\rfloor$ and define

$$
 T_x(w)=\sum_{j=0}^J
        \frac{u^{2j}}{j!\,w(w-1)\cdots(w-j+1)}
$$

with term 1 at $j=0$. On $|w-x|\le x/2$ this is $1+O(1/x)$
since each denominator factor has modulus at least $3x/8$.
At the indicated integers $n$,

$$
                  b_n=1/T_x(n)+O(\exp(-C_0 x\log x))             \tag{2}
$$

for some $C_0>0$. Indeed the finite sum of
[the integer-order series for $Y_{n+1}$](https://dlmf.nist.gov/10.8.E1)
after division by its first term gives exactly this sum up to
index $n$. The tail past $J$ is bounded by
$\sum_{j>J}u^{2j}/j!$. The logarithmic term, the regular series
and the $J_{n+1}(c)$ term in the Hankel function after the same
normalization are bounded by
$C(1+n)u^{2n+2}/(n!(n+1)!)$, by the factorial denominators
and the logarithmic growth of the digamma values at integers.
The reciprocal has the same error bound for large $x$.

Let $K=\lfloor x/1000\rfloor$. Replace $\bar b_n$ by the degree
$K$ Taylor polynomial $P_x$ of $1/T_x$ at $x$. Its coefficients
at $(w-x)^j$ are real and bounded by $2(2/x)^j$ by Cauchy's
estimate. In the central range the replacement costs
$O(4^{-K})$ per term by (2). Outside it,

$$
       |P_x(n)|\le 2(K+1)\exp(2|n-x|/1000).
$$

Thus even summing with absolute weights $x^n/n!$ the total error
is at most $C\exp((1-\kappa_0)x)$ for some $\kappa_0>0$. For
the tail, use $t=1/32$ and

$$
  \sum_{n\ge0}\frac{x^n}{n!}\exp(\pm t(n-x))
                 =\exp(x(\exp(\pm t)\mp t)).
$$

On $|n-x|>x/8$ this saves the factor
$\exp(-(t-2/1000)x/8)$ compared to the larger exponential
weight, and $\exp(\pm t)\mp t<1.001$.

For the polynomial itself, the signed centered moments are
derivatives at $s=0$ of $\exp(-x\exp s-xs)$.
On $|s|=1/10$ its modulus is at most $\exp(-0.7x)$.
The $j$-th moment has magnitude at most
$j!10^j\exp(-0.7x)$. Multiplying by the polynomial coefficients
and summing costs a bounded factor since $20K/x\le1/50$.
This proves (1), decreasing the saving to absorb the factor $x$.

**Consequence.** Suppose $L,L^*,B,B^*$ are holomorphic on
the punctured plane and each is bounded at infinity by
$C\exp(C\sqrt{|z|})$. If

$$
                      L^*(g-B)=L(g^*-B^*) ,                    \tag{3}
$$

then $L=0$. Otherwise (1) forces exponential decrease of $L^*$
on the indicated ray. A nonzero holomorphic function on the
punctured plane with this growth cannot decrease exponentially
along a ray. Here is a short proof. Rotate the ray to the positive
axis and call the function $h$, with $|h(r)|\le C\exp(-\gamma r)$.
In the first quadrant outside a fixed disk multiply $h(w)$ by
$\exp((\gamma/2+i\gamma/2)w)$. The product is bounded on both
rays and has at most exponential growth. It is bounded throughout
the quadrant by the maximum principle, damping first by
$\exp(-\delta(e^{-i\pi/4}w)^{3/2})$ and letting $\delta\downarrow0$.
Thus $\log|h|$ is bounded above by a negative multiple of the
radius on a fixed angular interval at large radii. Elsewhere
it is at most $O(\sqrt{|w|})$. This contradicts convexity of
the circular mean of $\log|h|$ in the logarithm of the radius,
which gives an affine lower bound in that variable. Convexity
follows by radial averaging of the subharmonic function.

## 2. A finite angular sum about the other center

Let $V$ be any nonzero finite sum of cylindrical modes about
$y$, with arbitrary complex coefficients. Thus with
$\rho=|x-y|$ and $\varphi=\arg(x-y)$,

$$
     V=\sum_l (A_l J_{|l|}(\rho)+C_l Y_{|l|}(\rho))\exp(il\varphi).
$$

Let $f$ be its trace on $r=c$ and let $T$ be the outgoing exterior
Dirichlet-to-Neumann map on this circle, with derivative toward
increasing $r$. We claim $f$ is not zero identically and for
every complex scalar $\lambda$,

$$
  \overline f (g-\lambda B)-f\overline{(g-\lambda B)}
                 \ \text{cannot vanish on an open arc},\qquad
          B=\partial_r V|_{r=c}-Tf .                             \tag{4}
$$

First consider a nonzero regular sum about $y$, using $J$ only.
By the [plane wave expansion](https://dlmf.nist.gov/10.12)
it is an integral of $\exp(i d\cdot(x-y))$ against a nonzero
trigonometric polynomial in the direction angle. Moving the
center to zero multiplies that polynomial by $\exp(-i d\cdot y)$.
Its coefficients at orders $\pm n$ are bounded by $C^{n+1}/n!$
by the Bessel expansion, and infinitely many are nonzero because
the exponential has essential singularities in the complex angular
variable for $y\ne0$. Multiplication by $i^n J_n(c)$ for the trace
cannot annihilate all those coefficients. The resulting trace
and its star are holomorphic on the punctured plane with growth
at infinity at most $C\exp(C\sqrt{|z|})$, by the two factorial
denominators. This bound also holds for their contributions to
$B$ and $B^*$ since the factor $i^n J_n(c)$ for the trace is
replaced, by the Wronskian, by $-2i\,i^n/(\pi c H_n^{(1)}(c))$.
For general $V$ write each $Y$ as $(H^{(1)}-J)/i$. The outgoing
terms centered inside $r=c$ make zero contribution to $B$.
Thus $B,B^*$ always have the stated growth.

Identify $y$ with its complex coordinate and put

$$
                  S(z)=(cz-y)(c/z-\bar y).
$$

On the physical circle $S=\rho^2$. Its two zeros $y/c,c/\bar y$
are distinct, simple and nonzero. By
[the same power series](https://dlmf.nist.gov/10.8.E1), the only
multivalued part of $f$ in the punctured plane is

$$
       L(z)\log S(z),\qquad
       L=\frac1\pi\sum_l C_l J_{|l|}(\rho)\exp(il\varphi)
                                      \quad\text{on the circle}.
$$

Indeed each angular factor contributes a power of $cz-y$ or
$c/z-\bar y$ divided by $\rho^{|l|}$, canceling the square root
in the radial series. The other terms are single-valued away
from the two zeros. With the real logarithm on the physical
circle the corresponding term for $f^*$ is $L^*\log S$.

If some $C_l\ne0$, then $L$ is a nonzero regular trace by the
first paragraph. Continuing once around a simple zero of $S$
adds $2\pi i L$ to $f$, so $f$ cannot vanish identically.
If (4) failed, continue the identity along this loop and subtract
its original value. This gives (3) with $B$ there replaced by
$\lambda B$, contradicting $L\ne0$. If all $C_l=0$, take $L=f$
and apply (3) directly. This proves (4) in every case.

## 3. Passing from the matching fields to (4)

Suppose a matching sequence exists. Let $U_n$ be the total field
of $K_n\cup A_n$ and $h_n$ its $L^2$ norm in
$\operatorname{int}W_n\setminus K_n$. As in
[the thin layer proof](a-thin-layer-with-one-opening.md),
$U_n$ vanishes on both central boundaries, $h_n>0$, and a
subsequence of $U_n/h_n$ converges in the limiting gap to a
unit Dirichlet mode sum $V$ of the form in Section 2.
If the eigenspace is zero we already have a contradiction.
The same compactness and doubling argument continues convergence
throughout $|x-y|>a$, $|x|<c$. This is a connected region and the
formula for $V$ is single-valued there. In particular the inner
trace at $c$ is the nonzero $f$ of (4). The normalized fields
obey the power bound (5) of the thin layer proof on the inner
side of the layer, since an entire fixed collar there is clear
of the central obstacles.

On $r>c$ the unscaled fields have a subsequential limit $U^+$
with the original incident wave and an outgoing correction.
Using the local $H^1$ estimate through the layer for $U_n/(1+h_n)$
as in Section 2 of the thin layer proof, an unbounded subsequence
of $h_n$ would force $f=0$. Thus we can take $h_n\to h<\infty$.
The two unscaled limits have common trace $hf$, inner derivative
$h\partial_r V$ and exterior derivative $g+hTf$. These traces
are smooth. The divergence-free currents of the total fields
and their conjugates converge across the layer by strong local
$L^2$ and weak local $H^1$ convergence. Therefore if $h>0$,

$$
                      \overline f(g-hB)-f\overline{(g-hB)}=0,
$$

contrary to (4). Hence $h_n\to0$ and $U^+$ is the disk field.

In the passage case $\epsilon_n\log(1/h_n)\to0$ by the chain
estimate of Section 5 of the thin layer proof, since the exterior
limit is nonzero. In the disk case use the dense tips on the
given angular interval. For a full row, failure of density on
some interval along a subsequence gives a straight passage there.
For every phase $\beta$ use
$v_n=\Re(\exp(i\beta)U_n)$ from the outside with receiving scale
$h_n$ in [the sign comparison](reciprocal-transfer-on-a-sector.md).
The power and tip bounds follow from those for $U_n/h_n$ by
doubling and the fixed scaled cap estimate. We obtain

$$
            \Re(\exp(i\beta)g)>0
               \quad\Longrightarrow\quad \Re(\exp(i\beta)f)\ge0
$$

on the interval. Thus $\overline f g-f\overline g$ vanishes
there. This contradicts (4) at $\lambda=0$.

[Checks](check_eccentric_layers.py) evaluate the two growth rates
and the logarithmic jump. In the first numerical experiment,
machine complex powers of $i$ gave spurious growth in the strongly
canceling sum at $x=128$. With the exact four-cycle, computations at
120 and 180 decimal digits agree to within $10^{-50}$ in the two
reported quantities. The proof uses the asymptotic estimates.

**What worked.** Translation converts a finite angular sum to
infinitely many orders, but its regular part retains two factorial
denominators in its trace. The logarithm from the singular part
recovers just such a regular trace. The incident disk derivative
cannot have the required phase relation with either.

**Where this stops.** The offset must stay nonzero in the limit.
The two central walls still approach circles with a common center,
and the surrounding material obeys the thin layer hypotheses.

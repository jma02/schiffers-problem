# An arithmetic restriction at every angle between circular arcs

Suppose the boundaries of two planar sound-soft obstacles are locally circular at a transverse crossing on the frontier of their unbounded common exterior. The obstacles are bounded, their boundaries are $C^2$, and each exterior is connected. Write $R_1,R_2$ for the radii and $L$ for the distance between the two intersections of the **full circles**. Only the local arcs at one intersection are assumed to be on the obstacles.

**Theorem.** If the full complex patterns agree for even **one** incident plane wave at $k>0$, then the angle between chosen tangent rays is $p\pi/q$ in lowest terms, and
$$
        kL,\qquad kR_1,\qquad kR_2,\qquad R_1/R_2
                     \quad\text{are algebraic numbers}.
\tag{1}
$$
There exists $\delta_q>0$, depending only on the denominator of the angle, such that
$$
                               kL\ge\delta_q .
\tag{2}
$$
For fixed angle and fixed two distinct leading orders of local real solutions, there are only finitely many possible triples $(kL,kR_1,kR_2)$. The assertions apply also to a line and a circle for $q\ge3$, omitting quantities involving the infinite radius.

These conclusions hold at **arbitrarily large denominators**. Thus each wave in a prescribed pair distinguishes the obstacles if any one of the quantities in (1) is transcendental. For example a transcendental ratio of the local radii rules out a match at every frequency. The [finite calculation for small denominators](circular-arcs-at-a-crossing.md) gives unconditional exclusion for one wave through $q=6$ and for two waves through $q=10$. Here we give an analytic proof of (1)–(2) with no prime computations required.

## 1. Two orders and the first equation

Use the notation of [Section 1 of the circular-arc calculation](circular-arcs-at-a-crossing.md). Under agreement the real and imaginary parts are independent local analytic solutions vanishing on the two arcs. This uses [continuation through the crossing](../scratchpad2/transverse-crossing-descent.md) and independence at infinity. Their harmonic leading terms require the angle $\alpha=p\pi/q$. By cancellation of equal leading terms take two solutions with distinct leading orders $n,n'$ in $q\mathbb N$. For two genuine circles $q=2$ was excluded directly there, so take $q\ge3$.

Put the first intersection at zero, the tangent angles at $0,\alpha$, and the other intersection at $-1/c$. Then $L=1/|c|$, and $F(w)=w/(1-cw)$ sends the two lines to the arcs. Set
$$
       \omega=e^{-2i\alpha},\qquad x=c/\bar c,\qquad
                    s=-k^2/(4|c|^2)=-(kL)^2/4 .
$$
Let $L_m(n;x,s)$ be the polynomial of the [two trace recurrences (1)–(2)](circular-arcs-at-a-crossing.md#1-two-tests-with-unknown-frequency-and-geometry), including division by $s$. We regard $s,x$ as independent variables when taking polynomial identities. For $m=q$ we require
$$
     B_n(x,s)=\frac{L_q(n;x,s)}{nx}=0,\qquad B_{n'}(x,s)=0.
\tag{3}
$$
These are polynomials over $\mathbb Q(\omega)$. Indeed each integration indexed by $j,l\ge1$ brings $s x^j$ and raises the offset by $j+l$. Thus every term contains at least one $x$, and contributions from two or more integrations have $x$-degree between 1 and $q-3$ after the division in (3). In particular the leading coefficient at degree $q-2$ and the constant coefficient come from just one integration and are independent of $s$. That calculation gives
$$
       B_n(x,0)=\sum_{j=1}^{q-1}
        \frac{(2j-q)(\omega^{-j}-1)x^{j-1}}
                   {(n+j)(n+q-j)}.
\tag{4}
$$
The extreme coefficients are nonzero.

Define the monic polynomial
$$
 S(x)=\begin{cases}
 x^2-\omega,&q\text{ even},\\
 x+\omega^{(q+1)/2},&q\text{ odd}.
 \end{cases}
$$
Its roots satisfy $x^2=\omega$ and $x^q=-1$. At these geometries $L_q(n;x,s)$ vanishes identically for every $n\in q\mathbb N$ and all $s$. Here is a proof. Choose the second tangent ray at $\alpha'$ equal to $\alpha$ or $\alpha+\pi$ so that $x=e^{-i\alpha'}$. Then $e^{iq\alpha'}=-1$. Reflection $\theta\mapsto\alpha'-\theta$ preserves $|F'(re^{i\theta})|^2$ since $ce^{i\alpha'}=\bar c$. In the polar equation
$$
     \big((r\partial_r)^2+\partial_\theta^2\big)U
                         =-k^2 r^2 |F'|^2 U
$$
the leading angular sine $\sin n\theta$ has reflection sign $-\cos(n\alpha')$. At offsets $1,\ldots,q-1$ the angular equation has a unique solution with zero endpoint data, since $\sin((n+j)\alpha')\ne0$. The solutions therefore retain that sign. At offset $q$ the forcing has the same sign but the resonant sine $\sin((n+q)\theta)$ has the opposite sign. Their integral product on $[0,\alpha']$ vanishes. Integration by parts against this sine shows that the trace at the second endpoint vanishes for the particular solution with zero first trace, since the sine has nonzero derivative at the second endpoint. Thus the first compatibility condition holds. This argument works for all real negative $s$, hence identically. Consequently
$$
                         S(x)\ \mid\ B_n(x,s).
\tag{5}
$$

## 2. No other common roots at zero frequency parameter

We prove that for distinct $n,n'$ the polynomials in (4) have exactly $S$ as their monic gcd, and all their roots are simple. We will also need the limit as $n$ grows. Put $z=1/(n(n+q))$ and set
$$
   B(z,x)=\sum_{j=1}^{q-1}
       \frac{(2j-q)(\omega^{-j}-1)x^{j-1}}{1+j(q-j)z}.
\tag{6}
$$
This agrees with $n(n+q) B_n(x,0)$ for the indicated $z$. The same gcd assertion holds between $B(0,x)$ and any finite-order member. Moreover $B(0,x)/S(x)$ and $\partial_z B(0,x)/S(x)$ have no common root.

All assertions concern polynomial gcds or simple roots over a cyclotomic field. It suffices to prove them at $\omega=e^{-2\pi i/q}$ since replacing a primitive root by another is a field automorphism, and gcds over a field are unchanged on extending the field. Write $\theta=\pi/q$, $Z=e^{i\theta}x$. Up to a nonzero scalar the product $x B_n(x,0)$ is
$$
  \int_0^1 t^{n-1} D(t,Z)\,dt,\qquad
  D(t,Z)=\sum_{j=1}^{q-1}
                \sin(j\theta)(t^j-t^{q-j})Z^j .
\tag{7}
$$
In fact the scalar multiplying the integral to give that product is $-2i$. For $Z=e^{i\phi}$ use
$$
 \sum_{j=1}^{q-1} \sin(j\theta)y^j
      =\frac{\sin\theta\, y(1+y^q)}{1-2y\cos\theta+y^2}.
$$
The coefficients for $q-j$ and $j$ have opposite signs in $D$. Thus $e^{-iq\phi/2}D/(2i)$ is the imaginary part of $e^{-iq\phi/2}$ times the last displayed sum at $y=tZ$. Writing $u=-\log t$ and $b=\cos\theta$, direct multiplication gives
$$
\begin{aligned}
 \frac{e^{-iq\phi/2}D(t,Z)}{2i}
    &=W(t,\phi)
       \bigg[\sin\phi\cos\frac{q\phi}{2}
                     -f(u,\phi)\sin\frac{q\phi}{2}\bigg],\\
 W(t,\phi)&=\frac{\sin\theta\,(t^{-1}-t)(1+t^q)}
              {|t^{-1}e^{-i\phi}+te^{i\phi}-2b|^2},\\
 f(u,\phi)&=\frac{\cosh u\cos\phi-b}{\sinh u}
                                      \tanh(qu/2).
\end{aligned}
\tag{8}
$$
The weight is positive for $0<t<1$.

At $\phi=2\pi j/q$ strictly between zero and $\pi$, the signs in (8) alternate with $j$. There is at least one zero of the integral between consecutive such angles. Their conjugates in the $Z$ plane are zeros as well by reality of the coefficients in (7). Include $Z=1$ and, for even $q$, $Z=-1$, which correspond to $S$. These give $q-2$ distinct nonzero roots, the full degree after removing the factor $Z$. They are all simple and every root outside $S$ in the upper half-plane has $2\pi/q<\phi<\pi$. The same counting argument holds for $B(0,x)$, by taking the coefficient of $u$ at zero in $D(e^{-u},Z)$. Indeed integrating $u$ against $e^{-nu}\,du$ gives $1/n^2$, and $W(e^{-u},\phi)$ has positive linear coefficient at each test angle.

For $2\pi/q<\phi<\pi$ rewrite
$$
     f(u,\phi)= b\tanh(u/2)\tanh(qu/2)
             +(\cos\phi-b)\frac{\tanh(qu/2)}{\tanh u}.
\tag{9}
$$
This function is strictly increasing in $u>0$. The first product increases, and the ratio in the second term decreases since $a/\sinh(2au)$ decreases with $a>0$, as seen by logarithmic differentiation of the ratio. Its multiplier is negative. At a zero for finite $n$ the bracket in (8) must change sign, and it can do so only once. If the change occurs at $t_0$ and $n'>n$, subtract $t_0^{n'-n}$ times the zero integral from the integral at $n'$. The extra factor $t^{n'-n}-t_0^{n'-n}$ makes the integrand have one strict sign on the two sides. Thus the other integral cannot vanish. At a root for $z=0$ the bracket vanishes at $u=0$ and is strictly of one sign for $u>0$, which also excludes every finite $n$.

Finally, at such a limiting root outside $S$, (9) has strictly positive quadratic coefficient at $u=0$. The first product contributes $bq/4$ and the ratio has coefficient $(q/2)(4-q^2)/12<0$, multiplied by $\cos\phi-b<0$. Since $\sin(q\phi/2)\ne0$, (8) has a nonzero cubic leading term there. Integrating against $e^{-nu}$ now gives a nonzero leading term of order $n^{-4}$, by Taylor expansion at zero and exponential decay of the integral away from zero. Hence (6) has a **simple** zero as a function of $z$ at zero for this $x$, since $z\sim n^{-2}$. This gives the derivative assertion and finishes the proof of the gcd statements.

## 3. Algebraicity and separation from zero

First assume $S(x)\ne0$. Divide both polynomials in (3) by $S(x)$. Their degrees in $x$ are fixed independently of $s$ by (4), with nonzero leading coefficients. By Section 2 the polynomials are relatively prime at $s=0$. Thus their resultant in $x$ is a nonzero polynomial in $s$ over $\mathbb Q(\omega)$, and a common root forces $s$ algebraic. If a quotient is constant in $x$ it is a nonzero constant and there is no solution. Otherwise $x$ is then algebraic as well, and there are only finitely many possibilities for the given orders.

To prove a **uniform** gap from $s=0$, take the rational function
$$
                  H(z,x,s)=n(n+q) B_n(x,s)/S(x),
                 \qquad z=1/(n(n+q)).
$$
It is polynomial in $x,s$ with rational functions of $z$ as coefficients, regular on $z\ge0$. Indeed the [polynomial test, equations (9)–(10)](polynomial-test-at-any-crossing.md#2-why-the-degree-is-small) puts its denominator in the form $\prod_{1\le j<q/2}(1+j(q-j)z)$ after multiplication by $n(n+q)$. This holds coefficientwise, either by the same argument or by interpolation in $x,s$ since the degrees in these variables are bounded and (5) holds for infinitely many $n$. At $s=0$ it equals $B(z,x)/S(x)$.

Suppose $s$ tends to zero along matches. Pass to a subsequence with fixed numerator $p$, convergent $x$ on the unit circle, and both order parameters $z,z'$ converging in the compact set
$$
          \{0\}\cup\{1/(n(n+q)):n\in q\mathbb N\}.
$$
If the two limits differ, $H$ at $s=0$ gives a forbidden common root by Section 2. If they agree, their limit must be zero since the orders are distinct. Take the limit also in the divided difference
$$
                 \frac{H(z,x,s)-H(z',x,s)}{z-z'}=0 .
$$
The result is a common zero of $B(0,x)/S(x)$ and $\partial_z B(0,x)/S(x)$, again impossible. This includes a putative sequence whose geometric parameters converge to a root of $S$.

Now let $S(x)=0$. The first test is an identity for every starting order, so the second test $L_{2q}(n;x,s)=0$ is necessary. We show that it is a nonzero polynomial in $s$ whose value at zero, after division by $n$ and multiplication by $n(n+2q)$, stays away from zero over $n\in q\mathbb N$. At $s=0$ again only one integration occurs. The expression before multiplication by $n(n+2q)$ is
$$
      \frac{L_{2q}(n;x,0)}{n}
          =\sum_{j=1}^{2q-1}
         \frac{(2j-2q)(\omega^{-j}-1)x^j}
              {(n+j)(n+2q-j)} .
\tag{10}
$$
Here $x$ is primitive of order $2q$ and $\omega=x^2$. To prove nonvanishing of each algebraic number (10) and of its scaled limit, use the conjugate $x=e^{-i\pi/q}$. Then $(\omega^{-j}-1)x^j=2i\sin(j\pi/q)$. Every nonzero summand has negative imaginary part, including in the scaled limit where the denominator cancels asymptotically. Thus none of the original numbers or the scaled limit is zero.

It follows that $s$ belongs to a finite algebraic list for each $n$ in this case too. The rational dependence on $1/(n(n+2q))$ from the polynomial test applies to $L_{2q}(n;x,s)n(n+2q)/n$, since the first test is identically zero for this $x$. It gives continuity also at infinite order. Nonvanishing at $s=0$ on the same kind of compact parameter set gives the required uniform separation. There are only finitely many numerators for a fixed $q$, and finitely many roots of $S$. Since $kL=2\sqrt{-s}$ this proves (2).

Finally the signed curvatures on the two rays are $2\Im(c e^{i\gamma})$, $\gamma=0,\alpha$, by differentiating the chart $F$. Thus for each nonstraight arc
$$
              \frac{L}{R_j}=2|\Im((c/|c|)e^{i\gamma})|.
$$
The unit complex number $c/|c|$ squares to $x$ and the ray phases are roots of unity. This proves (1) and the finiteness statement.

**Checks and limits.** The [arithmetic checks](check_circular_arithmetic.py) compare the first integration with the recurrence and check coprimality for examples of finite and limiting orders. The argument for unbounded denominators and the gap uses (7)–(10), independently of those checks. The gap is existential and can depend on $q$. The proof does not exclude all algebraic parameters at larger denominators, and does not apply to a pair without a crossing of the specified arcs.

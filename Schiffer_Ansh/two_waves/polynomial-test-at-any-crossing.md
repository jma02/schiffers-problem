# A polynomial test at every planar crossing angle

Consider two planar sound-soft obstacles with connected exteriors and $C^2$ walls. Suppose their boundaries cross transversely at a point on the boundary of the **unbounded** common exterior. Write $\alpha=p\pi/q$ for the angle between chosen tangent rays, $0<p<q$, in lowest terms. An irrational multiple of $\pi$ already excludes agreement for one plane wave by the first nonzero harmonic term in the argument below.

Here is a frequency-independent test on the two walls, followed by a sharper test at a specified $k>0$. The walls must be real analytic near the crossing if any pattern agrees, by the [continuation through transverse crossings](../scratchpad2/transverse-crossing-descent.md). So suppose they are, and place the crossing at $0$ in the complex plane. Denote the two local Schwarz reflections in the arcs by $S_1,S_2$. Reflection in a curve parametrized by a holomorphic local coordinate $F$ on the real axis means $F\circ\text{conjugation}\circ F^{-1}$. It is independent of that parametrization by the reflection identity for real Taylor coefficients. Set $T=S_2\circ S_1$, a holomorphic germ.

**Theorem 1.** Suppose the first nonidentity term of the $q$-fold iterate is
$$
                T^q(z)=z+c z^{M+1}+O(z^{M+2}),\qquad c\ne0 .
\tag{1}
$$
Then $q\mid M$. At **every** $k>0$ the real dimension of the space of local real Helmholtz solutions vanishing on both curves is at most
$$
                 r_q(M)=\#\{j\in\mathbb Z:1\le j<M/2,\ q\nmid j\}.
\tag{2}
$$
In particular, if $r_q(M)<4$, **any two distinct prescribed incident directions distinguish the obstacles**, including an opposite pair. If $r_q(M)<2$ each single wave suffices. The total number of distinct directions giving equal patterns at one frequency is at most $r_q(M)$, and at most $\lfloor r_q(M)/2\rfloor$ of them can be selected without opposite pairs.

Equivalently, matching two waves requires the following Taylor identities. Each row gives the last value $L$ for which all terms through degree $L+1$ of $T^q(z)-z$ must vanish by this test.

| Denominator $q$ | $L$ | Necessary identity |
|---|---|---|
| 2 | 14 | $T^2(z)=z+O(z^{16})$ |
| 3 | 9 | $T^3(z)=z+O(z^{11})$ |
| 4 | 8 | $T^4(z)=z+O(z^{10})$ |
| 5 through 8 | $q$ | $T^q(z)=z+O(z^{q+2})$ |

There is no size, convexity, symmetry or component restriction. The test also gives a bound at larger denominators, although it need not be less than four. It has no force when $T^q$ is exactly the identity. The next test can still apply then.

**Theorem 2.** The construction below proceeds at steps $m=q,2q,\ldots$. At the first step where the test is not identically zero there is an explicit nonzero polynomial of degree at most $r_q(m)$ such that every possible positive vanishing order $n$ satisfies
$$
                        P_m(n(n+m))=0,\qquad q\mid n .
\tag{3}
$$
If the angular correction at that step is zero, the degree bound improves by one. Four distinct positive multiples of $q$ must pass (3) in a two-wave match. If the tests are identities at every step, there is a convergent analytic solution of each positive order divisible by $q$. This last assertion concerns local solutions, with no condition at infinity.

## 1. Normalizing the walls and forming the test

Choose coordinates with the tangent angles $0,\alpha$. Write the first curve as the image of the real axis under $F$, $F(0)=0$, $F'(0)=1$. Use precompositions with real Taylor coefficients to put the second curve in the $w=F^{-1}(z)$ coordinate in the form
$$
               \arg w=\alpha+\sum_{j\ge1,\ q\mid j} e_j |w|^j
\tag{4}
$$
on its chosen ray, to any required finite order. Indeed $w\mapsto w+\lambda w^{j+1}$ changes the angular coefficient of the inverse image at order $j$ by $-\lambda\sin(j\alpha)$ and leaves all lower coefficients unchanged. At multiples of $q$ we can instead fix the real part of the new chart coefficient. These are finite polynomial substitutions at each finite step.

If the first nonzero angular error is $e_M$, in this coordinate the second arc is parametrized to that order by $e^{i\alpha}(s+i e_M s^{M+1})$. Conjugating ordinary reflection by this parametrization and composing with the first reflection gives
$$
                w\longmapsto e^{2i\alpha} w
                       (1+2i e_M e^{iM\alpha}w^M)+O(w^{M+2}).
$$
Since $q\mid M$, iteration $q$ times multiplies the indicated correction by $q$. Its nonvanishing and its order persist under a change of analytic coordinate with nonzero derivative. This proves the relation with (1), including the case of arbitrary finite-order agreement with the straight rays.

Write $v=\bar w$ on the plane, $F'(w)=\sum_{j\ge1}a_j w^{j-1}$, $a_1=1$, and $\tau=-k^2/4$. The pulled-back equation is
$$
           U_{wv}=\tau F'(w)\overline{F'(\bar v)} U.
\tag{5}
$$
The leading term of any nonzero solution vanishing on the curves is harmonic, vanishes on both tangents and hence, after scaling, equals $w^n-v^n$ with $n>0$, $q\mid n$. The leading space at each order has dimension one. Elimination of leading coefficients in any finite independent family gives that many distinct orders.

Starting at this leading term, compute homogeneous terms at degrees $n+d$. Every available monomial $c w^A v^B$ contributes for each $j,l\ge1$ the mixed monomial
$$
     \frac{c\tau a_j\bar a_l}{(A+j)(B+l)}w^{A+j}v^{B+l}.
\tag{6}
$$
At each new degree add pure powers to kill both straight-ray traces if possible. More explicitly set $\omega=e^{-2i\alpha}$. From each mixed monomial $c w^A v^B$ at $A+B=n+d$ subtract
$$
 c\big((1-\beta)w^{n+d}+\beta v^{n+d}\big),\qquad
 \beta=\begin{cases}
 (\omega^B-1)/(\omega^d-1),&q\nmid d,\\
 1/2,&q\mid d.
 \end{cases}
\tag{7}
$$
This kills the real-axis trace and also the other one at $q\nmid d$. At $q\mid d$ the remaining second trace divided by $e^{i(n+d)\alpha}$ is the sum of $c(\omega^B-1)$ over the mixed monomials at that degree. Call this sum $E_d(n)$.

At a step $m$ suppose all earlier $e_d=0$ and $E_d$ vanish identically at positive multiples of $q$ for $0<d<m$, $q\mid d$. At each such earlier step the free multiple of $w^{n+d}-v^{n+d}$ left out of (7) changes the final test only by a multiple of $E_{m-d}(n+d)=0$. This follows by linearity, since the free term starts the same recursion at the shifted order. The only effect of the curvature of the second ray in the chart at step $m$ is the angular derivative of the leading term times $e_m$. Thus the actual compatibility condition is
$$
               \frac{E_m(n)}{n}+2i e^{-im\alpha} e_m=0 .
\tag{8}
$$

## 2. Why the degree is small

In (6)–(7) treat $n$ as a variable in coefficients, retaining $\omega^n=1$ in all phase factors. At each step one exponent is $n$ plus a nonnegative integer and the other is an integer independent of $n$. Each integration introduces precisely one denominator $n+j'$ with a positive shift $j'$ strictly less than the new offset $d$. These shifts strictly increase along a chain of integrations, including after a pure-power subtraction. Consequently $E_m(n)$ is a rational function with at most simple poles at $-1,\dots,-(m-1)$, and $E_m(n)=O(1/n)$ at infinity. At $n=0$ the two initial monomials cancel after evaluation and all operations give zero, since there is no zero denominator and the phase rule is valid at zero. Thus $E_m(n)/n$ is regular there.

**Reflection of the order.** We claim the rational identity
$$
                   \frac{E_m(n)}{n}=\frac{E_m(-m-n)}{-m-n}.
\tag{9}
$$
Take $n$ a positive multiple of $q$ and put $h=-m-n$. Compute the two truncated solutions by (6)–(7) through offset $m$, including the final pure-power subtraction, starting at orders $n,h$. Negative integer powers here are just Laurent monomials on a punctured sector. No denominator for $h$ is zero, and the earlier trace identities hold at $h$ by rational continuation. Both functions satisfy (5) through the indicated orders. All their traces on $\theta=0$ are zero and those on $\theta=\alpha$ are zero below the last offset.

In $w=\rho e^{i\theta}$ the equation is
$$
      ((\rho\partial_\rho)^2+\partial_\theta^2)U
                      =-k^2\rho^2 |F'(w)|^2 U .
$$
Multiply each equation by the other solution and subtract. Take the coefficient of $\rho^0$ and integrate from $0$ to $\alpha$. Only pairs of offsets summing to $m$ enter, since $n+h=-m$. The potential cancels. The radial contribution vanishes because opposite powers have equal squares. In the angular boundary term only a last trace times a leading derivative survives at $\alpha$. Those traces are $e^{i(n+m)\alpha}E_m(n)$ and $e^{i(h+m)\alpha}E_m(h)$, and the derivatives are $2in e^{in\alpha}$ and $2ih e^{ih\alpha}$. Thus $hE_m(n)=nE_m(h)$. This proves (9) on infinitely many values and hence identically.

**Removing the multiples of $q$.** Suppose $j$ is a positive multiple of $q$, $j<m$. Multiply the truncated series starting at $n$ by $n+j$ and evaluate at $n=-j$, combining like monomials. This operation takes the residues of its coefficients and substitutes the actual integer powers at that value. The resulting terms have nonnegative exponents. Indeed the first denominator producing the pole has shifted the exponent carrying $n$ up to zero, with the other exponent strictly positive. All later integrations increase the exponents, and pure-power subtractions then have positive total degree. In particular the series starts in strictly positive degree, at an offset larger than $j$.

It satisfies (5) through degree $m-j$ in the solution, since differentiation and the coefficient equations commute with taking this simple residue. The ray traces vanish below that degree, because $\omega^{-j}=1$ makes the evaluated phases the actual ones. Its last trace vanishes too. To see this, successively remove its lowest homogeneous term, which is harmonic and must be a multiple of $w^b-v^b$ with $q\mid b$ if $b<m-j$. Subtract the corresponding recursion from order $b$ through degree $m-j$. Every required test is earlier than $m$, so both traces of the subtracted series vanish through the last degree. The final homogeneous remainder is harmonic of degree $m-j$ and vanishes on the first ray. As $q\mid m-j$ it vanishes on the second as well. This proves that the residue of $E_m$ at $-j$ is zero.

By (9) a possible simple pole at the midpoint $-m/2$ also disappears. The other poles occur in pairs $-j,-(m-j)$, with
$$
          (n+j)(n+m-j)=X+j(m-j),\qquad X=n(n+m).
$$
Multiplying $E_m(n)/n$ by
$$
           D_m(X)=\prod_{\substack{1\le j<m/2\\q\nmid j}}
                                         (X+j(m-j))
\tag{10}
$$
therefore gives a polynomial invariant under $n\mapsto-m-n$. It is a polynomial in $X$ since in the shifted variable $n+m/2$ it is even. Its degree in $X$ is at most $r_q(m)-1$ by the decay at infinity, with a negative degree meaning the zero polynomial. Multiply (8) by (10) to get $P_m$. If this is identically zero, decay first forces $e_m=0$, then $E_m=0$ identically. This justifies the induction hypothesis used in Section 1. If (1) holds, a nonzero test occurs no later than $M$. Since (2) is nondecreasing in the step, the dimension bound follows from the distinct leading orders. This proves the finite tests in both theorems.

## 3. If every test vanishes

In this case (4) has no angular errors at any finite step. Hence $T^q$ has identity Taylor series and is the identity germ. To obtain one convergent chart straightening both curves, first straighten the first arc analytically. In that coordinate let $T$ again denote the product of the two reflections. Its derivative is $\lambda=e^{2i\alpha}$ and conjugation takes it to its inverse. Then
$$
                       H(z)=\frac1q\sum_{j=0}^{q-1}
                                      \lambda^{-j}T^j(z)
$$
has derivative one at zero, intertwines $T$ with multiplication by $\lambda$, and commutes with conjugation by reindexing $j\mapsto-j$. Thus it takes the two reflections to ordinary reflections in the tangent lines. Use the resulting analytic chart in (5).

For every $n>0$ divisible by $q$ and every finite truncation, the normalized calculations give a solution to that order in the original coordinates with leading term $w^n-v^n$ in tangent coordinates. Indeed one can use enough finite substitutions in (4) and invert the chart. Transferring those jets to the convergent chart gives solutions to every finite order there as well. The tests computed in the convergent chart must therefore vanish identically by induction in (8), since at each step all positive multiples $n$ of $q$ pass.

The recursion now converges. For fixed $n$ let $b_d$ be the sum of the absolute coefficients at degree $n+d$ in the recursion with (7). The factors in (7) are bounded by a constant depending on $q$, since $\omega$ takes finitely many powers. For positive leading order the denominators in (6) are at least one, so
$$
     b_d\le C_q|\tau|\sum_{j,l\ge1,\ j+l\le d}
                             |a_j a_l|\, b_{d-j-l}\qquad(d\ge1).
$$
Choose $t>0$ so small that $C_q|\tau|(\sum_{j\ge1}|a_j|t^j)^2<1$. Summing the inequality through any finite degree bounds the partial sums of $\sum b_d t^d$ uniformly. This gives a convergent solution. Taking its imaginary part on the real plane gives a real solution of order $n$. This proves the last part of Theorem 2.

## 4. Applying the local calculation to the prescribed waves

For an exposed crossing, the [crossing continuation argument](../scratchpad2/transverse-crossing-descent.md) and [the real independence proof](orthogonal-crossing.md#5-application-to-two-physical-waves) give four independent real solution germs under agreement of both patterns. In particular the common germ for each wave agrees with the physical field on the exterior side. To recall the independence argument, a real relation continues to the physical exterior. Its incident trigonometric polynomial has real part tending to zero and hence identically zero by averaging. The remaining scattered combination is purely imaginary and outgoing, and thus zero by the radiation condition. For opposite directions the remaining incident sum would have to vanish on the whole obstacle boundary. It depends on one coordinate only, so following lines perpendicular to the incident axis forces vanishing on the open solid, impossible. In the absence of opposite pairs the trigonometric identity alone gives twice as many independent real solutions as directions. For any finite list, complex independence follows by comparing the incident terms at infinity, and complexification of the real solution space has the same complex dimension. These facts give the direction counts in Theorem 1.

**Example.** Start with any analytic chart $F$ tangent to the identity and take as the two curves $F(s)$ and $F(e^{i\alpha}s\exp(i\delta s^q))$ for real $s$ near zero, $\delta\ne0$. These arcs have the first error at $M=q$, regardless of the lower jets of $F$. Thus for $q\le8$ every pair of physical obstacles exhibiting this exposed crossing is distinguished by two prescribed waves. The lower jets can include nonzero curvatures on both walls. Even if $\delta=0$, the first step still requires $E_q$ to be identically zero for $q\le10$ since its degree after clearing the denominator and dividing by $n$ is at most three then.

**Checks and scope.** The [exact finite-field checks](check_crossing_polynomial.py) perform the recurrence for 57 choices of angle, step and coefficients. They compare 433 pairs of orders in (9) and check the degree after multiplication by (10) by interpolation with additional test values. The proof uses the coefficient identities above. The reciprocal pairing and removal of the multiples of $q$ account for the smaller denominators seen previously at [60 degrees](one-wall-sixty-degree-crossing.md). A root of the first failed test is only necessary. The tests leave possible crossings with sufficiently high order of contact in (1) and say nothing about a strictly nested pair of walls.

# Differential identities for the pressure between matching walls

Let \(U=e^{ikd\cdot x}+w\) be the total field on the connected exterior of any nonempty bounded sound-soft obstacle, in dimension \(n\ge2\). Here \(k>0\), \(d\) is a real unit vector and \(w\) is outgoing. On **any open ball** in that exterior, suppose there is a finite identity
\[
                 \sum_{a,b\ge0} P_{ab}(\partial)\big(U^a\bar U^b\big)=0,      \tag{1}
\]
where each \(P_{ab}\) is a polynomial in Cartesian derivatives with constant complex coefficients. Every \(P_{ab}\) with \(a+b\ge2\) is zero. The degree-one terms each vanish by the Helmholtz equation, and the constant term satisfies \(P_{00}(0)=0\). Thus every finite collection of distinct derivatives of products of degree two or higher is linearly independent, even modulo derivatives of the two original fields and constants. Replacing \(U,\bar U\) by its two real clocks, or by any nonsingular real linear recombination of those clocks, gives the same result by an invertible change of homogeneous polynomial basis in each degree.

The earlier derivative test concerns derivatives of the two clocks themselves. There are smooth nested pairs with two shell modes satisfying that earlier test at every order. The result here adds every derivative of every nonlinear pressure product. Its assumptions are the actual incident plane and nonzero outgoing radiation; the proof does not require a hypothesized rival wall. [Linear derivative test](15-chamber-derivatives.md) · [Two wall-compatible modes with full linear derivative rank](17-confocal-doublet.md)

## The distinct far-ray oscillations

Continue (1) to the far exterior. Write \(p=(n-1)/2\) and \(F(\xi)\) for the outgoing amplitude, nonzero on an open set. Otherwise Rellich uniqueness would leave a unit plane vanishing on a soft wall. For each finite differentiation order the outgoing layer expansion gives, to arbitrarily many orders in \(1/r\),
\[
       w(r\xi)=e^{ikr}r^{-p}\big(F(\xi)+r^{-1}F_1(\xi)+\cdots\big).
\]
The coefficients are smooth in \(\xi\), and the expansion is differentiable as a symbol after removing the outgoing exponential. This follows also by expanding the free outgoing kernel on a fixed enclosing surface, with the source and its derivatives in a bounded set. In expanding \(U^a\bar U^b\), take \(j\) outgoing factors and \(h\) conjugate outgoing factors, using the incident plane for all remaining factors. The phase on \(r\xi\), divided by \(kr\), is
\[
           q+t\,d\cdot\xi,\qquad q=j-h,\quad t=a-b-q .             \tag{2}
\]
Differentiation changes only the amplitude associated to this pair \((q,t)\). On generic rays the finitely many different phase pairs give different real frequencies. An identity forces each phase's asymptotic coefficients to vanish separately: divide by the largest surviving power of \(r\) and average against each frequency on \([T,2T]\) as \(T\to\infty\). Subtract that order and repeat. The powers in all these finitely many expansions form a discrete set with only finitely many above each prescribed order.

Fix a signed degree \(s=a-b\). Among its terms with nonzero operator choose the largest \(a\) (equivalently the largest \(b\)). If \(a\ge2\), the phase \((q,t)=(a,-b)\) comes only from that term and only from \(w^a e^{-ibkd\cdot x}\). Indeed it requires \(j=a,h=0\), and (2) recovers the signed degree from \(q+t\). On removing the plane factor, the differential operator has a translated nonzero symbol \(P_{ab}(\partial-ibkd)\). Factor from it the largest power \((\Delta+a^2k^2)^\ell\). The remaining symbol is nonzero on an open dense part of \(i ak S^{n-1}\): a polynomial vanishing on that sphere is divisible by its quadratic equation, by polynomial division in one variable and evaluation on the two real hemispheres. Multiplying first by the factored operators, each application of \(\Delta+a^2k^2\) to the outgoing term with leading coefficient \(G(\xi)e^{iak r}r^{-ap-j}\) gives new leading coefficient
\[
       iak(n-1-2ap-2j)G(\xi)e^{iak r}r^{-ap-j-1}.
\]
The multiplier is nonzero for every \(j\ge0\) since \(a\ge2\). With initial coefficient \(F^a\), the remaining symbol is therefore nonzero at leading order on an open set of rays. This contradicts (2). If \(b\ge2\), use \(q=-b,t=a\) and the conjugate outgoing expansion in the same way. Hence only \((0,0),(1,0),(0,1),(1,1)\) can remain.

## The zero radial phase of \(U\bar U\)

The phase \((0,0)\) now gives the constant \(P_{00}(0)+P_{11}(0)\) and \(P_{11}(\partial)|w|^2\). The latter decays, so this sum of constants vanishes first. Suppose \(P_{11}\ne0\), and denote its lowest nonzero homogeneous part by \(P_m\), of degree \(m\). On every open angular patch the leading coefficient at order \(r^{1-n-m}\) is obtained by applying \(P_m(\partial)\) to the homogeneous function
\[
             g(x)=|x|^{1-n}|F(x/|x|)|^2.
\]
Indeed \(|w|^2\) has an ordinary expansion in inverse powers with *no* outgoing exponential. All higher-degree operator terms and all subleading amplitude terms have smaller order. Thus \(P_m(\partial)g=0\) away from the origin, by (2) on generic directions and continuity on the sphere.

Here positivity rules out every such differential equation. The case \(m=0\) is immediate. For \(m\ge1\), integrate on the plane \(x=t e+y\), \(t>0\), \(y\perp e\). All derivatives of degree \(m\) are integrable there. Terms with a tangential derivative integrate to zero by integration by parts on expanding disks, since a derivative of order \(m-1\) is \(O(|y|^{2-n-m})\). To integrate the normal derivative use homogeneity: \(t\partial_t g=-\operatorname{div}_y(yg)\). Integrating this on the transverse disk of radius \(L\), then letting \(L\) increase, gives
\[
 t\int_{e^\perp}\partial_t g(te+y)\,dy
      =-\int_{S^{n-1}\cap e^\perp}|F(\nu)|^2\,d\nu=-c(e).
\]
The formula in dimension two sums the two endpoints. Differentiating \(m-1\) times at \(t>0\) under the integral now gives
\[
 \int_{e^\perp}P_m(\partial)g(te+y)\,dy
       =P_m(e)(-1)^m (m-1)!\,c(e)t^{-m}.
\]
There is a nonempty open set of \(e\) with \(c(e)>0\): choose a transverse sphere meeting an angular patch where \(F\ne0\). Since the homogeneous symbol \(P_m\) is nonzero, we can choose such an \(e\) with \(P_m(e)\ne0\). The integral cannot vanish. This contradiction proves \(P_{11}=0\).

Finally the terms with radial frequencies \(\pm k\) force \(P_{10}(ik\xi)F(\xi)=0\) and \(P_{01}(-ik\xi)\overline{F(\xi)}=0\). Each symbol is divisible by that of \(\Delta+k^2\) by the same sphere-division argument. This proves (1).

## An all-size test for the last pair

On a bounded discrepancy of a matching pair, the real and imaginary parts of the owning total are two Dirichlet modes at \(k^2\). The argument applies to crossing and nested walls in every dimension because it needs only an open ball where those modes are restrictions of a single physical total. At a double eigenvalue, choose *any* real basis \(u,v\) of the eigenspace, an interior ball, a derivative order \(J\ge0\), and a degree \(m\ge2\). The \(L^2\) Gram matrix of
\[
 \left\{\partial^\alpha(u^j v^{m-j}):0\le j\le m,\ |\alpha|\le J\right\}
\]
must have full rank \((m+1)\binom{n+J}{n}\). One exact dependence at any finite order excludes the proposed pair. With higher multiplicity the criterion must allow the actual two-dimensional pressure subspace. In particular, annihilating the intensity by a single constant-coefficient linear PDE on a ball already rules out its realization by a single plane scattering from a nonempty obstacle.

## Two smooth walls that pass the entire test

There is a concrete limit to this route. At each prescribed \(k>0\), the strictly nested confocal ellipses constructed in the earlier linear test have a Dirichlet doublet with **all** the product and derivative ranks above, simultaneously on every shell ball. Nevertheless every single plane distinguishes them. The result concerns exact identities and arbitrarily high derivative and product orders, as opposed to matching a finite table of ranks. [Existence of the two ellipses and the separated modes](17-confocal-doublet.md)

Write \(u,v\) for the real modes continued across the outer ellipse to infinity. Their outgoing coefficients are \(A(\xi),B(\xi)\), nonzero constant multiples of two angular Mathieu functions \(Y_\alpha,Y_\beta\) of distinct eigenvalues. In \(z=e^{i\arg\xi}\), these functions are holomorphic on \(\mathbb C^*\) by the entire periodic angular equation. The earlier proof establishes that \(B/A\) is not rational in \(z\). In fact it is transcendental over \(\mathbb C(z)\): a single-valued meromorphic algebraic function on \(\mathbb C^*\) has poles only at finitely many finite nonzero zeros of the leading polynomial coefficient, and the polynomial root bound gives at worst poles at both ends. It would be rational on the Riemann sphere.

Both modes have differentiable expansions into incoming and outgoing radial phases to every finite order. One way to check this is to use the separated radial variable from the construction. After rescaling, its equation is \(Z''+(1+c_2/\rho^2+c_4/\rho^4)Z=0\). Substituting \(e^{\pm i\rho}\sum_{j=0}^L b_j\rho^{-j}\) cancels the residual successively through order \(L+1\), since each new coefficient has multiplier \(\mp2ij\). The Volterra kernel \(\sin(t-\rho)\) is bounded and the correcting potential is integrable on a tail. A residual \(O(\rho^{-L-2})\) gives errors \(O(\rho^{-L-1})\) for the solution and its first derivative, by iteration of the integral equation. The ODE controls further fixed derivatives, taking \(L\) as large as needed. The elliptic coordinate change has smooth inverse-power expansions \(\rho=kr+O(r^{-1})\) and \(\eta=\arg\xi+O(r^{-2})\) at infinity, by the elliptic coordinate formula. Thus the Cartesian expansions have the asserted symbol coefficients. [Modified Mathieu equation](https://dlmf.nist.gov/28.20.i) · [Elliptic coordinates](https://dlmf.nist.gov/28.32.i)

Suppose a joint relation of the form (1) in \(u,v\) holds, and let \(M\ge2\) be its highest total degree. Only terms of that degree can supply the pure outgoing radial phase \(e^{iMk r}\). In the term \(P_j(\partial)(u^j v^{M-j})\), its initial coefficient is \(A^jB^{M-j}\) at order \(r^{-M/2}\). Let \(\ell\) be the least multiplicity of the factor \(\Delta+M^2k^2\) among the nonzero degree-\(M\) operators. Apply those factors first on each monomial. At order \(r^{-M/2-\ell}\) the pure outgoing coefficient, divided by a common nonzero transport factor and by \(A^M\) on a regular arc, is
\[
        \sum_{j:\,\ell_j=\ell} Q_j(iMk\xi)\,(B/A)^{M-j},
        \qquad P_j=(\Delta+M^2k^2)^{\ell_j}Q_j .
\]
Each indicated symbol restricts to a nonzero Laurent polynomial on this circle, by maximal factor division. The displayed sum cannot vanish since \(B/A\) is transcendental. Averaging the distinct radial phases order by order gives a contradiction. The degree-one and constant identities are exactly those already verified for this doublet. Finally both modes decay like \(r^{-1/2}\) in the far exterior, while any total for a single incident plane has modulus tending to one. Connected exterior continuation rules out any such match. Thus smooth nesting, a Dirichlet doublet and all the stated local ranks are mutually compatible. These hypotheses alone cannot yield a contradiction. The incoming behavior of the continued shell modes distinguishes this example.

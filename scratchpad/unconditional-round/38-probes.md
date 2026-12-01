# How closely can point sources reproduce a returning plane wave?

Fix distinct bounded \(C^2\) sound-soft solids \(D_1,D_2\) with connected exteriors, one \(k>0\), and a prescribed traveling incidence \(d\). Let \(G\) be their unbounded common exterior. Choose a nonempty bounded component \(C\) of \(E_i\setminus\overline G\) in one native exterior, and let \(h\) be its Dirichlet multiplicity at \(k^2\). Write \(T\mu\) for the difference of the two outgoing Green far patterns produced by the same exterior source \(\mu\), and \(B\mu=\widehat\mu(k\,\cdot)\) for its normalized free far pattern. In particular \(T_y=T\delta_y\). All Green comparisons below are calculated for the proposed pair.

If the original plane matches, a monopole receding on its ray must distinguish the pair at a finite order controlled by \(h\). At a chamber doublet or triplet it does so at the **first curvature correction**, even when its direction is retuned. In a fixed compact source region, there is also a uniform distinction for any fixed number of coherent poles of bounded order, however closely they approach one another. The latter uniformity disappears when arbitrarily many poles or arbitrarily high orders are allowed.

## A pole tending to the matched plane

Put \(p=(n-1)/2\) and place a point source at \(y=-Re\). Divide its free incident field by the scalar outgoing fundamental solution \(\Phi_k^+(R)\). On any fixed ball containing both solids the incident expansion on the ray \(e=d\) is

\[
 \frac{\Phi_k^+(|Rd+x|)}{\Phi_k^+(R)}
 =e^{ikd\cdot x}\left(\sum_{j=0}^N R^{-j}P_j(x)+O_N(R^{-N-1})\right).
\]

It holds with any fixed number of spatial derivatives. Here \(P_0=1\) and \(P_j\) has degree \(2j\) with highest homogeneous term

\[
             \frac{(ik/2)^j}{j!}(|x|^2-(d\cdot x)^2)^j .
\]

Indeed in \(|Rd+x|-R-d\cdot x\) the coefficient at order \(R^{-m}\) is homogeneous of degree \(m+1\) for \(m\ge1\). The transverse quadratic is its first term times two. In the exponential only \(j\) copies of that term attain degree \(2j\) at order \(R^{-j}\). The radial power and the Hankel amplitude series have smaller degree per inverse power. Division by the exact scalar at \(x=0\) removes its constant amplitude correction. This is a finite-order expansion in every dimension. Each complete coefficient \(I_j=e^{ikd\cdot x}P_j\) solves the Helmholtz equation, by comparing orders in the differentiated expansion. The first correction is

\[
                P_1=-p\,d\cdot x+\tfrac{ik}{2}(|x|^2-(d\cdot x)^2).
\]

Applying the two bounded Dirichlet scattering maps to these incident traces expands \(T_{-Rd}/\Phi_k^+(R)\) in the receiver uniform norm, to the same order. The direct incident terms cancel in \(T\). In particular \(I_1=(2ik)^{-1}\Delta_{S,d}e^{ikd\cdot x}\), as one checks by spherical differentiation. The first curvature coefficient is therefore the incident-angle spherical Laplacian of the relative column, with this same factor. It need not be visible at the single receiver \(-d\): in fact \(T_y(-d)=0\) for all \(y\in G\) at a plane match by mixed reciprocity. [Outgoing Hankel expansions](https://dlmf.nist.gov/10.17) · [Native Dirichlet solution maps and chamber restrictions](../complex-incidence-collision-ideal.md) · [Point-source reciprocity](05-reciprocity.md)

If its first \(j\) coefficients vanish, the totals for \(I_0,\ldots,I_{j-1}\) and their conjugates give \(2j\) independent eigenfunctions on \(C\). Rellich and continuation identify the native totals on \(G\), and their continuous zero traces put their restrictions in \(H^1_0(C)\) by level truncation. A dependence on \(C\) continues in the connected individual exterior and forces a linear combination of the incident exponential polynomials to decay at infinity. On a generic real ray the largest polynomial degree survives and the two opposite plane frequencies are distinct. Dividing by the largest power and taking its long-interval squared mean forces its coefficients to vanish. Induction and the strict degree increase prove independence. The same argument works for coefficients which have vanished only on an open receiver aperture, by analyticity.

Consequently, at a plane match there is some \(1\le\ell\le\lfloor h/2\rfloor\) such that, on any nonempty open receiver aperture \(A\),

\[
                  \|T_{-Rd}\|_{L^2(A)}
                       \sim c_A R^{-p-\ell},\qquad c_A>0.                \tag{1}
\]

A single receiver in \(A\) where the first nonzero coefficient is nonzero has the same exponent. In particular \(h=2,3\) forces \(\ell=1\).

There is no first-order cancellation by combining curvature with retuning at these two multiplicities. In local tangential incidence coordinates \(\xi\), the expansion at \((e,1/R)=(d,0)\) after the same normalization has linear incident correction

\[
          e^{ikd\cdot x}\big(ik\,\xi\cdot x+ sP_1(x)\big),\qquad s=1/R.
\]

Every nonzero real pair \((\xi,s)\) gives a positive-degree polynomial, quadratic for \(s\ne0\) and otherwise linear. If this correction returned, its total and conjugate would contribute two independent modes beyond the original two by the same independence argument. Hence its relative far-pattern map is injective as a real linear map. On this finite-dimensional image, finitely many evaluations \(P\subset A\) give an equivalent norm by receiver analyticity. Uniformity of the incident expansion in \(e\) and smooth angular dependence give a remainder \(O((|\xi|+s)^2)\). For a suitable \(c>0\), all large \(R\) and all \(e\) near \(d\) therefore satisfy

\[
         \max_{\omega\in P}|T_{-Re}(\omega)|
             \ \ge\ cR^{-p}\bigl(|e-d|+R^{-1}\bigr).                    \tag{2}
\]

The zero-order coefficient can still vanish exactly, so (1) and (2) impose a separation rate on the curved probe without deciding the plane match.

## Uniform comparison for coherent poles, including collisions

Fix an integer \(N\), a maximum multipole order \(m\), a compact set \(X\Subset G\) of permitted locations, and an open receiver aperture \(A\). Allow any source which is a complex combination of point multipoles of orders at most \(m\) at at most \(N\) locations in \(X\). Strengths are unrestricted. Assume the original plane returns, and put \(r=\lfloor(h-2)/2\rfloor\). There exist finitely many receivers \(P\subset A\) and a constant \(c>0\) such that for **any \(r+1\) such sources** satisfying \(\langle B\mu_i,B\mu_j\rangle_{L^2(S^{n-1})}=\delta_{ij}\),

\[
                 \max_{j,\,\omega\in P}|T\mu_j(\omega)|\ge c.           \tag{3}
\]

The lists of pole positions can differ between the sources. At a doublet or triplet this reduces to a lower bound by \(c\|B\mu\|_2\) for every one of these coherent configurations. No minimum pole separation or bound on cancellation of the strengths enters. For a common list of locations, (3) prevents \(r+1\) generalized singular values of relative response from all tending to zero when input is normed by free radiation, after quotienting free silence.

For the rank argument, at a finite set \(Y\subset G\) any returning point multipoles with \(q\) independent free far patterns give \(2+2q\le h\). Their outgoing totals, their conjugates, the plane total and its conjugate restrict to chamber modes. A linear dependence continues on \(E_i\setminus Y\), connected since \(n\ge2\). The plane frequencies first separate at infinity. The remaining outgoing and incoming combinations must each vanish outside a large ball by the radial Hankel expansion. The outgoing combination then vanishes on \(E_i\setminus Y\), and extending it through the solid gives a free solution supported at \(Y\) for that combined source. Its free far pattern vanishes, contradicting independence unless its coefficients vanish. Conjugate the incoming combination for the other coefficients. This argument uses only the true-side discrepancy and also applies to crossing obstacles. [Dimension bound for returning Green sources](../common-green-responses-at-a-nested-one-wave-pair.md)

To obtain uniformity in (3), represent every source by coefficients at \(N\) labeled positions, with zero coefficients allowed, using the full finite list of derivatives through order \(m\). Multiply all coefficients in the tuple by the common scalar \(\tau=(1+\sum|\mathrm{coefficient}|^2)^{-1/2}\). Denote the bounded rescaled sources by \(\nu_j\). Parameter points consisting of positions, rescaled coefficients and \(\tau\) have compact closure. The equations

\[
                 \langle B\nu_i,B\nu_j\rangle=\tau^2\delta_{ij}
\]

are real analytic in those variables. The plane exponential and its pole derivatives give this directly under the spherical integral. For every \(\omega\in A\) the real and imaginary parts of \(T\nu_j(\omega)\) are also real analytic locally, through position collisions, since each native scattered response is obtained from the smooth incident boundary data of its point source. Use neighborhoods of the compact position set that stay in \(G\).

At a parameter point in the compact closure, Noetherianity of the local real-analytic ring gives a finite subset of receiver evaluations generating the ideal of all these relative evaluation germs (use all source indices and both real coordinates). This subset gives (3) in some neighborhood of the point for a local positive \(c\). Otherwise the Gram equations with \(\tau>0,\ \epsilon>0\) and the finite inequalities \(|T\nu_j(\omega)|^2\le\epsilon^2\tau^2\) admit an analytic curve approaching this point with \(\epsilon\to0\), by real analytic curve selection. Although \(X\) need not be definable, one can apply curve selection in an open neighborhood of the positions inside \(G\), dropping membership in \(X\). Failure along \(X\) suffices to put the limit in the closure of that semianalytic set. [Real analytic curve selection](https://www.numdam.org/item/10.1007/BF02699126/)

Let \(l\) be the order of \(\tau\) along that analytic curve, including \(l=0\) when it has positive limit. Every selected evaluation vanishes to order greater than \(l\). Germ ideal generation gives that order for every receiver in \(A\). Along the curve take the **constant Laurent coefficient** of \(\nu_j/\tau\) when applied to analytic pole kernels. It is a finite point-multipole distribution \(\lambda_j\) on the limiting set of locations: only the first \(l\) Taylor derivatives of coefficients and moving pole evaluations are needed. A convergent series in the space of distributions is unnecessary. The free kernels have a norm-convergent Laurent expansion in angular \(L^2\). Its negative coefficients vanish by the bounded Gram normalization, so \(B\lambda_j\) are orthonormal. The relative evaluation at every receiver in \(A\) has zero constant coefficient, hence \(T\lambda_j=0\) there. There would be \(r+1\) independent returning multipoles, contrary to the dimension bound. A finite parameter subcover gives one \(P,c\) for the original compact class.

## Why the complexity of the sources must be fixed

For **every** pair of obstacles and every open ball of sources compactly contained in \(G\), finite monopole sums from that ball can approximate any prescribed free far pattern in \(L^2\) while making their incident trace norms on both actual walls tend to zero. The same holds using multipoles of increasing order at any single fixed point of the ball.

For the first assertion take the span of the triples consisting of the free far pattern and the two incident Dirichlet traces, in \(L^2(S^{n-1})\times H^{1/2}(\partial D_1)\times H^{1/2}(\partial D_2)\). A continuous linear functional annihilating all these triples gives a Herglotz wave plus two outgoing single layers, with \(H^{-1/2}\) densities on the two walls, equal to zero throughout the source ball. This follows by bilinear dual pairing with a monopole at \(y\); reversing the directions if necessary gives a Herglotz wave in \(y\). Continue the equality through \(G\) to infinity. The Herglotz wave is entire and outgoing, so vanishes, and Fourier uniqueness sets its angular density to zero. Every annihilator therefore also vanishes on each triple \((f,0,0)\). Hahn–Banach gives the stated approximation. For one fixed point, annihilation of all derivative sources gives zero Taylor series of the same analytic function at that point, reducing to the open-ball argument.

The native scattered solution maps are bounded on the trace spaces, so these examples have \(T\mu\to0\) even in the receiver uniform norm. For several orthonormal target patterns, approximate them simultaneously and orthonormalize the nearby free patterns by the same bounded finite coefficient changes on the sources. Thus unrestricted coherent strengths at bounded complexity do preserve (3), while letting either the number or order of poles increase can suppress their relative response for an entirely distinguishable pair. This Runge limitation removes the inference from arbitrary approximate source cancellations to an actual returning plane. An isolated returning plane remains consistent with all the estimates.

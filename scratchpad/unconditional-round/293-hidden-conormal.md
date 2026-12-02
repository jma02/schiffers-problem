# The minimum conormal required on an unobserved chamber wall

A proposed discrepancy chamber can be tested at any size by asking how much conormal on its unobserved boundary would be needed to cancel the measured conormal on its exposed patches. Each finite set of Helmholtz tests gives a sharp lower bound, simultaneously for all real quadratures of the incident plane. The limit gives an exact chamber test. There is a price for using only finitely many radiation moments. Already at the first disk doublet, *every* finite angular truncation has a smooth hidden completion for genuine plane-wave data incompatible with that doublet. The least required norm in **both** independent directions grows at an explicit exponential rate.

## A two-by-two test at arbitrary frequency

Let a bounded connected Lipschitz chamber \(C\) have exposed, relatively open wall \(\Gamma\ne\varnothing\); put \(\Sigma=\partial C\setminus\Gamma\), up to surface-null sets. The observation is the outward chamber conormal \((q_1,q_2)=(\Re q,\Im q)\) of the measured exterior germ on \(\Gamma\), where that germ has zero trace. For a sound-soft discrepancy these are the measured Cauchy data of the two required Dirichlet modes at \(k^2\). Work with square-integrable conormals. A physical field restricted from its smooth native exterior has bounded gradient on the closure of the bounded chamber. [Exact conormal gluing at every exposed patch](../one-wave-conormal-test-on-every-exposed-patch.md)

Choose any finite list of real Helmholtz tests \(v_j\) smooth near \(\bar C\). Define
\[
 G_{ij}=\int_\Sigma v_i v_j\,dS,\qquad
 B_{j\alpha}=-\int_\Gamma v_j q_\alpha\,dS.
\]
If \(\operatorname{ran}B\not\subset\operatorname{ran}G\), the tests exclude a match. Otherwise set \(M=B^tG^\dagger B\). If \(h_\alpha\) are the two unknown outward conormals on \(\Sigma\), then
\[
    \left(\int_\Sigma h_\alpha h_\beta\,dS\right)_{\alpha,\beta=1}^2
                     \succeq M.                                             \tag{1}
\]
This follows from Green's identity against \(v_j\). The least-norm solution for each column is \(h_\alpha^0=\sum_j(G^\dagger B)_{j\alpha}v_j|_\Sigma\). Every other solution adds functions orthogonal to all those traces. Their Gram matrix is positive semidefinite, and the same \((h_1^0,h_2^0)\) attains equality for all real linear combinations. This proves finite sharpness for the unknown boundary densities. An independently established upper Gram bound \(D\) excludes the proposed chamber as soon as \(D-M\) has a negative direction. No Dirichlet eigenvalue count enters (1).

For a candidate with real-analytic boundary components, suppose each component contains an open part of \(\Sigma\). Then *any finite list* of probes analytic near the boundary is feasible for every choice of the two observed conormals. Indeed a combination of the probe traces that vanishes on those hidden open parts vanishes on each whole component by analytic continuation along the boundary. Its pairing with either observed column is consequently zero. The same annihilator argument on smooth hidden test densities supported in those open parts gives a smooth completion of the finite readings. This applies to point receivers and any finite angular derivatives of the radiated far field by analyticity of their plane-wave kernels. The finite lower bound (1) still measures the price of these cancellations.

For the complete test, exhaust a countable set of the following real and imaginary probes by nested finite lists.

* Use plane waves in a dense set of directions.
* In each bounded component of \(\mathbb R^n\setminus\bar C\), use outgoing fundamental solutions with poles dense in a ball compactly contained in that component.

The matrices \(M_N\) increase in the positive-semidefinite order whenever the readings are feasible. Exact completion by a pair of Dirichlet eigenfunctions with the observed Cauchy data is equivalent to feasibility at every stage and \(\sup_N\operatorname{tr} M_N<\infty\). In that case \(M_N\) converges to the Gram matrix of the unique hidden completion. The pole tests matter for chambers with holes. Far-field cancellation alone controls only the unbounded complementary component.

Indeed, bounded minimum-norm completions have weakly convergent subsequences in \(L^2(\Sigma)^2\) and the limits satisfy every probe. Take the outgoing single-layer potential on \(\partial C\) of each completed real density. Its far field vanishes by the plane-wave tests, hence the potential vanishes in the unbounded exterior by Rellich's theorem. Reciprocity of the free fundamental solution and the pole tests give zero on the selected ball of each hole and thus throughout it. The layer has a common trace, so its interior restriction belongs to \(H^1_0(C)\) and solves Helmholtz. For the fundamental solution of \(-\Delta-k^2\), the interior outward derivative minus the exterior derivative equals the density, giving the prescribed conormal. Its imaginary part vanishes by zero Cauchy data. Exposed Cauchy uniqueness makes the completed eigenfunction unique for each quadrature. Conversely, extending any such eigenfunction by zero gives exactly this boundary source. The finite minimizers are orthogonal projections of its hidden conormal onto the nested trace spans. Their limits have its moments and hence equal the same conormal. For a proposed physical rival the other exposed Dirichlet conditions and any other discrepancy components must be checked as well. [Single layers and exterior uniqueness](https://num.math.uni-goettingen.de/bibi/preprintserie/preprints/kress/colton-kress-2009.pdf) · [Comparison at a fixed pair](../one-wave-conormal-test-on-every-exposed-patch.md)

The finite necessary bound also covers a physical chamber with rough seams. Its boundary lies on the union of the two compact \(C^2\) walls and hence has finite surface measure, so \(C\) has finite perimeter. Integrate \(\operatorname{div}(v_j\nabla U-U\nabla v_j)=0\) on its reduced boundary; the physical \(U\) vanishes on the whole frontier. The native field admits a local \(W^{2,p}\) extension across its own wall for any finite \(p\), by Dirichlet regularity and extension on a \(C^2\) domain. Smooth approximation for \(p>n\) gives uniform convergence of the flux vector and \(L^1\) convergence of its divergence, justifying Gauss–Green. Use reduced-boundary measure in (1). The exact converse above was stated for Lipschitz \(C\).

## Exact cost at a physical disk doublet

Take \(C=B_R\), \(kR=z=j_{1,1}\), and let \(q\) be the exterior conormal of this same sound-soft disk for the actual incidence \(e^{ikx_1}\), directed radially outward. Prescribe \(q\) on an arbitrary open arc \(\Gamma\) of angular length \(2\delta\), \(0<\delta<\pi\), leaving its complementary arc \(\Sigma\) free. Use normalized angular measure \(d\theta/(2\pi)\); switching to arclength multiplies every squared norm by \(2\pi R\).

The first excited eigenspace of the disk consists of the two angular dipoles, whose conormals span \(\cos\theta,\sin\theta\). By separation and the Bessel–Hankel Wronskian the physical conormal has Fourier coefficients
\[
  \widehat q_m=-\frac{2i}{\pi R}\frac{i^{|m|}}{H^{(1)}_{|m|}(z)} .
\]
In particular \(\widehat q_0\) and \(\widehat q_2\) are linearly independent over \(\mathbb R\). Indeed \(J_2(z)=-J_0(z)\) and \(Y_2=2Y_1/z-Y_0\), giving \(J_0Y_2-Y_0J_2=2J_0Y_1/z\ne0\). The latter product is nonzero by the order-zero Wronskian at \(J'_0=-J_1=0\). The conormal is real analytic in angle. Thus on *every* open arc its vector \((1+\partial_\theta^2)(q_1,q_2)\) spans \(\mathbb R^2\) as the evaluation point varies. Otherwise continuation of a scalar relation around the circle would annihilate both independent coefficients, since \(q\) is even about the incidence axis. No real quadrature agrees with an interior dipole on the observed arc. [Bessel Wronskians](https://dlmf.nist.gov/10.5) · [Bessel zero interlacing and order monotonicity](https://dlmf.nist.gov/10.21)

Read the Fourier modes through degree \(N\) of the full angular radiation pattern of the completed density. The circular layer multiplier is a nonzero constant times \((-i)^{|m|}J_{|m|}(z)\). Precisely the modes \(|m|=1\) have zero multiplier, by interlacing and strict increase of the first positive zero with order. Thus the real test space on the circle is
\[
 \mathcal T_N^* = \operatorname{span}_{\mathbb R}
 \{1,\cos(m\theta),\sin(m\theta):2\le m\le N\}.
\]
The constant is included for all \(N\). These functions restrict independently to every open subarc of \(\Sigma\). Every finite system is consequently feasible, even with smooth hidden densities compactly supported in that subarc. Indeed its moment map on real smooth test densities is onto, since an annihilating linear combination would vanish identically on the open subarc. Apply this to each of the two real columns.

Let \(s_{1,N}\ge s_{2,N}\) be the square roots of the two eigenvalues of the minimum Gram matrix (1). Then
\[
 \boxed{\displaystyle
 \lim_{N\to\infty}s_{1,N}^{1/N}
   =\lim_{N\to\infty}s_{2,N}^{1/N}
   =\frac{1+\sin(\delta/2)}{1-\sin(\delta/2)}.}                         \tag{2}
\]
For an observed semicircle the common base is \(3+2\sqrt2\). The disk has exactly the required double eigenvalue and lower ground state. Formula (2) measures how its incompatible physical Cauchy data defeat arbitrary finite moment cancellations under a bound on the hidden conormal.

There is also a finite, outward-verified instance. On the unit disk observe the forward semicircle \(-\pi/2<\theta<\pi/2\), with the incident plane traveling along \(+x_1\). Through degree 12 one has
\[
                        s_{2,12}>10{,}000,\qquad s_{1,12}>380{,}000.
\]
The verifier uses two explicit real cosine polynomials, both without a dipole. For their two-by-two hidden Gram matrix \(K\) it proves \(K\preceq1.001I\). For their observed moment matrix \(L\) it checks \(LL^t-1.001(10{,}000)^2I\succ0\) and that the squared norm of the second row exceeds \(1.001(380{,}000)^2\). Inequality (1) in these two test directions gives the thresholds. All cosine integrals over the half circle are elementary. The conormal coefficients through order 30 use rational Bessel enclosures on a sign bracket for \(j_{1,1}\). It is the only zero in that bracket since the positive zeros of \(J_1\) are more than \(\pi\) apart, including the first gap from zero: integrate the equation for \(\sqrt rJ_1(r)\) with potential \(3/(4r^2)\) and use interval Poincaré. Past order 30, the negative Neumann values grow in modulus by at least 14 per order by their three-term recurrence. [Two-polynomial interval certificate](293-hidden-conormal.py)

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/293-hidden-conormal.py
~~~

### Lower bound for both singular values

For any real unit phase vector \(a\), the minimum hidden norm in this direction is
\[
 \sqrt{a^tM_Na}
  =\sup_{p\in\mathcal T_N^*,\ p\ne0}
       \frac{|\int_\Gamma (a\cdot q)p|}{\|p\|_{L^2(\Sigma)}} ,
\]
where \(a\cdot q=a_1q_1+a_2q_2\). Fix \(0<\delta'<\delta\) and a point \(s\) near the arc center such that its angular distance to \(\Sigma\) exceeds \(\delta'\). Write \(c'=\cos\delta'\) and use the degree-\(N\) Chebyshev polynomial \(T_N\) to form
\[
 K_{N,s}(\theta)=T_N\!\left(\frac{2\cos(\theta-s)+1-c'}{1+c'}\right),
 \qquad p_{N,s}=(1+\partial_\theta^2)K_{N,s}\in\mathcal T_N^* .
\]
On the complementary arc of the radius-\(\delta'\) neighborhood of \(s\), the argument is in \([-1,1]\). The bounds \(\|T_N\|_\infty\le1\), \(\|T_N'\|_\infty\le N^2\), \(\|T_N''\|_\infty\le N^4\) there give \(\|p_{N,s}\|_{L^2(\Sigma)}\le C_{\delta'}(1+N)^4\). The derivative bounds follow by the polynomial Markov inequality applied twice. [Chebyshev representations](https://dlmf.nist.gov/18.5)

On the arc \(|\theta-s|<\delta'\) the kernel is positive. For \(t>1\), \(T_N(t)=\cosh(N\operatorname{arcosh}t)\). Thus \(D_N=\int K_{N,s}\) has \(N\)-th root tending to
\[
 A(\delta')=t_*+\sqrt{t_*^2-1},\qquad t_*=(3-c')/(1+c'),
\]
and \(K_{N,s}/D_N\) converges as a signed measure to the unit point mass at \(s\). To see both claims, any closed set separated from the unique maximum at \(s\) has strictly smaller exponential growth than a sufficiently small interval about \(s\), and the total negative mass is at most one. Integrating by parts on the *whole* circle gives \(D_N^{-1}\int_\Gamma q p_{N,s}\to (1+\partial_\theta^2)q(s)\); the removed integral on \(\Sigma\) is only \(O(N^4)\) before normalization. Pick two such \(s\)'s whose limiting vectors span \(\mathbb R^2\). For every unit \(a\), at least one of the two projected normalized moments is uniformly bounded away from zero for all large \(N\). This bounds the lower exponential rate even of \(s_{2,N}\) by \(A(\delta')\) from below. Let \(\delta'\uparrow\delta\).

### Upper bound

Rotate the angular origin to the center of the observed arc and put \(c=\cos\delta\). Every real trigonometric polynomial of degree \(N\) can be written \(p(\theta)=P(\cos\theta)+\sin\theta\,Q(\cos\theta)\), with polynomial degrees at most \(N,N-1\). Symmetry of \(\Sigma\) yields
\[
 \pi\|p\|_{L^2(\Sigma)}^2
   =\int_{-1}^c\left(\frac{|P(x)|^2}{\sqrt{1-x^2}}
                 +|Q(x)|^2\sqrt{1-x^2}\right)dx .
\]
On \(I_\epsilon=[-1+\epsilon,c-\epsilon]\) this bounds both unweighted polynomial norms at fixed \(\epsilon>0\) small. Their supremum norms there are at most \(C_\epsilon(N+1)\|p\|_{L^2(\Sigma)}\), by the Legendre reproducing kernel and \(|P_j|\le1\) on \([-1,1]\) for the standard Legendre polynomials. [Classical polynomial bounds](https://dlmf.nist.gov/18.14)

Map \(I_\epsilon\) affinely onto \([-1,1]\) by \(b_\epsilon\). Expanding in Chebyshev polynomials costs at most twice the supremum norm per coefficient, by cosine orthogonality. Extrapolating either polynomial to \([-1,1]\) therefore costs at most an additional factor
\[
 2(N+1)\exp\!\left(N\operatorname{arcosh}
          \max\{1,|b_\epsilon(-1)|,|b_\epsilon(1)|\}\right).
\]
As \(\epsilon\downarrow0\), the last maximum tends to \((3-c)/(1+c)>1\). Bounding \(|\int_\Gamma (a\cdot q)p|\) by \(\|q\|_1\|p\|_\infty\) now gives \(\limsup s_{1,N}^{1/N}\le A(\delta)\). The identity \(A(\delta)=(1+\sin(\delta/2))/(1-\sin(\delta/2))\) proves (2).

This obstruction concerns angular readings with an unconstrained unknown wall density. A fixed chamber eigenspace can still reject its observed conormal using finitely many selected point evaluations and its known eigenfunctions. To exclude an unknown rival with (1) at finite order one needs incompatible readings or a justified uniform upper bound on the hidden pressure for the class being tested. [Finite point witnesses with the eigenspace supplied](../one-wave-conormal-test-on-every-exposed-patch.md) · [Partial wall radiation when both physical sources are supplied](78-switch-current.md)

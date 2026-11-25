# Independent audit of the prescribed cubic critical ray

The reference calculation is [the real-characteristic proof](critical-ray-real-characteristics.md), §§5–6, for its original unmodified nonsymmetric Laurent oval, \(k=16\), and \(I=e^{16ix}\). Its conclusion excludes every strictly buried sound-soft rival with the same single-wave far field. A new local terminal estimate removes the need for global identification of the conformal sheets.

## 1. Exact germs on the whole mixed square

Let \(W(\sigma,\theta)\) be the physical total solution in conformal logarithmic coordinates, continued inward with its *unreflected* equation. The finite Laurent continuation proof gives every exponential Fourier weight in \(\theta\) uniformly on compact real \(\sigma\)-intervals, also for the first two derivatives in \(\sigma\) by its equation. Thus one can **define** the bivariate field used in the test, throughout its real characteristic square, by
\[
 H(s,t)=W\big((s+t)/2,\theta_*-(i/2)(s-t)\big).
\]
Its mixed derivative satisfies \(H_{st}=-(k^2/4)X'(s)\overline{X'(t)}H\). Its physical diagonal is precisely the continuation being tested, and its full mixed anti-diagonal vanishes by analytic continuation of the zero wall trace in complex angle. This proves physical identification even at \(X'(-T)=0\) without an assumption about any externally chosen complex product domain. [Finite-Laurent continuation](algebraic.md)

On a mixed square set \(x=X(Tv)-X(0), y=\overline{X(0)-X(-Tv)}\), and on the last negative square take \(h=X(0)-X(-Tv),\bar h\). The rectangle kernels have constants \(+64\) and \(-64\), respectively. For an axis \(A(s)\) of zero corner, integration of \(A'\) against \({}_0F_1(1;\lambda[x(s)-x(u)]y(v))\), followed by integration by parts, gives the unintegrated endpoint \(A(s)\) and the integrated term
\[
 \lambda\int_0^s A(u)x'(u)y(v)\,
       {}_0F_1(2;\lambda[x(s)-x(u)]y(v))\,du .
\]
Summing the corresponding two terms gives the exact solution by checking the PDE and axes. Interchanging the two characteristics conjugates geometry alone, keeping the trial coefficients unchanged.

## 2. Nonzero native corner and the derivative comparison

Let \(G\) bound the full real spatial vector gradient of the physical-minus-MFS error, and \(F_0\) its wall value. The [residual verifier](soft-cubic-mfs448-residual.py) explicitly multiplies its Cartesian error by \(\sqrt2\). In the native Cauchy triangle between points of arclength \(\ell_b\le\ell_a\), the free d'Alembert solution is the average of the two real diagonal values plus half the integral of the angular Cauchy derivative. Their bounds are \(F_0+G(\ell_a+\ell_b)/2\) and \(G(\ell_a-\ell_b)/2\). For the potential term every positive Duhamel iterate orders another two arclength variables inside the preceding interval, giving the majorant \((F_0+G\ell_a)\cosh(8(\ell_a-\ell_b))\). The positive-axis derivative bound consists of the native endpoint datum and a single integral of this estimate.

Subtracting the trial corner in the axis polynomials causes no further error. The physical native triangle uses the **unshifted** genuine MFS approximation and retains \(F_0\). Only its axis derivative is transferred to the centered polynomial. On the mixed square the transferred error \(D\) satisfies exactly
\[
 D(s,v)=-r(v)+D(s,0)-D(v,0)+64\int_v^s x'(a)\,da\int_0^v y'(b)D(a,b)\,db .
\]
Here \(r(v)\) is the computed diagonal residual of the Goursat solution with centered polynomial axes. Thus only differences of native axis values enter. The code includes both signs of the oriented integration range, updates earlier rows separately and divides by \(1-64p_i m_j\) before bounding the same cell. The first cell may be restricted to \([0,v]\), so its data errors vanish at least linearly and the denominator remains valid all the way to the physical wall.

At \(v=1\), \(y'(1)=h'(1)=0\). Differentiating this identity at \(s=0\) leaves the terms \(-r'(1)-D_A'(1)-64x'(1)\int_0^1y'(b)D(1,b)\,db\). In the final negative square the two terminal time derivatives of its double integral vanish identically. The derivative bound in the verifier uses exactly the final row enclosure, both inferred axes, and the final diagonal residual derivative.

**Outcome.** I independently reran all three stages of the interval verifier. The native-axis derivative comparison returned \(<6.355451\,10^{-10}\); the mixed/final integral residual upper bounds were \(2.675541\,10^{-13}\) and \(1.657551\,10^{-8}\) for the value and first derivative. The final stage returned 3,654 boxes proving \(|H(-Tv,-Tv)|/v>.005\) and terminal derivative \(28.37851465+.04184750i\) with error \(<.007164\). The positive field margin prevents a first contact with any buried soft rival along the real physical ray. At the critical point a free analytic physical rival would make the derivative vanish by the chain rule, contradicting the interval. The scalar squeeze uses only real gradient and wall-error budgets from the physical MFS comparison. No mathematical fault was found in the mixed-diagonal or terminal argument. The strictly contained hypothesis ensures a free starting wall point and a common incoming germ there; these numerical enclosures by themselves do not cover arbitrary crossing rivals.

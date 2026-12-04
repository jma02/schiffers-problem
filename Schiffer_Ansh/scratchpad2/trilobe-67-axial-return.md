# A single real axial return test for componentwise mixed competitors

At \(k=6.7\), each of the six individual directions \(d=\pm(\cos(2\pi j/3),\sin(2\pi j/3))\), \(j=0,1,2\), determines the unmodified nonconvex analytic three-lobed obstacle and its soft boundary condition among all admissible planar componentwise soft or hard rivals. Each statement uses just that one traveling wave. No shape, size, location or component-count bound is imposed on its rival.

Consider the fixed soft wall \(r=1+.12\cos3\theta\) at \(k=6.7\), with incidence along either direction on the horizontal reflection axis. Write
\[
 b=.06,\quad f(w)=w+bw^4+bw^{-2},\quad R=f(1)=1.12,
 \quad c=f(w_*),\quad w_*=\left(\frac{4b}{1+\sqrt{1+32b^2}}\right)^{1/3}.
\]
The [zero-free exterior](trilobe-67-mixed-rivals.md) puts every matching mixed rival inside the original solid. At a rim contact with a hard rival, its zero normal derivative and the true soft zero tangential derivative would force the true gradient to vanish. The certified nonzero conormal excludes that. A soft-soft contact in this nested situation propagates equality by the planar same-side contact theorem. Thus every proper rival is strictly buried. Its material must intersect the [compulsory positive spoke](trilobe-critical-spokes-and-carrier.md) \([c,R]\) at this frequency and incidence, regardless of the labels on its components.

Let \(g(y)=U(y,0)\) denote the exterior axial value for \(y\ge R\). On \(0\le t\le 1-w_*\) set \(w=1-t,\ A=f(w),\ B=f(1/w)\). Then \(A\) decreases from \(R\) to \(c\), \(B\) increases, and both derivatives are finite up to the endpoint. Reconstruct \(q(t)=g(A)\) by the scalar Volterra equation
\[
 q(t)+g(B)+\int_A^R K(t,s)q(t_s)\,ds+
                    \int_R^B K(t,s)g(s)\,ds=0,\qquad A(t_s)=s,
\]
\[
 K(t,s)=\tfrac{k^2}{4}(B-A)S(\tfrac{k^2}{4}(B-s)(s-A)),\qquad
 S(x)=\sum_{j\ge0}\frac{x^j}{j!(j+1)!}.
\]
In the first integral use \(s=A(v)\) to obtain a Volterra operator on the entire closed \(t\) interval, with smooth kernel and data. For any possible buried first hit on the open spoke, this continuation agrees with the physical rival field up to that hit. In the two characteristic coordinates \(z,\zeta\), the complexified wall is \((A,B)\). Along this real segment of characteristic parameters the solution with even mirror symmetry has Cauchy data \(g(x)\) and zero transverse derivative on \(z=\zeta=x\). Writing \(X=(z+\zeta)/2,\ T=(\zeta-z)/2\), the continued field solves \(U_{TT}-U_{XX}=k^2U\). The elementary even Cauchy formula (obtained by iterating the one-dimensional wave formula) gives the two endpoint values plus the displayed integral after multiplication by two. The soft trace at \((A,B)\) vanishes by analytic continuation of the rim. On an interval before a first hit the ordinary axial native field and its transverse derivative are analytic near the entire physical axis segment. Its local symmetry continues from the outer physical germ even if the rival itself has no mirror symmetry. Uniqueness for the scalar Volterra equation gives the asserted value.

**Test.** If \(|q(t)|/t\) and \(|q'(t)|\) have positive lower bounds over the full positive interval, no proper mixed rival exists. At the first hit, a soft wall would force \(q=0\). For a hard wall before the focus, its normal is orthogonal to the gradient of each quadrature. A quadrature with nonzero real axial gradient has the mirror axis as an integral curve, since it is even in the transverse coordinate up to that first hit. Its vector field is tangent to the rival hard wall there. Local uniqueness of integral curves forces the incoming axial curve to run on the wall, contradicting a first hit from free fluid. The next paragraph supplies this uniqueness even for a merely smooth rival wall. At the focal endpoint \(A'=0\); a native field up to a smooth soft or hard rival has bounded gradient there, forcing \(q'=0\). This treats both labels also when the very first hit is exactly at the focus.

There is a direct way to avoid any endpoint gradient estimate for the regular hard first hit. The outer trace \(g\) is analytic even across the true analytic rim. The Volterra solution \(q\) is real analytic for \(0<t<1-w_*\): after the change of integration variable \(s=A(v)\) the analytic kernel extends on a complex neighborhood of each compact parameter subinterval. The iterated Volterra integrals converge there by the ordered-simplex factorial bound, extending small overlapping parameter neighborhoods in succession if needed. Since \(A'\ne0\) before the focus, \(g(A)=q\) has a real-analytic axial germ about the hit. Give this value and zero transverse derivative as Cauchy data on the mirror line for Helmholtz. Its analytic solution agrees with the rival on a one-sided axial interval in the exterior where the native field is even; Cauchy uniqueness and local connectedness of the exterior half-chart continue agreement up to the whole small rival patch. Both the mirror line and the hard wall now follow the same ordinary smooth gradient near the hit.

## Physical error on the exterior part of the mirror axis

Let \(e=U-T_{\rm trial}\) for the frozen outgoing approximation and \(b_0(\theta)=e(\rho_0(\theta),\theta)\). The [sharp residual](trilobe-67-inner-cube-summary.log) and [barrier proof](three-lobe-uniform-conormal.md) give \(A_0<5.59\,10^{-8}\), \(\|b_0\|<10^{-12}\), \(\|b_0'\|\le A_0/358\). For \(h<.1\) one has \(|e-b_0(\theta)|\le A_0h\). For \(h\ge.1\) the fixed-distance Green bound gives \(|e|\le .05 A_0\). Thus \(|e|<6\,10^{-9}\) throughout the physical exterior.

For an exterior point \((y,0)\), use the interior circle of radius \(a=\min((y-R)/2,.025)\). The first circular Fourier coefficient of a regular Helmholtz solution gives
\[
 |\partial_x e(y,0)|\le \frac{2k}{\pi J_1(ka)}
        \max_{\partial B_a(y,0)}|e-C| <
       \frac{1.29}{a}\max_{\partial B_a(y,0)}|e-C|
\]
for any complex constant \(C\). Indeed the constant drops out of the cosine moment and the alternating series gives \(J_1(ka)/(ka)\ge 1/2-(ka)^2/16\). When \(a=.025\), take \(C=0\). Otherwise each circle point has \(|\theta|<2a\), \(h<(3+.72)a\), and if \(a<.025\) this is inside the radial barrier collar. With \(C=b_0(0)\) the error is bounded by \((3.72A_0+2\|b_0'\|)a\). This proves \(|\partial_xe|<4\,10^{-7}\) up to the physical wall by passage to the limit.

## Stable propagation of small scalar residuals

The calculation [trilobe-67-axial-error.py](trilobe-67-axial-error.py) is independent of the incidence sign and of the trial fitting method. Let \(p\) be a fitted exterior scalar profile satisfying \(|p-g|\le10^{-8}\), \(|p'-g'|\le10^{-6}\) on \([R,f(1/w_*)]\). Substitute \(p,\widehat q\) in the Volterra equation and denote its residual by \(L\). If \(|L|\le10^{-7}, |L'|\le.01\), the physical error \(E=q-\widehat q\) satisfies
\[
       |E|<0.00008211,\qquad |E'|<0.01175 .
\]
When \(\widehat q(0)=0\) this also gives \(|E|/t<0.01175\). [Reproducible output](trilobe-67-axial-error.log)

Here are the bounds behind the checker. Divide the parameter interval into 256 equal pieces. On row \(i\) take the larger right-endpoint \(B\), the smaller right-endpoint \(A\), the upper bounds \(a'=\max |A_t|,\ b'=\max B_t\) from the left and right endpoints respectively. For each earlier cell \([l,r]\) in the \(s\) coordinate, bound the argument of \(S\) by \(x=(k^2/4)(B-l)(r-A)\) and its \(t\) derivative by \(x_1=(k^2/4)(b'(r-A)+(B-l)a')\). These are positive. The corresponding kernel and derivative bounds are \(K_*=(k^2/4)(B-A)S(x)\) and \(K_1=(k^2/4)(b'+a')S(x)+(k^2/4)(B-A)x_1S'(x)\). The checker bounds both positive series directly.

An exterior scalar perturbation of value at most \(e_0\) contributes at most \(e_0[1+2(\cosh(k(B-A)/2)-1)]\) to a value row. For the derivative row it costs at most \(b'e_1+e_0[b'k^2(B-A)/4+k(b'+a')\sinh(k(B-A)/2)]\). These follow by extending the positive integral to the whole interval and applying the constant Cauchy displacement test. The derivative of the full integral dominates the integral of its nonnegative \(t\) derivative, since both moving endpoint contributions are nonnegative. Sum \((r-l)K_*\sup|E|\) over every intersecting interior cell, adding the diagonal cell by division by \(1-(r-l)K_*>0\). For the derivative sum use \(K_1\) in the same way and add \(a'k^2(B-A)\sup|E|/4\) for the lower endpoint. The resulting complete interval calculation is the bound displayed above.

**Verified trial and conclusion.** The [Arb polynomial certificate](trilobe-67-axial-volterra-verify.py) reads the exact dyadic [coefficient pair](trilobe-67-axial-pair.json). Run it with \(\texttt{--sign -1}\) and \(\texttt{--sign 1}\). Both checks meet the residual and exterior-fitting tolerances above. For negative incidence the certified trial lower bounds on \(|\widehat q|/t\) and \(|\widehat q'|\) exceed \(5.50476,8.45651\). For positive incidence they exceed \(0.13921,0.10966\). The error \(0.01175\) leaves both physical lower bounds strictly positive on the entire spoke for both incidences. The first-hit proof excludes every proper mixed rival in both cases. Rotation of the physical solid and plane wave by \(2\pi/3\) or \(4\pi/3\) supplies the other four individual incidences. [Negative-incident output](trilobe-67-axial-minus.log) · [Positive-incident output](trilobe-67-axial-plus.log)

**What worked.** A single real scalar integral equation on the compulsory spoke propagates the outer profile through the complexified mirror coordinates using only its exterior values. The endpoint bound on the unfolded derivative avoids dividing by a vanishing physical Jacobian at the focus. General oblique incidence lacks the zero transverse Cauchy data used in this certificate.

The [polynomial enclosure derivation](trilobe-67-axial-volterra-polynomial.md) details the complex-strip residual, quadrature, derivative and real lower-bound checks for both incidences.

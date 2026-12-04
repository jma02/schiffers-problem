# Certified native-axis Volterra polynomials at both mirror incidences

For the \(k=67/10\) sound-soft cubic \(f(w)=w+(3/50)(w^4+w^{-2})\), the return along the positive extremity is parameterized by \(w_c\le w\le1\), where \(f'(w_c)=0,\ w_c=0.48872052\ldots\). Put \(a=f(1)=1.12\), \(X=f(1/w_c)=3.1122314\ldots\), \(\alpha=f(w)\), \(\beta=f(1/w)\). At either axial incidence the native field is even in the transverse coordinate. Its axial trace \(g\) therefore satisfies on this sheet
\[
 0=g(\alpha)+g(\beta)+\int_{\alpha}^{\beta}K(\alpha,\beta,y)g(y)\,dy,
 \quad K=\frac{k^2(\beta-\alpha)}4
 \sum_{l\ge0}\frac{[(k^2/4)(\beta-y)(y-\alpha)]^l}{l!(l+1)!}.
\]
This is the even hyperbolic Cauchy formula after evaluating the physical transverse coordinate on the imaginary axis and imposing the continued soft-wall trace. The native-error propagation, the continued-sheet geometry and their inverse-scattering implications are separate from the polynomial tests below.

For each incidence, the frozen trial \(p(y)\) approximates the external axis on \([a,X]\) and \(q(w)\) approximates \(g(f(w))\) on \([w_c,1]\). They are of the form
\[
 p(y)=(y-a)P(2(y-a)/(X-a)-1),\qquad
 q(w)=(1-w)Q(2(w-w_c)/(1-w_c)-1),
\]
where \(P,Q\) are Chebyshev polynomials of degree 62 with dyadic coefficients. Split the integral at \(a\), set \(y=f(v)\) in its unknown part, and insert these trials to define the computable residual
\[
 {\cal R}(w)=q(w)+p(\beta)+
 \int_w^1K(\alpha,\beta,f(v))q(v) f'(v)\,dv+
 \int_a^\beta K(\alpha,\beta,y)p(y)\,dy .
\]

| Incidence | \(\sup|{\cal R}|\) | \(\sup|{\cal R}'|\) | \(\sup|p-T|\) | \(\sup|p'-T'|\) | \(\inf |q/(1-w)|\) | \(\inf|q'|\) |
|---|---:|---:|---:|---:|---:|---:|
| \(-e_1\) | \(2.388\,10^{-12}\) | \(1.314\,10^{-6}\) | \(3.572\,10^{-13}\) | \(7.643\,10^{-9}\) | \(>5.5047\) | \(>8.4565\) |
| \(+e_1\) | \(2.507\,10^{-13}\) | \(1.379\,10^{-7}\) | \(5.726\,10^{-14}\) | \(1.226\,10^{-9}\) | \(>0.13921\) | \(>0.10966\) |

Here \(T\) is the true-frequency finite outgoing trial from the physical exterior certificate, so its independently controlled error against the native solution must also be included when using the table. The quotient is extended at \(w=1\) by continuity. Both derivative bounds include the critical endpoint \(w_c\). [Exact verifier](trilobe-67-axial-volterra-verify.py) · [Frozen polynomials](trilobe-67-axial-pair.json) · [Minus verification](trilobe-67-axial-minus.log) · [Plus verification](trilobe-67-axial-plus.log)

## Error control

The verifier uses 210-bit Arb. At every real testing node the two integrals use 149 Clenshaw–Curtis nodes separately. The weights are computed by integrating Chebyshev polynomials and are positive; they sum exactly to the length of the interval. For the complex normalized integration parameter in the Bernstein ellipse with parameter \(e\), each normalized integration point lies in that same closed ellipse, because it is a convex combination of an endpoint and the varying parameter. The remaining rational factors are bounded using \(\Re v\ge(1+w_c)/2-(1-w_c)\cosh(1)/2>0\). Thus \(|T_j(z)|\le e^j\) for the trial coefficients here. The entire kernel is bounded by \(k^2|\beta-\alpha|\exp(k\sqrt{|\beta-y||y-\alpha|})/4\). Absolute Chebyshev coefficient tails and positivity of the quadrature bound the total quadrature error below \(10^{-17}\). At the real nodes, the kernel sum is cut after the \(l=39\) term and the geometric majorant of the remainder costs less than \(10^{-17}\) in the integrals.

For the dependence on \(w\), put its normalized coordinate on the Bernstein ellipse with parameter \(e\). Integrate on the real normalized integration interval. Both \(w\) and \(v\) stay in the same right half-plane just described, giving explicit bounds on \(|\alpha|,|\beta|,|f(v)|,|f'(v)|\). For arbitrary normalized argument of modulus at most \(L\), use \(|T_j|\le(2L+1)^j\). The resulting majorant for \({\cal R}\) gives absolute Chebyshev tails beyond degree 375 smaller than \(10^{-17}\) in value and \(10^{-10}\) for its \(w\) derivative; the latter uses \(\|T_j'\|_\infty\le j^2\) and the coordinate scale. On 601 Lobatto nodes the one-dimensional de la Vallée Poussin inequality (full grid size \(1200>3\cdot375\)) bounds the sup norm of the truncated polynomial by three times its nodal bound plus the corresponding tail allowance. Algebraic Markov then bounds its \(w\) derivative by \(2\cdot375^2/(1-w_c)\) times that norm.

Independently on the exterior interval, bound \(p-T\) on the Bernstein ellipse with parameter \(e^{0.7}\) by the Schläfli/recurrence Hankel envelope. Evaluate the same 601-node test with degree 146 and its derivative tail. The half-plane real part is positive over this entire external test ellipse. The verifier finally samples \(Q\) and \(-Q+(1-x)Q'\) at \(100001\) uniform normalized nodes for the minus sign and \(750001\) for the plus sign. Derivative majorants from \(\|T_j'\|\le j^2,\ \|T_j''\|\le j^4\) transport the lower bounds over each half grid spacing. These last values prove the two rightmost table entries uniformly.

Run the verifier separately with options \(\texttt{--sign -1}\) and \(\texttt{--sign 1}\). The optional polynomial selector fits the external trials and solves the unfolded collocation system only to propose the dyadics. [Selector](trilobe-67-axial-pair-fit.py) · [Initial Volterra scan](trilobe-67-axial-volterra-scan.py)

**What worked.** The unknown field may have a singular physical \(x\)-derivative at the focus, while its derivative with respect to the regular parameter \(w\) admits a uniform lower bound through the endpoint. The exterior trial is used only on physically accessible radii \(y\ge1.12\), so no downward extrapolation of an outgoing radial series is required for the buried sheet. The separate native propagation with errors below \(0.01175\) for \(g(f(w))-q(w)\) differentiated in \(w\) preserves both derivative lower bounds. Its value divided by \(1-w\) has the same error bound since both functions vanish at \(w=1\).

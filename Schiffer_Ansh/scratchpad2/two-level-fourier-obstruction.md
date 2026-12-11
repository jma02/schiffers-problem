# No two Dirichlet levels for a single negative Laurent term

Fix any \(k>0\), any prescribed traveling plane, and
\[
 f(t)=a t+a_0+b t^{-m},\qquad ab\ne0,\quad m\ge2.
\]
Two distinct regular Jordan levels \(f(R_i\mathbb S^1)\), each parametrizing a univalent exterior, cannot have equal complex far fields. This holds at multiple shell resonances. In fact **no nonzero bounded exterior Helmholtz solution for the inner level can have zero trace on both levels**. This last assertion concerns the entire unbounded exterior, including the intervening annulus. It does not require the radiation condition.

Thus a host of this form is identified against **every connected planar \(C^2\) semialgebraic rival** at the specified wave. Indeed the [algebraic arc and level reduction](../../scratchpad/algebraic-rivals-are-laurent-levels.md) applies. Its critical points are simple and \(1+\Re(t_c f'''(t_c)/(3f''(t_c)))=(1-m)/3\ne0\). The same conclusion holds for a connected analytic rival with even one algebraic arc. For a semialgebraic array, its principal component would have to equal the host by the [principal-component theorem](essential-cycles-and-optional-ovals.md). The argument here does not exclude additional silent components, or arbitrary nonalgebraic walls.

## 1. A real tridiagonal system

Rescale the parameter so the smaller radius is 1 and the other is \(e^L\), \(L>0\). Rotate the parameter to make the highest Fourier coefficient of the conformal potential positive. With \(s=\log|t|\), \(q=m+1\), \(p=m-1=q-2\) the equation is
\[
 U_{ss}+U_{\theta\theta}+
 (V(s)+2Ce^{-ps}\cos(q\theta))U=0,\qquad
 V=k^2(|a|^2e^{2s}+m^2|b|^2e^{-2ms}),\quad C=k^2m|ab|>0
\]
using the rescaled coefficients. Equality of columns gives these two zero traces for the smaller obstacle's total by Rellich. It is bounded by the physical asymptotic and boundary regularity, and nonzero because the incident plane has modulus one at infinity.

For the bounded-solution assertion take a nonzero real quadrature. There are arbitrarily large positive nonvanishing Fourier rows, since otherwise the equation one shift above the highest mode kills that mode. Choose one residue \(r\in\{0,\ldots,q-1\}\) and real or imaginary coefficient part with a nonzero row \(N\) as large as needed. Put \(\lambda_j=qj+r\). These real functions satisfy
\[
 (-\partial_s^2+\lambda_j^2-V)w_j
   =Ce^{-ps}(w_{j-1}+w_{j+1}),\qquad w_j(0)=w_j(L)=0 .
 \tag{1}
\]
Analyticity up to the regular analytic inner wall follows from homogeneous Dirichlet analytic regularity. Consequently \(g=w_N\) has only finitely many sign changes on \((0,L)\). Take \(N\) so large that \(\lambda_{N+1}^2>2C+\max_{[0,L]}V\). Define \(D_N=1,\ D_j=\prod_{h=N+1}^j C/\lambda_h^2\). We prove two incompatible estimates
\[
 \limsup_{j\to\infty}\frac1j\log\frac{|w'_j(L)|}{D_j}
 \ \le -pL \quad\hbox{and}\quad
 \limsup_{j\to\infty}\frac1j\log\frac{|w'_j(L)|}{D_j}
 \ \ge \phi(L)>-pL.                                           \tag{2}
\]
The first uses only the bounded exterior. The second uses the two zero traces and a nonzero row in the shell.

## 2. Exterior bound

Fix \(\epsilon>0\). Write \(x=s-L\). Choose \(2/q<\sigma<1\) and \(2/\sigma<A<\min(q,4/\sigma)\). Take a smooth \(\psi\) zero on \([0,R]\), with \(0\le\psi'\le A\), \(\psi'=A\) beyond \(R+1\), and bounded second derivative. Use the barrier
\[
 B_j(x)=M D_j\exp\{j(-pL+\epsilon+\psi(x))\}.
\]
For \(0\le x\le \sigma\log j\), divide the left side of (1) applied to \(B\) by \(\lambda_j^2 B_j\). It equals \(1-(\psi'/q)^2+o(1)\) uniformly since \(V=O(j^{2\sigma})\). The right side is \(e^{-px-\epsilon-\psi}+O(j^{A\sigma-4})\). Choosing \(R\) sufficiently large gives a strict supersolution there for large \(j\). For \(x\ge\sigma\log j\) the barrier dominates every bounded row for large \(j\) by Stirling and \(A\sigma>2\). Start at a large index and increase \(M\) to cover the initial row everywhere.

For clarity, if the common supremum of the positive defects \((|w_j|-B_j)_+\) is \(S\), it is finite. A positive row maximum is interior. At it the scalar equation bounds the maximum by \(2Ce^{-pL} S/\inf_{0\le x\le\sigma\log j}(\lambda_j^2-V)\le S/2\). Thus \(S=0\). On \([0,1/j]\) formula (1) bounds the second derivative by \(O(j^2)B_j(0)\), so Taylor's formula gives \(|w'_j(L)|=O(j)B_j(0)\). Send \(\epsilon\) to zero.

## 3. Interior transfer and its upper bound

Define \(\phi=h-ps\) by
\[
 h'=p-q\sqrt{1-e^{-h}},\qquad h(0)=0 .
\]
Integrate the reciprocal of the positive right side up to its first zero to obtain the increasing solution, strictly between zero and \(-\log(1-p^2/q^2)\) for \(s>0\). Thus \(-p<\phi'\le0,\ \phi''\le0\) in the open strip and
\[
               1-(\phi'/q)^2=e^{-ps-\phi}.
\]
For input \(w_N=g\) and zero ends, the tail in (1) is unique among bounded rows. Invert \(-\partial_s^2+\lambda_j^2\) on each Dirichlet row and iterate, a positive contraction in sup norm for our choice of \(N\). Write
\[
      -w'_j(L)/D_j=\int_0^L K_j(x)g(x)\,dx .
\]
The continuous nonnegative kernels for \(j>N+1\) are the outputs with unit mass at \(x\) on the input row. This produces a uniformly bounded first iterate because the fixed row \(N+1\) Green kernel is bounded.

Uniformly in input position, \(K_j(x)\le C_\epsilon (1+j)e^{j(\phi(L)+\epsilon)}\). Indeed use \(M D_j e^{j(\phi(s)+\epsilon)}\) on the bounded rows after the first iterate, starting at a sufficiently large fixed row. Dividing as in §2 gives at least \(1-(\phi'/q)^2-O(1/j)\) on the left by concavity, and \(e^{-ps-\phi-\epsilon}+O(j^{-4})\) on the right. The positive defect argument applies in the open interval, so no second derivative at 0 is required. On the last interval of length \(1/j\) the barrier varies by a bounded factor since \(|\phi'|\le p\). The same derivative estimate proves the assertion.

## 4. Ordered minors retain the forward paths

For \(0<x_l<\cdots<x_1<L\) and increasing output indices \(n_1<\cdots<n_l\), all sufficiently large, the determinant
\[
                        \det[K_{n_i}(x_j)]_{i,j=1}^l
\]
is nonnegative. Moreover it dominates the product of the following restricted transfer integrals, one from each \(x_i\) to its corresponding \(n_i\). Choose mutually disjoint tubes of open row intervals from the inputs at row \(N+1\) to the outputs on the upper edge \(s=L\), with successive intervals overlapping along each tube. At each row \(j\) retain just a forward step, from position \(x\) on row \(j-1\) to \(y\) on row \(j\), with kernel
\[
         \lambda_j^2 e^{-p x}G_j(y,x).
\]
Here \(G_j\) is the Dirichlet Green kernel of \(-\partial_s^2+\lambda_j^2\) on that row's tube interval, extended by zero. At the last step use \(-\partial_y G_j(L,x)\) instead, with last interval reaching \(L\). Integrate over the intermediate positions.

Here is a proof including the sign and passage to the continuum. Truncate above the largest output with a zero row and discretize \(s\) at mesh \(d=L/H\) by centered differences. The interior matrix \(A\) has diagonal \(2/d^2+\lambda_j^2-V\), vertical neighbor weights \(d^{-2}\) and horizontal neighbor weights \(Ce^{-ps}\), with off-diagonal entries minus these weights. It is strictly diagonally dominant. The discrete transfer minor uses \(A^{-1}\) from sources \((N+1,x_i)\) to sinks \((n_i,L-d)\) with positive column factors \(Ce^{-p x_i}/d\) and row factors \(1/(dD_{n_i})\).

An inverse minor expands as the sum over vertex-disjoint simple paths from the sources to permuted sinks, weighted by the permutation sign, product of edge weights and
\[
                 \det A[\text{unused vertices}]/\det A.
\]
For instance insert a rank-one edge from each sink back to its designated source with variable negative entry. Compare the coefficient of the product of all variables by the determinant lemma and by the cycle expansion. A cycle using the inserted edges contributes a minus sign per cycle, giving the permutation sign after the common factor \((-1)^l\). Boundary leaves can be attached on the left and top edges. The rectangle's cyclic order forces the identity permutation for any disjoint paths.

Restrict now to simple paths inside the disjoint tubes. The determinant ratio telescopes, deleting the used vertices in any fixed sequence, into diagonal inverse entries on the remaining sets. Each such entry dominates the corresponding one when the graph is initially restricted to that path's tube, by the positive walk series for the inverse. Hence the sum dominates the product of the individual full transfers within the tubes. In each positive walk series drop \(V\ge0\) and discard backward row steps. Summing arbitrary vertical excursions on each visited row gives precisely the free row inverses in the claimed integrals after normalization.

For the limit, take input grid points converging to the desired interior positions. On \((0,L)\) the mesh free inverse divided by \(d\) is
\[
 \frac{d\,\sinh(\mu\min(x,y))\sinh(\mu(L-\max(x,y)))}
 {\sinh(\mu d)\sinh(\mu L)},\qquad
                  \cosh(\mu d)=1+\lambda_j^2d^2/2 .
\]
It converges uniformly for each fixed row to the continuous Green kernel. The upper exit difference for a unit mass is \(\sinh(\mu x)/\sinh(\mu L)\) on interior grid points. Translated intervals with endpoints converging to the tube endpoints give the same limits. Thus the retained finite products converge by quadrature. For the full transfer, iterate with the free row inverses and \(V\) and both neighbors as sources. The contraction constant is at most \((\|V\|_\infty+2C)/\lambda_{N+1}^2<1\), uniformly in both cutoffs. Each fixed iterate uses finitely many rows and converges by the kernel formulas. The exit difference is bounded on bounded sources at each fixed output by the exit formula. This permits passage to the infinite continuum transfer and proves the minor inequality.

## 5. Recovering the lower bound despite sign changes

Let \(l-1\) be the number of sign changes of \(g\). Use \(l-1\) kernel columns at those change points in decreasing order, and as last column the normalized outputs \(-w'_{n_i}(L)/D_{n_i}\), with \(n_i=\lfloor c_i n\rfloor\) for any fixed \(0<c_1<\cdots<c_l\). In absolute value the determinant equals the integral of \(|g(x)|\) times the ordered nonnegative kernel minor with \(x\) inserted in its proper position. Indeed, at each change point both the insertion permutation and the sign of \(g\) reverse. This includes the case \(l=1\).

Choose a small fixed interval on which \(|g|\) is bounded below away from all the fixed nodes. The [ordered path estimate](ordered-path-estimate.md) gives, on a possibly smaller fixed interval, a lower bound for this determinant of
\[
            \exp\{n[\textstyle\sum_i c_i\phi(L)-o(1)]\}
\]
in the sense of a lower logarithmic limit. If the second bound in (2) failed, expansion in the last column and the upper estimate in Section 3 would give a strictly smaller upper exponential rate, taking \(\epsilon\) small compared with the deficit and the fixed \(c_i\). This contradiction proves (2).

**What forces the contradiction.** In the shell a path can spend its early rows at the larger coupling near the inner level, then move toward the outer level. Its gain over the outer-wall rate is exactly \(h(L)>0\). The ordered minors ensure that finitely many sign changes cannot cancel this gain at every large row. The gain vanishes for \(m=1\), as it must for bounded confocal standing modes. The [two-circle local construction](essential-cycles-and-optional-ovals.md) for \(m=2\) can therefore have no bounded continuation at infinity. For an arbitrary wall the angular couplings need not be real, tridiagonal or of one sign. Dropping those hypotheses from the minor argument would lose its lower bound.

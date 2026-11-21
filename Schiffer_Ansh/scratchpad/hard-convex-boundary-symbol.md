# A boundary equation for a hypothetical infinite convex hard fiber

Assume infinitely many planar convex Jordan obstacles produce the same one-wave far field. Use the descending chain, full-dimensional core \(K\), nonvanishing limiting trace, and weak Neumann boundary condition established in [the limiting-core analysis](hard-finite-visible.md). This experiment extracts an equation for the conformal derivative of the core at its initially rough boundary.

## Experiment 1. Average the exact equation in thin stream strips

Use the meromorphic disk parametrization \(F\) of the exterior of \(K\), pole at zero, and \(z=e^{i\theta-y}\), \(y>0\). Write \(f(z)=z^2F'(z)\). Its boundary values exist almost everywhere; \(f\) is bounded, holomorphic and zero-free in the disk. The physical Jacobian factor is \(q=e^{2y}|f(z)|^2\). The conformal total field \(W(\theta,y)=U(F(z))\) obeys \(\Delta W+k^2qW=0\), with zero weak normal derivative at \(y=0\). Even reflection and elliptic estimates give \(W\in C^{1,\beta}\) up to that boundary for every \(\beta<1\). It is nonzero on a collar.

On a region between the core and a fixed late wall, define the conformal stream \(\Psi\) by \(\Psi_y=\Im(\bar W W_\theta)\), \(\Psi_\theta=-\Im(\bar W W_y)\). It is single-valued by conservation and zero normal flux, is constant on each wall, and extends in \(C^{1,\beta}\) to \(y=0\) with constant limiting value there. Subtract this constant. It solves \(\operatorname{div}(|W|^{-2}\nabla\Psi)=0\). The fixed outer wall has different value, because otherwise the maximum principle and unique continuation would give a constant physical phase. Orient its sign so that \(\Psi>0\) in between, changing both defining first derivatives by a sign if necessary. Hopf's lemma on the flat limiting circle shows \(\Psi_y(\theta,0)>0\) everywhere. Thus the original signed \(j_0=\Im(\bar W W_\theta)(\theta,0)\) has constant sign and is bounded away from zero.

Each sufficiently late nested wall is an equipotential \(\Psi=c_n\downarrow0\). Since \(\Psi_y\) is uniformly positive near zero, it is the full graph \(y=h_n(\theta)\), with \(h_n/c_n\to1/|j_0|\) uniformly by the mean value theorem. Test the weak Helmholtz equation between this wall and the core against any smooth periodic \(\varphi(\theta)\), divide by \(c_n\), and pass to the limit. Radial boundary values \(q_0=|f^*|^2\) exist a.e.; the bounded coefficients permit dominated convergence. With all boundary traces below at \(y=0\), the result is
\[
       \partial_\theta(W_\theta/j_0)=-k^2 q_0 W/j_0
       \quad\hbox{in distributions}.                                      \tag{1}
\]
In particular \(W_\theta/j_0\) is Lipschitz. This step uses no derivative or slope control of the core in physical coordinates.

**What worked.** The stream determines the limiting strip thickness pointwise and removes compactness questions about the choice of thickness normalization.

## Experiment 2. Compute the leading coefficient of the Neumann trace

The convex-complement Herglotz criterion used in the limiting-core analysis gives \(\operatorname{Re}(1-zf'/f)>0\) and mean \(1\). Therefore the angular variation of \(\arg f(re^{i\theta})\) is at most \(4\pi\) at every \(r<1\). Stokes' theorem for the analytic map \(f\) gives \(2\int_{|z|<r}|f'|^2=\int |f|^2\,d\arg f\le4\pi\|f\|_\infty^2\). Consequently its coefficients \(a_j\) have finite Dirichlet norm \(\sum_{j\ge1}j|a_j|^2<\infty\).

Let \(L=|D_\theta|\) be the periodic absolute derivative, so \(e^{-yL}\) is Poisson continuation. Multiply \(W\) by a cutoff of \(y\) equal to one near zero and supported in the conformal collar. On each nonconstant Fourier mode the half-cylinder Neumann Green kernel, evaluated at the boundary, is \(e^{-|n|y}/|n|\). Multiplication by \(-n^2\) yields the boundary expression
\[
 W_{\theta\theta}(\theta,0)=-k^2 W(\theta,0)\int_0^\infty
      [L e^{-yL}(|f(e^{-y+i\cdot})|^2)](\theta)\,dy+R(\theta),              \tag{2}
\]
where \(R\in C^{0,\beta}\) for each \(\beta<1\). The cutoff, its derivatives and the replacement of its truncated upper endpoint give smooth errors for terms supported away from zero, up to multiplication by \(W(\theta,0)\). The other errors have factors \(e^{2y}-1=O(y)\) and \(W(\theta',y)-W(\theta,0)=O(y+|\theta'-\theta|)\). For the latter multiply the bounded factor \(|f|^2\) by this difference before applying the integral kernel. The periodic kernel \(K_y\) of \(L e^{-yL}\) obeys \(|K_y(h)|\le C/(y+|h|)^2\), \(|\partial_h K_y(h)|\le C/(y+|h|)^3\), with \(|h|\) measured on the circle, for small \(y\). The part \(y\le\delta\) of the error has sup norm \(O(\delta[1+|\log\delta|])\). On \(y\ge\delta\), differentiate the kernel in the output variable, and also the subtracted \(W(\theta,0)\); integration yields a first derivative bounded by \(O(1+|\log\delta|)\). Splitting at the distance between two target points proves the asserted Hölder bound.

The integral in (2) is exact on positive Fourier modes \(a_j\bar a_l\), after Abel regularization. Its multiplier is \(|j-l|/(|j-l|+j+l)\) when \(j+l>0\), zero for \(j=l=0\). Hence
\[
 |f^*|^2-\int_0^\infty L e^{-yL}(|f(e^{-y+i\cdot})|^2)\,dy
    =\tfrac12(|f^*|^2+T(f,f)),                                             \tag{3}
\]
where \(T\) has output \(e^{i(j-l)\theta}\), coefficient \(a_j\bar a_l\,\min(j,l)/\max(j,l)\), with multiplier one at \(j=l=0\). Here \(T(f,f)\) is continuous: its double Fourier series converges absolutely by Cauchy–Schwarz and the matrix Schur test applied to \(\min(j,l)/[\max(j,l)\sqrt{jl}]\), whose row sums are uniformly bounded by splitting at \(l=j\). Thus (3) also holds in distributions by dominated convergence for the \(T\) term and \(L^2\)-convergence of bounded analytic functions for the square.

In particular \(W_{\theta\theta}(\cdot,0)\in L^\infty\) by (2). Thus \(j_0\) is Lipschitz. Multiplying (1) by \(\overline W_\theta\), taking imaginary parts, and using that \(j_0\) is real yields \(\Im\{\overline W_\theta(W_{\theta\theta}+k^2q_0 W)\}=0\). Equations (2)–(3), and \(|\Im(\overline W_\theta W)|=|j_0|\ge c>0\), now imply
\[
                   |f^*|^2+T(f,f)\in C^{0,\beta},\qquad 0<\beta<1.         \tag{4}
\]
In particular \(|f^*|^2\) agrees almost everywhere with a continuous function.

There is an open arc where this continuous representative is bounded away from zero, since \(f(0)\ne0\). The Herglotz representation \(\log|f(z)|=\log|f(0)|+2\int\log|1-z\bar\xi|\,d\mu(\xi)\) implies that \(f\) is outer up to a phase. Indeed the logarithmic kernels have uniformly integrable boundary traces in \(L^1\), and Fubini applied to the Poisson extensions yields \(\log|f(z)|=P(\log|f^*|)(z)\). The continuous positive representative therefore gives radial and unrestricted continuous boundary modulus on any smaller arc, by locality of the Poisson integral. A point atom of \(\mu\) would force \(|f|\to0\) along a radius, so this arc has no atoms. The boundary argument of \(f\) is continuous there: the boundary argument kernel of \(\log(1-z\bar\xi)\) is a bounded piecewise affine function of angle with one jump at \(\xi\), and integration against the atomless local measure makes its values continuous. Thus the core conformal derivative is continuous and nonzero on an open arc.

**What worked.** The interior multiplier has coefficient \(1/2\) on highly separated frequencies; the balanced-frequency term has an absolutely convergent Fourier expansion by convexity and finite Dirichlet energy. The hypothetical core has a \(C^1\) open arc.

**Remaining step.** The earlier determinant obstruction excludes a \(C^{1,1}\) arc. Continuity of the derivative alone leaves a regularity gap. Equation (4) has an elliptic first variation where \(f\ne0\); converting it to Hölder and then differentiable regularity is pursued separately.

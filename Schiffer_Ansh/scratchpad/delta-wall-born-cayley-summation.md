# Summing one physical column's zero-coupling Born jet to every positive strength and the Dirichlet endpoint

Fix one incident plane wave and one positive wave number. In three dimensions let \(K\Subset D\) be smooth nested soft solids and let a surface potential of strength \(tq\), \(q>0\), be added on \(\Gamma=\partial D\) in the exterior of \(K\). A strictly passive auxiliary evolution gives two linear summation methods for the original zero-coupling Taylor coefficients. Both reach any real \(t>0\) and the Dirichlet wall \(t=\infty\), including shell eigenfrequencies. The coefficients of order one and higher describe changes of the physical configuration. They are additional inputs unless computed from a known model.

Use the [distorted Born normalization](soft-nested-distorted-born-and-single-wave-stopping.md): \(A=q^{1/2}M q^{1/2}\) for the outgoing single-layer trace in the inner background; \(C=Bq^{1/2}\) for its far map; \(h=q^{1/2}U_K|_\Gamma\); and \(F_0=F_K\). Write
\[
 F_t-F_0=\sum_{j\ge1} b_j t^j\quad\hbox{near zero},\qquad b_{j+1}=(-1)^{j+1}CA^j h.
\]
The exact energy identity is \(\Im A=kC^*C\). The kernels of \(A,A^*,C\) coincide. On their common reducing orthogonal complement there is \(\psi_0\) with \(A\psi_0=h\), obtained by projecting the known outer-wall conormal \(q^{-1/2}\partial_\nu U_D\). For \(x=1/t>0\), put \(\psi_x=(A+x)^{-1}h\). Then \(F_t-F_0=-C\psi_x\), including \(x=0\) for the Dirichlet endpoint. These identities are proved by layer jumps and shell conormal orthogonality in [the passive-shell calculation](soft-passive-shell-single-column-and-hidden-screen.md). Only a measured or computed one-incidence Taylor jet enters the sums below.

## 1. A continuous linear summation formula with a certified endpoint error

Define the far-field-valued entire function
\[
 G(s)=C e^{isA}h=-\sum_{j\ge0}\frac{(-is)^j}{j!}b_{j+1}.
\]
For real \(s\ge0\) the exponential is a contraction, and for every \(u\) the flux identity gives the observation estimate
\[
 2k\int_0^\infty\|C e^{isA}u\|_2^2\,ds\le\|u\|_2^2.
\]
Indeed the left integrand is minus the derivative of \(\|e^{isA}u\|^2\). An exact finite-time identity at every \(x\ge0\) is
\[
 i\int_0^T e^{ixs}G(s)\,ds=-C\psi_x+e^{ixT}C e^{iTA}\psi_x.
\]
Since the last observed orbit is square-integrable and has bounded first derivative in norm, its norm tends to zero. Thus even the ordinary conditionally convergent integral, with no damping factor, gives the desired far-field difference. Its Cesàro average has the explicit estimate
\[
 \left\|i\int_0^T(1-s/T)e^{ixs}G(s)\,ds-(F_{1/x}-F_0)\right\|_2
 \le \frac{\|\psi_x\|_2}{\sqrt{2kT}}. \tag{1}
\]
In particular \(\|\psi_0\|\le\|q^{-1/2}\partial_\nu U_D\|\) depends only on the outer model. The first \(N\) Taylor coefficients suffice for a finite approximation: replace \(G\) by its displayed polynomial through degree \(N-1\). Duhamel's integral Taylor remainder for the real-time contraction bounds the additional error, uniformly in \(x\ge0\), by
\[
 \|C\|\|h\|\frac{\|A\|^N T^{N+1}}{(N+2)!}.
\]
At the Dirichlet endpoint the resulting explicit approximation to \(F_D-F_0\) is
\[
 -i\sum_{j=0}^{N-1}\frac{(-i)^j T^{j+1}}{(j+2)!}b_{j+1}. \tag{2}
\]
For example \(T_N=N/\log(N+2)\) gives convergence for every fixed bounded \(A\), without knowing its norm. A common bound \(\|A\|\le M\) permits \(T_N=N/(4M)\) and an exponentially small polynomial truncation error. The first coefficient's Ewald identity supplies \(\|h\|^2\) from that coefficient and the native column. Additional smooth-wall ranges and higher-order endpoint tapers can sharpen the \(T^{-1/2}\) remainder substantially. Formula (1) only assumes the displayed single source-range identity.

## 2. Discrete Cayley summation on the physical unit circle

For \(\gamma>0\) let
\[
 U=(I+i\gamma A)(I-i\gamma A)^{-1},\qquad C'=C(I-i\gamma A)^{-1},\qquad z_x=(1+i\gamma x)/(1-i\gamma x).
\]
The resolvent used here is strictly passive. The resulting Cayley evolution satisfies
\[
 I-U^*U=4\gamma k(C')^* C',\qquad \sum_{j\ge0}\|C'U^j v\|^2\le\frac{\|v\|^2}{4\gamma k}.
\]
The observation here is genuinely on the unit circle since \(x\) is real. The finite geometric identity is
\[
 \frac{2i\gamma}{1-i\gamma x}\sum_{j=0}^{J-1} z_x^j C'U^j h
     =-C\psi_x+z_x^J C U^J\psi_x. \tag{3}
\]
It follows from \((I-z_xU)(I-i\gamma A)=-2i\gamma(A+x)/(1-i\gamma x)\). Since \(CU^J v=C'U^J(I-i\gamma A)v\), the right remainder tends to zero in norm even with no Abel limit. Averaging the partial sums for lengths \(1,\dots,J\) gives error at most
\[
 \frac{\|(I-i\gamma A)\psi_x\|}{\sqrt{4\gamma kJ}}.
\]
At \(x=0\) its numerator is at most \(\|q^{-1/2}\partial_\nu U_D\|+\gamma\|h\|\). For \(\Im x>0\) the scalar \(|z_x|<1\) and the same geometric sum converges absolutely. Direct geometric summation at the lossless endpoint still uses the special physical source range, because \(1\) is generally in the spectrum of the compact-perturbation Cayley operator.

These new coefficients are themselves determined linearly by the native zero-coupling jet. If \(\gamma\|A\|<1\), expand
\[
 C'U^j h=C(1+i\gamma A)^j(1-i\gamma A)^{-j-1}h
\]
using the scalar Taylor coefficients of \((1+u)^j/(1-u)^{j+1}\) and \(CA^m h=(-1)^{m+1}b_{m+1}\). Truncation at \(m=N-1\) has norm error bounded for \(\gamma\|A\|<r<1\) by
\[
 \|C\|\|h\|\,\frac{(1+r)^j}{(1-r)^{j+1}}\frac{(\gamma\|A\|/r)^N}{1-\gamma\|A\|/r}.
\]
For example, the explicit choices \(\gamma=N^{-1/4}, J=\lfloor\sqrt N\rfloor, r=1/2\) give convergence for every fixed model using only its first \(N\) Born coefficients. Here \(\gamma J\to\infty\), and the geometric truncation bound, summed over \(j<J\), tends to zero faster than every inverse power of \(N\). Dimensional parameters are expressed in any fixed system of units. The continuous formula generally has simpler coefficients.

## 3. Uniformity over one smooth model and an inverse for the strength

Assume smooth walls and smooth positive \(q\). On the reducing complement of its finite-dimensional kernel, \(A\) is an elliptic single-layer operator of order \(-1\) with positive real principal symbol. The modification of the free layer by the separated inner obstacle has a smooth kernel on \(\Gamma\times\Gamma\). If \(P\) denotes the orthogonal projection onto the common kernel, it is smoothing by elliptic regularity. The operator \(A+P:H^s\to H^{s+1}\) is a bijection at all Sobolev levels: ellipticity gives closed range and smooth nullspaces; the zero kernel and adjoint kernel at \(s=0\) imply bijectivity by elliptic Fredholm duality. Its inverse is a first-order elliptic operator with positive real principal symbol. The restriction \(L=A_{\rm red}^{-1}\) on its natural dense domain therefore obeys \(\Re\langle Ly,y\rangle\ge-M_0\|y\|^2\) by Gårding's inequality.

Hence \(\psi_x=(I+xL)^{-1}\psi_0\) is uniformly bounded for small positive \(x\), since \(\|(I+xL)^{-1}\|\le(1-xM_0)^{-1}\). Invertibility follows also from that of \(A+x\) in the physical transmission problem. At intermediate positive \(x\) it follows by continuity on a compact interval, and at infinity by the ordinary large-shift resolvent bound. Thus \(\sup_{x\ge0}\|\psi_x\|<\infty\) for each fixed smooth pair. Both finite-jet summations above converge **uniformly over all \(0\le t\le\infty\)** for that model, assigning the known zero difference at \(t=0\). The unknown intermediate constant need not be available from a short jet. No family-uniform parametric or noise rate is asserted.

In fact, if \(h\ne0\), this also gives inversion of the coupling. Parametrize the compactified interval by \(p=t/(1+t)\). At finite \(t\), the derivative \(-C(I+tA)^{-2}h\) of the far field with respect to \(t\) never vanishes; \(C\) is injective on the reducing complement. At \(p=1\), in coordinate \(x=1/t\), the derivative is \(CL\psi_0\ne0\). Indeed \(\psi_0\) is a smooth projected conormal, and \((I+xL)^{-1}\to I\) strongly there by its uniform bound and density of \(\operatorname{Dom}L\). For a domain vector the derivative in \(x\) of \(-C\psi_x\) is \(C(I+xL)^{-2}L\psi_0\), continuous up to zero. At \(p=0\), \(-Ch\ne0\) gives the other endpoint derivative. Two distinct strengths cannot share a column: subtract their two resolvent expressions on the reducing complement and use injectivity there. The same statement for endpoint comparisons follows from \(\psi_x-\psi_0=-x(A+x)^{-1}\psi_0\) and the nonzero source. The secant ratio \(\|F(p)-F(p')\|/|p-p'|\) therefore extends continuously and positively to the whole compact square, giving fixed-model positive lower and finite upper Lipschitz constants. Minimizing discrepancy between a finite-jet approximate curve and any exact physically coated column converges to its unique \(p\), even if the true endpoint is Dirichlet. If the uniform curve error is \(\varepsilon\), every exact minimizer has parameter error at most \(2\varepsilon\) divided by the lower Lipschitz constant. In the native collision case \(h=0\) the entire curve is constant and strength cannot be inferred.

## A sharp algebraic control for universal estimates

The abstract passive scalar model \(A=i\delta, C=\sqrt{\delta/k},\psi_0=1,h=i\delta\) satisfies all energy and range identities above. At \(x=0\) the exact Cesàro error in (1) is \(\sqrt{\delta/k}(1-e^{-\delta T})/(\delta T)\). Taking \(\delta=1/T\) makes it exactly \((1-e^{-1})/\sqrt{kT}\); thus energy and a single bounded preimage cannot improve the universal exponent. Conversely, at any chosen fixed \(x_*>0\), \(A=-x_*+i\delta, C=\sqrt{\delta/k},\psi_0=1,h=A\) have bounded \(\|A\|,\|h\|,\|\psi_0\|\) but \(\|C\psi_{x_*}\|=|A|/\sqrt{k\delta}\to\infty\). This example concerns the algebraic passivity identities and does not assert realization by smooth obstacles. It identifies the additional conditioning hidden in a model-uniform real-coupling estimate.

**What worked.** Lateral Laplace summation and discrete Cayley summation use the exact radiation identity to observe a square-integrable orbit. The physical range property extends convergence to the singular Dirichlet endpoint without assuming the original Taylor series converges there. Ellipticity then provides uniformity and inversion on the compactified strength interval for a fixed noncolliding smooth model.

**What failed.** The ordinary Taylor disk can end at a complex pole well before a requested real coupling. Exact zero-coupling jets constitute extra information about changing the configuration. Passivity and the first preimage alone cannot provide a uniform inverse conditioning bound over arbitrary obstacles, or distinguish an actual equal-data pair whose native trace vanishes.

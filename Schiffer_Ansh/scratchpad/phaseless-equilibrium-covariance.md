# Equilibrium anisotropy from finitely many phaseless receivers

Let \(J\subset B_R(o)\) be an arbitrary bounded admissible sound-soft obstacle in dimension \(n\ge2\), with one specified traveling illumination and \(t=kR\) sufficiently small depending only on dimension. Let \(\rho\) be its mass-one Newton equilibrium charge if \(n\ge3\), or its mass-one logarithmic equilibrium charge in the plane. Denote its mean by \(b\), covariance by \(\Sigma\), and its traceless part by \(T=\Sigma-(\operatorname{tr}\Sigma)I/n\). Write \(F(\omega)\) for the measured far column. Define the length-squared error scale
\[
       \mathcal E_n=R^2
       \begin{cases} t\log(1/t),&n=2,\\ t^2,&n\ge3. \end{cases}
\]
At the \(n(n+1)/2\) unoriented directions \(e_i\) and \(e_{ij}=(e_i+e_j)/\sqrt2\) for \(i<j\), measure *amplitudes* at the two antipodal receivers. Compute \(L_e=\tfrac12\log(|F(e)||F(-e)|)\), \(\overline L=n^{-1}\sum_i L_{e_i}\). Then
\[
 \widehat T_{ii}=-{2\over k^2}(L_{e_i}-\overline L),\qquad
 \widehat T_{ij}=\widehat T_{ji}
  =-{2\over k^2}\big[L_{e_{ij}}-\tfrac12(L_{e_i}+L_{e_j})\big],
 \qquad
 \|\widehat T-T\|\le C_n\mathcal E_n.                               \tag{1}
\]
The measured amplitudes are positive in this regime. The reconstruction is exactly invariant under translations and a common receiver gain factor. A uniform relative amplitude error \(\eta<1\) adds at most \(C_n|\log(1-\eta)|/k^2\) to the matrix error. In the plane the estimator uses six real amplitudes. In three dimensions it uses twelve. No further illumination, reference obstacle, continuous angular aperture, or angular derivatives are needed.

One *complex* angular second jet also gives the centroid in every dimension. At any prescribed \(\omega_0\),
\[
  \widehat b=-k^{-1}\nabla_S\arg F(\omega_0)
            +[(n-1)k]^{-1}(\Delta_S\arg F)(\omega_0)\omega_0,\qquad
  |\widehat b-b|\le C_n\mathcal E_n/R .                              \tag{2}
\]
This estimator is exactly translation covariant. The [three-dimensional second-jet note](one-column-equilibrium-centroid.md) gives an explicit local noise estimate and a first-jet impossibility example.

## Physical charge and its moments

By translation covariance take \(o=0\). The native conormal \(q=\partial_\nu U_J^d\) gives \(F(\omega)=-g_{n,k}\int_{\partial J}e^{-ik\omega\cdot y}q(y)\,dS\), with the fixed free point-source normalization. Its total mass \(Q=\int q\) is nonzero. For every real test \(f\) on the wall bounded by \(B\), let \(M(f)=Q^{-1}\int f q\). Uniformly in the shape,
\[
 |\Re M(f)-\textstyle\int f\,d\rho|\le C_n B\mathcal E_n/R^2,\qquad
 |\Im M(f)|\le
 \begin{cases} C B t\log(1/t), &n=2,\\ C_n Bt,&n\ge3,\end{cases}
 \qquad \|q\,dS/Q\|_{\rm TV}\le C_n .                               \tag{3}
\]
For \(n\ge3\), the [renormalized guard proof](ordered-capacity-critical-dimension.md) gives \(\Re q=c_J q_P(1+O(t^2))\) and \(\Im q=O(t)c_Jq_P\), where \(q_P\) is the positive conormal of the Helmholtz lift of the static guard data. It dominates the ordinary equilibrium density \(q_0\). Also \(\int q_P=(1+O(t^2))\int q_0\): the real part of the single-wall receiver formula is \(c_J(1+O(t^2))\int q_P\) after applying \(|y|\le R\) and the same imaginary bound, whereas the [empty-inner comparison](one-phaseless-capacity-gap-and-forward-phase.md) gives \(c_J{\rm cap}(J)(1+O(t^2))\). Positivity of \(q_P-q_0\) gives a total variation error \(O(t^2)\) between the two normalized positive measures. Taking the complex quotient against \(Q\) incurs only \(O(t^2)\) in the real part and \(O(t)\) in the imaginary part. These bounds include the critical fourth dimension because its common scalar \(c_J\) cancels.

In the plane the shape-uniform [logarithmic Green profile](planar-ordered-point-capacity-gap.md) gives \(C_J^{\log}q=(1+O(t\log(1/t)))\partial_\nu G_J\), with complex \(C_J^{\log}=\log(2/(k\,{\rm cap}_{\log}J))-\gamma+i\pi/2\). The positive conormal of \(G_J\) has total mass \(2\pi\) and its normalization is precisely \(\rho\). Again the common scalar cancels. This proves (3). In both cases \(Q\ne0\) follows during the argument from positivity of its suitably rotated real part.

## Even logarithmic receiver amplitudes

For each real unit \(e\) take the analytic function \(\mathcal P_e(z)=M(e^{-iz e\cdot y/R})\), so \(\mathcal P_e(0)=1\). By (3), \(|\mathcal P_e(z)-1|\le C_n(e^{|z|}-1)\). A fixed disk about zero is free of zeros uniformly in \(e,J\), with a bounded analytic branch of \(\log\mathcal P_e\). For real \(z=t\), averaging that logarithm at \(z,-z\) cancels its odd powers. Taylor's theorem with the uniform analytic bound gives
\[
 L_e=\log|gQ|
      -\tfrac12 k^2 \Re[e^\top\Sigma_q e]+O_n(t^4),
 \qquad
 \Sigma_q=M(yy^\top)-M(y)M(y)^\top .
\]
The covariance uses the bilinear product appropriate to a complex Fourier transform. From (3), \(\|\Re\Sigma_q-\Sigma\|\le C_n\mathcal E_n\); products of two imaginary first moments cost at most the same scale. Subtracting the diagonal mean and polarizing in the indicated diagonal directions proves (1), including its noise bound.

For (2), replace \(q\) by \(q e^{-ik\omega_0\cdot y}\) and normalize by its total. Its real normalized moments retain the same accuracy as (3): multiply by \(\cos(k\omega_0\cdot y)=1+O(t^2)\); products against the imaginary part of \(q/Q\) cost \(O(t^2)\) for \(n\ge3\), and \(O(t^2\log(1/t))\) in the plane. Its imaginary normalized moments obey the same orders as in (3). Write \(m_\omega,S_\omega\) for its complex mean and covariance, \(P_\omega=I-\omega\omega^\top\). Differentiating on the unit sphere gives
\[
 \nabla_S\arg F=-k P_\omega\Re m_\omega,\qquad
 \Delta_S\arg F=(n-1)k\,\omega\cdot\Re m_\omega
                   -k^2\Im\operatorname{tr}(P_\omega S_\omega).
\]
The estimates on these bounded first and second moments prove (2). The extra phase of a translation is linear in the receiver direction, yielding the exact covariance of the estimator.

## Every harmonic moment, uniformly in its degree

With the complex full receiver column, all real solid harmonic moments of the static equilibrium charge have a deterministic error estimate simultaneously. Work about the specified center of the enclosing ball, rephasing the column by \(e^{ik\omega\cdot o}\) if needed; use \(y=x-o\). For a real spherical harmonic \(Y\) of degree \(\ell\) and \(H(y)=|y|^\ell Y(y/|y|)\), define
\[
  \widehat M_\ell(Y)=
   \Re\left[{i^\ell\,\langle F Y\rangle\over
           k^\ell a_{\ell,n}\langle F\rangle}\right],\qquad
  a_{\ell,n}={\Gamma(n/2)\over 2^\ell\Gamma(\ell+n/2)} ,
\]
where brackets are normalized receiver area. Then
\[
  \left|\widehat M_\ell(Y)-\int H\,d\rho\right|
       \le C_n(\mathcal E_n/R^2)\,R^\ell\|Y\|_\infty
                  \quad\text{for every }\ell\ge0 .
\]
Indeed averaging the plane exponential against \(Y\) gives
\(a_{\ell,n}(-ik)^\ell H(y)\,{}_0F_1(;n/2+\ell;-k^2|y|^2/4)\) by the spherical plane expansion (also by its power series and the orthogonal harmonic decomposition). The real last factor equals \(1+O_n(t^2/(n/2+\ell))\) uniformly by its series. The degree-zero instance shows \(\langle F\rangle=-gQ(1+O_n(t^2))\), so division is permissible. Equation (3) proves the bound with no degree-dependent derivative constant.

In \(n\ge3\) these moments approximate the full exterior static equilibrium potential \(p_J\) wherever \(r=|x-o|>R\). Sum the Gegenbauer expansion of \(|x-y|^{2-n}\), with \(\nu=(n-2)/2,\ \theta=(x-o)/r\). Replace each true moment of the zonal harmonic \(Y_\ell=C_\ell^\nu(\theta\cdot\,\cdot)\) by \(\widehat M_\ell(Y_\ell)\), multiplying by \(r_C^{n-2}r^{2-n-\ell}\). The resulting field has absolute error at most
\[
                 C_n t^2\,{r_C^{n-2}\over(r-R)^{n-2}} .
\]
Here \(\|C_\ell^\nu\|_\infty=C_\ell^\nu(1)\) and \(\sum C_\ell^\nu(1)s^\ell=(1-s)^{2-n}\). The same order holds when \(r_C^{n-2}\) is replaced by its calibrated amplitude estimate below. Omitting all terms above \(N\) adds at most \(C_n (r_C/r)^{n-2}\sum_{\ell>N} C_\ell^\nu(1)(R/r)^\ell\). The factors \(1/(k^\ell a_{\ell,n})\) show why unweighted noisy angular data can invalidate high-order inference despite the uniform exact-data bound. For a known relative uniform angular perturbation only a finite order should be retained with its explicit coefficient errors.

## Sharp controls on a physical sphere

Fix a three-dimensional ball of radius \(a\) centered at zero, and put \(z=ka,\ u=d\cdot\omega\). Its exact far series is \(F=(i/k)\sum_{\ell\ge0}(2\ell+1)j_\ell(z)P_\ell(u)/h_\ell^{(1)}(z)\). In \(-F/a\) the monopole starts with \(1-iz-2z^2/3\); the first degree starts with \(z^2u\) and has no imaginary term of order \(z^3\); the second degree starts with \(z^4P_2(u)/9\). All higher degrees start at order \(z^6\) or later. Thus the angular order-\(z^3\) term in the phase is \(+z^3u\), from the product of the monopole and first degree in the logarithm. The angular phase centroid and its local second-jet version equal \(-az^2d+O(az^4)\) while the static centroid is zero. For the phaseless estimator the order-\(z^4\) coefficient of \(u^2\) in the even logarithm is \(1/6-1/2=-1/3\), from the second degree and the square of the first degree. Hence \(\widehat T_{dd}-\widehat T_{ee}=(2/3)a^2z^2+O(a^2z^4)\) for any \(e\perp d\) in the test basis, although the true covariance is isotropic. The \(O(t^2)\) errors proved for these specified estimators therefore have the correct order even for a ball.

The [480-bit physical sphere check](phaseless_covariance_sphere.py) evaluates the forward, backward and transverse waves including an interval bound on all modes above degree 15. At \(ka=10^{-2}\) the parallel-minus-transverse covariance error divided by \(a^2z^2\) was \(0.6663991\); at \(ka=10^{-4}\) it was \(0.66666664\). The antipodal phase difference divided by \(2z^3\) was \(0.99990668\) and \(0.999999991\) at those frequencies, respectively. Both theoretically predicted limits were certified to within \(3z^2\) at all four tested frequencies.

## Compulsory width in a prescribed direction

Let \(r_C=({\rm cap}(J)/((n-2)|S^{n-1}|))^{1/(n-2)}\) for \(n\ge3\), and \(r_C={\rm cap}_{\log}(J)\) in the plane. One always has \(\operatorname{tr}\Sigma\ge r_C^2\), with equality for balls. In \(n\ge3\) the equilibrium potential at \(b\) is at most one, giving \(r_C^{n-2}\int |b-y|^{2-n}d\rho(y)\le1\); Jensen in \(|b-y|^2\) proves the assertion. The nonnegative planar logarithmic Green function, extended by zero on the solid, gives \(\log r_C\le\int\log|b-y|d\rho(y)\le\tfrac12\log(\operatorname{tr}\Sigma)\).

For any unit \(v\) the physical directional width \(W_J(v)=\sup_{x\in J}v\cdot x-\inf_{x\in J}v\cdot x\) therefore satisfies
\[
 {W_J(v)^2\over4}\ge v^\top\widehat T v+
      \max\{r_C^2/n,-\lambda_{\min}(\widehat T)\}-C_n\mathcal E_n .
\]
Indeed a real variable confined to an interval of length \(W\) has variance at most \(W^2/4\), and \(\Sigma\) is positive semidefinite. When absolute receiving gain is known and \(n\ge3\), one amplitude also gives \(C_J^\sharp=c_J{\rm cap}(J)\) to relative \(O_n(t^2)\). In dimension four solve \(C=C^\sharp/(1-[k^2\log(1/t)/(8\pi^2)]C^\sharp)\); its denominator stays uniformly bounded away from zero. The ensuing error in \(r_C^2\) is \(O_n(\mathcal E_n)\). Omitting \(r_C^2/n\) gives the width test purely from the relative receiver amplitudes in every dimension.

**What worked.** Pairing opposite receiver directions cancels the illumination-dependent odd Taylor coefficients of the logarithm exactly. Normalized conormal moments retain second-order real accuracy in every Newtonian dimension, which gives a phaseless measurement of shape anisotropy in physical units.

**What failed.** A common isotropic second moment disappears from angular amplitude differences. The capacity and positivity inequalities give a lower bound on that missing variance; the finite differences in (1) recover its traceless part only.

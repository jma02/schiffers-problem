# One-wave identification for high Laurent corrugations throughout an amplitude interval

Fix any compact positive frequency band, for example \(9\le k\le11\). There exist \(a>0\) and an integer \(N_0\) such that, for every even \(N\ge N_0\) and **every**
\[
                 e^{-aN}\le c<1 ,
\]
the filled analytic Jordan wall with normalized exterior map
\[
       Z(w)=w+\delta w^{-1}+\frac{c}{N}w^{-N},\qquad
       \delta=\frac{1-c}{10N^2}\exp(i\pi/\sqrt2),
       \quad |w|\ge1,                                                 \tag{1}
\]
is identified against **every** admissible planar sound-soft rival by each individual traveling plane wave in the band, in every direction. Thus the result applies at any prescribed direction, to finite libraries drawn from this family, and to rivals outside the library. Translation and simultaneous rotation preserve the assertion. Both \(a\) and \(N_0\) are qualitative. In particular the explicit range \(e^{-N^{1/3}}\le c<1\) works for every sufficiently large even \(N\). Omitting \(\delta\) gives the same uniqueness without the asymmetry conclusion; an arbitrary phase of absolute value \((1-c)/(10N^2)\) also works for uniqueness.

No wall from (1) has a Euclidean reflection or a nontrivial rotation. Its conformal center is zero, which fixes the rotational center and restricts a putative reflection axis to a line through zero. Invariance under a rotation by \(\alpha\) requires both \(2\alpha\) and \((N+1)\alpha\) to be zero modulo \(2\pi\), hence \(\alpha=0\) modulo \(2\pi\) for even \(N\). For reflection through angle \(\alpha\), comparison of normalized maps gives \(b_j=e^{2i(j+1)\alpha}\overline{b_j}\) for each Laurent coefficient. The real positive coefficient \(b_N\) gives \(\alpha\in\pi\mathbb Z/(N+1)\) in the sense \(\alpha=m\pi/(N+1)\), whereas \(b_1=\delta\) requires \(2\alpha/\pi=1/\sqrt2\) modulo an integer.

Two different limiting arguments in the earlier work required respectively an asymptotically smooth perturbation \(N^{-P}w^{-N}\), or \(c\) sufficiently close to one for the already chosen \(N\). The present interval contains fixed order-one amplitudes separated from both endpoints and superpolynomially small amplitudes, uniformly through the transition. It includes nearly singular parametrizations \(c=1-e^{-N^2}\) as well. The proof uses local nonvanishing of the native wave and a returning path for the actual wall. [Small smooth Laurent modes](../scratchpad/soft-high-laurent-return-audit.md) · [Fixed-degree near-cusp limit](../scratchpad/soft-laurent-cusp-return.md) · [Returning-path test](one-moving-arc-near-any-ellipse.md)

## Exterior estimates with no lower derivative bound

For \(|w|,|v|\ge1\), the difference of the \(w^{-N}\) terms has modulus at most \(N|w-v|\), by factoring the difference of the \(N\)-th powers of the reciprocals. Consequently \(Z\) is injective and regular throughout the closed exterior, since \(c+|\delta|<1\). The filled solid lies between the concentric disks of radii \(1\pm(c/N+|\delta|)\), by the winding number on the unit circle. Along sequences with \(c\to1\) there is no uniform lower bound for the wall derivative, since \(|Z'(1)|\le1-c+|\delta|\).

Use \(x=\log|w|\ge0\), \(\theta=\arg w\), and write \(V_N(x,\theta)=U_{D_N}(Z(e^{x+i\theta}))\) for the actual total wave. It solves
\[
   (\partial_x^2+\partial_\theta^2)V_N+P_N V_N=0,\qquad
   P_N=k^2|e^{x+i\theta}-\delta e^{-x-i\theta}
                       -c e^{-Nx-iN\theta}|^2,\qquad V_N(0,\theta)=0 .
\]
Take any sequence of parameters with \(N\to\infty\), \(k\to k_*>0\), \(d\to d_*\). The disk sandwich gives variational convergence of the exterior Dirichlet spaces to those of the disk: compactly supported free tests are eventually admissible, and weak limits vanish on its interior. Truncation with a fixed outgoing reporting circle, its Gårding bound and limiting outgoing uniqueness give convergence of the native functions locally smoothly in the fixed exterior. Thus the traces \(V_N(a,\theta)\) converge smoothly at any fixed \(a>0\). On a fixed sufficiently small strip \(0\le x\le a\), the potentials \(P_N\) are uniformly bounded, and converge to \(k_*^2 e^{2x}\) for \(x>0\). Choose \(a\) such that \((\pi/a)^2>\sup|P_N|\). The two-boundary-value strip problem is coercive after a uniformly smooth lift of the reporting trace. Standard \(H^1\) estimates, two-dimensional Sobolev embedding into all finite \(L^p\) spaces and the flat-strip Dirichlet \(W^{2,p}\) estimate for the Laplacian give a uniform \(W^{2,p}\) bound for every finite \(p\). Uniqueness on the limiting strip identifies the limit with \(V_*\), the physical disk pullback. Compact embedding therefore gives \(V_N\to V_*\) in \(C^{1,\alpha}\) for every \(\alpha<1\), including at the wall. This estimate only bounds the conformal potential from above.

We first treat every sequence with \(\ell=\log(1/c)=o(N)\). Put \(u=\ell+\log(1+\ell)+4\), \(T=(u+1)/N\), \(L=2T\), and \(A=ce^{NT}=e^5(1+\ell)\). Thus \(L\to0\) and \(A/N=O(T)\). Define \(a_N(\theta)=V_N(L,\theta)/L\), \(q(\theta)=\partial_x V_*(0,\theta)\). The integral of \(\partial_x V_N\) between \(0,L\) gives \(a_N\to q\) in the ordinary unweighted Fourier Wiener norm \(\|v\|_0=\sum|\widehat v_j|\). In detail, the means converge uniformly and are uniformly bounded in \(C^{0,\alpha}\) for any \(\alpha>1/2\); interpolation gives convergence in \(C^{0,\beta}\), \(1/2<\beta<\alpha\). Hölder control bounds the dyadic \(L^2\) Fourier blocks by \(O(2^{-\beta j})\), and Cauchy–Schwarz costs \(O(2^{j/2})\) to sum the absolute Fourier coefficients in each block.

## Stability to the necessary inward depth

Write \(\|v\|_b=\sum|\widehat v_j|e^{|j|b}\). On the exterior strip \(0\le x\le L\) take width \(b(x)=T-x/2\); on the inward strip \(x=-r\), \(0\le r\le T\), take \(b_-(r)=T-r\). Multiplication is bounded in every such norm. The Fourier support of \(P_N\) has low modes \(0,\pm2\) and high shifts \(\pm(N+1),\pm(N-1)\). The product of the two high Laurent factors is angularly constant. On the exterior strip the low terms including \(k^2c^2 e^{-2Nx}\) are bounded uniformly. Each weighted high shift is at most \(CAe^{-Nx/2}\), since it arises from \(c e^{-Nx}\) times a bounded low factor, with weight at most \(e^{(N+1)(T-x/2)}\). In particular
\[
    \int_0^L \|P_N(x)\|_{b(x)}\,dx \ \le\ C(L+A/N)=O(T).          \tag{2}
\]

The harmonic lift with data \(0,La_N\) has weighted sup norm at most \(L\|a_N\|_0\), since its multiplier \(\sinh(|j|x)/\sinh(|j|L)\le e^{-|j|(L-x)}\). The Dirichlet Green kernel for \(-\partial_x^2+j^2\) is bounded by \(C L e^{-|j||x-y|/2}\), including \(j=0\). Since \(b\) is \(1/2\)-Lipschitz, the exponential pays the transfer of weight. Equation (2) bounds the Green operator times the potential by \(CL\int_0^L\|P_N\|_b=O(T^2)\) in weighted sup norm. This is a contraction and uniqueness identifies its solution with the physical pullback. At the outer wall its derivative has the form
\[
 q_N:=\partial_xV_N(0)=m_L(D_\theta)a_N+e_N,\qquad
 m_L(j)=|j|L/\sinh(|j|L),\quad m_L(0)=1,\qquad
 \|e_N\|_T\le C L(L+A/N)=O(T^2).
\]
The derivative kernel is bounded by \(e^{-|j|y}\), and the exterior solution has weighted norm \(O(L)\). The multiplier \(m_L(j)e^{T|j|}\) is uniformly bounded since \(L=2T\), and tends to one at fixed \(j\). It follows by summable tails that \(\|q_N\|_T\le C\), with the weighted Fourier coefficients uniformly summable in the tails along the sequence.

On the inward portion the zero-wall Cauchy problem has principal solution \(-r[\sinh(r|D_\theta|)/(r|D_\theta|)]q_N\). For output Fourier mode \(j\), the Volterra kernel is bounded by \(\min(r-y,1/|j|)e^{(r-y)|j|}\), with the usual \(j=0\) limit. In the norm \(\sup_{r>0}\|V_N(-r)\|_{T-r}/r\), the input contributes \(y/r\le1\). After applying the exponential kernel bound, a shift from input \(j'\) to output \(j\) costs weight \(e^{(T-y)(|j|-|j'|)}\). Split the potential as follows.

* Low shifts \(0,\pm2\), excluding the high-factor square, have uniformly bounded weighted amplitudes and Volterra norm \(O(T^2)\).
* The high-factor square is diagonal, of size \(k^2A^2e^{-2N(T-y)}\). Integration against \(r-y\) gives at most \(CA^2/N^2\).
* For a shift by \(\pm(N\pm1)\), the weighted amplitude is at most \(CA\) for all \(y\). At outputs \(|j|\ge N/3\) the remaining kernel is at most \(3/N\), giving \(CAT/N\).
* At outputs \(|j|<N/3\) from a high shift we have \(|j'|>|j|\). No width amplification is needed. The raw coefficient is at most \(CAe^{-N(T-y)}\), and integration against \(r-y\) gives \(CA/N^2\).

There are a fixed number of shifts. Summation in the weighted Fourier norm therefore bounds the whole operator by \(C(T^2+A^2/N^2+AT/N+A/N^2)=O(T^2)\). The solution exists by contraction and, after division by \(r\), differs from its principal solution by \(O(T^2)\). Positive spare width for \(r<T\) permits termwise angular differentiation locally and the Volterra equation yields the two radial derivatives. It solves the elliptic equation with analytic coefficients and hence is real analytic there. At \(r=0\) its value and first radial derivative match the native exterior solution, so the joined weak elliptic solution is analytic across the wall as well. In particular,
\[
     \sup_{0<r\le u/N}\sup_\theta
          |V_N(-r,\theta)/(-r)-q(\theta)|\longrightarrow0.           \tag{3}
\]
Indeed the principal multiplier after \(m_L\) is bounded uniformly for \(r<T\) and tends to one on each fixed Fourier mode. Combine the \(\ell^1\) convergence of \(a_N\) with the error estimates. The proof of (3) does not use angular derivatives of the physical wall or a common inward analytic strip of fixed depth.

## A ray outside the physical wall

Choose a disk-wall angle \(\theta_*\) with \(q(\theta_*)\ne0\). Such an angle exists by boundary Cauchy uniqueness for the native traveling plane. Select \(\theta_N\to\theta_*\) with \((N+1)\theta_N=\beta\bmod2\pi\), \(\beta=\pi/3\), using the period \(2\pi/(N+1)\). Equation (3) shows that this entire ray is nonzero for \(0<r\le u/N\). Put \(X=Nr\). In physical coordinates rotated by \(-\theta_N\) its image is
\[
 e^{-X/N}+\delta e^{X/N-2i\theta_N}+(c/N)e^{X-i\beta},
                 \qquad 0\le X\le u .
\]
The derivative of the conformal map does not vanish there, since, without the \(\delta\) term, the modulus of the scaled logarithmic derivative is at least \(e^{-X/N}\sin\beta\), whereas the omitted term has modulus \(O(N^{-2})\). The regular conformal map near the wall sends the starting radial segment strictly inward. At \(X=u\) the real part is at least
\[
      1-u/N-|\delta|e^{u/N}+\frac{e^4(1+\ell)}{2N}
                     >1+c/N+|\delta|
\]
for every large \(N\), uniformly, since \(u\le2\ell+4\). The endpoint is therefore strictly outside the whole candidate. A strictly buried matching rival would continue the same native field along this path until hitting either its own wall or the first return to the host wall. On either wall the rival field is zero, contrary to (3). This proves strict-burial exclusion.

Finally, the exterior nonzero set of the disk is connected at every positive real frequency and every traveling illumination. Filled-Hausdorff disk convergence, physical field convergence and the uniform positive Faber–Krahn area required by a bounded discrepancy chamber exclude any protruding rival along the sequence. Same-side wall contact of a contained rival identifies the connected true wall. Hence every remaining distinct rival would be strictly buried, already excluded above. If no common \(a>0,N_0\) existed, there would be counterexamples with \(N_j\ge j\) and \(\log(1/c_j)\le N_j/j\). Their wave parameters have a convergent subsequence and the preceding sublinear-depth proof excludes that sequence. This proves the asserted fixed exponential threshold. [Disk exterior angular fibers](../scratchpad/soft-disk-angular-fibers.md) · [Exterior chamber and contact argument](near-disk-rival-limits.md)

**What worked.** Univalence and the fixed exterior conformal strip give compactness even as the minimum chart derivative tends to zero. The analytic depth required for a return shrinks with \(N\); at that depth the quadratic potential still has vanishing strip-resolvent norm. A single off-crest ray avoids critical points and returns to the exterior. The \(w^{-1}\) term breaks all rigid symmetries without disturbing either margin.

**What failed.** Uncontrolled filled-Hausdorff convergence alone does not justify inward Cauchy continuation on this ray. Taking a supremum of the weighted potential before its Fourier shifts propagate would only give a vanishing error for \(\log(1/c)=o(\sqrt N)\); separating high outputs, low outputs and the diagonal restores the larger range. This proof supplies neither numerical threshold constants nor uniqueness for every unmodified moderately corrugated low-degree Laurent wall.

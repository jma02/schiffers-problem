# When the intensities of two continued physical fields agree

Fix one prescribed unit traveling plane \(e^{ikd\cdot x}\), \(k>0\), and a nonempty bounded sound-soft solid with connected exterior in \(\mathbb R^n\). Write \(U\) for its physical total field or any of its regular continuations along real spatial paths. If a local complex solution \(V\) of the same Helmholtz equation satisfies \(|V|=|U|\) on a nonempty open set, then on that set
\[
                 V=e^{i\alpha}U\quad\hbox{or}\quad
                 V=e^{i\alpha}\overline U
\]
on each connected component, for a constant \(\alpha\). The solution \(V\) need not initially have any continuation to infinity or satisfy a prescribed radiation condition. The planar theorem and the continuation of a field along a path of its intensity were established earlier. We prove the assertion for every \(n\ge3\) by recovering the far-field phase direction from the curvature of the outgoing wave. [Planar modulus theorem](../../Schiffer_Ansh/scratchpad/pocket-product-rigidity.md) · [Continuation by positive derivative sums](../../Schiffer_Ansh/scratchpad/intensity-continuation-holonomy.md)

## Extending the comparison to the far exterior

For a Helmholtz field \(v\), iteration of the product rule gives
\[
 (k^2+\tfrac12\Delta)^j |v|^2
     =\sum_{i_1,\ldots,i_j=1}^n
                         |\partial_{i_1}\cdots\partial_{i_j}v|^2 .
\]
On a compact subpatch of a real analytic intensity continuation, Cauchy estimates bound the positive sum by \(C^{2j+2}(2j)!\), with dimensional factors absorbed in \(C\). Each Taylor coefficient of the field therefore has the uniform analytic derivative bound \(C_1^{j+1}j!\). This gives the field a uniform continuation radius when advancing along any compact path covered by such subpatches. On each continuation the intensity agrees by real analyticity. In particular \(V\) can travel backwards with the given continuation of \(U\), then along any path in the ordinary physical far exterior. For \(n\ge3\) the exterior of a ball is simply connected. The monodromy theorem therefore gives a single-valued \(V\) throughout that exterior. Increase the ball until \(R=|U|=|V|>1/2\). Write \(V=R e^{i\psi}\) there with a single real phase, and put \(f=\log R\) and \(p=(n-1)/2\).

The far-field expansion and its Cartesian derivatives of every fixed order give \(f=O(r^{-p})\) with the same bounds on its derivatives. All derivatives of \(V\) are uniformly bounded on a smaller far exterior by local interior estimates, since \(V\) is bounded. Thus all positive-order derivatives of \(\psi\) are bounded, using \(\nabla\psi=\operatorname{Im}(\nabla V/V)\). The polar form of its equation gives
\[
       \operatorname{div}(R^2\nabla\psi)=0,\qquad
       |\nabla\psi|^2=k^2+\Delta f+|\nabla f|^2.                    \tag{1}
\]

## The phase has one limiting gradient

There is a constant vector \(a\) such that, for every fixed \(j\ge0\),
\[
      |D^j(\nabla\psi-a)|=O_j\big(r^{-p}\log r\big).               \tag{2}
\]
Choose a smooth exterior cutoff \(\chi\), zero near the ball and equal to one far away. Set \(F=\chi(1-R^2)\nabla\psi\). Its derivatives of every fixed order are \(O(r^{-p})\), and (1) gives \(\Delta(\chi\psi)=\operatorname{div}F+g\) with \(g\) smooth and compactly supported. For \(\Delta\Gamma=\delta_0\) form
\[
 w(x)=(\Gamma*g)(x)+
  \int [\nabla\Gamma(x-y)-{\bf1}_{|y|>1}\nabla\Gamma(-y)]\cdot F(y)\,dy .
\]
The subtraction makes the far tail absolutely convergent, by the \(O(|x||y|^{-n})\) difference for \(|y|>2|x|\). This tail is \(O(r^{1-p})\). On \(|y|\le2r\), the unsubtracted kernel term is \(O(r^{1-p})\), by splitting at \(|x-y|=r/2\). The subtraction term is \(O(1+\log r)\) since \(p\ge1\). Thus \(w=O(1+\log r)\). Its distributional Laplacian is \(\operatorname{div}F+g\). The phase \(\chi\psi\) has at most linear growth, by integrating its bounded far gradient on radial paths from a fixed sphere. The entire harmonic function \(\chi\psi-w\) is affine.

For the gradient of \(w\), the Hessian of \(\Gamma\) has a constant point-mass term and a homogeneous principal-value kernel of degree \(-n\) with zero spherical mean. On \(|x-y|<1\), subtract \(F(x)\) in this latter kernel and use the local bound on \(\nabla F\). On \(1\le|x-y|\le r/2\) the absolute integral is \(O(r^{-p}\log r)\). On \(|x-y|>r/2,\ |y|\le2r\), bound the kernel by \(C r^{-n}\) and integrate \(\langle y\rangle^{-p}\). For \(|y|>2r\), integrate \(C|y|^{-n-p}\). Both contributions are \(O(r^{-p})\). The compact-source gradient is \(O(r^{1-n})\). For any additional derivatives integrate by parts to use the same kernel on the corresponding derivative of \(F\); the boundary term at infinity vanishes by the decay of the kernel and of \(F\) and its derivatives. This proves (2) without a boundedness assertion for singular integrals on \(L^\infty\).

## Which directions can occur?

Equation (1) gives \(|a|=k\). Write \(e=\nabla\psi-a\). The eikonal equation says \(\Delta f=2a\cdot e+O(r^{-2p}\log^2r)\), with the same error bound after two derivatives by (2). The divergence equation gives \(\Delta\psi=-2a\cdot\nabla f+O(r^{-2p}\log r)\), also after a derivative. Taking a Laplacian in the first identity and substituting the second yields
\[
      [\Delta^2+4(a\cdot\nabla)^2]f=O(r^{-2p}\log^2r).            \tag{3}
\]
For \(x=r\xi\), let \(A(\xi)\) be the original outgoing far pattern. Its spherical expansion gives
\[
 f(x)=r^{-p}\operatorname{Re}\!\left[A(\xi)e^{ik(r-d\cdot x)}\right]
                 +O(r^{-2p}+r^{-p-1}).
\]
The same errors hold for each Cartesian derivative through order four if the leading expression is differentiated. This follows by differentiating the outgoing layer expansion outside any enclosing sphere and expanding the logarithm of the modulus about the unit plane. At leading order each derivative of its complex oscillation contributes \(i h\) with \(h=k(\xi-d)\). On every ray with \(A(\xi)\ne0\) and \(\xi\ne d\) choose arbitrarily large radii at which the oscillation has real part \(|A(\xi)|\). Equation (3) forces \(|h|^4-4(a\cdot h)^2=0\). Since \(|h|^2=-2kd\cdot h\), either \((a-kd)\cdot(\xi-d)=0\) or \((a+kd)\cdot(\xi-d)=0\). The nonzero physical far pattern is nonvanishing on an open patch: zero scattering would leave the incident plane unable to satisfy the soft wall trace. Two proper hyperplanes cannot cover a spherical patch. It follows that \(a=\varepsilon kd\) for one \(\varepsilon\in\{+1,-1\}\).

Write \(U=Re^{i\theta}\) on the far exterior, using the branch \(\theta=kd\cdot x+\arg(e^{-ikd\cdot x}U)\) with small correction. Hence \(\nabla\theta=kd+O(r^{-p})\). Put \(\eta=\psi-\varepsilon\theta\). Both eikonal equations have identical right sides, so
\[
 b\cdot\nabla\eta=0,\qquad
 b=\varepsilon\nabla\psi+\nabla\theta=2kd+O(r^{-p}\log r).
\]
Since \(\nabla\eta=O(r^{-p}\log r)\), we get \(|d\cdot\nabla\eta|\le C r^{-2p}\log^2 r\). This is integrable on forward parallel rays when \(n\ge3\). On a ray \(x=td+y,\ y\perp d\), the phase difference tends to a finite limit. All these limits are the same since \(\nabla\eta\to0\) on the line segment joining any two fixed offsets at height \(t\). Convergence is uniform in the offset: for \(t\) large the tail integral is bounded by \(C\int_t^\infty s^{-2p}\log^2s\,ds\), uniformly since \(|sd+y|\ge s\). Every forward integral curve of \(b\) starting in a sufficiently far forward half-space stays there and goes to infinite height, by boundedness of \(b\) and \(b\cdot d\ge k\). The constant value of \(\eta\) on that curve must equal this same limit. Hence the two fields agree up to constant phase or conjugation on the half-space. Analytic continuation backwards along the original common path gives the assertion on the starting patch.

## An unknown additive intensity offset

In dimensions \(n\ge3\) one can allow two unknown real calibration constants. If
\[
                    |V|^2=s_0 |U|^2+t_0,\qquad s_0\ne0,           \tag{4}
\]
on an open patch, necessarily \(t_0=0,\ s_0>0\), and \(V\) equals \(\sqrt{s_0}\) times one of the two phase choices above. The argument uses the original incident plane and the nonzero scattered wave.

The positive-jet continuation works as before because the right side of (4) continues analytically along the path of \(U\). It must be nonnegative on the far exterior. Its limit \(s_0+t_0\) there is strictly positive: a zero limit would give both signs along a ray with nonzero scattered far field, through the leading interference oscillation. Divide the intensity by this limit and denote the rescaled solution again by \(V\). Put \(s=s_0/(s_0+t_0)\). Now \(|V|^2=1+s(|U|^2-1)\). Its log amplitude has the same leading oscillation as \(f\), multiplied by \(s\ne0\), with the same differentiated errors. Consequently (1)–(3), applied with this new log amplitude, identify the limiting phase gradient as \(\pm kd\). Conjugate \(V\) if necessary to select \(+kd\).

Write \(P=e^{ikd\cdot x}\), \(w=U-P\), and use the exact Helmholtz comparison \(U_*=P+s w=R_*e^{i\theta_*}\) on the far exterior. The identity
\[
                      |V|^2-|U_*|^2=s(1-s)|w|^2
\]
has a nonoscillating right side: \(e^{-ikr}w\) is \(r^{-p}\) times a classical symbol in \(1/r\) with smooth angular coefficients. In particular \(\partial^\beta |w|^2=O_\beta(r^{-2p-|\beta|})\) through order two. Expanding \(\tfrac12\log(1+s(1-s)|w|^2/|U_*|^2)\) gives \(\log|V|-\log R_*=\tfrac12s(1-s)|w|^2+O(r^{-3p})\), with the latter bound through two derivatives. The eikonal equations therefore imply
\[
 |\nabla\psi|^2-|\nabla\theta_*|^2=O(r^{-2p-2}+r^{-3p}).
\]
For \(\eta=\psi-\theta_*\), \(b=\nabla\psi+\nabla\theta_*\), we again have \(\nabla\eta,\ b-2kd=O(r^{-p}\log r)\). Hence \(|d\cdot\nabla\eta|=O(r^{-2p}\log^2r)\). The parallel-ray argument now gives two constants at the positive and negative ends, independent of the fixed transverse offset \(y\). They are equal: integrate this derivative on the entire line at offset \(y\) and let \(|y|\to\infty\), at cost \(O(|y|^{1-2p}\log^2|y|)\). In fact \(\eta\to\alpha\) uniformly at spatial infinity. From any large \(x\), take the \(d\)-parallel ray of sign \(\sigma\) with \(\sigma x\cdot d\ge0\). Its distance to the origin is at least \((|x|+t)/\sqrt2\) at arclength \(t\), which gives a uniform integrable tail.

To get the decay rate, instead flow along \(\sigma b\) with this sign. Once \(|b-2kd|\le k/4\) the trajectory from sufficiently large \(x\) stays at radius at least \((|x|+2kt)/\sqrt2-kt/4\); the comparison with the straight ray holds up to any first exit and therefore for all \(t\). Along the trajectory integrate \(|b\cdot\nabla\eta|=O(r^{-2p-2}+r^{-3p})\) to its common limit. Uniformly in direction,
\[
             |\eta-\alpha|=O(r^{-2p-1}+r^{1-3p})=o(r^{-p}).
\]
The amplitude difference is \(O(r^{-2p})\). Thus \(V-e^{i\alpha}U_*=o(r^{-p})\) on full large spheres. A Helmholtz solution in the exterior with such uniform decay vanishes: each spherical harmonic coefficient has incoming and outgoing radial asymptotic coefficients, and their leading two oscillations cannot be \(o(1)\) after multiplication by \(r^p\) unless both coefficients are zero. Consequently \(s(1-s)|w|^2=0\). The scattered wave is nonzero and \(s\ne0\), proving \(s=1\), as claimed.

In particular, if on a bounded pocket the real phase planes of two actual fields span at least three dimensions, the three functions \(1,|U_1|^2,|U_2|^2\) are linearly independent on every ball in the pocket for \(n\ge3\). Neither single intensity can be constant on a ball, since it continues back to its own nonzero far-field interference. Every such ball therefore contains three points whose calibrated intensity pairs are noncollinear. This excludes agreement of those scalar readings even after fitting a gain and an additive background.

## Analytic intensity calibrations

The same conclusion holds, for \(n\ge3\), for any nonconstant real analytic calibration \(|V|^2=H(|U|^2)\), provided \(H\) is analytic on a connected real interval containing \(1\) and all the intensity values encountered on the continuation path and in the far exterior. Necessarily \(H(t)=H(1)t\) on this interval with \(H(1)>0\). We first treat the case \(H(1)>0,\ H'(1)\ne0\). Divide \(V\) by \(\sqrt{H(1)}\) and \(H\) by \(H(1)\). Write \(s=H'(1)\) after this normalization. The positive-jet continuation, phase-gradient estimate and direction test still apply since the leading oscillatory term in \(\log|V|\) is multiplied by \(s\ne0\). Conjugate \(V\) if necessary, use \(U_*=P+s w\) again, and define \(\eta,b\) as in the preceding section.

The log-amplitude difference and its first two derivatives are now \(O(r^{-2p})\). Thus \(b\cdot\nabla\eta=O(r^{-2p})\), and the forward and backward parallel-ray argument gives a common uniform phase limit \(\alpha\). Integration along the same escaping \(\sigma b\) curves gives \(\eta-\alpha=O(r^{1-2p})\). For \(n\ge4\) this is \(o(r^{-p})\), which again proves \(V=e^{i\alpha}U_*\).

For \(n=3\), we have \(p=1\) and uniform \(O(r^{-1})\) suffices once we improve this to \(o(r^{-1})\) on every fixed ray except the two axial rays. Put \(\phi=k(r-d\cdot x)\). Taylor expansion to second order gives
\[
 b\cdot\nabla\eta=r^{-2}\operatorname{Re}\!\left[B(\xi)e^{2i\phi}\right]+O(r^{-3})
\]
for smooth \(B\). Indeed \(\log|V|-\log R_*\), up to an \(O(r^{-3})\) remainder through two derivatives, is a linear combination of \(|w|^2\) and \(\operatorname{Re}[(\bar P w)^2]\). The eikonal difference takes their Laplacian, plus gradient products of order \(O(r^{-3})\). The Laplacian of the first term is \(O(r^{-4})\); only the doubled oscillation contributes to order \(r^{-2}\).

Start the escaping trajectory \(z(t)\) at \(r\xi_0\) with fixed \(\xi_0\ne\pm d\). For fixed \(M>1\) and \(0\le t\le Mr\), it stays within \(O_M(\log r)\) of its straight comparison ray since \(|b-2kd|=O(|z|^{-1}\log|z|)\). Its transverse coordinate therefore stays at least \(c(\xi_0)r\) from the \(d\)-axis for large \(r\), and its radius is at most \(C_M r\). The derivative of \(2\phi(z(t))\) is bounded away from zero there by \(\nabla\phi=k(\xi-d)\), while its second derivative is \(O_M(r^{-1}\log r)\) by (2). The amplitude \(|z|^{-2} B(z/|z|)\) has time derivative \(O(r^{-3})\). One integration by parts hence bounds the integral up to \(Mr\), including the Taylor remainder, by \(O_{M,\xi_0}(r^{-2}\log r)\). The rest is bounded by \(C/[(1+M)r]\), uniformly, by \(|z(t)|\ge c(r+t)\). First take \(r\to\infty\), then \(M\to\infty\). This proves \(r(\eta(r\xi_0)-\alpha)\to0\) on the stated rays. The uniform \(O(r^{-1})\) bound permits dominated convergence for every spherical harmonic coefficient of \(V-e^{i\alpha}U_*\). The radial uniqueness argument above again forces this solution to vanish.

It remains to identify \(s\). Set \(I=|U|^2-1\). The exact comparison and Taylor's formula give
\[
 (s^2-s)|w|^2=\tfrac12 H''(1)I^2+O(|I|^3).
\]
On a ray with \(A(\xi)\ne0\) and \(\xi\ne d\), choose arbitrarily large radii where \(\operatorname{Re}(A(\xi)e^{i\phi})=0\). There \(I=o(r^{-p})\), whereas \(r^{2p}|w|^2\to|A(\xi)|^2>0\). Hence \(s=1\). The nonconstant physical intensity takes an interval of values, giving \(H(t)=t\) throughout the connected calibration interval by analyticity. Undo the normalization to obtain the claim.

To check that the other Taylor orders cannot occur, first note that \(H(1)\ge0\) by intensity continuation. If \(H(1)=0\), the oscillations around \(1\) and nonnegativity force an even order \(m\ge2\) with positive coefficient. Choose a backward direction with \(A(\xi)\ne0\) and \(|h|>k\), \(h=k(\xi-d)\). Such a direction exists since the nonzero far pattern is real analytic. At arbitrarily large constructive-interference radii on this ray, the leading term of \((k^2+\tfrac12\Delta)H(1+I)\) equals its positive leading intensity times \(k^2-m|h|^2/2<0\). Indeed the leading profile of \(I\) is \(2r^{-p}|A|\cos\phi_0\) with local gradient of the phase \(h\); the profile \(\cos^m\phi_0\) has second derivative \(-m\) at its maximum. All differentiated remainders are of smaller order. This contradicts the first positive derivative sum.

Suppose \(H(1)>0\), normalize it to one and let \(m\ge2\) be the order of \(H(1+I)-1\). For \(m=2\), the first log-amplitude term is a nonzero constant times \(I^2\), of order \(r^{-2p}\) with all fixed derivatives. The proof of (2) applies with decay exponent \(2p=n-1<n\); its compact-source gradient has exactly this order. Hence \(\nabla\psi-a=O(r^{-2p}\log r)\) through fixed derivatives, \(|a|=k\), and (3) holds with error \(O(r^{-4p}\log^2 r)\). In the leading term of \(I^2\), the constant angular-amplitude part differentiates to smaller order, leaving the doubled oscillation with nonzero amplitude on the far-field patch. The symbol test now gives \(|2h|^4=4(a\cdot2h)^2\), forcing \(a=\pm2kd\) by the same two-hyperplane argument. This contradicts \(|a|=k\).

For \(m\ge3\), (2) at its original exponent supplies \(\nabla\psi-a=O(r^{-p}\log r)\), \(|a|=k\). Compare to the exact plane with gradient \(a\). For \(\eta=\psi-a\cdot x,\ b=\nabla\psi+a\), the eikonal difference is \(b\cdot\nabla\eta=O(r^{-3p})\). The parallel-ray and escaping-trajectory arguments along \(a/k\) apply unchanged, giving one limit and then \(\eta-\alpha=O(r^{1-3p})=o(r^{-p})\) uniformly. The modulus differs from one by \(O(r^{-3p})\), so exterior radial uniqueness makes \(V\) exactly this plane times a constant phase. It would have constant intensity throughout the far exterior, contradicting nonconstancy of \(H\) on the interval of physical intensities there.

## Consequence for the last pair

On any common-fluid pocket of two actual candidates, intensity agreement on one open ball now forces equality of their entire real two-dimensional phase spaces there in every dimension. The converse in this sentence needs an orthogonal phase change to ensure equal intensities. Whenever their two planes have dimension at least three in combination, every ball in that pocket therefore contains points of unequal intensity. The difference is real analytic and is nonzero almost everywhere there. For example the condition follows from the source-collar rank test, or from an exit patch where one candidate's field is nonzero on the other wall. In a pocket with equal intensity both fields vanish on all fluid-accessible boundary exits, so each nonzero chamber inside the pocket stays there for both owners. [Trapped-pocket exit planes](111-crossing-determinations.md) · [Source-collar lower bound](340-pair.md)

For two actual candidates with the prescribed plane, the exterior comparison in every \(n\ge2\) gives more. Local functional dependence of their two intensities on a single open patch in the unbounded common exterior already determines the full complex far-field column. This includes an unknown injective detector response for each candidate. [Exterior intensity contours](341-intensity-contours.md)

In a bounded pocket a return path can change the phase basis. The theorem applies whenever the two intensities actually agree there. The common original far-field datum alone gives their equality only on the unbounded joint exterior, and leaves the possible last pair unresolved.

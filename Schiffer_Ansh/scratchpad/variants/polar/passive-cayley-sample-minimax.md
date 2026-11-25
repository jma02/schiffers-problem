# Sampling a passive shell at bounded strengths

Fix one incident traveling plane wave, a positive real wavenumber, an outer smooth sound-soft obstacle \(D\) and a smooth strictly positive function \(q\) on its wall. A second sound-soft obstacle \(K\) is strictly inside \(D\). Write \(F_s\) for its far field with the passive interaction \(-isq\,\delta_{\partial D}\). The same incident wave produces the uncoated far fields \(F_K\) and \(F_D\). The calculations use only the prescribed strengths \(s_j\) to form the weights.

## A uniform sum at distinct bounded strengths

The weighted outgoing Green trace \(A\) on the outer wall satisfies \(\Im A\ge0\). Let \(Z\) send weighted exterior Dirichlet trace there to the outgoing far field, and set \(v=q^{-1/2}\partial_\nu U_D\), with the normal directed out of \(D\). The physical identity
\[
  F_s-F_D=ZA(I-isA)^{-1}v
\]
also holds at shell eigenfrequencies. Both \(Z\) and \(v\) are independent of \(K\). See [the factorization proof](../../born-summability-output-factor-audit.md) and [the passive energy identities](../../soft-passive-shell-single-column-and-hidden-screen.md).

Take pairwise distinct \(s_1,\ldots,s_N>0\), let \(S=\sum s_j\), and put
\[
 c_j={s_j\over S}\prod_{\ell\ne j}{s_j+s_\ell\over s_j-s_\ell},\qquad
 H(z)={1\over2iS}\left[\prod_j{1+is_jz\over1-is_jz}-1\right].
\]
The residues at the simple poles and the value at zero give
\(H(z)=\sum_j c_j z/(1-is_jz)\). Differentiation at zero gives \(\sum c_j=1\).
Each Cayley transform \((I+is_jA)(I-is_jA)^{-1}\) is a contraction by expansion of squared norms. Their product is a contraction even when \(A\) is nonnormal. Consequently for every fixed Sobolev order \(\ell\ge0\),
\[
 \left\|\sum_{j=1}^N c_j F_{s_j}-F_D\right\|_{H^\ell(S^{n-1})}
 =\|Z H(A)v\|_{H^\ell}\le{\|Z\|_{L^2\to H^\ell}\|v\|_{L^2}\over S}.
\]
There is no inner-geometric constant. In particular any fixed interval \([s_0,s_1]\Subset(0,\infty)\) permits an \(O(N^{-1})\) deterministic endpoint rule. The exterior solution and \(v\) are uniformly bounded over compact positive frequency bands and incidence directions for fixed \(D,q\). Some of these weights are large, so the triangle inequality amplifies measurement errors by \(\sum|c_j|\).

## A minimax experiment on the real line

For distinct \(\sigma_j>0\), complex \(d_j\), and \(\sum d_j=1\),
\[
 \inf_d\ \sup_{x\in\mathbb R}
 \left|\sum_j{d_jx\over1-i\sigma_j x}\right|
 ={1\over\sum_j\sigma_j}.
\]
The Cayley rule above attains the bound. To prove optimality set \(D_\sigma=\prod_j(1-i\sigma_jx)\), \(\Phi=\sum_j\arctan(\sigma_jx)\), and \(S_\sigma=\sum_j\sigma_j\). Write the rational function as \(P/D_\sigma\). Its polynomial numerator has degree at most \(N\), \(P(0)=0\) and \(P'(0)=1\). The extremal numerator is the real polynomial
\[
 P_*(x)= {\Im\prod_j(1+i\sigma_jx)\over S_\sigma}
       = {|D_\sigma(x)|\sin\Phi(x)\over S_\sigma}.
\]
Assume the supremum were strictly smaller. At consecutive points with \(\Phi\in\pi(\frac12+\mathbb Z)\), the real polynomial \(\Re P-P_*\) then has strictly alternating signs. For even \(N\) there are \(N\) finite points. For odd \(N\) include the two endpoint phases \(\pm N\pi/2\), approximating them by sufficiently large finite opposite arguments using the strict supremum gap, to obtain \(N+1\) points. In the central interval the polynomial has at least a double zero at zero. The opposite endpoint signs require total root multiplicity there at least three. Every other alternation interval contains a zero. This exceeds degree \(N\) in either parity. The identically zero polynomial already violates the assumed strict bound.

## Optimal order for actual one-plane-wave far fields

Take \(D=B_a\), \(K=B_b\), \(0<b<a\), \(q=1\), in three dimensions with \(ka>\pi\) and far convention \(e^{ikr}F/r\). The spherical mean of the measured physical difference is
\[
 \fint_{S^2}(F_s-F_D)\,d\omega
 = e^{-2ika}{\alpha_b\over1-is\alpha_b},\qquad
 \alpha_b={e^{ik(a-b)}\sin k(a-b)\over k}.
\]
Indeed on the constant mode the layer has successive radial pieces proportional to \(\sin k(r-b)/r\) and \(e^{ikr}/r\). The unit jump of normal derivative gives its trace \(\alpha_b\). The outer trace-to-far multiplier is \(a e^{-ika}\), while the mean incident conormal at the outer soft ball is \(e^{-ika}/a\). [Radial derivation](../../born-summability-output-factor-audit.md)

Set \(x=\tan(k(a-b))/k\). As \(b\) varies this covers the whole real line, and \(\alpha_b=x/(1-ikx)\), with the continuous value at the poles of the tangent. Therefore the exact *physical* minimax spherical-mean error is
\[
 \inf_{\sum d_j=1}\ \sup_{0<b<a}
  \left|\fint_{S^2}\left(\sum_j d_j F_{s_j}-F_D\right)d\omega\right|
 ={1\over Nk+\sum_j s_j}.
\]
The optimal weights for this last rule use \(\sigma_j=k+s_j\). For bounded strengths no fixed affine weights can improve the order \(N^{-1}\) even for concentric analytic balls. It is the physical optical identity that shifts the poles from \(s_j\) to \(k+s_j\).

## Sharpness for finite Taylor–Born sums with no passive samples

In the same physical spheres consider the first \(N\) zero-coupling Taylor coefficients \(b_j\) for a surface interaction \(t\,\delta_\Gamma\). The \(j\)-th spherical-mean coefficient is \(e^{-2ika}(-1)^j\alpha_b^{j+1}\), as follows by expanding \(\alpha_b/(1+t\alpha_b)\) at zero. Thus the error in any scalar linear combination of \(b_1,\ldots,b_N\) used to approximate the endpoint change \(F_D-F_K\) has the spherical mean \(e^{-2ika}P(\alpha_b)\), where \(P(0)=0,\ P'(0)=1,\ \deg P\le N+1\). Conversely every such polynomial occurs.

The exact minimax error over the concentric family for these scalar linear rules is
\[
 {1\over k(N+1)} .
\]
Indeed \(\alpha_b=(w-1)/(2ik)\), \(w=e^{2ik(a-b)}\), covers the whole boundary circle. Put \(n=N+1\) and \(Q(w)=2ikP((w-1)/(2ik))\). Then \(Q(1)=0,\ Q'(1)=1\). The real trigonometric polynomial \(T(\theta)=\Im[e^{-in\theta}Q(e^{2i\theta})]\) has degree at most \(n\), with \(T(0)=0,\ T'(0)=2\). Hence \(\sup|Q|\ge2/n\). One direct proof compares \(T\) to \(2\sin(n\theta)/n\). If \(\sup|Q|<2/n\), the difference has alternating strict signs at its \(2n\) cyclic extrema. In the interval around zero the opposite signs and enforced double zero require at least three roots counted with multiplicity, exceeding the \(2n\) possible trigonometric roots in a full period. Equality is attained by \(Q(w)=(w^n-1)/n\).

The class-uniform \(O(N^{-1})\) Taylor endpoint theorem for star-shaped obstacles is therefore sharp in degree among scalar linear Born summation rules. The example is at a single fixed positive frequency and its inner radii may be confined to a compact interval strictly inside \(0<b<a\) of length \(\pi/k\). [Uniform Taylor–Born upper estimate](../../born-summability-output-factor-audit.md)

There is also a sharp uncertainty scale for these Taylor coefficients. Normalize the \(j\)-th mean by \(k^{j+1}\) and the estimated endpoint mean by \(k\). Allow independent complex error at most \(\eta\in(0,1)\) per normalized coefficient. Put \(y=k\alpha_b\), so the physical circle bounds the disk of center \(i/2\) and radius \(1/2\). For every finite-degree choice of normalized weights the error has the form
\[
 B=\sup_{\text{physical circle}}|P(y)|+\eta M,\qquad
 P(y)=y+\sum_{j=1}^N a_j y^{j+1},\quad M=\sum |a_j|.
\]
The known signs and unit far phase have been absorbed into the weights. On \(|y-i/4|\le1/4\), the maximum principle gives \(|P|\le B\). On \(|y-i/4|\le1/2\), \(|P|\le1+M\le 2B/\eta\), since evaluation at \(y=i\) gives \(1\le \sup|P|+M\). By three circles in this last annulus, \(|P|\le eB\) on the circle \(|y|=r=\log(2)/(4\log(2/\eta))\). Indeed its points have distance at most \(1/4+r\) from \(i/4\) and \(\log(1+4r)/\log 2\le 1/\log(2/\eta)\). The Cauchy estimate for \(P'(0)=1\) gives the universal lower bound
\[
 B\ge {\log 2\over4e\log(2/\eta)} .
\]
Conversely, on a class with a common bound on \(\|A_K\|\), the finite tapered Born rules have endpoint error \(O(1/T)\) with \(N\ge C T\) and \(C\) sufficiently large. Each Taylor coefficient multiplier has magnitude at most \(\|w\|_\infty T^j/j!\) for the order \(j\ge1\) coefficient, by integrating its scalar Taylor multiplier. Their absolute sum after any fixed geometric rescaling is at most a constant times \(\exp(C_0T)\). Choosing \(T=c\log(1/\eta)\) with \(cC_0<1\) therefore attains the same logarithmic order even for noisy full-column coefficients in \(L^2\). This applies in particular to arbitrary star-shaped buried \(K\) in a fixed \(D\). The lower bound concerns scalar linear summation of the columns and permits arbitrary finite degree.

## Sharp stability order in bounded-strength sampling

Suppose every measured monopole has independent deterministic complex error at most \(\eta>0\). Nodes and complex affine weights may be chosen arbitrarily in a fixed positive interval \([s_0,s_1]\) of positive length. Then the best worst-case affine error, even with no prescribed number of samples, has order \(1/\log(1/\eta)\) as \(\eta\downarrow0\). The lower bound already holds for the concentric balls in the preceding experiment. The upper bound also holds for full far fields in any fixed \(H^\ell\) when the individual errors are bounded in that norm.

For the lower bound set \(u=k+s_0\), \(v=k+s_1\), \(\delta=1/(2v)\) and \(M=\sum|d_j|\). With \(f(z)=\sum_jd_j z/(1-i\sigma_jz)\), \(\sigma_j=k+s_j\), worst-case error for these weights is exactly \(B=\sup_{\mathbb R}|f|+\eta M\): independent errors align with each maximizing scalar error. By the maximum principle, \(|f|\le B\) on the upper half-plane, including the common limit at infinity. On \(\Im z=-\delta\), the inequality \(|\sigma_j z|\le|1-i\sigma_j z|\) gives \(|f|\le M/u\le B/(u\eta)\). Hadamard's three-lines theorem on \(-\delta\le\Im z\le0\) now bounds \(|f|\le eB\) on the radius
\[
 r={\delta\over\max\{1,\log_+(1/(u\eta))\}}
\]
circle about zero. On its upper half the simpler bound \(B\) suffices. Cauchy's estimate and \(f'(0)=1\) give \(B\ge r/e\), uniformly over the number and locations of the nodes and their weights. The same proof covers any finite-complex-measure averaging rule, taking \(M\) to be its total variation.

For the upper bound use \(N\ge2\) equally spaced nodes in \([s_0,s_1]\) with spacing \(h=(s_1-s_0)/(N-1)\). The explicit weights in the first experiment satisfy
\[
 \sum_j |c_j|
 \le {s_1\over Ns_0}{(4s_1/h)^{N-1}\over(N-1)!}
 \le {s_1\over Ns_0}\left({4e s_1\over s_1-s_0}\right)^{N-1}.
\]
The first inequality follows by summing \(1/[(j-1)!(N-j)!]\). Taking \(N\) a sufficiently small fixed positive multiple of \(\log(1/\eta)\) gives the stated upper order by the uniform exact-data bound. The lower bound concerns affine rules depending only on prescribed nodes and strength limits. A nonlinear fitted ball model is outside that class.

## An unstable inverse with an entire passive interval

Fix a compact positive strength interval \(I\). For each \(K\), \(R_s=(I-isA)^{-1}\) is firmly contractive and \(\|AR_s\|\le1/s\) from \(isAR_s=R_s-I\). Differentiating the rational resolvent gives
\[
 \sup_{s\in I}\|\partial_s^m(F_s-F_D)\|_{H^\ell}
 \le m!(\inf I)^{-m-1}\|Z\|_{L^2\to H^\ell}\|v\|_2 .
\]
By Sobolev embedding and Arzelà–Ascoli, the set of all these passive records is relatively compact in \(C^\infty(I\times S^{n-1})\). In three dimensions at \(k=1\) choose \(D\) to be the ball whose radius is the first positive zero of \(j_1\). The [physical superdirectivity construction](../../sharp-second-threshold-superdirectivity.md) supplies smooth strictly buried ball-topology \(K_j\), one fixed traveling incidence, and one fixed smooth receiver of uncoated \(F_{K_j}\) with amplitude tending to infinity. A subsequence of their entire passive records is Cauchy in every smooth seminorm. No uniformly continuous map on this data class can recover that native receiver from the passive interval records, since uniformly continuous maps preserve Cauchy sequences. For each individual obstacle the resolvent still continues analytically to \(s=0\).

## Geometric extrapolation to the uncoated column in a bounded resolvent class

Suppose \(\|A_K\|\le M<\infty\) on a class of buried obstacles. At any fixed positive \(k\) this includes every \(K\) star-shaped about some point. It also includes arbitrary buried \(K\) if \(k^2<\lambda_1(D)\). For every \(N\ge2\) let \(L_j(0)=\prod_{\ell\ne j}s_\ell/(s_\ell-s_j)\) be the ordinary polynomial Lagrange weights at zero for distinct passive strengths \(s_j\in[s_0,s_1]\Subset(0,\infty)\), where \(s_0<s_1\) denote the interval endpoints. Then
\[
 \left\| F_K-\sum_j L_j(0)F_{s_j}\right\|_{H^\ell}
 \le\|Z\|_{L^2\to H^\ell}\,M\|v\|_2
 \prod_j{s_j\over\sqrt{s_j^2+M^{-2}}}.
\]
Only the passive columns enter the sum. To prove this set \(B_s=A(I-isA)^{-1}\). The resolvent identity \(B_t-B_s=i(t-s)B_tB_s\) shows by the exact divided-difference remainder formula that the error equals \((-i)^N(\prod_j s_j)Z A\prod_j B_{s_j}v\). The constant \(F_D\) cancels. For \(s>0\),
\[
 \|(I-isA)u\|^2\ge\|u\|^2+s^2\|Au\|^2
 \ge(M^{-2}+s^2)\|Au\|^2 .
\]
Hence each factor \(B_s\) has the required norm. [Shape-uniform resolvent hypotheses](../../born-summability-output-factor-audit.md)

Choosing Chebyshev–Lobatto nodes on \([s_0,s_1]\) gives the exact noise amplification
\[
 \sum_j|L_j(0)|
 =\left|T_{N-1}\!\left(-{s_0+s_1\over s_1-s_0}\right)\right|
 \le \chi^{N-1},\qquad
 \chi={\sqrt{s_1}+\sqrt{s_0}\over\sqrt{s_1}-\sqrt{s_0}}.
\]
Indeed the individual Lagrange weights alternate in sign when evaluated to the left of the interpolation interval, and the extreme Chebyshev values on the nodes are precisely the alternating numbers \(1,-1\). Taking \(\rho=s_1/\sqrt{s_1^2+M^{-2}}<1\) bounds exact sampling error by \(C\rho^N\). Independent errors at most \(\eta\) in the prescribed full-column norm then give \(C\rho^N+\eta\chi^{N-1}\). With \(N\) the nearest integer to \(\log(1/\eta)/\log(\chi/\rho)\) for small \(\eta\), the recovery error is \(O(\eta^\beta)\), where
\[
 \beta={|\log\rho|\over|\log\rho|+\log\chi}>0.
\]
This recovers the native \(F_K\) throughout a fixed bounded-resolvent class using a fixed positive strength window, including spectral degeneracies in the shell. The constants at a given frequency depend on that class bound.

**What worked.** The contractive Cayley product yields a rate independent of trapping and spectral degeneracy. The physical monopole converts the sharpness question exactly into weighted real polynomial alternation.

**What failed.** Restricting the strengths to a fixed positive observation window suppresses large native responses. Uniform recovery of the native uncoated receiver on the superdirective class fails even with arbitrarily many derivatives throughout that window. These experiments use a family of modified surface interactions for one fixed illumination.

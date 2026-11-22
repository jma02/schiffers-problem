# Recovering local Hölder regularity from the weighted angular correlation

Let \(P\) be projection onto Fourier frequencies \(n\ge0\) on the unit circle. Let \(f\in H^\infty(\mathbb D)\) have coefficients \(a_j\) with \(\sum j|a_j|^2<\infty\). For analytic arguments define the sesquilinear expression

\[
 T(h,g)=\sum_{j,k\ge1}\frac{\min(j,k)}{\max(j,k)}
                      h_j\overline{g_k}\,e^{i(j-k)\theta}.
\]

**Lemma.** On an open boundary arc assume that \(f\) is continuous, never zero, and \(B=|f|^2+T(f,f)\) belongs locally to \(C^\beta\) for each \(\beta<1\). Then \(f\) is locally \(C^\beta\) for every \(0<\beta<1\). More generally, if \(B\) is locally \(C^\gamma\) for a noninteger \(\gamma>1/2\), then \(f\) is locally \(C^\sigma\) for all noninteger \(0<\sigma<\gamma\). In particular smooth data give locally smooth \(f\). All the projections and initial equations below are well defined as distributions. The initial Dirichlet assumption refers to the full circle.

## 1. The positive-output remainder gains one derivative modulo a small operator

Write \(A_c h=P(ch)\) on analytic Hardy series and
\[
   (K_g h)_n=\sum_{k\ge1}\frac{k}{n+k}h_{n+k}\overline{g_k}\qquad(n\ge0).
\]
Then exactly \(PB=A_{\bar f}f+K_f f\). For each \(s\ge0\) and \(M\ge1\), use the weighted Hardy–Sobolev norm \(\|h\|_{s,M}^2=\sum_{n\ge0}(M+n)^{2s}|h_n|^2\). The Hilbert–Schmidt norm of \(K_g\) in this norm satisfies
\[
 \|K_g\|_{\rm HS}^2
 \le \sum_{k\ge1}k^2|g_k|^2\sum_{n\ge0}(n+k)^{-2}
 \le 2\sum_{k\ge1} k|g_k|^2 .
\]
The output weight is at most the input weight in every matrix entry. Thus the part from \(k>J\) is arbitrarily small uniformly in \(M\) and \(s\ge0\). The complementary finite sum in \(k\) gains one derivative by its \(1/(n+k)\) factor.

For smooth \(\chi\), \([A_\chi,K_g]\) maps \(H^s\) to \(H^{s+1}\) for \(s\ge0\) and \(g\) in the Dirichlet space. For a Fourier shift \(l\in\mathbb Z\), \(A_{e^{il\theta}}\) is a truncated shift. At \(n>2|l|+2\), the difference of its two compositions has entries
\[
 \left(\frac{k}{n-l+k}-\frac{k}{n+k}\right)\overline{g_k}
 \quad\text{on the input }n-l+k.
\]
The difference has modulus at most \(2|l| k|g_k|/(n+k)^2\). After multiplying by the output \((1+n)^{s+1}\) and dividing by the input \((1+n-l+k)^s\), it is at most \(C_s|l| k|g_k|/(n+k)\). The Hilbert–Schmidt bound therefore applies. On \(n\le2|l|+2\) it suffices to bound the unweighted output in \(L^2\) using the two contraction shifts and \(K_g\), and then multiply by \((3+2|l|)^{s+1}\). These polynomial-in-\(|l|\) bounds sum against the rapidly decaying Fourier coefficients of \(\chi\).

**What worked.** Restricting to positive output makes the ratio exactly \(k/(n+k)\). Its square sums in the output variable at the critical Dirichlet exponent. No endpoint product theorem for multiplication in \(H^{1/2}\) is needed.

## 2. Localizing the Toeplitz coefficient and gaining initial Sobolev regularity

Fix \(\theta_0\) in the arc and write \(a=f(\theta_0)\ne0\). Choose smooth real cutoffs \(\chi,\eta\), with \(\chi=1\) near \(\theta_0\), \(\eta=1\) on a neighborhood of \(\operatorname{supp}\chi\), and \(0\le\eta\le1\). Their supports can be sufficiently small that \(\|\eta(\bar f-\bar a)\|_\infty\le\varepsilon\ll|a|\). Set \(h=P(\chi f)\), initially in \(H^{1/2}\).

Fix \(1/2<s<\min(1,\gamma)\), or \(s<1\) under the hypothesis holding for every \(\beta<1\). The localized datum \(P(\chi B)\) is in \(H^s\), using a Hölder exponent strictly larger than \(s\). Products by a smooth cutoff transfer a negative-frequency distribution into the positive frequencies with a smoothing error: the frequencies of the cutoff then have size at least the sum of the absolute input and output frequencies, up to the constant mode. Consequently \(P(\chi B)=A_\chi PB\) modulo smooth terms. Likewise \(A_\chi A_{\bar f}f=A_{\bar f}h\) modulo smooth terms: replace \(P(\bar f f)\) under \(\chi\) by \(\bar f f\), then the negative-frequency part of \(\chi f\) times \(\bar f\) has no nonnegative frequencies. Together with the commutator estimate the exact positive-output equation becomes
\[
 A_{\bar f} h+K_f h \in H^s .
\]

Outside \(\operatorname{supp}\chi\), \(h\) is smooth, because the kernel of \(P\) is smooth off the diagonal. Thus \(P((1-\eta)(\bar f-\bar a)h)\) is smooth: the factor \((1-\eta)h\) is smooth and \(\bar f-\bar a\) has only nonpositive frequencies. With \(c=\eta(\bar f-\bar a)\) and a large \(J\), the last equation gives
\[
 (\bar a I+A_c+K_{f_{>J}})h=F,\qquad F\in H^s ,
\]
since \(K_{f_{\le J}}h\in H^{3/2}\) from the initial regularity. The symbol \(c\) has rapidly decaying positive Fourier coefficients by the same opposite-frequency smoothing argument. Remove its positive tail \(n>L\) so small that \(\sum_{n>L}(1+n)^s|c_n|<\varepsilon\). That tail's Toeplitz operator has norm at most \(\varepsilon\) on \(\|\cdot\|_{s,M}\) and on \(\|\cdot\|_{1/2,M}\), by summation of individual shift bounds. The retained part \(c_{\le L}\) has supremum norm at most \(2\varepsilon\).

For any bounded symbol \(b\) with Fourier support \((-\infty,L]\), the \(L^2\) tail beyond \(t\ge0\) of \(A_b h\) has norm bounded by \(\|b\|_\infty\) times the \(L^2\) tail of \(h\) beginning at \(\max(0,t-L)\). Sum these squared inequalities with positive successive differences of the weights \((M+t)^{2s}\), including the initial weight \(M^{2s}\). This proves
\[
 \|A_bh\|_{s,M}\le(1+L/M)^s\|b\|_\infty\|h\|_{s,M}.
\]
Choose \(M\) large compared with \(L\), and \(J\) large in the Hilbert–Schmidt estimate. The combined remainder has norm strictly smaller than \(|a|\) on both weighted spaces. The same Neumann series inverts \(\bar a I+A_c+K_{f_{>J}}\) on both. Uniqueness in \(H^{1/2}\) therefore gives \(h\in H^s\). The negative-frequency part of \(\chi f\) is smooth. Thus \(f\) itself belongs to \(H^s\) locally. In particular there is a seed Hölder exponent \(0<\delta<s-\tfrac12\) by one-dimensional Sobolev embedding. This procedure can be repeated about every interior arc point.

**What worked.** Local continuity makes the full Toeplitz coefficient small after freezing, while analyticity of \(f\) makes the positive symbol tail smooth. The shifted Sobolev weight bounds the rest directly by its \(L^\infty\) size, irrespective of its modulus of continuity.

## 3. The local Hölder bootstrap

Suppose \(f\) is locally \(C^\delta\) for a positive noninteger \(\delta\), and take a smaller compact subarc. With a larger smooth cutoff equal to one there, split \(f=g+h\), \(g=P(\chi_1 f)\in C^\delta\) globally and \(h\) smooth on the smaller arc. Here \(P\) is bounded on noninteger Hölder classes by the one-dimensional Hilbert transform theorem. For two analytic inputs, the nonnegative output part of \(T(v,w)\) is exactly
\[
 K_wv=P\big((D^{-1}v)\overline{Dw}\big),\quad D=-i\partial_\theta,
\]
where \(D^{-1}\) annihilates the constant mode. A term of this type with first argument \(h\) is smooth locally: \(D^{-1}h\) is smooth there, \(Dw\) has nonnegative frequencies, and a local smooth factor times a nonpositive-frequency distribution has smoothing positive projection. Contributions supported off the target subarc are smooth there by the kernel of \(P\). With second argument \(h\), \(Dh\) is smooth locally, \(D^{-1}v\in C^{\delta+1}\) locally, and the result is locally \(C^{\delta+1}\). These products are well defined globally, since the first factor is at least \(H^{3/2}\) and the differentiated second factor is \(H^{-1/2}\). For \(T(f,f)\), the negative-frequency half is the conjugate of the positive half away from the constant mode.

It remains to estimate \(K_g g\) for globally \(C^\delta\) analytic \(g\). In dyadic frequency bands \(J,K\) the two factors have suprema at most \(C J^{-1-\delta}\) for \(D^{-1}g_J\) and \(C K^{1-\delta}\) for \(Dg_K\). A positive output band \(N\ge2\) is impossible when \(K\gg J\). For \(K\ll J\), \(N\asymp J\); summing the dyadic \(K\) bound gives \(O(N^{-2\delta})\) for \(0<\delta<1\) and \(O(N^{-1-\delta})\) for \(\delta>1\). For \(K\asymp J\) the positive \(N\)-band projection has uniformly bounded \(L^\infty\) norm as a smooth dyadic multiplier. Summing the \(O(J^{-2\delta})\) products over \(J\gtrsim N\) gives \(O(N^{-2\delta})\). Therefore \(T(f,f)\) is locally \(C^{\sigma}\) for every noninteger \(\sigma<\min(2\delta,1+\delta)\). The estimates are on smaller subarcs as required for the rough global field.

It follows that \(|f|^2=B-T(f,f)\), and therefore \(\log|f|\), have each such regularity \(\sigma\) also below the regularity of \(B\). Since \(f\ne0\) on the arc and is continuous from the disk there (local continuity of the trace gives this by the Poisson kernel and boundedness), there is a local analytic branch of \(\log f\) with continuous boundary values. Boundary regularity of its real part transfers to its imaginary part on smaller arcs. For example extend the localized real boundary data harmonically by the disk Poisson kernel and use their Hilbert transform for the conjugate; the difference of the two real harmonic functions vanishes on a smaller arc and extends smoothly across it by reflection. Hence \(f\) is locally \(C^\sigma\). Iterating \(\delta\mapsto\sigma<\min(\gamma,2\delta,1+\delta)\) proves the lemma. For data in every \(C^\beta\), \(\beta<1\), one can concretely use \(s=0.9\), \(\delta=0.39\), and then \(\sigma=0.75\) on the first Hölder step.

**What worked.** In each widely separated frequency pair the smaller frequency is divided by the larger one. Comparable frequencies gain the sum of the two positive Hölder exponents. A local nonvanishing holomorphic logarithm transfers this gain from the modulus to the boundary field itself.

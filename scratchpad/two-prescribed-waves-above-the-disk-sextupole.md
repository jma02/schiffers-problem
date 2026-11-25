# Two prescribed waves beyond the first order-three disk eigenvalue

There exists a universal \(\epsilon>0\) with the following property. Let two bounded planar \(C^2\) sound-soft obstacles, each with connected exterior, lie in a common closed disk of radius \(R\). At one wavenumber \(k>0\), suppose their full complex far fields agree for each of two distinct incident plane waves. Then the obstacles coincide whenever
\[
                         kR\le j_{3,1}+\epsilon,\qquad
                         j_{3,1}=6.3801618959\ldots .
\]
Here \(j_{\nu,l}\) is the \(l\)-th positive zero of \(J_\nu\). Each obstacle may have arbitrarily many components. The same margin works for opposite incidences and for pairs with arbitrarily small angular separation. Its value is qualitative.

The proof has a scattering input and a spectral argument. A collision gives a nonempty connected open discrepancy chamber \(C\) inside the enclosure. Its Dirichlet spectrum has at least seven eigenvalues at or below \(k^2\), counted with multiplicity, including at least four equal to \(k^2\). The chamber can have holes or an irregular boundary. Zero extension puts its low spectral space in \(H^1_0(B_R)\), and its elements vanish on an open ball in the owning obstacle. Projection onto the strict lower disk spectrum is injective on this space. A vector in the kernel would have Rayleigh quotient exactly \(k^2\) and be an ordinary disk eigenfunction vanishing on an open ball. The disk has only six eigenvalues strictly below \(j_{3,1}^2/R^2\), which treats the endpoint and all smaller wavenumbers. [Chamber count and the physical Dirichlet arc](two-wave-disk-bound-by-native-eigenfunction-products.md)

## A restriction on limiting chamber spectra

Rescale to the unit disk \(B\) and write \(a=j_{3,1}\). Consider a relaxed Dirichlet form with a nonnegative capacitary measure \(\mu\), possibly infinite on sets of positive capacity,
\[
 {\cal X}=H^1_0(B)\cap L^2(\mu),\qquad
 Q_\mu(v)=\int_B|\nabla v|^2+\int_B|\tilde v|^2\,d\mu .
\]
The tilde denotes the quasi-continuous representative. The spectrum is taken on the \(L^2(B)\)-closure of \({\cal X}\). If this form has at least seven eigenvalues at or below \(a^2\), then its multiplicity at \(a^2\) is at most two.

To prove this, let \(N\) count its eigenvalues through \(a^2\). The ordinary disk has six strict lower modes, followed by its order-three doublet at indices seven and eight. The min–max principle gives \(7\le N\le8\). Project the relaxed low spectral space onto the strict lower ordinary disk modes. On its kernel \(Q_0(v)\ge a^2\|v\|_2^2\), whereas \(Q_\mu(v)\le a^2\|v\|_2^2\). Equality in both comparisons puts \(v\) in the ordinary disk doublet, with zero \(\mu\)-energy. If \(N=8\), this kernel contains the entire doublet. The sum of squares of its sine and cosine profiles is strictly positive on \(0<r<1\). Thus \(\mu\) is zero there. The center has zero Sobolev capacity and also zero \(\mu\)-measure, so \(Q_\mu=Q_0\) and the multiplicity is two.

Take \(N=7\) and suppose the threshold multiplicity is at least three. At most four relaxed eigenvalues are strictly lower. After a rotation and rescaling the kernel contains the real mode
\[
                    g(r,\theta)=J_3(ar)\cos(3\theta).
\]
Its six nodal sectors \(S_i\) each have angle \(\pi/3\). The functions \(g_i=g{\bf1}_{S_i}\) belong to \(H^1_0(B)\) by zero extension from their sectors and satisfy \(|\tilde g_i|\le|\tilde g|\) quasi-everywhere. They have zero \(\mu\)-energy. On their six-dimensional span, \(Q_\mu(v)=a^2\|v\|_2^2\) by the ordinary Dirichlet equation on each sector. Orthogonality to the strict lower relaxed modes therefore gives at least two independent coefficient vectors \((c_i)\) for which \(\sum_i c_i g_i\) is a relaxed eigenfunction at \(a^2\).

Whenever one such vector has a jump \(c_i\ne c_{i+1}\), every \(v\in{\cal X}\) has zero trace on the open ray between the sectors. Indeed, test the eigenfunction equation against \(\phi v\), where the smooth cutoff \(\phi\) is supported near a compact subarc of that ray and avoids all other rays. The measure term vanishes. Integrating the ordinary equation by parts from the two sectors gives
\[
     (c_i-c_{i+1})\int_{\mathrm{ray}}
                   \phi\,\partial_\nu g\,\operatorname{Tr}(v)\,ds=0 .
\]
On the open ray \(|\partial_\nu g|=3J_3(ar)/r>0\). Varying the cutoff proves the assertion on every compact subarc. The coefficient space has dimension at least two, hence contains a nonconstant vector. A nonconstant vector on a cycle changes across at least two distinct edges. Cutting the disk along those rays divides it into sectors of angles \(s\pi/3\) with \(1\le s\le5\) and \(\sum s=6\). Restriction embeds \({\cal X}\) into the direct sum of their Dirichlet form domains by the zero traces on the sides and the outer circle. The vertices have no trace condition beyond membership in those domains.

An ordinary sector of angle \(s\pi/3\) has at most \(s\) modes through \(a^2\). Its angular orders are \(3l/s\), \(l=1,2,\ldots\). Exactly the first \(s\) orders have first radial zero at most \(j_{3,1}\), and every second radial zero exceeds \(a\) because \(j_{3/5,2}>6.4>a\). Thus the direct sum has six modes through \(a^2\). The min–max principle would give \(N\le6\), a contradiction.

For the numerical comparison one can use strictly rational sign tests. In the normalized Bessel series \(\sum_{m\ge0}(-x^2/4)^m/(m!(\nu+1)_m)\), take \(x=32/5\). The even partial sums through \(m=8\) for \(\nu=3/5\) and through \(m=10\) for \(\nu=3\) are respectively smaller than \(-1/400\) and \(-1/1000\). Both remaining alternating tails start negative with decreasing magnitudes. Hence \(J_3(6.4)<0\), and \(a<6.4\). Also \(J_{3/5}(6.4)<0\). Since \(j_{3/5,3}>j_{1/2,3}=3\pi>6.4\), its sign places \(6.4\) between the first and second zeros. We used monotonicity of positive Bessel zeros with respect to the order. [Bessel zeros and monotonicity](https://dlmf.nist.gov/10.21)

## Uniformity in shape and incidence

If the asserted margin failed, there would be a sequence of collisions in the unit disk at \(k_n\downarrow a\). For each collision choose a chamber \(C_n\) with seven modes through \(k_n^2\), including four at \(k_n^2\). Dirichlet subdomains of a fixed bounded disk are compact after relaxation to capacitary measures. After passage to a subsequence their zero-extended resolvents converge to the resolvent of a form \(Q_\mu\). Resolvent convergence is in operator norm on \(L^2(B)\), by selfadjointness and the common compact \(H^1_0(B)\) energy bound. Thus ordered eigenvalues of fixed finite index converge whenever they stay bounded. For large \(n\) there are at most eight chamber eigenvalues through \(k_n^2\), since the ninth ordinary disk eigenvalue exceeds \(a^2\). Pass to a subsequence fixing the four indices at \(k_n^2\). The limiting form has at least seven eigenvalues through \(a^2\) and multiplicity at least four there. The spectral restriction just proved excludes this. No geometric convergence of the obstacle walls or convergence of normalized scattering fields is required. [Bucur, Buttazzo and Stefanelli, §2.2, pp. 525–526](https://ems.press/content/serial-article-files/36490?nt=1)

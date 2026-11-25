# Linear conormal transfer in a disk collar

Let \(H\) be a closed piecewise \(C^2\) Lipschitz Jordan solid with \(\overline B_{1-h}\subset H\subset\overline B_1\), \(0\le h\le1/8\). For a unit traveling wave of any direction and \(3.831<k<3.833\), let \(q_H\) and \(q\) be the outward total conormals on \(H\) and the unit disk. Assume the wall term in Green's identity for \(H\) is the integrable density \(q_H\,ds\), as holds for the collision hulls. Write \(g\) for the exterior map onto the exterior unit disk fixing infinity with positive derivative there. In angular coordinates, write \(q(t)=\sum_{n\in\mathbb Z}q_n e^{int}\) and \(\mu=g_*(q_H\,ds)\). Then
\[
       \|\mu-q(t)\,dt\|_{\rm TV}
          \le \left(1800\|q\|_{L^2(dt)}
               +2\pi\sum_{n\in\mathbb Z} n^2|q_n|\right)h .
\]
The disk series has exponentially decaying coefficients throughout the stated band. On the closed interval \([16457051829,16457051830]/2^{32}\) containing the first disk dipole, the outgoing Dirichlet-to-Neumann operator on the enclosing circle gives the sharper physical bounds \(4600h\) for \(h\le1/8\) and \(4000h\) for \(h\le10^{-3}\). [Disk series and coefficient bounds](../Schiffer_Ansh/scratchpad/disk_projective_flux_variation.py)

Let \(K(t,ds)\) be the Poisson probability on the conformal circle seen from \(g(e^{it})\), using the point mass at a boundary starting point. For a density \(u\), define the measure \(Lu(ds)=\int_0^{2\pi}u(t)K(t,ds)\,dt\). The energy and cutoff estimates for the moving harmonic test give \(\|\mu-Lq\|_{\rm TV}\le 1800 h\|q\|_2\). The remaining estimate depends only on the conformal map. [Moving harmonic test and energy estimates](explicit-disk-flux-error-for-a-thin-collar.md)

The holomorphic disk map
\[
      F(z)=\frac{1}{\overline{g(1/\overline z)}}=z\phi(z)
\]
fixes zero. Schwarz's lemma gives \(|\phi|\le1\), and \(\phi(0)=c=\operatorname{cap}_{\log}(H)\in[1-h,1]\) by normalization and monotonicity of logarithmic capacity. The Jordan boundary extension supplies continuous circle values. The exterior Poisson probability \(K(t,\cdot)\) is the ordinary disk Poisson probability at \(F(e^{it})\). In particular its \(\ell\)-th positive moment is \(F(e^{it})^\ell\).

For \(n\ge1\), the Fourier coefficient at frequency \(\ell\) of the output measure \(L(e^{int})\) is its integral against \(e^{-i\ell s}/(2\pi)\). For \(\ell\ge1\) it equals
\[
       \frac1{2\pi}\int_0^{2\pi}e^{int}\overline{F(e^{it})^\ell}\,dt
        = \overline{[z^{n-\ell}]\phi(z)^\ell},
\]
where a coefficient of negative degree is zero. The zero and negative frequencies vanish by the circle mean formula. Thus \(L(e^{int})\) has a trigonometric polynomial density with frequencies \(1,\ldots,n\), since its Fourier coefficients determine the measure. The coefficient at \(n\) is \(c^n\), within \(n(1-c)\) of one.

For \(1\le\ell<n\), apply the positive-real-part coefficient bound to \(p=1-\phi^\ell\). Indeed on a radius-\(r\) circle a positive-index Fourier coefficient of \(\Re p\) is half the corresponding Taylor coefficient of \(p\) times \(r^j\), and its magnitude is at most the mean \(\Re p(0)\). Letting \(r\uparrow1\) gives \(|[z^j]\phi^\ell|\le2(1-c^\ell)\le 2\ell(1-c)\) for \(j\ge1\). The supremum norm of the density error for the input \(e^{int}\) is therefore at most
\[
          \left(n+2\sum_{\ell=1}^{n-1}\ell\right)(1-c)=n^2(1-c).
\]
Negative input frequencies follow by conjugation. The constant density stays one because all its nonconstant output moments vanish by \(F(0)=0\). Summing the absolutely convergent disk series gives \(\|Lq-q(t)\,dt\|_{\rm TV}\le 2\pi(1-c)\sum n^2|q_n|\), as required.

## The outgoing circle estimate on the dipole interval

Write \(U_H,U_B\) for the physical totals and \(w=U_H-U_B\) outside the unit disk. The disk coefficient certificate gives \(\|q\|_2<45\) and \(\sum n^2 |q_n|<(2/\pi)400\). For the second bound the certificate uses the cosine coefficients of the normalized flux \(Q\); splitting each nonconstant cosine into its two exponential modes leaves the weighted absolute sum unchanged, and the physical conversion multiplies it by \(2/\pi\).

Let \(v\) be a smooth conformal-circle test with \(|v|\le1\) and \(b=P[v]\circ g\). For a free circle of radius \(r>1\), subtract Green's identities for the two fields inside that circle. The outer boundary term in the pairing of \(\mu-Lq\) with \(v\) is
\[
      \int_0^{2\pi} b(r,t)\,(r\Lambda_{r,k}+|D_t|)w(r,t)\,dt.
\]
Indeed \(w\) is outgoing, and bounded harmonic exterior extension gives \(r\partial_r b=-|D_t|b\) on this circle. The Fourier multiplier \(|D_t|\) with symbol \(|n|\) is symmetric for the bilinear circle pairing. On the modes of absolute order \(n\ge1\), the combined multiplier is
\[
       rk\,\frac{H_{n-1}^{(1)}(rk)}{H_n^{(1)}(rk)}
\]
by the Hankel recurrence. Nicholson's positive integral gives \(|H_{n-1}^{(1)}|\le|H_n^{(1)}|\). On the constant mode the multiplier is \(-rk H_1^{(1)}(rk)/H_0^{(1)}(rk)\). The interval coefficient check gives \(k|H_1^{(1)}(k)/H_0^{(1)}(k)|<5\) on the entire dipole interval. By continuity this bounds the constant-mode modulus by five for all \(r\) sufficiently close to one at each fixed \(k\). The full multiplier thus has \(L^2(dt)\) operator norm at most five there. [Hankel modulus integral](https://dlmf.nist.gov/10.9.E30) · [Interval check](../Schiffer_Ansh/scratchpad/disk_projective_flux_variation.py)

As \(r\downarrow1\), the radial traces \(w(r,\cdot)\) tend in \(L^2(dt)\) to \(U_H(1,\cdot)\), since \(U_B\) vanishes on its wall. The outer term is therefore bounded in the limit by \(5\sqrt{2\pi}\|U_H(1,\cdot)\|_2\). The difference of the two volume terms tends to \(k^2\int_{B_1\setminus H}bU_H\), bounded by \(k^2\sqrt\pi\|U_H\|_{L^2(B_1)}\) using the zero extension. Taking the limit from free circles also covers contacts between the two walls. The radial energy bounds \(\|U_H(1,\cdot)\|_2\le 3h\|q\|_2\) and \(\|U_H\|_{L^2(B_1)}\le3h^{3/2}\|q\|_2\) now yield
\[
  \|\mu-q(t)\,dt\|_{\rm TV}
   \le \bigl(15\sqrt{2\pi}\|q\|_2
         +3k^2\sqrt{\pi h}\,\|q\|_2+2\pi\sum n^2|q_n|\bigr)h .
\]
With \(k<3.833\) and the two disk coefficient estimates this is less than \(4600h\) for \(0<h\le1/8\) and less than \(4000h\) for \(0<h\le10^{-3}\). For \(h=0\) the hull equals the disk.

## The displacement law

The same moments determine the entire law of angular displacement. Under the probability \(dt\,K(t,ds)/(2\pi)\), for every integer \(n\ge1\),
\[
       \mathbb E e^{in(s-t)}
             =\frac1{2\pi}\int_0^{2\pi}e^{-int}F(e^{it})^n\,dt
             =\phi(0)^n=c^n.
\]
Hence \(s-t\) modulo \(2\pi\) has the circle Poisson law with real parameter \(c\), with density \((1-c^2)/(2\pi|e^{iu}-c|^2)\) for \(c<1\) and point mass at zero for \(c=1\). In particular the mean squared chord displacement is \(2(1-c)\).

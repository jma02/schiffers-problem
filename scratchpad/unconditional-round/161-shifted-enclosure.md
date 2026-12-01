# One plane identifies every planar soft obstacle fitting in a disk of radius one wavelength divided by \(2\pi\)

Let \(k>0\), let \(d\) be any unit incident direction, and let the true bounded sound-soft \(C^2\) obstacle \(D\) have connected exterior. If \(D\) fits in a closed disk of radius \(1/k\), its complete complex far field for \(e^{ikd\cdot x}\) identifies it against all bounded sound-soft \(C^2\) rivals with connected exterior. Only the true obstacle has a size restriction. In units \(k=1\), with its enclosing disk centered at the origin, the native scattered field satisfies
\[
 |u^s(x)|<0.983\qquad\text{whenever } |x-\tfrac32d|\ge \tfrac{19}5.       \tag{1}
\]
The translation of the comparison disk preserves its second Dirichlet eigenvalue and gives more space in the forward direction. The real Wronskian keeps the angular cancellation between the zeroth and first circular modes. The earlier concentric-disk estimate gave the size threshold 0.92. [Trace-energy theorem, including the discrepancy argument](../quantitative-trace.md)

Set \(\lambda=7/4\), \(a=3/2\), \(P=19/5\), \(s=P-a=23/10\), and \(H_n=H_n^{(1)}\). Initially place the compact true obstacle strictly in the unit disk. For \(r=|x|\ge s\), put \(u=d\cdot x/r\) and \(q_n=J_n(1)/(\lambda J_n(1)-Y_n(1))\). Write \(w_0=1\), \(w_n=2\) for \(n\ge1\). The completed trace-energy ball of the earlier theorem puts \(u^s\) in the complex disk with center and radius
\[
 C=-\frac{\lambda+i}{2}\sum_{n\ge0}w_n q_n i^n H_n(r) T_n(u),\qquad
 V=\frac{\sqrt{1+\lambda^2}}2
 \sqrt{\Big(\sum_{n\ge0}w_nq_n\Big)\Big(\sum_{n\ge0}w_nq_n|H_n(r)|^2\Big)} .
\]
Here \(T_n(\cos\theta)=\cos(n\theta)\). The center follows before taking absolute values: the earlier centered trace's scattered coefficient is exactly \(-(\lambda+i)q_n/2\) after removing its incident phase \(i^n e^{-in\arg d}\). All \(q_n>0\); the first nine follow by interval arithmetic and the higher orders by the earlier trace-weight bound \(b_n\ge n-1\).

For \(r\ge s\), let \(C_0=\sqrt{2/\pi}\) and \(C_n=\sqrt{s}|H_n(s)|\) for \(n\ge1\). Then \(\sqrt r|H_n(r)|\le C_n\). In Nicholson's integral for \(r|H_n(r)|^2\), substitute \(y=r\sinh t\). The remaining factors are a positive fixed multiple of \(K_0(2y)\) and \(\cosh(2nt)/\cosh t\). For \(n\ge1\) the ratio increases in \(t\), since its logarithmic derivative is \(2n\tanh(2nt)-\tanh t\ge0\). It therefore decreases in \(r\) at fixed \(y\). For \(n=0\) it increases in \(r\), and the Hankel asymptotic gives the limiting \(r|H_0(r)|^2=2/\pi\). [Nicholson integral](https://dlmf.nist.gov/10.9.E30) · [Hankel asymptotic](https://dlmf.nist.gov/10.17.E5)

Define
\[
 A=\sqrt{\Big(\sum_{n\ge0}w_nq_n\Big)\Big(\sum_{n\ge0}w_nq_n C_n^2\Big)}
       +\sum_{n\ge2}2q_n C_n,
 \qquad B(u)=q_0^2C_0^2+\frac{8q_0q_1}{\pi}u+4q_1^2C_1^2u^2.
\]
The identity \(\Im(H_0(r)\overline{H_1(r)})=2/(\pi r)\) gives \(r|q_0H_0+2i q_1u H_1|^2\le B(u)\) for both signs of \(u\). Keep these two center modes together and sum all higher moduli. Then
\[
 |u^s(x)|\le |C|+V\le \frac{\sqrt{1+\lambda^2}}{2\sqrt r}\big(A+\sqrt{B(u)}\big).
\]
Outside the shifted disk, \(u\le g(r)=(r^2+a^2-P^2)/(2ar)\), and \(g\) increases with \(r\). On a slab \([l,h]\subset[s,P+a]\) the quadratic \(B\) achieves its maximum over \([-1,g(h)]\) at an endpoint. Use \(1/\sqrt l\) for the radial factor. For \(r\ge P+a\) use \(l=P+a\) and both endpoints \(-1,1\). [Bessel Wronskian](https://dlmf.nist.gov/10.5.E2)

The [rational certificate](161-shifted-enclosure.py) uses \(n=0,\dots,8\) at the two arguments 1 and \(23/10\). For the three tails \(\sum_{n>8}2q_n|H_n(s)|^j\), \(j=0,1,2\), it reuses the explicit geometric remainder (7) of the trace-energy theorem, multiplying by \(s^{j/2}\) for the scaled weights. Eight equal radial slabs and the single infinite tail suffice. From the repository root run

```sh
python3 -I scratchpad/unconditional-round/161-shifted-enclosure.py
```

It proves \(A\le1.21323589\), an upper bound \(0.98125893\) on the finite slabs, and \(0.94590779\) on the infinite tail. For a true obstacle touching the enclosing unit circle, apply this same uniform bound to \(tD\) with \(t\uparrow1\). The fields on the test region converge pointwise to the native one by dilation and continuous dependence of exterior scattering on positive frequency. The displayed numerical upper bounds remain strictly below 0.983 in the limit.

Since the incident modulus is one, (1) excludes every native total zero outside the shifted disk. Any rival reaching its exterior would have a farthest boundary point from \(a d\), visible along its outward radius in the unbounded common fluid since the true obstacle lies strictly inside the shifted disk. Rellich uniqueness and the rival's Dirichlet trace would make the native total zero there. Thus both obstacles lie strictly inside the disk of radius \(P\). Distinct obstacles supply a nonempty discrepancy chamber carrying two independent real Dirichlet eigenfunctions at 1. Zero extension would give \(\lambda_2(B_P)\le1\), whereas \(\lambda_2(B_P)=j_{1,1}^2/P^2>1\). The certificate checks \(P<j_{1,1}\) using the existing rational Taylor and Bernstein bound. Rescaling and translating restore the stated result.

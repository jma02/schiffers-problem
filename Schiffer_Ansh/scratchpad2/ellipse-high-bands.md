# Higher-frequency conormal signs on the fixed 2:1 ellipse

Write \(D=\{x^2+4y^2<1\}\), \(p(\theta)=(\cos\theta,\sin\theta/2)\), \(N=(\cos\theta/2,\sin\theta)\), and \(Q=N\cdot\nabla U_{k,d}\). Since \(Q=|p'|\partial_\nu U_{k,d}\), their real projections have the same signs. A cyclic sign change is witnessed by neighboring disjoint angular windows with strict means of opposite signs.

For every \(k\in[9.1700,9.1704]\cup[9.49,9.51]\) and every incident direction \(d\in S^1\), **some real phase of \(Q\) has at least fourteen strict cyclic sign changes**. The first interval spans the eighth Dirichlet frequency, which lies in \((9.17016,9.17019)\). For every \(k\in[10.40,10.42]\) and incidence along the major axis, **some real phase of \(Q\) has at least eighteen**. This interval contains the tenth Dirichlet eigenfrequency, between \(10.407811916\) and \(10.407811918\). [Eighth-frequency run](ellipse-high-eighth.log) · [Second all-incidence run](ellipse-high-all.log) · [Axial run](ellipse-high-axis.log) · [Interior spectrum verifier](ellipse-high-spectrum.py)

Throughout \([10.572,10.574]\), which contains the eleventh eigenfrequency, axial incidence gives **at least sixteen strict cyclic sign changes for every real phase** and **at least eighteen for some real phase** at each \(k\). The all-phase statement uses interval rotations covering the phase circle. [Eleventh-frequency run](ellipse-high-eleventh.log)

## Experiment 1. Screen the spectral ranks

At \(k=9.5\), the [numerical scan](ellipse-high-scan.py) found 14 cyclic signs for a suitable phase at every one of 65 sampled directions, with margin \(0.05\) on the computed conormal density. For axial incidence at \(k=10.41\), the best sampled phase had 18 changes with the same margin. At several frequencies between 10.2 and 11.3 the axial count still reached only 18 with a \(0.005\) threshold. A sign-count argument that requires 20 changes at the eleventh eigenfrequency therefore has a small or absent margin on this ellipse. [Coarse output](ellipse-high-scan.log) · [Lower thresholds](ellipse-high-small-margins.log)

**What worked.** Screening in both phase and incidence singled out an all-incidence target near the eighth level and an axial target near the tenth. These sampled counts selected the targets for the interval calculations below.

## Experiment 2. Validate a continuous interval of frequencies

Let \(k=k_c+Wt\), \(|t|\le1\). A trial total field uses the exact incident wave and 96 outgoing point sources,
\[
 U^a=e^{ik p\cdot d}+\frac i4\sum_m g_m(t)H_0^{(1)}(k|p-s_m|).
\]
At each incidence node, select weights at \(t=-1,-1/2,0,1/2,1\) and fit a polynomial of degree four in \(t\). The power coefficients and source coordinates selected by the double-precision solve are then treated as exact dyadics. Arb checks them independently. The sources all lie in the interior confocal ellipse of Joukowski radius \(0.71\). The wall-source distances satisfy \(0.1<r<2\) by the support-function argument of the [axial proof](ellipse-flux-certificate.md). Write \(A_\ell=\max_{\alpha_j}\sum_m|g_{m,\ell}(\alpha_j)|\) for the five power coefficient norms.

For fixed real wall angle and incidence node, use a complex \(k\)-disk of radius 1 about \(k_c\). On the positive real axis \(H=H_0^{(1)}\) and \(H'\) are bounded by 2 at \(k_c r>1/2\), by monotone decrease of \(|H|^2+|H'|^2\). On a straight segment in the complex \(k\)-disk the ODE for \((H(kr),H'(kr))\) has matrix
\[
  \begin{pmatrix}0&r\\-r&-1/k\end{pmatrix}.
\]
Its maximum row-sum norm is at most \(2+1/8\) for \(k_c-1\ge8\). Thus both functions have modulus at most \(2e^{2+1/8}<18\) throughout the disk. There \(\sum_m|g_m(t)|\le A_{\rm out}=\sum_{\ell=0}^4 A_\ell W^{-\ell}\). Bounds for the trace and the angular conormal are respectively
\[
     M_f=3+5A_{\rm out},\qquad M_q=(K+1)(3+5A_{\rm out}),
\]
where \(K\) is an integer upper bound on real \(k\), and \(|k|\le K+1\) on the complex disk.

Use the degree \(n_k=12\) interpolant at the 13 Chebyshev roots. From the exact cosine transform its norm on real \([-1,1]\) is at most \(2n_k+1\) times the largest nodal value. It reproduces the Taylor polynomial through order \(n_k\). Comparing that polynomial with a function bounded by \(M\) on \(|t|=R=1/W\) gives interpolation error at most
\[
        B(M)=(2n_k+2)M R^{-n_k-1}/(1-1/R).
\]
The verifier checks \(B(M_f)<10^{-13}\), \(B(M_q)<10^{-12}\). Let \(e\) be the largest Arb residual over the Chebyshev roots, incidence nodes and 1024 equally spaced wall points. At the same wall and incidence nodes the full real-frequency interval then has residual at most \(e_*=(2n_k+1)e+B(M_f)\).

For each real frequency and each incidence node, the wall residual is analytic in \(.75\le |e^{i\theta}|\le1/.75\) with bound \(M_\theta=10^{26}\). Indeed the Joukowski-root factorization gives \(|\log r|<|\log(.75)|-2\log(1-.71/.75)<7\); the complex Joukowski factor has modulus at most \(1.1875\) before subtracting the source coordinate, whose modulus is below one. Thus \(|kr|<36\) for \(K\le16\). The order-zero Bessel series give \(|H(kr)|<10^{19}\), and the sum of source weights stays below 3000. The exact incident plane is likewise bounded by \(10^{26}/2\) throughout this strip. With \(\rho=.75,n=310\), put
\[
 T=2M_\theta\rho^{n+1}/(1-\rho),\qquad
 T_1=T[n+1+\rho/(1-\rho)].
\]
The angular interpolation and Bernstein argument from the axial proof gives wall and wall-derivative bounds \(3e_*+4T,\ 3n(e_*+T)+T_1\).

**What worked.** Analyticity in physical frequency gives a small uniform interpolation remainder with 13 independent real kernel evaluations, while the approximate fields solve the Helmholtz equation at each physical frequency. A fixed trial density across this bandwidth generally gives too large a normal-trace error.

## Experiment 3. Interpolate in incidence and test the true physical flux

For axial incidence the construction above is already complete. For arbitrary incidence, reflect its angle to the first quadrant. On each grid subinterval \([\alpha_i,\alpha_{i+1}]\), where \(\Delta=\pi/256\), interpolate the source coefficients through the 12 equally spaced nodes indexed \(i-5,\ldots,i+6\). The verifier constructs the rational matrix taking these nodal values to degree-11 Bernstein controls on the central interval. If \(L\) is the maximum absolute row sum, then by convexity it bounds the Lagrange Lebesgue constant there. The full outgoing source norm is at most \(A=L\sum_\ell A_\ell\). For the axial run take \(L=1\).

To bound the angular interpolation error define \(E_0=1,\ E_{m+1}=K\sum_{j=0}^m{m\choose j}E_j\), bounding the incidence derivatives of the plane wave, and set
\[
 \delta_\alpha=\frac{\Delta^{12}}{12!}
  \prod_{j=-5}^{6}\max(|j|,|1-j|),\qquad
 b_0=\delta_\alpha E_{12},\quad
 b_1=\delta_\alpha K\sum_{j=0}^{12}{12\choose j}E_j .
\]
Each derivative of \(ikp\cdot d\) is bounded by \(K\), and the same is true of derivatives of the factors \(ikp'\cdot d,\ ikN\cdot d\). Thus \(b_0,b_1\) bound the incident interpolation errors for the trace and its angular derivative, respectively. The incident conormal error is also bounded by \(b_1\). Apply the scalar real interpolation formula to each unit complex projection. The axial case has \(b_0=b_1=0\).

The uniform Dirichlet residual bounds are
\[
 F_0=L(3e_*+4T)+b_0,\qquad
 F_1=L[3n(e_*+T)+T_1]+b_1.
\]
The ellipse Morawetz estimate gives \(P=\sqrt{2\pi}[2(4+\sqrt2)F_1+4(K+1/2)F_0]\) as an \(L^2(ds)\) bound on the true outgoing normal error. Use 512 angular windows centered at equally spaced wall angles and of half-width \(h=1/32768\). The exact mean of \(Q\) on each window differs from the incidence interpolant of the Chebyshev-interpolated nodal comparison flux at its center by at most
\[
 \frac{P}{\sqrt{2h}}+
 \frac{h^2}{6}\left[K(1+3K+K^2)
  +\frac{KA}{4}\{14K^2+3(5K)(11)+2(331)\}\right]
       +b_1+L B(M_q).
\]
The angular second derivative used here follows by twice differentiating each outgoing term \(ikg_m H'(kr)(v\cdot N)/4\), \(v=(p-s_m)/r\). One has \(|H''|<5,\ |H'''|<14\), \(|r'|\le1,\ |r''|\le11,\ |(v\cdot N)'|\le11,\ |(v\cdot N)''|\le331\). The symmetric angular window cancels the first-order term. [Derivative and mean transfer proof](ellipse-flux-certificate.md)

The program forms the complex Chebyshev coefficients of the comparison conormal at each incidence and angular node. On each of four frequency subintervals it encloses every \(T_m(t)=\cos(m\arccos t)\) using Arb. The resulting rectangles are transformed by the rational Bernstein matrix to include all intermediate incidences. For each direction/frequency box it tries the 128 fixed real projections \(e^{ij\pi/128}\) and retains a sign only when it survives the window-mean error bound. A projection can be chosen independently for each box. The trace is continuous, so every signed window supplies a point with strict sign. [Interval verifier](ellipse-high-check.py)

| Frequency band | Incidences | Maximum grid residual | Uniform \(L^2(ds)\) normal error | Mean window error | Minimum over boxes of best sign count |
|---|---|---:|---:|---:|---:|
| \([9.1700,9.1704]\) | All | \(4.66\,10^{-14}\) | \(1.16\,10^{-7}\) | \(0.000339\) | 14 |
| \([9.49,9.51]\) | All | \(3.72\,10^{-12}\) | \(4.07\,10^{-6}\) | \(0.000868\) | 14 |
| \([10.40,10.42]\) | Major axis | \(1.94\,10^{-13}\) | \(1.62\,10^{-7}\) | \(0.000269\) | 18 |
| \([10.572,10.574]\) | Major axis | \(6.73\,10^{-14}\) | \(8.12\,10^{-8}\) | \(0.000267\) | 18 |

**What worked.** The incidence interpolation norm is below \(1.687\). Its high order and narrow wall windows bring the conormal error well below the small shadow-side sign margins that appeared in the scan. The proof supplies a phase locally in frequency and incidence. It leaves open whether one common phase attains the displayed best counts over each entire band.

Run the validated cases with the following commands, using Python with NumPy and python-flint.

~~~text
python ellipse-high-check.py 9.1702 .0002 all 14
python ellipse-high-check.py 9.50 .01 all 14
python ellipse-high-check.py 10.41 .01 axis 18
python ellipse-high-check.py 10.573 .001 axis 18 16
~~~

The optional last argument verifies the minimum over **all** real phases. It uses 128 closed interval rotations spanning \([0,\pi]\), with the sign-flip symmetry providing the remaining half of the circle.

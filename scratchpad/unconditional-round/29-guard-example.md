# A supercritical trial disk excluded by two measured angular moments

Take one planar traveling wave at \(k=1\), incident in the first coordinate direction, and its exact far field from the centered soft disk of radius \(b=32\). Consider **any** admissible sound-soft material contained in \(\overline Q=\overline B_{2.5}\). On \(\Omega=B_{3.6}\) choose \(\delta=0.05\). The fixed-column spectral test excludes every such filling. The estimates hold simultaneously over all real source phases:

\[
            T_\alpha>2\cdot10^{89},\qquad
       \|(\Delta\psi+\psi)_+\|_2\|f_\alpha\|_2/\delta<10^{76}.
\]

The trial region already has first Dirichlet eigenvalue below one. It therefore admits no strictly positive Helmholtz solution on its closure, as follows either by testing its positive Dirichlet ground state against such a solution or by the ground-state transform. Disk uniqueness is known independently. This example verifies the source-strength test outside the hypothesis of the positive comparison theorem. [Spectral test, equations (1) and (2)](29-source-spectrum.md) · [Weighted source comparison](30-source-pair.md)

## Source strength at every real phase

Use the outgoing fundamental solution \(iH_0^{(1)}/4\) and write \(H_m=H_m^{(1)}\). For order \(m\ge1\) use the real receiver superposition

\[
          V_m(r,\phi)=\frac{m!}{(a/2)^m}J_m(r)\cos(m\phi),
                 \qquad a=2.5 .
\]

It is a superposition of on-shell receiver planes by the Fourier–Bessel formula, with a complex scalar factor allowed. The Poisson integral bound \(|J_m(r)|\le(r/2)^m/m!\) gives \(\sup_{\overline Q}|V_m|\le1\). Its measurement from the actual complex charge is

\[
     C_m=\int V_m\,d\mu_b
         =4i\,i^m\,\frac{m!}{(a/2)^m}\,\frac{J_m(b)}{H_m(b)}.
\]

Indeed the coefficients at orders \(+m,-m\) coincide by reflection symmetry. Comparing the disk's outgoing Hankel coefficient \(-i^mJ_m(b)/H_m(b)\) with that of the fundamental-solution layer gives the formula. For the real charge column \(F_\alpha\) the same measurement is \(\Re(e^{i\alpha} C_m)\), because \(V_m\) is real. Every complex measure on \(\overline Q\) reproducing that column has total variation at least its absolute value. [Disk coefficient comparison](30-source-pair.md) · [Bessel integral representations](https://dlmf.nist.gov/10.9)

Directed-rounding evaluation gives

| Order | Component exceeding \(5\cdot10^{89}\) in absolute value | Component below \(10^{-180}\) in absolute value |
| --- | --- | --- |
| 204 | Real | Imaginary |
| 205 | Imaginary | Real |

For any \(\alpha\) at least one of \(|\cos\alpha|,|\sin\alpha|\) exceeds \(1/2\). Using its corresponding row gives \(T_\alpha>2\cdot10^{89}\) uniformly.

## Cutoffs, spectral count and infinite tail

Use radial cutoffs equal to one below each transition and zero above it. On the transition use \(1-10s^3+15s^4-6s^5\), where the transition coordinate \(s\) increases linearly from zero to one. Its first two derivatives in \(s\) are bounded by 2 and 15. Take the transition of \(\psi\) to be \([2.55,3.20]\) and that of \(\chi\) to be \([3.25,3.55]\). These compactly supported \(C^2\) cutoffs suffice for the basic spectral test. The radial Laplacian gives \(\|(\Delta\psi+\psi)_+\|_2<250\), \(\|\Delta\chi\|_\infty<170\), and \(\|\chi'\|_\infty<7\). The disk series for the continued total consists of the incident plane and, at each signed order \(m\), the outgoing term \(-i^{|m|}J_{|m|}(b)H_{|m|}(r)e^{im\phi}/H_{|m|}(b)\). It converges locally with derivatives for all \(r>0\). On the transition of \(\chi\) the verifier gives \(|U|<10^{68}\) and \(|\partial_r U|<10^{70}\), hence \(\|f_\alpha\|_2<2\cdot10^{72}\) by the triangle inequality and \(\sqrt{|\Omega|}<7\).

The count \(N_{\Omega}^{\le}(1.05)\) equals one, since the second disk mode has eigenvalue \(j_{1,1}^2/(3.6)^2>1.05\). For an explicit bracket, \(J_1(x)>0\) on \(0<x\le2\) by its alternating series, and the checker verifies \(J_1(3.75)>0\). Successive positive zeros of \(J_1\) have distance greater than \(\pi\): apply Dirichlet Poincaré to \(\sqrt{x}J_1(x)\), whose ODE potential on that interval is \(1-3/(4x^2)<1\). Positive zeros are simple, so \(j_{1,1}>3.75\). Also \(J_0(2.5)<0\), giving \(\lambda_1(B_{2.5})<1\) and \(\lambda_1(\Omega)<1\). Thus the upper spectral count permits at most one mode in the window, whereas the two independently bounded real phases require two. [Bessel zeros and interlacing](https://dlmf.nist.gov/10.21.i)

For the radial estimates put \(r_0=3.25\). Nicholson's integral shows that \(|H_m(r)|\) decreases in \(r>0\) and increases with nonnegative integer order \(m\). Up to order 419 evaluate the Bessel factors at \(r_0\) and \(b\), using the derivative recurrence \(2H_m'=H_{m-1}-H_{m+1}\). For the tail let \(N=420\). A majorant per signed order is

\[
        S_m=\frac{(b/2)^m}{m!}\frac{|H_m(r_0)|}{|Y_m(b)|},\qquad m\ge N.
\]

The checker verifies \(Y_N(b)<Y_{N-1}(b)<0\). The recurrence implies \(|Y_{m+1}(b)|\ge(2m/b-1)|Y_m(b)|\) inductively. At \(r_0\), \(|H_{m+1}|\le(2m/r_0+1)|H_m|\). Thus

\[
     \frac{S_{m+1}}{S_m}\le
       \frac{b}{2(N+1)}
       \frac{2/r_0+1/N}{\,2/b-1/N\,}=q<1/2 .
\]

The radial derivative majorant is \((1+m/r_0)S_m\) by the two adjacent orders. Both tails sum by geometric series, including the extra linear factor for the derivative. The calculation therefore includes all signed orders and the entire continuous transition interval. [Nicholson's integral](https://dlmf.nist.gov/10.9.E30)

Run the checker with `python scratchpad/unconditional-round/29-guard-check.py` from the repository root. It uses Python's standard library and system MPFR. Both Bessel function evaluations and conversion to scaled binary mantissas use explicit outward rounding. The remaining arithmetic uses rational upper and lower bounds. No shape sampling or discretization of the phases enters the certificate. [Checker](29-guard-check.py) · [GNU MPFR](https://www.mpfr.org/mpfr-current/mpfr.html)

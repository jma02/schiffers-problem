# Uniform native exterior error for every incident direction on the specified cubic

At \(k=16\), let \(z(t)=2e^{it}+.32e^{.22i-it}+.16e^{.85i-2it}+.045e^{-.41i-3it}\) bound \(D\). The [frozen bank](../../cubic-incidence-mfs448.npz) contains 448 exact dyadic complex sources and a \(448\times225\) complex coefficient matrix. Column labels are the integers \(l=-112,\ldots,112\) in order. For \(d_\alpha=(\cos\alpha,\sin\alpha)\) define the trial
\[
 \widetilde U_\alpha(x)=e^{16i d_\alpha\cdot x}
  -\sum_{j=1}^{448}\tfrac i4H_0^{(1)}(16|x-y_j|)
       \sum_{l=-112}^{112}c_{jl}e^{-il\alpha}.
\]
For every real \(\alpha\),
\[
 \sup_{\partial D}|\widetilde U_\alpha|<3.309\,10^{-11},\qquad
 \sup_{B_4(0)\setminus D}|\nabla(\widetilde U_\alpha-U_\alpha)|<3.197\,10^{-6}.
\]
This is the Euclidean norm of the complex Cartesian gradient. Every direction is a separate physical one-plane-wave problem. File SHA-256 is **72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39**.

## Reproduction

Use Python with NumPy and python-flint, or the existing workspace's bundled Python and flint. In the directory containing the frozen file and checkers run

~~~text
python cubic-incidence-modal-residual.py
python cubic-incidence-grid-fast.py
~~~

The [first checker](../../cubic-incidence-modal-residual.py) proves a purely Arb gradient bound \(2.997\,10^{-6}\) and writes a regenerable interval Fourier cache. Its incidence-grid calculation retains \(|n|\le640\), takes 1024 angular nodes, and pays the remaining wall Fourier coefficients absolutely. Taking the wall spectral absolute sum at each node bounds wall suprema; taking its Euclidean norm bounds parameter RMS. Divide by \(1-(112\pi/1024)^2/2\) before adding both tails, by scalar Bernstein and Hilbert-space duality. This gives \(F_0<4.578\,10^{-11}\) and \(G<2.997\,10^{-6}\) without binary64 transforms. A direct mode-triangle check gives \(G<8.75\,10^{-6}\). The [second checker](../../cubic-incidence-grid-fast.py) reads the cache and proves the displayed smaller wall-value bound. The [single-incidence proof](../../critical-ray-real-characteristics.md) supplies the physical constants and real wall geometry.

## Real wall residual and Fourier estimates

The exact incident modes are \(i^{|l|}J_{|l|}(16|z|)(z/|z|)^l\). Evaluate all modes at 4096 equispaced wall parameters and subtract the verified kernel matrix times the frozen strengths. For each source argument use Taylor degree 36 at the closest multiple of \(1/8\), at distance \(<.063\). The scalar fundamental solution has modulus \(<3\) in a complex radius-\(1/2\) disk about each tabulated real center, by the real Hankel energy and first-order ODE. The remainder is at most \(3(.126)^{37}/(1-.126)\) per source. All master Taylor coefficients are computed at 336 bits prior to the 144-bit interval matrices. The frozen sources lie within \(10^{-12}\) of the .9-scaled real wall nodes. The support about the origin exceeds 1.50, giving real clearance \(>.149999999\).

In \(|\Im t|\le1/32\) the two analytic wall coordinates each move by \(<.089\) and have modulus \(<2.62\). Every source argument has real part \(>.75\) on its native branch and differs from its real argument by \(<4\). The Hankel ODE gives fundamental-solution bound \(e^{4(1+1/.75)}/4<3000\). The incoming plane has modulus \(<e^{16(.089)}<8\) in this strip, uniformly in real incidence, so its individual angular projection is bounded by eight there. Thus \(M=225\cdot8+3000\sum_{jl}|c_{jl}|\) bounds the summed retained strip norms.

Put \(p=2048,\rho=e^{-1/32}\). The sum of all omitted or aliased wall derivative coefficients of order \(j\le2\) is at most \(4M p^j\rho^p/[1-\rho(1+1/p)^j]\), by summing the strip estimates on both sides. The omitted incident orders \(|l|>112\) have no sources. Their summed strip supremum is at most \(2v^{113}e^{v^2/114}/[113!(1-v/114)]\), \(v=8(2.62)\), by the two power series of \(\exp(8i[z e^{-i\alpha}+z^\#e^{i\alpha}])\). For derivatives multiply by \(j!32^j\) by Cauchy.

Keep \(|n|\le512\) in the wall angle and pay the actual larger-order spectral intervals in absolute value. The retained rectangle has degrees 512 in the wall angle and 112 in incidence. Evaluate each derivative at 4096 wall angles and 512 incidence angles. Periodic linear interpolation and trigonometric Bernstein bound the supremum by the discrete maximum divided by \([1-(512\pi/4096)^2/2][1-(112\pi/512)^2/2]\). For the parameter RMS take the Euclidean norm of the wall coefficients and use only the angular interpolation factor, applying scalar Bernstein via unit dual vectors. After restoring all tails the uniform wall suprema \(F_j\) are \(3.309\,10^{-11},3.509\,10^{-9},5.773\,10^{-7}\) for \(j=0,1,2\); the uniform normalized parameter RMS values \(R_0,R_1\) are \(<3.403\,10^{-12},2.634\,10^{-10}\).

The fast check uses explicit radix-two butterflies with all rotations bracketed to \(2^{-50}\) by Arb. One complex rotation and addition have absolute error at most \(2^{-46}\) times the two input magnitudes' sum, plus underflow. Induction on the disjoint input tree gives at most \(((1+2^{-46})^{28}-1)\) times the input absolute sum, with additive underflow below \(10^{-265}\) at the stated sizes. The implementation allows \(10^{-11}\) times this sum, includes the independent ball and cache-conversion errors, and inflates all nonnegative sums of fewer than four million binary64 numbers by \(1+10^{-7}\). The direct mode-triangle bound uses neither these transforms nor interpolation.

## Physical exterior gradient

Write \(m=1.225,M_s=2.775,L=2\pi M_s,h=1.50,r=2.53\). The exterior multiplier integrates squares on the wall. In the previous weighted conormal and energy estimates insert the normalized RMS values \(R_j\):
\[
 B=\sqrt{L/h}[rR_1/m+(.5+16r)R_0],\quad C=Lr(R_1/m)^2,\quad
 P=B+\sqrt{B^2+C},\quad E=\sqrt{C+(L/h)[rR_1/m+(.5+64)R_0]^2}.
\]
Here \(P\) bounds the weighted conormal norm, and \(E\) bounds the energy on \(B_4\setminus D\). Indeed \(ds\le M_sdt,\ |\partial_\tau f|\le|\partial_t f|/m\), and Cauchy gives \(\int|f|ds\le LR_0\) in the measuring-circle estimate.

In Maue's tangential singular integral use \(|f'(t+u)-f'(t)|\le\min(|u|F_2,2F_1)\). The kernel obeys \(|u||\nabla\Phi|\le c=8.3\pi/(8m)\). Split the integral at \(b=1/128\). The constant-density correction uses \(|z''|\le3.365\) as in the single-incidence proof. The resulting hypersingular bound is
\[
 W=2c[b F_2+2F_1\log(\pi/b)+\pi(3.365/m)F_1]+290F_0 .
\]
The exterior Calderón equation, smooth measuring-circle kernels and Dirichlet Green estimate therefore give
\[
 \sup|\nabla e|\le \sqrt2\,[\max(2W+41P+F_1/m,\,2\sqrt{L/h}P+20LR_0)
                   +1024E/\sqrt{2\pi}].
\]
Substitution using the full computed intervals gives an upper bound \(3.196502\,10^{-6}\).

**What worked.** One frozen bank handles the whole continuum of incident directions. Keeping RMS quantities inside integral estimates and splitting the hypersingular subtraction substantially reduced the error. **What failed.** The early 144-bit master Hankel table produced interval radii up to \(10^{-12}\) near the \(Y_0\) algorithm transition. Computing just that small table at 336 bits gave the required accuracy without changing the sources or strengths.

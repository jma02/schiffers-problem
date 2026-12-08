# Exact three-dimensional radial check of the contrast spectrum

Use the probability angular measure in space, for which the volume-work constant is \(c_k=k/(2\pi)\). Put a Dirichlet ball of radius \(a>0\) at the center of a concentric shell of outer radius \(b>a\), add the constant potential \(z\) in the shell, and write \(L=b-a\). The normalized constant angular input has norm one and gives the radial incident field \(j_0(kr)=\sin(kr)/(kr)\). It is also precisely the order-zero component of a single traveling plane. [Work normalization](327-nested-barrier.md)

Write \(s_z\) for its scattering eigenvalue and \(s_H=e^{-2ikb}\) for the hard outer sphere eigenvalue. For \(\operatorname{Im}z<0\) choose \(\gamma=\sqrt{z-k^2}\) with positive real part. The reduced radial field \(rU\) vanishes at \(a\) and satisfies \((rU)''=\gamma^2 rU\) in the shell. Its logarithmic derivative at \(b\) is \(D=\gamma\coth(L\gamma)\). Outside it is \((s_z e^{ikr}-e^{-ikr})/(2ik)\). Continuity of the reduced field and its derivative gives
\[
  \frac{s_z}{s_H}=\frac{D+ik}{D-ik},\qquad
  h_H(z)=\frac{i}{c_k}\big(\overline{s_H}s_z-1\big)
        =\frac{-2k}{c_k(D-ik)}.                                            \tag{1}
\]
The ratio extends across the poles of \(D\), where it equals one. For real \(z\), \(-\operatorname{Im}h_H(z)=|s_z-s_H|^2/(2c_k)\), fixing the sign and the density factor \(1/(2\pi c_k)\). On the positive real and negative imaginary rays, namely \(z\to+\infty\) and \(z=-iY\), \(Y\to\infty\), \(D/\gamma\to1\) exponentially. Thus \(h_H(z)=-4\pi/\gamma+O(|\gamma|^{-2})\). The hard radial total has \(\partial_r U_H(b)=e^{-ikb}/b\), giving \(M=\int_{\partial B_b}|\partial_r U_H|^2=4\pi\). Since \(\partial_b s_H=-2ik s_H\), (1) also gives \(s_z=s_H-(\partial_b s_H)/\gamma+O(|\gamma|^{-2})\).

## The attractive tail by real integration

Write \(f(s)=|s_s-s_H|^2\), where the real argument is the shell contrast. At contrast \(-s\), put \(q=\sqrt{k^2+s}\). Then
\[
 f(-s)=\frac{4k^2}{q^2\cot^2(Lq)+k^2},\qquad ds=2q\,dq.
\]
For a complete period \([q_n,q_{n+1}]\), \(q_n=n\pi/L\), bound the leading \(q\) in \(8qk^2/(q^2\cot^2(Lq)+k^2)\) by the period endpoints and do the same in the denominator. For fixed \(Q>0\),
\[
 \int_{q_n}^{q_{n+1}}\frac{k^2\,dq}{Q^2\cot^2(Lq)+k^2}
           =\frac{\pi}{L}\frac{k}{Q+k},
\]
by the tangent substitution over two half periods. Hence the contribution of each large full period is \(8\pi k/L+O(1/n)\); a partial period contributes \(O(1)\). Summation gives
\[
 \int_0^T f(-s)\,ds=8k\sqrt T+O(\log T).
\]
The coefficient is \(4c_kM\). At positive contrast \(s>k^2\), the squared denominator equals \(D^2+k^2=s+(s-k^2)\operatorname{csch}^2(L\sqrt{s-k^2})\). Therefore \(\int_0^T f(s)\,ds=4k^2\log T+O(1)\). For a physical traveling plane this attractive integral for the radial channel bounds the squared full-column integral below by orthogonality of partial waves. For completeness the hard *plane* coefficient is explicit. With \(x=kb\) and outgoing spherical Hankel functions \(h_l^{(1)}\), the regular radial solution in partial wave \(l\) is \(j_l(kr)-j_l(x)h_l^{(1)}(kr)/h_l^{(1)}(x)\). Its outward derivative at \(b\) is \(-ik/[x^2 h_l^{(1)}(x)]\) by the spherical Wronskian. The plane-wave expansion and Legendre orthogonality give
\[
 M_{\rm plane}=\frac{4\pi}{x^2}\sum_{l\ge0}\frac{2l+1}{|h_l^{(1)}(x)|^2}
   \ \ge\ 4\pi\left(1+\frac{3x^2}{1+x^2}\right).
\]
The written lower bound keeps the monopole and dipole. Thus the full-plane tail constant in the general result exceeds the radial value at every positive outer radius.

## The signed integral at zero

The central contrast has \(s_0=e^{-2ika}\). The symmetric integral obeys
\[
 \int_0^\infty\frac{f(s)-f(-s)}{s}\,ds
       =2\pi c_k\operatorname{Re}h_H(0)
       =-2\pi\sin(2kL).                                                     \tag{2}
\]
For the first equality use the real part of the lower half-plane spectral representation of (1). The density is \(f/(2\pi c_k)\) on the real line by analytic continuation across each finite real contrast. The tails just proved imply that its integral against \(1/|t|\) converges outside any neighborhood of zero. The real affine constant in the unsubtracted Cauchy representation vanishes by (1) along \(-iY\). Taking the real part at zero gives a symmetric principal value. Pairing \(s\) and \(-s\) makes the integrand bounded at zero since \(f\) is differentiable there. This same subtraction works for any contrast comparison having the real-axis regularity and the tail bounds of the contrast-spectrum argument.

If \(kL\in\pi\mathbb N\), the two radial hard endpoints match, \(f(0)=0\), and the two nonnegative integrals in (2) are separately finite and equal. Their densities alternate in order infinitely often. At \(qL=n\pi\) one has \(f(-s)=0\), while at \(qL=(n+1/2)\pi\) one has \(f(-s)=4\). For all sufficiently large \(s\), \(0<f(s)<4\). The equality here is a match of one physical partial wave; no full traveling-plane match of two distinct balls is asserted.

## A distinguishable pair reverses the ordering for the entire traveling plane

Keep the hard inner radius \(a=1\), outer radius \(b=2\), and prescribe \(e^{ikd\cdot x}\). Here use the observable of the contrast sum rule, \(D(z)=\|p_z-p_0\|_2^2\), referenced to the original inner ball. At the **same wavenumber \(k=1/10\)** the full columns satisfy the following strict bounds.

| Strength \(s\) | Attractive \(D(-s)\) | Repulsive \(D(s)\) |
|---|---|---|
| \(10\) | \((0.039380,0.039381)\) | \((0.018750,0.018751)\) |
| \(20\) | \((0.000295,0.000296)\) | \((0.024092,0.024093)\) |

The hard endpoints are distinguishable since their monopole eigenvalues differ in squared modulus by \(4\sin^2(k(b-a))>0\). Rotational invariance gives the same inequalities for every prescribed direction. Thus a distinguishable pair of ordinary Dirichlet walls exhibits the sign reversal required at a match. The equal logarithmic integrals in the contrast theorem impose a separate condition.

The choice of strengths comes from the zero-frequency scattering length \(A_z\). The radial static exterior total is \(1-A_z/r\). Matching its reduced field \(r-A_z\) and its derivative to the shell gives, with \(x=L\sqrt s\),
\[
 A_s-a=L(1-\tanh(x)/x),\qquad A_{-s}-a=L(1-\tan(x)/x).
\]
At \(x=\pi\) the attractive shift has larger modulus. At the root of \(\tan x=x\) in \((\pi,3\pi/2)\) it has smaller modulus. Both comparisons persist on open intervals. On any fixed enclosing sphere the zero-frequency exterior Dirichlet-to-Neumann map is the decaying Laplace map. The annular problem with no shell potential is coercive there; a shell strength adds a compact form perturbation on the bounded variational space. Exceptional attractive strengths at zero are therefore discrete, including possible decaying higher angular modes. Off this set the acoustic solutions converge in local \(H^1\) to the static solution as \(k\downarrow0\). Indeed the outgoing exterior Dirichlet-to-Neumann map on the enclosing sphere is continuous at zero in \(H^{1/2}\to H^{-1/2}\) (use the invertible static single layer and its small-\(k\) perturbation), and the incident load tends to that of the constant one. Green representation on that sphere gives convergence of the physical scattered amplitudes to \(-A_z\), uniformly in observation angle. The normalized column is \(2ik\) times that amplitude in space. Consequently \(D(z)/(4k^2)\to |A_z-a|^2\) for a *traveling plane*. The verifier checks that the four rational example strengths are nonexceptional and give both strict static comparisons; hence the reversal also persists at every sufficiently small common positive \(k\).

The [outward interval verifier](331-contrast-control.py) checks the finite \(k\) table directly. For order \(l\) solve \(v''=[l(l+1)/r^2+z-k^2]v\), \(v(1)=0,\ v'(1)=1\). Put \(x=kb=1/5\), \(\psi_l=xj_l(x)\), \(\chi_l=xy_l(x)\). At \(r=b\) set \(A=k v\psi_l'-v'\psi_l\), \(B=k v\chi_l'-v'\chi_l\). The scattering eigenvalue is \(-(A-iB)/(A+iB)\). The angular addition theorem gives the exact squared full-column difference \(\sum_{l\ge0}(2l+1)|s_l(z)-s_l(0)|^2\) for probability angular measure. The verifier sums orders zero through eight by enclosing the radial transfer on sixteen intervals of length \(1/16\). Taylor coefficients are rational. On each complex disk of radius \(1/4\) around the left endpoint the first-order system for \((v,v'/16)\) has norm at most 16. Each unit transfer column has norm less than \(e^4<64\) there. Cauchy's estimate bounds the degree-32 Taylor remainders in \(v,v'\) by \(64,1024\) respectively times \((1/4)^{33}/(1-1/4)\). The same transfer at \(k=0\) checks \(v'(b)+(l/b)v(b)\ne0\), excluding a decaying static solution.

For \(l\ge9\) the radial equation has positive coefficient throughout the shell at all four tested strengths and at strength zero. Both \(v(b)\) and \(v'(b)\) are positive. At \(x=1/5\), the alternating series gives \(0<\psi_l\le x^{l+1}\) and \(|\psi_l'|\le(l+2)x^l\). The sequence \(-\chi_l\) is positive and increasing from order one, with \(-\chi_1>1\), by the three-term recurrence and \(-\chi_0=\cos x\). Hence \(\chi_l'=\chi_{l-1}-(l/x)\chi_l>(l/x-1)|\chi_l|\). Using \(v,v'>0\) in the exterior determinant gives
\[
 |s_l(z)-1|\le2\max\{ |\psi_l|/|\chi_l|,\ |\psi_l'|/\chi_l'\}
             \le 4x^{l+1}.
\]
The omitted tail in the squared column difference is at most \(64\sum_{l\ge9}(2l+1)x^{2l+2}<10^{-10}\). At zero energy the same positivity in the shell rules out every remaining decaying mode. Run the complete check from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/331-contrast-control.py
~~~

## Two negative directions can genuinely be accessed by one traveling plane

The volume resolvent test in the [contrast theorem](331-contrast-spectrum.md)
requires two negative directions on the subspace generated by the real and
imaginary parts of the prescribed native field. Distinct hard spheres can
pass this test. In three dimensions take \(k=1\), inner radius \(a=17\),
and outer radius \(b=20\). Their hard monopoles already differ by
\(2|\sin 3|>0\).

Use the two physical inputs \(\delta_d,JS_a\delta_d\) spanning the same
two channels as the native quadratures. The scaled Hermitian real part of
the hard overlap \(iS_a^*(S_b-S_a)\) on this input pair has diagonal entries
\(R=\sum_{\ell\ge0}r_\ell\) and off-diagonal entries \(T,\bar T\), where
\[
 r_\ell=-(2\ell+1)\Im[\bar s_\ell(a)s_\ell(b)],\qquad
 T=\sum_{\ell\ge0}(-1)^\ell\bar s_\ell(a)r_\ell .
\]
Indeed \(s_\ell(x)=-\bar h_\ell^{(1)}(x)/h_\ell^{(1)}(x)\), and antipodal
conjugation of the real zonal coefficient contributes \((-1)^\ell\).
The verifier gives \(R+|T|<-13\). To check its tail, the Poisson integral
for the regular spherical Bessel function gives
\(|j_\ell(x)|\le x^\ell/(2\ell+1)!!\). The spherical Hankel modulus
is at least \(1/x\) by Nicholson's integral and monotonicity in order
starting at \(1/2\). Thus \(|s_\ell(x)-1|\le2x^{\ell+1}/(2\ell+1)!!\).
Beyond degree 59 the resulting bound for each of the two sums starts at
\(4b^{61}/119!!\), with successive ratio at most \(b/121\).
Through degree 59 the reduced Hankel functions \(xe^{-ix}h_\ell^{(1)}(x)\)
have rational real and imaginary parts at both integer arguments.
The recurrence and the interval enclosure of the single phase \(e^{-2ix}\)
give the reported bound. [Bessel integral representations](https://dlmf.nist.gov/10.9)
· [Code for both full-plane checks](331-contrast-control.py)

At sufficiently large real positive shell strength the two-channel overlap
is therefore still negative definite by hard-endpoint convergence. The
two-potential identity puts two negative directions in the compressed
resolvent on this plane's generated subspace for an actual distinguishable
pair. A universal upper bound of one on that index would be false.

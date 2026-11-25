# A sharp physical noise scale on a fixed analytic strip or Gevrey ball

Fix a disk radius $a>0$, a frequency $k>0$, and an arbitrary prescribed plane-wave direction $d$. For any $s\ge1$, $\sigma>0$ and small fixed $\rho>0$, put $t_n=\rho n^{-3}\exp(-\sigma n^{1/s})$. Consider the two radial graphs

\[
r_\pm(\theta)=a\frac{1\pm t_n\cos(n\theta)}{\sqrt{1+t_n^2/2}},\qquad n\longrightarrow\infty.
\]

These are explicit sound-soft single-component analytic obstacles of area $\pi a^2$, uniformly strictly convex for all sufficiently large $n$. Their perturbations are uniformly bounded in the Fourier Gevrey norm $\sum_j (1+|j|)^3e^{\sigma |j|^{1/s}}|\hat h_j|$. In particular $s=1$ gives a common fixed strip of holomorphy and bounded derivatives there through order three. Both obstacles approach the same disk in every ordinary smooth norm. Their filled Hausdorff distance is comparable to $a t_n$. For the lower bound use a radial ray of maximal gap and the uniformly Lipschitz radial gauges of these graphs. The gap function at the true physical frequency obeys the two-sided asymptotic

\[
\log\frac{\|F_+(\cdot,d)-F_-(\cdot,d)\|_{L^2(S^1)}}{t_n}
=-n\log n+(1+\log(ka))n+O(\log n).
\tag{1}
\]

All constants are uniform in the incident direction. The same upper estimate holds for the uniform norm in both illumination and observation angles. Thus every positive-order Hölder guarantee for recovering the shape fails on this fixed compact class even with access to the whole column. In terms of data noise $\delta\downarrow0$ the minimax Hausdorff uncertainty is at least

\[
\exp\!\left[-(\sigma+o(1))\left(\frac{\log(1/\delta)}{\log\log(1/\delta)}\right)^{1/s}\right].
\]

Choose the first $n$ at which the upper bound in (1) is below $2\delta$ and expose the midpoint of the two full noisy columns. At least one admissible truth then incurs half their Hausdorff distance. This is an explicit deterministic pair at every scale; (1) describes its actual full-column gap, without asserting a matching minimax upper bound for the whole class.

## 1. Angular selection and a uniform two-index bound

Use Fourier convention $F(\omega,\alpha)=\sum_{m,\ell}F_{m\ell}e^{im\omega-i\ell\alpha}$. A simultaneous rotation of the obstacle and both directions leaves the far field unchanged. The $n$-fold symmetry imposes $m-\ell\in n\mathbb Z$. Rotation by $\pi/n$ interchanges the two members, so their difference retains precisely the possibly nonzero channels $m-\ell\in(2\mathbb Z+1)n$. Every differing channel therefore has $|m|+|\ell|\ge n$.

For the coefficient estimates complexify the radial amplitude $t$ using $r_t=a(1+t\cos n\theta)(1+t^2/2)^{-1/2}$. There are fixed $c,C>0$ such that on $|t|\le r_n^*=cn^{-3}$,

\[
|F_{m\ell}(t)|\le C(1+|m|+|\ell|)^C
 \frac{A_n^{|m|+|\ell|}}{|m|!\,|\ell|!},\qquad A_n=(ka/2)(1+O(n^{-3})).
\tag{2}
\]

Here analyticity and the radius in (2) have a physical-domain proof. Pull back to a fixed annulus about $S_a$ by a radial cutoff of $r_t-a$, equal to zero on a fixed outer sphere. At $t=0$ the outgoing Dirichlet problem on the annulus, with the exact outer Dirichlet-to-Neumann map, is invertible. The pulled-back coefficient variations in $L^\infty$ are $O(n|t|+|t|^2)$ and holomorphic in $t$. The annular solution and its boundary conormal therefore have uniformly bounded analytic solution operators from $H^{1/2}$ to $H^1$ and $H^{-1/2}$, respectively. The complex parameter is solely an analytic continuation of this fixed-domain problem. For the regular incident harmonic $J_{|\ell|}(k r)e^{i\ell\theta}$ the boundary trace on the radial graph is bounded in $H^1$ by $C(1+|\ell|)^C A_n^{|\ell|}/|\ell|!$, and its conormal including boundary Jacobian satisfies the same bound. This follows directly from the power series for $J_j$ and its derivative, $|r_t|\le a(1+C n^{-3})$, $|r_t'|\le C$, and $|r_t|\ge a/2$. For the total conormal, add the outgoing conormal of the Dirichlet correction to the incident one.

Extracting outgoing receiver order $m$ pairs this total conormal with $J_{|m|}(kr_t)e^{-im\theta}$ times known factors of fixed modulus. This is the single-layer far-field formula on the real slice and extends analytically in $t$. The $H^{1/2}$ norm of the receiver test has the same factorial bound with $m$ in place of $\ell$. This proves (2), retaining the essential base $ka/2$ up to $1+O(n^{-3})$. [Bessel power series](https://dlmf.nist.gov/10.2.E2)

By the Cauchy estimate, the difference at $t_n,-t_n$ in (2) costs at most $C|t_n|/r_n^*$ times its right hand side. Summing first over $|m|+|\ell|=j$ and then over $j\ge n$ bounds the uniform difference by $C |t_n| n^C (2A_n)^n/n!$. This gives the upper half of (1).

## 2. One surviving receiver mode at the same prescribed incidence

Set $m=\lfloor n/2\rfloor$ and $\ell_0=m-n$. The first derivative of $F_{m,\ell_0}(t)$ at the undeformed disk is nonzero. The disk conormal for each normalized regular incident harmonic of order $\ell$ is a fixed nonzero constant times $e^{i\ell\theta}/H_{|\ell|}^{(1)}(ka)$, by the Bessel Wronskian. The Hadamard formula pairs it with the reciprocal receiver conormal and speed $a\cos(n\theta)$. Thus

\[
|F'_{m,\ell_0}(0)|=\frac{c_{a,k}}{|H_m^{(1)}(ka)H_{n-m}^{(1)}(ka)|}
\asymp m(n-m)\frac{(ka/2)^n}{m!(n-m)!}.
\]

The constants include the fixed Fourier and far-field normalizations. The second comparison holds for all large $n$ at fixed $ka$ by large-order Hankel asymptotics. The odd Taylor remainder after $2t_n F'(0)$ is at most $C(|t_n|/r_n^*)^3$ times the bound in (2). Its ratio to the displayed leading term tends to zero since $n^C t_n^2\to0$ and $(2A_n/(ka))^n$ is bounded. [Wronskian](https://dlmf.nist.gov/10.5.E3) · [Large-order Hankel asymptotics](https://dlmf.nist.gov/10.19.E2)

At this output $m$ all other contributing incident orders satisfy $|\ell|\ge n+m$. Their absolute sum is bounded using (2), the odd Cauchy estimate, and the factorial tail in $\ell$. Relative to the $\ell_0$ term it tends to zero faster than every inverse power of $n$. In particular they cannot cancel the leading term at **any fixed incidence**, whose Fourier phase has unit modulus. A single Fourier coefficient lower bounds the $L^2$ norm of the physical difference. Stirling's formula at $m=\lfloor n/2\rfloor$ gives (1).

## 3. Exact finite observations and geometric resolution

A separate deterministic bound applies to $M$ arbitrary continuous real readings, including nonlinear readings. Use the first $M+1$ nonconstant real sines and cosines on the boundary, so their maximum degree $b$ is at most $\lceil (M+1)/2\rceil$. For $v\in S^M$ take the radial perturbation $h_v=t\sum_{j=1}^{M+1}v_j e_j$, $t=c(1+b)^{-4}e^{-\sigma b^{1/s}}$. The Fourier norm above stays uniformly bounded by Cauchy–Schwarz, and the $C^2$ perturbations are small. Divide the radius by its common positive area normalizer; orthonormality and zero mean make it independent of $v$. Borsuk–Ulam supplies $v$ with identical $M$ readings for $v$ and $-v$. Their filled Hausdorff distance is at least $c't$ from the fixed $L^2$ norm and the uniform radial gauge bound. Therefore even noiseless spatial resolution $h\downarrow0$ needs $M\gtrsim (\log(1/h))^s$ on this fixed class.

The full columns in the preceding finite-observable construction can also be distinguished geometrically. Both star-shaped graphs lie in a sufficiently narrow fixed annular collar of $S_a$. Their union and intersection are star shaped and have connected exterior. A full-column equality would turn each nonempty component of their difference into a Dirichlet Helmholtz room: the field of the missing wall vanishes on its own wall and on the accessible outer boundary by common-exterior uniqueness. Its zero extension is an admissible Dirichlet test; here the boundaries are real-analytic finite trigonometric graphs with finitely many crossing points. Radial Poincaré in the narrow annular collar excludes the fixed $k^2$ as a Dirichlet eigenvalue. The much more precise two-sided scale in (1) used the explicitly symmetric pair instead.

**What worked.** The pair's common rotational symmetry puts the entire nonlinear far-field difference past total angular order $n$, and rotation through half a period removes the multiples of $2n$. A matched Hankel derivative survives at every single prescribed incidence. **What failed.** An ordinary absolute shape-Taylor remainder of order $t_n^3$ could exceed the desired $t_n(C/n)^n$ by many orders. The complex parameter estimate must retain both angular factorials in the nonlinear remainder.

An independent review checked the complex analytic radius, the retained factorial bases and possible cancellation from unused incident orders. An additional deterministic Arb check of the exact balanced derivative at $ka=2$ gave the following enclosure midpoints. Every displayed rounded result has absolute error below $6\cdot10^{-10}$. The ratio is the exact reciprocal Hankel product divided by its leading factorial term including $\pi^2$.

| Perturbation order | Ratio |
|---:|---:|
| 12 | 0.662914891 |
| 24 | 0.833054679 |
| 48 | 0.916637968 |
| 96 | 0.958330052 |
| 192 | 0.979166274 |
| 384 | 0.989583285 |

This numerical experiment checks the large-order balanced linearized coefficient. The odd analytic Taylor estimate above is required for the full nonlinear result. [Arb script](fixed_strip_disk_modes.py)

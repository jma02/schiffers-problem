# Radius and soft or hard type of a sphere from one incidence and angular intensity

Let a sphere in three dimensions have arbitrary unknown center, radius \(a>0\), and one of the two uniform wall conditions Dirichlet or Neumann. Fix any \(k>0\) and a single incoming plane wave direction \(d\). Measure the intensity \(I(v)=|F(\omega,d)|^2\), where \(v=\omega\cdot d\), on any nonempty open subinterval of \((-1,1)\). The intensity determines the radius and the wall condition. The center is intrinsically invisible to these measurements. The formulas below give two distinct high-order signatures directly from the analytically continued intensity. All reconstructive statements here assume the true obstacle and the rival are spheres.

## The two signatures

The centered sphere far field \(f_B(z,v)\) with \(z=ka\) and type \(B\) is entire in \(v\). The translation factor has unit modulus on physical directions. Thus the measured intensity continues as the entire function \(f_B(z,v)\overline{f_B(z,\bar v)}\), which stays nonnegative on the real interval \(v>1\). Its nonnegative square root there is the ordinary modulus of the continued centered field. Then
\[
 z=\lim_{v\to+\infty}\frac{\log\sqrt{I(v)}}{\sqrt{2v}}.
\]
Having obtained \(a=z/k\), put \(w=z\sqrt{2v}\). The second coefficient gives
\[
 \lim_{v\to+\infty}w\left(1-\frac{\sqrt{I(v)}}{a\cosh w}\right)
 =\begin{cases}z^2 & B=D,\\ z^2+2 & B=N.\end{cases}
\]
This continuation uses exact data and gives no noise bound. Section 3 replaces continuation by a finite measurement on a prescribed compact radius band.

## Partial waves with controlled first correction

Write \(h_n=j_n+i y_n\). For a centered sphere,
\[
 f_B(z,v)=\frac{i}{k}\sum_{n\ge0}(2n+1)T_{n,B}P_n(v),\qquad
 T_{n,D}=j_n/h_n,\quad T_{n,N}=j_n'/h_n'.
\]
Fix \(z>0\). Set \(A_n=z^{2n+1}/[(2n+1)!!(2n-1)!!]\). At large degrees write \(q_D=j_n/y_n\), \(q_N=j_n'/y_n'\). Their expansions are
\[
 q_D=-A_n[1-z^2/(2n)+O_z(n^{-2})],\qquad
 q_N=A_n[1-(1+z^2/2)/n+O_z(n^{-2})].
\]
Indeed, the power series of \(j_n\) and \(y_n=(-1)^{n+1}j_{-n-1}\) give the relative factors \(1-z^2/[2(2n+3)]+O_z(n^{-2})\) and \(1+z^2/[2(2n-1)]+O_z(n^{-2})\) on their leading terms. Each of the second series' consecutive term ratios in modulus is \(|z|^2/[4(j+1)|j+1/2-n|]\le C_z/n\), by splitting at \(j=n/2\). Derivative recurrences \(j_n'=n j_n/z-j_{n+1}\), \(y_n'=-(n+1)y_n/z+y_{n-1}\) give the extra factor \(-n/(n+1)[1+O_z(n^{-2})]\) in \(q_N/q_D\). Since \(iT=(q+iq^2)/(1+q^2)\), these same two-term asymptotics apply to \(iT\), now with a complex remainder. The bounds hold uniformly on small complex neighborhoods of any positive \(z\) by the very same series and recurrences. [Spherical Bessel series](https://dlmf.nist.gov/10.53) and [derivative identities](https://dlmf.nist.gov/10.51)

The leading monomial of \(P_n(v)\) is \(L_n(v)=\binom{2n}{n}(v/2)^n\). For real \(v>1\), the Laplace integral for \(P_n(v)\) expanded in even powers of the cosine yields
\[
 (1-v^{-2})^{n/2}L_n(v)\le P_n(v)\le L_n(v).
\]
In detail, after dividing out \(v^n\), the integral is a positive linear combination of \((1-v^{-2})^j\), \(0\le j\le n/2\), and its value for that base set to one is the leading coefficient of \(P_n\). [Legendre integral representation](https://dlmf.nist.gov/14.12)

Crucially, \((2n+1)A_n L_n(v)/k=a\,w^{2n}/(2n)!\). The absolute relative error in replacing all \(P_n\) by \(L_n\), with this positive majorant summed over degrees, is \(O(v^{-2}w)=O_z(w^{-3})\): for \(v\ge2\) the relative error in degree \(n\) is at most \(Cn/v^2\). Low finite-degree exceptions are negligible compared to \(\cosh w\). Finally,
\[
 \sum_{n\ge1}\frac{1}{n}\frac{w^{2n}}{(2n)!}
 =\cosh w\,[2/w+O(w^{-2})],\qquad
 \sum_{n\ge1}\frac{1}{n^2}\frac{w^{2n}}{(2n)!}=O(w^{-2}\cosh w).
\]
These follow from \(1/n=2/(2n+1)+O(n^{-2})\), the series for \(\sinh w/w\), and \(n^{-2}\le12/[(2n+1)(2n+2)]\). Substituting in the partial wave expansion gives \(f_D/(-a\cosh w)=1-z^2/w+O_z(w^{-2})\) and \(f_N/(a\cosh w)=1-(z^2+2)/w+O_z(w^{-2})\). Taking moduli proves both signatures.

## A deterministic finite intensity bank on any compact positive radius band

Fix \(0<z_0<z_1<\infty\) and any closed observation interval \(J\) of positive length in \((-1,1)\). For all sufficiently fine equally spaced meshes of \(J\), their intensity samples distinguish **every** two positive radii in \([z_0,z_1]\) and the unknown labels, at every sphere center. This conclusion provides existence of a spacing threshold. The proof does not compute its value.

First, \(\partial_z I_B(z,\cdot)\) cannot vanish identically on \(J\). In the large-degree expansion above, Cauchy's estimate on the holomorphic normalized coefficient gives \(\partial_z(iT_{n,B}/A_n)=O_z(n^{-1})\). Differentiating \(A_n\) contributes \((2n+1)/z\). Summing the differentiated series on the positive real axis as above yields \(\partial_z f_B/f_B=(w+O_z(1))/z\) for large \(v\); the real part is strictly positive, as is \(\partial_z I_B\). If the derivative vanished on \(J\), analytic continuation would contradict this asymptotic.

For a fixed type \(B\), include every divided difference \((I_B(x,\cdot)-I_B(y,\cdot))/(x-y)\) and its diagonal value \(\partial_z I_B(x,\cdot)\) in a family of functions on \(J\), for \(x,y\in[z_0,z_1]\). Also include all mixed differences \(I_D(x,\cdot)-I_N(y,\cdot)\). The resulting family is compact in \(C^1(J)\) by continuous dependence of the locally convergent series and its derivatives. Each member is nonzero by the two signatures and the derivative test. Its minimum sup norm \(m\) over this compact family is positive; its maximum first derivative sup norm \(M\) is finite. A mesh containing the endpoints and having spacing less than \(m/(1+M)\) therefore samples every member away from zero. This gives uniform one-incidence separation on the band, with differences within one type normalized by radius difference.

**What worked.** On the nonphysical positive real axis the Legendre factors are positive. The high-order radial reflections for the two labels are opposite in sign and differ in magnitude at the next order. The measured intensity retains this latter difference. A compact divided-difference argument then gives a finite deterministic physical aperture bank without complex observation directions.

**What failed.** Translating any sphere by an arbitrary vector leaves all of these intensity measurements fixed. The leading growth records the radius alone; resolving the unknown type requires the second coefficient or the finite-band separation argument. The proof does not transfer the two coefficients to a nonspherical obstacle.

The accompanying `sphere_intensity_check.py` evaluates the two normalized corrections by the radial power series and Legendre recurrence. At \(w=512\) it gives \(0.999041,2.991217\) for the predicted \(1,3\) at \(z=1\), and \(15.753295,17.687617\) for the predicted \(16,18\) at \(z=4\). These are floating-point checks of the analytic limits.

## Extension to an unknown real constant Robin parameter

Suppose one also allows \(\partial_r U+\beta U=0\), with any finite real constant \(\beta\) and the outward radial derivative. Set \(t=a\beta\). The measured open-aperture intensity still determines the radius and now determines whether the sphere is Dirichlet or Robin, including the exact value of \(\beta\) in the latter case. The result continues to allow an unknown center.

For the Robin wall take the radial ratio
\[
 q_t=\frac{z j_n'+t j_n}{z y_n'+t y_n}.
\]
At fixed \(t\), the two derivative recurrences used in Section 2 replace the extra factor \(-n/(n+1)\) in \(q_N/q_D\) by \(-(n+t)/(n+1-t)\), still with relative error \(O(n^{-2})\). The leading type therefore still gives \(z\), and the normalized correction becomes \(z^2+2-4t\). This determines \(t\) uniquely among finite Robin parameters. Dirichlet gives the same second coefficient exactly when \(t=1/2\).

At this exceptional value put \(\nu=n+1/2\). Then
\[
 \frac{q_{1/2}}{q_D}=\frac{A}{B},\qquad
 A=zJ_\nu'/J_\nu,\qquad B=zY_\nu'/Y_\nu.
\]
At half-integer \(\nu\), \(Y_\nu\) is a constant multiple of \(J_{-\nu}\). The power series give
\[
 A=\nu-\frac{z^2}{2(\nu+1)}+O_z(\nu^{-3}),\qquad
 B=-\nu+\frac{z^2}{2(\nu-1)}+O_z(\nu^{-3}).
\]
For either order \(l=\pm\nu\), after division by the leading monomial the series is \(1-z^2/[4(l+1)]+z^4/[32(l+1)(l+2)]+O_z(\nu^{-3})\), also after applying \(z\partial_z\) to the remainder. In its logarithmic derivative the potential order-\(\nu^{-2}\) terms cancel. Consequently \(A+B=z^2/\nu^2+O_z(\nu^{-3})\), and \(-A/B=1+z^2/\nu^3+O_z(\nu^{-4})\). At each large degree the real parts of the two leading radial coefficients are opposite, and the Robin excess over the Dirichlet magnitude divided by \(A_n\) is \(z^2/n^3+O_z(n^{-4})\). The imaginary parts divided by \(A_n\) are \(O_{M,z}(n^{-M})\) for every fixed \(M\), from the explicit expression for \(iT\).

The same even-exponential series calculation as in Section 2 now gives, for the two candidate intensities at the already recovered \(z\),
\[
 \lim_{v\to\infty}w^3\frac{\sqrt{I_{1/2}(v)}-\sqrt{I_D(v)}}{a\cosh w}=8z^2>0.
\]
Indeed, \(n^{-3}=8/[(2n+1)(2n+2)(2n+3)]+O(n^{-4})\), and shifting the exponential series by three terms yields the factor \(8/w^3\). The Legendre-factor substitution error for this *difference* has the additional original factor \(O(n^{-3})\) and is \(O(v^{-2}w^{-2})\). Normalized imaginary parts are negligible to every inverse power of \(w\), so taking the two moduli preserves the displayed limit. The Dirichlet candidate is therefore distinguished even at the exceptional parameter. A compact radius interval by itself gives no uniform separation from Robin conditions with arbitrarily large \(|\beta|\), which converge pointwise in each angular channel to the Dirichlet condition.

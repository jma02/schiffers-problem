# Summing a surface Born series to a sound-soft wall at one frequency

Fix a measured wave number \(k>0\) in three dimensions and one incident plane wave. Let \(K\Subset D\) be two specified smooth sound-soft solids. The argument allows nonsymmetric and disconnected obstacles with connected exteriors. On the outer wall \(\Gamma=\partial D\) choose a strictly positive smooth weight \(q\). A surface interaction of strength \(tq\) in the known inner background connects the uncoated obstacle \(K\) at \(t=0\) to the Dirichlet wall of \(D\). The uncoated Taylor coefficients are computed from this model. The measured far field of an unknown obstacle supplies only its actual column.

**Result.** For smooth walls a single explicit sequence of finite linear combinations of the zero-coupling Born coefficients converges to the complete Dirichlet endpoint column faster than every inverse power of the order. The constants depend on the pair. The shell may have a Dirichlet eigenvalue exactly at \(k^2\), of arbitrary multiplicity. Any angular receiver, including a spheroidal one, can be applied before doing the summation.

## Boundary operators and compatibility

Use the normalization \(U=I+e^{ikr}F/r+O(r^{-2})\). Write \(M\) for the outgoing Green single-layer trace on \(\Gamma\) in the exterior of \(K\), and \(B\) for its outgoing angular amplitude. Set \(A=\sqrt q M\sqrt q,\ C=B\sqrt q,\ h=\sqrt q\,U_K|_\Gamma\) on \(L^2(\Gamma)\). The far-field change is \(-tC(I+tA)^{-1}h\). Its coefficients at zero are \(b_{j+1}=(-1)^{j+1}CA^jh\). Outgoing flux gives \(\operatorname{Im}A=kC^*C\). Rellich and the trace identity give \(\ker C=\ker A=\ker A^*\). The common nullspace consists of weighted conormals of resonant shell eigenfunctions. Green's identity with the physical field gives \(h\perp\ker A^*\). Equivalently, extend the outer total field by zero inside the enclosing wall. The difference with \(U_K\) is an outgoing single layer and its trace gives \(Av_0=h\), with \(v_0\) the appropriately signed, weighted outer flux up to an element of the kernel. Its far field gives \(F_D-F_K=-Cv_0\). These identities and their signs are derived in the [distorted first Born proof](soft-nested-distorted-born-and-single-wave-stopping.md).

On a smooth closed wall the singular part of \(A\) is the free single layer of order \(-1\) with positive principal symbol \(q/(2|\xi|)\). The inner scatterer contributes a smooth kernel by strict separation. Thus \(A:H^s\to H^{s+1}\) is elliptic Fredholm, and its distributional adjoint kernel is smooth at all orders. The Fredholm alternative on this scale and elliptic regularity give a smooth solution for any smooth right-hand side orthogonal to the kernel. Subtract its orthogonal kernel projection before using it as the next right-hand side. Induction supplies smooth \(v_m\perp\ker A\) with \(A^{m+1}v_m=h\), for every \(m\ge0\). The endpoint is \(-CA^m v_m\).

## Tapered summation

Choose one real \(C^\infty\) function \(w\) on \([0,1]\), equal to one near zero and zero near one. It may be chosen between zero and one. Let \(\mu_j=\int_0^1u^j w(u)\,du\). For \(N\) zero-coupling coefficients form
\[
 S_N=-i\sum_{j=0}^{N-1} \frac{(-i)^j T^{j+1}\mu_j}{j!}\,b_{j+1}.
\]
For each \(m\ge0\) and \(T>0\),
\[
 \|S_N-(F_D-F_K)\|_2
 \le
 \frac{\|w^{(m+1)}\|_2\|v_m\|_2}{\sqrt{2k}\,T^{m+1/2}}
 +\frac{\|C\|\|h\|\|w\|_\infty T}{N+1}
       \frac{(T\|A\|)^N}{N!}.
\]
In fact \(E(s)=e^{isA}\) is a contraction for \(s\ge0\) and differentiating its squared norm gives
\(\int_0^\infty\|CE(s)v\|_2^2ds\le\|v\|_2^2/(2k)\).
The exact tapered integral is \(i\int_0^T w(s/T)CE(s)h\,ds\). Integrating by parts \(m+1\) times leaves the boundary term \(-CA^mv_m\). Cauchy–Schwarz and the flux identity bound its remainder by the first term above. The finite Taylor formula with integral remainder and contractivity bounds the integrand truncation by \(\|C\|\|h\|(s\|A\|)^N/N!\), giving the second term.

With any available upper bound \(M\ge\|A\|,\ M>0\), choose \(T=N/(4M)\). The Taylor factor is at most \((e/4)^N\). Without an operator norm estimate, \(T=\sqrt N\) still gives convergence faster than every algebraic rate for a fixed model. The weaker linear taper already gives qualitative convergence with one compatible inverse iterate. If \(F_D=F_K\), all the physical Born coefficients vanish. The summation formula by itself cannot exclude a zero trace on an enclosing wall. The coefficient weights can amplify errors strongly. These exact-model convergence estimates do not imply stability from noisy experimental derivatives.

## Operator bound and the frequency limit

A second proof strengthens the result to operator norm at each fixed frequency. Let \(Z\) send a weighted outer trace to the far field of its radiating exterior Dirichlet solution for \(D\), including the factor \(q^{-1/2}\), and let \(P\) be the orthogonal projection onto \(\ker A\). Then \(C=ZA\). The kernel of \(Z\) is smooth in both boundary and angular variables by regularity of the exterior Dirichlet problem. Write \(\widetilde Z=Z(I-P)\), \(B_0=A+P\). Elliptic Fredholm and the smooth finite-dimensional kernel give isomorphisms \(B_0:H^s\to H^{s+1}\) for every real \(s\). Consequently \(Z_m=Z(I-P)B_0^{-m}\) is bounded from \(L^2(\Gamma)\) to every fixed angular Sobolev space, and \(Z_m A^m=\widetilde Z\). This also treats \(m=0\).

Integrating the operator version of the exact integral once gives \(-\widetilde Z-\int_0^1 w'(u)\widetilde Z e^{iTuA}\,du\). Insert \(Z_m A^m\) and integrate \(m\) more times. Its distance to \(-\widetilde Z\) is at most \(\|Z_m\|\,\|w^{(m+1)}\|_1/T^m\). The same contraction Taylor bound holds with operator norms. Thus at fixed \(k\) the finite Born polynomials converge to the projected Dirichlet map superalgebraically in operator norm, for all boundary inputs. The projection is invisible on the physical trace. This stronger proof uses no smoothness of an arbitrary input.

The projected inverse need not be bounded uniformly as the frequency crosses a shell resonance. For the concentric example, its monopole layer eigenvalue is \(e^{ik(a-b)}\sin(k(a-b))/k\). Its reciprocal diverges close to a resonance and the kernel projection changes there. All superalgebraic assertions above keep the frequency fixed. Independent derivations and the compact-band limitations are recorded with the [surface-layer summation](soft-nested-distorted-born-and-single-wave-stopping.md).

There is a separate uniform statement about the exact tapered integral. Its error is at most
\[
 \|Z\|\,\|q^{-1/2}\partial_\nu U_D\|_2\,\|w''\|_{L^1}/T,
\]
simultaneously for **all** strictly buried soft \(K\) in a fixed smooth \(D\). Indeed the layer equal to \(U_K\) in the shell and \(U_K-U_D\) outside has density exactly \(\partial_\nu U_D\), using the outward normal of \(D\). Thus one can take \(v_0=q^{-1/2}\partial_\nu U_D\), independent of \(K\). Insert \(C=ZA\) in the first integration-by-parts remainder and integrate once more; the contraction bound gives the display. The finite Taylor truncation still involves \(\|A_K\|\). An arbitrarily narrow shell resonance can obstruct any uniform improvement of the \(T^{-1}\) rate over frequency.

## Experiment at an exact shell resonance

Take \(k=1\) and concentric spheres of radii \(b=1,\ a=1+\pi\), \(q=1\). The shell has an exact radial Dirichlet eigenfunction proportional to \(\sin(r-1)/r\). Its monopole trace vanishes. The order-one and order-two channels of the original plane have nonzero endpoint responses. In each such channel the background layer eigenvalue is
\[
 A_\ell=i a^2 h_\ell^{(1)}(a)
  \left[j_\ell(a)-j_\ell(b)h_\ell^{(1)}(a)/h_\ell^{(1)}(b)\right].
\]
Divide by that channel's nonzero endpoint and choose \(T=N/(4|A_\ell|)\). For an elementary finite-order taper set \(w_m(u)=\int_u^1[v(1-v)]^m\,dv / \int_0^1[v(1-v)]^m\,dv\), hence \(\mu_j=(m+1)_{j+1}/[(j+1)(2m+2)_{j+1}]\). Its derivatives through order \(m\) satisfy exactly the endpoint conditions used in the estimate for that \(m\). The following are relative errors in the complex endpoint, rounded from Arb enclosures of radius smaller than \(10^{-23}\).

| Mode | Order | Linear taper | Taper \(m=3\) | Taper \(m=7\) |
|---|---:|---:|---:|---:|
| 1 | 32 | 0.12335 | 0.08750 | 0.10098 |
| 1 | 128 | 0.03125 | 0.000662 | 0.0000940 |
| 1 | 512 | 0.0078125 | 0.00000298 | \(2.87\,10^{-9}\) |
| 2 | 512 | 0.0078125 | 0.00000285 | \(2.33\,10^{-9}\) |

**What worked.** The compatibility picked out the exact missing resonant channel and allowed successive inverse-layer solves on its complement. The smooth taper suppressed the long-time error, even after retaining only finitely many model coefficients. **What failed.** At order 32 the seventh-order taper was less accurate than the third-order one for mode one. Higher taper order alone does not guarantee a useful accuracy at a specified short series length. The interval calculation tests two active channels, while the operator proof controls the full column. [Interval reproduction](tapered-born-spherical-check.py)

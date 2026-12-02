# How finitely many readings can certify the size of the full one-wave list

Take planar bounded sound-soft solids with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls, including disconnected solids. Fix a native enclosing disk, its center, one incident plane, and the angular wavenumber \(k\). Measure distances in units of \(1/k\), and let \(a=kR\). Write \(c_n\) for the signed angular Fourier coefficients multiplying \(H_{|n|}^{(1)}(r)e^{in\theta}\) in the measured scattered wave. They are Fourier coefficients of the far field with known normalization and phase factors. Every conclusion below concerns the list of obstacles matching the **entire exact** far field. The finite readings tell us when that list is short.

## A finite test around a reference field

Consider a reference \(V\) in the local exterior closure of the physical total fields of all obstacles inside \(\overline B_a\). Take \(G>a\) beyond the uniform outer guard, so all native fields have modulus at least \(1/2\) outside \(B_G\), all rivals are inside it, and it contains every bounded chamber. Let \(A(V)\) be the unbounded connected component of \(\{|x|>a:V(x)\ne0\}\). Define the real form space
\[
 X(V)=\{w\in H^1_0(B_{G+1}): w=0\ {\rm a.e. \ on}\ A(V)\ \text{and on } B_{G+1}\setminus B_G\}.
\]
Let \(N(V)\) be the largest dimension of a subspace of \(X(V)\) on which \(\int|\nabla w|^2\le\int |w|^2\) for every \(w\). The enclosing disk has compact Dirichlet embedding, so this number is finite. The definitions allow irregular zero sets and bounded components of nonzero pressure.

**Proposition.** There exist \(m<\infty\) and \(\delta>0\) such that every physical field from the native disk whose coefficients satisfy \(\max_{|n|\le m}|c_n-c_n(V)|<\delta\) has at most \(2^{\lfloor N(V)/3\rfloor}\) candidates. At most \(1+\lfloor N(V)/3\rfloor\) of them are connected. Rivals have no prescribed size bound.

**Proof.** If either assertion fails, choose a sequence of offending data with \(m=j\) and \(\delta=1/j\), passing to a subsequence for the same failed assertion. At the fixed native radius, compactness on every closed exterior collar gives a subsequence converging locally uniformly off the closed disk. Each signed angular Fourier coefficient on a circle of radius \(b>a\) equals the corresponding incident coefficient plus \(c_n H_{|n|}^{(1)}(b)\). Consequently every coefficient of the limit agrees with \(V\) on each such circle, and the limit is \(V\). This argument requires no convergence of the walls. [Exterior compactness, last section](191-all-size-planar-list.md)

Put \(q=1+\lfloor N(V)/3\rfloor\). By the finite-list theorem each offending list has one member with at least \(q\) disjoint bounded chambers. A chamber contains a real three-dimensional Dirichlet trial space through frequency one, from its ground state and two pressure quadratures. Their zero extensions supply a \(3q\)-dimensional space in \(H^1_0(B_{G+1})\) supported in the closed guard. Each vector vanishes in the common unbounded chamber of that data set. Choose a real \(L^2\)-orthonormal basis of each space. All its members have Dirichlet energy at most one. Extract weak \(H^1\) and strong \(L^2\) limits simultaneously for the \(3q\) vectors. They stay orthonormal, and weak lower semicontinuity gives the same energy inequality on their full span. [Finite-list and chamber theorems](../../finite_list_short.tex)

Every point in \(A(V)\) has a small ball connected to the outside of the guard by a compact path in \(\{|x|>a:V\ne0\}\). The ball and a narrow closed tube about that path have a strictly positive minimum of \(|V|\). The native fields in the subsequence are nonzero throughout that tube eventually. For each of these data sets the ball therefore belongs to the unbounded native chamber. This chamber is the same for every candidate. A countable cover by such balls proves that all the limiting vectors vanish almost everywhere in \(A(V)\). They vanish outside the guard as well. Their span belongs to \(X(V)\) and has dimension \(3q>N(V)\), a contradiction.

If the nonzero set of \(V\) in \(|x|>a\) is connected, its complement there has area zero by real analyticity. The zero-extension characterization on a Lipschitz disk identifies \(X(V)\) with \(H^1_0(B_a)\). In particular, for \(a<j_{1,1}=3.831705\ldots\), the disk admits at most one Dirichlet mode through one, so this entire finite-coefficient neighborhood has singleton lists. Compact families of such reference fields have common \(m,\delta\): cover by neighborhoods of half the pointwise tolerances, take a finite subcover, and use the largest cutoff and half the smallest tolerance.

One compact family is the patterns of **all translated disks that fit in the native disk**, including the incident-only limit. Each has nonzero pressure everywhere outside its own disk throughout this size range by the [soft-disk certificate](../soft-disk-2d.md). Disk coefficients vary continuously with radius and center by the disk expansion and translation phase in the far field. As a disk shrinks to a point, each scattered coefficient tends to zero, uniformly under translations in the bounded set. This follows from the disk formula \(J_n(t)/H_n^{(1)}(t)\), its small-argument limit and the summable angular tail on any enclosing collar. Compactness then gives one tolerance and one cutoff for the whole family. The same reasoning gives a list bound of two near this family for \(j_{1,1}\le a\le3.875\), where the verified disk pressure still has no exterior zero, and the reporting disk admits three modes through one. These are conditions on the measured pattern and native bound. The true wall may be asymmetric or disconnected.

The same proposition holds with the reporting disk replaced by **any bounded closed convex set \(K\) with nonempty interior**. Keep a fixed Fourier expansion center and use one large disk for the outer guard. For each \(x\notin K\) choose a supporting line strictly separating \(x\) from \(K\), and a slightly shifted parallel line still strictly separating them. A sufficiently large disk on the \(K\) side whose boundary is tangent to the shifted line contains \(K\) and misses a neighborhood of \(x\). Apply exterior compactness to each such disk, then extract diagonally to get local convergence on the complement of \(K\). The far-field coefficients identify the limit first on a large exterior circle and then throughout the connected complement by unique continuation. The path and trial-space proof applies verbatim there. If the exterior nonzero set is connected, \(N(V)\) is the Dirichlet count of \(\operatorname{int}K\), since bounded convex domains are Lipschitz.

For instance, a rectangle of any fixed length and scaled width \(h\le\pi\) has first eigenvalue strictly greater than one, by separation of variables. For arbitrary obstacles in this rectangle, all full patterns in a finite-coefficient neighborhood of the incident-only limit have singleton lists, including against rivals outside the rectangle. The same holds near the pattern of every reference disk fitting in it, since its radius is at most \(\pi/2\) and its exterior pressure is zero-free. The reference family is compact. Thus the obstruction in this criterion is the spectrum of the *known enclosure* and the accessibility of its exterior. Its diameter can be arbitrarily large. The cutoff and tolerance may depend on that enclosure.

## Four explicit tests across the first resonance

Use a centered reference disk of radius \(a_*\le a\), \(s=245/64=3.828125<j_{1,1}\) and a reporting circle of radius \(a<b<s\). Fix an integer \(K\), and set \(\beta=K/2\), \(W_n=2|n|+(K-|n|)_+/2\). The test is the finite weighted distance
\[
 D_m^2=\sum_{|n|\le m} W_n |H_{|n|}^{(1)}(b)|^2 |c_n-c_n^*|^2,\qquad
 c_n^*=-i^{|n|}\frac{J_{|n|}(a_*)}{H_{|n|}^{(1)}(a_*)}
\]
in coordinates with incidence along the positive horizontal axis. Use the listed upper bound as the reporting disk radius even if the true solid is smaller. Whenever \(D_m\le d\) in any row below, the full one-wave list is a singleton.

| Native \(a\) at most | Reference \(a_*\) | \(b\) | \(K\) | \(m\) | \(d\) | Certified reference modulus on \(r\ge s\) | Certified perturbation, rounded up |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 3.0687 | 40 | 42 | \(1/96\) | \(>1/32\) | \(<0.025517\) |
| 3.5 | 3.5 | 3.5232 | 142 | 145 | \(1/384\) | \(>1/128\) | \(<0.006683\) |
| 3.75 | 3.75 | 3.7582 | 403 | 820 | \(1/1536\) | \(>1/512\) | \(<0.001766\) |
| 3.8 | \(243/64\) | 3.802 | 1343 | 2730 | \(1/6144\) | \(>1/2048\) | \(<0.000459\) |

Write \(p\) for the incident plane, \(w=U-p\), \(w_*=U_*-p\) and \(f=\gamma U\) on \(B_b\)'s rim. Put \(p_0=\sqrt{\beta+2b}\), \(s_0=\sqrt{\beta+2a}\). The angular derivative and Parseval give \(\|\gamma p\|_W\le p_0\). Radial decrease of the Hankel modulus gives \(|(\gamma w_*)_n|\le |J_{|n|}(a_*)|\), hence \(\|\gamma w_*\|_W\le s_0\) by the same estimate for the plane at \(a_*\). For \(N\le m\) the test implies \(\|f_{\le N}\|_W\le p_0+s_0+d\) and \(|f_0|\le2+d/\sqrt\beta\). For the outgoing derivative \(T_{\rm out}\) on the rim, put \(g=(b\partial_r-T_{\rm out})p\). Insert the bounds above and \(\|g\|_{W^{-1}}\le p_0+b/\sqrt\beta\) in the [first-mode estimate, equation (1)](185-resonant-enclosure.md). Adding \(p_0+s_0\) gives \(T\), a certified upper bound for \(\|(\gamma w-\gamma w_*)_{>N}\|_W\). The program checks the Robin spectral gap and strict absorption inequality for the \(K,N,b,z\) chosen in each row.

With \(M_n(x)=|H_n^{(1)}(x)|\), Cauchy–Schwarz and radial decrease bound the perturbation for *every* \(r\ge s\) by
\[
 d\left(\sum_{|n|\le m}\frac{M_{|n|}(s)^2}{W_nM_{|n|}(b)^2}\right)^{1/2}
 +T\left(\sum_{|n|>m}\frac{M_{|n|}(s)^2}{W_nM_{|n|}(b)^2}\right)^{1/2}.
\]
For \(n\ge11\) and \(b\le x\le s\le4\), the adjacent-order recurrence gives
\(x\,(\log M_n)'=-n+\Re(xH_{n-1}/H_n)\le -n+1\), since \(x/(2(n-1)/x-1)\le1\). Thus the ratio is at most \((b/s)^{n-1}\). The first eleven orders are evaluated by rational interval arithmetic, and both tails are bounded by geometric sums. For the reference, the interval disk expansion checks the annulus \(s\le r\le64\) with respectively 22,916, 23,084, 24,056 and 24,488 polar boxes, then bounds the scattered modulus by less than one minus the stated margin outside 64. All signs and all angular orders occur in these estimates. [Hankel recurrences](https://dlmf.nist.gov/10.6) · [Reference disk interval method](../soft-disk-2d.md)

In checking the disk reference, we tightened the angular derivative estimate in the shared disk verifier. Its dyadic mesh ends slightly above \(\pi\). The Taylor estimate now uses the greater distance of the two angular endpoints from \(\pi\), including whenever the box center exceeds \(\pi\). The full no-zero disk calculation replayed successfully on 835,637 accepted boxes up to radius 3.875. The radius-three and large-collar reference checks also replayed with their previous counts, 6,954 and 155,050.

The actual pressure stays nonzero on \(r\ge s\). Hence all candidates and their bounded chambers lie inside \(B_s\), whose third Dirichlet eigenvalue exceeds one. This gives the list conclusion. For each reference the sum of the squared outgoing coefficients through order four already exceeds one. These examples therefore include strong measured columns. The high-order Hankel weights grow very rapidly. The last row is a rigorous finite-data separation near a strongly scattering pattern and makes no quantitative claim of tolerance to realistic measurement error.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/211-finite-readings.py
~~~

For the unrestricted problem, ambiguity approaching any reference in these neighborhoods would contradict the chamber count. A sequence of ambiguous data can still converge to fields with bounded exterior chambers, and the reporting disk itself can admit three or more modes once its radius reaches \(j_{1,1}\). The argument gives no radius-only singleton in either situation.

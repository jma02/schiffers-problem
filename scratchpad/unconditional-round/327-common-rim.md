# One reporting circle excludes three false wall contacts

The three previously constructed outgoing fields at native radii 2.3025, 2.303 and 2.305 passed the optical identity and all the original disk-energy and third-order contact tests. None can be the far field of **any** sound-soft obstacle contained in the larger disk of scaled radius \(2.31\) about the reporting center. The argument uses one incident plane of amplitude one and allows regular closed obstacles with connected exterior and arbitrary walls. [Contact examples](323-native-barrier.md) · [Weighted physical inequality](326-contact-moment.md)

The strongest finite version on this common circle uses just **fifteen complex coefficients**. If the signed outgoing coefficients through \(|n|=7\), converted to rim traces, are within \(1/4096\) of any one reference in the weighted norm with squared weights \(1+|n|\), every completion violates the necessary physical inequality. Its proof optimizes over the unknown high orders using both pressure quadratures. Below is an independent verification of exact-model exclusion using one real pressure projection, together with a more conservative tail bound. [Fifteen-coefficient proof and sharpness example](326-contact-moment.md) · [Verifier](326-contact-cylinder.py)

Scale \(k\) to one. On the circle of radius \(b=2.31\) let \(f,g\) be the trace and outward derivative of \(3\Re U+5\Im U\). Put \(h=1+2x_1/25\) and \(\kappa=201/200\). For the empty-disk Dirichlet-to-Neumann map \(\Lambda_\kappa\), every physical field obeys
\[
  W(f,g)=\langle hf,hg\rangle-\langle hf,\Lambda_\kappa(hf)\rangle\ge0 .
\]
The pairing is angular integration with probability measure. Indeed the weighted native solution is an admissible competitor for the empty-disk minimum at \(\kappa\). Testing the native equation with \(h^2u\) gives the assertion because \(|\nabla h|^2\le(\kappa^2-1)h^2\) and \(\kappa b<j_{0,1}\). If the solid touches the reporting circle, use slightly larger radii and continuity of the model traces. The interval bounds on \(W\) for the three exact reference columns at this common radius are respectively \(-5.084157\), \(-5.921645\), and \(-9.411824\), rounded upwards. [Verifier](327-common-rim.py)

There is an explicit exclusion on finitely many Fourier coefficients. Suppose the true obstacle lies in the radius-2.305 disk. Let \(c_n\) and \(c_n^*\) denote the signed angular Fourier coefficients of the scattered trace on the radius-2.31 circle for the true field and any one of the three model columns. They are the far-field outgoing coefficients multiplied by \(H^{(1)}_{|n|}(b)\) in the usual cylindrical expansion. Then
\[
      \left(\sum_{|n|\le32768}(1+|n|)^2|c_n-c_n^*|^2\right)^{1/2}>10^{-9}.
\]
It suffices to know these coefficients to reject the proposed pressure. The test makes no assumption on the unknown higher orders of the physical obstacle.

To verify the bound, put \(s=2.306\), \(q=s/b\) and \(M=32768\). The disk-energy and optical identities on the inner circle give \(\|U-p\|_{L^2(r=s)}<50000\). At orders \(n\ge8\), the adjacent-order Wronskian bounds the radial transfer by \(|H_n^{(1)}(b)/H_n^{(1)}(s)|\le3q^n\). For \(n\ge1\) the recurrence and monotonicity in order give \(|(H_n^{(1)})'(b)|\le(1+n/b)|H_n^{(1)}(b)|\). For order zero, the verifier checks \(|H_1^{(1)}(b)/H_0^{(1)}(b)|<1.1\) separately. All three reference scattered fields vanish above order 16. Use the angular Sobolev norm with weights \(1+|n|\). If the displayed finite norm were at most \(10^{-9}\), the differences of the chosen real traces in \(H^1\) and their conormals in \(L^2\) would each be bounded by
\[
   \epsilon=7\cdot10^{-9}+6\cdot3\cdot50000(M+2)(5/12)^{64}<10^{-8}.
\]
Here \(q^{512}<5/12\) and \((1+n)q^n\) decreases beyond the cutoff. [Inner trace and transfer bounds](325-opposed-band.md#a-certified-finite-band)

The interval bounds on the reference \(H^1\) trace and \(L^2\) conormal norms are each below \(10000\). Multiplication by \(h\) has norm below two in both spaces, by its three Fourier coefficients. The empty-disk normal derivative has norm below 32 from \(H^1\) to \(L^2\), by \(d_n=n/b-\kappa J_{n+1}(\kappa b)/J_n(\kappa b)\) and the alternating Bessel series. Subtracting the two quadratic works therefore costs at most \(4(1+32)\epsilon(20000+\epsilon)<1\). A physical field within that finite tolerance would still have negative work. This excludes neighborhoods of the three contact examples; the support calculation needed for a uniform increase of the 2.3006 uniqueness radius remains open.

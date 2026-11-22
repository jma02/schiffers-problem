# Independent check of the cubic inward Volterra certificate

The [scalar verifier](critical_ray_scalar_certificate.py) uses the normalized depth \(v=s/T\in[0,1]\), \(T=-\log|\tau_*|\). Its branch point is the positive-real-part critical parameter of the unmodified cubic. I checked the mixed signs, how real-gradient error enters the two native axes, the two finite Volterra comparisons, the estimate divided by \(v\) on the first interval, and the final polynomial quotient. The coefficients, input quadrature and geometry have separate validations.

### From real exterior errors to characteristic axes

Put \(Z(s)=f(e^{s+i\arg\tau_*})\). The globally continued physical pullback has arbitrary angular Fourier width on every compact strip. Thus for real characteristic parameters \(s,t\) we may evaluate it at log radius \((s+t)/2\) and complex angle \(\arg\tau_*+(s-t)/(2i)\). This gives \(H_{st}=-64 Z'(s)\overline{Z'(t)}H\) and \(H(s,-s)=0\); the latter is the analytic continuation of the zero angular wall trace. The real-coordinate formula for \(\partial_\theta H\) on its native diagonal has sign \(i(H_s-H_t)\).

Let \(g=5.268\,10^{-7}\) bound \(|\partial_\xi e|\) for every real unit vector \(\xi\), where \(e\) is the error of the trial's physical field in the real exterior. The real scalar gradient argument is invariant under the choice of \(\xi\): its wall trace is bounded by \(|p|+|\partial_\tau b|\), its outer trace has the same Green bound and its energy is bounded by the full gradient energy. Merely knowing the two Cartesian directional bounds would cost a factor \(\sqrt2\) on a general real curve, but their derivation gives all directions. Also \(|e_z|,|e_{\bar z}|\le g\), by the half-sum of the two Cartesian derivative norms.

For \(s\ge b\) on the positive square put \(L(s)=\int_0^s|Z'|\). The diagonal datum and the one-axis integral together cost at most \({\rm wall}+gL(s)\): the diagonal error at \(b\) costs \({\rm wall}+gL(b)\) and \(\int_b^s|Z' e_z|\le g(L(s)-L(b))\). The positive majorant for the remaining triangular double integral is \(\cosh(8(L(s)-L(b)))\), since \(j\) ordered pairs of variables have volume \((L(s)-L(b))^{2j}/(2j)!\). Consequently
\[
 |\partial_s H_e(s,0)|\le |Z'(s)|\left(g+
    64({\rm wall}+gL(s))\int_0^s|Z'(b)|\cosh(8(L(s)-L(b)))\,db\right).
\]
The transposed axis uses \(e_{\bar z}\) and the same majorant. These are the positive interval sums in the verifier; its 'pos' and 'neg' already include \(T/n\) from the normalized parametrization. The polynomial native-axis derivative fitting cost \(10^{-7}/n\) is in this same normalized variable. The true axes have value zero at their common start. The trial may have a small nonzero value there; only axis increments propagate to the mixed equation, and the polynomials are explicitly pinned to zero.

### Checking the mixed and negative rectangles

In the first mixed quadrant \(G(s,v)=H(s,-v)\) one has \(G_{sv}=+64 Z'(s)\overline{Z'(-v)}G\). Let \(\widehat G\) be the exact Goursat solution with the two proposed polynomial axis values. Its computed diagonal residual is \(R(v)=\widehat G(v,v)\). Subtract the exact and approximate relations to get
\[
 (G-\widehat G)(s,v)=\Delta A(s)-\Delta A(v)-R(v)
  +\int_v^s da\int_0^v db\,64 Z'(a)\overline{Z'(-b)}(G-\widehat G)(a,b).
\]
The upper integral is oriented; taking absolute values uses all cells between the \(s\)-index \(i\) and the \(v\)-index \(j\), including both endpoints. 'counts' accumulates previously bounded rows weighted by negative-coordinate length. On the current row its only same-cell factor is at most \(64\,{\rm pos}_i{\rm neg}_j<1\); the \(i=j\) cell is closed first, then the other cells in order outward on each side of the diagonal. This establishes every cell upper bound by induction. The cumulative maximum of cell \(i=0\) bounds the reflected axis. Switching the coordinates conjugates geometry without conjugating the physical field, giving the same numerical majorant.

On the negative square both coordinate derivatives acquire a minus sign, so the coefficient is again \(-64\) times the scaled native derivative factors. Its two axes come from the mixed calculations above. The lower-left double-Volterra integral needs only completed rows, previous cells in the current row and the current cell. The corresponding factor \(64\,{\rm neg}_i{\rm neg}_j<1\) allows the division appearing in the verifier. On the diagonal the independent scalar Riemann-output residual must be added once. The final grid does precisely this.

### Near \(v=0\) and the 3654 boxes

On a restricted square \([0,v]^2\) within the first mesh cell the axis-increment error is at most \(n v\,{\rm variation}_0\), and each diagonal residual is at most \(v\|R'\|_\infty\), since all the proposed polynomials are zero at the origin. Retaining the full first-cell coefficient as a conservative bound yields the bound \(v\) times 'mixed_slope'. Repeating on the negative square gives \(v\) times 'first_slope', which includes the last output-residual derivative. For any later cell \(j\ge1\), dividing its full error by \(v\) costs at most \(n/j\).

The normalization sets \(P(0)=0\) in the power basis after converting the proposed Chebyshev row, so \(Q=P/v\) is an actual polynomial. For \(x=2v-1\), comparing coefficients of \(P=(1+x)Q/2\) gives \(q_{i-1}=4p_i-2q_i-q_{i+1}\), \(i\ge2\), and \(q_0=2p_1-q_1-q_2/2\). In particular subtraction of the constant \(P(0)\) affects none of these identities. Markov's elementary Chebyshev bound gives \(\|Q'\|_\infty\le2\sum i^2|q_i|\). Midpoint evaluation plus this Lipschitz allowance encloses \(Q\) on every final adaptive box, including at \(v=0\). The tested comparison therefore is a uniform lower bound on the correct ratio \(|U(Z(-Tv))|/v\); the physical log-radius ratio differs by the positive factor \(1/T\). No division by \(Z'(-T)\) occurs.

**Outcome.** The Volterra and first-cell comparisons pass. The final verifier requires uniform diagonal-residual bounds \(2.68\,10^{-13}\) and \(1.66\,10^{-8}\) (value and normalized derivative). Verification of the stricter upstream numerical outputs is part of the certificate; merely passing the previously looser assertions \(2\,10^{-10},2\,10^{-5}\) would not suffice. On the stated inputs the certified positive quotient prevents contact with any buried soft wall all the way to the critical endpoint. The analytically continued inverse needed by a compatible rival would then extend through this critical point on its native sheet, which contradicts the inverse identity. Together with the independently tested exterior barriers this identifies the fixed cubic under the one specified physical wave against arbitrary admissible soft rivals.

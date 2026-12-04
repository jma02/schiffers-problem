# Thin-barrier amplification also follows from a single smooth tangency

The [fixed-arc amplification proof](lipschitz-barrier-amplification.md) gives the stated bound for every real phase. Its planar continuation theorem is applicable with a uniform ellipticity bound depending only on the graph slope. The continuation can be localized to a shrinking arc. This gives an additional conclusion even when no fixed arc has thickness tending to zero.

Suppose the true planar Jordan hosts converge in \(C^\infty\) near a native wall point with uniform smooth native exterior fields, as for smooth convergence of the complete hosts on a compact positive frequency band. Use coordinates centered at those true wall points; a convergent sequence of chosen points is allowed. Let \(f_j,g_j\) be the upper and lower graphs with the free-side, exact match, and bounded lower-slope hypotheses of the fixed-arc proof. On a fixed neighborhood assume
\[
              0<f_j(x)-g_j(x)\le C(e_j+|x|^m),\qquad m>1,\quad e_j\downarrow0 .
\]
For every unit real phase of the one traveling plane, with \(M_j\) its physical mass in the buried discrepancy, one has
\[
       \log(1+M_j)\ \ge\ \exp\!\bigl(b\,e_j^{-(m-1)/m}\bigr)
\]
for all sufficiently large \(j\), with \(b>0\) uniform in the phases. In particular any uniformly \(C^{1,\alpha}\) facing upper and lower graphs meeting their minimum vertical gap \(e_j\) at an interior point of the chart satisfy the displayed geometric hypothesis with \(m=1+\alpha\). At a minimum the two slopes agree. Integrating the derivative Hölder bound gives the requisite excess thickness. For bounded curvature this yields \(\log(1+M_j)\ge\exp(b/\sqrt{e_j})\). Uniform smoothness is used for the *true* wall pressures even if the rival facing wall has only the indicated regularity.

## Checking the original fixed-arc estimate

* In the flattened scaled coordinates the Gram matrix is precisely \(\bigl(\begin{smallmatrix}1&-g'\\-g'&1+(g')^2\end{smallmatrix}\bigr)\), has determinant one, and is uniformly elliptic. Odd reflection preserves the weak equation when the matrix is conjugated below the line by \(\operatorname{diag}(1,-1)\). No normal derivative is taken on the rough wall. In Alessandrini, Rondi, Rosset and Vessella, the principal coefficient is real symmetric and measurable under (1.19). Condition (1.20) requiring coefficient Lipschitz continuity is imposed only in dimension at least three. The rescaled potential \((ke)^2\) is bounded as required by (1.21). Take reference scale one, a fixed ball of radius seven, and the fixed three radii \(1/2,3,6\) in Theorem 1.10. Its homogeneous version has constants independent of the individual graph. [Primary theorem and hypotheses](https://arxiv.org/pdf/0907.2882#page=13)
* Each phase has zero trace on the native and rival graphs. Extending its absolute value by zero on both sides gives a nonnegative local Kato distribution, including \(|\partial_\nu v_j|\,ds\) on the true graph. That derivative is the native one by exact exterior matching. The entire graph cell lies in the middle scaled disk. The radius-\(1/2\) seed centered at height two lies above the upper graph. All reflected contributions on the large disk come from the same horizontal coordinates and involve at most 15 neighboring cells. With the normalizations in the original note the ratio inequality (5) follows.
* The additive constant after taking logarithms is removed by subtracting \((\log C_1)/(1-\gamma)\). A positive value then increases by a factor at least \(1/\gamma\) at each selected neighbor, so the chain cannot revisit a cell. In the prescribed number of steps it travels at most \(7e\) per step and stays inside the chart. The fixed-disc harmonic propagation upper bound applies only if chains reach **all** candidate resonant pockets with the indicated dilation and inclusions, and the normalized mass has a nonzero limit there. Comparison gives \(N_j\gtrsim1/e_j\) in the fixed-arc case. [Passage hypotheses](marked-pocket-pressure-and-passage.md)

## A scale for the native pressure, including its zeros

Let \(q_j(x)\) denote the signed real native conormal in the chosen unit phase and graph parameter. There are an integer \(\ell\) and \(c>0\) such that \(\max_{0\le t\le\ell}|q_j^{(t)}(0)|\ge c\). To prove this for the limiting compact illumination and phase family, an infinite-order zero of a native \(q\) would imply that all derivatives of the local native solution vanish at the wall point. Indeed the Dirichlet trace is zero, the first normal derivative is \(q\), and the smooth elliptic equation recursively determines subsequent normal derivatives from lower normal derivatives and their tangential derivatives. Lift the real Helmholtz solution to \(e^{kz}u(x,y)\), harmonic in three dimensions above the native wall times the \(z\)-axis. In smooth boundary normal coordinates its divergence matrix has zero mixed normal-tangential entries at the wall. Odd reflection with the usual conjugation gives a uniformly elliptic **Lipschitz** matrix. Its local strong unique continuation follows from the frequency doubling inequality (2.53) for the pure principal part. This would force the phase to vanish on the whole connected native exterior, inconsistent with its nonzero traveling incident quadrature and decaying scattered part. Compactness of the family and smooth convergence give one \(\ell,c\) for the sequence. [Doubling proof and strong unique continuation](https://arxiv.org/pdf/0907.2882#page=23)

For a small horizontal length \(s\) put \(A_j=\max_{0\le t\le\ell}s^t|q_j^{(t)}(0)|\). In particular \(cs^\ell\le A_j\le C\). On the central interval, uniformly in \(j\),
\[
  \int_{-s/2}^{s/2}|q_j(x)|\,dx\ge c s A_j,
  \qquad
  |\nabla v_j|\le C A_j
\]
on the actual native exterior in a fixed multiple of the \(s\)-neighborhood of the wall point. For the first inequality, rescale the degree-\(\ell\) Taylor polynomial by \(s\). Its \(L^1(-1/2,1/2)\) norm controls the largest coefficient up to a fixed factor. The remainder is \(O(s^{\ell+1})=o(A_j)\). For the second, every derivative of order \(h\) of the native gradient at the point is a bounded linear combination of \(q_j^{(t)}(0)\), \(0\le t\le h\), by the same Cauchy jet recursion. Taylor's formula in the smooth native half-chart gives the estimate up to the uniform remainder \(O(s^{\ell+1})\). This step permits simultaneous pressure zeros and arbitrary finite order of vanishing of the chosen quadrature.

## Shrinking the observed arc

More generally suppose the gap is at most \(e\) on \(|x|\le 3s\), with \(e\ll s\). Choose a nonnegative true-wall test equal to one on \(|x|\le s/2\), supported in \(|x|<s\), with vertical cutoff on a scale comparable to \(s\), and \(|(\Delta+k_j^2)\phi|\le C/s^2\). The portion of its support in the gap has area at most \(Cse\). The local upper-wall Kato term and Cauchy–Schwarz imply
\[
       c s A_j\le C s^{-2}(se)^{1/2}\|v_j\|_{L^2(G_j((-s,s)))} .
\]
Among the \(O(s/e)\) cells, one therefore has physical \(L^2\) norm at least \(c A_j s^2\). On every native exterior seed and on its required exterior neighbors, the zero wall trace and the gradient bound give \(|v_j|\le C e A_j\). Hence the local interpolation recurrence in the original proof works verbatim with \(z_i=1+\|v_j\|_{L^2(T_i)}/(e^2A_j)\). At the first cell \(z_i\ge c(s/e)^2\). Iterate \(\lfloor s/(8e)\rfloor\) times inside the allowed chart. In particular, for sufficiently large aspect \(s/e\),
\[
 \log(1+M_j)\ge c_1\log(s/e)\exp(c_2s/e)
                    -C_3\bigl(1+\log(1/e)+\ell\log(1/s)\bigr).
\]
The last term pays for converting the cell norm back to the original mass using \(A_j\ge c s^\ell\). For the asserted order-\(m\) tangency choose \(s=e_j^{1/m}\) and \(e=C(1+3^m)e_j\). The exponential term absorbs the logarithmic losses uniformly. Under the separate pocket-detection and free-chain hypotheses this gives \(N_j\gtrsim e_j^{-(m-1)/m}\), and excludes a fixed-length gate with free width \(h_j\) when \(e_j^{(m-1)/m}/h_j\to0\).

**What worked.** The scaled native jet supplies the same normalization for the measured source and the exterior observation. Their powers of the shrinking arc length cancel before iteration. A quadratic gap at one point therefore suffices even if one projected pressure has a high-order zero there. **What remains.** These arguments still require a free local facing graph. A general rough rival can seal pockets with repeated folds. For merely qualitative differentiability with no power modulus the aspect \(s/e\) need not grow fast enough to absorb the logarithmic term.

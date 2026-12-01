# The minimum angular correction for two candidate walls

Fix two distinct bounded sound-soft solids with one-sided \(C^2\) walls and connected exteriors, in dimension \(n\ge2\), at any \(k>0\). On \(H=L^2(S^{n-1},d\sigma)\) use probability measure and the normalized unitary scattering matrices \(S_i=I+F_i\). Put \(A=F_1-F_2\), \(N_0=\ker_H A\), and \(V=\ker_{\mathcal D'}A\). For one unoriented axis choose a representative \(d\) and set

\[
 \mu_d(a,b)=a\delta_d+b\delta_{-d},\qquad
 K_d=\{(a,b)\in\mathbb C^2:\ A(\mu_d(a,b)+h)=0\text{ for some }h\in H\}.
\]

Changing representative exchanges the two coordinates. Every axis admitting an unbalanced pair \((|a|\ne|b|)\) admits **every** coefficient pair on that axis. There are at most \(\lfloor(m_C-\dim N_0)/2\rfloor\) such axes, where \(m_C\) is the Dirichlet multiplicity at \(k^2\) on any one geometric discrepancy chamber. Away from these finitely many axes, a finite set of relative singular functions gives a lower bound on the norm of an angular correction even with a nonzero error tolerance.

## Reversal and the chamber dimension

Take \(G\) to be the unbounded common exterior and choose a nonempty component \(C\) of \(E_i\setminus\overline G\) in one native exterior. Such a component exists on at least one side. Restriction embeds \(V\) complex-linearly into the Dirichlet eigenspace on \(C\). Indeed equal scattered far fields give equal totals on \(G\). The native total vanishes on \(\partial C\) by the two wall conditions and continuity. Truncating the positive and negative parts of both quadratures gives membership in \(H^1_0(C)\) even for an irregular frontier. A zero restriction continues through the connected native exterior. The entire incident field would then be outgoing, hence zero, forcing its angular distribution to vanish by Fourier uniqueness. This proves \(\dim V\le m_C\), including when the eigenspace is zero. [Chamber construction and trace proof](../a-common-transparent-standing-wave-from-a-rank-two-commutator.md)

Write \(Jg(\omega)=\overline{g(-\omega)}\) and \(L_i=JS_i\). Reciprocity gives \(S_iJS_i=J\), so \(L_i\) is an antiunitary involution on \(H\). It extends to distributions because \(F_i\) is smoothing. If \(g\in V\), then \(L_1g=L_2g\), and \(S_jL_jg=Jg\) for both \(j\). Thus \(L_i\) maps \(V\) and \(N_0\) onto themselves. The atomic pair transforms by \((a,b)\mapsto(\bar b,\bar a)\), since the scattered correction is smooth. Consequently \(K_d\) is a complex subspace invariant under this involution. If it is a line, a nonzero vector and its reversal are proportional, so \(|a|^2-|b|^2=0\) by their determinant. Its only possibilities are rank zero, a line of fixed balanced ratio, or all of \(\mathbb C^2\). [Scattering convention and reversed input](../../Schiffer_Ansh/scratchpad/reversed-column.md)

For any finite set of distinct unoriented axes, lift a basis of each \(K_d\) to compatible inputs in \(V\). Their classes modulo \(N_0\) are independent by comparison of the atoms on disjoint supports. Hence

\[
              \dim N_0+\sum_{[d]}\dim K_d\le m_C .
\]

The bound on every finite subsum proves the displayed assertion over all axes. Multiple-axis inputs whose components cannot be lifted separately need no assumption here.

## Computing the cost and allowing an error

Choose a singular system \(Au_j=\sigma_jv_j\), \(A^*v_j=\sigma_ju_j\) for the positive singular values in decreasing order with multiplicities. There are infinitely many since \(N_0\) is finite dimensional. The right singular functions \(u_j\) are smooth by the adjoint kernel. With inner product linear in the first variable put

\[
 c_j=a\overline{u_j(d)}+b\overline{u_j(-d)},\qquad
 M_N(d,a,b)=\sum_{j=1}^{N}|c_j|^2.
\]

Smooth approximation of the atoms gives \(A\mu_d(a,b)\in\overline{\operatorname{Ran}A}\) and \(\langle A\mu_d(a,b),v_j\rangle=\sigma_jc_j\). The coefficients of any exact correction must therefore satisfy \(\langle h,u_j\rangle=-c_j\). Conversely if \(\sup_N M_N<\infty\), then \(h_*=-\sum c_j u_j\) converges in \(H\) and cancels the target in every left singular coordinate. Both outputs belong to \(\overline{\operatorname{Ran}A}\), so cancellation holds there. The solution set is \(h_*+N_0\), giving

\[
 (a,b)\in K_d\iff\sup_NM_N<\infty,\qquad
 \min\|h\|_2^2=\lim_N M_N .
\]

The minimum refers to exact corrections, with infimum \(+\infty\) for the empty set. This is the compact-operator Picard criterion applied to the **difference** of the candidates. No normality of \(A\) is required. [Picard criterion and singular systems](https://tristanvanleeuwen.github.io/IP_and_Im_Lectures/ip_function_spaces.html)

For a correction with \(\|A(\mu_d(a,b)+h)\|_2\le\epsilon\), dividing the first \(N\) residual coordinates by their singular values gives a vector of norm at most \(\epsilon/\sigma_N\). The reverse triangle inequality and Bessel's inequality give

\[
          \|h\|_2\ge\max\{0,\sqrt{M_N(d,a,b)}-\epsilon/\sigma_N\}.
\]

This uses an error bound on the output and the exact singular system of the proposed candidates. If the observed target is within \(\eta\) of the exact one and the fitting residual is at most \(\xi\), use \(\epsilon=\eta+\xi\).

For a numerical check, use the paper's two disks of radii \(r_1=0.45\) and \(r_2=3.97032583448\ldots\), at \(k=1\). They have equal dipole responses. For one incoming plane the Fourier coefficients have unit magnitude in every order. The singular value at order \(m\) is
\[
 s_m=2\left|\frac{J_{|m|}(r_1)}{H_{|m|}^{(1)}(r_1)}
             -\frac{J_{|m|}(r_2)}{H_{|m|}^{(1)}(r_2)}\right|.
\]
With \(\|h\|_2\le1\), just the four orders \(\pm2,\pm3\) give the exact lower bound \((\sqrt4-1)\min(s_2,s_3)\) on the residual. Numerically this is \(1.750229\) in the unitary normalization. The bound holds for every direction, including for a correction optimized separately at each direction. As a comparison, direct minimization through orders \(|m|\le30\) gives residual \(2.372168\), down from \(3.980574\) for the pure plane. To reproduce it, compute \(s_m\) from the [disk coefficients and resonant radius](../../numerics/finite_list_disks.py). Solve \(\sum_m [s_m^2/(s_m^2+t)]^2=1\) for \(t>0\) and take the square root of \(\sum_m [s_mt/(s_m^2+t)]^2\). These formulas follow by minimizing the squared residual plus \(t\|h\|^2\) in each Fourier coordinate. The four-order bound applies to the full infinite-dimensional problem.

On any compact set of triples \((d,a,b)\) outside the compatible set \((a,b)\in K_d\), the continuous increasing functions \(M_N\) tend **uniformly** to infinity. For each threshold the open sets where \(M_N\) exceeds it are increasing and cover the compact set. One finite \(N\) therefore suffices. In particular this holds on compact families of directions avoiding the rank-two axes with normalized coefficients \(|a|^2+|b|^2=1\) and imbalance \(\big||a|-|b|\big|\ge\gamma>0\). For any desired lower bound \(B\), take \(N\) with \(\min\sqrt{M_N}>B\), then take \(\epsilon<\sigma_N(\min\sqrt{M_N}-B)\). Both choices can depend on the candidate pair and the compact family.

## What a rank-two axis still allows

On such an axis write \(h_d,h_{-d}\) for the unique minimum-norm corrections of the two unit atoms. Let \(P\) project orthogonally onto \(N_0^\perp\). Since \(L_i\) preserves \(N_0\) antiunitarily it commutes with \(P\). Reversing \(\delta_d+h_d\) gives a compatible input with atom \(\delta_{-d}\) and correction \(JF_i\delta_d+L_i h_d\). Removing its \(N_0\)-component therefore gives the exact identity

\[
       h_{-d}=L_i h_d+PJF_i\delta_d,\qquad
       \|h_d\|_2+\|h_{-d}\|_2\ge\|PJF_i\delta_d\|_2 .
\]

If \(N_0=0\), at least one orientation costs \(\|F_i\delta_d\|_2/2\) or more. This is strictly positive since an unscattered traveling plane cannot vanish on the native wall. If the plane at \(d\) actually matches, \(h_d=0\) and the opposite cost in this case is exactly \(\|F_i\delta_d\|_2\). Thus even at a chamber doublet with \(K_d=\mathbb C^2\), where the dimension bound forces \(N_0=0\), the estimate leaves room for one uncorrected orientation. A reciprocal operator model realizes that alternative while preserving the subcritical ranges of a physical disk. Imposing positivity of the cost for the prescribed orientation on every actual pair is the remaining uniqueness step. Computing the relative singular system already requires both candidate operators. [Model with an exact two-dimensional coincidence space](19-tail-range.md) · [Quantitative cost near concentric physical walls](18-opposite-atoms.md)

## Consequence for the first-measurement list

Let \(D_1,\ldots,D_L\) be the \(C^2\) candidates for the same prescribed-wave data at \(d_1\). There is a finite antipodally symmetric set \(B\) depending on this list such that, for every \(e\notin B\) and **every** angular density \(h\in L^2\), the second incident field with angular measure \(\delta_e+h\,d\sigma\) has different far fields on all \(L\) candidates. The same \(h\) is used to illuminate each candidate. Indeed a collision would put \((1,0)\) in the corresponding \(K_e\), forcing rank two. Take \(B\) to be the union of both orientations of the rank-two axes for every pair. In particular all sufficiently close \(e\ne d_1\) work, however large \(\|h\|_2\) is. The finiteness of the first list is essential to this last inference. [The one-wave list](../../finite_list_short.tex)

There is also a noise margin away from \(B\). For any nonempty compact aperture \(Q\subset S^{n-1}\setminus B\), budget \(H<\infty\), and \(L\ge2\), there exists \(c>0\) such that
\[
 \min_{i<j}\ \inf_{\substack{e\in Q\\ \|h\|_2\le H}}
 \|(F_i-F_j)(\delta_e+h\,d\sigma)\|_2\ \ge c .
\]
For each pair choose \(N\) with \(\min_{e\in Q}\sqrt{M_N(e,1,0)}>H\). The product of \(\sigma_N\) and the excess over \(H\) is a positive lower bound for that pair. Take the minimum over the finite list. For a known applied illumination, far-field error less than \(c/2\) then permits at most one candidate within that error. The margin can depend on the list, aperture, and budget. At \(d_1\) itself, an actual first-column collision already places its axis in \(B\).

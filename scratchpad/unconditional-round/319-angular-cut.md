# A prescribed plane and its time reverse improve a guard's angular count

Fix one positive frequency, one incident direction \(d\), and its full complex far-field pattern. Let \(K\Subset Q\) be the native soft solid and a known enclosing sound-soft comparison disk, respectively. Use the free-identity normalization \(S_K=I+T_K\) on the angular circle with probability arclength. For \(0<\alpha<2\pi\) put \(c=\cot(\alpha/2)\) and
\[
 B_\alpha(S)=\Im S-c\Re(S-I),\qquad
 B_\alpha(e^{-i\theta})=(1-\cos\theta)(c-\cot(\theta/2)).
\]
An endpoint eigenphase contributes positively precisely when its principal clockwise angle \(0<\theta<2\pi\) exceeds \(\alpha\). The eigenvalue one contributes zero. The guard's **absolute count** \(N_Q^{\rm abs}(\alpha)\) includes the full clockwise turns from the empty obstacle as well as endpoint phases strictly past the cut, with multiplicities. For a disk these terms are \(N_Q^{\le}(k^2)\) and \(n_+(B_\alpha(S_Q))\). The separation argument below uses the absolute count.

Write \(Jg(\omega)=\overline{g(-\omega)}\), \(g_1=\delta_d\), \(g_2=JS_K\delta_d\), and let \(G\) have these columns. Reciprocity and unitarity give \(S_Kg_2=J\delta_d\). Thus \(g_i\) and both smooth differences \(T_Kg_i\) are known from the one measurement. Compute the Hermitian two-by-two matrix \(M_\alpha=G^*B_\alpha(S_K)G\) using these differences; the identity terms have canceled before any distributional pairing. Its positive index is at most the positive endpoint index for \(S_K\), by smooth approximation of \(g_i\) and min–max for the smoothing selfadjoint operator. [Distributional channels and time reversal](../traveling-atom-range.md)

If \(h\) native bounded nonzero chambers lie inside the guard, then
\[
 3h\ \le\ N_{Q\setminus K}^{\le}(k^2)
     \ \le\ N_Q^{\rm abs}(\alpha)-n_+(M_\alpha).                         \tag{1}
\]
The first inequality uses the Dirichlet ground state below \(k^2\) and the two independent real native modes at \(k^2\) in each chamber. For the second use a larger reporting circle with the selfadjoint standing boundary condition at \(e^{-i\alpha}\). Let \(i_E,i_K,i_Q\) be the negative indices of its shifted form for the empty configuration, the inner solid, and the guard as a solid. Take a regular cut initially. The positive-barrier spectral-flow calculation gives \(i_E-i_Q=N_Q^{\rm abs}(\alpha)\), and \(i_E-i_K\ge n_+(B_\alpha(S_K))\): eigenphases reaching the endpoint beyond the cut have each crossed it at least once. Inside the common reporting circle impose an additional Dirichlet wall at \(\partial Q\) on the \(K\)-problem. The resulting trial space supplies the \(i_Q\) exterior negative directions and \(N_{Q\setminus K}^{\le}(k^2)\) interior nonpositive directions. The unsplit \(K\)-form has no kernel at a regular cut, hence its negative index is at least their sum. Subtraction gives (1). A small increase of \(\alpha\) to a regular cut preserves all strictly positive measured directions and the guard's strictly-past count, giving the same inequality at a cut with endpoint coincidences. This uses a known containment for the chambers counted in \(h\). A disk containing the native solid alone need not contain every chamber. [Standing-cut form and endpoint counting](../../Schiffer_Ansh/scratchpad/soft-nested-relative-phase-index.md) · [Chamber projection](../one-chamber-nested-reduction.md)

## A strict crossing for actual sound-soft solids

Set \(k=1\), \(Q=B_{241/100}\), and \(c=-41/200\). There are finite unions of disjoint smooth closed Dirichlet disks strictly inside \(Q\), with connected exterior, for which **\(n_+(M_\alpha)=1\)**, whereas \(n_+(B_\alpha(S_Q))=0\). The integer upper bound in (1) drops from one to zero. Both bounds already give \(h=0\) after division by three. Thus this example certifies the additional measured index at one wave, without extending a numerical uniqueness radius.

First take a positive circular surface potential of strength \(L=103\) per unit arclength at \(a=479/200\). In the \(m\)-th partial wave the pressure is continuous and its outward radial derivative jumps by \(L\) times its trace. The Bessel Wronskian gives
\[
  s_m=\frac{D_m-iE_m}{D_m+iE_m},\qquad
  D_m=2-\pi a L J_m(a)Y_m(a),\qquad E_m=\pi a L J_m(a)^2.
\]
Indeed the regular inner mode \(J_m\) becomes a multiple of \(D_mJ_m+E_mY_m\) beyond the layer; the outgoing-to-incoming Hankel ratio gives \(s_m\). Take \(d=(1,0)\). For Fourier index \(m\in\mathbb Z\) the two measured input coefficients are \(1\) and \((-1)^m\overline{s_m}\). Both diagonals of \(M_\alpha\) equal \(t=\sum_{m\in\mathbb Z}B_\alpha(s_m)\) and its upper off-diagonal is \(z=\sum_{m\in\mathbb Z}(-1)^m\overline{s_m}B_\alpha(s_m)\). Thus the eigenvalues are \(t\pm|z|\).

For the Dirichlet guard, the phase cotangent in mode \(m\) is \(-Y_m(b)/J_m(b)\), where \(b=241/100\). In order one it lies in \((-0.203003,-0.203002)\), strictly above the cut cotangent \(-0.205\). It is positive in order zero. In orders \(m\ge2\), the alternating series gives \(J_m(b)>0\) and \(Y_3(b)<Y_2(b)<0\) propagates by the upwards recurrence since \(b<3\). There is exactly one full turn: all \(J_m(x)\) for \(m\ge1\) are positive on \(0<x\le b\) by the alternating series, while \(J_0'=-J_1\), \(J_0(0)=1\) and \(J_0(b)<0\) give exactly one zero. The absolute guard count is therefore one even though its endpoint count is zero.

The rational checker encloses the shell's orders \(0\) through \(12\) with the existing certified Bessel series and recurrence. For \(m\ge13\) the upward recurrence again gives \(Y_m(a)<0\), and \(0<J_m(a)\le(a/2)^m/m!\). In particular \(D_m\ge2\), so \(|s_m-1|\le 2 E_m/D_m\le\pi aLJ_m(a)^2\). In each matrix sum the omitted tail, including both signs of \(m\), is at most
\[
   \frac{2(1+|c|)\pi aL}{1-(a/28)^2}
                       \left(\frac{(a/2)^{13}}{13!}\right)^2 <5.3\,10^{-15}.
\]
It gives \(t<0\) and \(|z|^2-(0.11-t)^2>0.001\), hence a positive eigenvalue above \(0.11\) and a strictly negative second eigenvalue. Run `python -IB scratchpad/unconditional-round/319-angular-cut.py`. [Exact rational checker](319-angular-cut.py)

Finally approximate the fixed positive measure \(L\,ds_{\partial B_a}\) by holes. It charges no sets of zero Sobolev capacity, by the trace inequality. The Dal Maso–Malusa construction distributes disjoint balls in the shrinking cells meeting the circle, with condenser capacities prescribed by the cell masses. All sufficiently fine finite arrays lie strictly inside \(Q\) and have connected exterior. The corresponding coercive Dirichlet problems converge to the surface-penalty form. The same convergence holds for the fixed-frequency outgoing problem: truncate in a fixed larger disk with its outgoing Dirichlet-to-Neumann operator, use local \(H^1\)-boundedness and strong \(L^2\) compactness, and pass to the limit with the capacitary correctors. The usual contradiction by normalization gives boundedness since the limiting homogeneous outgoing problem has only zero solution (Rellich outside the shell and transfer of zero Cauchy data inside). The annulus near the reporting circle is free. Interior regularity and the representation there give convergence of the scattered column with all angular derivatives. Every measured matrix entry therefore converges, including the point evaluations in the time-reversed channel. The two strict inertia margins persist for all sufficiently fine **finite sound-soft arrays**. No effective medium is used as the final obstacle. [Dal Maso and Malusa, perforated-domain approximation](https://arxiv.org/abs/funct-an/9303004) · [Passage from surface layers to measured far fields](../../Schiffer_Ansh/scratchpad/buried-energy-and-angular-delay.md)

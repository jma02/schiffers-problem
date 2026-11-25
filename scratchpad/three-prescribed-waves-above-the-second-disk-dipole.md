# A strict margin for three arbitrary prescribed waves at the second disk dipole

Let \(b=j_{1,2}=7.0155866698\ldots\). There is a universal \(\epsilon_3>0\) such that three arbitrary distinct incident plane waves distinguish any two different planar \(C^2\) sound-soft solids in a common closed disk of radius \(R\) whenever \(kR\le b+\epsilon_3\). Each solid has connected exterior. The number of material components and the spacing of the three directions are unrestricted. The proof uses the spectrum of a possible chamber concentrated against a circular interface.

## The only possible interface

A collision chamber has at least ten Dirichlet eigenvalues through \(k^2\), including six at \(k^2\). Strict disk comparison proves the assertion up to \(b\). If a uniform positive margin failed, rescaling to the unit disk \(B\) and taking a subsequence of collisions with \(k_j\downarrow b\) would give a relaxed Dirichlet form \(Q_\mu=\int|\nabla v|^2+\int|\tilde v|^2d\mu\) with domain \(X=H^1_0(B)\cap L^2(\mu)\), having at least ten states through \(b^2\) and at least six at \(b^2\). Here \(\mu\) is a nonnegative capacitary measure. The ordinary disk has eight strict lower modes, two at \(b^2\), and its next level is strictly larger. Thus the relaxed form has exactly ten states through \(b^2\), at most four strictly lower. Projecting the relaxed low spectral space onto the eight ordinary strict lower modes leaves both ordinary disk dipoles at \(b^2\), with zero \(\mu\)-energy, by equality in the variational comparison. Their squared magnitudes sum to a constant times \(J_1(br)^2\). Consequently \(\mu\) vanishes off the circle \(\Gamma=\{r=p\}\), \(p=j_{1,1}/b\), since the origin has zero capacity. [Chamber count](three-to-five-prescribed-waves-in-a-disk.md) · [Relaxation and disk comparison](two-prescribed-waves-above-the-disk-sextupole.md)

Write \(q=Q_\mu-b^2\|\cdot\|_2^2\), using the complexified form. The subspace with zero trace on \(\Gamma\) is
\[
 Z=H^1_0(B_p)\oplus H^1_0(B\setminus\overline{B_p}).
\]
Every member of \(Z\) vanishes quasi-everywhere on \(\Gamma\) by smooth approximation from the two sides. Thus all of \(Z\) belongs to \(X\), and the \(\mu\)-energy only depends on the trace. Each of the two Dirichlet pieces has one eigenvalue below \(b^2\) and the angular dipole doublet at \(b^2\). For the inner disk this is the first dipole. On the annulus the zero-free radial profile \(J_1(br)\) has angular order one and vanishes at both ends. The first radial eigenvalue strictly increases with angular order. The second order-zero radial level exceeds \(b^2\), since conjugating by \(\sqrt r\) gives the lower bound \((2\pi/(1-p))^2-1/(4p^2)>b^2\). The coarse bounds \(0.54<p<0.55\), \(7<b<7.02\) suffice. Every higher radial index has the same exclusion.

Denote the possible traces \(\operatorname{Tr}_\Gamma X\) by \(Y\). They belong to \(H^{1/2}(S^1)\). If \(Y=0\) the global form coincides with the split Dirichlet problem and has just four threshold modes. Otherwise the two moments against \(\cos\theta,\sin\theta\) have rank two on \(Y\). Indeed, \(Y\) is closed under smooth angular multipliers, by smooth extension into an annular neighborhood of \(\Gamma\). If a nonzero first harmonic \(h\) annihilated \(Y\), each \(f\in Y\) would satisfy \(hf=0\) almost everywhere after testing with all multipliers. Since \(h\) has no positive-measure zero set, this would give \(Y=0\).

## A nonnegative form on circular traces

Let \(Y_0\) consist of the traces in \(Y\) orthogonal to the two first harmonics. Each \(f\in Y_0\) has a lift \(u_f\in X\) solving the Helmholtz equation at \(b\) separately in the disk and annulus with that trace and outer Dirichlet value zero. In fact any \(H^1\) lift in \(X\) can be corrected by an element of \(Z\). The solvability conditions on the two dipoles of each piece hold by integration by parts because their boundary normal derivatives on the circle are multiples of its first harmonics. Inverting the shifted operator on the complement of these four eigendirections gives the correction. Thus \(q(u_f,z)=0\) for all \(z\in Z\), and \(D(f)=q(u_f,u_f)\) is independent of the lift solving these equations.

One has \(D(f)\ge0\) for every \(f\in Y_0\). If \(D(f)<0\), its lift and the two split ground states span a negative three-dimensional space \(W\). Take the two split inner-disk dipoles \(z_1,z_2\in Z\). Integration by parts identifies \(q(z_i,v)\) with the two independent trace moments, up to nonzero constants. Thus there are \(v_1,v_2\in X\) with \(q(z_i,v_j)=\delta_{ij}\). The vectors \(v_i-Mz_i\) have Gram matrix \(-2M I+O(1)\) for \(q\), with uniformly bounded pairings against \(W\) since \(q(z_i,W)=0\). For large \(M\) these vectors and \(W\) span a negative five-dimensional space. This contradicts the four-mode bound.

At most two linearly independent global threshold eigenfunctions can have zero trace. Such a function is a split dipole in each of the two pieces. The two conormal jumps must annihilate every trace in \(Y\). The rank-two moment condition forces both jumps to vanish, leaving just the two ordinary disk dipoles. Hence at least four linearly independent traces arise from global threshold eigenfunctions. Their span \(F\) lies in \(Y_0\), by testing against the split dipoles, and \(D=0\) on \(F\).

With \(f=\sum c_n e^{in\theta}\) written in angular coordinates on \(\Gamma\), separation of variables and integration by parts give
\[
 D(f)=2\pi\sum_{n\ne\pm1} t_{|n|}|c_n|^2+\int_\Gamma|\tilde f|^2\,d\mu .
\]
Here \(t_n\) is \(p\) times the difference of the two radial derivatives at \(p\) of the interior and exterior lifts with unit trace. For \(n\ge2\), putting \(z=bp=j_{1,1}\), the Wronskian gives
\[
 t_n=\frac{2J_n(b)}{\pi J_n(z)\,[J_n(z)Y_n(b)-Y_n(z)J_n(b)]}.
\]
The representation of the gradient and mass part follows first for individual Fourier modes. For a general \(H^{1/2}\) trace orthogonal to the dipoles the lift on their complements is a bounded map to piecewise \(H^1\), so Fourier truncations converge for this part of the form. The measure term stays in its original trace form throughout.

Choose a nonzero \(f\in F\) with \(c_0=c_2=c_{-2}=0\), using the complex dimension at least four. Its only frequencies have \(|n|\ge3\). Both \(e^{i\theta}f\) and \(e^{-i\theta}f\) belong to \(Y_0\); the measure contributions of both equal that of \(f\), including for an infinite capacitary barrier. Consequently
\[
 0\ \le\ D(e^{i\theta}f)+D(e^{-i\theta}f)-2D(f)
   =2\pi\sum_{|n|\ge3}
       (t_{|n|+1}+t_{|n|-1}-2t_{|n|})|c_n|^2 .
\]
The circular derivative jumps obey \(t_{n+1}+t_{n-1}-2t_n<0\) for every \(n\ge3\). The finite low orders admit rational interval bounds, and the Bessel recurrences propagate a strict curvature bound at every higher order. Thus the displayed sum is strictly negative because \(f\ne0\). This excludes the limiting form and proves the uniform margin for the original obstacles. [Proof of the circular derivative inequality](disk-dipole-interface-symbol.md) · [Exact-arithmetic certificate](../Schiffer_Ansh/scratchpad/disk_dipole_interface_symbol.py)

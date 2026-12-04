# A common Dirichlet eigenspace pays for every rank loss along buried-rival chains

Fix a smooth connected planar Jordan host \(D\) and \(k>0\). Write \(B=\max(0,N^<_D(k^2)-1)\), where \(N^<_D\) is the number of Dirichlet eigenvalues strictly below \(k^2\), and \(q=\dim\ker(-\Delta_D-k^2)\). Suppose the collection of all strictly buried rival shapes which ever agree with \(D\) in one direction has finite inclusion width \(w\). If \(T\) is the total number of distinct bad incident directions, then
\[
                      2T\le wB+q .
\]
If \(q=0\), or if the boundary of \(D\) has a nonanalytic germ, the stronger integer bound is \(T\le w\lfloor B/2\rfloor\). These statements count possible directions across all rivals at fixed \(k\). Each individual scattering comparison is made with one prescribed traveling plane. [Original chain and antichain estimate](from-finiteness-to-one-wave.md)

Choose one rival \(K_i\) for each bad direction and group assigned directions by rival in sets \(S_i\) of size \(m_i\). Thus all sets \(S_i\) are disjoint. It suffices to work with any finite selection of distinct directions. The shell \(\Omega_i=D\setminus K_i\) is connected. Its Dirichlet eigenspace at \(k^2\) contains all real and imaginary parts of its matching physical totals. Let \(s_i\) be the dimension of the real kernel of the map
\[
    c\in\mathbb C^{S_i}\ \longmapsto\
       \operatorname{Re}\sum_{d\in S_i}c_d U_{K_i,d}|_{\Omega_i}.
\]
Precisely \(2m_i-s_i\) independent real shell modes result. If \(c\) is in the kernel then the real projection of this combination vanishes on the whole connected exterior of \(K_i\). Its finite incident sum \(I_c=\sum c_d e^{ikd\cdot x}\) has zero real part: the real incident part decays at infinity, and averaging its squared modulus over expanding balls detects every nonzero grouped coefficient. The remaining scattered combination has zero real part and is outgoing. Its pure-imaginary values make it incoming as well, forcing it to vanish. Conversely these two conditions exactly give the kernel. This is the standard exact rank formula. [Prescribed-column real rank](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/finite-list-for-prescribed-columns.md)

In particular, \(-i I_c\) for \(c\) in the kernel is a real entire Helmholtz eigenfunction on \(D\) with zero Dirichlet trace, since the original host matches all those columns. Its map from the kernel to the real Dirichlet eigenspace of \(D\) is injective by independence of distinct complex exponentials. Across *all* selected rivals these subspaces are jointly independent: a relation on \(D\) extends to the plane, and each oriented incident frequency occurs in only one \(S_i\). Therefore \(\sum_i s_i\le q\). In fact \(q\) can be replaced by the dimension of the smaller real subspace of host modes spanned by transparent finite superpositions with these supports. If the host wall has a nonanalytic germ, no nonzero such entire solution can vanish along its whole smooth wall, by the planar nodal branch expansion. All \(s_i\) then vanish.

Partition the selected rivals into at most \(w\) inclusion chains. On each chain the shell eigenvalue index blocks for \(k^2\) are disjoint by strict domain monotonicity, and they lie between slots 2 and \(N^<_D(k^2)\). Consequently \(\sum_i(2m_i-s_i)\le wB\). Adding the single true-domain bound gives the assertion, independent of the number of rivals originally contemplated. With no rank losses, apply integrality separately on each chain.

There is a further bound on low-index chains even when \(D\) is resonant. Any nonzero finite sum of at most five distinct oriented planar traveling waves cannot vanish on a smooth closed Jordan wall. Thus for an assigned set of size \(m_i\), its kernel has dimension \(s_i\le\max(0,m_i-5)\). To see the dimension step, the coefficient vectors of purely imaginary incident sums form a real subspace with trivial intersection with its own multiple by \(i\). Any real basis of the kernel is complex-linearly independent. The complex kernel of incident traces on \(\partial D\) has codimension at least \(\min(m_i,5)\), since every such subset of five or fewer columns is independent there. Hence the cluster costs at least \(m_i+\min(m_i,5)\) slots. [Minimum number of planar waves on a smooth closed wall](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/five-plane-waves-and-closed-planar-walls.md)

Summing along one chain with \(t=\sum m_i\) gives \(t+\min(t,5)\le B\). Thus always
\[
                  T\le w\,\max\{\lfloor B/2\rfloor,B-5\}.
\]
In particular the factor-of-two count holds on all such planar chains when \(B\le10\), including resonant true hosts. If several rivals match within the same direction it is counted just once throughout.

**What worked.** The independent transparent standing waves responsible for a loss of real shell rank all live on the same known true material. Their frequency supports can be chosen disjoint by assigning each bad direction once, so its eigenspace budget is paid only once across the entire finite-width family.

**Where it stops.** The unconstrained collection of strictly buried rivals has no established finite width. Even a small finite count of possible directions does not decide whether a particular prescribed direction is one of them.

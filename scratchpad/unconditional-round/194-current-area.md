# Directional current bounds the area hidden from the common unbounded chamber

For a planar native obstacle in a disk of radius \(R\), the area of the complement \(H_F\) of the common unbounded complex-nonzero chamber obeys
\[
                   k^2 |H_F|=O\!\left(\max\{1,kR\}^6\right).
\]
Consequently the entire single-plane list satisfies \(\log_2 L=O(\max\{1,kR\}^6)\). This improves the eighth power obtained by enclosing \(H_F\) in the disk where the scattered modulus can exceed one. It uses the actual common chamber, whose complement contains every matching obstacle and every bounded nonzero chamber of every candidate. The obstacle class and uniformity are those of the all-size planar bound. [All-size angular estimate](191-all-size-planar-list.md) · [Native chamber and volume list bound](../../finite-list/finite_list.tex)

## A measurable length budget on exterior lines

Set \(k=1\), choose the native center as origin, and write \(p=e^{id\cdot x}\), \(U=p+w\), \(J=\Im(\bar U\nabla U)\). All quantities with \(|x|>a=R\) are determined by the far field and the given native disk. Let \(e\) have \(\alpha=d\cdot e>0\) and write \(\ell_s=\{x:e\cdot x=s\}\). For almost every \(|s|>a\) and each \(b>1/\alpha\),
\[
 \mathcal H^1(H_F\cap\ell_s)
       \le \int_{\ell_s}(1-bJ\cdot e)_+\,d\mathcal H^1.             \tag{1}
\]
The infimum over \(b\) may be taken separately on each line. The integrand has bounded support because \(J\to d\) at infinity. The inequality can also be integrated directly over any finite measurable collection of such lines.

On each bounded native complex-nonzero chamber \(C\), the physical field is a complex Dirichlet eigenfunction. Testing its weak equation by \(\phi U\), with \(\phi\) smooth and real, shows \(\operatorname{div}(\mathbf1_C J)=0\) after zero extension. The pushforward of its normal component under \(x\mapsto e\cdot x\) consequently has zero distributional derivative and compact support. Hence its flux on almost every complete line vanishes. The same holds for the sum over all bounded native chambers, of which there are finitely many. Outside the disk their union agrees with \(H_F\) up to area zero, since the remaining analytic zero set has area zero. Thus on almost every line missing the disk, the concealed length equals the integral of \(1-bJ\cdot e\) restricted to the concealed set. Taking the positive part on the full line gives (1). The earlier sign test localizes a chamber's projection to lines on which the current reverses. Formula (1) bounds the amount of concealed length even on those lines. [Slice-flux identity](../../Schiffer_Ansh/scratchpad/chamber-directional-current.md)

Choose orthogonal \(e_1,e_2\), each at angle \(\pi/4\) to \(d\), and \(Q\ge a\). The square \(K_Q=\{x:|e_i\cdot x|\le Q,\ i=1,2\}\) has area \(4Q^2\). An upper bound for \(|H_F|\) is this area plus the two integrals of the right side of (1) over \(|s|>Q\), optionally minimized line by line. If the resulting bound is at most \(2\pi j_{0,1}^2\), the full list is a singleton. If \(a\le j_{1,1}\), the bound may additionally be compared with \(|A|+2\pi j_{0,1}^2\), where \(A\) is the native solid. A strict bound below that sum suffices because every distinct rival forces one bounded chamber of the native field, disjoint from \(A\). [Native containment and the endpoint](190-pocket-leak.md)

There is a restricted test when a polygon \(P\) with connected exterior encloses the native and all rival solids. For \(a\le j_{1,1}\), any distinct rival forces a bounded native chamber \(C\) behind the unbounded joint exterior, and \(C\subset P\). Apply the line argument to \(\mathbf1_C J\). On each line only \(P\cap\ell_s\) is needed on the right of (1), and the central square contribution is at most \(|(P\cap K_Q)\setminus A|\). If these costs sum to less than \(2\pi j_{0,1}^2\), uniqueness follows. This formulation uses only a solid-enclosure certificate, since the particular comparison chamber is inside the polygon. Other bounded chambers of the native total may extend beyond it. [Solid-enclosure argument](184-far-guard.md) · [Polygon available through 2.30](186-list-two.md)

## An exact exterior test using both measured quadratures

Let \(D=\{r>a\}\), choose a bounded polygon or disk \(P\) containing the native disk, and put \(u=\Re U,\ v=\Im U\) on \(D\). Let \(T_P\) be the union of the connected components of \(D\cap\{U\ne0\}\) that do not meet \(D\setminus\overline P\). Its area admits the exact variational formula
\[
 |T_P|=\inf_{X,Y\in C_c^\infty(D;\mathbb R^2)}
  \int_{P\cap D} [1-\operatorname{div}(uX+vY)]_+\,dx .           \tag{4}
\]
Every smooth test pair therefore gives an upper bound from the measured exterior field. In the restricted polygon test, \(\pi a^2-|A|+|T_P|<2\pi j_{0,1}^2\) suffices for uniqueness when \(a\le j_{1,1}\). If the material area is unknown it may be dropped. When \(a\le j_{1,1}\), \(|T_P|=0\) suffices by the disk eigenfunction continuation argument, even when its area inequality is inconclusive. [Discrepancy outside the native disk](190-pocket-leak.md)

For proof maximize \(\int f\) over \(0\le f\le1\) supported in \(P\cap D\), extended by zero in \(D\), subject to \(u\nabla f=v\nabla f=0\) distributionally in \(D\). On the open nonzero set these identities force \(f\) to be constant on each connected component, by local division by a nonzero quadrature. It must vanish on a component reaching the open exterior of \(\overline P\). Conversely \(f=\mathbf1_{T_P}\) satisfies the two equations. For example in \(\int f\operatorname{div}(uX)\) first multiply \(uX\) by a smooth cutoff equal to zero for \(|U|<\epsilon\) and one for \(|U|>2\epsilon\). On the support of this vector field, \(f\) is locally constant, so the integral vanishes. The cutoff error tends to zero by dominated convergence since \(|u||\nabla\chi_\epsilon|\le C|\nabla U|\) where it varies and the analytic zero set has area zero. The same holds for \(v\). The maximum is therefore exactly \(|T_P|\).

The unit order interval of \(L^\infty(P\cap D)\) is weak-star compact and convex. Apply the affine minimax theorem to \(\int f[1-\operatorname{div}(uX+vY)]\) on this interval and the vector space of test pairs. Minimizing first over tests enforces precisely the distributional constraints. Maximizing first over \(f\) gives the positive-part integral, proving (4). Keeping only the physical-current constraint \(\operatorname{div}(fJ)=0\) instead gives the corresponding dual \(\inf_{\psi\in C_c^\infty(D)}\int_{P\cap D}(1-J\cdot\nabla\psi)_+\). Its admissible densities are constant along current trajectories up to the inner rim. Thus the full two-quadrature formula also uses paths through nonzero pressure that cross current trajectories. [Sion's minimax theorem](https://doi.org/10.2140/pjm.1958.8.171)

## Integrating the angular energy instead of the uniform amplitude

Let \(G\) be any radius containing \(H_F\) and take \(Q\ge a+1\). In applying (1) one may restrict its right side to \(B_G\) because the concealed set lies there. Pointwise,
\[
 |J\cdot e-\alpha|\le\alpha |w|+|\partial_e w|+|w|\,|\partial_e w|.
\]
Using \(2z\le\tfrac12+2z^2\) twice and \(2uv\le u^2+v^2\), one obtains
\[
 (1-2J\cdot e/\alpha)_+
 \le (2+1/\alpha)|w|^2+(2/\alpha^2+1/\alpha)|\partial_e w|^2.
\]
Sum this bound for the two orthogonal line families. Their measured parts lie in \(Q<r<G\). A cutoff \(\chi\) equal to one on this annulus, vanishing below \(Q-1\) and above \(G+1\), can be taken with \(|\nabla\chi|\le1\). The exterior homogeneous Helmholtz equation gives
\(\int|\nabla(\chi w)|^2=\int(\chi^2+|\nabla\chi|^2)|w|^2\). If \(Q-1=a\), first take a strictly larger \(Q\) and pass to the limit. Putting \(\alpha=1/\sqrt2\) gives
\[
        |H_F|\le 4Q^2+(12+4\sqrt2)
              \int_{Q-1<r<G+1}|w|^2\,dx .                         \tag{2}
\]
When \(G\le Q\) the square alone suffices.

In the all-size certificate let \(m=64\lceil(64\max(1,a))^2\rceil\), \(t=m+1\), \(G=64t^2\), and \(Q=2t+1\). For \(r\ge2t\), the squared \(L^2(d\theta/(2\pi))\) norm of the first \(|n|\le m\) scattered orders is at most \(S^2/r\), since each Hankel factor obeys \(|H_{|n|}(r)|\le 1/\sqrt r\). Here \(S^2=\sum_n |b_n|^2\) is the outgoing coefficient energy. The remaining tail has pointwise modulus at most \((1+S)/\sqrt r\) as proved by the factorial coefficient estimate. The two parts are angularly orthogonal. Parseval and radial integration now give
\[
  |H_F|\le 4Q^2+36\pi\,[S^2+(1+S)^2](G+1),\qquad
                 S\le\sqrt{2m+1}+2 .                              \tag{3}
\]
This is \(O(m^3)\). More generally (2) gives \(O(m^2+mG)\) with any improved bound \(G\) on the common hidden set. The native material has positive area, and each bounded physical chamber has area at least \(2\pi j_{0,1}^2\). For explicit constants the bounds give \(k^2|H_F|<5.4\cdot10^{20}\max(1,kR)^6\). The finite-list comparison tree supplies at least \(\lceil\log_2 L\rceil\) bounded chambers of one matching field. Their simultaneous inclusion in the common \(H_F\) gives \(\log_2L<1.6\cdot10^{19}\max(1,kR)^6\). The numerical constants can be reproduced with `python3 -IB scratchpad/unconditional-round/194-current-area.py`. No upper estimate for the native pressure inside its disk is needed. [Tail and optical bound](191-all-size-planar-list.md) · [One candidate on a tree path](../one-candidate-carries-a-finite-list-path.md)

The size-only estimate counts many candidates. To exclude the last rival at 2.30 by (1) one needs a sharper bound on the negative and near-zero current on the reporting lines for that size class.

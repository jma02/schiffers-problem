# A radial cutoff for the directional current

Suppose a planar native sound-soft obstacle is contained in a disk of radius \(R\). Write \(A=\max(1,kR)\). The common unbounded complex-nonzero chamber has complement \(H_F\) of area \(k^2|H_F|=O(A^6)\). This gives \(\log_2 L=O(A^6)\) for the full one-wave list. The radial proof below uses one volume test. A linewise form gives an explicit constant and sharper data-dependent tests. [Linewise proof](194-current-area.md)

Scale to \(k=1\), center the disk at zero and put \(p=e^{id\cdot x}\), \(U=p+w\). Let \(m=64\lceil(64A)^2\rceil\), \(Q=4(m+1)\) and \(G=64(m+1)^2\). The native scattered field has angular mean square at most \(Cm/r\) for \(r\ge 2(m+1)\). Indeed its orders through \(m\) have coefficient squared norm \(S^2\le Cm\) and Hankel moduli bounded by \(1/\sqrt r\). Its remaining tail has supremum at most \((1+S)/\sqrt r\). Also \(H_F\subset B_G\). Radial integration followed by the Helmholtz Caccioppoli identity on a slightly larger annulus gives
\[
 E=\int_{Q<|x|<G}(|w|^2+|\nabla w|^2)\,dx\le CmG.
\]
For the derivative estimate take a cutoff equal to one on the annulus, supported between \(Q-1\) and \(G+1\), and use \(\int|\nabla(\eta w)|^2=\int(\eta^2+|\nabla\eta|^2)|w|^2\). [Uniform expansion and enclosure](191-all-size-planar-list.md)

Let \(D_b\) be the union of the bounded complex-nonzero chambers of the native field, and \(J=\Im(\overline U\nabla U)\). Each chamber restriction \(U_C\) is a Dirichlet eigenfunction. Testing its equation by \(\phi U_C\) with real smooth \(\phi\) proves \(\int_C J\cdot\nabla\phi=0\). Sum over chambers. Let \(\chi\) be a radial cutoff equal to zero through \(Q\), equal to one from \(2Q\), with \(|\chi'|\le 2/Q\). Use \(\phi=(d\cdot x)\chi\). A compact cutoff beyond \(G+1\) makes the test compactly supported. On the transition annulus \(|\nabla\phi|\le 5\), while outside \(2Q\) it equals \(d\) up to \(G\).

Writing \(X=|D_b\setminus B_{2Q}|\), the contribution of the constant incident current is at least \(X-CQ^2\). The remaining current obeys \(|J-d|\le |w|+|\nabla w|+|w||\nabla w|\), so Cauchy–Schwarz on \(D_b\cap(B_G\setminus B_Q)\) gives
\[
 X\le CQ^2+C\sqrt{(X+CQ^2)E}+CE.
\]
Young's inequality yields \(X\le C(Q^2+E)\). Outside the native solid, the complement of the common chamber agrees with \(D_b\) up to the analytic zero set of area zero. Thus \(|H_F|\le C(m^2+mG)=O(m^3)\). Every bounded chamber of any matching candidate lies in \(H_F\) and costs a universal positive area in scaled units. The comparison tree provides one matching candidate with at least \(\lceil\log_2 L\rceil\) disjoint bounded chambers. This gives the full-list estimate. [Comparison-tree theorem](../../finite_list_short.tex)

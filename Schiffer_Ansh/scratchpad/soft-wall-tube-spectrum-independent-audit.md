# Physical discrepancy chambers in a known material shell

Fix one traveling plane wave at \(t=k^2>0\) in any \(n\ge2\). Let two distinct sound-soft solids have bounded smooth walls, connected exteriors \(E_1,E_2\), and the same entire complex far-field column. Write \(U_i\) for their total fields. Both solids are contained in \(\bar W\setminus V\), with \(W\) bounded, connected, Lipschitz and with connected exterior. Initially let \(V\Subset W\) be bounded, connected and Lipschitz. Write \(N_O^{<}(t),N_O^{\le}(t)\) for Dirichlet eigenvalue counts with multiplicities.

## 1. Removing all matching germs gives the chambers needed for a free core

Let \(G\) be the union of **all** connected open components of \(E_1\cap E_2\) on which \(U_1=U_2\) as analytic functions. Rellich ensures that its unbounded component belongs to \(G\). On side \(i\) use the connected open components \(C\) of \(E_i\setminus\bar G\). Every such \(C\) is in \(W\): the open connected exterior of \(W\) is in \(G\), and an open \(C\) cannot meet its Lipschitz boundary without reaching the exterior. Each boundary point of \(C\) lies in one of the closed solids. Indeed any joint fluid point has a neighborhood either in \(G\) or in a single mismatched component. The real and imaginary parts of \(U_i\) vanish on \(\partial C\), by zero physical trace on its own wall or by continuity of matching fields approaching the other wall. Both are nonzero independent real weak Dirichlet eigenfunctions at \(t\) on \(C\). Independence follows by unique continuation in \(E_i\) to the traveling plane wave at infinity. For the \(H_0^1(C)\) assertion, extend by zero into its own solid for finite local \(H^1\) energy. For a real component, the levels \((u-\epsilon)_+\), \((-u-\epsilon)_+\) restricted to \(C\) are compactly supported there by continuity and boundedness, and their difference tends to \(u|_C\) in \(H^1(C)\). Thus the third Dirichlet eigenvalue of \(C\) is at most \(t\), since the connected-domain ground state is simple. Taking individual complex-nonzero chambers here could introduce nodal boundaries inside the proposed free core.

At least one side has a nonempty chamber: an open material difference supplies a ball in one exterior and the other solid, outside \(\bar G\). If \(\lambda_3(W\setminus\bar V)>t\), every existing \(C\) meets \(V\), as otherwise monotonicity would force \(\lambda_3(C)>t\). Since \(\partial C\) is in material, connected \(V\) then lies entirely in \(C\). It is in a single **mismatched component** \(H\) of the joint exterior. Consequently both sides have exactly one chamber, each containing \(V\), and the pair is incomparable. A nested pair has connected joint exterior and no mismatched pocket. The earlier matched-germ volume account is compatible with this proof but integrates physical nonzero chambers instead. [Overlap volume identity](soft-overlap-volume-and-ambiguity.md).

Both spectral inclusions \(V\subset C\subset W\) are strict in the sense needed for *every* eigenvalue. There is an open own-material set in \(W\setminus\bar C\). To get an open subset of \(C\setminus\bar V\), follow a path in connected \(E_i\) from a point of \(H\) to infinity and take its first departure point \(p\in\partial H\cap E_i\). It belongs to the other wall. A sufficiently small smooth-wall chart about \(p\) lies in \(E_i\) and its other-side fluid half is connected, hence lies in \(H\). The chart misses all matched overlap components. A smaller chart thus lies in \(C\), and the other-body material half gives the required open subset, disjoint also from \(\bar V\) by openness. Strict Dirichlet monotonicity for a connected larger domain follows by min-max and unique continuation when the smaller competitor omits an open ball. It applies to nonsmooth and disconnected smaller competitors as well. Hence

\[
           N_W^{<}(t)\ \ge N_C^{\le}(t)\ \ge N_C^<(t)+2
                     \ \ge N_V^{\le}(t)+2.                    \tag{1}
\]

If \(W\setminus\bar V\) is connected, \(\lambda_3(W\setminus\bar V)\ge t\) already forces capture. A \(C\) avoiding \(V\) would be a subdomain of this connected shell omitting an open own-material ball, and hence its third eigenvalue would be strictly higher. Connectedness of the shell matters for this particular endpoint improvement. A shell component empty of own material is possible for a disconnected shell.

## 2. Multiple connected free cores and chamber partitions

Let \(V=\bigsqcup_{j=1}^s V_j\) with disjoint compact closures. Assume \(\lambda_3(W\setminus\bar V)>t\), with equality again allowed for a connected shell. Each physical chamber on either side contains a nonempty collection of complete cores. A core is active just when it lies in a mismatched joint component, independently of the side. For side \(i\), its chambers partition the active indices into nonempty blocks \(S\) of whole cores. The two partitions need not agree. Every chamber \(C_S\) holds opposite open material by the same exit argument for a mismatched component containing one of its cores. Thus

\[
   N_{C_S}^<(t)\ge\max\left(1,\sum_{j\in S} N_{V_j}^{\le}(t)\right).
\]

Adjoin the inactive cores themselves to the union of all chambers on this side. This disjoint open union is inside \(W\) and omits its entire open own material, so its \(\le t\) count is bounded by \(N_W^<(t)\). Adding the individual counts yields for either side, with \(r_i\) chambers,

\[
 N_W^{<}(t)-\sum_{j=1}^sN_{V_j}^{\le}(t)
 \ \ge 2r_i+\#\{S:\ \sum_{j\in S} N_{V_j}^{\le}(t)=0\}.    \tag{2}
\]

For individual block screening let \(W_S\) be the connected component of \(W\setminus\bigcup_{j\notin S}\bar V_j\) containing \(C_S\). If no such component contains every core in \(S\), that block is impossible. The chamber count also requires \(N_{W_S}^{\le}(t)\ge 2+\max(1,\sum_{j\in S}N_{V_j}^{\le}(t))\). Here the upper endpoint uses \(\le\) unless the connected \(W_S\) is known to contain an open subset missed by \(C_S\), in which case \(<\) applies. Among several free cores this can exclude particular candidate partitions even when the global count permits a collision.

## 3. Band stability near whole walls and a fully explicit large-box family

For a smooth bounded connected domain \(\Omega\) with connected exterior take outer and inner parallel wall offsets \(W_\epsilon,V_\epsilon\). For sufficiently small \(\epsilon\) these retain the required topology. The volume of the shell tends to zero, so its first eigenvalue tends to infinity by Faber–Krahn. Its two bounding domains have individual Dirichlet eigenvalues converging to those of \(\Omega\), for example by the near-identity collar diffeomorphisms transporting Rayleigh quotients. Equation (1) requires an integer \(j\ge1\) with

\[
                      \lambda_{j+1}(W_\epsilon)<t<\lambda_j(V_\epsilon).
\tag{3}
\]

Indeed take \(j=N_{V_\epsilon}^{\le}(t)+1\). Thus if the spectrum of \(\Omega\) has no eigenvalue of multiplicity at least two in the closed prescribed band, no collision is possible for sufficiently small \(\epsilon\), simultaneously throughout this band. There are only finitely many relevant indices. For a disjoint union of separated filled components with connected exterior, a chamber is confined to one connected outer offset, and the argument applies there componentwise (strictness is unnecessary in the compactness limit). A repeated eigenvalue from two separate reference components alone does not obstruct this application. For an arbitrary domain whose exterior has a bounded hole, the hole is not automatically attached to the measured component; use instead a filled outer enclosure and the free-core partition analysis. Merely quoting its own simple Dirichlet spectrum in that case skips a topological step.

For a centered star-shaped \(\Omega\) with positive radial function bounded by \(R\), homothetic offsets \(W=(1+s)\Omega,V=(1-s)\Omega\) make (3) particularly simple. Two consecutive Dirichlet levels of \(\Omega\) must lie in the open interval \(((1-s)^2t,(1+s)^2t)\). On radial segments of the shell, the one-dimensional Dirichlet Poincaré inequality with comparison of the extreme weights \(r^{n-1}\) gives

\[
       \lambda_1(W\setminus\bar V)\ \ge
       \frac{\pi^2}{4s^2R^2}\left(\frac{1-s}{1+s}\right)^{n-1}.
\tag{4}
\]

As a concrete Lipschitz reference choose the rectangular box with sides \(L_j=L\alpha^{-(j-1)/2}\), \(\alpha=2^{1/n}\). Its eigenvalues, in units \(\pi^2/L^2\), are \(\mu_m=\sum_{j=1}^n m_j^2\alpha^{j-1}\), \(m_j=1,2,\dots\). They are all simple by irreducibility of \(X^n-2\). For \(T=(KL/\pi)^2\), two distinct levels \(\le3T\) differ in those units by at least \(A^{-(n-1)}\), \(A=\max(1,6T)\). The difference is a nonzero algebraic integer, whose other \(n-1\) conjugates have absolute value at most the sum of the two levels, hence at most \(A\); its integer norm has modulus at least one. For \(s\le1/2\) every level permitted by (3) is \(\le3T\) and their separation is strictly less than \(4sT\). Consequently the explicit bound

\[
 0<s\le\min\left\{\frac1{2A^n},\
        \frac1{2\sqrt{n\,3^{n-1}(1+T)}}\right\}                  \tag{5}
\]

rules out every collision for every individual wave up to \(K\). Indeed \(4sT\le A^{-(n-1)}/3\) by the first bound and (4) exceeds \(K^2\) by the second since \(R\le L\sqrt n/2\). No aperture or component-count restrictions are used. The measured obstacles in this box-wall tube remain arbitrary admissible smooth solids. Exact low-order enumeration can replace the coarse algebraic-integer spacing in (5) by an appreciably larger certified width.

The [planar enumeration](soft-wall-box-spectrum-check.py) uses integer sign comparisons for \(a+b\sqrt2\). It enumerates all levels through \(9T/4\), then checks (3) for each adjacent pair throughout the band and (4) for the shell. The following are the largest certified widths on a grid of step \(10^{-10}\) for these two particular tests, using the conservative circumference-radius bound \(R\le L\sqrt2/2\).

| \(KL/\pi\) | Levels checked | Homothety parameter \(s\) |
| ---: | ---: | ---: |
| 5 | 31 | 0.0008190414 |
| 10 | 135 | 0.0000849391 |
| 20 | 568 | 0.0000122795 |
| 40 | 2324 | 0.0000013763 |

**What worked.** Both endpoints in the spectral count are strict in the favorable direction. The mismatched overlap supplies an open opposite-material region inside each chamber, even when the physical fields disagree behind several contacts. Core partitions give an independent necessary condition per chamber, and quantitative spectral gaps produce pairwise identification at unbounded electrical sizes with a decreasing guaranteed tube thickness.

**Limits.** These are pairwise theorems within the specified material shell. At a limiting genuine doublet the two physical quadratures can occupy exactly the available two-dimensional space. Counting alone does not rule out that limiting case, nor are arbitrary single-wave rivals known from this argument to lie in the prior shell.

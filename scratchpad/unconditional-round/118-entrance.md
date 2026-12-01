# Counting buried completions with a measured trace on internal screens

Let \(W\) be a bounded connected smooth domain with connected boundary. Suppose the solid \(\overline W\) gives the measured column for one traveling plane at \(t=k^2>0\). Write \(L\) for the number of other compatible solids contained in \(\overline W\). They are strictly buried by the nested contact theorem. The following real Dirichlet form test uses a scalar zero sheet of the inward continuation and the values of the other quadrature on that sheet. It works at a Dirichlet resonance of either reporting domain.

## Data for a test

If \(L>0\), let \(P\Subset W\) be the filled union of these \(L\) solids. Their total fields agree in the unbounded common exterior. Its part \(C=W\setminus P\) is connected. Indeed it contains a connected collar of \(\partial W\), and a path in the common exterior from any point of \(C\) to infinity first meets this collar before leaving \(W\). The common field \(U\) vanishes on \(\partial W\) and on \(\partial P\). At a point of \(\partial P\), choose one of the finitely many native boundaries through that point and use continuity from the common exterior. Its two real quadratures belong to \(H^1_0(C)\), solve the Dirichlet equation at \(t\), and are independent by continuation to infinity and the prescribed traveling plane. For the Sobolev assertion one may use scalar level truncations of a native total field restricted to \(C\). [Filled unions and the extra shell chamber](109-signed-enclosure.md)

Fix a phase and write \(u=\Re(e^{-i\gamma}U)\), \(v=\Im(e^{-i\gamma}U)\). From the outer conormal and zero Dirichlet value, suppose inward continuation certifies a finite compact union \(\Sigma\) of smooth hypersurface patches in common fluid, with \(u|_\Sigma=0\) and known \(b=v|_\Sigma\not\equiv0\). For example take compact patches inside mandatory nonzero entrance chambers reached by the continuation of note 100. Only verified parts of the germs are needed. A proposed certificate is conditional on a strict filling, and must apply to every such filling. A freely chosen continuation through a joint zero wall need not qualify. Assume \(Y=W\setminus\Sigma\) connected. The screens have zero volume. Take \(b_0\in H^1_0(W)\) agreeing with the known \(v\) near the screens, using a cutoff supported in the known fluid. [Entrance continuation](100-data-wall.md)

Define
\[
 Q(w,z)=\int_W(\nabla w\cdot\nabla z-twz),\qquad
 X_b=H^1_0(Y)+\mathbb R b_0,\qquad I_b=n_-(Q|_{X_b}).
\]
Zero extension identifies \(H^1_0(Y)\) with the functions in \(H^1_0(W)\) vanishing quasi-everywhere on the screens. Hence \(X_b\) is closed and is independent of the chosen extension. There is just one extra coefficient for all the patches together. All signs and dimensions in this note are real. The negative index counts strictly negative directions.

## The list inequality

Let \(s\) be a certified lower bound for the number of nodal domains of \(u\) in \(C\), with \(s=2\) always available when \(L>0\). Indeed \(u\) changes sign, since the ground state in the connected shell is simple and \(t\) has multiplicity at least two. Scalar nodal domains seen in different mandatory complex chambers are distinct, since a path on which \(u\ne0\) cannot cross a joint zero. Then
\[
             3\lceil\log_2 L\rceil+s+1\ \le\ I_b.                    \tag{1}
\]
In particular \(I_b<s+1\) excludes even one strict filling. The index on the right is computed on \(W\) using only the specified phase traces. This can be applied to incomplete entrance information.

To prove (1), extend the restriction of \(u\) on each of \(s\) scalar nodal domains by zero. These functions belong to \(H^1_0(Y)\) by truncation and have disjoint nonzero sets and zero Dirichlet form. The extension of \(v\) from \(C\) belongs to \(X_b\). It pairs to zero with each nodal piece by the weak equation on \(C\), and is independent of them by its nonzero screen trace. The binary comparison tree for the \(L\) proper members supplies \(\lceil\log_2 L\rceil\) disjoint chambers in \(P\) of one native witness. In each take its lower ground state and its two independent threshold modes. Their extensions have disjoint supports up to chamber boundaries in the sense of Dirichlet forms, and have zero screen trace. Together the trials span a nonpositive space of the displayed dimension. Every trial vanishes on the open solid of the witness (choose the sole buried member when \(L=1\)). [Tree chambers inside the initial filled union](109-signed-enclosure.md)

The energy form on \(X_b\) has compact form embedding in \(L^2(W)\). A trial combination orthogonal to the strictly negative spectral subspace has zero energy and is a threshold eigenfunction of this restricted form. Testing in \(C_c^\infty(Y)\) gives the Helmholtz equation throughout the connected slit domain \(Y\). Unique continuation from the open witness material and the zero volume of \(\Sigma\) make the combination zero. Hence the projection is injective. The connectedness condition prevents an isolated component of the slit domain from supporting an undetected threshold mode.

## Computing the exact index

Write \(m=N_Y^<(t)\) for the ordinary Dirichlet count and \(E=\ker(-\Delta_Y-t)\). Put \(c(e)=Q(b_0,e)\) on \(E\).

* If \(c\ne0\), then \(I_b=m+1\).
* If \(c=0\), solve \(Q(b_0+w,z)=0\) for all \(z\in H^1_0(Y)\), choosing \(w\in H^1_0(Y)\) orthogonal to \(E\) in \(L^2\). Then \(I_b=m+\mathbf 1_{\{Q(b_0+w,b_0+w)<0\}}\).

Indeed on the \(L^2\)-orthogonal complement of \(E\) in the slit form domain the shifted form is invertible into its dual, by its spectral gap and compact resolvent. One correction \(w\) cancels all couplings to this complement. On \(E+\mathbb R(b_0+w)\) the remaining block has zero \(E\)-block and off-diagonal functional \(c\). A nonzero \(c\) gives one negative direction, for every value of the scalar diagonal. For \(c=0\) only the scalar diagonal contributes. The same argument covers \(E=\{0\}\). Thus counting all available traces independently on the several patches may lose information already fixed by the measured companion.

## Complete entrances and stopping

Suppose \(A_1,\ldots,A_a\) are distinct entire mandatory complex nonzero chambers in \(C\), with the screens in \(A_1\). Let \(\nu_\gamma(A_1)\) be the number of scalar nodal domains of \(u\) there and put
\[
 D=\nu_\gamma(A_1)+1+\sum_{j=2}^a N_{A_j}^{\le}(t).
\]
Then \(3\lceil\log_2 L\rceil+D\le I_b\) when \(L>0\). Use all scalar nodal pieces and the companion restricted to \(A_1\), and all nonpositive Dirichlet modes of each other chamber. The same truncation and projection proof applies. In particular every individual native completion with \(r\) additional bounded complex nonzero chambers inside \(W\) satisfies \(D+3r\le I_b\), using its own open material for unique continuation. Each extra chamber supplies its ground state and both physical quadratures.

When \(I_b<D+3\), the only possible buried exterior is the regular open set
\[
 E_*=\operatorname{int}\overline{(\mathbb R^n\setminus\overline W)
                              \,\cup\,\bigcup_{j=1}^a A_j}.
\]
Indeed interior native fluid away from the joint zeros is dense, and its chambers inside \(W\) cannot cross the zero wall \(\partial W\). Regular openness of an admissible exterior now determines it from this dense subset. Thus failure of admissibility or of the forward check for \(\mathbb R^n\setminus E_*\) rules out all strict fillings. When \(I_b<D+6\), each individual has at most one chamber left and the strict sublist has at most two members. In this regime the two conical continuation queries of note 106 apply at a nonsmooth inward frontier under that note's hypotheses. [Two probes when one chamber remains](106-inward-access.md)

There is a limit to the entrance test. Once the \(A_j\) have passed their full threshold and trace tests and their closures leave a spare open ball in \(W\), their own extended modes already force \(I_b\ge D\). Use the projection proof with that ball for unique continuation. Testing the regularity or the matching field of the remaining candidate matters at this point. The one-trace test and the earlier residual component counts are distinct sufficient tests. Neither the count nor successful local continuation constructs a second physical obstacle. [Residual component stopping test](100-data-wall.md)

# What a transverse planar seam implies for a single incident plane wave

Fix \(k>0\). Let \(D_1,D_2\) be connected bounded planar \(C^2\) sound-soft solids with connected exteriors. Suppose their complex far fields agree at the incident direction \(d\) for every receiver. At an exposed transverse crossing \(p\) of their walls the two exterior gradients agree by continuation through the common exterior sector and continuity up to the walls. Each is a complex multiple of its own real normal. Transversality therefore forces both gradients to vanish. For distinct incomparable Jordan candidates the exposed switches disconnect the boundary, so there must be at least two. The finite branching argument counts choices at those switches. [Tangent choices, §§3–5](../Schiffer_Ansh/scratchpad/soft-binary-tangent-choices.md) · [Global geometry, §5](../Schiffer_Ansh/scratchpad/fiber-extrema.md)

## A global radiation test at the proposed switch points

For one fixed candidate \(D\) and a marked wall point \(p\), put \(P_p(x)=\partial_{\nu_y}G_D(x,y)|_{y=p}\), with \(G_D\) the total outgoing Dirichlet Green function. Mixed reciprocity and differentiation up to the \(C^2\) wall give
\[
       P_p^\infty(\hat x)=c_k\,\partial_\nu U_D(p,-\hat x),
       \qquad c_k\ne0 .
\]
Here \(U_D(\cdot,\eta)\) is the total for the single traveling plane wave of direction \(\eta\). The far-field limit and boundary differentiation commute by local boundary estimates, or by representing the far field on a fixed enclosing circle. Thus all of a candidate's proposed exposed switches \(S=\{p_1,\dots,p_m\}\) must pass the single global test
\[
                  \sum_{p\in S}|P_p^\infty(-d)|^2=0 .
\]
If this quantity is positive at the prescribed direction, the proposed switch configuration is impossible at that measurement. [Mixed reciprocity for point sources and plane waves](https://num.math.uni-goettingen.de/bibi/preprintserie/preprints/kress/colton-kress.pdf)

For distinct \(p_j\), the analytic angular functions \(P_{p_j}^\infty\) are linearly independent. Indeed, a combination vanishing in all observation directions would give an outgoing combination of the \(P_{p_j}\) identically zero in the exterior by Rellich's lemma. Testing it against any smooth interior-supported forcing shows that the corresponding combination of normal derivatives of every outgoing, zero-Dirichlet forced solution vanishes at the marks, by the Green representation. This extends to bounded compactly supported forcing reaching the wall. Approximate the forcing in \(L^s,\ s>2\), by interior-supported tests, and use the truncated resolvent and local boundary \(W^{2,s}\) estimates to obtain convergence of the gradients at the marks. Now take as solution a compactly supported \(C^2\) local defining function times a cutoff at one mark, normalized to have unit normal derivative there and vanishing near all the other marks. Its forcing is bounded, giving a contradiction for any nonzero coefficient.

In particular the test has only finitely many zeros on the incident circle for any fixed nonempty \(S\). Angular analyticity and compactness of the circle give this finiteness. Linear independence of several angular functions still permits a common zero at the specified direction. Finiteness of the list obtained *at that direction* supplies no evaluations on a second incident direction.

## Why finite seam derivatives and angular analyticity cannot decide that last zero

There is an exact interpolation obstruction to this line of reasoning. Prescribe a direction \(d\), finitely many spatial points \(p_j\), a finite derivative order \(N\), and arbitrary order-\(N\) jets at those points coming from local Helmholtz solutions. Choose any open source ball with closure disjoint from the points. There are distinct reciprocal, jointly angle-analytic source response kernels, giving exactly the same full receiver column at \(d\), whose common total for \(e^{ikd\cdot x}\) realizes **all** the prescribed jets.

To prove this, use the outgoing fundamental solution \(\Phi_k\). The vectors of jets of \(\Phi_k(x-y)\) for \(y\) in the ball span the space of compatible jets at the marks. If a linear jet functional \(L\) annihilated them, the distribution \(W(y)=L_x\Phi_k(x-y)\) would vanish on the source ball and hence, by unique continuation, throughout the connected plane punctured at the marks. Its support is confined to those marks. For any independently chosen local Helmholtz solutions take a smooth compactly supported function \(v\) agreeing with them near each mark. Then
\[
          L(v)=\langle (-\Delta-k^2)W,v\rangle
              =\langle W,(-\Delta-k^2)v\rangle=0 .
\]
Finite dimensionality proves the spanning assertion. Subtract the jets of the incident plane wave from the targets and choose finitely many point sources at \(y_\ell\) with coefficients \(c_\ell\) giving exactly the difference.

For variable incidence \(\eta\), write \(a(\eta)_\ell=e^{ik\eta\cdot y_\ell}\). Use outgoing source coefficients \(M a(\eta)\) with \(M\) complex symmetric. Their far-field kernel is \(c_k a(-\hat x)^T M a(\eta)\), which has the acoustic reciprocity symmetry and is analytic in both angles. With \(a=a(d)\), choose \(\ell^T a=1\). The symmetric matrix
\[
            M=c\ell^T+\ell c^T-(c^Ta)\ell\ell^T
\]
has \(Ma=c\). Use at least two distinct source points, adding one with coefficient zero if needed. Replacing \(M\) by \(M+bb^T\) for any nonzero \(b\) with \(b^Ta=0\) preserves the entire measured column and every spatial value of this illumination. The two kernels differ at other angles, since a finite sum of distinct outgoing point sources with nonzero coefficient vector has nonzero far field by Rellich's lemma and its point singularities.

For a concrete target take the local germ
\[
       J_q(kr)\sin(q\theta)+ iJ_{2q}(kr)\sin(2q\theta),\qquad q\ge2 .
\]
It has two independent real phases and exactly \(q\) transverse soft lines near its center. The interpolation reproduces its jets to *any prescribed finite order*, simultaneously at any finite set of proposed switches, with the correct single incoming plane wave and an outgoing scattered field. The kernels in the construction represent compact point sources; they have no asserted sound-soft wall, passivity, or exact zero arcs. The exact local germ and the finite-jet interpolation distinguish two issues that a seam exclusion must connect: admissible local wall branches and their global completion by two closed Dirichlet walls. The global radiation test above can reject a given set of switch points. A proof that it rejects every transverse switch at the named incidence remains open.

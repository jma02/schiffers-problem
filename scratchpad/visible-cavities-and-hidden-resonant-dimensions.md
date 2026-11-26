# A measured far-field gap from visible cavities and hidden resonant dimensions

One prescribed traveling wave separates a squeezed sound-soft solid from obstacles that leave an exposed rectangular or spherical cavity and an isolated rectangular cavity of simple Dirichlet spectrum. The separation is a positive \(L^2\) far-field gap, uniform in incidence on each compact positive frequency band. Both cavities can have arbitrarily large fixed electrical size. In particular, a narrow passage to the isolated cavity can close in the limit at one of its resonant frequencies.

## Geometry and data

Let \(D\subset\mathbb R^n\), \(n\ge2\), be a bounded Lipschitz domain with connected exterior \(X=\mathbb R^n\setminus\overline D\). Fix finitely many bounded connected Lipschitz domains \(H_i\subset D\) and \(L_m\Subset D\), with the closures of all these rooms pairwise separated by positive distances. For each \(H_i\) fix a ball \(V_i\) centered on \(\partial D\) in a Lipschitz boundary chart, with
\[
                    H_i\cap V_i=D\cap V_i .
\]
Call \(H_i\) visible through \(V_i\) and \(L_m\) hidden. Let \(F\) be the part of \(D\) outside all the rooms.

Write \(D_{-\epsilon}=\{x\in D:\operatorname{dist}(x,\partial D)>\epsilon\}\) and \(D_{+\epsilon}=\{x:\operatorname{dist}(x,D)<\epsilon\}\). Consider compact variational sound-soft obstacles \(O_j,K_j\), each with connected exterior, such that for some \(\epsilon_j\downarrow0\)
\[
 \overline{D_{-\epsilon_j}}\subset O_j\subset\overline{D_{+\epsilon_j}},
 \qquad K_j\subset\overline{D_{+\epsilon_j}},\qquad
 |F\setminus K_j|\longrightarrow0.                                      \tag{1}
\]
For each \(W=H_i,L_m,V_i\) require
\[
      \operatorname{cap}_{1,2}(K_j\cap C)\longrightarrow0
                      \quad\text{for every compact }C\subset W .          \tag{2}
\]
Use the inhomogeneous \(H^1\) capacity in a fixed enclosing ball, also in dimension two. Eventual clearance of each such compact set suffices. The hypotheses allow thin passages through \(F\), obstacles approaching the room walls and additional trapping. The inner and outer obstacles need not be nested. All fields below have the variational Dirichlet condition, with their \(H^1_{\rm loc}\) zero extensions on the obstacle.

For directions \(\boldsymbol d=(d_1,\ldots,d_p)\) and \(k>0\), write \(U_D(k,d_s)\) for the total field of the solid \(\bar D\) under the plane wave \(e^{ikd_s\cdot x}\). Identify \(\mathbb C^p\) with \(\mathbb R^{2p}\) and set
\[
 T(c)=\Re\sum_{s=1}^p c_s U_D(k,d_s),\qquad
 E(W,k)=\ker(-\Delta_{W,\mathrm{Dir}}-k^2)\quad\text{over }\mathbb R.
\]
Define \(A(k,\boldsymbol d)\) to consist of the \(c\) for which one can choose \(e_i\in E(H_i,k)\) for each visible room so that \(e_i\) on \(V_i\cap D\) and \(T(c)\) on \(V_i\cap X\) together solve the Helmholtz equation weakly in \(V_i\). The zero eigenfunction is allowed. Both Dirichlet traces are zero, and the gluing condition equates the weak normal derivatives in the same normal direction. This definition makes sense at Lipschitz walls. The set \(A\) is a real linear subspace. Put
\[
                         h(k)=\sum_m\dim_{\mathbb R} E(L_m,k).
\]

**Gap criterion.** Suppose \(k_j\to k>0\) and \(\boldsymbol d_j\to\boldsymbol d\). If
\[
                   \operatorname{codim}_{\mathbb R} A(k,\boldsymbol d)>h(k),
                                                                         \tag{3}
\]
then (1)–(2) imply
\[
 \liminf_{j\to\infty}\ \max_{s\le p}
 \big\|u^\infty_{K_j}(\cdot;k_j,d_{sj})-
        u^\infty_{O_j}(\cdot;k_j,d_{sj})\big\|_{L^2(S^{n-1})}>0 .         \tag{4}
\]
If (3) holds throughout a compact set of frequencies and direction tuples, a single positive gap holds throughout that set in a sufficiently small geometric neighborhood. More explicitly, fix compact exhaustions \(C_{W,q}\uparrow W\) whose interiors cover \(W\). There are \(q\) and \(\gamma>0\) for which the maximum in (4) is at least \(\gamma\) whenever the squeeze and the inner offset width, the missing volume in \(F\), and all the capacities on \(C_{W,q}\) are at most \(1/q\). This quantifier follows by taking a contrary sequence with \(q\to\infty\) and extracting limiting parameters.

## Cancel the hidden resonances before taking a limit

Suppose (4) fails and pass to a sequence on which the measured differences tend to zero. The outer columns converge to those of \(\bar D\). Indeed the two outer inclusions give Mosco convergence of the truncated Dirichlet spaces. Any weak limit vanishes in \(D\), which gives the exterior zero trace by Lipschitz regularity. Functions supported away from \(\bar D\) give the dense recovery class (with unrestricted traces on the enclosing sphere). The outgoing Dirichlet-to-Neumann condition there, the Gårding inequality, compactness into \(L^2\) and exterior uniqueness give uniformly bounded solutions and convergence on free annuli. The latter gives far-field convergence. Thus each measured \(K_j\) column also converges in \(L^2(S^{n-1})\) to its \(D\) column. [Outer squeeze and fixed-sphere argument](a-measured-gap-for-arbitrary-buried-scatterers.md)

Use \(A=A(k,\boldsymbol d)\) and the eigenspaces at the **limiting** frequency. Choose a real orthonormal basis of each \(E(L_m,k)\). On \(A^\perp\) impose the equations
\[
             \int_{L_m} Y_j(c)\,\phi=0,\qquad
    Y_j(c)=\Re\sum_s c_s U_{K_j}(k_j,d_{sj})
\]
for every one of these basis elements \(\phi\). These are \(h(k)\) real linear equations. By (3) there is a unit solution \(c_j\in A^\perp\). Extract \(c_j\to c\in A^\perp\), \(\lVert c\rVert=1\). Choose concentric balls with \(\overline D\Subset B_s\Subset B_T\), leaving a fixed free annulus about \(\partial B_s\) for all large \(j\). Set
\[
       t_j=\frac1{\max(1,\|Y_j(c_j)\|_{L^2(B_T)})},\qquad
                   v_j=t_jY_j(c_j),\qquad t_j\to t\in[0,1].
\]

Here the normalization controls the chosen real combination even if individual complex fields are unbounded. To recall the argument, let \(a_j\) be the measured outgoing amplitude of the complex scattered combination with coefficients \(c_j\). The real part of this scattered field has incoming amplitude \(\overline{a_j}/2\) in the usual outgoing-amplitude convention. Subtract an entire Herglotz wave with this incoming amplitude. Its density is a frequency-dependent scalar times the reflected conjugate of \(a_j\), by the plane-wave asymptotics. The remaining scattered field is outgoing. Consequently \(Y_j(c_j)=I_j+w_j^{\rm out}\), where \(I_j\) is the real incident sum plus that entire wave. The measured \(L^2\) convergence gives smooth local convergence of \(I_j\) and \(L^2\) convergence of the far fields of \(w_j^{\rm out}\), with both limits given by the same decomposition of \(T(c)\). The decomposition is performed on each individual smooth far field before taking the limit. [Real combinations and measured Herglotz subtraction](a-measured-gap-for-arbitrary-buried-scatterers.md)

Testing with a cutoff times \(v_j\) gives the interior Caccioppoli estimate for the zero extensions on compact subsets of \(B_T\). Free Helmholtz estimates on the annulus about \(\partial B_s\) give smoothly precompact traces there. Outside that sphere, solve the fixed-sphere outgoing problem with trace \(v_j-t_j I_j\). This bounds \(v_j\) in \(H^1\) across \(\partial B_T\) and gives smooth convergence near that boundary on a subsequence. In particular \(v_j\rightharpoonup v\) in \(H^1(B_T)\) and \(v_j\to v\) strongly in \(L^2(B_T)\). The outgoing limit has the far field of the outgoing part of \(tT(c)\). Rellich uniqueness identifies it, and continuation through the connected \(X\), locally free by (1), gives
\[
                         v=tT(c)\quad\text{in }X\cap B_T .                \tag{5}
\]

The limit satisfies the Helmholtz equation in every room and every crossing ball. For a smooth test supported compactly in \(W\), take a compact neighborhood \(C\subset W\) of its support. By (2) choose cutoffs equal to one near \(K_j\cap C\) with \(H^1\) norm tending to zero. Multiplying the test by one minus the cutoff produces admissible tests converging strongly in \(H^1\). Weak convergence of \(v_j\) now gives the equation.

The limit vanishes almost everywhere in \(F\). Indeed \(\int_{F\cap K_j}|v|^2\le\|v-v_j\|_2^2\) and \(\int_{F\setminus K_j}|v|^2\to0\) by absolute continuity. Its interior trace on \(\partial D\) is zero by (5) and the common trace of an \(H^1\) field. Thus the zero extension of \(v|_D\) belongs to \(H^1(\mathbb R^n)\) and is supported in the union of the closed rooms. Smooth cutoffs isolate the pairwise separated closures. By the zero-extension characterization for Lipschitz domains, \(v|_{H_i}\in H^1_0(H_i)\) and \(v|_{L_m}\in H^1_0(L_m)\). Each restriction therefore belongs to the corresponding real eigenspace. The hidden restrictions are zero by their orthogonality to the full hidden eigenspaces and strong \(L^2\) convergence.

If \(t>0\), equation (5) and the Helmholtz equation across every \(V_i\) show that \(v|_{H_i}/t\) witnesses \(c\in A\). This contradicts \(c\in A^\perp\) and \(\|c\|=1\). If \(t=0\), \(v\) vanishes on the exterior side of each \(V_i\), hence on \(V_i\) and on the connected \(H_i\) by unique continuation. Then \(v=0\) throughout \(B_T\). But \(t_j\to0\) entails \(\|v_j\|_{L^2(B_T)}=1\) eventually, contradicting strong convergence. This proves (4).

## Visible rooms and one prescribed wave

For directions distinct modulo sign, any nonzero \(c\) gives a nonzero real incident trigonometric sum. Its squared average over expanding balls tends to the sum of the squared moduli of its distinct Fourier coefficients. The real scattered part tends to zero at infinity. Therefore \(c\mapsto T(c)\) is injective on the exterior. For \(c\in A\), the matching mode in a given visible room is unique by continuation across its crossing ball. If it vanishes, continuation also makes \(T(c)=0\) throughout \(X\). Hence \(A\) injects into every visible eigenspace. In particular the convenient sufficient condition
\[
                       2p>h(k)+\min_i\dim E(H_i,k)
\]
works for arbitrary visible shapes when there is at least one visible room and the directions are distinct modulo sign.

For **one wave**, a single visible ball or rectangular box gives the sharper conclusion \(A=0\) at every \(k>0\).

- **Ball.** Every ball eigenfunction extends to an entire Helmholtz field decaying like \(O(|x|^{-(n-1)/2})\). Indeed its spherical harmonic expansion has only finitely many degrees at a fixed eigenvalue (the angular energy grows with the degree). Each regular radial Bessel factor \(r^{-(n-2)/2}J_{\ell+(n-2)/2}(kr)\) has this decay. The zero mode choice extends as zero. Gluing on \(V_i\) identifies the extension with \(T(c)\) on the connected exterior by unique continuation. For \(c\ne0\), the real incident plane wave has positive limiting squared mean and the scattered field decays. This excludes the gluing. [Bessel large-argument asymptotic](https://dlmf.nist.gov/10.17.E3)
- **Rectangular box.** Products of Dirichlet sines span its eigenspace at every eigenvalue, including multiple eigenvalues. Each matching mode therefore has an entire extension \(Q\) that is a finite trigonometric polynomial. Gluing again gives \(Q=T(c)\) in \(X\). The trigonometric polynomial \(Q-\Re(c e^{ikd\cdot x})\) decays at infinity as the real scattered part. Its limiting squared mean forces it to vanish identically. Hence \(\Re(cw_D)=0\) in \(X\), where \(w_D=U_D-e^{ikd\cdot x}\) is outgoing. A purely imaginary outgoing field is zero. Indeed multiplication by \(i\) makes it real, so the squared Sommerfeld residual bounds \(k^2\) times its squared modulus on large spheres, and Rellich uniqueness applies. If \(c\ne0\) this forces \(w_D=0\), contradicting the zero total trace on \(\partial D\), where the incident plane wave has modulus one.

It follows that one wave gives the uniform positive gap on any compact positive band for which \(h(k)\le1\) throughout. A single hidden rectangular box with side lengths \(b_1,\dots,b_n\) has simple spectrum at **every** level if \(b_1^{-2},\dots,b_n^{-2}\) are linearly independent over \(\mathbb Q\). Equality of two eigenvalues \(\pi^2\sum_\alpha q_\alpha^2/b_\alpha^2\) then forces their positive integer indices to coincide. Several such boxes work if their spectra are mutually disjoint. After fixing their shapes, at each additional box only countably many scale factors cause a shared eigenvalue. The gap and admissible neighborhood may depend on all the fixed sizes and on the frequency band.

For concrete geometries take \(D=(-4,4)^{n-1}\times(0,6)\), \(H=(-1,1)^{n-1}\times(0,1)\), and place a hidden simple-spectrum box compactly inside the slab \(3<x_n<5\) of \(D\). A small ball about the origin is a crossing ball. For a spherical visible room take \(D=B_2(0)\cup B_2(2e_1)\), \(H=B_2(0)\), a crossing ball about \(-2e_1\), and a small hidden box near \(3e_1\). In either example take \(O_j=\bar D\). From \(\bar D\) remove the open rooms, the crossing ball and an open tube of radius tending to zero along a fixed interior segment joining the two rooms. The remainder \(K_j\) is compact and has connected exterior because the tube connects the hidden room to the visible room and the crossing ball connects the visible room to \(X\). Its lost volume in \(F\) tends to zero. Conditions (1)–(2) allow arbitrary further variations satisfying those same bounds.

## A hidden region with unrestricted interior material

One may also reserve finitely many additional Lipschitz rooms \(M_a\Subset D\) with pairwise separated closures disjoint from the previous closed rooms. Exclude them from \(F\) and allow arbitrary \(K_j\) inside them, imposing (2) only in the original rooms and crossing balls. Replace \(h(k)\) in (3) by
\[
                  h(k)+\sum_a N_{\le k^2}(M_a),
\]
where the second term counts ordinary Dirichlet eigenvalues up to and including \(k^2\), with multiplicity. Use the additional available equations to impose orthogonality on each \(M_a\) to those eigenfunctions. The support argument puts \(v|_{M_a}\) in \(H^1_0(M_a)\). For \(t>0\) the visible patch proof applies directly. For \(t=0\) the exterior, visible and clear hidden parts all vanish. Green's identity on \(B_T\) for the normalized variational solutions gives
\[
 \int_{B_T}|\nabla v_j|^2=k_j^2\int_{B_T}|v_j|^2+
                             \int_{\partial B_T}v_j\,\partial_r v_j .
\]
The boundary integral tends to zero by smooth convergence on the free annulus there. Lower semicontinuity and strong \(L^2\) convergence give \(\|\nabla v\|_2^2\le k^2\|v\|_2^2\). In every \(M_a\) the orthogonal complement of the modes just canceled has first Rayleigh value strictly above \(k^2\). Summing on the support gives \(v=0\), again contradicting unit volume norm. This explains why the clear hidden rooms cost only their multiplicity at the limiting frequency, whereas the unrestricted rooms here cost the cumulative eigenvalue count.

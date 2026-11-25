# One-wave separation near finite effective potentials

Fix a cube \(Q\) of side \(a\) and volume \(V\), and a closed support ball \(B_0\Subset Q\). The obstacles below are bounded closed sound-soft solids with \(C^2\) boundaries and connected exteriors, contained in \(B_0\), in dimension \(n\ge2\). For an obstacle \(J\) let \(\tau_J\) be its zero-extended screened torsion, solving \((1-\Delta)\tau_J=1\) outside \(J\), with zero Dirichlet data on \(J\) and zero Neumann data on \(\partial Q\). The tests below involve this static problem for each candidate separately.

For every \(K<\infty\) and \(D>0\) there is an explicit \(\eta>0\) with the following property. On the family
\[
              T_\eta(J):=\int_Q\frac{dx}{\eta+\tau_J(x)}<D,                 \tag{1}
\]
every single real traveling plane wave with \(0<k\le K\) distinguishes every pair of different obstacles by its full complex far field. Choosing \(D>V+M\) includes an explicit uniform \(L^2\)-torsion neighborhood of **all** finite nonnegative capacitary measures of mass at most \(M\). The two candidate obstacles may approximate different measures with different supports. Their material, relative positions, component counts and joint trapped pockets are unrestricted within (1).

## Volume of the filled union

For two obstacles \(A,B\), let \(G\) be the unbounded component of \(\mathbb R^n\setminus(A\cup B)\) and \(H=\mathbb R^n\setminus G\). Then \(H\subset B_0\) and \(\partial H\subset A\cup B\). Set \(q=\min(\tau_A,\tau_B)\), \(m(s)=|\{q<s\}|\), with sublevel sets taken in \(Q\). Each torsion lies in \([0,1]\) by truncation in its variational equation. Testing that equation by \(\min(\tau_J,s)\) gives
\[
             \int_{0<\tau_J<s}|\nabla\tau_J|^2
               =\int_Q(1-\tau_J)\min(\tau_J,s)\le sV .                    \tag{2}
\]
The function \(v={\bf1}_H\min(q,s)/s\) belongs to \(H^1_0(Q)\) with gradient equal to \({\bf1}_{H\cap\{0<q<s\}}\nabla q/s\). Indeed the torsions are continuous at each obstacle wall and zero there for their own obstacle. Approximate the clipped minimum by its positive-part truncations above a level tending to zero. Each truncation vanishes on a neighborhood of the compact frontier of \(H\), where extension across the frontier costs zero energy. The gradients converge in \(L^2\). Using (2) for both obstacles and the one-dimensional fundamental theorem along lines through the cube yields
\[
      |H|\le m(s)+\|v\|_1
          \le m(s)+a\|\nabla v\|_1
          \le m(s)+a\sqrt{2V\,m(s)/s}.                                     \tag{3}
\]
This bounds the volume of all enclosed fluid as well as the material.

For \(L\ge1\) take \(s_i=2^{-i}\), \(1\le i\le L\), and \(\eta=2^{-L}\). A geometric sum gives
\[
       \sum_{i=1}^L\frac{{\bf1}_{\{t<s_i\}}}{s_i}
             \le\frac{2}{\max(t,\eta)}\le\frac4{t+\eta}
             \quad(0\le t\le1).
\]
If (1) holds for both candidates, summing the two individual bounds shows that some \(s_i\) has \(m(s_i)/s_i< x=8D/L\). Hence
\[
                             |H|<x+a\sqrt{2Vx}.                             \tag{4}
\]
Choose \(L\) so the right side is less than \(\omega_n(j_{n/2-1,1}/K)^n\), the volume of the ball with ground Dirichlet eigenvalue \(K^2\). For unequal obstacles with equal measured columns, at least one physical total restricts to a nonzero Dirichlet eigenfunction at \(k^2\) on a bounded open discrepancy contained in \(H\). Rellich's lemma gives equality on \(G\), and the zero traces on the two walls yield the discrepancy Dirichlet condition even if its boundary is rough. The Faber–Krahn inequality contradicts (4). [Stefanov and Uhlmann, Proposition 1](https://www.math.purdue.edu/~stefanop/publications/obst.pdf)

## Uniform coverage of different finite measures

Let \(\mu\) be any finite nonnegative Borel measure on \(Q\) charging no set of zero \(H^1\) capacity. The effective variational equation adds \(\int\widetilde u\widetilde v\,d\mu\) to the screened Neumann form, on \(H^1(Q)\cap L^2(\mu)\), with quasi-continuous representatives in the measure integral. Write \(\tau_\mu\) for the solution with unit volume load. It takes values in \([0,1]\) quasi-everywhere. For \(\epsilon>0\) the bounded function \(1/(\tau_\mu+\epsilon)\) is an admissible test, giving
\[
  \int_Q |\nabla\log(\tau_\mu+\epsilon)|^2+
  \int_Q \frac{dx}{\tau_\mu+\epsilon}
     =\int_Q\frac{\tau_\mu}{\tau_\mu+\epsilon}\,(dx+d\mu)
     \le V+\mu(Q).                                                         \tag{5}
\]
The integral against \(\mu\) here and below uses the quasi-continuous torsion. In particular \(\tau_\mu>0\) almost everywhere and \(T_\eta(\tau_\mu)\le V+\mu(Q)\), where the notation \(T_\eta\) also applies directly to a nonnegative function. It satisfies
\[
                |T_\eta(u)-T_\eta(v)|\le\sqrt V\,\eta^{-2}\|u-v\|_2.
\]
For \(D>V+M\), every candidate whose torsion is at \(L^2\)-distance less than \((D-V-M)\eta^2/\sqrt V\) from the family of mass-\(\le M\) effective torsions satisfies (1). This applies to critical perforations, including pairs converging to the same potential and pairs converging to unrelated potentials. It requires only convergence of the one static load. In particular if the two torsions tend in \(L^2\) to any two finite-measure torsions, their joint filled volumes tend to zero by (3)–(5), first selecting \(L\) for any desired volume and then taking the sequence limit. Capacitary measures and torsion-based convergence are standard in relaxed domain optimization. [Bucur, Buttazzo and Stefanelli](https://arxiv.org/abs/1109.5243)

## Different hard cores with locally finite coatings

Let sequences \(A_j,B_j\) have variational Dirichlet limits given by nonnegative capacitary measures \(\mu_A,\mu_B\), possibly infinite, and strongly \(L^2\)-convergent screened torsions on \(Q\). Suppose \(\mu_A\) is locally finite outside a compact set \(S_A\subset B_0\), and similarly \(\mu_B\) outside \(S_B\). Write \(H_0\) for the complement of the unbounded component of \(\mathbb R^n\setminus(S_A\cup S_B)\), and \(H_j\) for the filled union of the two actual obstacles. Then
\[
                                  |H_j\setminus H_0|\longrightarrow0.       \tag{6}
\]
Only the convergence of the torsions to the indicated effective torsions is used in (6).

For a smooth compactly supported cutoff \(\zeta\) away from one core, test its limiting equation by \(\zeta^2/(\tau+\epsilon)\). Absorb the gradient cross term by Cauchy–Schwarz to get
\[
   \tfrac12\int\zeta^2|\nabla\log(\tau+\epsilon)|^2
        +\int\frac{\zeta^2}{\tau+\epsilon}\,dx
     \le \int\zeta^2(dx+d\mu)+2\int|\nabla\zeta|^2 .
\]
Thus on compact subsets outside the cores both torsions are positive almost everywhere and their logarithms have locally square-integrable gradients. Indeed \(|\log t|^2\lesssim1+1/t\) for \(0<t\le2\). The same properties hold for their minimum \(q\).

Each \(q_j=\min(\tau_{A_j},\tau_{B_j})\) and \(h_j={\bf1}_{H_j}q_j\) is bounded in \(H^1(Q)\), the latter by the frontier truncation above. On a subsequence their strong \(L^2\) limits are \(q,h\), and \(h(q-h)=0\) almost everywhere. On \(O=Q\setminus H_0\), the function \(h/q\) has the values zero and one. To prove it is constant, put \(F_\epsilon(t)=0\) up to \(t=\epsilon^2\), let it rise linearly in \(\log t\) to one at \(t=\epsilon\), and set it equal to one thereafter. On each compact subdomain of \(O\), \(hF_\epsilon(q)/q\) belongs to \(H^1\) and has gradient bounded by \(|\nabla\log q|/|\log\epsilon|\). This follows from the Sobolev chain rule and locality on the sets \(h=0\) and \(h=q\), defining the product to be zero when \(q\le\epsilon^2\). It converges to \(h/q\) in local \(L^2\). The cube minus the filled cores is connected, since all cores lie in the interior support ball and exterior paths extend to its free surrounding shell. Thus \(h/q\) is constant on \(O\) and is zero by the free shell. On \(O\) the almost-everywhere convergence of a subsequence and \(q>0\) give \({\bf1}_{H_j}\to0\) almost everywhere. Subsequence compactness and dominated convergence prove (6).

For a directional spectral consequence, define
\[
  \mathcal W_A=\{v\in H^1_0(Q)\cap L^2(\mu_A):v=0\text{ a.e. off }H_0\},
  \qquad
  e_A(v)=\int|\nabla v|^2+\int|\tilde v|^2\,d\mu_A .
\]
Let \(\lambda_3(e_A,\mathcal W_A)\) be its third min–max value, equal to infinity when the dimension is less than three. If the two data agree and \(B_j\) protrudes outside \(A_j\) along a subsequence on which \(k_j\to k\), then
\[
                            \lambda_3(e_A,\mathcal W_A)\le k^2 .             \tag{7}
\]
Indeed a bounded connected \(A_j\)-fluid discrepancy supplies the two independent real quadratures of the physical total as eigenfunctions at \(k_j^2\). Dependence would extend a constant phase to the unbounded connected fluid and contradict the traveling incident wave at infinity. The connected discrepancy also has a simple ground state strictly below this doublet. An orthonormal triple with energies at most \(k_j^2\) is thus supported in \(H_j\) and admissible for the \(A_j\)-form. Extract strong \(L^2\) limits. By (6) they vanish almost everywhere off \(H_0\). The variational lower bound for each linear combination gives three orthonormal trial states for (7). If the opposite protrusion also occurs, the separate \(B\)-form must pass its own test. [Discrepancy quadratures and the ground state](../Schiffer_Ansh/scratchpad/phase.md)

For example, let the two limiting measures both impose a hard Dirichlet condition on the same compact \(S\) with connected complement, with arbitrary locally finite, possibly different additional measures in its exterior. Then \(H_0=S\); the two spaces in (7) consist only of zero. Every two such approximating sequences eventually distinguish all bounded-frequency traveling waves whenever their obstacles differ. If only \(\mu_A\) is hard on \(S\), and \(\mu_B\) is merely locally finite outside \(S\), any matching sequence must eventually have \(B_j\subset A_j\). Positive effective exterior loads can persist in this statement. More generally (7) retains the finite energy of either coating on the part of the other core or a limiting enclosed pocket available to its three states. The limiting core geometry enters through the filled union, which is essential when the union separates space.

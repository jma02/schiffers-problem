# Logarithmically many transition lengths into the grazing shadow

Let \(D\) be a fixed smooth positively curved planar Jordan obstacle, analytic near each grazing point for a fixed incident direction. Use the signed Fock coordinate \(\tau=k^{1/3}Z(s)\), negative on the shadow side, from the [transition theorem](fock-transition-inward-clearance.md). Fix \(A,B>0\). Uniformly for
\[
     -A\log k\le\tau\le 0,\qquad 0<\rho\le B\log k/k,
\]
the inward continuation of the native traveling-wave total satisfies
\[
 |U_k(p-\rho\nu)|\ \ge\ c\,k^{2/3}\rho\,e^{-\gamma|\tau|},
 \qquad \gamma=(\sqrt3/2)a_1,\quad \operatorname{Ai}(-a_1)=0 ,
\]
where \(-a_1\) is the rightmost Airy zero. For every \(s>0\) the [global shadow residue bound](fock-shadow-no-zeros.md) proves \(|\Psi(-s)|>(4\pi/\sqrt3)\,0.029\,|\operatorname{Ai}'(-a_1)|^{-1} e^{-\gamma s}\), and [zero Fock parameter](fock-zero-parameter-residues.md) is nonzero. Thus on every fixed compact negative interval the [transition proof](fock-transition-inward-clearance.md) directly supplies the stated physical lower bound, leaving only \(\tau\le-T_0\) below. No strictly buried matching rival reaches a protected normal at the stated depths.

On \(\tau\le-T_0\), the first Airy residue asymptotic (5.5) and its differentiated versions give
\[
 c e^{-\gamma|\tau|}\le|\Psi(\tau)|\le C e^{-\gamma|\tau|},
 \qquad |\Psi^{(j)}(\tau)|\le C_j(1+|\tau|)^{2j}|\Psi(\tau)|.
\]
The exponent of absolute decay comes from \(\exp(-i\tau\alpha_1)\), where \(\alpha_1=a_1e^{i\pi/3}\); the cubic phase has modulus one on the real axis. Thus the relative upper costs are only powers of \(\log k\), and the leading amplitude is at least \(c k^{-A\gamma}\) on the stated band. The coefficient \(b_{00}\) is bounded away from zero uniformly near either grazing point. [Domínguez, Graham and Smyshlyaev, (5.5) and (5.7)–(5.8)](https://api.newton.ac.uk/website/v0/events/preprints/NI07004#page=16)

Fix an admissible foot \(s_0\), and write \(m_0=e^{-\gamma|\tau(s_0)|}\). Let \(S=k^{1/3}(s-s_0)\), \(T=k^{2/3}t\), \(V=e^{-ik\chi}U_k(X(s,t))\) as in the [analytic wall transfer](fock-transition-inward-clearance.md). On \(|S|\le1\) the real Fock parameter varies by \(O(1)\), so that the reference exponential is comparable to \(m_0\). Increase \(T_0\) by a fixed constant if needed. The expansion of \(\partial_TV\) on the wall has terms \(k^{-j-2\ell/3}b_{\ell j}\Psi^{(\ell)}(\tau)\). Its leading term \(\pm b_{00}\Psi\) gives \(|\partial_T V(0,0)|\ge c m_0\). Indeed every retained higher term is \(o(m_0)\), and arbitrary-order (5.8) makes the remainder \(o(m_0)\) even at \(\tau=-A\log k\). For each fixed derivative order \(a\), differentiate the same expansion after choosing a sufficiently high truncation. The scaled tangential wall jet has absolute value at most \(C_{a,A}m_0(1+\log k)^{C_a}\). The corresponding constants are uniform over the feet.

The scaled equation is again
\[
  V_{TT}=-k^{-2/3}V_{SS}-2i\chi_sV_S-2i k^{1/3}\chi_tV_T .
\]
On a fixed complex \((S,T)\)-polydisk its last coefficient and all its fixed-order derivatives are \(O_A(1+\log k)\), since \(\chi_t(s_0,0)=O_A(k^{-1/3}\log k)\). Induction on the number of normal derivatives shows that every coefficient of the native Taylor polynomial of fixed degree \(m\) is bounded by \(C_{m,A}m_0(1+\log k)^{C_m}\); the pure tangential trace terms vanish. On a physical straight normal with depth at most \(B\log k/k\), one has \(|S|+|T|=O_B(k^{-1/3}\log k)\). Therefore \(P_m(S,T)/T = \partial_T V(0,0)+o(m_0)\), with the little-oh uniform.

For precision about continuation, the gauged-back PDE residual of this polynomial on a complex box of size \(C B\log k/k\) is bounded by
\[
 C_{m,A,B} k^{4/3+C_B}(1+\log k)^{C_m}
               (C_B k^{-1/3}\log k)^{m-1}.
\]
The conormal error on the corresponding real interval is bounded by \(C_{m,A,B}k^{2/3}(1+\log k)^{C_m}(C_Bk^{-2/3}\log k)^m\). These are upper estimates even upon discarding the additional small factor \(m_0\). The holomorphic caps for the approximate and true conormal have polynomial exponents independent of \(m\): any fixed power of \(\log k\) costs at most \(k\) eventually, while the harmonic lift for the physical field and the plane exponential are the same as in the transition proof. For any fixed desired \(M>A\gamma+3\), the two-constants and d'Alembert estimates there consequently give error \(O(t k^{-M})\) after a sufficiently large degree is chosen. Dividing by \(T\) makes it \(o(m_0)\) even at the shadow endpoint. This proves the asserted pointwise lower bound.

Since \(Z\) has a simple zero, arbitrary fixed \(A\) in this result reaches a normal foot at arclength any fixed multiple of \(k^{-1/3}\log k\) into the geometric shadow. The argument uses the polynomial lower bound on the native pressure at this moving foot. At a fixed strictly shadowed point the leading asymptotic need not supply that bound.

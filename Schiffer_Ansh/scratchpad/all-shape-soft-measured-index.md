# A two-by-two measured index test for unrestricted soft obstacles

Fix \(n\ge2\), positive \(k\), one incident plane wave, and its exact complex scattering pattern. Suppose a bounded connected Lipschitz domain \(W\) contains every candidate strictly in its interior, and the data determine the common total field \(U\) on a collar of \(\partial W\). For example one can use a ball beyond which the convergent outgoing expansion has \(|U-I|<1\). Assume \(k^2\) is outside the free Dirichlet spectrum of \(W\). There is no hypothesis on shape, size, or number of components of either obstacle beyond the usual bounded \(C^2\) solids with connected exteriors.

Let \(f_1,f_2\) and \(g_1,g_2\) be the real and imaginary parts of the outer traces \(U,\partial_\nu U\). Let \(\Lambda_W\) be the real free interior Dirichlet-to-Neumann operator at \(k\). Form the symmetric matrix
\[
 C_{ij}=\langle f_i,\Lambda_W f_j-g_j\rangle_{\partial W}.
\]
Write \(N_W\) for the number of free Dirichlet eigenvalues of \(W\) below \(k^2\), counted with multiplicity. Let \(r\) be the number of nonnegative eigenvalues of \(C\), also with multiplicity. The following sufficient condition identifies the true obstacle against every sound-soft rival:
\[
                         N_W<3+r .
\]
The left side, the free operator and the four boundary traces are sufficient to check it. The criterion applies to any data amplitude.

## Experiment 1. Compressing the exterior into a boundary form

Suppose two distinct candidates \(D_1,D_2\) have the same data. Let \(G\) be their unbounded joint exterior, and put \(V_1=\Re U,V_2=\Im U\) on \(G\cap W\), zero elsewhere in \(W\). These are Sobolev functions. To check the weak boundary formula in the possible absence of a Lipschitz joint frontier, set \(\delta(x)=\operatorname{dist}(x,\overline D_1\cup\overline D_2)\). On \(G\), either physical solution is \(U\). Both have locally bounded gradients up to their own compact \(C^2\) walls and zero Dirichlet trace. Thus \(|V_i|\le C\delta\) at points of \(G\) near the union, using the nearer candidate. A Lipschitz cutoff equal to zero for \(\delta<\epsilon\) and one for \(\delta>2\epsilon\) introduces an \(H^1\) error tending to zero: the collar exterior to both solids is covered by their two outer tubular collars of volume \(O(\epsilon)\). The cutoff phases extended by zero across \(\partial G\) therefore converge in \(H^1(W)\). Using these as tests in Green's formula on \(G\) and letting the cutoff tend to one gives, for the real symmetric form \(q(u,v)=\int_W(\nabla u\cdot\nabla v-k^2uv)\),
\[
                        q(V_i,V_j)=\langle f_i,g_j\rangle.
\]
Here the test may be approximated by smooth functions supported away from the union, with the physical field used across the undisturbed outer collar. This proves symmetry of the measured cross-pairing as well.

Let \(h_i\) solve the free interior equation with trace \(f_i\), and set \(t_i=V_i-h_i\in H^1_0(W)\). Weak Green testing gives \(q(t_i,t_j)=-C_{ij}\).

**What worked.** Measuring two phases from one complex incident wave supplies two real variational directions through four outer traces. The filled exterior test avoids imposing regularity on newly formed cusps.

## Experiment 2. Counting with an equal-data discrepancy

For an unequal pair, one physical exterior \(E_i\) contains a nonempty bounded discrepancy component in the complement of \(\bar G\). Indeed if both exteriors had no such open set, regular openness would give \(E_1=E_2=G\). Choose a component \(A\) of the nonzero set of that physical field in \(E_i\) meeting this discrepancy. It stays entirely outside \(G\), since \(\partial G\cap E_i\) consists of zeros. On \(\partial A\) both phases vanish continuously, including at the wall of \(D_i\). Positive/negative level truncations of either phase give membership in \(H^1_0(A)\). The two phases are real linearly independent, since a relation continues in \(E_i\) to infinity and contradicts the oscillating real phase of a plane wave. Thus the connected bounded \(A\) has two independent eigenfunctions at \(k^2\) and a simple ground state strictly below. The three functions, extended by zero, span a three-dimensional space \(S\subset H^1_0(W)\) with \(q\le0\). For \(s\in S\), \(q(s,V_j)=0\) by disjoint support in measure, and \(q(s,h_j)=0\) by the free equation. Hence \(q(s,t_j)=0\).

For real \(c=(c_1,c_2)\), write \(t_c=\sum c_jt_j\). If \(t_c\in S\), it vanishes on \(D_i\), which is disjoint from \(A\). There \(V_c\) also vanishes. The free solution \(h_c\) is consequently zero in the nonempty open \(D_i\) and thus in connected \(W\). On \(G\cap W\) it follows that \(V_c=0\), forcing \(c=0\) by exterior continuation and phase independence. We may therefore add \(r\) independent directions from the nonnegative eigenspace of \(C\) to \(S\). The resulting \(3+r\) dimensional subspace has \(q\le0\). Min–max gives \(N_W\ge3+r\), since \(k^2\) is not a free Dirichlet eigenvalue.

**What worked.** The open interior of one candidate proves injectivity even on the measured matrix's zero eigenspace. A strict inequality in the opposite direction certifies uniqueness deterministically.

**Limit.** This proof adds at most two to the usual threshold \(N_W<3\). It can fail in a large enclosure. Exact zero eigenvalues require exact data to recognize. A physical candidate can also be localized to a smaller enclosure for a separate application of the test.

## Experiment 3. What the first planar double pole would detect

Take \(W=B_T\subset\mathbb R^2\) at \(kT\) just above \(j_{1,1}\), the first positive zero of \(J_1\). Then \(N_W=3\), so \(C\) need only have one nonnegative eigenvalue. On the first angular Fourier subspace \(\Lambda_W=kJ_1'(kT)/J_1(kT)\sim (T-j_{1,1}/k)^{-1}\); all other angular multipliers stay bounded as maps between the appropriate trace spaces. If the physical field is smooth on an annulus about \(T_0=j_{1,1}/k\) and either phase's trace has nonzero first harmonic at \(T_0\), its diagonal entry in \(C\) tends to \(+\infty\) as \(T\downarrow T_0\). A fixed admissible nearby measuring radius then passes the test. For a nonempty centered sound-soft disk of radius \(a<T_0\) with \(J_1(ka)\ne0\), the total first harmonic at \(T_0\) is proportional to \(-J_1(ka)H_1^{(1)}(j_{1,1})/H_1^{(1)}(ka)\ne0\).

**What worked.** The sign at the double pole is positive from above. **Limit.** When all candidates are already known to lie strictly inside \(B_{T_0}\), a slightly smaller pairwise enclosing ball also proves uniqueness by ordinary spectral counting. The pole observation tests the formula and does not by itself exhibit an ambiguity resolved solely by the new term.

# A minimum volume of high scattered amplitude in every hidden chamber

Fix a unit-amplitude incident plane wave \(p(x)=e^{ikd\cdot x}\) in dimension \(n\ge2\). For a matching sound-soft candidate let \(U=p+w\) be its physical total field, and let \(C\) be a bounded nonzero chamber of \(U\) in its connected exterior. Write \(A=|C|\), \(\omega_n=|B_1|\), \(v_0=\omega_n j_{n/2-1,1}^{\,n}\) and \(H_n=(e/(2\pi n))^{n/2}\). Then for every \(0<\eta<1\),
\[
       |\{x\in C:|w(x)|>\eta\}|\ \ge\ c_{n,\eta} k^{-n},
\quad
c_{n,\eta}=\min\left\{v_0,\ \frac{1}{2H_n},\
\frac{n^2\omega_n^{2/n}(2v_0)^{1-2/n}}{2^{3-2/n}}
\left(\frac{1-\eta}{1+\eta}\right)^2\right\}>0 .
\]
The statistic counts volume even if the scattered amplitude on part of the chamber is very large. At the endpoint \(\eta=1\) every such chamber contains a whole connected open component of \(\{|w|>1\}\) and a whole bounded component of \(\{|w|<1\}\). Both extrema occur in its interior. The proof below gives a volume constant for \(\eta<1\).

## Estimate on an arbitrary chamber

The real and imaginary parts of \(U\) restrict to linearly independent Dirichlet eigenfunctions in \(H^1_0(C)\) at \(k^2\). Truncation gives the zero trace even for an irregular frontier, and a relation would extend to the traveling wave at infinity. The chamber ground state is simple, so a real phase changes sign. Applying Faber–Krahn to its two sign sets gives \(A\ge 2v_0 k^{-n}\). The two-sign bound suffices here. [Chamber eigenfunctions](../Schiffer_Ansh/scratchpad/soft-fiber-binary-bound.md) · [Third-eigenvalue volume improvement](third-dirichlet-eigenvalue-finite-list.md)

The Dirichlet heat semigroup on any open set is dominated by the free heat semigroup. Applying it to this eigenfunction gives \(\|U\|_\infty\le e^{sk^2}(8\pi s)^{-n/4}\|U\|_2\) for \(s>0\), since the last factor before \(\|U\|_2\) is the \(L^2\) norm of the free heat kernel. Take \(s=n/(4k^2)\) to get \(\|U\|_\infty^2\le H_n k^n\|U\|_2^2\). The norms in this proof are on \(C\). [Heat-semigroup domination for Dirichlet Laplacians](https://arxiv.org/abs/1410.1816)

Let \(h=|\{|w|>\eta\}\cap C|\). On the rest of \(C\), the triangle inequality gives \(1-\eta\le |U|\le 1+\eta\). If \(h\ge A/2\) or \(H_nk^nh\ge1/2\), the first or second term in the minimum gives the conclusion. Otherwise
\[
\|U\|_2^2\le (1+\eta)^2 A+h\|U\|_\infty^2
        \le (1+\eta)^2 A+\tfrac12\|U\|_2^2.
\]
Put \(t=1-\eta\). Extend \(f=\min(|U|/t,1)\) by zero outside \(C\). It belongs to \(W^{1,1}(\mathbb R^n)\), by zero-trace truncation, bounded support and Cauchy–Schwarz. It equals one on a set of measure at least \(A-h\), and its nonzero gradient is confined, up to null sets, to \(C\cap\{|U|<t\}\subset\{|w|>\eta\}\). The Euclidean \(L^1\) Sobolev inequality and \(\|\nabla U\|_2=k\|U\|_2\) therefore give
\[
 n\omega_n^{1/n}t(A-h)^{1-1/n}
   \le t\int_{\mathbb R^n}|\nabla f|
   \le h^{1/2} k\|U\|_2 .
\]
Insert \(h<A/2\) and the preceding bound on \(\|U\|_2^2\). The resulting lower bound on \(h\) is
\[
 \frac{n^2\omega_n^{2/n}}{2^{3-2/n}k^2}
 \left(\frac{1-\eta}{1+\eta}\right)^2 A^{1-2/n}.
\]
Since \(1-2/n\ge0\), the lower bound on \(A\) proves the formula in the statement.

## The unit threshold and the finite list

Suppose \(|w|\le1\) throughout \(C\). Then \(U/p\) takes its nonzero values in the disk of radius one centered at \(1\), where its argument can be chosen in \((-\pi/2,\pi/2)\). Thus \(U\) has a bounded real phase \(\theta=kd\cdot x+\arg(U/p)\) throughout the bounded \(C\). The imaginary part of the weak eigenfunction identity tested with \(\theta U\) gives \(\int_C |U|^2|\nabla\theta|^2=0\). This test has zero Sobolev trace. Indeed \(|U||\nabla\theta|\le|\nabla U|\), and multiplying \(\theta U\) by cutoffs that vanish for \(|U|<\epsilon\) and equal one for \(|U|>2\epsilon\) approximates it in \(H^1\). The error gradients are bounded by a constant times \(|\nabla U|\) on the shrinking sets, and the approximants have compact support in \(C\). Constant phase contradicts independence of the two quadratures. Hence \(|w|>1\) at some point of \(C\). On its whole frontier the trace has \(|w|=1\), so the exterior component of \(\{|w|>1\}\) meeting that point stays in \(C\), with its maximum attained in the interior.

For the sublevel statement, the same phase argument yields a loop in \(C\) on which \(V=U/p\) has nonzero winding about zero. Indeed if every loop has zero winding, a phase lift exists. Test first with bounded truncations of that lift times \(U\). The imaginary part gives zero phase-gradient energy wherever the lift lies strictly between the truncation values. Let these tend to infinity to get constant phase. Now extend \(V|_C\) by zero on the complement. The resulting continuous map on \(\mathbb R^n\) must attain every sufficiently small nonzero complex number \(z\): its winding along the loop about \(z\) is still nonzero, while the loop contracts in \(\mathbb R^n\). A small positive real \(z\) therefore gives \(|w|=|z-1|<1\) inside \(C\). The boundary argument confines an entire sublevel component there and gives its interior minimum. [Phase and level contours](winding-on-small-level-contours-and-the-finite-list.md)

For any specified candidate \(D\), let \(P_\eta(D)\) be the **total exterior volume** where its scattered amplitude exceeds \(\eta\). It is finite by outgoing decay. Then \(b(D)\le \lfloor k^nP_\eta(D)/c_{n,\eta}\rfloor\). Each of two counts also bounds \(b(D)\) from above: the number of exterior components of \(\{|w|>1\}\), and the number of bounded exterior components of \(\{|w|<1\}\). If a proposed pair is incomparable by inclusion, both candidates must have a bounded chamber, so both must pass these tests. For a nested pair they apply to the smaller member's hidden fluid. For a full list of length \(L\), at least one inclusion-minimal member must pay the volume cost \(\lceil\log_2 L\rceil\) times. The tests use the field of a specified candidate in its own exterior. The measured far field alone supplies the common continuation near infinity, while different continuations may occur in trapped fluid. [Path carried by one matching obstacle](one-candidate-carries-a-finite-list-path.md) · [Using separate bounds for individual candidates](finite-list-leaf-lengths.md)

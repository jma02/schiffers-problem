# Stream-height density with common nodal walls and degenerate phase defects

This extends Experiment 2 of *Marked components stream heights*. That argument assumed finite simple fluid zeros, nowhere-zero hard traces and nowhere-zero soft conormals. Those assumptions excluded an additional sound-soft zero wall in the true fluid at the outset. The formula below also applies in its presence.

Fix a planar physical field \(U\) of one traveling plane, from any finite array \(K\) of smooth soft or hard components. Set \(J=\operatorname{Im}(\bar U\nabla U)\), use \(\nabla\Psi=(J_y,-J_x)\), and extend \(\Psi\) by its constant value \(c_i\) throughout each true component \(K_i\). The separate impermeability \(J\cdot\nu=0\) gives a single-valued stream. Let \(P=U/\bar U\) continued after canceling common real-analytic factors in the true exterior. It is circle-valued away from a locally finite set \(Z\) of residual zeros. At \(z\in Z\), set \(m_z=\deg_z(P)/2\in\mathbb Z\) and \(c_z=\Psi(z)\). The charge can be nonzero even at a point belonging to a smooth native joint zero curve. See the exact curved-wall calculation in *Projective phase divisor and curved wall*.

Assume only finitely many residual zeros have nonzero charge, or impose this on a neighborhood of the bounded room under study and the corresponding true collars. Neutral residual zeros are allowed to accumulate at a merely smooth physical wall. For each true component define \(m_i\) as half the projective degree on a positive (counterclockwise) sufficiently close enclosing collar loop in true fluid avoiding \(Z\). The loop may meet a common nodal arc, since \(P\) continues through it wherever the reduced pair is nonzero. Small collar loops give the same value by homology and the absence of nonzero residual charges sufficiently near the wall. Proving independence for a *pair* of loops uses only the finitely many residual zeros in a compact chain between them. The \(m_i\) belong to \(\tfrac12\mathbb Z\); if a zero-free collar loop exists then \(m_i\) is its ordinary \(U\)-winding and hence integral. No conormal or hard-trace regularity beyond the physical \(C^2\) assumption is added.

## Formula on a bounded room

Let \(W\) be a bounded connected open room with \(\Psi=\beta\) on its full boundary and each true component inside, outside, or touching that boundary only at its own height \(\beta\). A disk bounded by a smooth compatible hard or soft wall in the true exterior is an example, taking all true components inside as filled material. The bounded complementary rooms of the measured current saturation in *Marked components stream heights* also have these properties. We write \(W_f=W\cap E_K\), and the following charges always refer to components or residual points **inside** \(W\). A source at height \(\beta\) does not contribute to the two sums.

Define the phase energy on the fluid by \(d\mu=|J|^2\,dx/(2\pi|U|^2)\), zero at \(U=0\). It is locally integrable up to \(C^2\) physical walls since the density is bounded by \(|\nabla U|^2/(2\pi)\). Its pushforward from \(W_f\) by \(\Psi\) has density

\[
 N(t)=
 \begin{cases}
  \displaystyle\sum_{c_a<t}m_a,&t<\beta,\\[4pt]
  \displaystyle-\sum_{c_a>t}m_a,&t>\beta.
 \end{cases}                                                   \tag{1}
\]

The equality is almost everywhere; all true wall heights, \(\beta\), and fluid critical values can be omitted. The a.e. values of \(N\) are nonnegative integers. On a regular level strictly attained in the fluid they are positive, greater than or equal to the number of connected level circles.

For \(t\ne\beta,c_i\) a regular value in \(W_f\), its level is compactly contained in \(W_f\). This uses continuity on the full compact closure and the stream's constancy on each excluded wall or room boundary. The level is thus a finite disjoint union of smooth circles with \(J\ne0\) and \(U\ne0\) on them. Coarea gives the density there as the sum over these circles of

\[
              \frac{1}{2\pi}\int_{\Psi=t}\frac{|\nabla\Psi|}{|U|^2}\,ds .
\]

For the sublevel boundary orientation, \(J\cdot\tau=\partial_\nu\Psi=|\nabla\Psi|\), so each summand is the strictly positive *ordinary* winding of \(U\) on that oriented circle, equivalently half its projective degree. Reversing orientation changes the sign for superlevel boundaries. Coarea also excludes an extra singular pushforward measure, since the integrand vanishes wherever \(\nabla\Psi=J=0\) after the stated null-set convention.

When \(t<\beta\), the filled sublevel set \(\{x\in W:\Psi<t\}\) is compactly contained in \(W\) after closure. A true component with \(c_i<t\) has an entire adjustable collar in this sublevel. Excise it, leaving a compact surface in the true fluid. Excise also small disjoint disks around the residual zeros in that compact surface, neutral ones included. The sum of oriented boundary degrees of the remaining map \(P\) is zero. Accordingly the positive ordinary winding count of the original level equals precisely the sum of the signed material and residual half-projective degrees in the first line of (1). The free boundaries of the level are smooth by regularity, so no boundary regularity of the original room is needed. Use the superlevel set when \(t>\beta\), yielding the second line.

**Outcome.** Formula (1) remains valid when common zero walls divide a room, when their conormal has common zeros, and when charged points occur on these walls. It involves no local estimate of the singular size of \(d\arg U\) at such a point. Only compact regular levels are used, so infinitely many neutral residual points accumulating at an actual wall are harmless.

## Consequences for one-wave comparisons

If the enclosed charges sum to zero and no boundary source is included, (1) is the cumulative sum \(N(t)=\sum_{c_a<t}m_a\) on both sides of \(\beta\), away from the listed heights. If a charged source inside \(W\) itself has height \(\beta\), include it in that total; it appears in the cumulative sum for \(t>\beta\) and cancels correctly under the zero-total assumption. A negative prefix at any regular \(t\), or a zero prefix between unequal heights in one connected fluid shell, excludes a compatible enclosing wall for that selection of charges. These exclusions now permit a proposed outer wall to be a native soft zero curve. Sources lying on the trial wall itself have height \(\beta\) but are omitted from the enclosed charges.

There is also an integer constraint. At every height \(s\ne\beta\) the sum of material half-charges and residual integer charges with height \(s\) must be an integer: it is the jump of the integer-valued step function (1), including when an adjacent interval lies outside the stream range and has density zero. Consequently a component with *odd* projective degree cannot lie alone at its height in a compatible enclosed selection unless its height is \(\beta\). Another odd material period at the same height is necessary, since residual charges are always integers. This is a necessary parity test; no claim of a physical half-integral example is made here.

Each regular level circle provides its measured positive winding contribution separately. For finite charge inventories one may test candidate enclosed subsets and possible boundary heights against the observed energy on known free patches as well as the sign and parity rules. Positive admissible cumulative sums remain only necessary conditions. The local curved-wall example proves why suppressing the residual charges of smooth joint zero walls would give an incorrect formula.

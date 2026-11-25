# Two sound-soft waves, no restriction on the obstacle class

**Stronger follow-up:** the [chamber and boundary-contact argument](finite-soft-fiber.md)
shows that the first fiber and its exceptional second directions are
both finite. The countable-witness proof here is independent and simpler.

Fix \(N\ge2,\ k>0\), and **any** first incident direction \(d_0\).
For each attainable first far-field pattern \(A\), there is an at most
countable set \(E(A)\subset S^{N-1}\) such that

\[
 d_1\notin E(A)\quad\Longrightarrow\quad
 D\longmapsto u_\infty^D(\cdot,d_1)
 \text{ is injective on }\{D:u_\infty^D(\cdot,d_0)=A\}.
\]

Thus **one more plane wave suffices** for any first data, and almost every
choice works simultaneously for *all* their realizations. The number of
waves is two, independent of size, frequency, boundary regularity constants
and number of components. The *exceptional directions* may depend on the
first pattern. This is not global injectivity for an arbitrary preassigned
pair. It is stronger than a probability-one statement for two fixed shapes,
since here the competing shapes are not fixed in advance.

## 1. Every first-pattern fiber is countable

Here is a useful way to prove countability without assuming that the
space of obstacles of all topological types is a single coordinate chart.
A witness is a pair of finite unions of closed rational balls
\((K_-,K_+)\) with \(K_-\subset K_+\). Fill in all bounded complementary
components of \(K_+\), calling the resulting compact set \(H(K_+)\).
There are countably many witnesses. Say a witness fits \(D\) if
\(K_-\subset D,\ \bar D\subset K_+\), and
\[
                 |H(K_+)\setminus K_-|<v_k,\qquad
 v_k=\omega_N\big(j_{N/2-1,1}/k\big)^N .
\]
Here \(v_k\) is the volume of the ball whose first Dirichlet eigenvalue
is \(k^2\); \(\omega_N\) is the unit-ball volume and \(j_{\nu,1}\) the
first positive zero of \(J_\nu\).

Each admissible \(D\) has a witness. Choose a sufficiently thin closed
outer collar \(K^\epsilon=\{x:\mathrm{dist}(x,\bar D)\le\epsilon\}\).
Its complement is connected for small \(\epsilon\): a compact \(C^2\)
boundary has a tubular neighborhood, and shifting the zero level to a
small positive level by a monotone change of normal coordinate, fixed
outside this neighborhood, gives an ambient homeomorphism. Its excess
volume tends to zero. Cover \(\bar D\) by finitely many rational balls
inside that collar. Every point outside the collar is connected to
infinity outside their union, so even \(H(K_+)\subset K^\epsilon\).
Cover all but arbitrarily small volume of \(D\) with finitely many
closed rational balls inside \(D\), using inner regularity. This gives
the strict volume inequality. A nonempty obstacle cannot have the zero
pattern, so the empty case, if admitted, has a singleton fiber.

Two distinct realizations of \(A\) cannot fit the same witness. Use the
unbounded common exterior \(G\), and a nonempty discrepancy component
\(\Omega\) in one obstacle's exterior, as in
[the comparison argument](angular-obstruction.md). It lies in
\(H(K_+)\setminus K_-\): outside the hull one is already in \(G\), and
the inner core is in both obstacles. The corresponding total field is
a nonzero Dirichlet eigenfunction at \(k^2\) in \(\Omega\). But
Faber-Krahn and \(|\Omega|<v_k\) imply \(\lambda_1(\Omega)>k^2\).
These statements use \(H^1_0(\Omega)\), not a smoothness assumption on
the comparison boundary. Assign to each realization its first fitting
witness in any enumeration. This is an injection into the integers.

The geometric input is the local one-wave volume argument of
[Stefanov and Uhlmann](https://doi.org/10.1090/S0002-9939-03-07363-5)
and [Gintides](https://doi.org/10.1088/0266-5611/21/4/001);
the rational witnesses make the global count explicit.

## 2. For each false pair there are *finitely many* bad directions

Fix any pair \(D\ne D'\) in this countable fiber and fix one nonempty
discrepancy component \(\Omega\) for it. For each direction where their
full patterns agree, the appropriate total field restricts to
\(\ker(-\Delta_\Omega^{\rm Dir}-k^2)\). That complex eigenspace has
finite dimension: zero extension into an enclosing ball gives compact
Dirichlet resolvent even for a rough bounded open set.

For any finite list of *distinct* incidences, the corresponding total
fields on \(\Omega\) are complex-linearly independent. A relation extends
to the entire connected exterior by unique continuation. Its incident sum
would then decay at infinity since its scattered sum does. Along a ray
where the projected incident frequencies are all distinct, the long
average of the squared modulus of the incident sum is instead the sum of
the squared coefficient moduli. Hence every coefficient is zero. This
works also for antipodal directions; no doubling of the real count is used.
So the number of bad directions for this pair is bounded by the complex
dimension of that *one* fixed eigenspace.

There are countably many pairs of realizations of \(A\). Take the union
of their finite bad sets and include \(d_0\) to ensure distinct waves.
This proves the assertion. Analyticity gives a data reduction: agreement
at a *single spot* is not by itself a bad incidence, but for any good
\(d_1\) the nonidentically-zero difference at this fixed incidence
has a measure-zero zero set in observation angle (finite in 2D). The
countable union is still null. Thus one generic complex scalar from the
second wave also separates the fiber, after the first *full* pattern.

## What this does not settle

The union over *first data* of the countable exceptional sets is not
known to be small. As a quantifier check, on \(S^1\) consider the analytic
reciprocal toy response
\[
 F_{s,\pm}(\hat x,d)=s\pm P_s(d\cdot e_1)P_s(-\hat x\cdot e_1),
 \qquad P_s(t)=(t-1)(t-s).
\]
Take \(s\in[-1,1]\) and first direction \(d_0=e_1\). Each first fiber consists
of two candidates, yet *every* common choice of \(d_1\) fails on the
fiber \(s=d_1\cdot e_1\). On \(S^1\) even the pairwise bad sets are
finite. This is a quantifier example, not a physical far-field kernel.
Also, countability supplies no effective way to enumerate the compatible
obstacles from \(A\), or a stable separation margin.

**Worked:** countable local uniqueness witnesses turn the uncountable
competitor problem *at fixed first data* into a countable union of finite
exceptions. **What failed:** neither a fixed-pair probability statement
nor the countable-fiber result permits interchanging "for each first
pattern" and "for each prescribed second direction." Nor does the
Dirichlet volume-witness proof transfer to Neumann.

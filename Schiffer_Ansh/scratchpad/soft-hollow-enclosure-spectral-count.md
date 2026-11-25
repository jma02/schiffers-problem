# A spectral test for obstacles in a shell of arbitrary diameter

Take one prescribed traveling plane wave in dimension \(n\ge2\), with positive frequency \(k\). Every candidate is an admissible sound-soft solid with connected exterior, and the entire complex far field is observed. Competitors may have arbitrarily many components. The result concerns pairwise uniqueness within a specified region of possible **solid material**. Write \(N_X^{<}(t)\) and \(N_X^{\le}(t)\) for the number of Dirichlet eigenvalues of a bounded open set \(X\) below or at most \(t\), with multiplicity.

## Experiment 1. Remove a common fluid core from a potentially very large enclosure

Let \(V\Subset W\) be bounded connected Lipschitz domains. Assume \(W\) has connected exterior. Both candidate solids lie in \(\bar W\setminus V\). Write \(S=W\setminus\bar V\) and \(t=k^2\). If \(\lambda_3(S)>t\), distinct equal-data candidates require
\[
                     N_W^{<}(t)-N_V^{\le}(t)\ \ge\ 2.             \tag{1}
\]
Consequently a gap of zero or one, or a negative value, proves uniqueness. The frequency may lie arbitrarily high in the spectrum of \(W\). Moreover, for distinct matching candidates the entire core \(V\) must be inside a bounded joint-fluid component on which the two physical continuations differ. This also rules out strict nesting under the collar assumption alone.

For the proof let \(E_i\) be the physical exteriors and \(M\) the union of **all** connected components of \(E_1\cap E_2\) where \(U_1=U_2\). It contains the unbounded component by Rellich and analytic continuation. A nonempty component \(C\) of \(E_i\setminus\bar M\) exists on at least one side for distinct solids, by taking an interior point of the other solid exterior to this one. It is bounded and in \(W\), and \(\partial C\) lies in the two closed solids. On the part of this frontier in \(E_i\), take a sequence of matched fluid points. Its limit must lie on the opposite wall, since an open joint-fluid component is wholly matched or wholly unmatched. By continuity from matched points, \(U_i=0\) there. On its own wall the trace already vanishes. Each real quadrature of \(U_i|_C\) belongs to \(H_0^1(C)\), even for rough \(C\): truncate above and below a positive level to obtain compactly supported \(H^1\) approximants on \(C\), and let the level decrease to zero. They are independent, because any locally vanishing real projection vanishes throughout \(E_i\) and contradicts the traveling incident asymptotics. Thus \(t\) has real multiplicity at least two on \(C\), with a positive ground state strictly below it.

The connected open set \(V\) misses \(\partial C\). If it misses \(C\), then \(C\subset S\) and \(\lambda_3(S)\le\lambda_3(C)\le t\), a contradiction. Hence \(V\subset C\) and belongs to an unmatched joint-fluid component \(P\). This works on every nonempty discrepancy. In particular both sides have a discrepancy containing \(P\), and each has just one. To verify interior strictness, follow a path in \(E_i\) from \(P\) to infinity until it first leaves \(P\). This gives a point of \(\partial P\) in \(E_i\) on the smooth opposite wall. In a small two-sided wall chart contained in \(E_i\), its fluid side is in \(P\). A smaller chart misses \(\bar M\) and is contained in \(C\). Consequently \(C\setminus\bar V\) contains opposite open solid. Also \(W\setminus\bar C\) contains open own solid. Strict Dirichlet domain monotonicity in each connected larger domain follows from min–max and unique continuation: equality at an ordered eigenvalue would give an eigenfunction of the larger domain in the extended trial space, vanishing on the omitted open subset. This yields
\[
       N_W^{<}(t)\ \ge N_C^{\le}(t)
       \ \ge N_C^{<}(t)+2 \ \ge N_V^{\le}(t)+2.
\]
It also justifies the strict and non-strict endpoint conventions in (1).

**What worked.** A thin admissible layer can separate a large volume from infinity. A candidate discrepancy either misses that entire connected inner core or contains all of it. The first option costs three modes in the layer. The second forces a double eigenvalue between two known spectra. **Limit.** An enclosure count of two or more can allow a discrepancy. This test uses a material-location prior for both candidates.

## Experiment 2. Uniform injectivity near closed walls with simple interior spectrum

Let \(\Omega\) be a bounded connected \(C^2\) domain with connected exterior. Let \(J\) be a compact wave-number interval in \([0,\infty)\) such that no \(k^2\), \(k\in J\), is a multiple Dirichlet eigenvalue of \(\Omega\). There is \(\epsilon>0\) such that, at every \(0<k\in J\) and every incident direction, the one-wave map is injective on **all** admissible solids lying within \(\epsilon\) of \(\partial\Omega\). There is no lower bound on how much of the wall any candidate covers, or on its component size, aperture size or reach.

Take inner and outer parallel domains \(V,W\) at distances \(\epsilon\) from \(\partial\Omega\). Small parallel offsets have the required connectivity, and their Dirichlet eigenvalues tend to those of \(\Omega\) by smooth changes of variables. The layer's volume tends to zero, so even its first eigenvalue tends to infinity by Faber–Krahn. If the count in (1) were at least two for a sequence of widths tending to zero, choose a limiting \(k\in J\). Only finitely many indices can occur, and two consecutive reference eigenvalues would have to equal \(k^2\). This contradicts the assumed multiplicities. A bounded Lipschitz reference with homothetic inner/outer exhaustion, for example a rectangular box, works by exact scaling as well.

Here is an explicit family in all dimensions. Let \(B=\prod_i(-L_i/2,L_i/2)\) and \(V=(1-\eta)B,\ W=(1+\eta)B\), \(0<\eta<1\). The reference squared frequencies are \(\pi^2\sum_i m_i^2/L_i^2\), \(m_i\ge1\). Every point of \(S\) has distance at most \(\eta\max_i L_i\) from \(\partial W\). The Dirichlet Hardy inequality in the convex box gives \(\lambda_1(S)\ge 1/(4\eta^2\max_i L_i^2)\); it suffices to take \(2k\eta\max_i L_i<1\). The count in (1) then equals the number of reference eigenvalues in the **open** interval
\[
                    ((1-\eta)^2k^2,\,(1+\eta)^2k^2).
\]
If it contains at most one, every two admissible candidates in the layer are distinguished. Take the \(L_i^{-2}\) rationally independent for simple spectrum. Every bounded frequency band then admits one positive thickness, including bands containing many individual reference resonances. A long box is allowed. For a cube, degeneracies restrict the allowed bands.

**What worked.** Motion of two explicit enclosing spectra supplies a computable uniqueness thickness. The conclusion also covers thin disconnected assemblies whose union approximates only a small part of the reference surface. **Limit.** Shape-dependent spectral gaps can make the thickness small, and an interior level of multiplicity two evades this particular count. The theorem gives no all-rival conclusion outside the layer.

## Experiment 3. An exact high-frequency resonant cube test

In three dimensions use a cube of side \(L\). At the squared frequency \(k^2L^2/\pi^2=N=3\cdot4^a\), \(a=0,1,\ldots\), the Dirichlet eigenspace is simple: a sum of three squares divisible by four forces all three integers even, and descent ends at \(1^2+1^2+1^2\). Take \(\eta=1/(8N)\). The open interval \(N(1\pm\eta)^2\) contains just the integer \(N\), and \(4k^2\eta^2 L^2<1\). Thus each individual wave distinguishes any two admissible soft assemblies in this prescribed cubical shell, however many wavelengths span the cavity. A direct count with rational endpoints confirms simplicity up to \(N=12288\). At \(N=6\) the triple of permutations of \((1,1,2)\) remains in the spectral window even as its width tends to zero. [Exact integer check](soft_hollow_box_check.py)

**What worked.** Divisibility proves simplicity along an infinite sequence of exact resonances, so this example does not rely on rounding an eigenvalue away from the measurement. **Limit.** The same check at a repeated resonance leaves the count obstruction satisfied and gives no ambiguity example.

## Experiment 4. A common exit removes the spectral-gap requirement

Under the material-layer hypothesis of Experiment 1, if a point of the common free core can be connected to infinity avoiding both solids, the two fields already agree there by exterior continuation. A nonempty discrepancy must contain the entire core, contradicting Experiment 1. Thus the layer eigenvalue condition alone gives uniqueness under this access hypothesis, at repeated interior resonances as well. One shape-family criterion is that from a fixed point of the core the directions blocked by each admissible candidate have surface measure strictly less than half the unit sphere. Any two such angular shadows leave a common straight escape ray. Smoothness or convexity of the individual candidate is unnecessary. In particular a compact convex candidate disjoint from the chosen core point casts strictly less than half the sphere, by strict separation and compactness.

**What worked.** The analytic continuation in a common exit identifies the two fields in the core, regardless of the number of cavity modes. **Limit.** Individual access paths through different openings can leave no common path. The overlap requirement is on the pair.

## Experiment 5. One-sided layers at a repeated resonance

Fix any single \(k>0\) and filled smooth reference \(\Omega\) as in Experiment 2. A sufficiently thin **inward** boundary layer is a pairwise uniqueness class, including at reference eigenvalues of arbitrary multiplicity. So is the **outward** layer. One may take their union as classes: each whole candidate can lie on either side, and the side need not be supplied. This result holds simultaneously for all incident directions and any prescribed finite list of frequencies.

For inward material take \(W=\Omega,\ V=\Omega_{-\epsilon}\). Each exact reference level at \(t=k^2\) moves strictly above \(t\) on the smaller domain while the finitely many lower levels remain below. Hence \(N_W^{<}(t)=N_V^{\le}(t)\). For the outer layer choose \(W=\Omega_{+\epsilon}, V=\Omega\). All levels equal to \(t\) move strictly below it in \(W\), with the first higher reference level still above, again yielding equal counts. The layer volume tends to zero in both cases. Two obstacles on opposite sides of the same wall have disjoint interiors, and any distinct equal-data soft candidates must overlap in their interiors. [Overlap proof](fiber-extrema.md) · [Independent shell analysis](soft-wall-tube-spectrum-independent-audit.md)

**What worked.** The strict inequalities at both ends of the counting test rule out a collision even at a highly multiple resonance when the material stays on one side. **Limit.** For a whole frequency interval crossing a multiple resonance, a sequence of moving frequencies can approach the level from inside the shifted cluster. The argument gives one thickness for each specified frequency or finite set.

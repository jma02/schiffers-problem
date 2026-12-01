# How small can the exterior spectral count be made?

Suppose one prescribed plane wave gives an attainable full complex far field. Write \(A\) for the common unbounded chamber where the total pressure is nonzero, \(H=\mathbb R^n\setminus A\), \(X=\operatorname{int}H\), and \(t=k^2\). Every candidate's material interior lies in \(X\). The one-wave list theorem supplies a candidate with at least \(h=\lceil\log_2 L\rceil\) bounded chambers if the list has length \(L\). On any bounded connected open reporting domain \(\Omega\) with \(H\Subset\Omega\), put \(R=\Omega\cap A\). With Dirichlet eigenvalues counted with multiplicity, the exterior estimate is
\[
       3h\le D_\Omega(t),\qquad
       D_\Omega(t)=N_\Omega^{<}(t)-N_R^{\le}(t).
\]
It spends three modes on each chamber and deducts every available mode of the known fluid. Can a judicious choice of the outer reporting surface make this count small for every measurement? [Exterior estimate](100-data-wall.md)

## The optimum away from resonance

For data from the bounded \(C^2\) class with connected exterior, in any dimension \(n\ge2\),
\[
  N_X^{<}(t)\ \le\ \min_{\Omega}D_\Omega(t)\ \le\ N_X^{\le}(t).
  \tag{1}
\]
In particular, if \(t\) is outside the Dirichlet spectrum of \(X\), the optimum is exactly the number of eigenvalues of the hidden region below the measuring frequency squared. No field continuation into that region is used. At a resonance the upper endpoint still gives the optimum if even one component of \(X\) has no eigenvalue at \(t\).

For the lower bound, extend the nonpositive modes of \(R\) and the strictly lower modes of \(X\) by zero to \(H^1_0(\Omega)\). The shifted Dirichlet form \(Q(v)=\int(|\nabla v|^2-t|v|^2)\) is nonpositive on this direct sum. A combination orthogonal to all the lower modes of \(\Omega\) would have zero energy, hence be an \(\Omega\) eigenfunction at \(t\). Its strictly lower coefficients in \(X\) must be zero, so the eigenfunction would vanish in the nonempty open set \(X\). Unique continuation in connected \(\Omega\) gives zero. Projection onto the lower modes of \(\Omega\) is therefore injective on the trial space, proving the first inequality.

For the upper bound first connect the compact set \(H\) inside a compact set \(E\) with \(|E\setminus H|=0\). Choose nested finite \(2^{-j}\)-nets of \(H\), starting with a finite connected tree through the first net. Join each new point to a nearest point in the previous net by a segment. The closure of the union of the trees is connected and contains \(H\). Any accumulation point from segments of unbounded generation is in \(H\), since the lengths tend uniformly to zero. Outside \(H\) the added set thus lies in countably many segments, of zero volume for \(n\ge2\).

Take the open \(1/j\)-neighborhoods \(\Omega_j\) of \(E\). The limiting energy space of their zero-extended Dirichlet functions is
\[
 V=\{v\in H^1(\mathbb R^n):v=0\text{ a.e. outside }H\}=H^1_0(X)
 \quad\text{(zero extension).}
\]
For the second equality use the exterior access of a physical nonzero chamber. At every frontier point \(A\) contains a truncated open cone ending at that point, giving positive lower density there. A Sobolev function has a precise Lebesgue value quasi-everywhere. If it vanishes almost everywhere in \(A\), that value is zero at each such frontier Lebesgue point. It is therefore zero quasi-everywhere outside \(X\), which characterizes \(H^1_0(X)\). For the first equality, every function supported almost everywhere on \(H\) can be mollified inside each \(\Omega_j\), and any weak limit of bounded-energy functions in the descending spaces is supported almost everywhere on \(E\), hence on \(H\). [Access at a chamber frontier](../../Schiffer_Ansh/scratchpad/soft-singular-frontier-cone-search.md) · [Sobolev representatives and zero boundary values, §§4.4–4.5](https://math.aalto.fi/~jkkinnun/files/sobolev_spaces.pdf)

The Dirichlet eigenvalues of \(\Omega_j\) increase to those of \(X\). Indeed, for any fixed index, subsequences of the corresponding finitely many orthonormal eigenfunctions are weakly compact in \(H^1_0\) of an enclosing ball and strongly compact in \(L^2\). Their limits remain orthonormal in \(V\), and min–max gives the reverse inequality to domain monotonicity. For large \(j\), the first eigenvalue beyond the \(N_X^{\le}(t)\) counted levels is therefore strictly above \(t\) on \(\Omega_j\). All the lower and threshold modes of \(X\) project injectively to the strictly lower modes of \(\Omega_j\), since a threshold eigenfunction supported on \(\bar X\) would vanish on a nonempty exterior open set. Also \(|\Omega_j\cap A|\to0\), so Faber–Krahn puts its first eigenvalue above \(t\). Thus the thin reporting domains achieve \(D_{\Omega_j}=N_X^{\le}(t)\) for all sufficiently large \(j\). The minimum in (1) exists because the possible counts are integers bounded below.

## What can be saved exactly at resonance?

Let \(e_\Omega\) be the dimension of the space of eigenfunctions at \(t\) on \(\Omega\) that are sums of zero-extended threshold eigenfunctions of \(X\) and \(R\). Including both threshold spaces in the preceding trial argument gives
\[
             D_\Omega(t)\ge N_X^{\le}(t)-e_\Omega.
\]
Indeed, the kernel of the strict projection on this enlarged trial space consists precisely of the described sums. Restriction of that kernel to *each* open component of \(X\) is injective by continuation on \(\Omega\). Thus \(e_\Omega\) is at most the least threshold multiplicity among those components, including a multiplicity of zero. The same holds for each component of \(R\), and \(e_\Omega=0\) if \(\Omega\) itself is nonresonant. This proves the claimed componentwise criterion. Merely meeting an eigenvalue of \(X\) need not lower the optimum.

The open and closed endpoints can differ in the underlying Dirichlet comparison. In Kennedy's bounded analytic example in dimension at least three, a second Dirichlet eigenfunction has an inner nodal domain \(X\Subset\Omega\). Set \(H=\bar X\) and \(t=\lambda_2(\Omega)\). The other nodal domain is \(R\) with ground energy \(t\). Hence \(D_\Omega=1-1=0\), while \(N_X^{\le}(t)=1\). This example concerns the variational comparison. Realization of such threshold savings by a physical prescribed-plane column is a separate question. [Kennedy, *Closed nodal surfaces for simply connected domains in higher dimensions*](https://arxiv.org/abs/1009.1502)

## A physical disk with a unique answer and a large residual count

In two dimensions take an actual soft disk of radius \(a\) with \(ka=25\). Every \(X\) for its measured column contains the open disk and hence its inscribed open square of side \(\sqrt{2}\,a\). The square contributes one strict mode for each ordered positive integer pair with
\[
           m^2+n^2<\frac{1250}{\pi^2}.
\]
The cutoff lies between 126 and 127. For \(m=1,\ldots,11\) the numbers of admissible positive \(n\) are \(11,11,10,10,10,9,8,7,6,5,2\), totaling **89**. Thus every reporting domain gives \(D_\Omega\ge89\), while the disk is uniquely determined among arbitrary admissible rivals. Increasing \(ka\) makes this obstruction arbitrarily large. The Fourier-mode disk uniqueness result is used only for the assertion about the actual list length. The counting argument itself requires just that the square is inside the actual material. [Disk identification from one plane](../../Schiffer_Ansh/scratchpad/soft-disk-angular-fibers.md)

The count includes test functions supported entirely inside the actual solid, even when the far field already identifies that solid uniquely. Changing the exterior reporting surface cannot remove their contribution. To reach one for general data by this route requires additional information about which parts of \(X\) can contain a physical zero-pressure wall. The pressure and capacity tests use such information; the existence of an effective test for every possible last pair remains open. [Pressure on accessible test surfaces](103-pressure-capacity.md) · [Material forced by the exterior germ](102-compulsory-core.md)

# Gaussian receivers that preserve all column distances on a compact analytic family

Let \(X\) be a compact parameter set in a \(q\)-dimensional real-analytic manifold, and let \(F(x)\in L^2(S^{n-1};\mathbb C)\) depend real analytically on a neighborhood of \(X\). In the scattering application \(F\) is the difference of two full far-field columns at one prescribed incoming plane wave. The two shapes, its direction, and its wave number \(k(x)>0\) may vary analytically with the parameter. Closed finite frequency bands and chart boundaries are allowed when the family extends to a neighborhood. Fix the positive angular weight \(w\) of one Gaussian, including its width and axis. Write
\[
 T_p(x)=\int_{S^{n-1}}w(\omega)e^{ik(x)p\cdot\omega}F(x,\omega)\,dS_\omega .
\]
The same conclusions hold for a fixed finite receiving grid with distinct directions, strictly positive Gaussian weights and its own vector norm.

Take \(P\) individual pure-Gaussian outputs \(T_{p_i}\) and \(M\) outputs each of the form \(T_{a_j}+\lambda_j T_{b_j}\), with complex coefficients. If
\[
                        P+2M>q ,
\]
all constituent waist locations can be chosen in independently prescribed open neighborhoods, and all nonzero \(|\lambda_j|\) arbitrarily small, so that the maximum of the \(P+M\) absolute complex outputs is at least \(c\|F(x)\|_2\) for every \(x\in X\), with \(c>0\). The usual bounded-functional estimate also gives an upper bound proportional to \(\|F(x)\|_2\). The family and the receivers fix the constants. This is a comparison of coherent complex readings; the modulus of a difference of readings is not determined by two separate intensity readings.

Thus \(q+1\) pure waists suffice. Using the same total number of waists costs only \(\lfloor q/2\rfloor+1\) complex readouts, with one pure waist and \(q/2\) two-waist sums when \(q\) is even, or only two-waist sums when \(q\) is odd. For a fixed comparison pair, fixed \(k\), and all incoming directions, these counts are \(n\) pure waists or \(\lceil n/2\rceil\) complex readouts. For an \(s\)-dimensional compact analytic shape family compared with itself in all directions at fixed \(k\), the counts are \(2s+n\) pure waists or \(s+\lceil n/2\rceil\) complex readouts. Each tested datum still comes from the individual single incoming plane wave at that parameter.

## 1. Uniformity at a zero column

For \(q=1\), the original two-waist proof divides \(F\) at every zero of the first scalar observation by its exact Banach-valued vanishing order. Unless \(F\) is identically zero on a parameter-circle component, this order is finite even when many consecutive jets vanish. The first scalar has only finitely many zeros, and a second waist can detect every remaining leading coefficient. After cancellation the resulting meromorphic ratio is a well-defined real-analytic map to the complex projective line; poles are accommodated by the other coordinate. A compact one-dimensional smooth image has empty interior there. Avoiding its negative ratio gives the stated uniform relative bound, since the numerator and Hilbert norm have the same exact local factor at each genuine zero. [Original two-waist proof](gaussian-two-waists-all-incidences.md)

In several real parameters a common power of one parameter is insufficient. Instead resolve the single real-analytic nonnegative scalar \(g=\|F\|_2^2\). On connected ambient components with \(g\equiv0\) the assertion is automatic. Otherwise real-analytic normal-crossings resolution gives a proper map \(\pi\), a composite of smooth-center blowups near the compact parameter set, with \(g\circ\pi=h(t)\prod_i t_i^{e_i}\) in each local chart, \(h\) a nowhere-zero analytic unit. Shrink charts as necessary. Since the original family exists on both sides of each real coordinate face and \(g\ge0\), the multiplicities with a real coordinate face are even and \(h>0\) after absorbing all nonvanishing factors. Write \(e_i=2m_i\). This scalar result is the only desingularization input. [Bierstone and Milman, canonical desingularization](https://arxiv.org/abs/alg-geom/9508005)

The Hilbert-valued function \(F\circ\pi\) is divisible analytically by \(t^m=\prod_i t_i^{m_i}\). Indeed its norm is bounded by \(C|t_i|^{m_i}\) with the other coordinates fixed in a compact chart. The Taylor coefficients of orders smaller than \(m_i\) in that coordinate therefore all vanish. In the convergent Banach power series the surviving multi-indices are divisible by the whole monomial. The normalized field
\[
               V(t)=\frac{F(\pi(t))}{t^m\sqrt{h(t)}}
\]
extends real analytically and has Hilbert norm exactly one everywhere, including all exceptional faces. Finite relatively compact chart boxes cover the proper preimage of \(X\), after enlarging the resolutions over a neighborhood as needed. These boxes can be chosen as ordinary closed coordinate boxes, so dimension estimates below use an ambient subanalytic parameter set even if \(X\) itself is an arbitrary compact subset. Global orientations of the monomial factors need not be selected, since multiplying the entire field by a real sign leaves the readout moduli unchanged.

## 2. Selecting the waist locations

On a normalized chart write \(L(t,p)=\int w e^{ik(\pi(t))p\cdot\omega}V(t,\omega)\,dS\). This is jointly real analytic. For each \(t\) its analytic function of \(p\) cannot vanish on any open subset of \(\mathbb R^n\): the Fourier transform of the finite measure \(wV(t)\,dS\), regarded on the radius-\(k(\pi(t))\) sphere, is injective. This applies likewise to a nonzero weighted sum of distinct point masses for the discrete grid.

Take smaller bounded open boxes inside the prescribed waist neighborhoods, with compact closures, and disk neighborhoods for arbitrarily small complex coefficients. For fixed \(t\), the zero set of each pure \(L(t,p)\) has real codimension at least one. The zero set of a pair \(L(t,a)+\lambda L(t,b)\) has codimension at least two in its own variables \((a,b,\lambda)\): where \(L(t,b)\ne0\) the complex coefficient is determined, and where \(L(t,b)=0\) the independent variables \(a,b\) must each belong to a proper real-analytic zero set. The variables of the different outputs are disjoint, so their fiber codimensions add. The analytic bad incidence in parameter times receiver boxes therefore has dimension at most
\[
                 q+\dim(\text{receiver boxes})-P-2M .
\]
This is the usual fiber-dimension estimate from finite local subanalytic stratification, applied only to finitely many scalar analytic evaluation functions. Its projection has empty interior under the strict dimension inequality. Working on the compact closed chart boxes makes that projection closed relative to smaller receiver boxes; a finite union still has empty interior. Choose a bank outside it and outside the coefficient hyperplanes \(\lambda_j=0\). The maximum output modulus on the normalized sheets then has a positive minimum by compactness. Restoring the exactly shared monomial factor proves the result. The argument supplies an open dense set of admissible choices by dimension and does not introduce any distribution of receivers or incidences.

## 3. The number of complex readouts is sharp for physical scatterers

Fix a wave number and one single incident direction in any dimension \(n\ge2\). Start with a smooth analytic sound-soft ball. For a vector \(z\in\mathbb R^{q+1}\) make the small normal graph with velocity \(\sum_{j=0}^q z_j h_j\), using linearly independent real-analytic smooth wall profiles. Let \({\cal F}(z)\) be its physical far-field column. This is analytic on a small real parameter ball by analytic pullback of the invertible physical boundary problem. Its derivative at zero is injective: the radiating derivative has Dirichlet value \(-(\sum z_j h_j)\partial_\nu U\). A zero far field implies the derivative field is zero by Rellich. The conormal is nonzero on a dense open wall set, since zero Cauchy data on a patch would contradict the traveling incidence by continuation. Thus \(\sum z_jh_j=0\) and \(z=0\). The derivative has a positive minimum norm on its finite-dimensional unit sphere.

Use the parameter sphere \(a\in S^q\) to compare the two genuine shapes with parameters \(\epsilon a,-\epsilon a\). Taylor expansion gives a uniform positive lower bound for \(\|{\cal F}(\epsilon a)-{\cal F}(-\epsilon a)\|\) for each fixed sufficiently small \(\epsilon>0\). The difference is an odd continuous function of \(a\). Any bank of \(m\) fixed complex linear readings gives an odd continuous map \(S^q\to\mathbb R^{2m}\). If \(2m\le q\), Borsuk–Ulam forces that entire vector to vanish for some \(a\). At that parameter the physical full columns differ and all the selected complex outputs agree exactly. This lower bound applies even to arbitrary fixed linear receivers and in any fixed physical dimension. Both compared shapes vary in this family; it does not say that a given fixed pair requires the same count. [Borsuk, the antipodal theorem](https://eudml.org/doc/212624)

## 4. Even the number of constituent pure waists can be necessary

Fix \(q\ge1\) and a physical dimension \(n\ge q+2\). Use the one plane direction \(d\) as the axis of the fixed Gaussian. Choose a \((q+1)\)-dimensional linear subspace \(E\subset d^\perp\). For \(a\in S(E)\), compare two congruent soft balls centered at \(\pm\epsilon a\). Their difference is the nonzero native ball column times
\[
      e^{-ik\epsilon\,\omega\cdot a}-e^{ik\epsilon\,\omega\cdot a}.
\]
The native column is not identically zero and is real analytic in observation direction. The multiplier is nonzero on an open set, so the difference is nonzero for every \(a\). Both the native ball pattern and the Gaussian are invariant under reflection through the hyperplane \(a^\perp\), which fixes \(d\). The difference multiplier is odd. Hence the pure Gaussian at any \(p\in a^\perp\) has exactly zero difference by change of variable in the sphere integral.

Given any total of at most \(q\) constituent waist locations, choose \(a\in S(E)\) perpendicular to all of them by elementary linear algebra. Every pure reading and every coherent linear combination of the readings then vanishes. This proves sharpness of the \(q+1\) total-waist budget on actual continuous full columns in the stated dimensions, even for a family built solely from translations of one ball. The receiver axis is fixed throughout, as in the theorem. The example does not assert sharpness under the different prior that one specified pair is kept fixed and only its incidence varies.

**What worked.** Resolving one real scalar norm controls all Banach-valued leading jets simultaneously. A generic complex coefficient in a two-waist sum can eliminate two real parameter dimensions, even when each pure waist transform has a real nodal hypersurface. The two deterministic lower bounds arise from ordinary physical soft scatterers.

**Limit.** The guarantee is relative to the original full-column distance. A genuine full-column equality remains an equality under these receivers. The selection and \(c\) depend on the prescribed compact analytic family. For arbitrary rough or infinite-dimensional unknown-shape families, compactness of the normalized collision directions does not follow from this proof.

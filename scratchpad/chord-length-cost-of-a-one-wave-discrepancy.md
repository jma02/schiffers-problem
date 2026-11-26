# Chord lengths give a scattered-energy test for two fixed candidates

Let \(U=p+w\) be the physical total field of a sound-soft candidate at a prescribed \(k>0\) and unit direction \(d\), with \(p(x)=e^{ikd\cdot x}\). Work in \(n\ge2\). Let \(C\) be a nonempty bounded open part of its fluid with \(U|_C\in H^1_0(C)\). The set can be disconnected. Write each section of \(C\) on \(y+\mathbb R d\), \(y\in d^\perp\), as its disjoint open intervals \(I\), and put
\[
 H_d(C)=\int_{d^\perp}\sum_I |I|\left(\frac{\sin(k|I|)}{k|I|}\right)^2dy,
 \qquad M_d(C)=\left|\int_C e^{2ikd\cdot x}\,dx\right|.
\]
Then the scattered energy on this same fluid obeys
\[
                 2\int_C |w|^2 > |C|+\max\{H_d(C),M_d(C)\}.                 \tag{1}
\]
Both corrections use only the geometry at the original frequency and incidence. If the boundary of \(C\) lies in finitely many compact embedded analytic walls, \(H_d(C)>0\) at every \(k,d\). For example, the portion of \(C\) lying in chord intervals of length at most \(\pi/(2k)\) contributes at least \(4/\pi^2\) times its volume to \(H_d(C)\). Opposite phases on different intervals may cancel in \(M_d(C)\). [Previous half-volume bound](scattered-energy-cost-of-a-finite-list-split.md)

## Projection onto the Dirichlet eigenspace

Use complex \(L^2(C)\). Let \(P\) project orthogonally onto the Dirichlet eigenspace \(E\) at \(k^2\) and write \(D=-i\partial_d/k\). One has \(DE\perp E\). Indeed subtract the weak eigenfunction identities with tests \((d\cdot x)g\) and \((d\cdot x)f\) for \(f,g\in E\), conjugating the second identity. The result is \(\int_C(\partial_d f)\bar g=\int_C f\partial_d\bar g\). Integration by parts in the zero extensions gives the opposite sign. Also \(\|D|_E\|=r<1\). Each unit eigenfunction has total gradient norm \(k\), and equality in the directional estimate would make its boundedly supported zero extension constant along every transverse line in the Sobolev sense. The eigenspace is finite dimensional by compact embedding.

Consequently \(T(f,g)=f+Dg\) maps \(E\oplus E\) contractively into \(L^2(C)\). If \(h,\partial_d h\in L^2(C)\) in distributions, integration against \(H^1_0(C)\) gives \(T^*h=(Ph,PDh)\). In particular
\[
    \|Ph\|^2+\|PDh\|^2\le\|Ph\|^2+r^2\|(1-P)h\|^2\le\|h\|^2 .           \tag{2}
\]
Take \(h=p+b\bar p\), where \(b\) is bounded and constant on each individual open chord interval. Then \(Dh=p-b\bar p\) in \(C\), by integration by parts along the intervals against compactly supported smooth tests. The parallelogram identity turns (2) into
\[
             2\big(\|Pp\|^2+\|P(b\bar p)\|^2\big)\le\|p+b\bar p\|^2 .     \tag{3}
\]
On an interval with coordinate \(s=d\cdot x\), the minimizing constant is \(b_I=-|I|^{-1}\int_I e^{2iks}\,ds\). This defines a measurable function bounded by one. For instance, the endpoints enclosing \(x\in C\) are given by its first exit distances in directions \(\pm d\), which are measurable by openness. The integral of the squared residual on that interval is \(|I|[1-\operatorname{sinc}^2(k|I|)]\), with \(\operatorname{sinc}(t)=\sin(t)/t\). Thus \(2\|Pp\|^2<|C|-H_d(C)\). For strictness, (3) after dropping its second term is strict whenever \(P(b\bar p)\ne0\). If that term vanishes and \(Pp\ne0\), then \(PDh=Pp\ne0\), giving strictness in (2). If \(Pp=0\), every positive-length interval has \(|\operatorname{sinc}(k|I|)|<1\), so the claimed strict bound holds as well.

Alternatively take a single constant \(|b|=1\) minimizing \(\|p+b\bar p\|^2=2|C|+2\Re(\bar b\int_C p^2)\). Since \(E\) is closed under conjugation, \(\|P(b\bar p)\|=\|Pp\|\). Here (2) is strict because \(p+b\bar p\) depends only on \(d\cdot x\) and is nonzero in \(C\). Membership in \(H^1_0(C)\) would make its nonzero compactly supported extension have zero transverse derivatives. This gives \(2\|Pp\|^2<|C|-M_d(C)\). Finally \(U|_C\in E\), so \(\|w\|^2\ge\|(1-P)p\|^2=|C|-\|Pp\|^2\), proving (1).

To see the positivity for analytic walls, a compact embedded analytic hypersurface cannot contain a straight segment. Local analytic defining functions continue such a segment along the whole line through any proposed endpoint, contradicting compactness. A finite union of such walls cannot contain a segment either. Choose a support direction \(e\perp d\), with \(a=\sup_C e\cdot x\). All chord lengths in \(C\cap\{e\cdot x>a-\epsilon\}\) tend uniformly to zero as \(\epsilon\downarrow0\). Otherwise a convergent subsequence of segments of fixed positive length gives a segment in \(\bar C\cap\{e\cdot x=a\}\subset\partial C\). Every such open cap has positive volume. This proof needs only the absence of a segment parallel to \(d\) on one such support plane.

## A test for fixed geometries, including trapped common fluid

For two distinct smooth candidates \(K_1,K_2\), let \(G\) be their unbounded joint exterior. Write \(C_i=E_i\setminus\bar G\) with \(E_i=\mathbb R^n\setminus K_i\), and give the empty set zero cost. At a match, \(U_i\) is zero on \(\partial C_i\). This follows by the physical trace on its own wall and the common trace from \(G\) on the other wall. Continuity and truncation at positive levels of each signed real phase give \(U_i|_{C_i}\in H^1_0(C_i)\), without seam regularity. At least one \(C_i\) is nonempty. For \(0<\tau<1/2\) the native forward quantities \(B_\tau(K_i)=\int_{E_i}(|w_i|^2-\tau)_+\) are finite by outgoing decay. Therefore a match requires
\[
 B_\tau(K_1)+B_\tau(K_2)>
 (\tfrac12-\tau)\sum_i|C_i|+\tfrac12\sum_i\max\{H_d(C_i),M_d(C_i)\}.       \tag{4}
\]
One can instead test (1) on either individual nonempty \(C_i\) using its own forward field. All geometric terms in (4) are determined by the proposed pair. Bounded joint-fluid pockets count on both sides with their respective physical fields. For a nested pair the sole nonempty discrepancy is the whole shell. The strict positive analytic correction gives no uniform lower margin over shapes and still permits fields whose scattered energy exceeds the threshold.

## Cancellation at infinitely many multiple resonances of one fixed shell

In three dimensions take \(A=\operatorname{diag}(1,1,2)\) and the shell \(C=A(B_1\setminus\bar B_{1/2})\). Its Dirichlet Laplacian has arbitrarily high double or higher eigenvalues. Indeed the azimuthal order-one cosine subspace is an infinite-dimensional invariant sector with compact resolvent, and a quarter-turn sends each of its eigenfunctions to an independent sine eigenfunction. At each sufficiently high such eigenfrequency \(k\) there is an incidence \(d\) with \(M_d(C)=0\) and \(H_d(C)>0\).

For the first claim about the costs, set \(s=2k|A^t d|\), which ranges over \([2k,4k]\). Integrating the exponential over the ball in polar coordinates and subtracting the inner ball gives
\[
 \int_C e^{2ikd\cdot x}\,dx=\frac{4\pi\det A}{s^3}
 \left[\sin s-s\cos s-\sin(s/2)+(s/2)\cos(s/2)\right].
\]
At successive integer multiples \(s=m\pi>2\) the bracket alternates sign because the term \(-s\cos s\) dominates the remaining terms. The interval \([2k,4k]\) contains two consecutive such multiples once \(k\) is large. The intermediate value theorem gives an incidence with exact cancellation, and the analytic-wall argument still gives a positive chord correction there. The example demonstrates the difference between the geometric tests at actual multiple shell eigenvalues. It asserts no matching scattering fields.

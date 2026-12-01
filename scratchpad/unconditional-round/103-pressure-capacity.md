# Bounding a hidden wall by the work of the measured pressure

Suppose a proposed smaller obstacle would leave a known collar in fluid. From the single far field continue the total pressure to this collar and read its trace \(g\) and outward normal derivative \(q\) on a smooth bounded test region \(W\). The continuation has to be the physical one for every filling to which the test is applied. This condition is automatic in the common exterior accessible from infinity. An inward continuation through the wall of a filled candidate requires a separate access argument for its proposed replacements. Both real quadratures come from the one complex pressure.

Write \(t=k^2\), \(Q(u,v)=\int_W(\nabla u\cdot\nabla v-tuv)\) over the reals, extended to complex energy by adding the two real energies. First suppose \(\lambda_1(W)>t\). Solve the empty Dirichlet problem on \(W\) with trace \(g\), and call the result \(V\). The number
\[
       e=\Re\int_{\partial W}\bar g q-Q(V,V)
\]
is computable. Here and below \(Q(V,V)\) denotes the real energy for a complex \(V\). For the actual pressure \(U\), extended by zero into any material, \(e=Q(U-V,U-V)\). Its sign is the familiar local boundary work test. The magnitude also bounds the relative Dirichlet capacity of every compact set \(S\Subset W\) on which the actual pressure vanishes. For example, if \(|V|\ge m>0\) on \(S\), then
\[
       \operatorname{cap}_W(S)\ \le\
       \frac{e}{(1-t/\lambda_1(W))m^2}.                              \tag{1}
\]
This charges true material and joint zero walls in fluid by the same measured quantity. A single real phase need not be positive on the proposed wall. The work identity for the ordinary empty lift is in the [earlier core test](../../Schiffer_Ansh/scratchpad/one-room-source-and-core-defect.md). Prescribed-value capacity problems on small holes are studied by [Abatangelo, Léna and Musolino](https://arxiv.org/abs/2305.06953).

## Removing the frequency restriction with the least number of pressure moments

Let \(P\subset W\) be an open region where the physical continuation is known. Put \(H=H^1_0(W;\mathbb R)\), \(Z=\{z\in H:z=0\ {\rm a.e.\ on}\ P\}\), and write \(\lambda_Y=\inf_{0\ne y\in Y}\int|\nabla y|^2/\int y^2\) for any closed subspace, with \(\lambda_{\{0\}}=+\infty\). The geometry of the accessible region is sufficient exactly when \(\lambda_Z>t\). Under this hypothesis put \(p=N_W^{\le}(t)\), counting multiplicity. There are **\(p\) real smooth weights** \(f_j\) supported compactly in \(P\) such that the joint kernel \(Y\subset H\) of \(u\mapsto\int_P f_j u\) has \(\lambda_Y>t\). Fewer such functionals cannot suffice. Each weight gives one complex average of the original pressure, which can be computed on the chosen continuation.

To prove sufficiency, project \(H\) onto \(Z\) by \(Q\)-orthogonality. The projection \(\Pi\) exists and is bounded by coercivity on \(Z\). For \(y=(I-\Pi)u\), impose its \(p\) ordinary \(L^2\) coefficients through eigenvalue \(t\) equal to zero. These linear functionals all vanish on \(Z\). Their joint kernel is uniformly \(Q\)-positive since \(Q(u,u)=Q(\Pi u,\Pi u)+Q(y,y)\), and the two terms there are bounded below by positive multiples of the respective squared gradient norms. The rank is \(p\), since fewer constraints leave a nonzero vector in the \(p\)-dimensional nonpositive eigenspace.

The closure in \(H^{-1}\) of the functionals from \(C^\infty_c(P)\) is exactly the annihilator of \(Z\), by Hilbert space duality. Approximate the \(p\) functionals there. Uniform positivity persists: a vector in the new kernel has its old moment vector bounded by the operator approximation error times its \(H\) norm. Subtract a bounded right inverse applied to this small vector to put it in the old kernel, and use continuity of \(Q\). Conversely if \(\lambda_Z\le t\), all measurements supported in \(P\) vanish on a subspace where uniform positivity already fails. This argument defines \(\lambda_Z\) variationally for irregular observation sets.

Minimize \(Q\) with the actual outer trace and the \(p\) measured moments held fixed. The unique minimizer \(V\) exists since its variation space \(Y\) is coercive; this includes resonant \(W\). For a feasible filling the actual zero-extended pressure is a competitor, and Green's identity gives its energy as \(\Re\int_{\partial W}\bar g q\). Its native Dirichlet trace kills any internal wall term. Thus \(e=Q(U-V,U-V)\) as before. Formula (1) holds with
\[
                         a=1-t/\lambda_Y
\]
in place of \(1-t/\lambda_1(W)\). The proof uses the local wall condition: on \(S\), \(|U-V|=|V|\) quasi-everywhere. The truncation \(\min(1,|U-V|/m)\) is an admissible capacitary test and its energy is at most \(e/(a m^2)\). This comparison also applies to bounded trace functionals on known interior measuring surfaces if their joint kernel has the stated gap. A zero work difference forces \(U=V\) throughout \(W\).

## What the estimate gives for the last pair

Suppose a smooth, connected, filled outer room \(O\) matches \(F\), and a hypothetical strictly buried solid \(K\Subset O\) must lie in a known compact \(A\Subset W\). The test region and \(O\) are contained in a fixed ball \(B_R\). Write \(m_O=N_O^<(t)\). A buried match requires \(m_O\ge3\) and its capacity in \(B_R\) must exceed or equal
\[
 d_O=\frac{t-\lambda_{m_O-1}(O)}
 {(et/(2\pi n))^{n/2}(1+2tR^2/n)}>0 .
\]
This is the lower price from the [ordered eigenvalue comparison](96-cavity-limit.md). Compute \(V,e,a\) from a collar and moments certified for the proposed fillings. For **every** \(s>0\) a buried match now requires
\[
       d_O\le
       \operatorname{cap}_{B_R}\big(A\cap\{|V|\le s\}\big)
                           +\frac{e}{a s^2}.                           \tag{2}
\]
Indeed split \(K\) between the two closed sets \(\{|V|\le s\}\) and \(\{|V|\ge s\}\), apply (1) to the latter and use capacity subadditivity and domain monotonicity. For smooth weights \(V\) is continuous in the interior by its Euler equation with smooth forcing; the measuring-sphere example below is continuous as well. With rougher data take quasi-continuous representatives and outer capacity. Unlike a test that only checks the sign of work, (2) can reject a **strictly positive** measured work difference. A small value is compatible with a large hidden wall only to the extent that the known reference pressure is small on a set of sufficient capacity.

In particular there is an explicit work threshold even when the reference has zeros:
\[
  e\ \ge\ a\sup_{s>0} s^2
       \big[d_O-\operatorname{cap}_{B_R}(A\cap\{|V|\le s\})\big]_+ .
\]
The threshold is positive whenever the capacity of the joint zero set of \(V\) in \(A\) is less than \(d_O\), by continuity of capacity on decreasing compact sets. For a sequence on fixed \(A,B_R\) with \(a,d_O\) bounded below, \(V_j\to V_0\) uniformly there and \(e_j\to0\), any buried matches therefore require the zero set of the limiting comparison field in \(A\) to have capacity at least \(\liminf d_{O,j}\). Two pressure phases vanishing transversely give local codimension two and zero capacity; a remaining zero hypersurface can carry positive capacity.

The same calculation bounds the internal walls of a finite-list witness. Cover the possible wall set, including the closure charged in the wall theorem, by known compact subsets of finitely many test regions plus a known remainder. Sum the local right sides in (2), replacing \(A\) by each local subset, and add the capacity of the remainder in \(B_R\). This is an upper bound on the wall capacity in the [list window](99-list-wall-capacity.md) whenever each continuation used is valid for that witness. Bounds on every possible witness give the full-list test. A single guard whose accessible observations miss an entire enclosed resonant chamber cannot have \(\lambda_Z>t\) if the chamber lies in that guard: its ground mode is a trial in \(Z\). Local access or a cover of portions of the walls is essential.

One can also weight the two measured phases separately. Write \(G_{ij}=Q(U_i-V_i,U_j-V_j)\), computable from the bilinear boundary work minus \(Q(V_i,V_j)\). For every real positive semidefinite \(2\)-by-\(2\) matrix \(D\), use \(\lvert D^{1/2}(U-V)\rvert\) in the same truncation. If \(V(x)^{\mathsf T}D V(x)\ge1\) on \(S\), treating \(V\) here as a two-vector, (1) becomes \(\operatorname{cap}_W(S)\le \operatorname{tr}(DG)/a\). A negative eigenvalue of the measured work matrix already rejects the proposed continuation.

## A check at an exact resonance with a physical plane

In three dimensions take the unit ball \(W\), \(k=\pi\), and incident wave \(e^{i\pi x_3}\). The empty Dirichlet problem is at its first resonance. One scalar weight suffices for both phases: take the spherical mean of the complex pressure on the sphere of radius \(1/2\). Its kernel on \(H^1_0(W)\) has
\[
                  \lambda_Y=\min\{(2\pi)^2,z_1^2\}=z_1^2 ,
\]
where \(z_1\simeq4.49341\) is the first positive zero of the spherical Bessel function \(j_1\). Indeed the radial coefficient, multiplied by radius, now vanishes at \(0,1/2,1\). Each radial interval has first eigenvalue \(4\pi^2\). Nonradial harmonics have lowest eigenvalue \(z_1^2\), attained in degree one. Thus the calculable coercivity factor is about \(0.511\).

The figure shows the plane arriving from the left and the sound-soft sphere at the center. The outer circle is a slice of the surface supplying \(g,q\). The dashed circle supplies the one angular average. The right panel follows that average inward. The fitted and actual radial means coincide outside the dashed circle and separate near the material. [Experiment and pressure profile](103-resonant-guard.pdf)

For a genuine sound-soft sphere of radius \(b<1/4\) at the center, its total pressure in angular order \(\ell\), after omitting the common incident coefficient, is \(f_\ell(r)=j_\ell(kr)-c_\ell h_\ell^{(1)}(kr)\), \(c_\ell=j_\ell(kb)/h_\ell^{(1)}(kb)\). The regular comparison fits the order-zero pressure at \(R_0=1/2\) and every higher order at \(R_\ell=1\). The radial comparison outside \(1/2\) coincides with the actual radial mode by its two endpoint values. Orthogonality on the sphere and the spherical Wronskian give
\[
 e=\frac{4\pi}{k}\sum_{\ell\ge0}(2\ell+1)
       \Re\!\left(\frac{-i c_\ell\overline{f_\ell(R_\ell)}}{j_\ell(kR_\ell)}\right).
\]
For the virtual minimum on the whole possible support \(\{|x|\le1/4\}\), start with the incident modulus one and subtract an upper bound on the regular comparison's scattered correction. An upper bound for its order \(\ell\) is
\((2\ell+1)|c_\ell h_\ell^{(1)}(kR_\ell)/j_\ell(kR_\ell)|\,(k/4)^\ell/(2\ell+1)!!\).
The reference can rotate in complex phase across this ball. [Spherical Wronskian](https://dlmf.nist.gov/10.50.E1) · [Spherical Bessel series](https://dlmf.nist.gov/10.53.E1)

| True radius \(b\) | Work / true capacity | Lower estimate for virtual modulus | Capacity upper estimate / true capacity |
|---:|---:|---:|---:|
| 0.080 | 0.93824 | 0.74710 | 3.28837 |
| 0.020 | 0.98128 | 0.93714 | 2.18580 |
| 0.005 | 0.99508 | 0.98429 | 2.00926 |

There is a continuum exclusion from these actual plane-wave data that needs no floating-point tail computation. Use \(b=1/50\) and let **any** rival be contained in the closed quarter ball. Both measuring spheres are in its common exterior with the true sphere, so its pressure and its additional mean there follow from the same far field. Then \(\operatorname{cap}_W(K)<0.89\) for every such rival, even though the measured work is strictly positive. This is a calibration of the capacity test for arbitrary proposed shapes in that ball; uniqueness for disk and ball data has separate proofs.

Here are coarse bounds proving the stated number. The degree-zero contribution to the modulus deficit is \(|\sin(kb)|\le kb\). For all \(\ell\ge1\),
\[
 |c_\ell h_\ell^{(1)}(k)/j_\ell(k)|\le4b^{\ell+1}.
\]
The Hankel quotient is at most \(b\) as below. For \(\ell\ge2\) the first two terms for \(j_\ell(k)\) leave at least \(1-\pi^2/14>1/4\) times the first; for \(\ell=1\) use \(j_1(\pi)=1/\pi\) directly. Thus the virtual minimum exceeds \(1-kb-4\sum_{\ell\ge1}(2\ell+1)b^{\ell+1}>0.93\). Also \(|c_\ell|\le(kb)^{\ell+1}/(2\ell+1)!!\) by the Hankel magnitude and the regular Bessel bound. The work formula gives
\[
 e\le\frac{4\pi}{k}\left[(1+kb)kb+
               (1+4b^2)\frac{(kb)^2}{1-kb}\right]<0.29.
\]
The first zero \(z_1\) exceeds \(4\), since \(\sin z-z\cos z\) is positive on \((0,\pi]\) and decreases on \((\pi,4]\) to a positive value. Hence \(a>0.38\), and \(0.29/(0.38\cdot0.93^2)<0.89\). The positive virtual minimum on the nonempty true material and (1) also imply \(e>0\).

Here the true relative capacity is \(4\pi b/(1-b)\). For \(\ell\ge11\) and \(b\le0.08\), the positive expansion of \(z^2|h_\ell^{(1)}(z)|^2\) in inverse powers of \(z\) gives \(|h_\ell^{(1)}(k)/h_\ell^{(1)}(kb)|\le b\) and \(|h_\ell^{(1)}(kb)|\ge1/(kb)\). The first two alternating terms for \(j_\ell(k)\) and the first-term upper bound for \(j_\ell(kb)\) yield \(|c_\ell h_\ell^{(1)}(k)/j_\ell(k)|\le2b^{\ell+1}\). Therefore the omitted terms of the modulus deficit and work are bounded respectively by
\[
    \sum_{\ell>L}\frac{2(2\ell+1)b^{\ell+1}(k/4)^\ell}{(2\ell+1)!!},
    \qquad
    \frac{8\pi}{k}\sum_{\ell>L}\frac{(2\ell+1)(kb)^{\ell+1}}{(2\ell+1)!!}.
\]
Each tail is at most twice its first term for \(L\ge10\). The table uses floating-point arithmetic with these truncation bounds. Direct flux derivatives and the Wronskian expression agree at both tested truncations. Independent radial quadrature of the interior shifted energy agrees with the boundary work to relative tolerance \(2\,10^{-10}\) at all five radii in the script. As \(b\downarrow0\), \(c_0=i e^{-ikb}\sin(kb)\), so the leading work is \(4\pi b\); all other terms are \(O(b^2)\) in sum by the fixed-order formulas and the displayed tail. This checks the linear capacity scale at exact resonance. It does not exhibit two obstacles with identical far fields. [Positive Hankel expansion](https://dlmf.nist.gov/10.49.E18) · [Reproducible pressure calculation](103-resonant-guard.py)

The unresolved step is a geometric one. An arbitrary first pattern need not supply an accessible collar and interior averages for which (2) is contradictory. The comparison provides a measured upper price when such access exists, with an exact criterion for stabilizing the quadratic estimate. It does not deduce that access from finiteness alone.

# A transverse slab for every inclusion-minimal matching obstacle

For one prescribed traveling plane, let the true planar sound-soft obstacle \(A\) lie in the closed radius-\(R\) disk centered at zero. Use the incident direction for the first axis and write \(y\) for the transverse coordinate. There is an absolute constant \(C\) such that **every inclusion-minimal matching obstacle, and every connected matching obstacle, lies in**
\[
                      k|y|\le C\max(1,kR)^2 .                         \tag{1}
\]
The estimate holds at all distances from the obstacle. There is no prior bound on the number of components of a minimal matching obstacle. The solids have connected exteriors and one-sided \(C^{1,\mathrm{Dini}}\) boundaries. [All-size angular coefficients](191-all-size-planar-list.md) · [Earlier localization at large radius](195-distant-walls.md)

More generally let \(B\) be any matching obstacle. Every whole material component of \(B\) extending beyond (1) is disjoint from \(A\). Any subset of these components can be removed from \(B\), or added to \(A\), without changing the measured far field. Thus only components that the native field already permits as separate insertions can protrude outside the slab. For a list with at most two members, an exception requires exactly \(B=A\cup K\) for one such disjoint component \(K\). The numerical constant obtained from the all-size estimates is too large to exclude the last rival at \(kR=2.33\). [Two-candidate certificate](196-beveled-list.md)

## Stream height on entire exposed wall arcs

Scale to \(k=1\) and take \(p=e^{ix_1}\). The physical current is \(J=\Im(\bar U\nabla U)\). Its stream function has \(\nabla\Psi=(-J_y,J_x)\), and the incident stream is \(y\). Each native material component has zero current flux, so the periods vanish and each candidate has a single-valued stream, constant on each of its connected walls. The streams of two matches agree on the unbounded joint exterior after an additive normalization. Previous uses of a common height compare exposed marks on the same wall. We bound the transverse separation of a continuum of such marks. [Common stream height](148-coherence.md) · [Flux and measured paths](150-paths.md)

Let \(T>R\), and let \(2D_T\) be the oscillation of \(\Psi_A-y\) on \(r\ge T\). The geometric argument gives (1) with the data-dependent half-width \(T+2D_T\). Indeed choose a highest point of the entire rival above this line, at height \(Y\), on component \(K\). This point is exposed in the unbounded joint exterior by the vertical outward ray. If \(K\) reaches \(y\le T\), its connected Jordan boundary contains an arc from the top down to its first point of height \(T\). Along this arc the native solid and the other rival components are absent. The fluid-side collars along the arc connect to the initial exposed collar, so they remain in the unbounded joint exterior. The native stream equals the same wall constant on the whole arc. Its endpoints would imply \(Y-T\le2D_T\), a contradiction. Hence \(K\) lies wholly above \(T\). The argument below the lower line follows by reversing transverse orientation.

Now the entire wall of \(K\) has a connected exterior collar disjoint from \(A\) and the other rival components. It meets the unbounded joint exterior at the chosen extremum and is therefore contained in it. The native pressure equals the rival pressure throughout the collar and vanishes on the whole wall of \(K\). Since \(K\) is disjoint from \(A\), the native pressure continues through \(K\). Gluing it across the collar removes \(K\) without changing the exterior wave. If this were the only component of \(B\), the glued scattered field would be entire and outgoing, hence zero, contradicting the nonvanishing incident trace on \(A\). Repeat on the remaining rival until no component extends beyond the two lines. At each step the new field agrees with the original rival field on its exterior by nested continuation. The disjoint collars then allow any subset of the removed components to be removed from the original \(B\). Each of their walls has zero native pressure, so any subset can also be added to \(A\). Disjoint whole Jordan components leave the exterior connected. This proves the geometric assertions for finite admissible arrays.

## A same-height enclosure for a last rival at 2.33

Let \(a=2.33\) and \(P\) be the seven-support polygon. The perforated enclosure \(P\setminus\overline B_{2.25}\) has at most two Dirichlet modes through one. This spectral statement has a consequence for **every** native obstacle in \(B_a\), including those with no specified inball. Every rival component exposed to the unbounded joint exterior at any point must meet \(\overline B_a\). Otherwise its collar is disjoint from \(A\) and fully exposed, so the native pressure vanishes on its entire wall. A nonzero point inside this component has a full bounded native chamber there. The chamber would lie in \(P\setminus\overline B_{2.25}\), contradicting its three trial modes. In fact a component exposed and disjoint from the *true solid* must meet \(\overline B_{2.25}\), by the same argument. For a nested rival, the unique component adding material also meets this smaller disk: the native chamber through its newly filled patch is contained in that component. Other unaltered native components can lie outside the smaller disk. [Perforated-domain count and nested comparison](201-last-component.md)

This gives a convex enclosure involving a continuum of joint contacts. For \(e\in S^1\), \(s>a\), form a set of measured real heights
\[
 V_e(s)=\{\Psi_A(z): z\in\overline P,\ z\cdot e=s,\ U_A(z)=0,
                    \ \det D(\Re U_A,\Im U_A)(z)=0\} .
\]
All readings are in the known exterior of the native disk. For any real \(c\) put
\[
 b_e(c)=\sup\big(\{a\}\cup\{b>a:\ c\in V_e(s)\text{ for every }a<s\le b\}\big),
 \qquad P_c=\overline P\cap\bigcap_{e\in S^1}\{z:z\cdot e\le b_e(c)\}.
\]
Every exposed point \(z\) of a rival wall belongs to the **one** \(P_c\) belonging to its component height \(c\). Indeed the wall component meets \(\overline B_a\). In any direction with \(e\cdot z>a\), follow its connected boundary from \(z\) down to the first level \(a\). Along that arc the other rival components and the native solid are absent. The fluid-side collars stay in the unbounded joint exterior because the initial collar is exposed. At every level traversed the native pressure and its tangential derivative vanish, so the real Jacobian has rank at most one. The common stream takes the same wall value \(c\) there. Thus \(e\cdot z\le b_e(c)\) simultaneously in every direction.

In particular, for an arbitrary disconnected rival with wall heights \(c_j\),
\[
                 \operatorname{conv}(A\cup B)\subseteq
                          \operatorname{conv}\big(\textstyle\bigcup_j P_{c_j}\big).
\]
Indeed each extreme point of the left hull belongs to one of the compact solids. Points in \(\overline B_a\) belong to every \(P_c\). At any other extreme point a supporting ray of the union reaches infinity, exposing the rival wall there. A connected rival is therefore contained in a single \(P_c\). For a nested rival the unbounded joint exterior is the connected rival exterior, so the entire boundary of its single changed component is exposed. That component lies in its own \(P_c\), even for a disconnected rival.

In particular, if every \(P_c\) lies in an open set with at most two Dirichlet modes through one, a nested rival is excluded. Its mandatory native chamber would lie inside the changed component. Finite selections of directions and intermediate levels give outer approximations for this test. The pointwise support inequalities and the earlier same-height path constraint separately omit the requirement that one calibrated height must persist on every slice down to the native disk in every direction. The numerical 2.33 enclosure is still too large by itself. [Earlier common-height constraint](148-coherence.md) · [Dimensionless support polygon](196-beveled-list.md)

## Uniform displacement of the stream from the incident height

Set \(m=64\lceil (64\max(1,R))^2\rceil\), \(t=m+1\). For a suitable additive constant \(c_\infty\), the stronger uniform estimate is
\[
               |\Psi_A(r,\theta)-r\sin\theta-c_\infty|\le C m
                          \qquad(r\ge4t).                             \tag{2}
\]
Use the scattered expansion \(w=\sum b_n H_{|n|}(r)e^{in\theta}\), with \(H_l=H_l^{(1)}\). The all-size certificate gives \(S^2=\sum|b_n|^2\le Cm\), \(\sum|b_n|\le Cm\), and, for \(|n|=t+j\), \(j\ge0\), \(r\ge 2t\),
\[
 |b_n|\le C(1+S)2^{-j},\qquad
 |b_n H_{|n|}(r)|\le C(1+S)r^{-1/2}2^{-j} .
\]
Indeed its factorial majorants with or without the Hankel modulus have successive ratios at most \(1/2\) beyond \(m\). For \(|n|\le r/2\) Nicholson's estimate gives \(|J_{|n|}(r)|\le|H_{|n|}(r)|\le C r^{-1/2}\). For \(l\ge1\), \(|H_l'|\le(1+l/r)|H_l|\) by the adjacent-order recurrence and monotonicity in order, while \(H'_0=-H_1\). [Coefficient and tail estimates](191-all-size-planar-list.md) · [Nicholson estimate](185-resonant-enclosure.md)

Write \(h=\Psi_A-r\sin\theta\). Since \(\partial_r\Psi_A=-J_\theta\) for the unit angular component, the circular mean of \(h\) satisfies
\[
 |\bar h'(r)|\le r^{-1}\sum_n |n|\left(2|J_{|n|}(r)|\,|b_nH_{|n|}(r)|+|b_nH_{|n|}(r)|^2\right)\le Cm^2/r^2.
\]
The incident coefficients have unit modulus and their signed pure incident sum cancels. Up to \(r/2\) the last inequality follows from the two Hankel bounds and \(\sum |n|(|b_n|+|b_n|^2)\le Cm^2\). Beyond \(r/2\) use \(|J_l|\le1\) from the plane-wave Fourier integral and sum the displayed geometric tails starting at \(j\ge r/4\). Their polynomial factors are absorbed by exponential decay. Thus \(\bar h(r)\) has a finite limit \(c_\infty\) and differs from it by at most \(Cm^2/r\).

For the oscillation on one circle, integrate \(\partial_\theta h=r(J_r-\cos\theta)\) over any arc \(I\). The term \(r\Im(\bar w w_r)\) contributes at most \(Cm\) by angular Cauchy–Schwarz and Parseval. In detail both \(w\) and \(w_r\) have squared angular norm at most \(C(m+1)/r\) by the same split and the derivative recurrence. The interference terms require cancellation. For \(|n|\le r/2\),
\[
 \left|\int_I e^{i(n\theta\pm r\cos\theta)}g(\theta)\,d\theta\right|
         \le C r^{-1/2}, \qquad g=1\text{ or }\cos\theta.
\]
On \(|\cos\theta|\ge1/2\) the phase has second derivative of constant sign and magnitude at least \(r/2\) on each piece. Its sublevel \(|\phi'|\le\sqrt r\) has length at most \(4/\sqrt r\). Integration by parts on the remaining monotone-derivative intervals costs \(O(r^{-1/2})\). On the arcs \(|\cos\theta|<1/2\) one has \(|\phi'|\ge(\sqrt3/2-1/2)r\) and can again split at the finitely many derivative turning points. The smooth factors have bounded total variation. Consequently the contribution from each of these orders to the integrated interference is \(O(|b_n|)\), including the factor \(r\) and the Hankel function or its derivative. Summing gives \(Cm\). Above \(r/2\), bound the arc integral absolutely and use the same exponential Hankel tail with its derivative factor. This costs at most \(C(1+S)\sqrt r\,2^{-r/4}\). Together the angular and mean bounds prove (2). Choosing \(T=4t\) proves (1).

## Which improvement is blocked by the coefficient information?

The linear-in-\(m\) bound for stream displacement cannot be replaced by \(o(m)\) using just optical equality, the angular coefficient norm, reciprocity and the factorial tail in the preceding proof. For \(m\) divisible by four take a circular scattering operator with diagonal multipliers \(s_{|n|}=e^{-i|n|\pi/2}\) for \(1\le |n|\le m\), and one otherwise. This is unitary and reciprocal, since its angular kernel is even. For the prescribed plane, \(b_n=i^{|n|}(s_{|n|}-1)/2\), with \(\sum|b_n|^2=m\), exact optical equality order by order, and zero tail beyond \(m\). Such an operator has no asserted realization by a sound-soft obstacle. If the earlier factorial estimates are required already above \(N=m/4\), use this same example supported only through the largest multiple of four below \(N\). The resulting lower bound still has order \(m\).

Put \(F_m(\theta)=\sum_{l=1}^m(e^{-il\pi/2}-1)\cos(l\theta)\). On the fixed arc \(I=[\pi/4,3\pi/4]\), the integrated excess stream increment tends, as \(r\to\infty\) at fixed \(m\), to \((2/\pi)\int_I |F_m|^2\). The ordinary outgoing Hankel asymptotic gives the squared scattered contribution, and integration by parts on this arc away from the stationary angles sends each incident cross term to zero. For \(|\theta-\pi/2|\le1/m\) one geometric sum in \(F_m\) has real part at least \(m/2\) before its factor \(1/2\), and the other three have modulus at most two each. Thus \(|F_m|\ge m/8\) for \(m\ge32\), and the limiting increment is at least \(m/(16\pi)\). A rational check on the whole arc exceeds \(2m/5\) at \(m=32,64,128,256\). [Exact arc check](202-stream-width.py)

At the particular native radius \(a=2.33\) there is a further obstruction to taking an arbitrarily thin near-disk strip directly from (2). For the actual native sound-soft disk its connected boundary has one stream height. The values of \(\Psi_A-y\) at its upper and lower boundary points therefore differ by \(2a\), also in the limit from \(r>a\). Any uniform centered error bound through that rim is at least \(a\). The stream estimate and the component-deletion argument restrict the remaining rival geometrically. A proof excluding a separate native zero wall or a rival inside the slab is still needed for unrestricted uniqueness.

```sh
python3 -IB scratchpad/unconditional-round/202-stream-width.py
```

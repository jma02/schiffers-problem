# Blocking the secondary complex radial sheets of the mixed-degree oval

Consider the real central oval of
$$
 P(z,w)=(zw)^5-0.1(z^{10}+w^{10})+a\,zw-(1+a)=0,\qquad
 10^4\le a\le10^5.
$$
For the fixed sector geometry with $a=10^4$, **no path on this zero curve starting on the real wall can reach any of its four secondary radial sheets, or an algebraic end at infinity, while both characteristic projections avoid the native material**. Throughout the accessible component both projected moduli are below $4.024$. These conclusions pertain to continuation in the product of physical exteriors. They do not determine the total field on the real wall.

The equal-width design uses radial endpoints $1.45$ and $21$, angular superellipse power $40$, and node-free geometric tests. On the radial bands $[1.86,2.085]$ and $[3.61,4.04]$, the passage center angles are $18^\circ$ and $90^\circ$ with nominal half-width at most $0.065$ radians. Elsewhere the passages can widen. At radius 18 the centers are $4.5^\circ$ and $85.5^\circ$, with nominal half-width $0.052$. [Fixed design and physical checks](mixed-degree-oval-with-two-driven-passages.md) · [Independent rational verifier](counterexample_mixed_oval_sheet_barrier.py)

## Finite tests for all algebraic sheets

Put $q=zw$, $Z=z^{10}$, $W=w^{10}$ and $\rho=(3/4)a^{1/4}$. At every point of the complex zero curve,
$$
 Z+W=10[q^5+aq-(1+a)],\qquad ZW=q^{10}.
$$
On $|q|=\rho$, let $L$ be the one of $Z,W$ of larger modulus and $S$ the other. Since $|S|\le\rho^5$, we have
$$
 \left|\frac{L}{10 a q}-1\right|
 \le (3/4)^4+(1+1/a)/\rho+(3/4)^4/10<0.482 .
$$
In particular $L$ is unambiguous, its argument differs from $\arg q$ by less than $0.504$ modulo $2\pi$, and
$$
 5.18\,a\rho<|L|<14.82\,a\rho .
$$
If $M=\max(|z|,|w|)$ and $m=\min(|z|,|w|)$, then $M^{10}=|L|$ and $m=\rho/M$. The inequalities yield the following strict ranges.

| Parameter | Smaller projected modulus $m$ | Larger projected modulus $M$ |
|---|---:|---:|
| $10^4\le a\le10^5$ | $(1.85,2.8)$ | $(3.6,5.5)$ |
| $a=10^4$ | $(1.864,2.071)$ | $(3.620,4.024)$ |

Let $\alpha=\arg z$, $\beta=\arg\bar w$ be the physical projection angles. For $L=Z$, $9\alpha+\beta=\arg(L/q)$ modulo $2\pi$. For $L=W$, $\alpha+9\beta=-\arg(L/q)$ modulo $2\pi$. If both projections lay in apertures of half-angle $0.12$ centered on $18^\circ$ or $90^\circ$, the corresponding weighted sum of the two center angles would be within $0.504+10(0.12)$ of zero. But every such center combination is at least $108^\circ$ from zero modulo $360^\circ$. These two inequalities are incompatible. This verifies a material hit on every point of the entire $|q|=\rho$ cross-section, including all choices of the tenth roots.

For the fixed design, the larger sector angular half-span is $144^\circ$. On either of its two specified radial bands, the defining sector level at every angle at least $0.12$ from both centers is bounded by
$$
 \max_r\left(\frac{|r-11.225|}{9.775}\right)^{40}
  +\left(\frac{144\pi/180-0.12}{144\pi/180-0.065}\right)^{40}.
$$
The verifier bounds the two levels by $0.584$ and $0.404$ respectively. The smaller sector gives a smaller angular ratio. Thus both projections cannot be free there. For other $a$ the larger projected ranges in the table give a sufficient conditional test; the fixed narrow bands are asserted here only at $a=10^4$.

A second geometry uses **different angular allowances at the smaller and larger projected moduli**. The coefficient nine in the angular sum belongs to the larger projection in both orderings. Take inner and outer radii $1.78$ and $21$ and power $80$. In $[1.86,2.085]$ use the centers $0^\circ,80^\circ$ with nominal half-width at most $0.44$, and in $[3.61,4.04]$ use $140^\circ/9,140^\circ/9+80^\circ$ with nominal half-width at most $0.11$. The larger sector half-span is $140^\circ$. The same rational level calculation proves actual half-widths below $0.49$ and $0.145$ on the respective bands. The center sum, with weight nine on the larger projection, equals $140^\circ$ or $220^\circ$ modulo $360^\circ$. Thus $0.504+0.49+9(0.145)=2.299<140\pi/180$ again gives a hit for every point on $|q|=7.5$. The far apertures at $18$ use the same $4.5^\circ,85.5^\circ$ centers and nominal half-width $0.052$ as before. No aperture bound is required in the gap between the two projected bands for this argument.

The central physical wall has $q$ near one. It cannot cross $|q|=\rho$ in the allowed product of exteriors. For $|q|\le\rho$, the inequalities
$$
 |Z+W|\le10(\rho^5+a\rho+a+1),\qquad
 \min(|Z|,|W|)\le\rho^5
$$
bound both projected moduli by $4.024$ at $a=10^4$; hence no end at infinity is accessible. Each connected owner has a point at radius 18, so the winding of either physical coordinate about every source on that owner is zero on every accessible loop. At radius 18 the surviving angular windows have half-width below $0.06$. The minimum distance between the centers and each of their nonidentity dihedral transforms is $9^\circ>0.12$ radians, excluding access through all real transformed-exterior overlaps as well.

## Which radial sheets the test blocks

In coangular coordinates $z=t\sqrt q,w=\sqrt q/t$, at $t=e^{i\theta}$ the equation is
$$
 h(\theta)q^5+a q-(1+a)=0,\qquad h=1-0.2\cos(10\theta)\in[0.8,1.2].
$$
There is one positive root $q_0$ and $|q_0-1|<0.05$. On $|q|=0.8a^{1/4}$ the linear term dominates the sum of the other terms, since after division by $a|q|$ the latter sum is at most $1.2(0.8)^4+(1+1/a)/(0.8a^{1/4})<1$. On $|q|=1.2a^{1/4}$ the quintic term dominates. Thus all four secondary roots $q_j$ satisfy
$$
 0.8a^{1/4}<|q_j|<1.2a^{1/4}.
$$
Every point of every secondary coangular closed curve is on the other side of the tested barrier. A compact-source field may have additional continuations past its physical material; the assertion here concerns paths that avoid the material.

In the physical bidisk of radius $1.8$, the mixed zero equation itself forces $|q-1|\le[1+1.2(1.8)^{10}]/a<0.044$, even if actual native material occupies part of that bidisk. Thus the small square-root chart is single-valued, with $1/1.85<|t|<1.85$. On this full $t$-annulus the equation has exactly one root in $|q-1|<0.05$ by Rouché: $a(q-1)$ dominates $\{1-0.1(t^{10}+t^{-10})\}q^5-1$ on the boundary. The central zeros in this bidisk are on a single embedded graph. The affine curve is smooth: at a singular point Euler's identity forces $q=5(1+a)/(4a)>0$ and the degree-ten part to equal $-a q/5$. But the difference of the two logarithmic partial derivatives forces $z^{10}=w^{10}=\pm q^5$, making that degree-ten part strictly positive. The real zero set has just the central oval by strict radial monotonicity.

## Why an accessible secondary copy would matter

The exclusion by [exact complex dilation](complex-dilation-of-a-homogeneous-resonant-oval.md) persists for angularly varying radial dilations with sufficient coercivity. Suppose $s(\theta)$ is a smooth periodic nonzero complex scale. If a common nontrivial holomorphic Helmholtz germ is defined on the complex radial image of the filled real oval and its trace vanishes on the scaled boundary, let $v$ be its pullback $x\mapsto s(\theta)x$. In the radial and angular orthonormal basis the Jacobian and coefficient matrix of the weak problem are
$$
 J=s^2,\qquad
 A=\begin{pmatrix}1+\mu^2&-\mu\\-\mu&1\end{pmatrix},\qquad \mu=s'/s .
$$
This follows by the complex chain rule and the divergence transformation $A=(\det D\Psi)D\Psi^{-1}D\Psi^{-T}$. It holds away from zero. Since $s,\mu$ are bounded and $s$ stays away from zero, the pullback has bounded gradient near zero and the puncture contributes no boundary term. If a fixed phase $\psi$ makes the Hermitian real part of $e^{i\psi}A$ uniformly positive and $\Re(e^{i\psi}J)<0$, the Dirichlet energy identity forces $v=0$. A holomorphic germ vanishing on this image then vanishes identically there: at any positive radius its real tangent frame has nonzero complex determinant and is totally real.

This explicit test holds for **each** secondary scale $s_j=(q_j/q_0)^{1/2}$. Put $d=(1+1/a)/q_j$, so $|d|\le 0.125013$ and $h q_j^4=-a(1-d)$. Each root is simple, and its argument stays within $0.126/4$ radians of one of the four odd multiples of $\pi/4$, as follows from the disk $|d|<\sin(0.126)$. The roots can be labeled by continuous branches over the real interval of $h$ and return under a full angular circuit. The ratio $q_j/q_0$ has a periodic square root. Moreover
$$
 \left|\frac{q_j'}{q_j}\right|
 \le \left|\frac{h'}h\right|\frac{1+|d|}{4-5|d|},
 \qquad
 \left|\frac{q_0'}{q_0}\right|\le \frac{2(1.05)^4}{a}.
$$
The real maximum of $|h'/h|$ is $2/\sqrt{1-0.2^2}<2.042$. These bounds give $|\mu|<0.341$. For $\psi=(\pi/3)\operatorname{sign}(\Im q_j)$, $\Re(e^{i\psi}J)<0$, while the eigenvalues of the Hermitian real part of $e^{i\psi}A$ are at least $\cos\psi-|\mu|-|\mu|^2>0.0436$ using the exact unrounded bound. Thus access to a *filled* secondary sheet with a common germ and zero boundary would provide a genuine spectral contradiction. The product barrier puts even its boundary beyond the accessible component. It does not establish equality of the scattered far fields.

Reproduce all displayed numerical inequalities with standard Python from the repository root.

~~~sh
python scratchpad/counterexample_mixed_oval_sheet_barrier.py
~~~

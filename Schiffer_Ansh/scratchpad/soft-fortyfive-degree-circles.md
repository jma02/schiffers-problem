# Distinct circular soft walls crossing at forty-five degrees distinguish a single traveling wave

At a transverse crossing of two genuine planar circular arcs of sound-soft candidates, let the acute unoriented angle be \(\pi/4\). If the local common exterior sector is accessible from infinity, the candidates have different far fields for every one traveling plane wave at every positive frequency. The smooth candidates may have arbitrary other boundary components. The proof constrains the real solution space of the two-circle Helmholtz germ to dimension at most one and uses the two independent real projections of the physical incident-plus-outgoing field, as in [the sixty-degree result](soft-sixty-degree-circles.md).

## 1. Only two symmetric arrangements survive the first compatibility

Use the same inverse Möbius chart \(F(w)=p_0+Aw/(1-bw)\) at the intersection, with original tangent rays \(0,\pi/4\). The leading harmonic order \(n\) of a nonzero Dirichlet germ is a positive multiple of four. At relative degree four the circular rays are exactly straight, so their angular deformations vanish identically. The [fourth-degree compatibility equation](planar-lenses.md), with cubic chart coefficient relative to \(A\) equal to \(b^2\), reduces to \(\Im(b^2e^{i\pi/2})=-\Im(b^2)\). This equation holds already for a single nonzero real germ, since its nonzero order-dependent prefactor multiplies this sole mismatch for straight rays. Thus \(\arg b=-\pi/8\pmod{\pi/2}\). In the rotated, scaled coordinate \(bw\), choose the signs of the two unoriented rays to put them at \(\pm\beta\) where \(\beta=p\pi/8\) with \(p=1\) or 3. The potential is again \(t|1-w|^{-4}\), \(t=k^2|A/b|^2>0\). Reflection in the real bisector preserves the equation and the two-ray condition. Project to the parity of the leading term to retain the same order, as before.

## 2. Exact next-resonance equation

Let \(x=n(n+8)\), and put \(s=\sqrt2\) for \(p=1\) and \(s=-\sqrt2\) for \(p=3\). The necessary relative-degree-eight condition is

\[
 Q_s(x,t)=(3-s)t^2-[(20+19s)x+196+299s]t
       +16[(2+s)x^2+(50+22s)x+312+105s]=0.
\]

Here is a reproducible exact certificate including why its finite arithmetic proves the identity for all orders. Write the relative-degree rows in the common-parity basis \(\sin((n+l)\theta-n\beta)\) indexed by angular offset \(l\). Begin with \(c_{0,0}=1\). For \(1\le j\le8\) compute

\[
 f_{j,l}=-t\sum_{h=0}^{j-2}\sum_{a=0}^h(a+1)(h-a+1)c_{j-2-h,l-2a+h},
 \qquad u_{j,l}=\frac{f_{j,l}}{(j-l)(2n+j+l)}.
\]

Absent coefficients are zero, and the particular coefficients occur only at \(|l|\le j-2\), \(l\equiv j\pmod2\). This is the polar Laplacian applied to the explicit potential expansion \(t(1-w)^{-2}(1-\bar w)^{-2}\). The boundary trace is proportional to \(H_j=\sum_l u_{j,l}S(l)\), where \(S(l)\) is a nonzero fixed parity-dependent multiple of \(\sin(l\beta)\). For \(j<8\) use \(c_{j,l}=u_{j,l}\), complemented by \(c_{j,j}=-H_j/S(j)\). At \(j=8\) one must have \(H_8=0\). Suitable scales take the even-mode sine relative to \(\sin(\pi/4)\) and the odd-mode sine relative to \(\sin(\pi/8)\); all the values are then in \(\mathbb Q(\sqrt2)\). In order \(l=0,\ldots,7\), the table for \(p=1\) is \((0,1,1,1+\sqrt2,\sqrt2,1+\sqrt2,1,1)\), with reversed sign on the next eight entries. For \(p=3\) use index \(3l\) in the same periodic table.

With \(D_7(n)=\prod_{i=1}^7(n+i)\) the recurrence gives exactly

\[
 D_7(n)H_8=-t n(n+4)Q_s(x,t)/16.
\]

To check by finite evaluation, each denominator factor containing \(n\) along a forcing path has the form \(n+(j+l)/2\). If a term at \((j,l)\) comes from \((i,m)\) through potential degree \(h\) and offset \(2a-h\), then \((j+l)/2=(i+m)/2+1+a\). A harmonic boundary adjustment can only increase the bookkeeping index from \((j+l)/2\) to \(j\) without adding an \(n\)-denominator. Indices of actual denominator factors thus increase strictly down any path, and belong to \(1,\ldots,7\). The product \(D_7\) clears all denominators. Its resulting polynomial in \(n\) has degree at most seven, and the dependence on \(t\) has degree at most four because each use of a potential costs at least two degrees. In comparison the right side has degree at most six in \(n\) and degree three in \(t\). The [exact recurrence certificate](circle_bisector_resonance.py) checks both sides on the grid \(n=0,\ldots,8\) and \(t=0,\ldots,4\) for both \(p\)'s, using rational pairs for \(a+b\sqrt2\). Polynomial interpolation therefore verifies the identity identically. Evaluation at nonphysical trial \(n\)'s is legitimate in this formal recurrence with the stated denominators.

**What worked.** Projection to the forced parity removes the free coefficient at relative degree four. Only explicit finite arithmetic remains through degree eight.

## 3. A Galois conjugate excludes two different orders

For \(s=-\sqrt2\) the constant, quadratic and linear coefficients of \(Q_s(x,t)\) are positive whenever \(x\ge48\), the minimum here. Hence there is no surviving positive \(t\) and no nonzero real local germ in that arrangement.

For \(s=\sqrt2\), if two distinct admissible orders gave \(x\ne y\) at the same \(t\), subtracting their equations would give

\[
 t=\frac{16[(2+s)(x+y)+50+22s]}{20+19s}\in\mathbb Q(\sqrt2).
\]

The conjugate of \(t\) would be a real root of \(Q_{-\sqrt2}(x,\cdot)\). Its discriminant is

\[
 (866-696\sqrt2)x^2+(23780-18384\sqrt2)x+170754-117016\sqrt2.
\]

This is negative for \(x\ge48\): using \(\sqrt2>7/5\), the first two coefficients are below \(-108,-1957\), and the last is below 7000. Thus the conjugate has no real root at all. This contradiction leaves at most one possible real vanishing order at fixed \(t\), so the real analytic germ space has dimension at most one. The two independent real components of a traveling-wave scattering field rule out the collision.

**What worked.** The quadratic condition can have two different positive roots as its order varies, so monotonicity of just one root would not suffice. The conjugate discriminant rules out any two orders sharing a root. **Where it stops.** Higher angular denominators lead to different obstruction polynomials. No zero-free claim for every local real germ in the \(p=1\) arrangement is made here.

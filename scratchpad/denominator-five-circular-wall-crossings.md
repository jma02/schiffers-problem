# Circular soft walls crossing at 36 or 72 degrees distinguish every single plane wave

Let two planar sound-soft obstacles have connected physical exteriors and an exposed transverse intersection of two genuine circular boundary arcs. The two arcs may have any finite positive radii. If the acute angle between their tangent lines is either \(\pi/5\) or \(2\pi/5\), their complex far fields differ for every prescribed incident plane wave at every positive wavenumber. Exposure means the common exterior sector at the crossing belongs to the unbounded joint exterior. The rest of either boundary may be any admissible \(C^2\) wall.

This extends the local circular-arc exclusions at denominators two, three and four. At denominator five, the first resonant equation depends on the frequency as well as the relative orientation. Comparing two orders would force a negative squared wavenumber in every nonsymmetric arrangement. In the remaining geometries a finite-field computation excludes two orders at any common parameter. [Orthogonal circles](../Schiffer_Ansh/scratchpad/orthogonal-crossings.md) · [Sixty-degree circles](../Schiffer_Ansh/scratchpad/soft-sixty-degree-circles.md) · [Forty-five-degree circles](../Schiffer_Ansh/scratchpad/soft-fortyfive-degree-circles.md)

## The asymmetric orientations

Suppose the far fields agree. Rellich's lemma and unique continuation identify the fields on the unbounded joint exterior. The first exterior field extends across its own local analytic circle arc by analytic boundary regularity for the homogeneous Dirichlet problem. This germ vanishes on the part of the second arc bounding the common sector by exterior equality and continuity. The analytic identity on that arc extends through the crossing. Its real and imaginary components are independent over the reals. A dependence propagates to the connected physical exterior and contradicts the nondecaying traveling incident wave along its axis, where the scattered field decays.

Label the two intersections of the *supporting* circles \(p_0,p_1\), with the observed crossing at \(p_0\). A Möbius change sending these to zero and infinity straightens both circles. By choosing the signs of the straight rays, the orientation of the coordinate and its length scale, the rays have arguments \(\pm\beta\), where \(\beta=p\pi/10\), with \(p=1\) for acute angle \(\pi/5\) and \(p=3\) for acute angle \(2\pi/5\). Its inverse has the form
\[
 F(w)=p_0+\frac{Aw}{1-bw},\qquad |b|=1,\quad |A|=|p_0-p_1|.
\]
The Helmholtz equation becomes \(\Delta U+t|1-bw|^{-4}U=0\), where \(t=k^2|p_0-p_1|^2>0\). The leading harmonic of each real germ has order \(n\in5\mathbb N\) and belongs to the one-dimensional span of \(r^n\sin(n(\theta+\beta))\). The two independent real phases therefore yield distinct orders, after canceling a leading term if needed.

Write the degree-\(n+j\) angular row as
\[
 \Im\left(e^{in(\theta+\beta)}\sum_l c_{j,l}e^{il\theta}\right),\qquad c_{0,0}=1.
\]
The potential coefficient at radial degree \(h\) and offset \(2a-h\) equals \(t(a+1)(h-a+1)b^{2a-h}\), for \(0\le a\le h\). At a new order \(j\), negate the potential times the preceding rows and divide each forcing coefficient by \((j-l)(2n+j+l)\) for a particular row. The free coefficient at offset \(j\) cancels the two ray values for \(j<5\). These are elementary two-by-two real solves since \(\sin(2j\beta)\ne0\). The first row vanishes. The only nonzero earlier coefficients needed at \(j=5\) are
\[
\begin{aligned}
 c_{2,0}&=-t/[4(n+1)],\\
 c_{3,1}&=-tb/[2(n+2)], & c_{3,-1}&=-t\bar b/[4(n+1)],\\
 c_{3,3}&=\frac{tn}{4(n+1)(n+2)}
 \left(\Re b\,\frac{\sin\beta}{\sin3\beta}
       +i\Im b\,\frac{\cos\beta}{\cos3\beta}\right).
\end{aligned}
\]

At \(j=5\) divide each angular boundary value by its real carrier \(e^{in(\theta+\beta)}=\pm1\). The half-sum of the two resulting equations removes the homogeneous coefficient because \(\cos(5\beta)=0\). For the particular row it is \(\sum_l\Im(c_{5,l}^{\rm part})\cos(l\beta)\). Writing \(D_h(n)=\prod_{i=1}^h(n+i)\), substitution of the rows above gives this half-sum as
\[
 \frac{tn}{16D_4(n)}
 \left\{\Im b\,\cos\beta\,[t-4(n+1)(n+4)]
        -12(n+2)(n+3)\Im(b^3)\cos(3\beta)\right\}.
\]
For example the degree-three part of the potential contributes the two pairs of frequencies \(\pm3\) and \(\pm1\), with positive-frequency coefficients \(4tb^3,6tb\). The remaining forcing comes from the degree-one potential times row two, and from the constant potential times row three. The expression also agrees with the repository's independent two-ray initial-value quadrature for both angles, three asymmetric orientations and three orders. [Angular quadrature](../Schiffer_Ansh/scratchpad/lens_resonance_test.py)

If \(\Im b\ne0\), put \(R=\Im(b^3)\cos(3\beta)/(\Im b\cos\beta)\). Vanishing of the half-sum requires
\[
 t=4\big[(3R+1)n(n+5)+18R+4\big].
\]
Two different positive orders force \(R=-1/3\), hence \(t=-8\), a contradiction. Consequently \(b\) is real. Changing the sign of the coordinate if needed gives \(b=1\), preserving the unoriented lines. Their equation has reflection symmetry about the real axis.

## A cubic for the remaining orientations

At any order \(n\) retain the even or odd part of the real solution under complex conjugation that contains its leading term. This preserves the two zero traces and the order. Write the angular rows in the resulting parity as real combinations of \(\sin((n+l)\theta+n\beta)\). After division by the carrier sign the upper ray value of this function is \(\sin(l\beta)\). The lower trace follows by parity. Rescaling all sines of a given parity by the same nonzero constant has no effect on the subtraction at that order.

Put \(s=\sqrt5\), \(g=(1+s)/2\). For \(p=1\), use weights \(W(l)\) with period 20 and \(W(l+10)=-W(l)\). Their first ten values in increasing order from zero are
\[
        0,\ 1,\ 1,\ 1+g,\ g,\ 2g,\ g,\ 1+g,\ 1,\ 1 .
\]
These are \(\sin(l\pi/10)\) divided by \(\sin(\pi/10)\) for odd \(l\) and by \(\sin(\pi/5)\) for even \(l\). For the second angle use \(W(pl)\). From row \(c_{0,0}=1\) compute the particular row and its upper trace as
\[
 u_{j,l}=\frac{-t}{(j-l)(2n+j+l)}
       \sum_{h=0}^{j-2}\sum_{a=0}^h(a+1)(h-a+1)c_{j-2-h,l-2a+h},
 \qquad H_j=\sum_l W(pl)u_{j,l}.
\]
Missing indices vanish. Use \(|l|\le j-2\), \(l\equiv j\pmod2\) for particular rows. For \(j<10\) retain these entries and set \(c_{j,j}=-H_j/W(pj)\). At \(j=10\) the trace requires \(H_{10}=0\).

Set \(x=n(n+10)\). For \(p=1\) the resulting identity is
\[
 128D_9(n)H_{10}=tn(n+5)P_s(x,t),
\]
where
\[
\begin{aligned}
 P_s(x,t)={}&2s t^3-[(229+57s)x+4681+1309s]t^2\\
 &+[(840+584s)x^2+(29984+24144s)x+255096+242664s]t\\
 &-(480+160s)x^3-(26880+8320s)x^2\\
 &-(491040+134880s)x-2914560-656640s.
\end{aligned}
\]
For \(p=3\) replace \(P_s\) by \(gP_{-s}\). Indeed \(W(3l)\) equals the Galois conjugate of \(W(l)\) times \(g\) for even \(l\) and \(g^2\) for odd \(l\). These factors cancel in each boundary correction and leave the factor \(g\) in the final even trace.

The displayed polynomial identity was checked over \(\mathbb Q(\sqrt5)\) at each of \(0\le n\le9,\ 0\le t\le5\) for each \(p\), using the stated recurrence. This finite grid also proves it identically. Each forcing step from \((i,m)\) to \((j,l)\) increases \((i+m)/2\) to \((j+l)/2=(i+m)/2+1+a\), and contributes at most that single denominator factor \(n+(j+l)/2\). A boundary correction shifts the bookkeeping index up to \(j\) without a further factor. All denominator factors on a path to the final particular row are distinct with indices between 1 and 9. Thus \(D_9H_{10}\) is a polynomial of degree at most nine in \(n\) and at most five in \(t\). The grid avoids all the recurrence poles. Trial values of \(n\) outside \(5\mathbb N\) here evaluate the algebraic recurrence only.

## A modular test for all distinct orders

Suppose \(n,m\in5\mathbb N\) are different orders at the same \(t\), and write \(x=n(n+10),y=m(m+10)\). These are different integers. Along with \(P_s(x,t)\) the polynomial
\[
 B_s(x,y,t)=\frac{P_s(x,t)-P_s(y,t)}{x-y}
\]
must vanish. The division is exact in \(\mathbb Z[s,x,y,t]\), and the resultant of \(P_s(x,T),B_s(x,y,T)\) with respect to \(T\) must be zero in \(\mathbb Z[\sqrt5]\). This argument treats \(t\) as a complex root and imposes no integrality assumption on it.

Reduce the coefficients into \(\mathbb F_{11}\) by sending \(s\) to 7, a square root of 5 modulo 11. The reduced polynomial is
\[
 3T^3+(-x+5)T^2+(2x+1)T-5x^3-2x^2+3x+2 .
\]
All integer values of \(n(n+10)\) reduce to one of \(0,1,2,6,8,9\). The reduced resultant of this polynomial and its formal divided difference is given below. When the two residues agree, evaluate the divided difference by the \(x\) derivative. The respective leading coefficients in \(T\) are 3 and \(-1\), so the Sylvester determinant commutes with every specialization here.

| \(x\) against \(y\) | 0 | 1 | 2 | 6 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 3 | 7 | 7 | 10 | 1 | 10 |
| 1 | 7 | 8 | 8 | 3 | 3 | 9 |
| 2 | 7 | 8 | 7 | 10 | 6 | 6 |
| 6 | 10 | 3 | 10 | 8 | 3 | 10 |
| 8 | 1 | 3 | 6 | 3 | 5 | 3 |
| 9 | 10 | 9 | 6 | 10 | 3 | 3 |

Every residue pair has nonzero resultant, contradicting the required common pair of orders. For \(P_{-s}\), use the conjugate coefficient homomorphism \(s\mapsto4=-7\pmod{11}\). It gives the identical table.

The proof only uses the native physical exterior fields and the continuation across one regular circular arc in a neighborhood of the exposed crossing. It gives no condition on a hidden intersection or on a pair of disjoint nested walls. Higher angular denominators have different resonance equations.

## Reproducing the arithmetic

The exact checker evaluates both first-resonance orientations at 108 parameter choices, both symmetric cubic identities on the full 120-point interpolation grid, and all 36 entries of the modular resultant table. Run `python scratchpad/circular_wall_resonance_check.py` from the repository root with SymPy installed. [Exact recurrence and resultant checker](circular_wall_resonance_check.py)

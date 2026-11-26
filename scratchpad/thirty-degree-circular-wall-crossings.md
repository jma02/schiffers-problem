# Thirty-degree circular soft-wall crossings

Two exposed genuine circular arcs of planar sound-soft obstacles crossing at acute angle \(\pi/6\) distinguish every prescribed single traveling plane wave, at every positive wavenumber. Both circles may have arbitrary radii, and only their local arcs have to be circular. Assume connected physical exteriors and that the crossing's common exterior sector meets the unbounded common exterior. The same hypotheses and local continuation argument apply as in the [denominator-five result](denominator-five-circular-wall-crossings.md).

As there, equality of far fields yields a single analytic Helmholtz germ vanishing on both arcs. Its real and imaginary parts are independent by continuation in the native physical exterior to the traveling wave. A Möbius chart with inverse \(F(w)=p_0+Aw/(1-bw)\), where \(|b|=1\), sends the two arcs to straight lines. Choose them at angles \(\pm\beta\), with \(\beta=\pi/12\), and write \(t=k^2|A|^2>0\). The transformed potential is \(t|1-bw|^{-4}\). The leading sine harmonics have orders in \(6\mathbb N\), with one-dimensional leading space at each order. Thus two unequal orders \(n,m\) must occur.

## The first resonance forces a symmetric arrangement

Write \(s=\sqrt3\), \(b=u+iv\), \(D_j(n)=\prod_{h=1}^j(n+h)\). For a solution of order \(n\), write its angular row of relative degree \(j\) as \(\Im[e^{in(\theta+\beta)}\sum_l c_{j,l} e^{il\theta}]\), starting at \(c_{0,0}=1\). The particular row \(d_{j,l}\) is obtained by multiplying previous rows by the negative potential and dividing by \((j-l)(2n+j+l)\) at each offset. In the potential at degree \(h\), offset \(2a-h\) has coefficient \(t(a+1)(h-a+1)b^a\bar b^{h-a}\). For \(j<6\) complete the particular row with
\[
 \Re c_{j,j}=-\frac{\sum_l\Re(d_{j,l})\sin(l\beta)}{\sin(j\beta)},\qquad
 \Im c_{j,j}=-\frac{\sum_l\Im(d_{j,l})\cos(l\beta)}{\cos(j\beta)} .
\]
These equations are the difference and sum of the two ray traces after division by the respective leading carrier sign. At \(j=6\), \(\cos(6\beta)=0\), so the particular half-sum \(H=\sum_l\Im(d_{6,l})\cos(l\beta)\) must vanish.

With \(X=n(n+6)\), the recurrence gives
\[
\begin{split}
 D_5(n)H={}&n(n+3)tuv\left\{
 [- (2+s/2)X-16-5s/2]u^2\right.\\[-2pt]
 &\qquad\qquad\qquad\quad\left.
 +[(2-s/2)X+16-5s/2]v^2+st/4\right\}.
\end{split}
\]
One finite check of this identity uses \(0\le n\le6\), \(t=1,2,7\), and \((u,v)=(1,1),(1,2),(2,-1)\). All 63 evaluations agree in \(\mathbb Q(s)\). The recurrence itself allows these evaluations off the normalization circle. To check that this suffices, \(D_5H\) has degree at most five in \(n\) by the strictly increasing denominator indices in the linked recurrence. For each use of the potential at relative degree \(h+2\) it gains one power of \(t\) and degree \(h\) in \((u,v)\). Conjugating \(b\) conjugates every row by the displayed real boundary solves, so the half-sum is odd in \(v\). It must have the form \(tuv(Cu^2+Ev^2+Lt)\), since the only candidate even-degree homogeneous rows in \((u,v)\) are of degrees four, two and zero. The sampled geometries and parameters determine these three coefficients.

If \(uv\ne0\), subtract the two equations from the distinct orders. This gives \(2(v^2-u^2)=s(u^2+v^2)/2\). Substitution back gives \(t=-6(u^2+v^2)\), impossible. Therefore \(b\) is real or purely imaginary. Rotate the coordinate so the potential becomes \(t|1-w|^{-4}\). The available symmetric rays then have angles \(\pm p\pi/12\), with \(p=1\) or 5. Reversing a ray on its straight line is permitted because both traces are analytic germs across the crossing.

## The second resonance and its arithmetic certificate

In the symmetric coordinate, project each real solution onto the reflection parity of its leading harmonic. Compute the real parity recurrence in the [denominator-five calculation](denominator-five-circular-wall-crossings.md), with final row 12, weights \(W(pl)\), and no phase factor on the potential. Here \(W\) has period 24, satisfies \(W(l+12)=-W(l)\), and its first twelve entries are
\[
 0,\ 1,\ 1,\ 1+s,\ s,\ 2+s,\ 2,\ 2+s,\ s,\ 1+s,\ 1,\ 1 .
\]
At \(j<12\), the free harmonic cancels the upper trace \(H_j\) by coefficient \(-H_j/W(pj)\). The lower trace follows by parity. At \(j=12\), the particular upper trace must vanish.

Set \(x=n(n+12)\), and define \(P_s=1536\sum_{j=0}^4 A_j(x)t^j\). The following table gives the coefficients of \(d_j A_j(x)\) in *descending* powers of \(x\). An entry \((a,b)\) means \(a+bs\).

| \(j\) | \(d_j\) | Coefficients |
|---:|---:|---|
| 0 | 1 | \((-6,-3),(-624,-303),(-23730,-11013),(-390312,-167853),(-2346240,-873180)\) |
| 1 | 48 | \((1545,940),(124266,78156),(3194229,2134932),(25491768,19321172)\) |
| 2 | 32 | \((-544,-268),(-33473,-14642),(-533475,-177222)\) |
| 3 | 256 | \((175,177),(2045,7555)\) |
| 4 | 512 | \((-18,7)\) |

For \(p=1\) the identity is \(1536D_{11}(n)H_{12}=tn(n+6)P_s(x,t)\). For \(p=5\) replace \(s\) by \(-s\) on the right. In fact \(W(5l)\) is the conjugate of \(W(l)\) for even \(l\) and \(2+s\) times its conjugate for odd \(l\). The common factor cancels in each boundary correction. The identity for both angles was verified by exact recurrence at all \(0\le n\le11,0\le t\le6\). Multiplication by \(D_{11}\) gives degree at most eleven in \(n\) and six in \(t\), so those 168 checks establish the identities. The increasing-index argument is identical to the denominator-five case.

Suppose two different orders occur. Then \(x=n(n+12)\), \(y=m(m+12)\) are distinct integers and the two polynomials \(P_s(x,T)\) and \((P_s(x,T)-P_s(y,T))/(x-y)\) have the common root \(t\). Their resultant with respect to \(T\) must vanish. Use the two coefficient homomorphisms into \(\mathbb F_{11}\) that send \(s=\sqrt3\) to 5 and 6 respectively. A zero algebraic-integer resultant has zero image under both maps for the same pair \((x,y)\).

In order of the two roots the reduced polynomials are
\[
\begin{aligned}
 P_5={}&-4T^4+2xT^3+(-x^2+2x+3)T^2
       +(3x^3-4x^2-x-4)T-4x^4-2x^3-3x^2-x+2,\\
 P_6={}&-5T^4+(-3x-1)T^3+(5x^2-2x-1)T^2
       +(-2x^3-5x^2+2x+5)T-3x^4+5x^2+4x+2 .
\end{aligned}
\]
All possible residues of \(x,y\) belong to \(\{0,1,2,6,8,9\}\). Take the resultant with the formal divided difference as above, using the \(x\) derivative at equal residues. In each map the degrees in \(T\) are always four and three. Exhausting the 36 ordered residue pairs gives the following complete zero sets.

| Coefficient homomorphism | Residue pairs with zero resultant |
|---|---|
| \(s\mapsto5\) | \((0,9),(2,6),(6,2),(9,0)\) |
| \(s\mapsto6\) | \((1,9),(8,8),(8,9),(9,1),(9,8)\) |

These sets are disjoint. Conjugating the polynomial exchanges the two maps and gives the same conclusion for the second angle. Hence no two distinct real phase orders are possible, contradicting a single traveling-wave collision. This argument addresses the local circular crossing and requires no continuation around an entire supporting circle.

## Reproducing the arithmetic

The exact checker evaluates the first-resonance formula at all 63 sample points, both symmetric quartic identities on the full 168-point interpolation grid, and all 72 modular resultants under the two reductions. Run `python scratchpad/circular_wall_resonance_check.py` from the repository root with SymPy installed. [Exact recurrence and resultant checker](circular_wall_resonance_check.py)

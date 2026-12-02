# Four separated accessible wall points for the same measured field

Suppose a planar sound-soft obstacle fits in the closed disk of radius \(2.365/k\), with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls. Scale to \(k=1\), put the center at zero, and take the incident direction as the positive \(x\)-axis. For an unequal matching obstacle, its wall must have the following points accessible by outward radial rays.

* In **each** open half-plane \(y>0\) and \(y<0\), there is a wall point at radius strictly greater than \(2.80\).
* In each half-plane there are two wall points at radii \(r>19/8\) and heights \(|y|>1/16\) whose polar angles differ by more than \(\arctan(1/17)\). All four points have pairwise distances greater than \(1/8\).
* The set of such exterior wall directions with \(r>19/8\) has angular measure greater than \(1/300\) radians in each half-plane. With the additional clearance \(|y|>1/16\), its measure still exceeds \(1/500\) radians in each half-plane.

At every point selected here, the same measured pressure \(U\) and its tangential derivative vanish. For a data test, keep the directions of points in the [enclosing polygon](214-list-two.md) satisfying \(U=0\) and \(\det D(\Re U,\Im U)=0\) with the given spatial bounds. An unequal rival requires these directions to meet *each* of the stated size and spread conditions. For example, data whose possible wall directions above \(y=1/16\), beyond \(19/8\), fit in an interval of angular diameter \(\arctan(1/17)\) uniquely determine the native obstacle. The field on the entire test region is determined by its outgoing expansion, since \(19/8>2.365\). The [stronger native-radius enclosure](220-list-two.md) retains the same polygon. The upper and lower regions are fixed relative to incidence, independently of the native shape or wave symmetry.

## From a chamber to an accessible wall

Write \(P\) for the open radius-2.36 polygon and \(O\) for the unbounded common exterior. An unequal rival protrudes from the native obstacle and supplies a bounded native complex-nonzero chamber \(C\subset P\setminus O\). Its real and imaginary physical quadratures give two independent Dirichlet eigenfunctions at one. A positive ground state below one gives a three-dimensional subspace \(V\subset H^1_0(C)\) of Rayleigh quotient at most one. This holds for both nested and crossing candidates. [Chamber placement](201-last-component.md) · [Counting at 2.36](214-list-two.md)

From any point of \(C\) outside the native disk, follow the radial ray outwards and take its **last** point outside \(O\). This exists because the joint exterior contains the exterior of \(P\). The last point belongs to \(\partial O\) and is outside native material. It must lie on the rival wall. Its local fluid side meets \(O\) along the outgoing ray, so the native pressure vanishes along the wall patch by equality of the exterior fields and continuity. On an upper radial ray both radius and positive height increase. Reflection gives the corresponding lower statement.

Let \(S(R,t,W)\) denote the interior of the union of the closed disk \(B_R\), the portion of \(\overline P\) with \(y\le t\), and the portion of \(\overline P\) in a closed upper angular interval \(W\). Omit the last portion when \(W\) is empty. If the directions of \(C\cap\{r>R,\ y>t\}\) lie in \(W\), the whole open chamber lies in \(S(R,t,W)\), which must therefore have at least three Dirichlet eigenvalues through one. For \(R=2.80,t=0,W=\varnothing\) the exact upper count is two on 13,558 cells of width \(1/14\). Applying this first to \(C\) and then to its geometric reflection proves the two excursions beyond 2.80.

## Covering the possible directions of a narrow excursion

Define a list of 129 counterclockwise rays \(v_j\) in the upper half-plane by concatenating
\[
 (32,i),\quad i=0,\ldots,31;\qquad
 (i,32),\quad i=32,\ldots,-31;\qquad
 (-32,i),\quad i=32,\ldots,0 .
\]
For each window from \(v_j\) to \(v_l\) in the table, the [integer verifier](218-wall-directions.py) bounds the count on \(S(19/8,1/16,W)\) by two, at mesh \(1/10\).

| Window \((j,l)\) | Cells | Window \((j,l)\) | Cells | Window \((j,l)\) | Cells |
|---|---:|---|---:|---|---:|
| \((0,3)\) | 6,891 | \((14,40)\) | 7,736 | \((94,120)\) | 7,338 |
| \((1,6)\) | 7,149 | \((34,67)\) | 7,590 | \((116,125)\) | 7,045 |
| \((4,18)\) | 7,912 | \((62,100)\) | 7,499 | \((123,128)\) | 6,874 |

Listed by increasing left endpoint, successive windows overlap by more than \(\alpha=\arctan(1/17)\), as checked by integer cross and dot products. They start at zero and end at \(\pi\), so every angular interval of length at most \(\alpha\) is contained in a verified window. The chamber's upper excursion consequently contains two directions separated by more than \(\alpha\). Reflecting gives two lower directions. The same-half wall points are separated by more than \(2(19/8)\sin(\alpha/2)>(19/8)/\sqrt{290}>1/8\). The opposite-half points have vertical separation greater than \(1/8\).

## A lower bound on the angular measure in each half-plane

The separate upper count on \((101/100)S(251/100,3/20,\varnothing)\) is two on 6,850 cells. Hence the third Dirichlet eigenvalue of the unscaled set \(S'\) exceeds \(\lambda=(101/100)^2\). Set \(R=19/8\) and \(t=0\) or \(1/16\). Let \(G=C\cap\{r>R,\ y>t\}\), \(I\) its angular projection, and
\[
 \delta=\min(251/100-R,\,3/20-t),\qquad
 \chi=\left(1-\delta^{-1}\min\{(r-R)_+,(y-t)_+\}\right)_+ .
\]
This cutoff equals one off the gate, satisfies \(|\nabla\chi|\le1/\delta\), and \(\chi w\in H^1_0(S')\) for \(w\in V\) extended by zero. For the trace statement first truncate the cutoff to \((\chi-\epsilon)_+\), then approximate \(w\) by compactly supported smooth functions in \(P\).

Choose a normalized \(w\in V\) with \(\chi w\) orthogonal to the first two Dirichlet modes in \(S'\). Write \(H=-\Delta_C^D\), \(m=\int_G|w|^2\), and \(z=\|\chi w\|_2^2\ge1-m\). The chamber eigenbasis gives \(\|Hw\|_2\le1\). Testing on \(\chi^2w\) gives
\[
 \lambda z\ \le\ \|\nabla(\chi w)\|_2^2
 =\langle Hw,\chi^2w\rangle+\int |w|^2|\nabla\chi|^2
 \le \sqrt z+m/\delta^2\le(1+z)/2+m/\delta^2 .
\]
It follows that \(m\ge(\lambda-1)/(\delta^{-2}+\lambda-1/2)\).

If \(|I|\ge1\) radian the measure bounds already hold. Otherwise, for almost every \(r>R\), restrict the angular slice of \(w\) to the upper arc \(r\sin\theta>t\). This arc has length greater than one radian. The continuous slice is nonzero on intervals of total length at most \(|I|\), by zero extension and Fubini. Each interval has at least one zero endpoint in the arc. The one-end Dirichlet interval Poincaré inequality thus bounds its angular squared norm by \((2|I|/\pi)^2\) times its angular derivative energy. All points of \(P\) have radius below \(M=35/4\), by the exact vertex check. Integrating in polar coordinates gives
\[
 m\le (2M|I|/\pi)^2\|\nabla w\|_2^2\le (2M|I|/\pi)^2 .
\]
The two inequalities yield \(|I|>1/300\) at \(t=0\) and \(|I|>1/500\) at \(t=1/16\). The verifier checks both roundings using \(\pi>3.14\). Each direction in \(I\) yields an accessible wall point under the same strict bounds. The cutoff argument uses the three-dimensional chamber space and imposes this angular occupation on the actual chamber, without positing an individual physical quadrature as its ground state.

## Numerical scope and a spectral limitation

For each upper count the program encloses the relevant set using horizontal substrips and outward-rounded half-plane and disk chords. It merges the intervals before computing the area and first moments. The resulting tent integrals bound the continuous Dirichlet count by the established weighted grid and integer residual comparison. For the dilation check the moments are invariant in grid-cell coordinates and the proof uses the dilated cell width. [Cut-cell inequality](178-cut-cells.md) · [Disk strip construction](199-rival-radius.md)

At \(R=2.80\), a coarser mesh of width \(1/12\) gave an inconclusive upper count of three. At \(R=3,\ t=0,\ W=\varnothing\) there really are **three eigenvalues below \(999/1000\)**. Keeping only whole squares of width \(1/16\) contained in one of the two convex pieces supplies 34,830 inscribed triangles. The optional check builds three affine trial functions and verifies negativity of their stiffness-minus-threshold-mass matrix by integer row bounds. The large-radius half-plane test therefore cannot reach three using only the number of chamber modes. None of these necessary conditions proves unconditional uniqueness at native radius 2.36. [Trial-space proof](207-inner-modes.md)

~~~sh
python3 -IB scratchpad/unconditional-round/218-wall-directions.py --jobs 5
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/218-wall-directions.py --limitation
~~~

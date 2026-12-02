# Where the longer axial enclosure permits additional height

Extend the joined rear and forward curve \(Z\) to the 2.29 forward cap \(49295/8192=x_R+5/16\), keep the original rear cap \(-37635/8192\), and clip by \(W=(69/64)Q\). The following allowances \(h(x)\) preserve an upper bound of two Dirichlet eigenvalues through one throughout
\[
                 |y|<Z(x)+h(x).
\]
Each row defines a separate enclosure. The interval gives its total added height. Any smoother comparison lying inside the same enclosure inherits its count. The underlying polygon and axial slab must also enclose the physical obstacles at the reporting radius under consideration. [Joined curve](281-joined-spectrum.md) · [Axial endpoints](278-axial-caps.md)

| Height on the rest of the slab | Interval and total height there | Mesh | Upper cells | Even, odd count bounds |
|---:|---|---:|---:|---:|
| \(1/256\) | \([1,3]\) at \(1/64\) | \(1/32\) | 30,343 | \([2,0]\) |
| 0 | \([3/2,11/4]\) at \(1/32\) | \(1/32\) | 30,320 | \([2,0]\) |
| \(1/192\) | \([7/4,5/2]\) at \(1/32\) | \(1/32\) | 30,359 | \([2,0]\) |
| \(1/128\) | \([-7/4,1]\) at 0 and \([1,5]\) at \(1/64\) | \(1/32\) | 30,377 | \([2,0]\) |
| \(1/128\) | \([7/4,5/2]\) at \(1/64\) | \(1/64\) | 120,932 | \([2,0]\) |

The fourth row also contains the simpler enlargement by \(1/64\) on \([1,5]\) with zero elsewhere. An independent check of that smaller enclosure gave \([2,0]\) on 30,344 cells. Extending the raised region to \([1,3]\) while keeping \(1/128\) everywhere else gave a bound of \([2,1]\) on 30,377 cells at mesh \(1/32\). That calculation leaves the actual odd count open.

For each height level, take the upper tangents to \(Z\) and lift them by that level, reflecting the result in the incidence axis. Concavity puts the curve below every such tangent. The tangents include all panel ends and the intervening multiples of \(1/8\) in the coarse cases. The final row adds tangents at multiples of \(1/32\).

Every change of height occurs on a vertical grid line. Use the polygon for the relevant height in each column and retain all cross-column couplings in the square-average energy matrix. This gives the same comparison for any smooth curve lying below the stated allowances and avoids imposing artificial boundary conditions at the joins. The value assigned to a jump line itself does not affect any cell integral. [Piecewise cut-cell argument](252-local-spectral-room.md)

The verifier computes exact areas and first moments. In each column, let \(T\) be the least of the maximum ordinates of its supporting affine upper bounds. A row whose minimum in that column exceeds \(T\) can be discarded there. The remaining half-planes give each boundary cell's moments by the original rational clipping routine. For the uniform \(1/64\) lift at mesh \(1/32\), direct comparison with the original full polygon algorithm reproduced all 30,444 moment triples exactly. The same rigorously rounded Dirichlet matrices apply to the assembled cells. The coarse rows use integer inertia. For the fine row, the even count follows from containment in the fixed polygon \(W\). The verifier adds the odd seam contribution, subtracts the usual safety shift, and checks all off-diagonal integers are nonpositive. A numerical solve proposes a positive integer vector \(v\); the verifier checks \(v_i>0\) and \((Mv)_i>0\) in every row with integer arithmetic. The symmetric matrix \(\operatorname{diag}(v)M\operatorname{diag}(v)\) is then strictly diagonally dominant with positive diagonal, which proves the odd form is positive definite. [Local-lift verifier](281-local-lifts.py) · [Square-average matrices](205-symmetric-count.md) · [Even count on the enclosing polygon](253-three-modes.md)

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/281-local-lifts.py
~~~

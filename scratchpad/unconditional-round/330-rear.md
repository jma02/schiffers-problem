# Rear axial support at native radius 2.301

At $k=1$ and $a=2301/1000$, the last rear parent $(-1,2,-1)$ passes the native contact test over its full spatial and curvature range. Together with the forward replay and the 55 previous pieces this completes all 57 axial rectangles at this radius. The subsequent [complete certificate](332-native-radius.md) covers the preliminary rectangles and the fitted walls as well, giving one-wave uniqueness at this radius. [Forward parent](328-weighted-forward.md) · [Original 55 axial pieces](323-native-barrier.md#partial-replay-at-2301) · [Full uniqueness certificate](315-native-radius.md)

The rear parent is $[37635,37891]/8192\times[1/4,3/8]$ in outward coordinates $(X,y)$. Four successive longest-side bisections partition it into 16 tiles. Running the original rear-directed radius-$2.301$ verifier on each tile with projective Bernstein depth nine covers 128 spatial leaves and 1,991 curvature leaves, visiting 545,919 projective nodes. The deepest tile needed six further spatial subdivisions along one branch. The verifier checks the exact parent against the native partition and the five counts for each of the sixteen tiles. [Complete rear replay](330-rear.py)

The previously reported failing terminal inside that parent has coordinates

\[
 X=-x\in[37635,37643]/8192,\qquad y\in[273,274]/1024,\qquad 0\le\rho\le1.
\]

The excluded equations are $U=U_y=(1-\rho)U_{yy}-\rho U_X=0$, with $U_X=-U_x$. Reflecting $x$ multiplies the outgoing order-$n$ cosine and sine symbols by $(-1)^n$ and $-(-1)^n$, respectively. The prescribed incident field becomes $e^{-iX}$ and its outward derivative becomes $-i e^{-iX}$. The underlying native replay applies precisely these signs to the interval symbols; it recalculates each infinite tail using $a$ and the dyadic lower anchor $\lfloor16X_{\min}\rfloor/16$ for the current box. For the terminal this anchor is $73/16$. [Rear symbols](255-axial-caps.py) · [Native-radius replay](305-axial-caps.py)

The original depth-seven projective Bernstein test leaves a box in its third coordinate chart. Increasing that limit to eight covers the terminal with one spatial leaf, 18 curvature leaves and 5,375 projective subboxes visited. This is a refinement of the existing native inequalities, including their optical contribution, and allows every outgoing completion. The exclusion is conditional on the preliminary geometric supports of the axial stage. [Earlier open rectangle and stage dependencies](323-native-barrier.md#partial-replay-at-2301)

Run from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/330-rear.py --terminal
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/330-rear.py --jobs 4
~~~

The [progress ledger](330-native-progress.jsonl) and [inventory verifier](330-native-progress.py) track the preliminary Cartesian rectangles and fitted wall pieces. If a standard subdivision stops early, its original record stays in the ledger. The [refined verifier](330-native-repairs.py) rechecks the entire piece with a finer subdivision and compares the counts with the [repair records](330-native-repairs.jsonl). Fitted wall piece \((31,0,8)\) passed independent replay at depth 12, with 90 spatial leaves, 711 curvature leaves and 385,281 projective nodes. The audit lists the coverage presently recorded at \(kR=2.301\).

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/330-native-repairs.py audit
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/330-native-repairs.py replay
~~~

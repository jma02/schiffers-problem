# The near-axis forward cap at native radius 2.23

For the incident wave traveling along positive \(x\), take \(k=1\), a native solid in \(\overline B_{2.23}\), and the original forward cap \(x_R=46735/8192\). The three outstanding pieces of the axial support test exclude a right-facing wall contact at any \(x\ge x_R\) with \(0\le y\le3/32\) in the original forward cone and outer guard. Reflecting the whole configuration gives the negative ordinates. The larger ordinates and the cone complement are covered by the other forward guard checks. This preserves the original abscissa of the translated comparison graph. [Original cap and strip definitions](237-native-radius.py) · [Translated enclosure](245-translated-enclosure.py)

The verification uses ten optical and trace-energy multipliers with the monopole left free. Each integer row \((l,e,j)\) specifies optical weight \(l/32\), anisotropy \(e/256\), and rotation angle \(\pi j/256\). At each polar box the positive angular orders are eliminated, and the contact equations must hold for the same complex monopole through all three jet rows. A positive-definite real three-by-three lower form excludes that contact. The interval test covers all admissible nonnegative curvatures, including the flat and infinite-curvature endpoint limits, and encloses the full infinite angular tail. The three jobs use the original coarse outer guard, face cone, strip 0 and its first three dyadic subintervals, with the inherited small overlaps at subdivision cuts. [Free-monopole test](208-conditional-monopole.py) · [Rational interval weights and replay](246-forward-cap.py)

| Axial strip within strip 0 | Polar boxes tested across all levels | Last subdivision depth |
|---|---:|---:|
| \(0\le y\le1/32\) | 6,139 | 8 |
| \(1/32\le y\le2/32\) | 6,413 | 8 |
| \(2/32\le y\le3/32\) | 6,430 | 8 |

The three checks test 18,982 polar boxes in total. Each final level has zero unresolved boxes. They can be run from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/246-forward-cap.py --jobs 3
~~~

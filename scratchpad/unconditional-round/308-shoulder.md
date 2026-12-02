# Full supporting-wall test on three central panels at native radius 2.305

Normalize the wavenumber to one. Suppose the true solid fits in the closed disk of radius \(461/200\). A matching wall cannot have a supporting contact with a vertical translate of the 296 comparison curve on \(-1/8\le x\le 1/8\), for any nonnegative vertical offset for which the contact lies in the preliminary polygon \(W\). Here a supporting contact means the wall lies below the translated graph and touches it from below. This includes the critical-gradient alternative at a Lipschitz corner. The result is conditional on the location of the contact inside \(W\). [Comparison geometry](296-fitted-curve.md) · [Contact conditions](300-lipschitz-contacts.md)

The previous calculation covered offsets starting at \(1/8\). At the larger reporting radius four of the previous energy multipliers lose positive definiteness at angular order one. Simply discarding them left all twelve quarters unresolved from zero offset. To find new multipliers, we first varied the trace multiplier to compensate for the larger Bessel ratio \(s=Y_1/J_1\). The smaller eigenvalue of the order-one energy block is \(\lambda-s-\eta\sqrt{1+s^2}\). We then varied the trace multiplier, phase weight and phase angle together at points along the graph. The selected rows have positive high-order blocks at \(461/200\). The proof uses the frozen dyadic multipliers and checks every location and curvature between the sample points. [Loss of positivity in the old rows](303-multiplier-limit.py) · [Earlier offset bound](303-shoulder.py) · [New multipliers](308-shoulder-rows.json)

The interval proof uses separate bounds on the pressure, first derivatives and Hessian in the infinite angular tail. Each quarter begins at zero offset and reaches the outer roof of \(W\). The twelve pieces needed 320 accepted spatial tiles, 1,554 curvature intervals and 763,411 projective nodes. The same exclusion follows for every smaller native disk by inclusion. [Directional derivative bounds](301-forward-tail.md) · [Per-quarter certificate](308-shoulder.tsv) · [Verifier](308-shoulder.py)

For a full uniqueness bound at 2.305 the remaining comparison panels, axial support lines and preliminary enclosure still have to hold at that radius. The result here discharges three of those panels. From the repository root run

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/308-shoulder.py --jobs 6
~~~

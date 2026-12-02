# When the measured far field rules out the last rival

Let the true planar sound-soft obstacle fit in a disk of radius \(R\). Fix its center for the coefficient expansion, rotate the prescribed incident direction to the first axis, and rescale lengths by \(k\). Write \(a=kR\) and
\[
 U(r,\theta)=e^{ir\cos\theta}+\sum_{n\in\mathbb Z} b_n H_{|n|}^{(1)}(r)e^{in\theta},
 \qquad a_n=i^{|n|},\quad S^2=\sum_n |b_n|^2,\quad Z=\sum_n\overline{a_n}b_n.
\]
The Hankel far-field expansion gives \(Z=\sqrt{\pi/2}\,e^{i\pi/4}\lim_{r\to\infty}\sqrt r\,e^{-ir}(U(r,0)-e^{ir})\) in scaled coordinates. Conservation of outgoing energy gives \(S^2=-\Re Z\). Each test below certifies that the **full one-wave far field** has a unique matching obstacle, allowing rivals of any size or number of components.

## A forward measurement

| Upper bound on \(kR\) | Sufficient upper bound on \(S\) |
|---:|---:|
| 2.20 | 0.73 |
| 2.33 | 0.67 |
| 2.40 | 0.51 |
| 2.4048 | 0.19 |

At \(a=2.33\) a second sufficient test is \(-27\Re Z-\Im Z\le14.11\). For any smaller obstacle apply the estimate on the listed reporting disk. [Rational verifier](203-echo-test.py)

For that disk let \(s_n=Y_{|n|}(a)/J_{|n|}(a)\). The filled-disk comparison gives \(Q=-\sum s_n|b_n|^2+\Im Z\le0\). Choose \(t\) with \(q_n=(t-s_n)^{-1}>0\). Adding \(tS^2\) to the inequality, then using the optical identity with multiplier \(\ell\le t\) and completing squares, gives
\[
 \sum_n q_n^{-1}\big|b_n+\tfrac12(\ell+i)q_na_n\big|^2
 \le (t-\ell)S^2+\tfrac14(1+\ell^2)\sum_nq_n.
\]
With \(M_n=|H_{|n|}^{(1)}(3.83)|\), radial monotonicity and Cauchy–Schwarz bound the scattered modulus for all \(r\ge3.83\) by
\[
 \tfrac12\sqrt{1+\ell^2}\sum_n q_nM_n+
 \left[\sum_nq_nM_n^2\,\left((t-\ell)S^2+\tfrac14(1+\ell^2)\sum_nq_n\right)\right]^{1/2}.
\]
Each rational evaluation gives a strict bound below one. For the additional forward test use \(\sum q_n^{-1}|b_n|^2\le-t\Re Z-\Im Z\) directly at \(t=27\). Hence the pressure stays nonzero at and beyond \(3.83\). A rival reaching there would have a farthest wall point approached from the common exterior, forcing a zero. The disk of radius \(3.83\) admits fewer than three modes through one, and an unequal pair requires three. [Energy comparison](180-quadrature-budget.md) · [Tail bounds](162-trace.py) · [Chamber argument](197-radius.md)

## Seven coefficients near the filled-disk pattern

For \(a=2.33\) let \(b_n^*=-a_nJ_{|n|}(a)/H_{|n|}^{(1)}(a)\) be the filled-disk pattern. Any true shape in this reporting disk is uniquely determined among unrestricted rivals if
\[
 \delta=\left(\sum_{|n|\le3}|b_n-b_n^*|^2\right)^{1/2}\le 3/200.
\]
The unknown high orders are bounded using the energy comparison. [Interval verifier](203-disk-pattern.py)

Each disk coefficient contributes zero to \(Q\). The real gradient of its summand, as a function of complex \(b_n\), has norm one at \(b_n^*\). After rotation by \(a_n\) the gradient is \(i+2s_n/(1+is_n)\), of modulus one. Hence the low orders contribute at least \(-P\) to \(Q\), where \(P=\sqrt7\,\delta+\max_{|n|\le3}(s_n)_+\,\delta^2\). On the high orders put \(q_n=-1/s_n>0\). Completing the square gives
\[
 \sum_{|n|>3}q_n^{-1}|b_n+iq_na_n/2|^2\le P+\tfrac14\sum_{|n|>3}q_n.
\]
For \(r\ge3.83\) the distance between the actual pressure and the reference total with just the seven disk coefficients is bounded by
\[
 \delta\Big(\sum_{|n|\le3}M_n^2\Big)^{1/2}+\tfrac12\sum_{|n|>3}q_nM_n+
 \Big[\sum_{|n|>3}q_n M_n^2\,\big(P+\tfrac14\sum_{|n|>3}q_n\big)\Big]^{1/2}<0.083.
\]
The verifier includes both signs and the infinite tail. Dilation of the obstacle and continuity of exterior scattering cover contact with the reporting circle. On the annulus \(245/64\le r\le133/16\), the reference total has modulus strictly greater than \(0.084\). Reflection suffices to check the reference field, even for an asymmetric true obstacle, since the error bound holds at every angle. Every matching obstacle lies within \(8.302<133/16\) by the previously certified supporting lines. If it reached \(3.83\), its farthest wall point would have pressure of modulus greater than \(0.001\). The same three-mode argument proves the assertion. [Geometric enclosure](199-rival-radius.md)

The annulus replay compares the interval lower bound on squared modulus to the squared threshold. A preliminary version incorrectly accepted a box when a lower magnitude calculation gave NaN at zero. The shared magnitude routine now returns zero for a rectangular interval containing the origin. The final test requires an affirmative strict inequality, subdivides every inconclusive box and finishes at depth nine with zero unresolved boxes. The two earlier disk-pressure checks that also use an interval margin now explicitly retain inconclusive boxes. Their corrected replays closed on 6,954 and 155,050 boxes. [Disk-fill check](167-disk-fill.py) · [Collar check](174-native-collar.py)

~~~sh
python3 -IB scratchpad/unconditional-round/203-echo-test.py
OPENBLAS_NUM_THREADS=1 uv run --offline --with-requirements requirements.txt python -IB scratchpad/unconditional-round/203-disk-pattern.py
~~~

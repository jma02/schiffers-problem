# A fixed supporting line for single-wave uniqueness fails its contact test at 2.3025

Write \(a=kR\) for the true obstacle's reporting radius and use \(k=1\). The two-mode polygon in the 2.3006 proof requires every bounded nonzero chamber of the native pressure to lie strictly to the left of \(X=50063/8192\). Even adding the third tangential reading to the flat second-order test cannot certify this supporting line at \(a=921/400=2.3025\). There is a single outgoing degree-16 column, added to the prescribed traveling plane, satisfying all these readings, the exact optical identity, and **all** real-phase disk-energy inequalities at \((X+5/8192,0)\). The point is strictly inside the preliminary polygon. This is an obstruction to the particular support calculation. The column has no local sound-soft wall at that point. [Fixed polygon](315-native-radius.md) · [Third tangential readings](284-third-jet.md)

The checked columns give the following bounds. The ordinate is zero in every row. Write \(Q+|C|\) for the maximum of the disk-energy form over the real phases and \(B=\operatorname{Im}(\overline{U_x}U_{yyyy})\).

| Native radius | Distance beyond \(X\) | Upper bound on \(Q+|C|\) | Lower bound on \(|U_x|\) | Lower bound on \(B\) |
|---|---:|---:|---:|---:|
| \(921/400\) | \(5/8192\) | \(-0.00468\) | \(0.0141\) | \(0.0006427\) |
| \(2303/1000\) | \(1/512\) | \(-0.02276\) | \(0.0141\) | \(0.0006423\) |
| \(461/200\) | \(1/128\) | \(-0.09333\) | \(0.0141\) | \(0.0006405\) |

In the even cosine expansion, solve the two complex equations \(U=U_{yy}=0\) exactly for \(b_0,b_1\). Take the remaining coefficients from the dyadic table with a real adjustment in \(b_2\). Opposite optical signs at the two endpoints of that adjustment give an exact root. Outward bounds on \(Q+|C|, |U_x|, B\) hold throughout the bracket. Evenness gives \(U_y=U_{yyy}=0\). Thus the local trace along the vertical line vanishes through third order. The earlier columns at \(a=2.30\) stopped strictly inside \(X\). [Interval verifier](323-native-columns.py) · [Dyadic coefficients](323-native-columns.json) · [Earlier forward columns](288-axial-caps.md)

The first column also survives the disk-energy inequalities for **every** \(921/400\le a<j_{0,1}\), even though its coefficients need not come from an obstacle. Put \(s_n(a)=Y_n(a)/J_n(a)\). The Bessel Wronskian gives \(s_n'(a)=2/(\pi a J_n(a)^2)>0\) on this interval. Increasing \(a\) changes \(Q\) by \(-\sum_n w_n\Delta s_n |b_n|^2\), and changes \(C\) by \(\sum_n w_n\Delta s_n b_n^2\), where \(w_0=1,\ w_n=2\) for \(n>0\). The triangle inequality makes \(Q+|C|\) nonincreasing. The contact and optical equations have no reporting-radius parameter. This also shows why changing the multiplier bank or spatial subdivision cannot recover the fixed cap from these hypotheses alone.

At a regular flat point attaining the forward maximum of a chamber wall, the native analytic common zero arc is \(x=f(y)\), with \(f'(0)=f''(0)=0\). The one-sided maximum implies \(f'''(0)=0\) and \(f^{(4)}(0)\le0\). Differentiating its trace then gives the stronger necessary condition
\[
             U_{yyy}=0,\qquad U_{yyyy}=-f^{(4)}(0)U_x,\qquad -f^{(4)}(0)\ge0 .
\]
This uses an extremum of the analytic arc and requires no evenness of the native field. In particular each displayed column violates the fourth-order collinearity condition by the tabulated strictly positive amount. For a positive-curvature contact the third and fourth derivatives of the graph require different equations. The critical case \(U=\nabla U=0\) is handled separately by the original guard. [Analytic arc at a chamber support](312-rough-recovery.md) · [Fourth derivative for an even flat column](264-axial-caps.md)

Run from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/323-native-columns.py
~~~

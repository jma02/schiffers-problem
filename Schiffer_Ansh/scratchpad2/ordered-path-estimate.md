## Sharp lower cost

Let \(q>2,\ p=q-2,\ \lambda_j=qj+r,\ 0\le r<q\), and \(0<L<\infty\). For the tail starting at row \(N\ge0\), with input \(g=w_N\), use the following positive, forward-only transitions. From \(x\) on row \(j-1\) to \(y\) on row \(j\) the normalized kernel is
\[
        \lambda_j^2 e^{-p x}G_{j,B_j}(y,x),
\]
where \(G_{j,B_j}\) is the Dirichlet Green kernel of \(-\partial_y^2+\lambda_j^2\) on an interval \(B_j\subset(0,L)\), extended by zero. Both \(x\) and \(y\) must be in \(B_j\). On the final row \(B_j=(a,L)\) use \(-\partial_y\) of this kernel at \(y=L\). A nonnegative diagonal potential subtracted from the operator can be dropped for a lower estimate whenever the original Green operators are positive. This follows from the resolvent identity and positivity, including for the endpoint derivative by a difference quotient.

Define \(h\) by
\[
 h(0)=0,\qquad h'=p-q\sqrt{1-e^{-h}},\qquad \phi(x)=h(x)-p x .
\]
Indeed, \(h\) inverts the integral from \(0\) to \(h\) of \(1/(p-q\sqrt{1-e^{-u}})\) on \(0\le h<-\log(1-p^2/q^2)\). The integral tends to infinity at that upper endpoint. Thus \(h\) is strictly increasing, \(h(x)\sim px\) at zero,
\[
 \phi(0)=0,\qquad \phi'=-q\sqrt{1-e^{-px-\phi}},\qquad
 -p<\phi'\le0,\qquad \phi''\le0\quad (x>0).
\]
In particular \(\phi(L)>-pL\).

Fix input points \(L>s_1>\cdots>s_\ell>0\) and outputs \(n_i=\lfloor c_i n\rfloor\) with \(0<c_1<\cdots<c_\ell\). For every \(\epsilon>0\), there are fixed neighborhoods of the inputs and, for all sufficiently large \(n\), intervals \(B_{i,j}\) for \(N<j\le n_i\), such that on each row the intervals have disjoint closures in descending spatial order, with the first active path highest. At an exit only the exiting interval reaches \(L\). **The integral of these normalized transitions from each input to its exit is at least**
\[
                  \exp\{n(c_i\phi(L)-\epsilon)\}.                 \tag{1}
\]
The bound holds uniformly in the chosen input neighborhoods, integrating over the intermediate positions on rows \(N+1,\ldots,n_i-1\). Confinement of the Green operators to the intervals also confines the motion within each row, as required for disjoint paths.

### Optimal trajectories

Put
\[
 H(\beta)=-\log(1-\beta^2/q^2),\quad |\beta|<q,\qquad
 I(v)=\sup_{|\beta|<q}\{\beta v-H(\beta)\}.
\]
Here \(H\) is the logarithmic moment generating function of the density \((q/2)e^{-q|Y|}\) on the line. The supremum is attained at \((H')^{-1}(v)\). Set \(\beta(x)=-\phi'(x)\) and \(b(x)=H'(\beta(x))\). Then \(\phi(x)=-p x+H(\beta(x))\), and \(b(x)\sim 2\sqrt{px}/q\) at zero. Define \(y_i(t)\) on \(0\le t\le c_i\) by
\[
 t=c_i\exp\left(-\int_{y_i(t)}^L\frac{dx}{b(x)}\right)
\]
when this yields \(y_i(t)\ge0\), and set \(y_i(t)=0\) for earlier \(t\). The integral to zero is finite, so the initial constant interval has positive length. These curves are \(C^1\), satisfy \(t y_i'=b(y_i)\), and end at \(L\). The identity
\[
 \frac{d}{dt}\{t\phi(y_i(t))\}
      =-p y_i(t)-I(t y_i'(t))
\]
holds also on their constant parts. Thus the action, the integral of the right side, is \(c_i\phi(L)\). For any other \(C^1\) curve in the interval ending at \(L\), the left side is at least the right side by the defining inequality for \(I\).

For \(i<i'\) one has \(y_i\ge y_{i'}\) on their common duration. Fix a small \(\delta>0\) and put
\[
                 z_i=(1-\delta)y_i+\delta s_i .
\]
The curves \(z_i\) are now uniformly separated from one another and from the two walls. Their actions differ from the respective \(c_i\phi(L)\) by \(o_{\delta\to0}(1)\) by continuity on compact sets. Their initial constant values are \(\delta s_i\), and \(L-z_i(c_i)\le\delta L\).

### Confinement and the exponential estimate

Take \(\eta>0\) much smaller than all the positive separations just obtained. For rows \(j\) after a fixed large \(J\), up to \(n_i-1\), choose intervals of radius \(4\eta\) around \(z_i(j/n)\). Require the actual position at each such row to be within \(\eta\) of that center. For sufficiently large \(n\) the change of each center per row is less than \(\eta\), so both arguments of every kernel have clearance at least \(\eta\) within the row interval. On the last row use the interval from \(z_i(n_i/n)-4\eta\) to \(L\). This interval is disjoint from all still active paths below it. The initial rows can be fitted in as follows. Interpolate linearly from the \(s_i\) to the \(\delta s_i\) in a fixed number of rows with each displacement less than \(\eta\), then keep the positions at \(\delta s_i\) until \(J\). The separations along that interpolation are at least the minimum separations at its endpoints. Use the same radii and integrate the positions in smaller intervals, ending within \(\eta/4\) of \(\delta s_i\). This costs a fixed positive factor independent of \(n\), by positivity and continuity on compact interior boxes, uniformly for inputs near \(s_i\). The fixed \(J\) may be taken as large as needed before \(n\) tends to infinity.

For \(B=(a,d)\), the ratio of the Dirichlet kernel to the free kernel \(e^{-\lambda_j|x-y|}/(2\lambda_j)\) is
\[
 \frac{(1-e^{-2\lambda_j(\min(x,y)-a)})
       (1-e^{-2\lambda_j(d-\max(x,y))})}{1-e^{-2\lambda_j(d-a)}}.
\]
The product of these ratios for the confined rows after \(J\) is bounded below by a positive constant since \(\sum_j e^{-2\lambda_j\eta}<\infty\). The free kernel multiplied by \(\lambda_j^2\) gives independent scaled increments \(Y_j=(j+r/q)(x_j-x_{j-1})\) of density \((q/2)e^{-q|Y_j|}\).

Fix one \(i\), and let \(v(t)=t z_i'(t)\) and \(B_j^*=(H')^{-1}(v(j/n))\). For \(J<j<n_i\) tilt each independent increment by the factor
\[
                \exp\{B_j^*Y_j-H(B_j^*)\}.
\]
The tilted means are \(v(j/n)\), and variances are uniformly bounded since all \(B_j^*\) stay in a compact subinterval of \((-q,q)\). The accumulated mean displacement up to row \(k\) is
\[
 \sum_{J<j\le k} \frac{v(j/n)}{j+r/q}
     =\frac{1}{n}\sum_{J<j\le k}z_i'(j/n)+O((\log n)/n)
     = z_i(k/n)-z_i(0)+o(1)
\]
uniformly in \(k\). The maximal inequality for independent centered sums bounds the probability of any centered displacement exceeding \(\eta/2\) by \(C/(J\eta^2)\), since the variances of the displacements are bounded by \(C/j^2\). Also \(\sum_{J<j<n_i}B_j^*(Y_j-v(j/n))\) has variance \(O(n)\), so its absolute value is below \(n^{3/4}\) with probability tending to one. For \(J\) large enough the intersection of these events of small errors has probability at least \(1/2\). All its paths stay within the prescribed \(\eta\) tubes, including the allowed initial offset at row \(J\).

On this event undo the tilt and include the multipliers \(e^{-p x_{j-1}}\). The logarithm of the resulting weight is bounded below by
\[
 n\int_0^{c_i}[-p z_i(t)-I(t z_i'(t))]\,dt
                 -p c_i n\eta-o(n).
\]
This is the Riemann sum estimate using \(H(B_j^*)-B_j^*v(j/n)=-I(v(j/n))\). Finally the endpoint kernel on \((a,L)\) is
\[
 \lambda_{n_i}^2 e^{-p x}
 \frac{\sinh(\lambda_{n_i}(x-a))}{\sinh(\lambda_{n_i}(L-a))}.
\]
Here \(x-a\ge\eta\) and \(L-x\le\delta L+\eta+O(1/n)\). The additional logarithmic cost is at most \(q c_i n(\delta L+\eta)+o(n)\). Taking \(\delta\) small first, then \(\eta\) small, and finally \(J\) and \(n\) sufficiently large gives (1) for the finite list simultaneously.
